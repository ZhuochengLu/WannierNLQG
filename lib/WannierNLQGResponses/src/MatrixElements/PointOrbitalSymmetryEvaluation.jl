"""Cartesian lattice and centers of either native input."""
function point_orbital_geometry(input::AnalyticKInput)
    input.basis == :point_orbitals ||
        throw(ArgumentError("point-orbital symmetry requires actual point-orbital positions"))
    return (input.lattice, input.orbital_positions)
end
"""Extract native hopping centers from the home-cell diagonal position matrix."""
point_orbital_geometry(input::RealSpaceTBInput) =
    (input.model.lattice, extract_wannier_centers(input.model))

"""Derivative jet of a native Hamiltonian in the input Convention-II frame."""
function native_hamiltonian_jet(input::RealSpaceTBInput, k, order)
    model=input.model
    n=model.num_orbitals
    result=zeros(ComplexF64, n, n, ntuple(_->3, order)...)
    for r in 1:model.num_r_vectors
        displacement=transpose(model.lattice)*model.r_vectors[:, r]
        phase=exp(im*sum(displacement .* k))
        for index in CartesianIndices(ntuple(_->3, order))
            factor=phase*prod((im*displacement[a] for a in Tuple(index)); init = 1.0+0im)
            view(result,:,:,(Tuple(index)...)) .+= factor .* model.hamiltonian_r[:, :, r]
        end
    end
    return result
end
"""Use declared analytic derivatives without a surrogate Fourier model."""
native_hamiltonian_jet(
    input::AnalyticKInput,
    k,
    order,
)=analytic_hamiltonian_derivative(input, k, order)

"""Infer cell shifts for each nonzero representation entry, without changing centers."""
function point_orbital_symmetry_geometry(input, operation)
    lattice, centers=point_orbital_geometry(input)
    # Cartesian columns equal lattice' times fractional columns.
    rotation=transpose(lattice)*operation.rotation_fractional/transpose(lattice)
    isapprox(rotation' * rotation, Matrix{Float64}(I, 3, 3); atol = 1e-11, rtol = 1e-9) ||
        throw(ArgumentError("symmetry rotation is not Cartesian orthogonal"))
    n=size(centers, 2)
    size(operation.representation)==(n, n) ||
        throw(DimensionMismatch("symmetry representation dimension"))
    fractional=transpose(lattice)\centers
    shifts=zeros(Float64, n, n, 3)
    for j in 1:n, i in 1:n
        abs(operation.representation[i, j]) <= 1e-14 && continue
        displacement=operation.rotation_fractional*fractional[
            :,
            j,
        ]+operation.translation_fractional-fractional[:, i]
        integer=round.(Int, displacement)
        maximum(abs, displacement-integer)<=1e-10 ||
            throw(ArgumentError("symmetry representation violates orbital-center mapping"))
        shifts[i, j, :].=transpose(lattice)*integer
    end
    return (rotation = rotation, shifts = shifts)
end

"""Bloch representation derivatives with respect to the original Cartesian k."""
function point_orbital_sewing(operation, geometry, k, axes = ())
    transform=(operation.antiunitary ? -1 : 1)*geometry.rotation
    target=transform*k
    n=size(operation.representation, 1)
    result=similar(operation.representation)
    for j in 1:n, i in 1:n
        shift=geometry.shifts[i, j, :]
        result[
            i,
            j,
        ]=operation.representation[i, j] *
          exp(-im*sum(target .* shift)) *
          prod((-im*sum(transform[:, a] .* shift) for a in axes); init = 1.0+0im)
    end
    return result
end

"""Check space-group closure modulo translations and projective spin phases."""
function validate_point_orbital_group(input, operations)
    isempty(operations) && throw(ArgumentError("empty point-orbital symmetry group"))
    geometries=[point_orbital_symmetry_geometry(input, op) for op in operations]
    identity=Matrix{Int}(I, 3, 3)
    any(
        op->op.rotation_fractional==identity &&
            !op.antiunitary &&
            maximum(abs, op.translation_fractional-round.(op.translation_fractional))<1e-10,
        operations,
    ) || throw(ArgumentError("symmetry group lacks identity"))
    for (ia, a) in enumerate(operations), (ib, b) in enumerate(operations)
        rotation=a.rotation_fractional*b.rotation_fractional
        translation=a.rotation_fractional*b.translation_fractional+a.translation_fractional
        anti=xor(a.antiunitary, b.antiunitary)
        matches=findall(
            op->op.rotation_fractional==rotation &&
                op.antiunitary==anti &&
                maximum(
                    abs,
                    (
                        translation-op.translation_fractional
                    )-round.(translation-op.translation_fractional),
                )<1e-10,
            operations,
        )
        length(matches)==1 || throw(
            ArgumentError("symmetry group is not uniquely closed modulo lattice translations"),
        )
        ic=only(matches)
        for k in ([0.0, 0.0, 0.0], [0.173, 0.237, 0.319])
            kb=(b.antiunitary ? -1 : 1)*geometries[ib].rotation*k
            ub=point_orbital_sewing(b, geometries[ib], k)
            product=point_orbital_sewing(a, geometries[ia], kb)*(a.antiunitary ? conj.(ub) : ub)
            reference=point_orbital_sewing(operations[ic], geometries[ic], k)
            phase=sum(conj.(reference) .* product)/size(reference, 1)
            isapprox(abs(phase), 1; atol = 1e-10, rtol = 1e-8) &&
            isapprox(product, phase*reference; atol = 1e-10, rtol = 1e-8) ||
                throw(ArgumentError("orbital representations do not close projectively"))
        end
    end
    return geometries
end

"""Validate H and derivative covariance on actual requested points; never infer a symmetry."""
function validate_point_orbital_covariance(
    input,
    operations,
    points;
    max_order = 2,
    whole_domain::Bool = false,
)
    whole_domain &&
        input isa RealSpaceTBInput &&
        return _validate_real_space_tb_covariance(input, operations; max_order = Int(max_order))
    geometries=validate_point_orbital_group(input, operations)
    maximum_residual=0.0
    for k in points, (operation, geometry) in zip(operations, geometries)
        transform=(operation.antiunitary ? -1 : 1)*geometry.rotation
        target=transform*k
        source_jets=[native_hamiltonian_jet(input, k, order) for order in 0:max_order]
        target_jets=[native_hamiltonian_jet(input, target, order) for order in 0:max_order]
        for order in 0:max_order, index in CartesianIndices(ntuple(_->3, order))
            axes=Tuple(index)
            left=zeros(ComplexF64, size(source_jets[1]))
            for transformed in CartesianIndices(ntuple(_->3, order))
                weight=prod((transform[transformed[j], axes[j]] for j in 1:order); init = 1.0)
                left .+= weight .* view(target_jets[order + 1],:,:,(Tuple(transformed)...))
            end
            right=zeros(ComplexF64, size(left))
            for assignment in Iterators.product(ntuple(_->1:3, order)...)
                ua=Tuple(axes[j] for j in 1:order if assignment[j]==1)
                ha=Tuple(axes[j] for j in 1:order if assignment[j]==2)
                va=Tuple(axes[j] for j in 1:order if assignment[j]==3)
                h=view(source_jets[length(ha) + 1],:,:,(ha...))
                right .+=
                    point_orbital_sewing(operation, geometry, k, ua) *
                    (operation.antiunitary ? conj.(h) : h) *
                    point_orbital_sewing(operation, geometry, k, va)'
            end
            residual=maximum(abs, left-right)
            maximum_residual=max(maximum_residual, residual)
            isapprox(left, right; atol = 1e-10, rtol = 1e-8) || throw(
                ArgumentError(
                    "NATIVE_SYMMETRY_COVARIANCE_FAILED: native Hamiltonian derivative covariance failed at order $order, k=$k, residual=$residual",
                ),
            )
        end
        if haskey(input.operators, :spin)
            sewing=point_orbital_sewing(operation, geometry, k)
            axial=(operation.antiunitary ? -1 : 1)*det(geometry.rotation)*geometry.rotation
            spin=input.operators.spin
            for a in 1:3
                left=sewing*(operation.antiunitary ? conj.(spin[:, :, a]) : spin[:, :, a])*sewing'
                right=sum(axial[b, a]*spin[:, :, b] for b in 1:3)
                spin_res = maximum(abs, left - right)
                maximum_residual = max(maximum_residual, spin_res)
                isapprox(left, right; atol = 1e-10, rtol = 1e-8) || throw(
                    ArgumentError(
                        "NATIVE_SYMMETRY_COVARIANCE_FAILED: native local-spin covariance failed, residual=$spin_res",
                    ),
                )
            end
        end
    end
    if input isa RealSpaceTBInput &&
       native_spin_velocity_source_kind(input) == :explicit_independent_six_operator
        _, centers = point_orbital_geometry(input)
        sv_res = _validate_real_space_explicit_spin_velocity_covariance(
            input,
            operations,
            geometries,
            centers,
        )
        maximum_residual = max(maximum_residual, sv_res)
    end
    return (status = "PASS", maximum_absolute_residual = maximum_residual, max_order = max_order)
end

# Validate explicit independent real-space S(R), SH(R), Sr(R), and SHr(R) whole-domain magnetic covariance.
function _validate_real_space_explicit_spin_velocity_covariance(
    input::RealSpaceTBInput,
    operations,
    geometries,
    centers::Matrix{Float64};
    atol::Float64 = 1.0e-10,
    rtol::Float64 = 1.0e-8,
)
    ops = input.operators
    has_spin_r = haskey(ops, :spin_r)
    has_sh = haskey(ops, :spin_hamiltonian_r)
    has_sr = haskey(ops, :spin_position_r)
    has_shr = haskey(ops, :spin_hamiltonian_position_r)
    (has_spin_r || has_sh || has_sr || has_shr) || return 0.0
    model = input.model
    n = model.num_orbitals
    nr = model.num_r_vectors
    lt = transpose(model.lattice)
    fractional = lt \ centers

    s_by_r = Dict{NTuple{3, Int}, Array{ComplexF64, 3}}()
    if has_spin_r
        arr = ops.spin_r
        arr isa AbstractArray && size(arr) == (n, n, 3, nr) && all(isfinite, arr) || throw(
            ArgumentError(
                "NATIVE_SYMMETRY_COVARIANCE_FAILED: invalid explicit native spin_r shape or nonfinite entries",
            ),
        )
        for r in 1:nr
            rk =
                (Int(model.r_vectors[1, r]), Int(model.r_vectors[2, r]), Int(model.r_vectors[3, r]))
            inv_deg = 1.0 / Float64(model.r_degeneracies[r])
            dest = get!(s_by_r, rk) do
                zeros(ComplexF64, n, n, 3)
            end
            @views dest .+= inv_deg .* arr[:, :, :, r]
        end
    elseif haskey(ops, :spin)
        s_by_r[(0, 0, 0)] = Array{ComplexF64, 3}(ops.spin)
    end

    sh_by_r = Dict{NTuple{3, Int}, Array{ComplexF64, 3}}()
    if has_sh
        arr = ops.spin_hamiltonian_r
        arr isa AbstractArray && size(arr) == (n, n, 3, nr) && all(isfinite, arr) || throw(
            ArgumentError(
                "NATIVE_SYMMETRY_COVARIANCE_FAILED: invalid explicit native spin_hamiltonian_r shape or nonfinite entries",
            ),
        )
        for r in 1:nr
            rk =
                (Int(model.r_vectors[1, r]), Int(model.r_vectors[2, r]), Int(model.r_vectors[3, r]))
            inv_deg = 1.0 / Float64(model.r_degeneracies[r])
            dest = get!(sh_by_r, rk) do
                zeros(ComplexF64, n, n, 3)
            end
            @views dest .+= inv_deg .* arr[:, :, :, r]
        end
    end

    zero_r1 = zeros(ComplexF64, n, n, 3)
    zero_r2 = zeros(ComplexF64, n, n, 3, 3)

    sr_rel_by_r = Dict{NTuple{3, Int}, Array{ComplexF64, 4}}()
    if has_sr
        !isempty(s_by_r) || throw(
            ArgumentError(
                "NATIVE_SYMMETRY_COVARIANCE_FAILED: explicit spin_position_r requires spin_r or spin for center-offset covariance verification",
            ),
        )
        arr = ops.spin_position_r
        arr isa AbstractArray && size(arr) == (n, n, 3, 3, nr) && all(isfinite, arr) || throw(
            ArgumentError(
                "NATIVE_SYMMETRY_COVARIANCE_FAILED: invalid explicit native spin_position_r shape or nonfinite entries",
            ),
        )
        for r in 1:nr
            rk =
                (Int(model.r_vectors[1, r]), Int(model.r_vectors[2, r]), Int(model.r_vectors[3, r]))
            inv_deg = 1.0 / Float64(model.r_degeneracies[r])
            dest = get!(sr_rel_by_r, rk) do
                zeros(ComplexF64, n, n, 3, 3)
            end
            @views dest .+= inv_deg .* arr[:, :, :, :, r]
        end
        for (rk, srm) in sr_rel_by_r
            sm = get(s_by_r, rk, zero_r1)
            @inbounds for s in 1:3, p in 1:3, col in 1:n
                c_col = centers[p, col]
                c_col == 0.0 && continue
                for row in 1:n
                    srm[row, col, p, s] -= sm[row, col, s] * c_col
                end
            end
        end
    end

    shr_rel_by_r = Dict{NTuple{3, Int}, Array{ComplexF64, 4}}()
    if has_shr
        has_sh || throw(
            ArgumentError(
                "NATIVE_SYMMETRY_COVARIANCE_FAILED: explicit spin_hamiltonian_position_r requires spin_hamiltonian_r for center-offset covariance verification",
            ),
        )
        arr = ops.spin_hamiltonian_position_r
        arr isa AbstractArray && size(arr) == (n, n, 3, 3, nr) && all(isfinite, arr) || throw(
            ArgumentError(
                "NATIVE_SYMMETRY_COVARIANCE_FAILED: invalid explicit native spin_hamiltonian_position_r shape or nonfinite entries",
            ),
        )
        for r in 1:nr
            rk =
                (Int(model.r_vectors[1, r]), Int(model.r_vectors[2, r]), Int(model.r_vectors[3, r]))
            inv_deg = 1.0 / Float64(model.r_degeneracies[r])
            dest = get!(shr_rel_by_r, rk) do
                zeros(ComplexF64, n, n, 3, 3)
            end
            @views dest .+= inv_deg .* arr[:, :, :, :, r]
        end
        for (rk, shrm) in shr_rel_by_r
            shm = get(sh_by_r, rk, zero_r1)
            @inbounds for s in 1:3, p in 1:3, col in 1:n
                c_col = centers[p, col]
                c_col == 0.0 && continue
                for row in 1:n
                    shrm[row, col, p, s] -= shm[row, col, s] * c_col
                end
            end
        end
    end

    maximum_residual = 0.0
    for (operation, geometry) in zip(operations, geometries)
        rf = operation.rotation_fractional
        tf = operation.translation_fractional
        rep = operation.representation
        rc = geometry.rotation
        axial = (operation.antiunitary ? -1 : 1) * det(rc) * rc
        nonzero_entries = Tuple{Int, Int, ComplexF64, NTuple{3, Int}}[]
        for j in 1:n, i in 1:n
            val = rep[i, j]
            abs(val) <= 1.0e-14 && continue
            disp = rf * fractional[:, j] + tf - fractional[:, i]
            shift = (round(Int, disp[1]), round(Int, disp[2]), round(Int, disp[3]))
            push!(nonzero_entries, (i, j, val, shift))
        end

        for (label, enabled, op_by_r) in
            (("spin_r", has_spin_r, s_by_r), ("spin_hamiltonian_r", has_sh, sh_by_r))
            enabled || continue
            transformed = Dict{NTuple{3, Int}, Array{ComplexF64, 3}}()
            for (r_key, op_r) in op_by_r
                rn = (
                    rf[1, 1] * r_key[1] + rf[1, 2] * r_key[2] + rf[1, 3] * r_key[3],
                    rf[2, 1] * r_key[1] + rf[2, 2] * r_key[2] + rf[2, 3] * r_key[3],
                    rf[3, 1] * r_key[1] + rf[3, 2] * r_key[2] + rf[3, 3] * r_key[3],
                )
                for (i, j, dij, sij) in nonzero_entries, (l, m, dlm, slm) in nonzero_entries
                    target_r =
                        (rn[1] - sij[1] + slm[1], rn[2] - sij[2] + slm[2], rn[3] - sij[3] + slm[3])
                    dest = get!(transformed, target_r) do
                        zeros(ComplexF64, n, n, 3)
                    end
                    factor_d = dij * conj(dlm)
                    @inbounds for a in 1:3
                        val_jm = operation.antiunitary ? conj(op_r[j, m, a]) : op_r[j, m, a]
                        dest[i, l, a] += factor_d * val_jm
                    end
                end
            end
            b_op = 0.0
            s_op = 0.0
            expected = zeros(ComplexF64, n, n, 3)
            for rk in union(keys(op_by_r), keys(transformed))
                orig = get(op_by_r, rk, zero_r1)
                got = get(transformed, rk, zero_r1)
                fill!(expected, 0.0 + 0.0im)
                @inbounds for a in 1:3, b in 1:3
                    coeff = axial[b, a]
                    coeff == 0.0 && continue
                    for col in 1:n, row in 1:n
                        expected[row, col, a] += coeff * orig[row, col, b]
                    end
                end
                b_op += maximum(abs, got .- expected)
                s_op += max(maximum(abs, got), maximum(abs, expected))
            end
            maximum_residual = max(maximum_residual, b_op)
            limit = atol + rtol * s_op
            (isfinite(b_op) && isfinite(s_op) && b_op <= limit) || throw(
                ArgumentError(
                    "NATIVE_SYMMETRY_COVARIANCE_FAILED: native real-space $(label) whole-domain covariance failed, bound=$(b_op), limit=$(limit), scale=$(s_op)",
                ),
            )
        end

        for (label, enabled, op_by_r) in (
            ("spin_position_r", has_sr, sr_rel_by_r),
            ("spin_hamiltonian_position_r", has_shr, shr_rel_by_r),
        )
            enabled || continue
            transformed2 = Dict{NTuple{3, Int}, Array{ComplexF64, 4}}()
            for (r_key, op_r) in op_by_r
                rn = (
                    rf[1, 1] * r_key[1] + rf[1, 2] * r_key[2] + rf[1, 3] * r_key[3],
                    rf[2, 1] * r_key[1] + rf[2, 2] * r_key[2] + rf[2, 3] * r_key[3],
                    rf[3, 1] * r_key[1] + rf[3, 2] * r_key[2] + rf[3, 3] * r_key[3],
                )
                for (i, j, dij, sij) in nonzero_entries, (l, m, dlm, slm) in nonzero_entries
                    target_r =
                        (rn[1] - sij[1] + slm[1], rn[2] - sij[2] + slm[2], rn[3] - sij[3] + slm[3])
                    dest = get!(transformed2, target_r) do
                        zeros(ComplexF64, n, n, 3, 3)
                    end
                    factor_d = dij * conj(dlm)
                    @inbounds for a in 1:3, p in 1:3
                        val_jm = operation.antiunitary ? conj(op_r[j, m, p, a]) : op_r[j, m, p, a]
                        dest[i, l, p, a] += factor_d * val_jm
                    end
                end
            end
            b_op = 0.0
            s_op = 0.0
            expected2 = zeros(ComplexF64, n, n, 3, 3)
            for rk in union(keys(op_by_r), keys(transformed2))
                orig = get(op_by_r, rk, zero_r2)
                got = get(transformed2, rk, zero_r2)
                fill!(expected2, 0.0 + 0.0im)
                @inbounds for a in 1:3, p in 1:3, b in 1:3, q in 1:3
                    coeff = rc[q, p] * axial[b, a]
                    coeff == 0.0 && continue
                    for col in 1:n, row in 1:n
                        expected2[row, col, p, a] += coeff * orig[row, col, q, b]
                    end
                end
                b_op += maximum(abs, got .- expected2)
                s_op += max(maximum(abs, got), maximum(abs, expected2))
            end
            maximum_residual = max(maximum_residual, b_op)
            limit = atol + rtol * s_op
            (isfinite(b_op) && isfinite(s_op) && b_op <= limit) || throw(
                ArgumentError(
                    "NATIVE_SYMMETRY_COVARIANCE_FAILED: native real-space $(label) whole-domain covariance failed, bound=$(b_op), limit=$(limit), scale=$(s_op)",
                ),
            )
        end
    end
    return maximum_residual
end

# Validate real-space Fourier-coefficient covariance over the whole Brillouin zone with exact derivative bounds up to max_order.
function _validate_real_space_tb_covariance(
    input::RealSpaceTBInput,
    operations;
    max_order::Int = 2,
    atol::Float64 = 1.0e-10,
    rtol::Float64 = 1.0e-8,
)
    max_order >= 0 || throw(ArgumentError("max_order must be nonnegative"))
    geometries = validate_point_orbital_group(input, operations)
    model = input.model
    n = model.num_orbitals
    lattice, centers = point_orbital_geometry(input)
    lt = transpose(lattice)
    fractional = lt \ centers
    coeff_by_r = Dict{NTuple{3, Int}, Matrix{ComplexF64}}()
    for r in 1:model.num_r_vectors
        key = (Int(model.r_vectors[1, r]), Int(model.r_vectors[2, r]), Int(model.r_vectors[3, r]))
        inv_deg = 1.0 / Float64(model.r_degeneracies[r])
        mat = get!(coeff_by_r, key) do
            zeros(ComplexF64, n, n)
        end
        @views mat .+= inv_deg .* model.hamiltonian_r[:, :, r]
    end
    zero_mat = zeros(ComplexF64, n, n)
    maximum_residual = 0.0
    bounds_m = zeros(Float64, max_order + 1)
    scales_m = zeros(Float64, max_order + 1)
    for (operation, geometry) in zip(operations, geometries)
        rf = operation.rotation_fractional
        tf = operation.translation_fractional
        rep = operation.representation
        rt = transpose(geometry.rotation)
        nonzero_entries = Tuple{Int, Int, ComplexF64, NTuple{3, Int}}[]
        for j in 1:n, i in 1:n
            val = rep[i, j]
            abs(val) <= 1.0e-14 && continue
            disp = rf * fractional[:, j] + tf - fractional[:, i]
            shift = (round(Int, disp[1]), round(Int, disp[2]), round(Int, disp[3]))
            push!(nonzero_entries, (i, j, val, shift))
        end
        transformed = Dict{NTuple{3, Int}, Matrix{ComplexF64}}()
        for (r_key, h_r) in coeff_by_r
            rn = (
                rf[1, 1] * r_key[1] + rf[1, 2] * r_key[2] + rf[1, 3] * r_key[3],
                rf[2, 1] * r_key[1] + rf[2, 2] * r_key[2] + rf[2, 3] * r_key[3],
                rf[3, 1] * r_key[1] + rf[3, 2] * r_key[2] + rf[3, 3] * r_key[3],
            )
            for (i, j, dij, sij) in nonzero_entries, (l, m, dlm, slm) in nonzero_entries
                h_jm = operation.antiunitary ? conj(h_r[j, m]) : h_r[j, m]
                contrib = dij * h_jm * conj(dlm)
                abs(contrib) == 0.0 && continue
                target_r =
                    (rn[1] - sij[1] + slm[1], rn[2] - sij[2] + slm[2], rn[3] - sij[3] + slm[3])
                dest = get!(transformed, target_r) do
                    zeros(ComplexF64, n, n)
                end
                dest[i, l] += contrib
            end
        end
        fill!(bounds_m, 0.0)
        fill!(scales_m, 0.0)
        for r_key in union(keys(coeff_by_r), keys(transformed))
            left = get(coeff_by_r, r_key, zero_mat)
            right = get(transformed, r_key, zero_mat)
            diff_r = maximum(abs, left - right)
            scale_r = max(maximum(abs, left), maximum(abs, right))
            r_cart = lt * Float64[r_key[1], r_key[2], r_key[3]]
            r_rot = rt * r_cart
            w_base = max(maximum(abs, r_cart), maximum(abs, r_rot))
            w_pow = 1.0
            for m in 0:max_order
                bounds_m[m + 1] += w_pow * diff_r
                scales_m[m + 1] += w_pow * scale_r
                w_pow *= w_base
            end
        end
        for m in 0:max_order
            b_m = bounds_m[m + 1]
            s_m = scales_m[m + 1]
            maximum_residual = max(maximum_residual, b_m)
            limit_m = atol + rtol * s_m
            (isfinite(b_m) && isfinite(s_m) && b_m <= limit_m) || throw(
                ArgumentError(
                    "NATIVE_SYMMETRY_COVARIANCE_FAILED: native real-space Hamiltonian whole-domain derivative bound failed at order $(m), bound=$(b_m), limit=$(limit_m), scale=$(s_m)",
                ),
            )
        end
        if haskey(input.operators, :spin)
            axial = (operation.antiunitary ? -1 : 1) * det(geometry.rotation) * geometry.rotation
            spin = input.operators.spin
            for a in 1:3
                expected_s0 = sum(axial[b, a] * spin[:, :, b] for b in 1:3)
                spin_by_shift = Dict{NTuple{3, Int}, Matrix{ComplexF64}}()
                for (i, j, dij, sij) in nonzero_entries, (l, m, dlm, slm) in nonzero_entries
                    s_jm = operation.antiunitary ? conj(spin[j, m, a]) : spin[j, m, a]
                    contrib = dij * s_jm * conj(dlm)
                    abs(contrib) == 0.0 && continue
                    ds = (slm[1] - sij[1], slm[2] - sij[2], slm[3] - sij[3])
                    dest = get!(spin_by_shift, ds) do
                        zeros(ComplexF64, n, n)
                    end
                    dest[i, l] += contrib
                end
                b_spin = 0.0
                s_spin = 0.0
                for ds in union(keys(spin_by_shift), ((0, 0, 0),))
                    got_s = get(spin_by_shift, ds, zero_mat)
                    ref_s = ds == (0, 0, 0) ? expected_s0 : zero_mat
                    b_spin += maximum(abs, got_s - ref_s)
                    s_spin += max(maximum(abs, got_s), maximum(abs, ref_s))
                end
                maximum_residual = max(maximum_residual, b_spin)
                limit_s = atol + rtol * s_spin
                (isfinite(b_spin) && isfinite(s_spin) && b_spin <= limit_s) || throw(
                    ArgumentError(
                        "NATIVE_SYMMETRY_COVARIANCE_FAILED: native local-spin whole-domain covariance failed at axis=$(a), bound=$(b_spin), limit=$(limit_s)",
                    ),
                )
            end
        end
    end
    has_explicit_sv = native_spin_velocity_source_kind(input) == :explicit_independent_six_operator
    if has_explicit_sv
        sv_res = _validate_real_space_explicit_spin_velocity_covariance(
            input,
            operations,
            geometries,
            centers;
            atol,
            rtol,
        )
        maximum_residual = max(maximum_residual, sv_res)
    end
    return (
        status = "PASS",
        maximum_absolute_residual = maximum_residual,
        max_order = max_order,
        scope = "whole_domain_real_space_derivative_bounds",
        spin_velocity_checked = has_explicit_sv,
    )
end
