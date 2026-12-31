const RESPONSE_SYMMETRY_QUANTITIES = (
    :shift_current,
    :injection_current,
    :shift_spin_current,
    :injection_spin_current,
    :spin_hall_conductivity,
    :ac_spin_hall_conductivity,
    :linear_optical_response,
    :linear_transport,
    :intrinsic_ahc,
    :orbital_magnetization,
    :second_harmonic_generation,
    :third_harmonic_generation,
    :jerk_current,
    :berry_curvature_dipole_conductivity,
    :berry_curvature_quadrupole_conductivity,
    :berry_curvature,
    :quantum_metric,
    :interband_berry_curvature,
    :interband_quantum_metric,
    :zeeman_interband_berry_curvature,
    :zeeman_interband_quantum_metric,
    :berry_curvature_dipole,
    :berry_curvature_quadrupole,
    :quantum_metric_dipole,
    :quantum_metric_quadrupole,
    :quantum_christoffel_symbol,
    :quantum_hermitian_connection,
    :shift_vector,
    :hermitian_curvature_tensor,
    :triple_phase_product,
    :photon_drag_shift_current,
    :photon_drag_injection_current,
)

# Return the exact rank, axiality, spin axis, time-reversal rule, intrinsic symmetry, and real-only flag for one response quantity.
function _response_symmetry_spec(quantity::Symbol)
    quantity == :shift_current && return (
        rank = 3,
        axial = false,
        spin_axis = 0,
        anti_mode = :swap_last2_plus,
        intrinsic = :none,
        pure_real = false,
    )
    quantity == :injection_current && return (
        rank = 3,
        axial = false,
        spin_axis = 0,
        anti_mode = :swap_last2_minus,
        intrinsic = :none,
        pure_real = false,
    )
    quantity == :shift_spin_current && return (
        rank = 4,
        axial = true,
        spin_axis = 2,
        anti_mode = :swap_last2_minus,
        intrinsic = :none,
        pure_real = false,
    )
    quantity == :injection_spin_current && return (
        rank = 4,
        axial = true,
        spin_axis = 2,
        anti_mode = :swap_last2_plus,
        intrinsic = :none,
        pure_real = false,
    )
    quantity in (:spin_hall_conductivity, :ac_spin_hall_conductivity) && return (
        rank = 3,
        axial = true,
        spin_axis = 3,
        anti_mode = :dual_ic,
        intrinsic = :none,
        pure_real = false,
    )
    quantity == :linear_optical_response && return (
        rank = 2,
        axial = false,
        spin_axis = 0,
        anti_mode = :swap_12_plus,
        intrinsic = :none,
        pure_real = false,
    )
    quantity == :linear_transport && return (
        rank = 2,
        axial = false,
        spin_axis = 0,
        anti_mode = :swap_12_plus,
        intrinsic = :none,
        pure_real = true,
    )
    quantity == :intrinsic_ahc && return (
        rank = 2,
        axial = false,
        spin_axis = 0,
        anti_mode = :t_odd,
        intrinsic = :antisym_12,
        pure_real = true,
    )
    quantity == :orbital_magnetization && return (
        rank = 1,
        axial = true,
        spin_axis = 0,
        anti_mode = :t_odd,
        intrinsic = :none,
        pure_real = true,
    )
    quantity == :second_harmonic_generation && return (
        rank = 3,
        axial = false,
        spin_axis = 0,
        anti_mode = :dual_ic,
        intrinsic = :sym_23,
        pure_real = false,
    )
    quantity == :third_harmonic_generation && return (
        rank = 4,
        axial = false,
        spin_axis = 0,
        anti_mode = :dual_ic,
        intrinsic = :sym_234,
        pure_real = false,
    )
    quantity == :jerk_current && return (
        rank = 4,
        axial = false,
        spin_axis = 0,
        anti_mode = :swap_23_plus,
        intrinsic = :none,
        pure_real = false,
    )
    quantity == :berry_curvature_dipole_conductivity && return (
        rank = 3,
        axial = false,
        spin_axis = 0,
        anti_mode = :t_even,
        intrinsic = :bcdc,
        pure_real = true,
    )
    quantity == :berry_curvature_quadrupole_conductivity && return (
        rank = 4,
        axial = false,
        spin_axis = 0,
        anti_mode = :t_odd,
        intrinsic = :bcqc,
        pure_real = true,
    )
    quantity == :berry_curvature && return (
        rank = 2,
        axial = false,
        spin_axis = 0,
        anti_mode = :t_odd,
        intrinsic = :antisym_12,
        pure_real = true,
    )
    quantity == :quantum_metric && return (
        rank = 2,
        axial = false,
        spin_axis = 0,
        anti_mode = :t_even,
        intrinsic = :sym_12,
        pure_real = true,
    )
    quantity == :interband_berry_curvature && return (
        rank = 2,
        axial = false,
        spin_axis = 0,
        anti_mode = :t_odd,
        intrinsic = :antisym_12,
        pure_real = true,
    )
    quantity == :interband_quantum_metric && return (
        rank = 2,
        axial = false,
        spin_axis = 0,
        anti_mode = :t_even,
        intrinsic = :sym_12,
        pure_real = true,
    )
    quantity == :zeeman_interband_berry_curvature && return (
        rank = 2,
        axial = true,
        spin_axis = 2,
        anti_mode = :t_even,
        intrinsic = :none,
        pure_real = true,
    )
    quantity == :zeeman_interband_quantum_metric && return (
        rank = 2,
        axial = true,
        spin_axis = 2,
        anti_mode = :t_odd,
        intrinsic = :none,
        pure_real = true,
    )
    quantity == :berry_curvature_dipole && return (
        rank = 3,
        axial = false,
        spin_axis = 0,
        anti_mode = :t_even,
        intrinsic = :antisym_12,
        pure_real = true,
    )
    quantity == :berry_curvature_quadrupole && return (
        rank = 4,
        axial = false,
        spin_axis = 0,
        anti_mode = :t_odd,
        intrinsic = :antisym_12_sym_34,
        pure_real = true,
    )
    quantity == :quantum_metric_dipole && return (
        rank = 3,
        axial = false,
        spin_axis = 0,
        anti_mode = :t_odd,
        intrinsic = :sym_12,
        pure_real = true,
    )
    quantity == :quantum_metric_quadrupole && return (
        rank = 4,
        axial = false,
        spin_axis = 0,
        anti_mode = :t_even,
        intrinsic = :sym_12_sym_34,
        pure_real = true,
    )
    quantity == :quantum_christoffel_symbol && return (
        rank = 3,
        axial = false,
        spin_axis = 0,
        anti_mode = :t_odd,
        intrinsic = :none,
        pure_real = true,
    )
    quantity == :quantum_hermitian_connection && return (
        rank = 3,
        axial = false,
        spin_axis = 0,
        anti_mode = :dual_ci,
        intrinsic = :none,
        pure_real = false,
    )
    quantity == :shift_vector && return (
        rank = 3,
        axial = false,
        spin_axis = 0,
        anti_mode = :dual_ic,
        intrinsic = :none,
        pure_real = false,
    )
    quantity == :hermitian_curvature_tensor && return (
        rank = 4,
        axial = false,
        spin_axis = 0,
        anti_mode = :swap_12_minus,
        intrinsic = :none,
        pure_real = false,
    )
    quantity == :triple_phase_product && return (
        rank = 3,
        axial = false,
        spin_axis = 0,
        anti_mode = :dual_ic,
        intrinsic = :none,
        pure_real = false,
    )
    quantity == :photon_drag_shift_current && return (
        rank = 3,
        axial = false,
        spin_axis = 0,
        anti_mode = :swap_last2_plus,
        intrinsic = :none,
        pure_real = false,
    )
    quantity == :photon_drag_injection_current && return (
        rank = 3,
        axial = false,
        spin_axis = 0,
        anti_mode = :swap_last2_minus,
        intrinsic = :none,
        pure_real = false,
    )
    throw(ArgumentError("response symmetry is not defined for quantity=$(quantity)"))
end

"""Return the antiunitary sign of a final response tensor under its defined action rule."""
function response_symmetry_sign(quantity::Symbol; component_part::Symbol = :real)
    spec = _response_symmetry_spec(quantity)
    mode = spec.anti_mode
    mode in (:swap_last2_plus, :swap_12_plus, :swap_23_plus, :t_even) && return 1.0
    mode in (:swap_last2_minus, :swap_12_minus, :t_odd) && return -1.0
    if mode == :dual_ic
        return component_part in (:real, :i_type, :even) ? 1.0 : -1.0
    elseif mode == :dual_ci
        return component_part in (:real, :c_type, :odd) ? -1.0 : 1.0
    end
    throw(ArgumentError("response symmetry is not defined for quantity=$(quantity)"))
end

# Return per-axis dimension bounds for one response symmetry quantity.
function _response_symmetry_axis_limits(quantity::Symbol, spatial_dimension::Integer)
    dimension = Int(spatial_dimension)
    dimension in 1:3 || throw(ArgumentError("spatial_dimension must be in 1:3"))
    spec = _response_symmetry_spec(quantity)
    return ntuple(axis -> axis == spec.spin_axis ? 3 : dimension, spec.rank)
end

"""
Cartesian tuples follow the historical result-column order: the rightmost
tensor index varies fastest.
"""
function response_component_tuples(quantity::Symbol, spatial_dimension::Integer)
    limits = _response_symmetry_axis_limits(quantity, spatial_dimension)
    rank = length(limits)
    if rank == 1
        return Tuple{Int}[(a,) for a in 1:limits[1]]
    elseif rank == 2
        return Tuple{Int, Int}[(a, b) for a in 1:limits[1] for b in 1:limits[2]]
    elseif rank == 3
        return Tuple{Int, Int, Int}[
            (a, b, c) for a in 1:limits[1] for b in 1:limits[2] for c in 1:limits[3]
        ]
    elseif rank == 4
        return Tuple{Int, Int, Int, Int}[
            (a, b, c, d) for a in 1:limits[1] for b in 1:limits[2] for c in 1:limits[3] for
            d in 1:limits[4]
        ]
    end
    throw(ArgumentError("unsupported response tensor rank $(rank)"))
end

"""
Return compact Cartesian labels in the historical result-column order.
"""
function response_component_labels(quantity::Symbol, spatial_dimension::Integer)
    axes = ("x", "y", "z")
    return [
        join(axes[index] for index in component) for
        component in response_component_tuples(quantity, spatial_dimension)
    ]
end

# Construct the orthogonal projector onto a quantity's intrinsic index-permutation subspace.
function _response_intrinsic_symmetry_projector(quantity::Symbol, spatial_dimension::Integer)
    spec = _response_symmetry_spec(quantity)
    components = response_component_tuples(quantity, spatial_dimension)
    n = length(components)
    spec.intrinsic == :none && return Matrix{Float64}(I, n, n)
    idx = Dict(c => i for (i, c) in enumerate(components))
    P = zeros(Float64, n, n)
    if spec.intrinsic == :antisym_12
        for (i, c) in enumerate(components)
            swapped = (c[2], c[1], c[3:end]...)
            P[i, i] += 0.5
            P[i, idx[swapped]] -= 0.5
        end
    elseif spec.intrinsic == :sym_12
        for (i, c) in enumerate(components)
            swapped = (c[2], c[1], c[3:end]...)
            P[i, i] += 0.5
            P[i, idx[swapped]] += 0.5
        end
    elseif spec.intrinsic == :sym_23
        for (i, (a, b, c)) in enumerate(components)
            P[i, i] += 0.5
            P[i, idx[(a, c, b)]] += 0.5
        end
    elseif spec.intrinsic == :sym_234
        for (i, (p, c, b, a)) in enumerate(components)
            for (x, y, z) in ((c, b, a), (c, a, b), (b, c, a), (b, a, c), (a, c, b), (a, b, c))
                P[i, idx[(p, x, y, z)]] += 1.0 / 6.0
            end
        end
    elseif spec.intrinsic == :antisym_12_sym_34
        for (i, (a, b, c, d)) in enumerate(components)
            for (p1, p2, s12) in ((a, b, 1.0), (b, a, -1.0)), (p3, p4) in ((c, d), (d, c))
                P[i, idx[(p1, p2, p3, p4)]] += 0.25 * s12
            end
        end
    elseif spec.intrinsic == :sym_12_sym_34
        for (i, (a, b, c, d)) in enumerate(components)
            for (p1, p2) in ((a, b), (b, a)), (p3, p4) in ((c, d), (d, c))
                P[i, idx[(p1, p2, p3, p4)]] += 0.25
            end
        end
    elseif spec.intrinsic == :bcdc
        # Symmetrize field indices (1,2) and project out the totally symmetric cyclic-sum component.
        for (i, (b, c, a)) in enumerate(components)
            P[i, idx[(b, c, a)]] += 0.5
            P[i, idx[(c, b, a)]] += 0.5
            for (x, y, z) in ((b, c, a), (b, a, c), (c, b, a), (c, a, b), (a, b, c), (a, c, b))
                P[i, idx[(x, y, z)]] -= 1.0 / 6.0
            end
        end
    elseif spec.intrinsic == :bcqc
        # Symmetrize field indices (1,2,3) and project out the totally symmetric cyclic-sum component.
        perms3(x, y, z) = ((x, y, z), (x, z, y), (y, x, z), (y, z, x), (z, x, y), (z, y, x))
        for (i, (b, c, d, a)) in enumerate(components)
            for (x, y, z) in perms3(b, c, d)
                P[i, idx[(x, y, z, a)]] += 1.0 / 6.0
            end
            for (w, rest) in ((b, (c, d, a)), (c, (b, d, a)), (d, (b, c, a)), (a, (b, c, d)))
                for (x, y, z) in perms3(rest...)
                    P[i, idx[(w, x, y, z)]] -= 1.0 / 24.0
                end
            end
        end
    else
        throw(ArgumentError("unsupported intrinsic symmetry $(spec.intrinsic)"))
    end
    P[abs.(P) .< 1.0e-15] .= 0.0
    return P
end

"""
Construct the real orthogonal matrix acting on a response tensor under one magnetic point-group operation.

Polar axes transform by `R`, axial/spin axes by `det(R) * R`. Antiunitary
operations apply the quantity's exact time-reversal sign and index-exchange rule
(Onsager reciprocity for linear conductivity, optical-field swap for photogalvanic/jerk
tensors, or i-type/c-type parity split for harmonic tensors) without extra complex conjugation.
"""
function response_symmetry_action_matrix(
    quantity::Symbol,
    spatial_dimension::Integer,
    rotation_cartesian::AbstractMatrix{<:Real},
    antiunitary::Bool,
    ;
    component_part::Symbol = :real,
)
    component_part in (:real, :imaginary, :i_type, :c_type, :even, :odd) || throw(
        ArgumentError("component_part must be :real, :imaginary, :i_type, :c_type, :even, or :odd"),
    )
    dimension = Int(spatial_dimension)
    size(rotation_cartesian) == (3, 3) ||
        throw(ArgumentError("rotation_cartesian must have size (3, 3)"))
    rotation = Matrix{Float64}(rotation_cartesian)
    all(isfinite, rotation) || throw(ArgumentError("rotation_cartesian is non-finite"))
    orthogonality_residual = maximum(abs, rotation' * rotation - Matrix{Float64}(I, 3, 3))
    if orthogonality_residual > 1.0e-8
        @warn "rotation_cartesian orthogonality residual $(orthogonality_residual) " *
              "exceeds warning threshold 1.0e-8; raw rotation retained"
    end
    if dimension < 3
        maximum(abs, rotation[1:dimension, (dimension + 1):3]; init = 0.0) <= 1.0e-10 || throw(
            ArgumentError(
                "point-group operation rotates the active Cartesian subspace out of itself",
            ),
        )
        maximum(abs, rotation[(dimension + 1):3, 1:dimension]; init = 0.0) <= 1.0e-10 || throw(
            ArgumentError(
                "point-group operation rotates the active Cartesian subspace out of itself",
            ),
        )
    end
    spec = _response_symmetry_spec(quantity)
    components = response_component_tuples(quantity, dimension)
    ncomp = length(components)
    action = zeros(Float64, ncomp, ncomp)
    anti_sign = antiunitary ? response_symmetry_sign(quantity; component_part) : 1.0
    det_r = det(rotation)
    axial_factor = spec.axial ? det_r : 1.0
    rank = spec.rank
    mode = spec.anti_mode
    if rank == 1
        for (row, (a,)) in enumerate(components), (col, (A,)) in enumerate(components)
            action[row, col] = anti_sign * axial_factor * rotation[a, A]
        end
    elseif rank == 2
        swap12 = antiunitary && mode == :swap_12_plus
        for (row, (a, b)) in enumerate(components)
            oa, ob = swap12 ? (b, a) : (a, b)
            for (col, (A, B)) in enumerate(components)
                action[row, col] = anti_sign * axial_factor * rotation[oa, A] * rotation[ob, B]
            end
        end
    elseif rank == 3
        swap23 = antiunitary && mode in (:swap_last2_plus, :swap_last2_minus)
        for (row, (a, b, c)) in enumerate(components)
            ob, oc = swap23 ? (c, b) : (b, c)
            for (col, (A, B, C)) in enumerate(components)
                action[row, col] =
                    anti_sign * axial_factor * rotation[a, A] * rotation[ob, B] * rotation[oc, C]
            end
        end
    elseif rank == 4
        swap34 = antiunitary && mode in (:swap_last2_plus, :swap_last2_minus)
        swap23 = antiunitary && mode == :swap_23_plus
        swap12 = antiunitary && mode == :swap_12_minus
        for (row, (a, b, c, d)) in enumerate(components)
            oa, ob, oc, od =
                swap34 ? (a, b, d, c) : swap23 ? (a, c, b, d) : swap12 ? (b, a, c, d) : (a, b, c, d)
            for (col, (A, B, C, D)) in enumerate(components)
                action[row, col] =
                    anti_sign *
                    axial_factor *
                    rotation[oa, A] *
                    rotation[ob, B] *
                    rotation[oc, C] *
                    rotation[od, D]
            end
        end
    end
    action[abs.(action) .< 1.0e-15] .= 0.0
    return action
end

"""Average final-tensor action matrices over a validated point group and apply intrinsic index symmetry."""
function response_symmetry_projector(
    quantity::Symbol,
    spatial_dimension::Integer,
    operations;
    component_part::Symbol = :real,
)
    isempty(operations) && throw(ArgumentError("at least one point-group operation is required"))
    component_count = length(response_component_tuples(quantity, spatial_dimension))
    projector = zeros(Float64, component_count, component_count)
    for operation in operations
        rotation =
            hasproperty(operation, :rotation_cartesian) ?
            getproperty(operation, :rotation_cartesian) : operation[1]
        antiunitary =
            hasproperty(operation, :antiunitary) ? Bool(getproperty(operation, :antiunitary)) :
            Bool(operation[2])
        projector .+= response_symmetry_action_matrix(
            quantity,
            spatial_dimension,
            rotation,
            antiunitary;
            component_part,
        )
    end
    projector ./= length(operations)
    intrinsic = _response_intrinsic_symmetry_projector(quantity, spatial_dimension)
    if _response_symmetry_spec(quantity).intrinsic != :none
        projector = intrinsic * projector * intrinsic
    end
    for idx in eachindex(projector)
        abs(projector[idx]) < 1.0e-15 && (projector[idx] = 0.0)
    end
    return projector
end

"""
Deterministic twice-modified Gram--Schmidt of projected Cartesian columns.
"""
function response_symmetry_basis(projector::AbstractMatrix{<:Real}; tolerance::Real = 1.0e-12)
    rows, columns = size(projector)
    rows == columns || throw(ArgumentError("response projector must be square"))
    threshold = Float64(tolerance)
    threshold > 0.0 || throw(ArgumentError("basis tolerance must be positive"))
    # A mathematically exact group projector has eigenvalues only at zero and
    # one. Repeated Gram--Schmidt on nearly dependent projected coordinate
    # columns can amplify roundoff above a literal 1e-12 and invent an extra
    # basis vector. Use a scale-aware numerical-rank floor while retaining the
    # deterministic projected-column ordering and sign convention.
    rank_threshold = max(threshold, sqrt(eps(Float64)) * max(opnorm(projector), 1.0))
    vectors = Vector{Vector{Float64}}()
    for column in 1:columns
        candidate = Vector{Float64}(@view projector[:, column])
        for _ in 1:2, basis_vector in vectors
            candidate .-= dot(basis_vector, candidate) .* basis_vector
        end
        magnitude = norm(candidate)
        magnitude > rank_threshold || continue
        candidate ./= magnitude
        first_nonzero = findfirst(value -> abs(value) > rank_threshold, candidate)
        first_nonzero === nothing && continue
        candidate[first_nonzero] < 0.0 && (candidate .*= -1.0)
        push!(vectors, candidate)
    end
    basis = isempty(vectors) ? zeros(Float64, rows, 0) : hcat(vectors...)
    for idx in eachindex(basis)
        abs(basis[idx]) < 1.0e-15 && (basis[idx] = 0.0)
    end
    reconstruction_residual = maximum(abs, basis * transpose(basis) - projector)
    reconstruction_residual <= 10rank_threshold || throw(
        ArgumentError(
            "response symmetry basis does not reconstruct its projector; residual=$(reconstruction_residual)",
        ),
    )
    return basis
end

"""Extract exact/simple relations and the full `X = P*X` contract."""
function response_symmetry_relations(
    quantity::Symbol,
    spatial_dimension::Integer,
    projector::AbstractMatrix{<:Real};
    tolerance::Real = 1.0e-10,
)
    labels = response_component_labels(quantity, spatial_dimension)
    n = length(labels)
    size(projector) == (n, n) ||
        throw(ArgumentError("projector dimension disagrees with response tensor"))
    p = Matrix{Float64}(projector)
    threshold = Float64(tolerance)
    forbidden = String[]
    equal = Tuple{String, String}[]
    opposite = Tuple{String, String}[]
    for index in 1:n
        row_norm_sq = 0.0
        for col in 1:n
            v = p[index, col]
            row_norm_sq += v * v
        end
        sqrt(row_norm_sq) <= threshold && push!(forbidden, labels[index])
    end
    for left in 1:n, right in (left + 1):n
        diff_sq = 0.0
        sum_sq = 0.0
        for col in 1:n
            vl = p[left, col]
            vr = p[right, col]
            d = vl - vr
            s = vl + vr
            diff_sq += d * d
            sum_sq += s * s
        end
        sqrt(diff_sq) <= threshold && push!(equal, (labels[left], labels[right]))
        sqrt(sum_sq) <= threshold && push!(opposite, (labels[left], labels[right]))
    end
    constraint = Matrix{Float64}(I, n, n) - p
    for idx in eachindex(constraint)
        abs(constraint[idx]) < 1.0e-14 && (constraint[idx] = 0.0)
    end
    return (
        labels = labels,
        forbidden = forbidden,
        equal = equal,
        opposite = opposite,
        constraint_matrix = constraint,
    )
end

"""Project every energy slice through a deterministic invariant basis in place."""
function project_response_symmetry!(
    tensor::Array{ComplexF64},
    quantity::Symbol,
    spatial_dimension::Integer,
    basis::AbstractMatrix{<:Real},
)
    components = response_component_tuples(quantity, spatial_dimension)
    size(basis, 1) == length(components) ||
        throw(ArgumentError("basis row count disagrees with response tensor"))
    expected_axes = _response_symmetry_axis_limits(quantity, spatial_dimension)
    size(tensor)[2:end] == expected_axes || throw(
        ArgumentError("response tensor axes $(size(tensor)[2:end]) disagree with $(expected_axes)"),
    )
    basis_f64 = basis isa Matrix{Float64} ? basis : Matrix{Float64}(basis)
    raw = zeros(ComplexF64, length(components))
    coefficients = zeros(ComplexF64, size(basis_f64, 2))
    projected = similar(raw)
    for energy_index in axes(tensor, 1)
        for (index, component) in enumerate(components)
            raw[index] = tensor[(energy_index, component...)...]
        end
        mul!(coefficients, transpose(basis_f64), raw)
        mul!(projected, basis_f64, coefficients)
        for (index, component) in enumerate(components)
            tensor[(energy_index, component...)...] = projected[index]
        end
    end
    return tensor
end
