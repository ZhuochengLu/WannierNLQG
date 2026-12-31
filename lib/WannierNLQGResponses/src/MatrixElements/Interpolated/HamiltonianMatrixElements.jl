"""
Rotate each eigenvector column so its largest-magnitude entry is real and nonnegative; return the same matrix.

Resolve magnitude ties by first occurrence and leave all-zero columns unchanged. This fixes column phases, not mixing within degenerate subspaces.
"""
function canonicalize_eigenvectors!(eigenvectors::Matrix{ComplexF64})
    @inbounds for column in axes(eigenvectors, 2)
        pivot = first(axes(eigenvectors, 1))
        pivot_magnitude = abs(eigenvectors[pivot, column])
        for row in (pivot + 1):last(axes(eigenvectors, 1))
            magnitude = abs(eigenvectors[row, column])
            if magnitude > pivot_magnitude
                pivot = row
                pivot_magnitude = magnitude
            end
        end
        if pivot_magnitude > 0.0
            phase = conj(eigenvectors[pivot, column]) / pivot_magnitude
            for row in axes(eigenvectors, 1)
                eigenvectors[row, column] *= phase
            end
        end
    end
    return eigenvectors
end

# Fill `exp(2pi*i*R.k)/R_degeneracy` for the model's R vectors and fractional reciprocal point.
function _prepare_fourier_factors!(
    fourier_factors::Vector{ComplexF64},
    model::AbstractResponseModel,
    kpoint::AbstractVector{<:Real},
)
    length(kpoint) == 3 ||
        throw(DimensionMismatch("kpoint must have length 3; got $(length(kpoint))"))
    nr = model.num_r_vectors
    rv = model.r_vectors
    deg = model.r_degeneracies
    Base.require_one_based_indexing(fourier_factors, kpoint, rv, deg)
    size(rv, 1) == 3 && size(rv, 2) >= nr ||
        throw(DimensionMismatch("r_vectors size $(size(rv)) incompatible with num_r_vectors=$(nr)"))
    length(deg) >= nr ||
        throw(DimensionMismatch("r_degeneracies length $(length(deg)) < num_r_vectors=$(nr)"))
    length(fourier_factors) >= nr || throw(
        DimensionMismatch(
            "fourier_factors length $(length(fourier_factors)) < num_r_vectors=$(nr)",
        ),
    )
    k1 = Float64(kpoint[1])
    k2 = Float64(kpoint[2])
    k3 = Float64(kpoint[3])
    twopi = 2.0 * pi
    @inbounds for r_vector_index in 1:nr
        phase = rv[1, r_vector_index] * k1 + rv[2, r_vector_index] * k2 + rv[3, r_vector_index] * k3
        fourier_factors[r_vector_index] = cis(twopi * phase) / deg[r_vector_index]
    end
    return fourier_factors
end

# Unwrap contiguous column-major ComplexF64 storage (Array, ReshapedArray, contiguous 1D
# UnitRange SubArray, and non-reshaped ReinterpretArray over Vector{UInt8}/Vector{Float64})
# into `(linear_complex_source, elem_offset)` so direct Fourier contractions dispatch
# identically across :mmap (even when unaligned), :buffered, :legacy, and :mpi_node_shared.
function _direct_fourier_contiguous_storage(src::AbstractArray{ComplexF64}, nv::Int, nr::Int)
    total = Base.checked_mul(nv, nr)
    length(src) == total || return nothing
    cur::Any = src
    elem_offset = 0
    while true
        if cur isa Array{ComplexF64}
            Base.checked_add(elem_offset, total) <= length(cur) || return nothing
            return (cur, elem_offset)
        elseif cur isa Base.ReshapedArray{ComplexF64}
            cur = parent(cur)
        elseif cur isa SubArray{ComplexF64, 1, <:Any, Tuple{UnitRange{Int}}, true}
            idx = parentindices(cur)[1]
            elem_offset = Base.checked_add(elem_offset, first(idx) - 1)
            elem_offset >= 0 || return nothing
            cur = parent(cur)
        elseif cur isa Base.ReinterpretArray{ComplexF64, 1, UInt8, Vector{UInt8}, false} ||
               cur isa Base.ReinterpretArray{
                   ComplexF64,
                   1,
                   UInt8,
                   SubArray{UInt8, 1, Vector{UInt8}, Tuple{UnitRange{Int}}, true},
                   false,
               } ||
               cur isa Base.ReinterpretArray{ComplexF64, 1, Float64, Vector{Float64}, false} ||
               cur isa Base.ReinterpretArray{
                   ComplexF64,
                   1,
                   Float64,
                   SubArray{Float64, 1, Vector{Float64}, Tuple{UnitRange{Int}}, true},
                   false,
               }
            Base.checked_add(elem_offset, total) <= length(cur) || return nothing
            return (cur, elem_offset)
        else
            return nothing
        end
    end
end

# Type-specialized stride-1 exact-R-order contraction loop shared across Array, 4D sliced Array,
# and ReinterpretArray views so serial (:mmap/:legacy) and MPI (:mpi_node_shared) match bit-for-bit.
function _fourier_linear_simd!(
    dest_v::AbstractVector{ComplexF64},
    linear_src,
    elem_offset::Int,
    r_stride::Int,
    fourier_factors::Vector{ComplexF64},
    nv::Int,
    nr::Int,
)
    @inbounds for r in 1:nr
        f = fourier_factors[r]
        fr = real(f)
        fi = imag(f)
        base = elem_offset + (r - 1) * r_stride
        @simd for v in 1:nv
            s = linear_src[base + v]
            sr = real(s)
            si = imag(s)
            c = dest_v[v]
            dest_v[v] = ComplexF64(real(c) + (fr * sr - fi * si), imag(c) + (fr * si + fi * sr))
        end
    end
    return dest_v
end

# Contract one trailing-R input operator component with exact-R-order SIMD summation for
# bit-for-bit parity across :mmap, :buffered, :legacy, and :mpi_node_shared storage layouts.
function _direct_fourier_input_component!(
    dest::AbstractMatrix{ComplexF64},
    src::AbstractArray{ComplexF64},
    fourier_factors::Vector{ComplexF64},
)
    Base.require_one_based_indexing(dest, src, fourier_factors)
    nr = length(fourier_factors)
    expected_shape = (size(dest)..., nr)
    size(src) == expected_shape || throw(
        DimensionMismatch(
            "Direct Fourier source shape $(size(src)) != expected $(expected_shape).",
        ),
    )
    (Base.mightalias(dest, src) || Base.mightalias(dest, fourier_factors)) &&
        throw(ArgumentError("Direct Fourier destination must not alias source or fourier_factors."))
    isempty(dest) && return dest
    fill!(dest, COMPLEX_ZERO)
    nr == 0 && return dest
    nv = length(dest)
    contig = _direct_fourier_contiguous_storage(src, nv, nr)
    if contig !== nothing
        linear_src, elem_offset = contig
        _fourier_linear_simd!(vec(dest), linear_src, elem_offset, nv, fourier_factors, nv, nr)
        return dest
    end
    src_mat = reshape(src, nv, nr)
    dest_vec = vec(dest)
    @inbounds for r_vector_index in 1:nr
        f = fourier_factors[r_vector_index]
        fr = real(f)
        fi = imag(f)
        for value_index in 1:nv
            s = src_mat[value_index, r_vector_index]
            sr = real(s)
            si = imag(s)
            c = dest_vec[value_index]
            dest_vec[value_index] =
                ComplexF64(real(c) + (fr * sr - fi * si), imag(c) + (fr * si + fi * sr))
        end
    end
    return dest
end

# Contract a worker-private trailing-R Array against Fourier factors via zero-copy BLAS GEMV.
function _direct_fourier_gemv!(
    dest::AbstractArray{ComplexF64},
    src::AbstractArray{ComplexF64},
    fourier_factors::Vector{ComplexF64},
)
    Base.require_one_based_indexing(dest, src, fourier_factors)
    nr = length(fourier_factors)
    nv = length(dest)
    expected_shape = (size(dest)..., nr)
    valid_shape =
        size(src) == expected_shape || (ndims(src) == 2 && size(src, 1) == nv && size(src, 2) == nr)
    valid_shape || throw(
        DimensionMismatch(
            "Direct Fourier GEMV source shape $(size(src)) != expected $(expected_shape) or ($(nv), $(nr)).",
        ),
    )
    (Base.mightalias(dest, src) || Base.mightalias(dest, fourier_factors)) && throw(
        ArgumentError("Direct Fourier GEMV destination must not alias source or fourier_factors."),
    )
    isempty(dest) && return dest
    if nr == 0
        fill!(dest, COMPLEX_ZERO)
        return dest
    end
    if dest isa StridedArray{ComplexF64} && stride(dest, 1) == 1
        if src isa StridedMatrix{ComplexF64} && size(src, 1) == nv && size(src, 2) == nr
            mul!(vec(dest), src, fourier_factors)
            return dest
        elseif src isa Array{ComplexF64} && length(src) == Base.checked_mul(nv, nr)
            mul!(vec(dest), reshape(src, nv, nr), fourier_factors)
            return dest
        end
    end
    fill!(dest, COMPLEX_ZERO)
    src_mat = reshape(src, nv, nr)
    dest_vec = vec(dest)
    @inbounds for r_vector_index in 1:nr
        factor = fourier_factors[r_vector_index]
        for value_index in 1:nv
            dest_vec[value_index] += factor * src_mat[value_index, r_vector_index]
        end
    end
    return dest
end

# Zero and fill the Wannier-gauge Hamiltonian by contracting real-space blocks in exact R order.
# Retaining exact R-order summation for H(k) alone guarantees bit-for-bit parity with the baseline
# eigensystem input on near-degenerate SOC crossings while vectorizing stride-1 across orbital pairs.
function _fourier_hamiltonian!(
    hamiltonian_wannier::Matrix{ComplexF64},
    fourier_factors::Vector{ComplexF64},
    model::AbstractResponseModel,
)
    Base.require_one_based_indexing(hamiltonian_wannier, fourier_factors)
    n = model.num_orbitals
    nr = model.num_r_vectors
    size(hamiltonian_wannier) == (n, n) || throw(
        DimensionMismatch(
            "hamiltonian_wannier size $(size(hamiltonian_wannier)) != (num_orbitals=$(n), num_orbitals=$(n))",
        ),
    )
    length(fourier_factors) >= nr || throw(
        DimensionMismatch(
            "fourier_factors length $(length(fourier_factors)) < num_r_vectors=$(nr)",
        ),
    )
    if nr > 0
        H_r_check = model.hamiltonian_r
        Base.require_one_based_indexing(H_r_check)
        size(H_r_check) == (n, n, nr) || throw(
            DimensionMismatch(
                "hamiltonian_r size $(size(H_r_check)) != (num_orbitals=$(n), num_orbitals=$(n), num_r_vectors=$(nr))",
            ),
        )
    end
    isempty(hamiltonian_wannier) && return hamiltonian_wannier
    fill!(hamiltonian_wannier, COMPLEX_ZERO)
    nr == 0 && return hamiltonian_wannier
    H_r = model.hamiltonian_r
    nv = length(hamiltonian_wannier)
    contig = _direct_fourier_contiguous_storage(H_r, nv, nr)
    if contig !== nothing
        linear_src, elem_offset = contig
        _fourier_linear_simd!(
            vec(hamiltonian_wannier),
            linear_src,
            elem_offset,
            nv,
            fourier_factors,
            nv,
            nr,
        )
        return hamiltonian_wannier
    end
    @inbounds for r_vector_index in 1:nr
        factor = fourier_factors[r_vector_index]
        for orbital_column in 1:model.num_orbitals
            for orbital_row in 1:model.num_orbitals
                hamiltonian_wannier[orbital_row, orbital_column] +=
                    factor * H_r[orbital_row, orbital_column, r_vector_index]
            end
        end
    end
    return hamiltonian_wannier
end

# Write `U' * input * U` into `output`, using the supplied eigensystem and multiplication scratch; return `output`.
function transform_to_hamiltonian_gauge!(
    output::AbstractMatrix{ComplexF64},
    spectrum::KPointSpectrum,
    input::AbstractMatrix{ComplexF64},
    temporary::AbstractMatrix{ComplexF64},
)
    # Keep the backend's signed-zero, nonfinite, and strided multiplication semantics.
    mul!(temporary, spectrum.eigenvectors_adjoint, input)
    mul!(output, temporary, spectrum.eigenvectors)
    return output
end

# Convert one integer R vector through the model's row-stored lattice into a Cartesian displacement tuple.
function _r_vector_cartesian(model::AbstractResponseModel, r_vector_index::Int)
    r1 = model.r_vectors[1, r_vector_index]
    r2 = model.r_vectors[2, r_vector_index]
    r3 = model.r_vectors[3, r_vector_index]
    return (
        r1 * model.lattice[1, 1] + r2 * model.lattice[2, 1] + r3 * model.lattice[3, 1],
        r1 * model.lattice[1, 2] + r2 * model.lattice[2, 2] + r3 * model.lattice[3, 2],
        r1 * model.lattice[1, 3] + r2 * model.lattice[2, 3] + r3 * model.lattice[3, 3],
    )
end

"""
Fill required Cartesian Hamiltonian gradient/Hessian R blocks using `i*displacement*H_R` and `-displacement_a*displacement_b*H_R`.

Displacements follow the plan's Wannier-center convention and lattice length unit; mutate only selected compact channels of supplied scratch.

Prepare hamiltonian real space in place.
"""
function prepare_hamiltonian_real_space!(
    scratch::HamiltonianMatrixScratch,
    model::AbstractResponseModel,
    plan::MatrixElementPlan,
    ;
    scratch_workspace::MatrixElementScratch,
)
    gradient = scratch.gradient_real_space
    hessian = scratch.hessian_real_space
    spatial_dimension = plan.spatial_dimension
    if gradient !== nothing
        for direction in 1:spatial_dimension
            _axis_required(plan, HAMILTONIAN_DERIVATIVES, direction) || continue
            channel = _axis_channel(plan, HAMILTONIAN_DERIVATIVES, direction)
            fill!(@view(gradient[:, :, channel, :]), COMPLEX_ZERO)
        end
    end
    if hessian !== nothing
        for first_direction in 1:spatial_dimension,
            second_direction in first_direction:spatial_dimension

            _hessian_pair_required(plan, first_direction, second_direction) || continue
            channel = _hessian_channel(plan, first_direction, second_direction)
            fill!(@view(hessian[:, :, channel, :]), COMPLEX_ZERO)
        end
    end
    @inbounds for r_vector_index in 1:model.num_r_vectors
        r_cartesian = _r_vector_cartesian(model, r_vector_index)
        for orbital_column in 1:model.num_orbitals
            for orbital_row in 1:model.num_orbitals
                hopping = model.hamiltonian_r[orbital_row, orbital_column, r_vector_index]
                for first_direction in 1:spatial_dimension
                    first_displacement = _convention_displacement_component(
                        r_cartesian,
                        first_direction,
                        orbital_row,
                        orbital_column,
                        scratch_workspace,
                        plan,
                    )
                    if gradient !== nothing &&
                       _axis_required(plan, HAMILTONIAN_DERIVATIVES, first_direction)
                        channel = _axis_channel(plan, HAMILTONIAN_DERIVATIVES, first_direction)
                        gradient[orbital_row, orbital_column, channel, r_vector_index] =
                            1.0im * first_displacement * hopping
                    end
                    if hessian !== nothing
                        for second_direction in first_direction:spatial_dimension
                            _hessian_pair_required(plan, first_direction, second_direction) ||
                                continue
                            channel = _hessian_channel(plan, first_direction, second_direction)
                            second_displacement = _convention_displacement_component(
                                r_cartesian,
                                second_direction,
                                orbital_row,
                                orbital_column,
                                scratch_workspace,
                                plan,
                            )
                            hessian[orbital_row, orbital_column, channel, r_vector_index] =
                                -first_displacement * second_displacement * hopping
                        end
                    end
                end
            end
        end
    end
    return scratch
end

# Validate all allocated orthogonal workspace buffers before any state mutation or @inbounds writes.
function _validate_orthogonal_workspace_compatibility(
    workspace::MatrixElementWorkspace,
    model::AbstractResponseModel,
)
    n = model.num_orbitals
    nr = model.num_r_vectors
    scratch = workspace.scratch
    data = workspace.data
    length(data.spectrum.energies) == n || throw(
        DimensionMismatch(
            "Workspace orbital count $(length(data.spectrum.energies)) != model.num_orbitals=$(n); rebuild MatrixElementWorkspace for the new model.",
        ),
    )
    size(scratch.hamiltonian_wannier) == (n, n) &&
    size(scratch.matrix_temporary) == (n, n) &&
    size(scratch.wannier_centers_cartesian) == (3, n) &&
    size(scratch.wannier_centers_fractional) == (3, n) &&
    length(scratch.center_phase_factors) == n &&
    scratch.hermitian_spectrum_workspace.n == n || throw(
        DimensionMismatch(
            "Workspace orbital scratch buffers do not match model.num_orbitals=$(n); rebuild MatrixElementWorkspace for the new model.",
        ),
    )
    if !(model isa AnalyticKModel)
        Base.require_one_based_indexing(model.r_vectors, model.r_degeneracies)
        if nr > 0
            Base.require_one_based_indexing(model.hamiltonian_r)
            size(model.hamiltonian_r) == (n, n, nr) || throw(
                DimensionMismatch(
                    "hamiltonian_r size $(size(model.hamiltonian_r)) != (num_orbitals=$(n), num_orbitals=$(n), num_r_vectors=$(nr))",
                ),
            )
            model.position_r isa AbstractArray && Base.require_one_based_indexing(model.position_r)
        end
        length(data.fourier_factors) == nr && length(scratch.fourier_factors) == nr || throw(
            DimensionMismatch(
                "Workspace Fourier-factor length $(length(data.fourier_factors)) != model.num_r_vectors=$(nr); rebuild MatrixElementWorkspace for the new model.",
            ),
        )
        if scratch.hamiltonian !== nothing
            gr = scratch.hamiltonian.gradient_real_space
            if gr !== nothing
                size(gr, 1) == n && size(gr, 2) == n && size(gr, 4) == nr || throw(
                    DimensionMismatch(
                        "Workspace Hamiltonian gradient scratch size $(size(gr)) incompatible with (num_orbitals=$(n), num_r_vectors=$(nr)); rebuild MatrixElementWorkspace.",
                    ),
                )
            end
            hr = scratch.hamiltonian.hessian_real_space
            if hr !== nothing
                size(hr, 1) == n && size(hr, 2) == n && size(hr, 4) == nr || throw(
                    DimensionMismatch(
                        "Workspace Hamiltonian Hessian scratch size $(size(hr)) incompatible with (num_orbitals=$(n), num_r_vectors=$(nr)); rebuild MatrixElementWorkspace.",
                    ),
                )
            end
        end
        if scratch.position !== nothing
            pg = scratch.position.gradient_real_space
            if pg !== nothing
                size(pg, 1) == n && size(pg, 2) == n && size(pg, 4) == nr || throw(
                    DimensionMismatch(
                        "Workspace position gradient scratch size $(size(pg)) incompatible with (num_orbitals=$(n), num_r_vectors=$(nr)); rebuild MatrixElementWorkspace.",
                    ),
                )
            end
            cr = scratch.position.curl_real_space
            if cr !== nothing
                size(cr, 1) == n && size(cr, 2) == n && size(cr, 4) == nr || throw(
                    DimensionMismatch(
                        "Workspace position curl scratch size $(size(cr)) incompatible with (num_orbitals=$(n), num_r_vectors=$(nr)); rebuild MatrixElementWorkspace.",
                    ),
                )
            end
        end
    end
    return workspace
end

# Reuse caller-owned scratch and the plan's Wannier-center convention; no k-space or response accumulation occurs.
function prepare_real_space!(workspace::MatrixElementWorkspace, model::AbstractResponseModel)
    scientific_data_generation(model)
    _validate_orthogonal_workspace_compatibility(workspace, model)
    binding = _workspace_preparation_binding(model, workspace.plan)
    workspace.prepared && workspace.preparation_binding == binding && return workspace
    workspace.prepared = false
    workspace.preparation_binding = nothing
    workspace.data.computed_mask = UInt64(0)
    workspace.data.generation += UInt64(1)
    workspace.data.spectrum_binding = nothing
    workspace.scratch.centers_initialized = false
    workspace.scratch.centers_binding = nothing
    _initialize_wannier_center_scratch!(workspace.scratch, model, workspace.plan)
    workspace.scratch.hamiltonian === nothing || prepare_hamiltonian_real_space!(
        workspace.scratch.hamiltonian,
        model,
        workspace.plan;
        scratch_workspace = workspace.scratch,
    )
    workspace.scratch.position === nothing || prepare_position_real_space!(
        workspace.scratch.position,
        model,
        workspace.plan;
        scratch_workspace = workspace.scratch,
    )
    workspace.preparation_binding = binding
    workspace.prepared = true
    return workspace
end

# Assemble the shared Wannier-gauge Hamiltonian for one fractional k point.
function _assemble_hamiltonian_wannier!(
    workspace::MatrixElementWorkspace,
    model::AbstractResponseModel,
    kpoint::AbstractVector{<:Real},
)
    scratch = workspace.scratch
    phase_t0 = time_ns()
    _prepare_fourier_factors!(scratch.fourier_factors, model, kpoint)
    _record_fourier_phase_factors!(workspace, model.num_r_vectors, (time_ns() - phase_t0) * 1e-9)
    used_mixed =
        _shared_or_mixed_copy!(scratch.hamiltonian_wannier, workspace, model, Val(:H), kpoint)
    if !used_mixed
        fourier_t0 = time_ns()
        _fourier_hamiltonian!(scratch.hamiltonian_wannier, scratch.fourier_factors, model)
        _record_direct_fourier!(workspace, (time_ns() - fourier_t0) * 1e-9)
    end
    _store_shared_fourier!(scratch.hamiltonian_wannier, workspace, model, :H, kpoint)
    _apply_wannier_center_similarity!(scratch.hamiltonian_wannier, scratch, workspace.plan)
    return scratch.hamiltonian_wannier
end

# Write the conjugate transpose of a dense matrix into preallocated storage without abstract IndexStyle edges.
@inline function _copy_adjoint_matrix!(dst::Matrix{ComplexF64}, src::Matrix{ComplexF64})
    m, n = size(src)
    size(dst) == (n, m) ||
        throw(DimensionMismatch("adjoint destination size $(size(dst)) != ($(n), $(m))"))
    @inbounds for j in 1:n
        for i in 1:m
            dst[j, i] = conj(src[i, j])
        end
    end
    return dst
end

# Store one Hermitian eigensystem without changing the historical gauge convention.
function _store_spectrum_eigensystem!(workspace::MatrixElementWorkspace, eigensystem)
    data = workspace.data
    copyto!(data.spectrum.energies, eigensystem.values)
    copyto!(data.spectrum.source_eigenvectors, eigensystem.vectors)
    _copy_adjoint_matrix!(
        data.spectrum.source_eigenvectors_adjoint,
        data.spectrum.source_eigenvectors,
    )
    copyto!(data.spectrum.eigenvectors, data.spectrum.source_eigenvectors)
    canonicalize_eigenvectors!(data.spectrum.eigenvectors)
    _copy_adjoint_matrix!(data.spectrum.eigenvectors_adjoint, data.spectrum.eigenvectors)
    data.computed_mask |= _capability_bit(SPECTRUM)
    workspace.counts.fourier_transforms += 1
    workspace.counts.diagonalizations += 1
    workspace.counts.capability_computations[SPECTRUM] += 1
    return data.spectrum
end

# Prepare the caller-owned phase and Fourier-factor storage before a cache check.
function _prepare_spectrum_inputs!(
    workspace::MatrixElementWorkspace,
    model::AbstractResponseModel,
    kpoint::AbstractVector{<:Real},
)
    scientific_data_generation(model)
    Base.require_one_based_indexing(kpoint)
    length(kpoint) == 3 || throw(DimensionMismatch("kpoint must have length 3"))
    all(isfinite, kpoint) || throw(ArgumentError("kpoint must contain three finite components"))
    data = workspace.data
    scratch = workspace.scratch
    n = model.num_orbitals
    length(data.spectrum.energies) == n &&
    size(scratch.hamiltonian_wannier) == (n, n) &&
    size(scratch.matrix_temporary) == (n, n) &&
    size(scratch.wannier_centers_cartesian) == (3, n) &&
    size(scratch.wannier_centers_fractional) == (3, n) &&
    length(scratch.center_phase_factors) == n &&
    scratch.hermitian_spectrum_workspace.n == n || throw(
        DimensionMismatch(
            "Workspace orbital buffers do not match model.num_orbitals=$(n); rebuild MatrixElementWorkspace for the new model.",
        ),
    )
    length(data.fourier_factors) == model.num_r_vectors || throw(
        DimensionMismatch(
            "KPointMatrixData Fourier-factor length $(length(data.fourier_factors)) != num_r_vectors=$(model.num_r_vectors).",
        ),
    )
    if !(model isa AnalyticKModel)
        nr = model.num_r_vectors
        Base.require_one_based_indexing(model.r_vectors, model.r_degeneracies)
        size(model.r_vectors, 1) == 3 && size(model.r_vectors, 2) >= nr || throw(
            DimensionMismatch(
                "r_vectors size $(size(model.r_vectors)) incompatible with num_r_vectors=$(nr)",
            ),
        )
        length(model.r_degeneracies) >= nr || throw(
            DimensionMismatch(
                "r_degeneracies length $(length(model.r_degeneracies)) < num_r_vectors=$(nr)",
            ),
        )
        if nr > 0
            Base.require_one_based_indexing(model.hamiltonian_r)
            size(model.hamiltonian_r) == (n, n, nr) || throw(
                DimensionMismatch(
                    "hamiltonian_r size $(size(model.hamiltonian_r)) != (num_orbitals=$(n), num_orbitals=$(n), num_r_vectors=$(nr))",
                ),
            )
            model.position_r isa AbstractArray && Base.require_one_based_indexing(model.position_r)
        end
    end
    _prepare_wannier_center_phases!(scratch, model, workspace.plan, kpoint)
    scratch.fourier_factors = data.fourier_factors
    return data
end

# Start one uncached workspace generation for a spectrum calculation.
function _start_spectrum_generation!(data::KPointMatrixData, kpoint::AbstractVector{<:Real})
    data.generation += UInt64(1)
    data.computed_mask = UInt64(0)
    data.spectrum_binding = nothing
    copyto!(data.kpoint, kpoint)
    return data
end

# Prepare one uncached workspace generation for a spectrum calculation.
function _begin_spectrum_evaluation!(
    workspace::MatrixElementWorkspace,
    model::AbstractResponseModel,
    kpoint::AbstractVector{<:Real},
)
    data = _prepare_spectrum_inputs!(workspace, model, kpoint)
    return _start_spectrum_generation!(data, kpoint)
end

"""
Assemble and diagonalize the Hermitian Wannier Hamiltonian at fractional `kpoint`, returning the cached spectrum.

Reuse a spectrum already computed at the same point; otherwise start a new generation and update Fourier/diagonalization counts. The explicit-data overload restores the workspace's original data reference on exit.
"""
function compute_spectrum!(
    workspace::MatrixElementWorkspace,
    model::AbstractResponseModel,
    kpoint::AbstractVector{<:Real},
)
    data = _prepare_spectrum_inputs!(workspace, model, kpoint)
    spec_binding = _workspace_preparation_binding(model, workspace.plan)
    if _has_capability(data.computed_mask, SPECTRUM) &&
       data.spectrum_binding == spec_binding &&
       all(data.kpoint .== kpoint)
        return data.spectrum
    end
    _start_spectrum_generation!(data, kpoint)
    if _restore_shared_spectrum!(workspace, model, kpoint)
        data.spectrum_binding = spec_binding
        return data.spectrum
    end
    cache = _shared_interpolation_cache()
    timed = cache !== nothing && cache.measure_timings
    matrix_start = timed ? time_ns() : UInt64(0)
    hamiltonian = _assemble_hamiltonian_wannier!(workspace, model, kpoint)
    timed && (cache.matrix_seconds += (time_ns() - matrix_start) / 1.0e9)
    eigen_start = timed ? time_ns() : UInt64(0)
    eigensystem = DenseSpectra.hermitian_spectrum!(
        workspace.scratch.hermitian_spectrum_workspace,
        hamiltonian,
    )
    timed && (cache.eigensystem_seconds += (time_ns() - eigen_start) / 1.0e9)
    _store_spectrum_eigensystem!(workspace, eigensystem)
    data.spectrum_binding = spec_binding
    return _store_shared_spectrum!(workspace, model, kpoint)
end

"""
Compute one finite spectrum and measure the input Hermiticity residual.

The Band entry point retains the ordinary upper-triangle Hermitian solver
representation. A finite residual above the reporting tolerance is returned
for the run-level warning; nonfinite input or eigensolver output remains invalid.
"""
function compute_checked_spectrum!(
    workspace::MatrixElementWorkspace,
    model::AbstractResponseModel,
    kpoint::AbstractVector{<:Real};
    hermiticity_tolerance::Real,
)
    isfinite(hermiticity_tolerance) && hermiticity_tolerance >= 0 ||
        throw(ArgumentError("hermiticity_tolerance must be finite and nonnegative"))
    _begin_spectrum_evaluation!(workspace, model, kpoint)
    hamiltonian = _assemble_hamiltonian_wannier!(workspace, model, kpoint)
    all(isfinite, hamiltonian) || error("assembled H(k) contains non-finite values")
    residual = 0.0
    n_h = size(hamiltonian, 1)
    @inbounds for col in 1:n_h, row in 1:n_h
        d = abs(hamiltonian[row, col] - conj(hamiltonian[col, row]))
        if d > residual
            residual = d
        end
    end
    solution = DenseSpectra.hermitian_spectrum!(
        workspace.scratch.hermitian_spectrum_workspace,
        hamiltonian,
    )
    all(isfinite, solution.values) && all(isfinite, solution.vectors) ||
        error("Band eigensolver produced a non-finite eigensystem")
    spectrum = _store_spectrum_eigensystem!(workspace, solution)
    workspace.data.spectrum_binding = _workspace_preparation_binding(model, workspace.plan)
    return (
        spectrum = spectrum,
        hermiticity_residual = Float64(residual),
        hermiticity_exceeds_tolerance = residual > hermiticity_tolerance,
    )
end

# Assemble and diagonalize the Hermitian Wannier Hamiltonian at fractional `kpoint`, returning the cached spectrum.
#
# Reuse a spectrum already computed at the same point; otherwise start a new generation and update Fourier/diagonalization counts. The explicit-data overload restores the workspace's original data reference on exit.
function compute_spectrum!(
    data::KPointMatrixData,
    workspace::MatrixElementWorkspace,
    model::AbstractResponseModel,
    kpoint::AbstractVector{<:Real},
)
    previous_data = workspace.data
    workspace.data = data
    try
        return compute_spectrum!(workspace, model, kpoint)
    finally
        workspace.data = previous_data
        workspace.scratch.fourier_factors = previous_data.fourier_factors
    end
end

# Provide the checked spectrum overload for caller-owned k-point storage.
function compute_checked_spectrum!(
    data::KPointMatrixData,
    workspace::MatrixElementWorkspace,
    model::AbstractResponseModel,
    kpoint::AbstractVector{<:Real};
    hermiticity_tolerance::Real,
)
    previous_data = workspace.data
    workspace.data = data
    try
        return compute_checked_spectrum!(
            workspace,
            model,
            kpoint;
            hermiticity_tolerance = hermiticity_tolerance,
        )
    finally
        workspace.data = previous_data
        workspace.scratch.fourier_factors = previous_data.fourier_factors
    end
end

# Compute missing band-energy differences and selected Hamiltonian gradient/Hessian channels, updating masks and evaluation counters.
function _compute_hamiltonian_capabilities!(
    workspace::MatrixElementWorkspace,
    model::AbstractResponseModel,
)
    plan = workspace.plan
    data = workspace.data
    hamiltonian_data = data.hamiltonian
    hamiltonian_data === nothing && return data
    scratch = workspace.scratch
    hamiltonian_scratch = scratch.hamiltonian
    spatial_dimension = plan.spatial_dimension

    if has_capability(plan, ENERGY_DIFFERENCES) &&
       !_has_capability(data.computed_mask, ENERGY_DIFFERENCES)
        hamiltonian_data.energy_differences .= data.spectrum.energies .- data.spectrum.energies'
        data.computed_mask |= _capability_bit(ENERGY_DIFFERENCES)
        workspace.counts.capability_computations[ENERGY_DIFFERENCES] += 1
    end

    needs_gradient =
        has_capability(plan, HAMILTONIAN_DERIVATIVES) &&
        !_has_capability(data.computed_mask, HAMILTONIAN_DERIVATIVES)
    needs_hessian =
        has_capability(plan, HAMILTONIAN_SECOND_DERIVATIVES) &&
        !_has_capability(data.computed_mask, HAMILTONIAN_SECOND_DERIVATIVES)
    if !(needs_gradient || needs_hessian)
        return data
    end

    gradient_wannier = hamiltonian_scratch.gradient_wannier
    hessian_wannier = hamiltonian_scratch.hessian_wannier
    gradient_channel_map = _axis_channel_map(plan, HAMILTONIAN_DERIVATIVES)
    gradient_mixed =
        needs_gradient &&
        _shared_or_mixed_copy!(gradient_wannier, workspace, model, Val(:dH), data.kpoint)
    hessian_mixed =
        needs_hessian &&
        _shared_or_mixed_copy!(hessian_wannier, workspace, model, Val(:ddH), data.kpoint)
    if (needs_gradient && !gradient_mixed) || (needs_hessian && !hessian_mixed)
        fourier_t0 = time_ns()
        if needs_gradient && !gradient_mixed
            _direct_fourier_gemv!(
                gradient_wannier,
                hamiltonian_scratch.gradient_real_space,
                scratch.fourier_factors,
            )
        end
        if needs_hessian && !hessian_mixed
            _direct_fourier_gemv!(
                hessian_wannier,
                hamiltonian_scratch.hessian_real_space,
                scratch.fourier_factors,
            )
        end
        _record_direct_fourier!(workspace, (time_ns() - fourier_t0) * 1e-9)
    end

    needs_gradient && _store_shared_fourier!(gradient_wannier, workspace, model, :dH, data.kpoint)
    needs_hessian && _store_shared_fourier!(hessian_wannier, workspace, model, :ddH, data.kpoint)

    if needs_gradient
        for channel in axes(gradient_wannier, 3)
            @views _apply_wannier_center_similarity!(gradient_wannier[:, :, channel], scratch, plan)
        end
    end
    if needs_hessian
        for channel in axes(hessian_wannier, 3)
            @views _apply_wannier_center_similarity!(hessian_wannier[:, :, channel], scratch, plan)
        end
    end

    if needs_gradient
        for first_direction in 1:spatial_dimension
            gradient_channel = gradient_channel_map[first_direction]
            iszero(gradient_channel) && continue
            @views transform_to_hamiltonian_gauge!(
                hamiltonian_data.derivatives[:, :, first_direction],
                data.spectrum,
                gradient_wannier[:, :, gradient_channel],
                scratch.matrix_temporary,
            )
            if plan.source_gauge_required
                # Canonical derivatives above and the shared completion bit remain unchanged.
                # This private index capacity is rebuilt for every current source column.
                @views source_gauge_first_product!(
                    scratch.matrix_temporary,
                    data.spectrum.source_eigenvectors_adjoint,
                    gradient_wannier[:, :, gradient_channel],
                    hamiltonian_scratch.source_nonzero_indices,
                )
                @views _source_gauge_product!(
                    hamiltonian_data.source_gauge_derivatives[:, :, first_direction],
                    scratch.matrix_temporary,
                    data.spectrum.source_eigenvectors,
                )
            end
        end
    end
    if needs_hessian
        for first_direction in 1:spatial_dimension,
            second_direction in first_direction:spatial_dimension

            channel = _hessian_channel(plan, first_direction, second_direction)
            iszero(channel) && continue
            req_lo_hi = _pair_required(
                plan,
                HAMILTONIAN_SECOND_DERIVATIVES,
                first_direction,
                second_direction,
            )
            req_hi_lo =
                first_direction != second_direction && _pair_required(
                    plan,
                    HAMILTONIAN_SECOND_DERIVATIVES,
                    second_direction,
                    first_direction,
                )
            if req_lo_hi
                @views transform_to_hamiltonian_gauge!(
                    hamiltonian_data.second_derivatives[:, :, first_direction, second_direction],
                    data.spectrum,
                    hessian_wannier[:, :, channel],
                    scratch.matrix_temporary,
                )
                if req_hi_lo
                    @views hamiltonian_data.second_derivatives[
                        :,
                        :,
                        second_direction,
                        first_direction,
                    ] .=
                        hamiltonian_data.second_derivatives[:, :, first_direction, second_direction]
                end
            elseif req_hi_lo
                @views transform_to_hamiltonian_gauge!(
                    hamiltonian_data.second_derivatives[:, :, second_direction, first_direction],
                    data.spectrum,
                    hessian_wannier[:, :, channel],
                    scratch.matrix_temporary,
                )
            end
        end
    end
    if needs_gradient
        data.computed_mask |= _capability_bit(HAMILTONIAN_DERIVATIVES)
        workspace.counts.capability_computations[HAMILTONIAN_DERIVATIVES] += 1
    end
    if needs_hessian
        data.computed_mask |= _capability_bit(HAMILTONIAN_SECOND_DERIVATIVES)
        workspace.counts.capability_computations[HAMILTONIAN_SECOND_DERIVATIVES] += 1
    end
    return data
end

"""
Fill only capability-plan matrices not yet computed for the current spectrum and return workspace data.

The spectrum must correspond to the requested point; computation updates cache masks and counters and reuses prepared real-space scratch.
"""
function compute_remaining!(workspace::MatrixElementWorkspace, model::AbstractResponseModel)
    scientific_data_generation(model)
    workspace.prepared || error("prepare_real_space! must be called before compute_remaining!.")
    workspace.preparation_binding == _workspace_preparation_binding(model, workspace.plan) || error(
        "Workspace real-space scratch is bound to a different model or plan; call prepare_real_space! before compute_remaining!.",
    )
    _has_capability(workspace.data.computed_mask, SPECTRUM) ||
        error("compute_spectrum! must be called before compute_remaining!.")
    workspace.data.spectrum_binding == workspace.preparation_binding || error(
        "Workspace spectrum slot is bound to a different model or plan; call compute_spectrum! for the current model before compute_remaining!.",
    )
    # Rebind slot-local Fourier factors and refresh Wannier-center phases for the active slot's k-point
    # so intervening 4-arg borrowed-slot spectrum evaluations cannot leak offset-slot phases here.
    workspace.scratch.fourier_factors = workspace.data.fourier_factors
    _prepare_wannier_center_phases!(workspace.scratch, model, workspace.plan, workspace.data.kpoint)
    _invalidate_numerical_capabilities!(workspace.data, workspace.plan)
    cache = _shared_interpolation_cache()
    timed = cache !== nothing && cache.measure_timings
    matrix_start = timed ? time_ns() : UInt64(0)
    if _restore_complete_capabilities!(workspace, model)
        timed && (cache.matrix_seconds += (time_ns() - matrix_start) / 1.0e9)
        return workspace.data
    end
    _compute_hamiltonian_capabilities!(workspace, model)
    compute_position_capabilities!(workspace, model)
    compute_spin_capabilities!(workspace, model)
    compute_spin_velocity_capabilities!(workspace, model)
    if workspace.data.metric_completion_required
        prepare_quantum_metric_completion!(workspace, model)
    end
    if has_capability(workspace.plan, OPTICAL_CUTOFF_VERTICES) &&
       !_has_capability(workspace.data.computed_mask, OPTICAL_CUTOFF_VERTICES)
        # Orthogonal data already contain the complete source jet; the optional
        # capability needs no extra numerical preparation or storage.
        workspace.data.computed_mask |= _capability_bit(OPTICAL_CUTOFF_VERTICES)
        workspace.counts.capability_computations[OPTICAL_CUTOFF_VERTICES] += 1
    end
    _record_numerical_parameters!(workspace.data, workspace.plan)
    _store_complete_capabilities!(workspace, model)
    timed && (cache.matrix_seconds += (time_ns() - matrix_start) / 1.0e9)
    return workspace.data
end

# Populate the supplied workspace or k-point data for a fractional reciprocal point using its capability plan.
#
# Compute the spectrum before dependent matrices and return the populated data; wrapper overloads borrow the common workspace and restore its previous data reference. Caller-owned buffers are reused, and no response prefactor or k-mesh weight is applied.
function compute_kpoint!(
    workspace::MatrixElementWorkspace,
    model::AbstractResponseModel,
    kpoint::AbstractVector{<:Real},
    ;
    denominator_regularization::Real = workspace.plan.denominator_regularization,
    degeneracy_threshold::Real = workspace.plan.degeneracy_threshold,
)
    workspace.plan = MatrixElementPlan(
        workspace.plan.requested_mask,
        workspace.plan.required_mask,
        workspace.plan.spatial_dimension,
        Float64(denominator_regularization),
        Float64(degeneracy_threshold),
        workspace.plan.wannier_center_convention,
        workspace.plan.direction_requirements,
        workspace.plan.source_gauge_required,
        workspace.plan.geometry_derivatives,
    )
    compute_spectrum!(workspace, model, kpoint)
    return compute_remaining!(workspace, model)
end

# Populate the supplied workspace or k-point data for a fractional reciprocal point using its capability plan.
#
# Compute the spectrum before dependent matrices and return the populated data; wrapper overloads borrow the common workspace and restore its previous data reference. Caller-owned buffers are reused, and no response prefactor or k-mesh weight is applied.
function compute_kpoint!(
    data::KPointMatrixData,
    workspace::MatrixElementWorkspace,
    model::AbstractResponseModel,
    kpoint::AbstractVector{<:Real};
    denominator_regularization::Real = workspace.plan.denominator_regularization,
    degeneracy_threshold::Real = workspace.plan.degeneracy_threshold,
    spatial_dimension::Integer = workspace.plan.spatial_dimension,
)
    Int(spatial_dimension) == workspace.plan.spatial_dimension || error(
        "Workspace spatial_dimension=$(workspace.plan.spatial_dimension) does not match requested $(spatial_dimension).",
    )
    previous_data = workspace.data
    workspace.data = data
    try
        return compute_kpoint!(
            workspace,
            model,
            kpoint;
            denominator_regularization = denominator_regularization,
            degeneracy_threshold = degeneracy_threshold,
        )
    finally
        workspace.data = previous_data
        workspace.scratch.fourier_factors = previous_data.fourier_factors
    end
end
