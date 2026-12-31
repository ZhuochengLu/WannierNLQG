using Base.Threads

"""
Output paths, qualification, and family/Fourier/symmetry/band/replica summaries returned after the shared k loop and output stage.
"""
struct FusedBundleRunResult
    outputs::Vector{String}
    matrix_families::Vector{String}
    family_counts::Vector{NamedTuple}
    fourier_summary::NamedTuple
    response_symmetry_summary::NamedTuple
    band_summary::NamedTuple
    replica_summary::NamedTuple
    qualification::ResponseQualificationResult
    model_geometry::NamedTuple
end

"""
A family label with atomic active/skipped point counters; the label-only constructor starts both counters at zero.
"""
mutable struct BundleFamilyCounter
    label::String
    active::Threads.Atomic{Int}
    skipped::Threads.Atomic{Int}
end

# Initialize independent atomic counters for a newly encountered family label.
BundleFamilyCounter(label::String) =
    BundleFamilyCounter(label, Threads.Atomic{Int}(0), Threads.Atomic{Int}(0))

"""
Requested Cartesian indices and the deduplicated first/second derivative axes needed for one tensor component.
"""
struct ResponseComponentPlan
    tensor_indices::Vector{Int}
    derivative_axes::Vector{Int}
    projector_axes::Vector{Int}
    projector_axis_pairs::Vector{Tuple{Int64, Int64}}
end

"""
Construct response component plan.
"""
function make_response_component_plan(tensor_indices::AbstractVector{<:Integer})
    length(tensor_indices) >= 3 || error(
        "A response component plan requires at least three tensor indices; got $(tensor_indices).",
    )
    indices = Int[x for x in tensor_indices]
    a = indices[1]
    b = indices[end - 1]
    c = indices[end]
    projector_axes = sort!(unique!(Int[a, b, c]))
    projector_axis_pairs = Tuple{Int64, Int64}[]
    for other in (b, c)
        other == a && continue
        pair = a < other ? (Int64(a), Int64(other)) : (Int64(other), Int64(a))
        pair in projector_axis_pairs || push!(projector_axis_pairs, pair)
    end
    return ResponseComponentPlan(indices, Int[a], projector_axes, projector_axis_pairs)
end

"""
One central eigensystem, occupations, delta weights and stable n-major/m-major active-pair lists with valid-prefix lengths.

Mutable masks and band-window bounds belong to one worker and are refreshed before kernel evaluation.
"""
mutable struct TransitionScreenWorkspace{W, D}
    matrix_elements::W
    data::D
    occupations::Vector{Float64}
    occupation_differences::Matrix{Float64}
    delta::Array{Float64, 3}
    active_pair_mask::Matrix{Bool}
    active_pairs_mmajor::Vector{NTuple{2, Int}}
    active_pairs_mmajor_length::Int
    active_pairs_nmajor::Vector{NTuple{2, Int}}
    active_pairs_nmajor_length::Int
    derivative_required_pairs_nmajor::Vector{NTuple{2, Int}}
    derivative_required_pairs_nmajor_length::Int
    eligible_pair_count::Int
    use_active_pair_list::Bool
    active_bands::BitVector
    band_start::Int64
    band_end::Int64
    has_bands::Bool
    active::Bool
    conduction_mask::BitVector
    valence_mask::BitVector
    degeneracy_group_starts::Vector{Int}
    degeneracy_group_stops::Vector{Int}
    degeneracy_weights::Vector{Float64}
    requested_band_start::Int
    requested_band_end::Int
    selection_splits_group::Bool
    window_records::Dict{NTuple{4, Int}, NTuple{2, Int}}
end

"""
Construct transition screen workspace.
"""
function make_transition_screen_workspace(
    num_orbitals::Int64,
    num_r_vectors::Int64,
    num_photon_energies::Int64;
    matrix_elements = nothing,
    central_data = nothing,
    band_selection = -1,
)
    if matrix_elements === nothing
        plan = compile_matrix_plan(MatrixElementRequest(SPECTRUM))
        matrix_elements = MatrixElementWorkspace(num_orbitals, num_r_vectors, plan)
    end
    data = central_data === nothing ? matrix_elements.data : central_data
    conduction_mask = trues(num_orbitals)
    valence_mask = trues(num_orbitals)
    if band_selection != -1
        conduction, valence = validate_interband_band_selection(band_selection, num_orbitals)
        fill!(conduction_mask, false)
        fill!(valence_mask, false)
        conduction_mask[conduction] .= true
        valence_mask[valence] .= true
    end
    return TransitionScreenWorkspace(
        matrix_elements,
        data,
        zeros(Float64, num_orbitals),
        zeros(Float64, num_orbitals, num_orbitals),
        zeros(Float64, num_photon_energies, num_orbitals, num_orbitals),
        fill(false, num_orbitals, num_orbitals),
        Vector{NTuple{2, Int}}(undef, num_orbitals^2),
        0,
        Vector{NTuple{2, Int}}(undef, num_orbitals^2),
        0,
        Vector{NTuple{2, Int}}(undef, num_orbitals^2),
        0,
        0,
        false,
        falses(num_orbitals),
        1,
        0,
        false,
        false,
        conduction_mask,
        valence_mask,
        zeros(Int, num_orbitals),
        zeros(Int, num_orbitals),
        zeros(Float64, num_orbitals),
        1,
        0,
        false,
        Dict{NTuple{4, Int}, NTuple{2, Int}}(),
    )
end

"""Worker-local external masks and window records without a transition-screen payload.

Jerk uses its existing positive-gap and broadening loop, so it does not allocate
or consume SC/IC delta arrays, active-pair lists or occupation screening.
"""
mutable struct ExternalBandWindowWorkspace
    conduction_mask::BitVector
    valence_mask::BitVector
    degeneracy_group_starts::Vector{Int}
    degeneracy_group_stops::Vector{Int}
    degeneracy_weights::Vector{Float64}
    band_start::Int
    band_end::Int
    has_bands::Bool
    requested_band_start::Int
    requested_band_end::Int
    selection_splits_group::Bool
    window_records::Dict{NTuple{4, Int}, NTuple{2, Int}}
end

"""Allocate worker-owned external-band masks, group bounds and window counters.

An omitted selection begins with all bands enabled. Explicit external pairs use
the existing validated ordering; no response accumulator or quadrature weight
is created by this workspace constructor.
"""
function make_external_band_window_workspace(num_orbitals::Int; band_selection = -1)
    conduction_mask, valence_mask = trues(num_orbitals), trues(num_orbitals)
    if band_selection != -1
        conduction, valence = validate_interband_band_selection(band_selection, num_orbitals)
        fill!(conduction_mask, false)
        fill!(valence_mask, false)
        conduction_mask[conduction] .= true
        valence_mask[valence] .= true
    end
    return ExternalBandWindowWorkspace(
        conduction_mask,
        valence_mask,
        zeros(Int, num_orbitals),
        zeros(Int, num_orbitals),
        zeros(num_orbitals),
        1,
        0,
        false,
        1,
        0,
        false,
        Dict{NTuple{4, Int}, NTuple{2, Int}}(),
    )
end

"""
Separate valence/conduction momenta, energies/occupations and band windows with cross-leg delta weights and active-pair lists.

Valid prefix lengths delimit reusable pair storage; each worker owns its own masks and buffers.
"""
mutable struct PhotonDragTransitionScreenWorkspace{W, D}
    matrix_elements::W
    valence_data::D
    conduction_data::D
    valence_kpoint::Vector{Float64}
    conduction_kpoint::Vector{Float64}
    valence_occupations::Vector{Float64}
    conduction_occupations::Vector{Float64}
    occupation_differences::Matrix{Float64}
    weighted_occupation_differences::Matrix{Float64}
    transition_energies::Matrix{Float64}
    delta::Array{Float64, 3}
    active_pair_mask::Matrix{Bool}
    active_pairs_mmajor::Vector{NTuple{2, Int}}
    active_pairs_mmajor_length::Int
    active_pairs_nmajor::Vector{NTuple{2, Int}}
    active_pairs_nmajor_length::Int
    eligible_pair_count::Int
    use_active_pair_list::Bool
    active_valence_bands::BitVector
    active_conduction_bands::BitVector
    valence_band_start::Int64
    valence_band_end::Int64
    conduction_band_start::Int64
    conduction_band_end::Int64
    has_bands::Bool
    active::Bool
end

"""
Construct photon drag transition screen workspace.
"""
function make_photon_drag_transition_screen_workspace(
    num_orbitals::Int64,
    num_r_vectors::Int64,
    num_photon_energies::Int64;
    matrix_elements = nothing,
    valence_data = nothing,
    conduction_data = nothing,
)
    if matrix_elements === nothing
        plan = compile_matrix_plan(MatrixElementRequest(SPECTRUM))
        matrix_elements = MatrixElementWorkspace(num_orbitals, num_r_vectors, plan)
    end
    valence_common =
        valence_data === nothing ?
        KPointMatrixData(num_orbitals, num_r_vectors, matrix_elements.plan) : valence_data
    conduction_common =
        conduction_data === nothing ?
        KPointMatrixData(num_orbitals, num_r_vectors, matrix_elements.plan) : conduction_data
    return PhotonDragTransitionScreenWorkspace(
        matrix_elements,
        valence_common,
        conduction_common,
        zeros(Float64, 3),
        zeros(Float64, 3),
        zeros(Float64, num_orbitals),
        zeros(Float64, num_orbitals),
        zeros(Float64, num_orbitals, num_orbitals),
        zeros(Float64, num_orbitals, num_orbitals),
        zeros(Float64, num_orbitals, num_orbitals),
        zeros(Float64, num_photon_energies, num_orbitals, num_orbitals),
        fill(false, num_orbitals, num_orbitals),
        Vector{NTuple{2, Int}}(undef, num_orbitals^2),
        0,
        Vector{NTuple{2, Int}}(undef, num_orbitals^2),
        0,
        0,
        false,
        falses(num_orbitals),
        falses(num_orbitals),
        1,
        0,
        1,
        0,
        false,
        false,
    )
end

# Compute a zero-allocation deterministic 64-bit content digest over every derived array in IntegralSymmetryReductionCache.
@inline function _mix_u64(h::UInt64, v::UInt64)
    z = xor(h, v) * 0x9e3779b97f4a7c15
    return xor(z, z >> 30) * 0xbf58476d1ce4e5b9
end

# Hash all derived cache fields without allocation to detect any in-place array mutation.
function _integral_symmetry_cache_digest(
    axis_sizes::NTuple{4, Int},
    raw_component_indices::Vector{Int},
    component_vectors::Vector{Vector{Int}},
    component_tuples_3::Vector{NTuple{3, Int}},
    component_tuples_4::Vector{NTuple{4, Int}},
    component_column_indices::Vector{Int},
    real_basis::Matrix{Float64},
    imag_basis::Matrix{Float64},
    component_rank::Int,
    selected_component_kernel::Bool,
    full_real_basis::Matrix{Float64},
    full_imag_basis::Matrix{Float64},
    real_proj_basis::Matrix{Float64},
    imag_proj_basis::Matrix{Float64},
    real_forbidden::BitVector,
    imag_forbidden::BitVector,
)
    h = 0xcbf29ce484222325
    h = _mix_u64(h, UInt64(component_rank))
    h = _mix_u64(h, UInt64(selected_component_kernel ? 1 : 0))
    for d in 1:4
        h = _mix_u64(h, reinterpret(UInt64, Int64(axis_sizes[d])))
    end
    h = _mix_u64(h, UInt64(length(raw_component_indices)))
    @inbounds for x in raw_component_indices
        h = _mix_u64(h, reinterpret(UInt64, Int64(x)))
    end
    h = _mix_u64(h, UInt64(length(component_vectors)))
    @inbounds for v in component_vectors
        h = _mix_u64(h, UInt64(length(v)))
        for x in v
            h = _mix_u64(h, reinterpret(UInt64, Int64(x)))
        end
    end
    h = _mix_u64(h, UInt64(length(component_tuples_3)))
    @inbounds for t in component_tuples_3
        h = _mix_u64(h, reinterpret(UInt64, Int64(t[1])))
        h = _mix_u64(h, reinterpret(UInt64, Int64(t[2])))
        h = _mix_u64(h, reinterpret(UInt64, Int64(t[3])))
    end
    h = _mix_u64(h, UInt64(length(component_tuples_4)))
    @inbounds for t in component_tuples_4
        h = _mix_u64(h, reinterpret(UInt64, Int64(t[1])))
        h = _mix_u64(h, reinterpret(UInt64, Int64(t[2])))
        h = _mix_u64(h, reinterpret(UInt64, Int64(t[3])))
        h = _mix_u64(h, reinterpret(UInt64, Int64(t[4])))
    end
    h = _mix_u64(h, UInt64(length(component_column_indices)))
    @inbounds for x in component_column_indices
        h = _mix_u64(h, reinterpret(UInt64, Int64(x)))
    end
    for mat in
        (real_basis, imag_basis, full_real_basis, full_imag_basis, real_proj_basis, imag_proj_basis)
        h = _mix_u64(h, UInt64(size(mat, 1)))
        h = _mix_u64(h, UInt64(size(mat, 2)))
        @inbounds for x in mat
            h = _mix_u64(h, reinterpret(UInt64, x))
        end
    end
    for bv in (real_forbidden, imag_forbidden)
        h = _mix_u64(h, UInt64(length(bv)))
        @inbounds for b in bv
            h = _mix_u64(h, UInt64(b ? 0x55 : 0xaa))
        end
    end
    return h
end

"""Precomputed concrete component-tuple, axis-shape, linear-column tables, and frozen immutable plan snapshot for zero-allocation IBZ symmetry contraction and reconstruction."""
struct IntegralSymmetryReductionCache
    quantity::Symbol
    axis_sizes::NTuple{4, Int}
    raw_component_indices::Vector{Int}
    component_vectors::Vector{Vector{Int}}
    component_tuples_3::Vector{NTuple{3, Int}}
    component_tuples_4::Vector{NTuple{4, Int}}
    component_column_indices::Vector{Int}
    real_basis::Matrix{Float64}
    imag_basis::Matrix{Float64}
    component_rank::Int
    selected_component_kernel::Bool
    plan_ref::ResponseTensorSymmetryPlan
    full_real_basis::Matrix{Float64}
    full_imag_basis::Matrix{Float64}
    real_proj_basis::Matrix{Float64}
    imag_proj_basis::Matrix{Float64}
    real_forbidden::BitVector
    imag_forbidden::BitVector
    content_digest::UInt64
end

# Preserve 18-argument construction while automatically sealing the immutable content digest.
function IntegralSymmetryReductionCache(
    quantity::Symbol,
    axis_sizes::NTuple{4, Int},
    raw_component_indices::Vector{Int},
    component_vectors::Vector{Vector{Int}},
    component_tuples_3::Vector{NTuple{3, Int}},
    component_tuples_4::Vector{NTuple{4, Int}},
    component_column_indices::Vector{Int},
    real_basis::Matrix{Float64},
    imag_basis::Matrix{Float64},
    component_rank::Int,
    selected_component_kernel::Bool,
    plan_ref::ResponseTensorSymmetryPlan,
    full_real_basis::Matrix{Float64},
    full_imag_basis::Matrix{Float64},
    real_proj_basis::Matrix{Float64},
    imag_proj_basis::Matrix{Float64},
    real_forbidden::BitVector,
    imag_forbidden::BitVector,
)
    digest = _integral_symmetry_cache_digest(
        axis_sizes,
        raw_component_indices,
        component_vectors,
        component_tuples_3,
        component_tuples_4,
        component_column_indices,
        real_basis,
        imag_basis,
        component_rank,
        selected_component_kernel,
        full_real_basis,
        full_imag_basis,
        real_proj_basis,
        imag_proj_basis,
        real_forbidden,
        imag_forbidden,
    )
    return IntegralSymmetryReductionCache(
        quantity,
        axis_sizes,
        raw_component_indices,
        component_vectors,
        component_tuples_3,
        component_tuples_4,
        component_column_indices,
        real_basis,
        imag_basis,
        component_rank,
        selected_component_kernel,
        plan_ref,
        full_real_basis,
        full_imag_basis,
        real_proj_basis,
        imag_proj_basis,
        real_forbidden,
        imag_forbidden,
        digest,
    )
end

# Precompute concrete component tuples, vectors, column indices, and compact basis slices once per task state.
function _build_integral_symmetry_reduction_cache(
    spec::NormalizedTaskSpec,
    tensor_plan::Union{Nothing, ResponseTensorSymmetryPlan},
    tensor_size::Tuple{Vararg{Int}},
)
    tensor_plan === nothing && return nothing
    tensor_plan.quantity == spec.quantity || throw(
        ArgumentError(
            "ResponseTensorSymmetryPlan quantity=$(tensor_plan.quantity) != task quantity=$(spec.quantity).",
        ),
    )
    Base.require_one_based_indexing(
        tensor_plan.raw_component_indices,
        tensor_plan.basis,
        tensor_plan.imaginary_basis,
    )
    length(tensor_size) >= 2 || throw(
        DimensionMismatch(
            "Integral tensor size $(tensor_size) must include frequency and tensor axes.",
        ),
    )
    axis_sizes = Base.tail(tensor_size)
    all(>(0), axis_sizes) ||
        throw(DimensionMismatch("Integral tensor axis sizes must be positive; got $(axis_sizes)."))
    num_axes = axis_sizes[1]
    components = response_component_tuples(spec.quantity, num_axes)
    ncomp = length(components)
    expected_rank = length(first(components))
    expected_limits = ntuple(d -> maximum(comp[d] for comp in components), expected_rank)
    axis_sizes == expected_limits || throw(
        DimensionMismatch(
            "Integral tensor axis sizes $(axis_sizes) != expected $(expected_limits) for quantity=$(spec.quantity).",
        ),
    )
    (size(tensor_plan.basis, 1) == ncomp && size(tensor_plan.imaginary_basis, 1) == ncomp) || throw(
        DimensionMismatch(
            "Symmetry basis row counts ($(size(tensor_plan.basis, 1)), $(size(tensor_plan.imaginary_basis, 1))) != component count $(ncomp).",
        ),
    )
    (all(isfinite, tensor_plan.basis) && all(isfinite, tensor_plan.imaginary_basis)) || throw(
        ArgumentError("ResponseTensorSymmetryPlan basis matrices must contain only finite values."),
    )
    tensor_plan.accumulation_path in (
        :dense_kernel_compact_coefficients,
        :selected_component_kernel_compact_coefficients,
        :full_kmesh_explanation_only,
    ) || throw(
        ArgumentError(
            "Unsupported ResponseTensorSymmetryPlan accumulation_path=$(tensor_plan.accumulation_path).",
        ),
    )
    lin = LinearIndices(axis_sizes)
    raw_indices = Int[Int(idx) for idx in tensor_plan.raw_component_indices]
    nraw = length(raw_indices)
    seen_raw = Set{Int}()
    for cidx in raw_indices
        1 <= cidx <= ncomp || throw(BoundsError(components, cidx))
        cidx in seen_raw && throw(
            ArgumentError("Duplicate raw_component_index=$(cidx) in ResponseTensorSymmetryPlan."),
        )
        push!(seen_raw, cidx)
    end
    rank = length(axis_sizes)
    1 <= rank <= 4 ||
        throw(DimensionMismatch("Unsupported integral tensor rank $(rank); expected 1..4."))
    padded_axis_sizes = ntuple(d -> d <= rank ? Int(axis_sizes[d]) : 0, 4)
    selected_kernel =
        tensor_plan.accumulation_path == :selected_component_kernel_compact_coefficients
    if selected_kernel
        expected_support = Set{Int}()
        for cidx in 1:ncomp
            has_real =
                any(abs(tensor_plan.basis[cidx, b]) > 1.0e-12 for b in axes(tensor_plan.basis, 2))
            has_imag = any(
                abs(tensor_plan.imaginary_basis[cidx, b]) > 1.0e-12 for
                b in axes(tensor_plan.imaginary_basis, 2)
            )
            (has_real || has_imag) && push!(expected_support, cidx)
        end
        seen_raw == expected_support || throw(
            ArgumentError(
                "ResponseTensorSymmetryPlan selected raw_component_indices must exactly match the canonical real/imaginary basis support union.",
            ),
        )
    else
        nraw == ncomp || throw(
            ArgumentError(
                "ResponseTensorSymmetryPlan dense raw_component_indices must cover all $(ncomp) components; got $(nraw).",
            ),
        )
    end
    component_vectors = Vector{Vector{Int}}(undef, selected_kernel ? nraw : 0)
    tuples_3 = Vector{NTuple{3, Int}}(undef, (selected_kernel && rank == 3) ? nraw : 0)
    tuples_4 = Vector{NTuple{4, Int}}(undef, (selected_kernel && rank == 4) ? nraw : 0)
    col_indices = Vector{Int}(undef, nraw)
    real_count = size(tensor_plan.basis, 2)
    imag_count = size(tensor_plan.imaginary_basis, 2)
    real_basis = Matrix{Float64}(undef, nraw, real_count)
    imag_basis = Matrix{Float64}(undef, nraw, imag_count)
    for r in 1:nraw
        cidx = raw_indices[r]
        comp = components[cidx]
        length(comp) == rank || throw(
            DimensionMismatch(
                "Component rank $(length(comp)) does not match tensor axis rank $(rank).",
            ),
        )
        checkbounds(lin, comp...)
        col_indices[r] = lin[comp...]
        if selected_kernel
            component_vectors[r] = Int[comp...]
            if rank == 3
                tuples_3[r] = (Int(comp[1]), Int(comp[2]), Int(comp[3]))
            elseif rank == 4
                tuples_4[r] = (Int(comp[1]), Int(comp[2]), Int(comp[3]), Int(comp[4]))
            end
        end
        for b in 1:real_count
            real_basis[r, b] = tensor_plan.basis[cidx, b]
        end
        for b in 1:imag_count
            imag_basis[r, b] = tensor_plan.imaginary_basis[cidx, b]
        end
    end
    ri_proj = _response_real_imaginary_projectors(tensor_plan)
    re_forb = _response_symmetry_forbidden_mask(ri_proj.real_projector)
    im_forb = _response_symmetry_forbidden_mask(ri_proj.imaginary_projector)
    return IntegralSymmetryReductionCache(
        spec.quantity,
        padded_axis_sizes,
        raw_indices,
        component_vectors,
        tuples_3,
        tuples_4,
        col_indices,
        real_basis,
        imag_basis,
        rank,
        selected_kernel,
        tensor_plan,
        copy(tensor_plan.basis),
        copy(tensor_plan.imaginary_basis),
        copy(ri_proj.real_basis),
        copy(ri_proj.imaginary_basis),
        copy(re_forb),
        copy(im_forb),
    )
end

# Zero-allocation consistency check ensuring neither tensor_symmetry_plan nor any derived field of cache was swapped or mutated in place.
function _verify_integral_symmetry_cache_binding(
    tensor_plan::ResponseTensorSymmetryPlan,
    cache::IntegralSymmetryReductionCache,
)
    tensor_plan === cache.plan_ref || throw(
        ArgumentError(
            "SYMMETRY_CACHE_PLAN_MISMATCH: IntegralTaskAccumulator tensor_symmetry_plan does not match frozen IntegralSymmetryReductionCache.",
        ),
    )
    tensor_plan.quantity === cache.quantity || throw(
        ArgumentError(
            "SYMMETRY_CACHE_PLAN_MUTATED: tensor_symmetry_plan quantity $(tensor_plan.quantity) != cached $(cache.quantity).",
        ),
    )
    cache.selected_component_kernel ==
    (tensor_plan.accumulation_path == :selected_component_kernel_compact_coefficients) || throw(
        ArgumentError(
            "SYMMETRY_CACHE_PLAN_MUTATED: tensor_symmetry_plan accumulation_path $(tensor_plan.accumulation_path) conflicts with cached selected_component_kernel=$(cache.selected_component_kernel).",
        ),
    )
    Base.require_one_based_indexing(
        tensor_plan.raw_component_indices,
        tensor_plan.basis,
        tensor_plan.imaginary_basis,
        cache.raw_component_indices,
        cache.component_column_indices,
        cache.real_basis,
        cache.imag_basis,
        cache.full_real_basis,
        cache.full_imag_basis,
        cache.real_proj_basis,
        cache.imag_proj_basis,
        cache.real_forbidden,
        cache.imag_forbidden,
    )
    got_digest = _integral_symmetry_cache_digest(
        cache.axis_sizes,
        cache.raw_component_indices,
        cache.component_vectors,
        cache.component_tuples_3,
        cache.component_tuples_4,
        cache.component_column_indices,
        cache.real_basis,
        cache.imag_basis,
        cache.component_rank,
        cache.selected_component_kernel,
        cache.full_real_basis,
        cache.full_imag_basis,
        cache.real_proj_basis,
        cache.imag_proj_basis,
        cache.real_forbidden,
        cache.imag_forbidden,
    )
    got_digest == cache.content_digest || throw(
        ArgumentError(
            "SYMMETRY_CACHE_MUTATED: derived fields of IntegralSymmetryReductionCache were mutated in place after construction.",
        ),
    )
    nraw = length(cache.raw_component_indices)
    length(tensor_plan.raw_component_indices) == nraw || throw(
        ArgumentError(
            "SYMMETRY_CACHE_PLAN_MUTATED: raw_component_indices length changed after cache construction.",
        ),
    )
    @inbounds for i in 1:nraw
        tensor_plan.raw_component_indices[i] == cache.raw_component_indices[i] || throw(
            ArgumentError(
                "SYMMETRY_CACHE_PLAN_MUTATED: raw_component_indices mutated in place at index $(i).",
            ),
        )
    end
    size(tensor_plan.basis) == size(cache.full_real_basis) || throw(
        ArgumentError("SYMMETRY_CACHE_PLAN_MUTATED: basis size changed after cache construction."),
    )
    @inbounds for i in eachindex(cache.full_real_basis)
        isequal(tensor_plan.basis[i], cache.full_real_basis[i]) || throw(
            ArgumentError("SYMMETRY_CACHE_PLAN_MUTATED: basis mutated in place after cache build."),
        )
    end
    size(tensor_plan.imaginary_basis) == size(cache.full_imag_basis) || throw(
        ArgumentError(
            "SYMMETRY_CACHE_PLAN_MUTATED: imaginary_basis size changed after cache construction.",
        ),
    )
    @inbounds for i in eachindex(cache.full_imag_basis)
        isequal(tensor_plan.imaginary_basis[i], cache.full_imag_basis[i]) || throw(
            ArgumentError(
                "SYMMETRY_CACHE_PLAN_MUTATED: imaginary_basis mutated in place after cache build.",
            ),
        )
    end
    # Also verify compact contraction slices exactly match the canonical rows of full_real_basis / full_imag_basis.
    (
        size(cache.real_basis, 1) == nraw &&
        size(cache.real_basis, 2) == size(cache.full_real_basis, 2) &&
        size(cache.imag_basis, 1) == nraw &&
        size(cache.imag_basis, 2) == size(cache.full_imag_basis, 2) &&
        length(cache.component_column_indices) == nraw
    ) || throw(
        ArgumentError(
            "SYMMETRY_CACHE_MUTATED: compact basis or column index dimensions inconsistent with raw_component_indices.",
        ),
    )
    ncomp = size(cache.full_real_basis, 1)
    @inbounds for r in 1:nraw
        cidx = cache.raw_component_indices[r]
        1 <= cidx <= ncomp || throw(
            ArgumentError(
                "SYMMETRY_CACHE_MUTATED: raw_component_index $(cidx) out of bounds 1:$(ncomp).",
            ),
        )
        for b in axes(cache.real_basis, 2)
            isequal(cache.real_basis[r, b], cache.full_real_basis[cidx, b]) || throw(
                ArgumentError(
                    "SYMMETRY_CACHE_MUTATED: compact real_basis diverged from full_real_basis at ($(r), $(b)).",
                ),
            )
        end
        for b in axes(cache.imag_basis, 2)
            isequal(cache.imag_basis[r, b], cache.full_imag_basis[cidx, b]) || throw(
                ArgumentError(
                    "SYMMETRY_CACHE_MUTATED: compact imag_basis diverged from full_imag_basis at ($(r), $(b)).",
                ),
            )
        end
    end
    return nothing
end

"""
Per-task deterministic lane tensors and optional reduced symmetry coefficients with local/global buffers and output paths.

Rank-root reduction populates global storage; worker lanes do not share mutable accumulators.
"""
mutable struct IntegralTaskAccumulator{N, A <: AbstractArray{ComplexF64, N}}
    spec::NormalizedTaskSpec
    outputs::Vector{String}
    worker_data::Vector{A}
    local_data::A
    global_data::A
    tensor_symmetry_plan::Union{Nothing, ResponseTensorSymmetryPlan}
    worker_coefficients::Union{Nothing, Vector{Matrix{ComplexF64}}}
    local_coefficients::Union{Nothing, Matrix{ComplexF64}}
    global_coefficients::Union{Nothing, Matrix{ComplexF64}}
    scratch_data::Union{Nothing, Vector{A}}
    symmetry_reduction_cache::Union{Nothing, IntegralSymmetryReductionCache}
end

"""
Preserve the pre-response-symmetry construction contract for internal expert
code and tests that create a conventional full-tensor accumulator directly.
"""
function IntegralTaskAccumulator(
    spec::NormalizedTaskSpec,
    outputs::Vector{String},
    worker_data::Vector{Array{ComplexF64, N}},
    local_data::Array{ComplexF64, N},
    global_data::Array{ComplexF64, N},
) where {N}
    state = IntegralTaskAccumulator(
        spec,
        outputs,
        worker_data,
        local_data,
        global_data,
        nothing,
        nothing,
        nothing,
        nothing,
        nothing,
        nothing,
    )
    _validate_integral_symmetry_state(state)
    return state
end

# Validate symmetry plan/cache pairing, non-empty energy axis, buffer sizes, 1-based indexing, plan binding, and full buffer independence before any mutation.
function _validate_integral_symmetry_state(state::IntegralTaskAccumulator)
    Base.require_one_based_indexing(state.worker_data, state.local_data, state.global_data)
    size(state.global_data, 1) > 0 || throw(
        DimensionMismatch(
            "IntegralTaskAccumulator global_data energy axis must be non-empty; got size $(size(state.global_data)).",
        ),
    )
    size(state.local_data) == size(state.global_data) || throw(
        DimensionMismatch(
            "IntegralTaskAccumulator local_data size $(size(state.local_data)) != global_data size $(size(state.global_data)).",
        ),
    )
    Base.mightalias(state.local_data, state.global_data) && throw(
        ArgumentError("SYMMETRY_STATE_BUFFER_ALIAS: local_data and global_data must not alias."),
    )
    nwd = length(state.worker_data)
    for k in 1:nwd
        wk = state.worker_data[k]
        Base.require_one_based_indexing(wk)
        size(wk) == size(state.global_data) || throw(
            DimensionMismatch(
                "IntegralTaskAccumulator worker_data[$(k)] size $(size(wk)) != global_data size $(size(state.global_data)).",
            ),
        )
        (Base.mightalias(wk, state.local_data) || Base.mightalias(wk, state.global_data)) && throw(
            ArgumentError(
                "SYMMETRY_STATE_BUFFER_ALIAS: worker_data[$(k)] aliases local_data or global_data.",
            ),
        )
        for j in 1:(k - 1)
            Base.mightalias(wk, state.worker_data[j]) && throw(
                ArgumentError(
                    "SYMMETRY_STATE_BUFFER_ALIAS: distinct worker_data lanes $(j) and $(k) alias.",
                ),
            )
        end
    end
    tensor_plan = state.tensor_symmetry_plan
    cache = state.symmetry_reduction_cache
    if tensor_plan === nothing && cache === nothing
        (
            state.worker_coefficients === nothing &&
            state.local_coefficients === nothing &&
            state.global_coefficients === nothing &&
            state.scratch_data === nothing
        ) || throw(
            ArgumentError(
                "SYMMETRY_STATE_PARTIAL_BUFFERS: symmetry coefficient/scratch buffers must be nothing when tensor_symmetry_plan and symmetry_reduction_cache are nothing.",
            ),
        )
        return false
    end
    if tensor_plan === nothing || cache === nothing
        throw(
            ArgumentError(
                "SYMMETRY_STATE_PLAN_CACHE_MISMATCH: tensor_symmetry_plan and symmetry_reduction_cache must both be present or both be nothing.",
            ),
        )
    end
    state.spec.quantity === cache.quantity || throw(
        ArgumentError(
            "SYMMETRY_STATE_QUANTITY_MISMATCH: state spec quantity $(state.spec.quantity) != cache quantity $(cache.quantity).",
        ),
    )
    _verify_integral_symmetry_cache_binding(tensor_plan, cache)
    (
        state.worker_coefficients !== nothing &&
        state.local_coefficients !== nothing &&
        state.global_coefficients !== nothing &&
        state.scratch_data !== nothing
    ) || throw(
        ArgumentError(
            "SYMMETRY_STATE_MISSING_BUFFERS: symmetry-enabled IntegralTaskAccumulator requires non-nothing worker_coefficients, local_coefficients, global_coefficients, and scratch_data.",
        ),
    )
    wc = something(state.worker_coefficients)
    lc = something(state.local_coefficients)
    gc = something(state.global_coefficients)
    sd = something(state.scratch_data)
    Base.require_one_based_indexing(wc, lc, gc, sd)
    (!isempty(wc) && !isempty(sd)) || throw(
        ArgumentError(
            "SYMMETRY_STATE_EMPTY_BUFFERS: symmetry-enabled IntegralTaskAccumulator requires non-empty worker_coefficients and scratch_data.",
        ),
    )
    rank = cache.component_rank
    (1 <= rank <= 4 && ndims(state.global_data) == rank + 1) || throw(
        DimensionMismatch(
            "Symmetry global_data ndims $(ndims(state.global_data)) != expected $(rank + 1) for quantity=$(cache.quantity).",
        ),
    )
    axis_sizes = cache.axis_sizes
    @inbounds for d in 1:rank
        size(state.global_data, d + 1) == axis_sizes[d] || throw(
            DimensionMismatch(
                "Symmetry global_data axis $(d) length $(size(state.global_data, d + 1)) != expected $(axis_sizes[d]) for quantity=$(cache.quantity).",
            ),
        )
    end
    nE = size(state.global_data, 1)
    real_count = size(cache.full_real_basis, 2)
    imag_count = size(cache.full_imag_basis, 2)
    total_coeffs = real_count + imag_count
    (size(lc) == (nE, total_coeffs) && size(gc) == (nE, total_coeffs)) || throw(
        DimensionMismatch(
            "Symmetry local/global coefficient matrices must have size $((nE, total_coeffs)); got $(size(lc)) and $(size(gc)).",
        ),
    )
    (
        Base.mightalias(lc, gc) ||
        Base.mightalias(lc, state.global_data) ||
        Base.mightalias(gc, state.global_data) ||
        Base.mightalias(lc, state.local_data) ||
        Base.mightalias(gc, state.local_data)
    ) && throw(
        ArgumentError(
            "SYMMETRY_STATE_BUFFER_ALIAS: local_coefficients, global_coefficients, local_data, and global_data must not alias.",
        ),
    )
    for k in 1:nwd
        wk = state.worker_data[k]
        (Base.mightalias(lc, wk) || Base.mightalias(gc, wk)) && throw(
            ArgumentError(
                "SYMMETRY_STATE_BUFFER_ALIAS: local/global coefficients alias worker_data[$(k)].",
            ),
        )
    end
    nwc = length(wc)
    for i in 1:nwc
        ci = wc[i]
        Base.require_one_based_indexing(ci)
        size(ci) == (nE, total_coeffs) || throw(
            DimensionMismatch(
                "Symmetry worker_coefficients[$(i)] size $(size(ci)) != $((nE, total_coeffs)).",
            ),
        )
        (
            Base.mightalias(ci, state.global_data) ||
            Base.mightalias(ci, state.local_data) ||
            Base.mightalias(ci, lc) ||
            Base.mightalias(ci, gc)
        ) && throw(
            ArgumentError(
                "SYMMETRY_STATE_BUFFER_ALIAS: worker_coefficients[$(i)] aliases global/local buffers.",
            ),
        )
        for k in 1:nwd
            Base.mightalias(ci, state.worker_data[k]) && throw(
                ArgumentError(
                    "SYMMETRY_STATE_BUFFER_ALIAS: worker_coefficients[$(i)] aliases worker_data[$(k)].",
                ),
            )
        end
        for j in 1:(i - 1)
            Base.mightalias(ci, wc[j]) && throw(
                ArgumentError(
                    "SYMMETRY_STATE_BUFFER_ALIAS: distinct worker_coefficients lanes $(j) and $(i) alias.",
                ),
            )
        end
    end
    nsd = length(sd)
    for i in 1:nsd
        si = sd[i]
        Base.require_one_based_indexing(si)
        size(si) == size(state.global_data) || throw(
            DimensionMismatch(
                "Symmetry scratch_data[$(i)] size $(size(si)) != global_data size $(size(state.global_data)).",
            ),
        )
        (
            Base.mightalias(si, state.global_data) ||
            Base.mightalias(si, state.local_data) ||
            Base.mightalias(si, lc) ||
            Base.mightalias(si, gc)
        ) && throw(
            ArgumentError(
                "SYMMETRY_STATE_BUFFER_ALIAS: scratch_data[$(i)] aliases global/local buffers.",
            ),
        )
        for k in 1:nwd
            Base.mightalias(si, state.worker_data[k]) && throw(
                ArgumentError(
                    "SYMMETRY_STATE_BUFFER_ALIAS: scratch_data[$(i)] aliases worker_data[$(k)].",
                ),
            )
        end
        for j in 1:(i - 1)
            Base.mightalias(si, sd[j]) && throw(
                ArgumentError(
                    "SYMMETRY_STATE_BUFFER_ALIAS: distinct scratch_data slots $(j) and $(i) alias.",
                ),
            )
        end
        for j in 1:nwc
            Base.mightalias(si, wc[j]) && throw(
                ArgumentError(
                    "SYMMETRY_STATE_BUFFER_ALIAS: scratch_data[$(i)] aliases worker_coefficients[$(j)].",
                ),
            )
        end
    end
    return true
end

"""
Preserve the ten-argument response-symmetry accumulator constructor while
building the precomputed zero-allocation symmetry reduction cache automatically.
"""
function IntegralTaskAccumulator(
    spec::NormalizedTaskSpec,
    outputs::Vector{String},
    worker_data::Vector{A},
    local_data::A,
    global_data::A,
    tensor_symmetry_plan::Union{Nothing, ResponseTensorSymmetryPlan},
    worker_coefficients::Union{Nothing, Vector{Matrix{ComplexF64}}},
    local_coefficients::Union{Nothing, Matrix{ComplexF64}},
    global_coefficients::Union{Nothing, Matrix{ComplexF64}},
    scratch_data::Union{Nothing, Vector{A}},
) where {N, A <: AbstractArray{ComplexF64, N}}
    cache = _build_integral_symmetry_reduction_cache(spec, tensor_symmetry_plan, size(global_data))
    state = IntegralTaskAccumulator{N, A}(
        spec,
        outputs,
        worker_data,
        local_data,
        global_data,
        tensor_symmetry_plan,
        worker_coefficients,
        local_coefficients,
        global_coefficients,
        scratch_data,
        cache,
    )
    _validate_integral_symmetry_state(state)
    return state
end

"""
Per-task band/subspace labels and worker/local/global complex slice matrices with their output paths.

Each logical k point has a unique owner before deterministic reduction.
"""
mutable struct KSliceTaskAccumulator
    spec::NormalizedTaskSpec
    band_label::Union{Nothing, Int, Symbol, String}
    band_group::Union{Nothing, Vector{Int}}
    outputs::Vector{String}
    worker_data::Vector{Matrix{ComplexF64}}
    local_data::Matrix{ComplexF64}
    global_data::Matrix{ComplexF64}
    metric_contribution::Symbol
end

# Preserve the primary output constructor while tracking metric decomposition explicitly.
KSliceTaskAccumulator(spec, band, group, outputs, workers, local_data, global_data) =
    KSliceTaskAccumulator(spec, band, group, outputs, workers, local_data, global_data, :total)

"""
Copied Cartesian indices, photon momentum and fractional slice origin/spanning vectors shared by the validated bundle.
"""
struct NormalizedRunControls
    tensor_indices::Vector{Int}
    photon_momentum::Vector{Float64}
    kslice_origin::Vector{Float64}
    kslice_vector_1::Vector{Float64}
    kslice_vector_2::Vector{Float64}
end

# Normalize shared tensor/momentum/slice controls and reject incompatible task ranks or Cartesian axis limits.
function _normalized_run_controls(cfg::EffectiveTaskConfig, specs::Vector{NormalizedTaskSpec})
    ranks = unique(expected_cidx_rank.(specs))
    if length(ranks) != 1
        is_mixed_rank_integral_current_bundle(specs) ||
            error("Mixed tasks require incompatible tensor_indices ranks: got $(ranks).")
        return NormalizedRunControls(
            Int[],
            Float64[x for x in cfg.photon_momentum],
            Float64[x for x in cfg.kslice_origin],
            Float64[x for x in cfg.kslice_vector_1],
            Float64[x for x in cfg.kslice_vector_2],
        )
    end
    limits = unique(Tuple(tensor_axis_limits(spec, cfg.spatial_dimension)) for spec in specs)
    length(limits) == 1 ||
        error("Mixed tasks require incompatible tensor_indices axis limits: got $(limits).")
    return NormalizedRunControls(
        normalize_cartesian_indices(cfg.tensor_indices, collect(first(limits)), "tensor_indices"),
        Float64[x for x in cfg.photon_momentum],
        Float64[x for x in cfg.kslice_origin],
        Float64[x for x in cfg.kslice_vector_1],
        Float64[x for x in cfg.kslice_vector_2],
    )
end

# Return the task's integral or real/imaginary slice output paths, honoring real-only and band/subspace naming contracts.
function _bundle_outputs(
    ctx::RunContext,
    spec::NormalizedTaskSpec;
    band::Union{Nothing, Int, Symbol, String} = nothing,
)
    if spec.calculation == :integral
        return String[result_output_path(ctx, spec.quantity, spec.method, spec.calculation)]
    end
    if is_real_only_kslice_quantity(spec.quantity)
        return String[result_output_path(
            ctx,
            spec.quantity,
            spec.method,
            spec.calculation;
            band = band,
        )]
    end
    return String[
        result_output_path(
            ctx,
            spec.quantity,
            spec.method,
            spec.calculation;
            part = :r,
            band = band,
        ),
        result_output_path(
            ctx,
            spec.quantity,
            spec.method,
            spec.calculation;
            part = :i,
            band = band,
        ),
    ]
end

# Construct integral state.
function _make_integral_state(
    cfg::EffectiveTaskConfig,
    ctx::RunContext,
    spec::NormalizedTaskSpec,
    num_reduction_lanes::Int;
    response_symmetry_plan = nothing,
    num_scratch_workers::Int = Threads.nthreads(),
)
    num_photon_energies = length(cfg.photon_energies)
    axis_sizes = tensor_axis_limits(spec, Int(cfg.spatial_dimension))
    response_size = (num_photon_energies, axis_sizes...)
    tensor_plan =
        response_symmetry_plan === nothing ? nothing :
        response_tensor_symmetry_plan(response_symmetry_plan, spec.quantity)
    worker_data =
        tensor_plan === nothing ?
        [zeros(ComplexF64, response_size) for _ in 1:num_reduction_lanes] :
        Array{ComplexF64, length(response_size)}[]
    coefficient_size =
        tensor_plan === nothing ? nothing :
        (num_photon_energies, size(tensor_plan.basis, 2) + size(tensor_plan.imaginary_basis, 2))
    worker_coefficients =
        tensor_plan === nothing ? nothing :
        [zeros(ComplexF64, coefficient_size) for _ in 1:num_reduction_lanes]
    scratch_data =
        tensor_plan === nothing ? nothing :
        [zeros(ComplexF64, response_size) for _ in 1:num_scratch_workers]
    outputs = _bundle_outputs(ctx, spec)
    cfg.photon_momentum_path === nothing ||
        push!(outputs, first(outputs) * ".photon_momentum_path.toml")
    return IntegralTaskAccumulator(
        spec,
        outputs,
        worker_data,
        zeros(ComplexF64, response_size),
        zeros(ComplexF64, response_size),
        tensor_plan,
        worker_coefficients,
        tensor_plan === nothing ? nothing : zeros(ComplexF64, coefficient_size),
        tensor_plan === nothing ? nothing : zeros(ComplexF64, coefficient_size),
        scratch_data,
    )
end

# Select the lane-owned full tensor or symmetry scratch tensor after verifying symmetry plan/cache binding.
function integral_accumulator_target(
    state::IntegralTaskAccumulator,
    lane_id::Int,
    scratch_worker_id::Int,
)
    tensor_plan = state.tensor_symmetry_plan
    cache = state.symmetry_reduction_cache
    (tensor_plan === nothing) == (cache === nothing) || throw(
        ArgumentError(
            "SYMMETRY_STATE_PLAN_CACHE_MISMATCH: tensor_symmetry_plan and symmetry_reduction_cache must both be present or both be nothing.",
        ),
    )
    if tensor_plan !== nothing
        _verify_integral_symmetry_cache_binding(tensor_plan, something(cache))
        state.scratch_data !== nothing || throw(
            ArgumentError(
                "SYMMETRY_STATE_MISSING_BUFFERS: symmetry-enabled IntegralTaskAccumulator requires scratch_data.",
            ),
        )
        return something(state.scratch_data)[scratch_worker_id]
    end
    return state.worker_data[lane_id]
end

# Return selected Cartesian tuples for a compact response kernel without per-k-point allocation.
function integral_symmetry_component_vectors(state::IntegralTaskAccumulator)
    tensor_plan = state.tensor_symmetry_plan
    cache = state.symmetry_reduction_cache
    (tensor_plan === nothing) == (cache === nothing) || throw(
        ArgumentError(
            "SYMMETRY_STATE_PLAN_CACHE_MISMATCH: tensor_symmetry_plan and symmetry_reduction_cache must both be present or both be nothing.",
        ),
    )
    cache === nothing && return nothing
    _verify_integral_symmetry_cache_binding(something(tensor_plan), cache)
    cache.selected_component_kernel || return nothing
    return cache.component_vectors
end

# Return precomputed rank-3 Cartesian index tuples for a compact response kernel without allocation.
function integral_symmetry_component_tuples_3(state::IntegralTaskAccumulator)
    tensor_plan = state.tensor_symmetry_plan
    cache = state.symmetry_reduction_cache
    (tensor_plan === nothing) == (cache === nothing) || throw(
        ArgumentError(
            "SYMMETRY_STATE_PLAN_CACHE_MISMATCH: tensor_symmetry_plan and symmetry_reduction_cache must both be present or both be nothing.",
        ),
    )
    cache === nothing && return nothing
    _verify_integral_symmetry_cache_binding(something(tensor_plan), cache)
    cache.selected_component_kernel || return nothing
    cache.component_rank == 3 || throw(
        DimensionMismatch("Expected rank-3 symmetry components, got rank=$(cache.component_rank)."),
    )
    return cache.component_tuples_3
end

# Return precomputed rank-4 Cartesian index tuples for a compact response kernel without allocation.
function integral_symmetry_component_tuples_4(state::IntegralTaskAccumulator)
    tensor_plan = state.tensor_symmetry_plan
    cache = state.symmetry_reduction_cache
    (tensor_plan === nothing) == (cache === nothing) || throw(
        ArgumentError(
            "SYMMETRY_STATE_PLAN_CACHE_MISMATCH: tensor_symmetry_plan and symmetry_reduction_cache must both be present or both be nothing.",
        ),
    )
    cache === nothing && return nothing
    _verify_integral_symmetry_cache_binding(something(tensor_plan), cache)
    cache.selected_component_kernel || return nothing
    cache.component_rank == 4 || throw(
        DimensionMismatch("Expected rank-4 symmetry components, got rank=$(cache.component_rank)."),
    )
    return cache.component_tuples_4
end

# Select the original compact Cartesian components independently of sum storage.
function _integral_symmetry_component_vectors(spec, tensor_plan, num_axes::Int)
    tensor_plan === nothing && return nothing
    tensor_plan.accumulation_path == :selected_component_kernel_compact_coefficients ||
        return nothing
    components = response_component_tuples(spec.quantity, num_axes)
    return [Int[components[index]...] for index in tensor_plan.raw_component_indices]
end

# Clear thread-local raw-component scratch tensors before one k point after validating all task symmetry states and cross-task independence atomically.
function prepare_integral_symmetry_scratch!(states, scratch_worker_id::Int)
    Base.require_one_based_indexing(states)
    nstates = length(states)
    for idx in 1:nstates
        state = states[idx]
        _validate_integral_symmetry_state(state) || continue
        sd = something(state.scratch_data)
        1 <= scratch_worker_id <= length(sd) || throw(BoundsError(sd, scratch_worker_id))
        scratch = sd[scratch_worker_id]
        for prev_idx in 1:(idx - 1)
            prev_state = states[prev_idx]
            (
                Base.mightalias(scratch, prev_state.local_data) ||
                Base.mightalias(scratch, prev_state.global_data)
            ) && throw(
                ArgumentError(
                    "SYMMETRY_STATE_BUFFER_ALIAS: task $(idx) scratch_data aliases task $(prev_idx) local/global data.",
                ),
            )
            for wk in prev_state.worker_data
                Base.mightalias(scratch, wk) && throw(
                    ArgumentError(
                        "SYMMETRY_STATE_BUFFER_ALIAS: task $(idx) scratch_data aliases task $(prev_idx) worker_data.",
                    ),
                )
            end
            prev_state.tensor_symmetry_plan === nothing && continue
            prev_sd = something(prev_state.scratch_data)
            if 1 <= scratch_worker_id <= length(prev_sd) &&
               Base.mightalias(scratch, prev_sd[scratch_worker_id])
                throw(
                    ArgumentError(
                        "SYMMETRY_STATE_BUFFER_ALIAS: distinct tasks $(prev_idx) and $(idx) share aliased scratch_data[$(scratch_worker_id)].",
                    ),
                )
            end
            for pc in something(prev_state.worker_coefficients)
                Base.mightalias(scratch, pc) && throw(
                    ArgumentError(
                        "SYMMETRY_STATE_BUFFER_ALIAS: task $(idx) scratch_data aliases task $(prev_idx) worker_coefficients.",
                    ),
                )
            end
        end
    end
    for idx in 1:nstates
        state = states[idx]
        state.tensor_symmetry_plan === nothing && continue
        fill!(something(state.scratch_data)[scratch_worker_id], COMPLEX_ZERO)
    end
    return nothing
end

# Validate single-state symmetry contraction shapes, non-empty energy axis, 1-based indexing, column bounds, cache binding, and non-aliasing without allocation.
function _validate_accumulate_integral_symmetry_state(
    scratch::AbstractArray{ComplexF64},
    coefficients::Matrix{ComplexF64},
    cache::IntegralSymmetryReductionCache,
)
    cols = cache.component_column_indices
    rb = cache.real_basis
    ib = cache.imag_basis
    Base.require_one_based_indexing(scratch, coefficients, cols, rb, ib)
    Base.mightalias(scratch, coefficients) && throw(
        ArgumentError("SYMMETRY_STATE_BUFFER_ALIAS: scratch and coefficients must not alias."),
    )
    rank = cache.component_rank
    (1 <= rank <= 4 && ndims(scratch) == rank + 1) || throw(
        DimensionMismatch(
            "Symmetry scratch ndims $(ndims(scratch)) != expected $(rank + 1) for quantity=$(cache.quantity).",
        ),
    )
    axis_sizes = cache.axis_sizes
    @inbounds for d in 1:rank
        size(scratch, d + 1) == axis_sizes[d] || throw(
            DimensionMismatch(
                "Symmetry scratch axis $(d) length $(size(scratch, d + 1)) != expected $(axis_sizes[d]) for quantity=$(cache.quantity).",
            ),
        )
    end
    nE = size(scratch, 1)
    nE > 0 || throw(
        DimensionMismatch(
            "Symmetry scratch energy axis must be non-empty; got size $(size(scratch)).",
        ),
    )
    nraw = length(cols)
    real_count = size(rb, 2)
    imag_count = size(ib, 2)
    size(rb, 1) == nraw && size(ib, 1) == nraw || throw(
        DimensionMismatch(
            "Symmetry basis row counts ($(size(rb, 1)), $(size(ib, 1))) != raw component count $(nraw).",
        ),
    )
    size(coefficients, 1) == nE && size(coefficients, 2) == real_count + imag_count || throw(
        DimensionMismatch(
            "Symmetry coefficient matrix size $(size(coefficients)) != ($nE, $(real_count + imag_count)).",
        ),
    )
    total_len = length(scratch)
    if nraw > 0
        min_col = minimum(cols)
        max_col = maximum(cols)
        min_col >= 1 && Base.checked_mul(nE, max_col) <= total_len ||
            throw(BoundsError(scratch, min_col < 1 ? min_col : Base.checked_mul(nE, max_col)))
    end
    _verify_integral_symmetry_cache_binding(cache.plan_ref, cache)
    return nothing
end

# Contract one precomputed symmetry scratch tensor into lane-owned invariant coefficients without splats or allocation.
function _accumulate_integral_symmetry_state!(
    scratch::AbstractArray{ComplexF64},
    coefficients::Matrix{ComplexF64},
    cache::IntegralSymmetryReductionCache,
)
    _validate_accumulate_integral_symmetry_state(scratch, coefficients, cache)
    cols = cache.component_column_indices
    rb = cache.real_basis
    ib = cache.imag_basis
    nE = size(scratch, 1)
    nraw = length(cols)
    nraw == 0 && return nothing
    real_count = size(rb, 2)
    imag_count = size(ib, 2)
    @inbounds for basis_index in 1:real_count
        for energy_index in 1:nE
            value = 0.0
            for r in 1:nraw
                col = cols[r]
                value += rb[r, basis_index] * real(scratch[energy_index + (col - 1) * nE])
            end
            coefficients[energy_index, basis_index] += value
        end
    end
    @inbounds for basis_index in 1:imag_count
        col_out = real_count + basis_index
        for energy_index in 1:nE
            value = 0.0
            for r in 1:nraw
                col = cols[r]
                value += ib[r, basis_index] * imag(scratch[energy_index + (col - 1) * nE])
            end
            coefficients[energy_index, col_out] += value
        end
    end
    return nothing
end

# Two-phase contraction of raw scratch components into lane-owned invariant coefficients (all states validated before any write).
function accumulate_integral_symmetry_coefficients!(states, lane_id::Int, scratch_worker_id::Int)
    Base.require_one_based_indexing(states)
    nstates = length(states)
    for idx in 1:nstates
        state = states[idx]
        _validate_integral_symmetry_state(state) || continue
        sd = something(state.scratch_data)
        wc = something(state.worker_coefficients)
        1 <= scratch_worker_id <= length(sd) || throw(BoundsError(sd, scratch_worker_id))
        1 <= lane_id <= length(wc) || throw(BoundsError(wc, lane_id))
        scratch = sd[scratch_worker_id]
        coefficients = wc[lane_id]
        cache = something(state.symmetry_reduction_cache)
        _validate_accumulate_integral_symmetry_state(scratch, coefficients, cache)
        for prev_idx in 1:(idx - 1)
            prev_state = states[prev_idx]
            prev_state.tensor_symmetry_plan === nothing && continue
            prev_coeff = something(prev_state.worker_coefficients)[lane_id]
            prev_scratch = something(prev_state.scratch_data)[scratch_worker_id]
            (
                Base.mightalias(scratch, prev_scratch) ||
                Base.mightalias(coefficients, prev_scratch) ||
                Base.mightalias(scratch, prev_coeff) ||
                Base.mightalias(coefficients, prev_coeff)
            ) && throw(
                ArgumentError(
                    "SYMMETRY_STATE_BUFFER_ALIAS: cross-task symmetry scratch/coefficient buffers alias between tasks $(prev_idx) and $(idx).",
                ),
            )
        end
    end
    for idx in 1:nstates
        state = states[idx]
        state.tensor_symmetry_plan === nothing && continue
        scratch = something(state.scratch_data)[scratch_worker_id]
        coefficients = something(state.worker_coefficients)[lane_id]
        cache = something(state.symmetry_reduction_cache)
        _accumulate_integral_symmetry_state!(scratch, coefficients, cache)
    end
    return nothing
end

# Reconstruct the complete response tensor from reduced invariant coefficients using the frozen symmetry snapshot after full validation.
function reconstruct_integral_symmetry_tensor!(state::IntegralTaskAccumulator)
    _validate_integral_symmetry_state(state) || return state.global_data
    cache = something(state.symmetry_reduction_cache)
    coefficients = something(state.global_coefficients)
    components = response_component_tuples(state.spec.quantity, size(state.global_data, 2))
    full_rb = cache.full_real_basis
    full_ib = cache.full_imag_basis
    ncomp = length(components)
    (
        size(full_rb, 1) == ncomp &&
        size(full_ib, 1) == ncomp &&
        size(cache.real_proj_basis, 1) == ncomp &&
        size(cache.imag_proj_basis, 1) == ncomp &&
        length(cache.real_forbidden) == ncomp &&
        length(cache.imag_forbidden) == ncomp
    ) || throw(
        DimensionMismatch(
            "Symmetry reconstruction basis/projector rows do not match component count $(ncomp).",
        ),
    )
    raw_re = zeros(Float64, ncomp)
    raw_im = zeros(Float64, ncomp)
    proj_re = zeros(Float64, ncomp)
    proj_im = zeros(Float64, ncomp)
    real_count = size(full_rb, 2)
    fill!(state.global_data, COMPLEX_ZERO)
    for energy_index in axes(state.global_data, 1)
        for component_index in 1:ncomp
            real_value = 0.0
            for basis_index in 1:real_count
                real_value +=
                    full_rb[component_index, basis_index] *
                    real(coefficients[energy_index, basis_index])
            end
            imaginary_value = 0.0
            for basis_index in axes(full_ib, 2)
                imaginary_value +=
                    full_ib[component_index, basis_index] *
                    real(coefficients[energy_index, real_count + basis_index])
            end
            raw_re[component_index] = real_value
            raw_im[component_index] = imaginary_value
        end
        _project_response_vector!(proj_re, raw_re, cache.real_proj_basis, cache.real_forbidden)
        _project_response_vector!(proj_im, raw_im, cache.imag_proj_basis, cache.imag_forbidden)
        for (component_index, component) in enumerate(components)
            state.global_data[energy_index, component...] =
                complex(proj_re[component_index], proj_im[component_index])
        end
    end
    return state.global_data
end

# Construct kslice state.
function _make_kslice_state(
    ctx::RunContext,
    spec::NormalizedTaskSpec,
    num_u_points::Int,
    num_v_points::Int,
    num_workers::Int;
    band::Union{Nothing, Int, Symbol, String} = nothing,
    band_group::Union{Nothing, Vector{Int}} = nothing,
)
    worker_data = [zeros(ComplexF64, num_u_points, num_v_points) for _ in 1:num_workers]
    return KSliceTaskAccumulator(
        spec,
        band,
        band_group,
        _bundle_outputs(ctx, spec; band = band),
        worker_data,
        zeros(ComplexF64, num_u_points, num_v_points),
        zeros(ComplexF64, num_u_points, num_v_points),
    )
end

# Return the first accumulator matching a quantity/method pair, or nothing if absent.
function _find_state(states, quantity::Symbol, method::Symbol)
    for state in states
        if state.spec.quantity == quantity && state.spec.method == method
            return state
        end
    end
    return nothing
end

# Find an original dense task accumulator with concrete rank/storage, or nothing.
# Paired original-row views are constructed only after this cold lookup.
function _find_integral_state(states, quantity::Symbol, method::Symbol, ::Val{N}) where {N}
    state = _find_state(states, quantity, method)
    state === nothing && return nothing
    return state::IntegralTaskAccumulator{N, Array{ComplexF64, N}}
end

# Collect all accumulators matching a quantity/method pair in their original order.
function _find_states(states, quantity::Symbol, method::Symbol)
    return [
        state for state in states if state.spec.quantity == quantity && state.spec.method == method
    ]
end

# Test whether the accumulator collection contains a matching quantity/method pair.
function _state_exists(states, quantity::Symbol, method::Symbol)
    return _find_state(states, quantity, method) !== nothing
end
