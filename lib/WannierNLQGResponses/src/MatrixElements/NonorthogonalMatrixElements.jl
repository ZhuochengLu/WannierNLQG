"""Band-gauge localized geometry plus the off-diagonal covariant position derivative."""
struct NonorthogonalPositionMatrixData{P, O}
    base::P
    generalized_derivatives::Array{ComplexF64, 4}
    energy_derivatives::Matrix{Float64}
    energy_second_derivatives::Array{Float64, 3}
    denominator_regularization_ev::Float64
    optical_cutoff::O
    second_order_generation::Base.RefValue{UInt64}
end

# Preserve the existing five-argument expert constructor without optional optical work.
NonorthogonalPositionMatrixData(base, derivative, gradient, hessian, eta) =
    NonorthogonalPositionMatrixData(
        base,
        derivative,
        gradient,
        hessian,
        eta,
        nothing,
        Ref(typemax(UInt64)),
    )
# Preserve the existing six-argument expert constructor with uninitialized second-order generation.
NonorthogonalPositionMatrixData(base, derivative, gradient, hessian, eta, optical_cutoff) =
    NonorthogonalPositionMatrixData(
        base,
        derivative,
        gradient,
        hessian,
        eta,
        optical_cutoff,
        Ref(typemax(UInt64)),
    )

"""Expose ordinary position channels through the shared k-point data interface."""
function Base.getproperty(data::NonorthogonalPositionMatrixData, name::Symbol)
    name in (
        :base,
        :optical_cutoff,
        :generalized_derivatives,
        :energy_derivatives,
        :energy_second_derivatives,
        :denominator_regularization_ev,
        :second_order_generation,
    ) && return getfield(data, name)
    return getproperty(getfield(data, :base), name)
end

"""Slot-owned metric diagnostics, preallocated LAPACK workspaces, direct Fourier and geometry scratch; no global model cache exists."""
mutable struct NonorthogonalMatrixScratch
    fourier_factors::Vector{ComplexF64}
    metric_diagnostics::IdDict{Any, NamedTuple}
    mesh_diagnostics::Dict{Symbol, Float64}
    metric_eigenvalues_workspace::DenseSpectra.HermitianEigenvaluesWorkspace
    generalized_spectrum_workspace::DenseSpectra.GeneralizedHermitianEigenWorkspace
    collinear_block_workspaces::Vector{DenseSpectra.GeneralizedHermitianEigenWorkspace}
    collinear_values::Vector{Float64}
    collinear_vectors::Matrix{ComplexF64}
    collinear_sorted_values::Vector{Float64}
    collinear_sorted_vectors::Matrix{ComplexF64}
    collinear_block_h::Matrix{ComplexF64}
    collinear_block_s::Matrix{ComplexF64}
    collinear_order::Vector{Int}
    diag_eff_h::Matrix{ComplexF64}
    diag_eff_s::Matrix{ComplexF64}
    diag_tmp1::Matrix{ComplexF64}
    diag_tmp2::Matrix{ComplexF64}
    diag_vectors::Matrix{ComplexF64}
    r_cart::Matrix{Float64}
    inv_lattice::Matrix{Float64}
    op_phase::Vector{ComplexF64}
    op_w1::Matrix{ComplexF64}
    op_w2::Matrix{ComplexF64}
    op_center_phases::Vector{ComplexF64}
    op_h::Matrix{ComplexF64}
    op_s::Matrix{ComplexF64}
    op_h_raw::Matrix{ComplexF64}
    op_s_raw::Matrix{ComplexF64}
    op_dh::Array{ComplexF64, 3}
    op_ds::Array{ComplexF64, 3}
    op_r::Union{Nothing, Array{ComplexF64, 3}}
    op_d2h_sym::Union{Nothing, Array{ComplexF64, 3}}
    op_d2s_sym::Union{Nothing, Array{ComplexF64, 3}}
    op_d2h::Union{Nothing, Array{ComplexF64, 4}}
    op_d2s::Union{Nothing, Array{ComplexF64, 4}}
    op_dr::Union{Nothing, Array{ComplexF64, 4}}
    op_cache_key::Any
    op_has_hs::Bool
    op_has_first::Bool
    op_has_ddh::Bool
    op_has_dds_dr::Bool
    geom_dh::Union{Nothing, Array{ComplexF64, 3}}
    geom_ds::Union{Nothing, Array{ComplexF64, 3}}
    geom_B_src::Union{Nothing, Array{ComplexF64, 3}}
    geom_B::Union{Nothing, Array{ComplexF64, 3}}
    geom_D::Union{Nothing, Array{ComplexF64, 3}}
    geom_N::Union{Nothing, Array{ComplexF64, 3}}
    geom_berry::Union{Nothing, Array{ComplexF64, 3}}
    geom_vel::Union{Nothing, Array{ComplexF64, 3}}
    geom_dE::Union{Nothing, Matrix{Float64}}
    geom_gen::Union{Nothing, Array{ComplexF64, 4}}
    geom_dB::Union{Nothing, Array{ComplexF64, 4}}
    geom_dD::Union{Nothing, Array{ComplexF64, 4}}
    geom_d2E::Union{Nothing, Array{Float64, 3}}
    geom_hd::Union{Nothing, Matrix{ComplexF64}}
    geom_sd::Union{Nothing, Matrix{ComplexF64}}
    geom_bd::Union{Nothing, Matrix{ComplexF64}}
    geom_tmp3::Union{Nothing, Matrix{ComplexF64}}
    curv_S_full::Union{Nothing, Matrix{ComplexF64}}
    curv_S_chol::Union{Nothing, Matrix{ComplexF64}}
    curv_beta::Union{Nothing, Array{ComplexF64, 3}}
    curv_dbeta::Union{Nothing, Array{ComplexF64, 4}}
    curv_lower::Union{Nothing, Array{ComplexF64, 4}}
    curv_band::Union{Nothing, Array{ComplexF64, 4}}
    curv_tmp1::Union{Nothing, Matrix{ComplexF64}}
    curv_tmp2::Union{Nothing, Matrix{ComplexF64}}
    allocated_spin_representation::Symbol
    allocated_spin_ordering::Symbol
    allocated_has_position::Bool
end

# Clear nonorthogonal Direct operator cache flags whenever shared scratch buffers are invalidated or overwritten.
@inline function _invalidate_direct_operator_cache!(scratch::NonorthogonalMatrixScratch)
    scratch.op_cache_key = nothing
    scratch.op_has_hs = false
    scratch.op_has_first = false
    scratch.op_has_ddh = false
    scratch.op_has_dds_dr = false
    return nothing
end

# Test whether a nonorthogonal capability plan needs any first-order operator derivatives or position.
@inline function _nonorthogonal_needs_first_order(plan::MatrixElementPlan)
    return any(
        kind -> has_capability(plan, kind),
        (
            HAMILTONIAN_DERIVATIVES,
            HAMILTONIAN_SECOND_DERIVATIVES,
            WANNIER_POSITION,
            INTERNAL_CONNECTION,
            INTERNAL_CONNECTION_DERIVATIVES,
            GAUGE_CORRECTION,
            BERRY_CONNECTION,
            VELOCITY_VERTICES,
            WANNIER_CURVATURE,
            OPTICAL_CUTOFF_VERTICES,
        ),
    )
end

# Test whether a nonorthogonal plan needs second-order scalar geometry (generalized_derivatives / Hessian).
@inline function _nonorthogonal_needs_second_order_geometry(plan::MatrixElementPlan)
    return has_capability(plan, HAMILTONIAN_SECOND_DERIVATIVES) ||
           is_requested(plan, INTERNAL_CONNECTION_DERIVATIVES) ||
           has_capability(plan, OPTICAL_CUTOFF_VERTICES)
end

# Test whether a nonorthogonal plan requires second-order Hamiltonian Fourier channels.
@inline _nonorthogonal_needs_ddh(plan::MatrixElementPlan) =
    _nonorthogonal_needs_second_order_geometry(plan)

# Test whether a nonorthogonal plan requires second-order overlap and position derivative channels.
@inline _nonorthogonal_needs_dds_dr(plan::MatrixElementPlan) =
    _nonorthogonal_needs_second_order_geometry(plan) || has_capability(plan, WANNIER_CURVATURE)

# Build an immutable preparation binding token for a nonorthogonal localized model and plan.
function _workspace_preparation_binding(model::NonorthogonalLocalizedModel, plan::MatrixElementPlan)
    return (
        objectid(model),
        scientific_data_generation(model),
        objectid(model.hamiltonian_r),
        objectid(model.overlap_r),
        objectid(model.position_r),
        objectid(model.r_vectors),
        objectid(model.lattice),
        plan.wannier_center_convention,
        plan.spatial_dimension,
    )
end

# Bind cached nonorthogonal spectra to both model/plan preparation identity and active Mixed-FFT provider.
function _nonorthogonal_spectrum_binding(
    workspace::MatrixElementWorkspace,
    model::NonorthogonalLocalizedModel,
)
    provider = _mixed_provider(workspace)
    return (
        _workspace_preparation_binding(model, workspace.plan),
        provider === nothing ? nothing : objectid(provider),
    )
end

"""Reject an orthogonal model paired with metric-specific storage before any numerical work."""
function prepare_real_space!(
    workspace::MatrixElementWorkspace{D, NonorthogonalMatrixScratch, I},
    model::Union{TightBindingModel, AnalyticKModel},
) where {D, I}
    throw(ArgumentError("metric-aware workspace cannot evaluate an orthogonal model"))
end

"""Reject cross-backend spectrum evaluation instead of falling through to ordinary diagonalization."""
function compute_spectrum!(
    workspace::MatrixElementWorkspace{D, NonorthogonalMatrixScratch, I},
    model::Union{TightBindingModel, AnalyticKModel},
    kpoint::AbstractVector{<:Real},
) where {D, I}
    throw(ArgumentError("metric-aware workspace cannot evaluate an orthogonal model"))
end

"""Allocate the common eigensystem owner with an explicit nonorthogonal position payload."""
function _nonorthogonal_kpoint_data(model::NonorthogonalLocalizedModel, plan)
    data = KPointMatrixData(model.num_orbitals, model.num_r_vectors, plan)
    data.position === nothing && return data
    position = NonorthogonalPositionMatrixData(
        data.position,
        zeros(
            ComplexF64,
            model.num_orbitals,
            model.num_orbitals,
            plan.spatial_dimension,
            plan.spatial_dimension,
        ),
        zeros(Float64, model.num_orbitals, plan.spatial_dimension),
        zeros(Float64, model.num_orbitals, plan.spatial_dimension, plan.spatial_dimension),
        plan.denominator_regularization,
        has_capability(plan, OPTICAL_CUTOFF_VERTICES) ?
        NonorthogonalOpticalCutoffData(data.spectrum, plan.wannier_center_convention) : nothing,
    )
    return KPointMatrixData(
        data.spectrum,
        data.fourier_factors,
        data.hamiltonian,
        position,
        data.spin,
        data.spin_velocity,
        data.computed_mask,
        data.generation,
        data.kpoint,
        data.subspace_position,
        data.spectral_gap_tolerance,
        data.position_regularization_ev,
        data.spin_degeneracy_threshold_ev,
        data.metric_external,
        data.metric_external_generation,
        data.metric_completion_required,
    )
end

"""Validate supported scalar capabilities and the shared D_eta parameter in eV."""
function _validate_nonorthogonal_plan(plan::MatrixElementPlan)
    supported = (
        SPECTRUM,
        ENERGY_DIFFERENCES,
        HAMILTONIAN_DERIVATIVES,
        HAMILTONIAN_SECOND_DERIVATIVES,
        WANNIER_POSITION,
        INTERNAL_CONNECTION,
        INTERNAL_CONNECTION_DERIVATIVES,
        GAUGE_CORRECTION,
        BERRY_CONNECTION,
        VELOCITY_VERTICES,
        WANNIER_CURVATURE,
        OPTICAL_CUTOFF_VERTICES,
    )
    all(kind -> !has_capability(plan, kind) || kind in supported, _ALL_MATRIX_ELEMENT_KINDS) ||
        throw(
            ArgumentError("nonorthogonal backend does not support the requested matrix capability"),
        )
    isfinite(plan.denominator_regularization) && plan.denominator_regularization >= 0 || throw(
        ArgumentError(
            "nonorthogonal denominator_regularization must be finite and nonnegative, in eV",
        ),
    )
    plan.source_gauge_required &&
        throw(ArgumentError("nonorthogonal source-gauge conversion is not supported"))
    return plan
end

"""Admit position capabilities only when the model carries a validated position operator."""
function _validate_nonorthogonal_operators(model::NonorthogonalLocalizedModel, plan)
    plan.wannier_center_convention != CONVENTION_I ||
        model.orbital_centers_cartesian !== nothing ||
        throw(ArgumentError("Convention I requires explicit localized orbital centers"))
    (
        model.position_r !== nothing ||
        !any(
            kind -> has_capability(plan, kind),
            (
                WANNIER_POSITION,
                INTERNAL_CONNECTION,
                INTERNAL_CONNECTION_DERIVATIVES,
                GAUGE_CORRECTION,
                BERRY_CONNECTION,
                VELOCITY_VERTICES,
                WANNIER_CURVATURE,
            ),
        )
    ) || throw(
        ArgumentError("nonorthogonal position capability requires an admitted position operator"),
    )
    return model
end

"""Build metric-aware work storage while preserving the common matrix and batch interfaces."""
function MatrixElementWorkspace(
    model::NonorthogonalLocalizedModel,
    plan::MatrixElementPlan,
    sources::MatrixElementSources = MatrixElementSources(),
)
    _validate_nonorthogonal_plan(plan)
    _validate_nonorthogonal_operators(model, plan)
    all(x -> x === nothing, (sources.spin, sources.spin_velocity, sources.derivative_overlap)) ||
        throw(ArgumentError("nonorthogonal scalar backend accepts only localized H/S/r"))
    data = _nonorthogonal_kpoint_data(model, plan)
    n = model.num_orbitals
    collinear = model.spin_representation == :collinear
    collinear_block_ws = if collinear
        up, down = _localized_spin_indices(n, model.spin_ordering)
        DenseSpectra.GeneralizedHermitianEigenWorkspace[
            DenseSpectra.GeneralizedHermitianEigenWorkspace(length(up)),
            DenseSpectra.GeneralizedHermitianEigenWorkspace(length(down)),
        ]
    else
        DenseSpectra.GeneralizedHermitianEigenWorkspace[]
    end
    half_n = collinear ? length(first(_localized_spin_indices(n, model.spin_ordering))) : 0
    nr = model.num_r_vectors
    needs_first = _nonorthogonal_needs_first_order(plan)
    needs_second = _nonorthogonal_needs_second_order_geometry(plan)
    needs_ddh = _nonorthogonal_needs_ddh(plan)
    needs_dds_dr = _nonorthogonal_needs_dds_dr(plan)
    needs_geom = any(
        kind -> has_capability(plan, kind),
        (
            INTERNAL_CONNECTION,
            INTERNAL_CONNECTION_DERIVATIVES,
            GAUGE_CORRECTION,
            BERRY_CONNECTION,
            VELOCITY_VERTICES,
        ),
    )
    needs_curv = has_capability(plan, WANNIER_CURVATURE)
    has_pos = model.position_r !== nothing
    conv_i = plan.wannier_center_convention == CONVENTION_I
    scratch = NonorthogonalMatrixScratch(
        data.fourier_factors,
        IdDict{Any, NamedTuple}(),
        Dict{Symbol, Float64}(),
        DenseSpectra.HermitianEigenvaluesWorkspace(n),
        DenseSpectra.GeneralizedHermitianEigenWorkspace(n),
        collinear_block_ws,
        collinear ? Vector{Float64}(undef, n) : Float64[],
        collinear ? Matrix{ComplexF64}(undef, n, n) : Matrix{ComplexF64}(undef, 0, 0),
        collinear ? Vector{Float64}(undef, n) : Float64[],
        collinear ? Matrix{ComplexF64}(undef, n, n) : Matrix{ComplexF64}(undef, 0, 0),
        collinear ? Matrix{ComplexF64}(undef, half_n, half_n) : Matrix{ComplexF64}(undef, 0, 0),
        collinear ? Matrix{ComplexF64}(undef, half_n, half_n) : Matrix{ComplexF64}(undef, 0, 0),
        collinear ? Vector{Int}(undef, n) : Int[],
        Matrix{ComplexF64}(undef, n, n),
        Matrix{ComplexF64}(undef, n, n),
        Matrix{ComplexF64}(undef, n, n),
        Matrix{ComplexF64}(undef, n, n),
        Matrix{ComplexF64}(undef, n, n),
        Matrix{Float64}(undef, 3, nr),
        Matrix{Float64}(undef, 3, 3),
        Vector{ComplexF64}(undef, nr),
        needs_first ? Matrix{ComplexF64}(undef, nr, 3) : Matrix{ComplexF64}(undef, 0, 0),
        (needs_ddh || needs_dds_dr) ? Matrix{ComplexF64}(undef, nr, 6) :
        Matrix{ComplexF64}(undef, 0, 0),
        conv_i ? Vector{ComplexF64}(undef, n) : ComplexF64[],
        Matrix{ComplexF64}(undef, n, n),
        Matrix{ComplexF64}(undef, n, n),
        conv_i ? Matrix{ComplexF64}(undef, n, n) : Matrix{ComplexF64}(undef, 0, 0),
        conv_i ? Matrix{ComplexF64}(undef, n, n) : Matrix{ComplexF64}(undef, 0, 0),
        needs_first ? Array{ComplexF64, 3}(undef, n, n, 3) : Array{ComplexF64, 3}(undef, 0, 0, 0),
        needs_first ? Array{ComplexF64, 3}(undef, n, n, 3) : Array{ComplexF64, 3}(undef, 0, 0, 0),
        (needs_first && has_pos) ? Array{ComplexF64, 3}(undef, n, n, 3) : nothing,
        needs_ddh ? Array{ComplexF64, 3}(undef, n, n, 6) : nothing,
        needs_dds_dr ? Array{ComplexF64, 3}(undef, n, n, 6) : nothing,
        needs_ddh ? Array{ComplexF64, 4}(undef, n, n, 3, 3) : nothing,
        needs_dds_dr ? Array{ComplexF64, 4}(undef, n, n, 3, 3) : nothing,
        (needs_dds_dr && has_pos) ? Array{ComplexF64, 4}(undef, n, n, 3, 3) : nothing,
        nothing,
        false,
        false,
        false,
        false,
        needs_geom ? Array{ComplexF64, 3}(undef, n, n, 3) : nothing,
        needs_geom ? Array{ComplexF64, 3}(undef, n, n, 3) : nothing,
        needs_geom ? Array{ComplexF64, 3}(undef, n, n, 3) : nothing,
        needs_geom ? Array{ComplexF64, 3}(undef, n, n, 3) : nothing,
        needs_geom ? Array{ComplexF64, 3}(undef, n, n, 3) : nothing,
        needs_geom ? Array{ComplexF64, 3}(undef, n, n, 3) : nothing,
        needs_geom ? Array{ComplexF64, 3}(undef, n, n, 3) : nothing,
        needs_geom ? Array{ComplexF64, 3}(undef, n, n, 3) : nothing,
        needs_geom ? Matrix{Float64}(undef, n, 3) : nothing,
        (needs_geom && needs_second) ? Array{ComplexF64, 4}(undef, n, n, 3, 3) : nothing,
        (needs_geom && needs_second) ? Array{ComplexF64, 4}(undef, n, n, 3, 3) : nothing,
        (needs_geom && needs_second) ? Array{ComplexF64, 4}(undef, n, n, 3, 3) : nothing,
        (needs_geom && needs_second) ? Array{Float64, 3}(undef, n, 3, 3) : nothing,
        (needs_geom && needs_second) ? Matrix{ComplexF64}(undef, n, n) : nothing,
        (needs_geom && needs_second) ? Matrix{ComplexF64}(undef, n, n) : nothing,
        (needs_geom && needs_second) ? Matrix{ComplexF64}(undef, n, n) : nothing,
        (needs_geom && needs_second) ? Matrix{ComplexF64}(undef, n, n) : nothing,
        needs_curv ? Matrix{ComplexF64}(undef, n, n) : nothing,
        needs_curv ? Matrix{ComplexF64}(undef, n, n) : nothing,
        needs_curv ? Array{ComplexF64, 3}(undef, n, n, 3) : nothing,
        needs_curv ? Array{ComplexF64, 4}(undef, n, n, 3, 3) : nothing,
        needs_curv ? Array{ComplexF64, 4}(undef, n, n, 3, 3) : nothing,
        needs_curv ? Array{ComplexF64, 4}(undef, n, n, 3, 3) : nothing,
        needs_curv ? Matrix{ComplexF64}(undef, n, n) : nothing,
        needs_curv ? Matrix{ComplexF64}(undef, n, n) : nothing,
        model.spin_representation,
        model.spin_ordering,
        has_pos,
    )
    return MatrixElementWorkspace(
        plan,
        sources,
        data,
        scratch,
        false,
        nothing,
        MatrixElementEvaluationCounts(),
    )
end

"""Allocate every offset with the same metric-aware payload; spectrum ownership remains unique."""
function KPointBatchWorkspace(
    model::NonorthogonalLocalizedModel,
    plan::MatrixElementPlan,
    offsets::AbstractVector{KPointOffset} = KPointOffset[KPointOffset()],
    sources::MatrixElementSources = MatrixElementSources();
    spectral_gap_tolerance::Real = 1e-10,
    metric_completion_required::Bool = false,
)
    metric_completion_required &&
        throw(ArgumentError("nonorthogonal projector metric completion is unavailable"))
    workspace = MatrixElementWorkspace(model, plan, sources)
    workspace.data.spectral_gap_tolerance = spectral_gap_tolerance
    slots = Dict{KPointOffset, typeof(workspace.data)}(KPointOffset() => workspace.data)
    for offset in offsets
        haskey(slots, offset) || (slots[offset] = _nonorthogonal_kpoint_data(model, plan))
        slots[offset].spectral_gap_tolerance = spectral_gap_tolerance
    end
    return KPointBatchWorkspace(workspace, slots)
end

"""Forbid lazy unplanned offsets until a complete localized cross-point contract exists."""
function matrix_data!(
    batch::KPointBatchWorkspace{W},
    offset::KPointOffset,
) where {D, I, W <: MatrixElementWorkspace{D, NonorthogonalMatrixScratch, I}}
    haskey(batch.slots, offset) || throw(ArgumentError("nonorthogonal offset was not preallocated"))
    return batch.slots[offset]
end

# Validate all allocated nonorthogonal workspace buffers before any state mutation or @inbounds writes.
function _validate_nonorthogonal_workspace_compatibility(
    workspace::MatrixElementWorkspace,
    model::NonorthogonalLocalizedModel,
)
    workspace.scratch isa NonorthogonalMatrixScratch ||
        throw(ArgumentError("nonorthogonal model requires a metric-aware workspace"))
    _validate_nonorthogonal_plan(workspace.plan)
    _validate_nonorthogonal_operators(model, workspace.plan)
    scratch = workspace.scratch
    n = model.num_orbitals
    nr = model.num_r_vectors
    length(workspace.data.spectrum.energies) == n &&
    length(workspace.data.fourier_factors) == nr &&
    size(scratch.r_cart) == (3, nr) &&
    length(scratch.op_phase) == nr &&
    scratch.metric_eigenvalues_workspace.n == n &&
    scratch.generalized_spectrum_workspace.n == n &&
    size(scratch.op_h) == (n, n) &&
    size(scratch.op_s) == (n, n) || throw(
        DimensionMismatch(
            "nonorthogonal workspace/model dimensions differ (expected n=$(length(workspace.data.spectrum.energies)), nr=$(length(workspace.data.fourier_factors)); got n=$(n), nr=$(nr)); rebuild MatrixElementWorkspace.",
        ),
    )
    scratch.allocated_spin_representation == model.spin_representation &&
    scratch.allocated_spin_ordering == model.spin_ordering || throw(
        ArgumentError(
            "nonorthogonal workspace spin layout ($(scratch.allocated_spin_representation), $(scratch.allocated_spin_ordering)) is incompatible with model ($(model.spin_representation), $(model.spin_ordering)); rebuild MatrixElementWorkspace.",
        ),
    )
    if model.spin_representation == :collinear
        up, down = _localized_spin_block_ranges(n, model.spin_ordering)
        length(scratch.collinear_block_workspaces) == 2 &&
        scratch.collinear_block_workspaces[1].n == length(up) &&
        scratch.collinear_block_workspaces[2].n == length(down) &&
        size(scratch.collinear_block_h) == (length(up), length(up)) &&
        size(scratch.collinear_block_s) == (length(up), length(up)) &&
        length(scratch.collinear_values) == n &&
        size(scratch.collinear_vectors) == (n, n) || throw(
            ArgumentError(
                "nonorthogonal collinear workspace block buffers do not match model; rebuild MatrixElementWorkspace.",
            ),
        )
    end
    has_pos = model.position_r !== nothing
    needs_first = _nonorthogonal_needs_first_order(workspace.plan)
    needs_dds_dr = _nonorthogonal_needs_dds_dr(workspace.plan)
    if needs_first && ((scratch.op_r !== nothing) != has_pos)
        throw(
            ArgumentError(
                "nonorthogonal workspace position-operator buffer allocation ($(scratch.op_r !== nothing)) is incompatible with model.position_r ($(has_pos)); rebuild MatrixElementWorkspace.",
            ),
        )
    end
    if needs_dds_dr && ((scratch.op_dr !== nothing) != has_pos)
        throw(
            ArgumentError(
                "nonorthogonal workspace position-derivative buffer allocation ($(scratch.op_dr !== nothing)) is incompatible with model.position_r ($(has_pos)); rebuild MatrixElementWorkspace.",
            ),
        )
    end
    if workspace.plan.wannier_center_convention == CONVENTION_I
        length(scratch.op_center_phases) == n &&
        size(scratch.op_h_raw) == (n, n) &&
        size(scratch.op_s_raw) == (n, n) || throw(
            ArgumentError(
                "nonorthogonal Convention I center buffers do not match model; rebuild MatrixElementWorkspace.",
            ),
        )
    end
    if workspace.data.position isa NonorthogonalPositionMatrixData &&
       workspace.data.position.optical_cutoff !== nothing &&
       workspace.data.position.optical_cutoff.convention != workspace.plan.wannier_center_convention
        throw(
            ArgumentError(
                "nonorthogonal optical cutoff convention ($(workspace.data.position.optical_cutoff.convention)) does not match plan ($(workspace.plan.wannier_center_convention)); rebuild MatrixElementWorkspace.",
            ),
        )
    end
    return workspace
end

"""Validate model/workspace pairing before preparation; cache R-space Cartesian displacements."""
function prepare_real_space!(workspace::MatrixElementWorkspace, model::NonorthogonalLocalizedModel)
    _validate_nonorthogonal_workspace_compatibility(workspace, model)
    binding = _workspace_preparation_binding(model, workspace.plan)
    workspace.prepared && workspace.preparation_binding == binding && return workspace
    workspace.prepared = false
    workspace.preparation_binding = nothing
    workspace.data.computed_mask = UInt64(0)
    workspace.data.generation += UInt64(1)
    workspace.data.spectrum_binding = nothing
    if workspace.data.position isa NonorthogonalPositionMatrixData
        workspace.data.position.second_order_generation[] = typemax(UInt64)
    end
    scratch = workspace.scratch
    nr = model.num_r_vectors
    lat = model.lattice
    rv = model.r_vectors
    r_cart = scratch.r_cart
    @inbounds for cell in 1:nr
        r1 = rv[1, cell]
        r2 = rv[2, cell]
        r3 = rv[3, cell]
        r_cart[1, cell] = lat[1, 1] * r1 + lat[2, 1] * r2 + lat[3, 1] * r3
        r_cart[2, cell] = lat[1, 2] * r1 + lat[2, 2] * r2 + lat[3, 2] * r3
        r_cart[3, cell] = lat[1, 3] * r1 + lat[2, 3] * r2 + lat[3, 3] * r3
    end
    copyto!(scratch.inv_lattice, inv(lat))
    _invalidate_direct_operator_cache!(scratch)
    workspace.preparation_binding = binding
    workspace.prepared = true
    return workspace
end

# Scatter six symmetric upper-triangle Hessian channels ((1,1),(1,2),(1,3),(2,2),(2,3),(3,3)) into a (n,n,3,3) tensor.
function _scatter_symmetric_3x3!(dst::Array{ComplexF64, 4}, src_sym::Array{ComplexF64, 3})
    n = size(dst, 1)
    @inbounds for j in 1:n, i in 1:n
        v11 = src_sym[i, j, 1]
        v12 = src_sym[i, j, 2]
        v13 = src_sym[i, j, 3]
        v22 = src_sym[i, j, 4]
        v23 = src_sym[i, j, 5]
        v33 = src_sym[i, j, 6]
        dst[i, j, 1, 1] = v11
        dst[i, j, 1, 2] = v12
        dst[i, j, 2, 1] = v12
        dst[i, j, 1, 3] = v13
        dst[i, j, 3, 1] = v13
        dst[i, j, 2, 2] = v22
        dst[i, j, 2, 3] = v23
        dst[i, j, 3, 2] = v23
        dst[i, j, 3, 3] = v33
    end
    return dst
end

# Fill nonorthogonal Fourier phase vector exp(2pi*i*k.R) without allocating.
function _fill_nonorthogonal_phases!(
    phase_vec::Vector{ComplexF64},
    r_vectors::Matrix{Int},
    kpoint::AbstractVector{<:Real},
)
    k1 = Float64(kpoint[1])
    k2 = Float64(kpoint[2])
    k3 = Float64(kpoint[3])
    twopi = 2.0 * pi
    nr = length(phase_vec)
    @inbounds for cell in 1:nr
        phase_vec[cell] = cis(
            twopi * (k1 * r_vectors[1, cell] + k2 * r_vectors[2, cell] + k3 * r_vectors[3, cell]),
        )
    end
    return phase_vec
end

# Fill first-order derivative weights i*R_cart[a, cell]*phase[cell] into nr x 3 matrix.
function _fill_nonorthogonal_w1!(
    w1::Matrix{ComplexF64},
    r_cart::Matrix{Float64},
    phase_vec::Vector{ComplexF64},
)
    nr = length(phase_vec)
    @inbounds for cell in 1:nr
        p = phase_vec[cell]
        ip = ComplexF64(-imag(p), real(p))
        w1[cell, 1] = r_cart[1, cell] * ip
        w1[cell, 2] = r_cart[2, cell] * ip
        w1[cell, 3] = r_cart[3, cell] * ip
    end
    return w1
end

# Fill six symmetric second-order derivative weights -R_cart[lo]*R_cart[hi]*phase into nr x 6 matrix.
function _fill_nonorthogonal_w2!(
    w2::Matrix{ComplexF64},
    r_cart::Matrix{Float64},
    phase_vec::Vector{ComplexF64},
)
    nr = length(phase_vec)
    @inbounds for cell in 1:nr
        mp = -phase_vec[cell]
        x = r_cart[1, cell]
        y = r_cart[2, cell]
        z = r_cart[3, cell]
        w2[cell, 1] = (x * x) * mp
        w2[cell, 2] = (x * y) * mp
        w2[cell, 3] = (x * z) * mp
        w2[cell, 4] = (y * y) * mp
        w2[cell, 5] = (y * z) * mp
        w2[cell, 6] = (z * z) * mp
    end
    return w2
end

# Apply Convention I affine orbital-center shift and similarity phases in place from Convention II raw arrays.
function _apply_nonorthogonal_conv1_derivatives!(
    dh::Array{ComplexF64, 3},
    ds::Array{ComplexF64, 3},
    r::Union{Nothing, Array{ComplexF64, 3}},
    d2h::Union{Nothing, Array{ComplexF64, 4}},
    d2s::Union{Nothing, Array{ComplexF64, 4}},
    dr::Union{Nothing, Array{ComplexF64, 4}},
    h_raw::Matrix{ComplexF64},
    s_raw::Matrix{ComplexF64},
    centers::Matrix{Float64},
    phases::Vector{ComplexF64},
)
    n = size(h_raw, 1)
    @inbounds for ket in 1:n
        pk = phases[ket]
        tk1 = centers[1, ket]
        tk2 = centers[2, ket]
        tk3 = centers[3, ket]
        for bra in 1:n
            pij = conj(phases[bra]) * pk
            tb1 = centers[1, bra]
            tb2 = centers[2, bra]
            tb3 = centers[3, bra]
            dt = (tk1 - tb1, tk2 - tb2, tk3 - tb3)
            tb = (tb1, tb2, tb3)
            hv = h_raw[bra, ket]
            sv = s_raw[bra, ket]
            dh1 = dh[bra, ket, 1];
            dh2 = dh[bra, ket, 2];
            dh3 = dh[bra, ket, 3]
            ds1 = ds[bra, ket, 1];
            ds2 = ds[bra, ket, 2];
            ds3 = ds[bra, ket, 3]
            dh_ii = (dh1, dh2, dh3)
            ds_ii = (ds1, ds2, ds3)
            if d2h !== nothing
                for b in 1:3, a in 1:3
                    d2h[bra, ket, a, b] =
                        pij * (
                            d2h[bra, ket, a, b] + im * dt[a] * dh_ii[b] + im * dt[b] * dh_ii[a] -
                            (dt[a] * dt[b]) * hv
                        )
                end
            end
            if d2s !== nothing
                for b in 1:3, a in 1:3
                    d2s[bra, ket, a, b] =
                        pij * (
                            d2s[bra, ket, a, b] + im * dt[a] * ds_ii[b] + im * dt[b] * ds_ii[a] -
                            (dt[a] * dt[b]) * sv
                        )
                end
            end
            if r !== nothing
                r_ii = (r[bra, ket, 1], r[bra, ket, 2], r[bra, ket, 3])
                if dr !== nothing
                    for b in 1:3, a in 1:3
                        r_shift_a = r_ii[a] - tb[a] * sv
                        dr[bra, ket, a, b] =
                            pij * (dr[bra, ket, a, b] - tb[a] * ds_ii[b] + im * dt[b] * r_shift_a)
                    end
                end
                for a in 1:3
                    r[bra, ket, a] = pij * (r_ii[a] - tb[a] * sv)
                end
            end
            for a in 1:3
                dh[bra, ket, a] = pij * (dh_ii[a] + im * dt[a] * hv)
                ds[bra, ket, a] = pij * (ds_ii[a] + im * dt[a] * sv)
            end
        end
    end
    return nothing
end

# Validate that a fractional k-point is a finite 1-based 3-vector.
@inline function _validate_nonorthogonal_kpoint(kpoint::AbstractVector{<:Real})
    Base.require_one_based_indexing(kpoint)
    length(kpoint) == 3 && all(isfinite, kpoint) || throw(
        ArgumentError("fractional k point must be a 1-based vector of three finite components"),
    )
    return nothing
end

# Compute cached direct nonorthogonal Fourier operators on demand using zero-copy BLAS contractions.
function _nonorthogonal_direct_operators!(
    workspace::MatrixElementWorkspace,
    model::NonorthogonalLocalizedModel,
    kpoint::AbstractVector{<:Real};
    full::Bool = true,
)
    _validate_nonorthogonal_kpoint(kpoint)
    prepare_real_space!(workspace, model)
    scratch = workspace.scratch
    plan = workspace.plan
    convention = plan.wannier_center_convention
    conv_i = convention == CONVENTION_I
    k1 = Float64(kpoint[1]);
    k2 = Float64(kpoint[2]);
    k3 = Float64(kpoint[3])
    key = (objectid(model), scientific_data_generation(model), convention, k1, k2, k3)
    n = model.num_orbitals
    nr = model.num_r_vectors
    nn = n * n

    if scratch.op_cache_key != key
        scratch.op_cache_key = key
        scratch.op_has_hs = false
        scratch.op_has_first = false
        scratch.op_has_ddh = false
        scratch.op_has_dds_dr = false
    end

    if !scratch.op_has_hs
        _fill_nonorthogonal_phases!(scratch.op_phase, model.r_vectors, kpoint)
        h_mat = reshape(model.hamiltonian_r, nn, nr)
        s_mat = reshape(model.overlap_r, nn, nr)
        if conv_i
            centers = model.orbital_centers_cartesian
            centers === nothing &&
                throw(ArgumentError("Convention I requires explicit localized orbital centers"))
            mul!(vec(scratch.op_h_raw), h_mat, scratch.op_phase)
            mul!(vec(scratch.op_s_raw), s_mat, scratch.op_phase)
            invL = scratch.inv_lattice
            kc1 = 2.0 * pi * (invL[1, 1] * k1 + invL[1, 2] * k2 + invL[1, 3] * k3)
            kc2 = 2.0 * pi * (invL[2, 1] * k1 + invL[2, 2] * k2 + invL[2, 3] * k3)
            kc3 = 2.0 * pi * (invL[3, 1] * k1 + invL[3, 2] * k2 + invL[3, 3] * k3)
            phases = scratch.op_center_phases
            @inbounds for j in 1:n
                phases[j] = cis(kc1 * centers[1, j] + kc2 * centers[2, j] + kc3 * centers[3, j])
            end
            @inbounds for j in 1:n
                pj = phases[j]
                for i in 1:n
                    pij = conj(phases[i]) * pj
                    scratch.op_h[i, j] = pij * scratch.op_h_raw[i, j]
                    scratch.op_s[i, j] = pij * scratch.op_s_raw[i, j]
                end
            end
        else
            mul!(vec(scratch.op_h), h_mat, scratch.op_phase)
            mul!(vec(scratch.op_s), s_mat, scratch.op_phase)
        end
        scratch.op_has_hs = true
    end

    full || return (hamiltonian = scratch.op_h, overlap = scratch.op_s)
    needs_first = _nonorthogonal_needs_first_order(plan)
    needs_first || return (hamiltonian = scratch.op_h, overlap = scratch.op_s)
    needs_ddh = _nonorthogonal_needs_ddh(plan)
    needs_dds_dr = _nonorthogonal_needs_dds_dr(plan)

    if !scratch.op_has_first ||
       (needs_ddh && !scratch.op_has_ddh) ||
       (needs_dds_dr && !scratch.op_has_dds_dr)
        _fill_nonorthogonal_w1!(scratch.op_w1, scratch.r_cart, scratch.op_phase)
        h_mat = reshape(model.hamiltonian_r, nn, nr)
        s_mat = reshape(model.overlap_r, nn, nr)
        mul!(reshape(scratch.op_dh, nn, 3), h_mat, scratch.op_w1)
        mul!(reshape(scratch.op_ds, nn, 3), s_mat, scratch.op_w1)
        if scratch.op_r !== nothing
            mul!(vec(scratch.op_r), reshape(model.position_r, nn * 3, nr), scratch.op_phase)
        end
        if needs_ddh || needs_dds_dr
            _fill_nonorthogonal_w2!(scratch.op_w2, scratch.r_cart, scratch.op_phase)
        end
        if needs_ddh
            mul!(reshape(scratch.op_d2h_sym, nn, 6), h_mat, scratch.op_w2)
            _scatter_symmetric_3x3!(scratch.op_d2h, scratch.op_d2h_sym)
        end
        if needs_dds_dr
            mul!(reshape(scratch.op_d2s_sym, nn, 6), s_mat, scratch.op_w2)
            _scatter_symmetric_3x3!(scratch.op_d2s, scratch.op_d2s_sym)
            if scratch.op_dr !== nothing
                pos3 = reshape(model.position_r, nn, 3, nr)
                dr3 = reshape(scratch.op_dr, nn, 3, 3)
                for a in 1:3
                    mul!(@view(dr3[:, a, :]), @view(pos3[:, a, :]), scratch.op_w1)
                end
            end
        end
        if conv_i
            _apply_nonorthogonal_conv1_derivatives!(
                scratch.op_dh,
                scratch.op_ds,
                scratch.op_r,
                needs_ddh ? scratch.op_d2h : nothing,
                needs_dds_dr ? scratch.op_d2s : nothing,
                (needs_dds_dr && scratch.op_dr !== nothing) ? scratch.op_dr : nothing,
                scratch.op_h_raw,
                scratch.op_s_raw,
                model.orbital_centers_cartesian,
                scratch.op_center_phases,
            )
        end
        scratch.op_has_first = true
        scratch.op_has_ddh = needs_ddh
        scratch.op_has_dds_dr = needs_dds_dr
    end

    return (
        hamiltonian = scratch.op_h,
        overlap = scratch.op_s,
        position = scratch.op_r,
        hamiltonian_derivatives = scratch.op_dh,
        overlap_derivatives = scratch.op_ds,
        hamiltonian_second_derivatives = needs_ddh ? scratch.op_d2h : nothing,
        overlap_second_derivatives = needs_dds_dr ? scratch.op_d2s : nothing,
        position_derivatives = (needs_dds_dr && scratch.op_dr !== nothing) ? scratch.op_dr :
                               nothing,
    )
end

"""
Fourier H/S/r and Cartesian derivatives through second order at fractional k.

Phases are exp(+2pi*i*k_fractional.R); Cartesian derivatives multiply by i*R_cart,
where R_cart=lattice'*R in Angstrom. B=r+i*dS equals r' by the translation identity.
These source-basis arrays are independent of any eigensolver gauge.
"""
function nonorthogonal_operator_matrices(
    model::NonorthogonalLocalizedModel,
    kpoint::AbstractVector{<:Real};
    convention::WannierCenterConvention = CONVENTION_II,
)
    _validate_nonorthogonal_kpoint(kpoint)
    n = model.num_orbitals
    nr = model.num_r_vectors
    nn = n * n
    r_cart = model.lattice' * model.r_vectors
    phase_vec = Vector{ComplexF64}(undef, nr)
    _fill_nonorthogonal_phases!(phase_vec, model.r_vectors, kpoint)
    w1 = Matrix{ComplexF64}(undef, nr, 3)
    w2 = Matrix{ComplexF64}(undef, nr, 6)
    _fill_nonorthogonal_w1!(w1, r_cart, phase_vec)
    _fill_nonorthogonal_w2!(w2, r_cart, phase_vec)

    h_mat = reshape(model.hamiltonian_r, nn, nr)
    s_mat = reshape(model.overlap_r, nn, nr)
    h = Matrix{ComplexF64}(undef, n, n)
    s = Matrix{ComplexF64}(undef, n, n)
    dh = Array{ComplexF64, 3}(undef, n, n, 3)
    ds = Array{ComplexF64, 3}(undef, n, n, 3)
    d2h_sym = Array{ComplexF64, 3}(undef, n, n, 6)
    d2s_sym = Array{ComplexF64, 3}(undef, n, n, 6)
    d2h = Array{ComplexF64, 4}(undef, n, n, 3, 3)
    d2s = Array{ComplexF64, 4}(undef, n, n, 3, 3)
    mul!(vec(h), h_mat, phase_vec)
    mul!(vec(s), s_mat, phase_vec)
    mul!(reshape(dh, nn, 3), h_mat, w1)
    mul!(reshape(ds, nn, 3), s_mat, w1)
    mul!(reshape(d2h_sym, nn, 6), h_mat, w2)
    mul!(reshape(d2s_sym, nn, 6), s_mat, w2)
    _scatter_symmetric_3x3!(d2h, d2h_sym)
    _scatter_symmetric_3x3!(d2s, d2s_sym)
    r = if model.position_r === nothing
        nothing
    else
        out = Array{ComplexF64, 3}(undef, n, n, 3)
        mul!(vec(out), reshape(model.position_r, nn * 3, nr), phase_vec)
        out
    end
    dr = if model.position_r === nothing
        nothing
    else
        out = Array{ComplexF64, 4}(undef, n, n, 3, 3)
        pos3 = reshape(model.position_r, nn, 3, nr)
        dr3 = reshape(out, nn, 3, 3)
        for a in 1:3
            mul!(@view(dr3[:, a, :]), @view(pos3[:, a, :]), w1)
        end
        out
    end
    if convention == CONVENTION_I
        centers = model.orbital_centers_cartesian
        centers === nothing &&
            throw(ArgumentError("Convention I requires explicit localized orbital centers"))
        kvec = Float64[Float64(kpoint[1]), Float64(kpoint[2]), Float64(kpoint[3])]
        kcart = 2.0 * pi * (model.lattice \ kvec)
        phases = [
            cis(kcart[1] * centers[1, j] + kcart[2] * centers[2, j] + kcart[3] * centers[3, j])
            for j in 1:n
        ]
        _apply_nonorthogonal_conv1_derivatives!(dh, ds, r, d2h, d2s, dr, h, s, centers, phases)
        @inbounds for j in 1:n
            pj = phases[j]
            for i in 1:n
                pij = conj(phases[i]) * pj
                h[i, j] *= pij
                s[i, j] *= pij
            end
        end
    end
    return (
        hamiltonian = h,
        overlap = s,
        position = r,
        hamiltonian_derivatives = dh,
        overlap_derivatives = ds,
        hamiltonian_second_derivatives = d2h,
        overlap_second_derivatives = d2s,
        position_derivatives = dr,
    )
end

# Materialize Hermitian(src, :U) into preallocated dst without heap allocations.
function _fill_hermitian_upper!(dst::Matrix{ComplexF64}, src::AbstractMatrix{ComplexF64})
    n = size(src, 1)
    @inbounds for col in 1:n
        for row in 1:(col - 1)
            v = src[row, col]
            dst[row, col] = v
            dst[col, row] = conj(v)
        end
        dst[col, col] = complex(real(src[col, col]), 0.0)
    end
    return dst
end

"""Measure finite effective matrices before their roundoff Hermitian representation."""
function _check_localized_hermiticity(matrix, tolerance, name)
    all(isfinite, matrix) || throw(ArgumentError("$name contains nonfinite values"))
    residual = 0.0
    n = size(matrix, 1)
    @inbounds for col in 1:n, row in 1:n
        d = abs(matrix[row, col] - conj(matrix[col, row]))
        if d > residual
            residual = d
        end
    end
    return Float64(residual)
end

"""Solve H*C=S*C*E with positive metric, then verify metric normalization and residual."""
function compute_spectrum!(
    workspace::MatrixElementWorkspace,
    model::NonorthogonalLocalizedModel,
    kpoint::AbstractVector{<:Real},
)
    _validate_nonorthogonal_kpoint(kpoint)
    provider = _mixed_provider(workspace)
    if provider !== nothing
        provider.model === model ||
            throw(ArgumentError("localized Fourier provider/model mismatch"))
        grid = provider.grid
        c1 = (Float64(kpoint[1]) - grid.origin[1]) * grid.mesh[1]
        c2 = (Float64(kpoint[2]) - grid.origin[2]) * grid.mesh[2]
        c3 = (Float64(kpoint[3]) - grid.origin[3]) * grid.mesh[3]
        max(abs(c1 - round(Int, c1)), abs(c2 - round(Int, c2)), abs(c3 - round(Int, c3))) <= 1e-9 ||
            throw(ArgumentError("localized FFT/Mixed point is outside its declared uniform grid"))
    end
    prepare_real_space!(workspace, model)
    data = workspace.data
    spec_binding = _nonorthogonal_spectrum_binding(workspace, model)
    if _has_capability(data.computed_mask, SPECTRUM) &&
       data.spectrum_binding == spec_binding &&
       all(data.kpoint .== kpoint)
        return data.spectrum
    end
    matrices = _workspace_nonorthogonal_operators(workspace, model, kpoint; full = false)
    _start_spectrum_generation!(data, kpoint)
    if data.position isa NonorthogonalPositionMatrixData
        data.position.second_order_generation[] = typemax(UInt64)
    end
    scratch = workspace.scratch
    convention = workspace.plan.wannier_center_convention
    h, s = matrices.hamiltonian, matrices.overlap
    h_residual = _check_localized_hermiticity(
        h,
        model.hamiltonian_representation_tolerance_ev * model.num_r_vectors,
        "H(k), eV",
    )
    s_residual = _check_localized_hermiticity(
        s,
        model.overlap_representation_tolerance * model.num_r_vectors,
        "S(k), dimensionless",
    )
    effective_metric = _fill_hermitian_upper!(scratch.diag_eff_s, s)
    effective_hamiltonian = _fill_hermitian_upper!(scratch.diag_eff_h, h)
    metric_eigenvalues =
        DenseSpectra.hermitian_eigenvalues!(scratch.metric_eigenvalues_workspace, s; uplo = :U)
    lower, upper = extrema(metric_eigenvalues)
    isfinite(lower) && isfinite(upper) && upper > 0 && lower > 0 ||
        throw(ArgumentError("effective S(k) is not positive definite"))
    solution = _localized_generalized_eigensystem!(scratch, model, h, s)
    # Validate unpublished local storage. A rejected solve must leave neither a
    # SPECTRUM bit nor a partially overwritten accepted eigensystem to cache.
    energies = solution.values
    vectors = copyto!(scratch.diag_vectors, solution.vectors)
    canonicalize_eigenvectors!(vectors)
    all(isfinite, energies) && all(isfinite, vectors) ||
        throw(ArgumentError("nonfinite generalized eigensystem"))
    if model.raw_arrays_retained
        raw_h = zeros(ComplexF64, model.num_orbitals, model.num_orbitals)
        raw_s = similar(raw_h)
        fill!(raw_s, 0)
        for index in 1:model.num_r_vectors
            phase = cis(2pi * dot(kpoint, view(model.r_vectors, :, index)))
            @views raw_h .+= phase .* model.raw_hamiltonian_r[:, :, index]
            @views raw_s .+= phase .* model.raw_overlap_r[:, :, index]
        end
        if convention == CONVENTION_I
            kcart = 2pi * (model.lattice \ kpoint)
            phase = Diagonal(cis.(vec(kcart' * model.orbital_centers_cartesian)))
            raw_h = phase' * raw_h * phase
            raw_s = phase' * raw_s * phase
        end
        raw_residual = DenseSpectra.generalized_eigen_residual!(
            scratch.diag_tmp1,
            scratch.diag_tmp2,
            raw_h,
            raw_s,
            energies,
            vectors,
            Val(:operators),
        )
        raw_normalization = DenseSpectra.metric_orthogonality!(
            scratch.diag_tmp1,
            scratch.diag_tmp2,
            raw_s,
            vectors,
            Val(:frobenius),
        )
        raw_metric_effect = norm(vectors' * (raw_s - effective_metric) * vectors)
        raw_diagnostics_status = :evaluated
    else
        raw_residual = nothing
        raw_normalization = nothing
        raw_metric_effect = nothing
        raw_diagnostics_status = :not_evaluated_raw_not_retained
    end
    effective_residual = DenseSpectra.generalized_eigen_residual!(
        scratch.diag_tmp1,
        scratch.diag_tmp2,
        effective_hamiltonian,
        effective_metric,
        energies,
        vectors,
        Val(:operators),
    )
    effective_normalization = DenseSpectra.metric_orthogonality!(
        scratch.diag_tmp1,
        scratch.diag_tmp2,
        effective_metric,
        vectors,
        Val(:frobenius),
    )
    accepted = isfinite(effective_residual) && isfinite(effective_normalization)
    warning =
        effective_residual > 1e-11 ||
        effective_normalization > 1e-10 ||
        lower / upper < model.metric_relative_floor
    workspace.scratch.metric_diagnostics[data.spectrum] = (
        status = accepted ? :evaluated : :rejected,
        generation = data.generation,
        kpoint = copy(data.kpoint),
        minimum_metric_eigenvalue = lower,
        maximum_metric_eigenvalue = upper,
        condition_number = upper / lower,
        normalized_eigen_residual = effective_residual,
        metric_normalization_residual = effective_normalization,
        effective_normalized_eigen_residual = effective_residual,
        effective_metric_normalization_residual = effective_normalization,
        raw_diagnostics_status = raw_diagnostics_status,
        original_normalized_eigen_residual = raw_residual,
        original_metric_normalization_residual = raw_normalization,
        original_metric_projection_effect = raw_metric_effect,
        original_metric_triangle_effect = raw_metric_effect,
        hermitian_wrapper_triangle = :upper,
        solver_representation = :pair_projected_effective_operators,
        numerical_warning = warning,
        eigen_residual_reporting_tolerance = 1e-11,
        metric_normalization_reporting_tolerance = 1e-10,
        metric_relative_reporting_floor = model.metric_relative_floor,
        hamiltonian_hermiticity_residual = h_residual,
        overlap_hermiticity_residual = s_residual,
        input_representation = model.representation_diagnostics,
    )
    if accepted
        record = workspace.scratch.metric_diagnostics[data.spectrum]
        aggregate = workspace.scratch.mesh_diagnostics
        aggregate[:spectrum_evaluations] = get(aggregate, :spectrum_evaluations, 0.0) + 1
        aggregate[:numerical_warning_evaluations] =
            get(aggregate, :numerical_warning_evaluations, 0.0) + Int(warning)
        aggregate[:raw_spectrum_evaluations] =
            get(aggregate, :raw_spectrum_evaluations, 0.0) + (model.raw_arrays_retained ? 1.0 : 0.0)
        aggregate[:minimum_metric_eigenvalue] =
            min(get(aggregate, :minimum_metric_eigenvalue, Inf), lower)
        for key in (
            :maximum_metric_eigenvalue,
            :condition_number,
            :effective_normalized_eigen_residual,
            :effective_metric_normalization_residual,
            :hamiltonian_hermiticity_residual,
            :overlap_hermiticity_residual,
        )
            aggregate[key] = max(get(aggregate, key, 0.0), getproperty(record, key))
        end
        if model.raw_arrays_retained
            for key in (
                :original_normalized_eigen_residual,
                :original_metric_normalization_residual,
                :original_metric_projection_effect,
            )
                aggregate[key] = max(get(aggregate, key, 0.0), getproperty(record, key))
            end
        end
    end
    if !accepted
        workspace.counts.fourier_transforms += 1
        workspace.counts.diagonalizations += 1
        throw(
            ArgumentError(
                "effective generalized eigensystem residual or normalization is nonfinite",
            ),
        )
    end
    _store_spectrum_eigensystem!(workspace, solution)
    data.spectrum_binding = spec_binding
    return data.spectrum
end

# Return zero-allocation index ranges for collinear spin blocks without altering orbital order.
@inline function _localized_spin_block_ranges(n::Int, ordering::Symbol)
    half = n ÷ 2
    ordering == :blocked && return (1:1:half, (half + 1):1:n)
    ordering == :interleaved && return (1:2:n, 2:2:n)
    throw(ArgumentError("spinful localized ordering must be :blocked or :interleaved"))
end

"""Solve declared collinear spin blocks into preallocated scratch and merge spectra once."""
function _localized_generalized_eigensystem!(
    scratch::NonorthogonalMatrixScratch,
    model::NonorthogonalLocalizedModel,
    h::AbstractMatrix{ComplexF64},
    s::AbstractMatrix{ComplexF64},
)
    model.spin_representation == :collinear || return DenseSpectra.generalized_hermitian_spectrum!(
        scratch.generalized_spectrum_workspace,
        h,
        s;
        uplo = :U,
    )
    n = model.num_orbitals
    up, down = _localized_spin_block_ranges(n, model.spin_ordering)
    values = scratch.collinear_values
    vectors = scratch.collinear_vectors
    fill!(vectors, zero(ComplexF64))
    offset = 0
    for (block_idx, indices) in enumerate((up, down))
        m = length(indices)
        bh = scratch.collinear_block_h
        bs = scratch.collinear_block_s
        @inbounds for j in 1:m
            cj = indices[j]
            for i in 1:m
                ci = indices[i]
                bh[i, j] = h[ci, cj]
                bs[i, j] = s[ci, cj]
            end
        end
        block = DenseSpectra.generalized_hermitian_spectrum!(
            scratch.collinear_block_workspaces[block_idx],
            bh,
            bs;
            uplo = :U,
        )
        @inbounds for j in 1:m
            values[offset + j] = block.values[j]
            for i in 1:m
                vectors[indices[i], offset + j] = block.vectors[i, j]
            end
        end
        offset += m
    end
    order = scratch.collinear_order
    sortperm!(order, values; alg = MergeSort)
    sorted_values = scratch.collinear_sorted_values
    sorted_vectors = scratch.collinear_sorted_vectors
    @inbounds for j in 1:n
        src_col = order[j]
        sorted_values[j] = values[src_col]
        for i in 1:n
            sorted_vectors[i, j] = vectors[i, src_col]
        end
    end
    return (values = sorted_values, vectors = sorted_vectors)
end

"""Solve declared collinear spin blocks independently and merge their actual spectra once."""
function _localized_generalized_eigensystem(model, h, s)
    model.spin_representation == :collinear ||
        return DenseSpectra.generalized_hermitian_spectrum(h, s; uplo = :U)
    n = model.num_orbitals
    up, down = _localized_spin_indices(n, model.spin_ordering)
    values = Float64[]
    vectors = zeros(ComplexF64, n, n)
    offset = 0
    for indices in (up, down)
        block = DenseSpectra.generalized_hermitian_spectrum(
            h[indices, indices],
            s[indices, indices];
            uplo = :U,
        )
        append!(values, block.values)
        vectors[indices, (offset + 1):(offset + length(indices))] = block.vectors
        offset += length(indices)
    end
    order = sortperm(values; alg = MergeSort)
    return (values = values[order], vectors = vectors[:, order])
end

"""Return diagnostics bound to this spectrum slot and generation, including cached batch visits."""
function nonorthogonal_metric_diagnostics(
    workspace::MatrixElementWorkspace{D, NonorthogonalMatrixScratch};
    scope::Symbol = :point,
) where {D}
    scope == :point && return nonorthogonal_metric_diagnostics(workspace.data, workspace)
    scope == :workspace || throw(ArgumentError("unknown nonorthogonal diagnostic scope"))
    isempty(workspace.scratch.mesh_diagnostics) && return (status = :not_evaluated,)
    return (
        status = :evaluated,
        scope = :workspace,
        measurements = copy(workspace.scratch.mesh_diagnostics),
    )
end

"""Read the diagnostics of an explicitly supplied batch slot without changing workspace ownership."""
function nonorthogonal_metric_diagnostics(
    data::KPointMatrixData,
    workspace::MatrixElementWorkspace{D, NonorthogonalMatrixScratch},
) where {D}
    value = get(workspace.scratch.metric_diagnostics, data.spectrum, nothing)
    (value !== nothing && value.generation == data.generation && value.kpoint == data.kpoint) ||
        return (status = :not_evaluated,)
    return value
end

"""Supply the Band check with both H and S validation before generalized diagonalization."""
function compute_checked_spectrum!(
    workspace::MatrixElementWorkspace,
    model::NonorthogonalLocalizedModel,
    kpoint::AbstractVector{<:Real};
    hermiticity_tolerance::Real,
)
    isfinite(hermiticity_tolerance) && hermiticity_tolerance >= 0 ||
        throw(ArgumentError("invalid Hermiticity tolerance"))
    _validate_nonorthogonal_kpoint(kpoint)
    matrices = _workspace_nonorthogonal_operators(workspace, model, kpoint; full = false)
    residual = max(
        _check_localized_hermiticity(matrices.hamiltonian, hermiticity_tolerance, "H(k)"),
        _check_localized_hermiticity(matrices.overlap, hermiticity_tolerance, "S(k)"),
    )
    spectrum = compute_spectrum!(workspace, model, kpoint)
    return (
        spectrum = spectrum,
        hermiticity_residual = residual,
        hermiticity_exceeds_tolerance = residual > hermiticity_tolerance,
    )
end

# Update a scaled sum-of-squares accumulator without overflow/underflow while preserving NaN/Inf.
@inline function _scaled_sos_accumulate(scale::Float64, ssq::Float64, value::ComplexF64)
    mag = abs(value)
    if isnan(scale) || isnan(ssq) || isnan(mag)
        return NaN, NaN
    elseif isinf(mag) || isinf(scale)
        return Inf, 1.0
    elseif mag == 0.0
        return scale, ssq
    elseif scale < mag
        ratio = scale / mag
        return mag, 1.0 + ssq * (ratio * ratio)
    else
        ratio = mag / scale
        return scale, ssq + ratio * ratio
    end
end

# Finalize a scaled sum-of-squares accumulator into its Frobenius norm.
@inline function _scaled_sos_finalize(scale::Float64, ssq::Float64)
    (isnan(scale) || isnan(ssq)) && return NaN
    isinf(scale) && return Inf
    scale == 0.0 && return 0.0
    return scale * sqrt(ssq)
end

# Zero-allocation scaled Frobenius norm of A - A' for Hermiticity diagnostics.
function _frobenius_hermiticity_defect(A::AbstractMatrix{ComplexF64})
    Base.require_one_based_indexing(A)
    n, m = size(A)
    n == m || throw(DimensionMismatch("expected square matrix, got $(size(A))"))
    scale = 0.0
    ssq = 0.0
    @inbounds for j in 1:n, i in 1:n
        scale, ssq = _scaled_sos_accumulate(scale, ssq, A[i, j] - conj(A[j, i]))
    end
    return _scaled_sos_finalize(scale, ssq)
end

# Zero-allocation scaled Frobenius norm of D + D' + G for metric tangent normalization diagnostics.
function _frobenius_tangent_norm_defect(
    D::AbstractMatrix{ComplexF64},
    G::AbstractMatrix{ComplexF64},
)
    Base.require_one_based_indexing(D, G)
    n, m = size(D)
    n == m || throw(DimensionMismatch("expected square D matrix, got $(size(D))"))
    size(G) == (n, n) || throw(DimensionMismatch("expected ($(n), $(n)) G matrix, got $(size(G))"))
    scale = 0.0
    ssq = 0.0
    @inbounds for j in 1:n, i in 1:n
        scale, ssq = _scaled_sos_accumulate(scale, ssq, D[i, j] + conj(D[j, i]) + G[i, j])
    end
    return _scaled_sos_finalize(scale, ssq)
end

# Zero-allocation scaled Frobenius norm of A + B for antisymmetry diagnostics.
function _frobenius_sum_norm(A::AbstractMatrix{ComplexF64}, B::AbstractMatrix{ComplexF64})
    Base.require_one_based_indexing(A, B)
    n, m = size(A)
    n == m || throw(DimensionMismatch("expected square A matrix, got $(size(A))"))
    size(B) == (n, n) || throw(DimensionMismatch("expected ($(n), $(n)) B matrix, got $(size(B))"))
    scale = 0.0
    ssq = 0.0
    @inbounds for j in 1:n, i in 1:n
        scale, ssq = _scaled_sos_accumulate(scale, ssq, A[i, j] + B[i, j])
    end
    return _scaled_sos_finalize(scale, ssq)
end

"""
Evaluate scalar metric geometry with one fixed D_eta prescription.

For B=C'*(r+i*S_a)*C, G=C'*S_a*C and Delta=E_m-E_n,
D_eta=-G/2+N*Delta/(Delta^2+eta^2), N=h_a-(E_n+E_m)*G/2.
The diagonal selects a parallel gauge at this point only. Finite eta is an
approximate tangent, not an exact eigenvector derivative or a block projector.
All transformed derivatives below use that same tangent and differentiated f.
"""
function _nonorthogonal_geometry(
    model,
    kpoint,
    spectrum,
    gap_tolerance;
    denominator_regularization::Real = 0.0,
    convention::WannierCenterConvention = CONVENTION_II,
    source_matrices = nothing,
    second_order::Bool = true,
    scratch::Union{Nothing, NonorthogonalMatrixScratch} = nothing,
)
    eta = Float64(denominator_regularization)
    isfinite(eta) && eta >= 0 ||
        throw(ArgumentError("nonorthogonal eta must be finite and nonnegative, in eV"))
    matrices =
        source_matrices === nothing ? nonorthogonal_operator_matrices(model, kpoint; convention) :
        source_matrices
    energies, vectors = spectrum.energies, spectrum.eigenvectors
    n = length(energies)
    minimum_gap = Inf
    exact_degenerate_pairs = 0
    @inbounds for l in 1:n, m in 1:n
        l == m && continue
        g = abs(energies[m] - energies[l])
        if g < minimum_gap
            minimum_gap = g
        end
        if iszero(energies[m] - energies[l])
            exact_degenerate_pairs += 1
        end
    end
    eta == 0 &&
        exact_degenerate_pairs > 0 &&
        throw(
            ArgumentError(
                "NONORTHOGONAL_SCALAR_DERIVATIVE_UNDEFINED: eta=0 and an exactly zero interband gap",
            ),
        )

    use_scratch = scratch !== nothing && scratch.geom_dh !== nothing
    dh = use_scratch ? scratch.geom_dh : Array{ComplexF64, 3}(undef, n, n, 3)
    ds = use_scratch ? scratch.geom_ds : Array{ComplexF64, 3}(undef, n, n, 3)
    source_connection = use_scratch ? scratch.geom_B_src : Array{ComplexF64, 3}(undef, n, n, 3)
    connection = use_scratch ? scratch.geom_B : Array{ComplexF64, 3}(undef, n, n, 3)
    derivative_vectors = use_scratch ? scratch.geom_D : Array{ComplexF64, 3}(undef, n, n, 3)
    numerator = use_scratch ? scratch.geom_N : Array{ComplexF64, 3}(undef, n, n, 3)
    berry = use_scratch ? scratch.geom_berry : Array{ComplexF64, 3}(undef, n, n, 3)
    velocity = use_scratch ? scratch.geom_vel : Array{ComplexF64, 3}(undef, n, n, 3)
    energy_derivatives = use_scratch ? scratch.geom_dE : Matrix{Float64}(undef, n, 3)
    tmp1 = use_scratch ? scratch.diag_tmp1 : Matrix{ComplexF64}(undef, n, n)
    tmp2 = use_scratch ? scratch.diag_tmp2 : Matrix{ComplexF64}(undef, n, n)

    ward_residual = 0.0
    vectors_adj = vectors'
    pos_src = matrices.position
    ds_src = matrices.overlap_derivatives
    dh_src = matrices.hamiltonian_derivatives
    @inbounds for a in 1:3
        for j in 1:n, i in 1:n
            val = pos_src[i, j, a] + im * ds_src[i, j, a]
            source_connection[i, j, a] = val
            d = abs(val - conj(pos_src[j, i, a]))
            if d > ward_residual
                ward_residual = d
            end
        end
        mul!(tmp1, vectors_adj, @view(dh_src[:, :, a]))
        mul!(@view(dh[:, :, a]), tmp1, vectors)
        mul!(tmp1, vectors_adj, @view(ds_src[:, :, a]))
        mul!(@view(ds[:, :, a]), tmp1, vectors)
        mul!(tmp1, vectors_adj, @view(source_connection[:, :, a]))
        mul!(@view(connection[:, :, a]), tmp1, vectors)
        for m in 1:n
            em = energies[m]
            for l in 1:n
                el = energies[l]
                gap = em - el
                num = dh[l, m, a] - (el + em) * ds[l, m, a] * 0.5
                numerator[l, m, a] = num
                dv = if l == m
                    -ds[l, l, a] * 0.5 + im * real(connection[l, l, a])
                else
                    f = eta == 0 ? inv(gap) : gap / (gap * gap + eta * eta)
                    -ds[l, m, a] * 0.5 + num * f
                end
                derivative_vectors[l, m, a] = dv
                berry[l, m, a] = im * dv + connection[l, m, a]
            end
        end
        for l in 1:n
            energy_derivatives[l, a] = real(dh[l, l, a] - energies[l] * ds[l, l, a])
        end
    end

    maximum_commutator_defect = 0.0
    maximum_regularization_suppression = 0.0
    @inbounds for a in 1:3
        for m in 1:n
            em = energies[m]
            for l in 1:n
                el = energies[l]
                if l == m
                    velocity[l, l, a] = energy_derivatives[l, a]
                else
                    v_lm = dh[l, m, a] - em * ds[l, m, a] + im * (el - em) * connection[l, m, a]
                    velocity[l, m, a] = v_lm
                    gap = em - el
                    suppression = eta == 0 ? 0.0 : (eta * eta) / (gap * gap + eta * eta)
                    if suppression > maximum_regularization_suppression
                        maximum_regularization_suppression = suppression
                    end
                    defect = abs(im * (el - em) * berry[l, m, a] - v_lm)
                    if defect > maximum_commutator_defect
                        maximum_commutator_defect = defect
                    end
                end
            end
        end
    end

    use_second_scratch = use_scratch && scratch.geom_gen !== nothing
    generalized = nothing
    connection_derivatives = nothing
    tangent_derivatives = nothing
    energy_second_derivatives = nothing
    hessian_antisymmetry = nothing
    if second_order
        hessian_antisymmetry = 0.0
        generalized = use_second_scratch ? scratch.geom_gen : zeros(ComplexF64, n, n, 3, 3)
        connection_derivatives =
            use_second_scratch ? scratch.geom_dB : Array{ComplexF64, 4}(undef, n, n, 3, 3)
        tangent_derivatives = use_second_scratch ? scratch.geom_dD : zeros(ComplexF64, n, n, 3, 3)
        energy_second_derivatives =
            use_second_scratch ? scratch.geom_d2E : Array{Float64, 3}(undef, n, 3, 3)
        if use_second_scratch
            fill!(generalized, COMPLEX_ZERO)
            fill!(tangent_derivatives, COMPLEX_ZERO)
        end
        hd_buf = use_second_scratch ? scratch.geom_hd : Matrix{ComplexF64}(undef, n, n)
        sd_buf = use_second_scratch ? scratch.geom_sd : Matrix{ComplexF64}(undef, n, n)
        bd_buf = use_second_scratch ? scratch.geom_bd : Matrix{ComplexF64}(undef, n, n)
        tmp3 = use_second_scratch ? scratch.geom_tmp3 : Matrix{ComplexF64}(undef, n, n)
        d2h_src = matrices.hamiltonian_second_derivatives
        d2s_src = matrices.overlap_second_derivatives
        dr_src = matrices.position_derivatives
        @views for a in 1:3, b in 1:3
            d = derivative_vectors[:, :, b]
            d_adj = d'
            mul!(hd_buf, d_adj, dh[:, :, a])
            mul!(tmp1, dh[:, :, a], d)
            hd_buf .+= tmp1
            mul!(tmp1, vectors_adj, d2h_src[:, :, a, b])
            mul!(tmp2, tmp1, vectors)
            hd_buf .+= tmp2

            mul!(sd_buf, d_adj, ds[:, :, a])
            mul!(tmp1, ds[:, :, a], d)
            sd_buf .+= tmp1
            mul!(tmp1, vectors_adj, d2s_src[:, :, a, b])
            mul!(tmp2, tmp1, vectors)
            sd_buf .+= tmp2

            mul!(bd_buf, d_adj, connection[:, :, a])
            mul!(tmp1, connection[:, :, a], d)
            bd_buf .+= tmp1
            @inbounds for j in 1:n, i in 1:n
                tmp3[i, j] = dr_src[i, j, a, b] + im * d2s_src[i, j, a, b]
            end
            mul!(tmp1, vectors_adj, tmp3)
            mul!(tmp2, tmp1, vectors)
            bd_buf .+= tmp2
            connection_derivatives[:, :, a, b] .= bd_buf

            @inbounds for l in 1:n
                energy_second_derivatives[l, a, b] = real(
                    hd_buf[l, l] - energies[l] * sd_buf[l, l] -
                    energy_derivatives[l, b] * ds[l, l, a],
                )
            end
            @inbounds for m in 1:n
                em = energies[m]
                demb = energy_derivatives[m, b]
                bmmb = berry[m, m, b]
                for l in 1:n
                    # No diagonal connection derivative is supplied by this point gauge.
                    l == m && continue
                    el = energies[l]
                    gap = em - el
                    inv_denom = eta == 0 ? inv(gap) : inv(gap * gap + eta * eta)
                    f = eta == 0 ? inv_denom : gap * inv_denom
                    fp =
                        eta == 0 ? -(inv_denom * inv_denom) :
                        (eta * eta - gap * gap) * (inv_denom * inv_denom)
                    nd =
                        hd_buf[l, m] - (el + em) * sd_buf[l, m] * 0.5 -
                        (energy_derivatives[l, b] + demb) * ds[l, m, a] * 0.5
                    dd =
                        -sd_buf[l, m] * 0.5 +
                        nd * f +
                        numerator[l, m, a] * fp * (demb - energy_derivatives[l, b])
                    tangent_derivatives[l, m, a, b] = dd
                    generalized[l, m, a, b] =
                        im * dd + bd_buf[l, m] - im * (berry[l, l, b] - bmmb) * berry[l, m, a]
                end
            end
        end
        @inbounds for b in 1:3, a in 1:3, l in 1:n
            diff = abs(energy_second_derivatives[l, a, b] - energy_second_derivatives[l, b, a])
            if diff > hessian_antisymmetry
                hessian_antisymmetry = diff
            end
        end
        all(isfinite, generalized) &&
        all(isfinite, connection_derivatives) &&
        all(isfinite, tangent_derivatives) &&
        all(isfinite, energy_second_derivatives) ||
            throw(ArgumentError("nonfinite nonorthogonal scalar geometry"))
    end

    all(isfinite, dh) &&
    all(isfinite, ds) &&
    all(isfinite, connection) &&
    all(isfinite, derivative_vectors) &&
    all(isfinite, berry) &&
    all(isfinite, velocity) &&
    all(isfinite, energy_derivatives) ||
        throw(ArgumentError("nonfinite nonorthogonal scalar geometry"))

    berry_herm = 0.0
    tangent_norm = 0.0
    vel_herm = 0.0
    @views for a in 1:3
        berry_herm = max(berry_herm, _frobenius_hermiticity_defect(berry[:, :, a]))
        tangent_norm = max(
            tangent_norm,
            _frobenius_tangent_norm_defect(derivative_vectors[:, :, a], ds[:, :, a]),
        )
        vel_herm = max(vel_herm, _frobenius_hermiticity_defect(velocity[:, :, a]))
    end
    diagnostics = (
        prescription = :metric_D_eta,
        denominator_regularization_ev = eta,
        approximation = eta == 0 ? :isolated_band_exact_tangent : :finite_eta_scalar_tangent,
        degenerate_frame_prescription = :metric_normalized_solver_frame_Rayleigh_slopes,
        exact_degenerate_ordered_pairs = exact_degenerate_pairs,
        minimum_gap_ev = minimum_gap,
        near_gap_reporting_threshold_ev = Float64(gap_tolerance),
        ward_residual_angstrom = ward_residual,
        berry_hermiticity_residual_angstrom = berry_herm,
        tangent_metric_normalization_residual_angstrom = tangent_norm,
        physical_velocity_hermiticity_residual_ev_angstrom = vel_herm,
        velocity_commutator_defect_ev_angstrom = maximum_commutator_defect,
        maximum_regularization_suppression = maximum_regularization_suppression,
        energy_hessian_antisymmetry_ev_angstrom2 = hessian_antisymmetry,
        diagonal_connection_derivatives = :not_supplied,
        diagonal_tangent_derivatives = :not_supplied,
        optical_broadening_semantics = :independent_of_D_eta,
    )
    return (
        source = matrices,
        localized_connection = source_connection,
        hamiltonian_derivatives = dh,
        overlap_derivatives = ds,
        band_connection = connection,
        eigenvector_derivatives = derivative_vectors,
        offdiagonal_tangent_derivatives = tangent_derivatives,
        connection_derivatives = connection_derivatives,
        berry_connection = berry,
        generalized_derivatives = generalized,
        velocity_vertices = velocity,
        energy_derivatives = energy_derivatives,
        energy_second_derivatives = energy_second_derivatives,
        minimum_gap = minimum_gap,
        diagnostics = diagnostics,
    )
end

"""Lower the metric connection curvature before transformation to the band frame.

beta_a=S^-1 B_a, B_a=r_a+i*S_a. For Cartesian derivative b,
beta_a;b=S^-1(B_a;b-S_b beta_a). The lower-index curvature is
S*(beta_b;a-beta_a;b-i[beta_a,beta_b]), in Angstrom squared.
This is the declared localized connection curvature, independently of D_eta.
Upper-triangle pairs `(a < b)` are computed directly and mirrored via
`band[:, :, b, a] = -band[:, :, a, b]`; consequently `antisymmetry_residual_angstrom2`
records the post-mirroring antisymmetry residual.
"""
function _nonorthogonal_ambient_curvature(
    matrices,
    vectors;
    scratch::Union{Nothing, NonorthogonalMatrixScratch} = nothing,
)
    n = size(matrices.overlap, 1)
    use_scratch = scratch !== nothing && scratch.curv_S_full !== nothing
    s_full = use_scratch ? scratch.curv_S_full : Matrix{ComplexF64}(undef, n, n)
    s_chol = use_scratch ? scratch.curv_S_chol : Matrix{ComplexF64}(undef, n, n)
    beta = use_scratch ? scratch.curv_beta : Array{ComplexF64, 3}(undef, n, n, 3)
    dbeta = use_scratch ? scratch.curv_dbeta : Array{ComplexF64, 4}(undef, n, n, 3, 3)
    lower = use_scratch ? scratch.curv_lower : Array{ComplexF64, 4}(undef, n, n, 3, 3)
    band = use_scratch ? scratch.curv_band : Array{ComplexF64, 4}(undef, n, n, 3, 3)
    tmp1 = use_scratch ? scratch.curv_tmp1 : Matrix{ComplexF64}(undef, n, n)
    tmp2 = use_scratch ? scratch.curv_tmp2 : Matrix{ComplexF64}(undef, n, n)

    _fill_hermitian_upper!(s_full, matrices.overlap)
    copyto!(s_chol, s_full)
    fact = cholesky!(Hermitian(s_chol, :U); check = false)
    solver = if issuccess(fact)
        fact
    else
        copyto!(s_chol, s_full)
        bunchkaufman!(Hermitian(s_chol, :U))
    end

    pos_src = matrices.position
    ds_src = matrices.overlap_derivatives
    dr_src = matrices.position_derivatives
    d2s_src = matrices.overlap_second_derivatives
    @inbounds for a in 1:3
        for j in 1:n, i in 1:n
            beta[i, j, a] = pos_src[i, j, a] + im * ds_src[i, j, a]
        end
        ldiv!(solver, @view(beta[:, :, a]))
    end
    @inbounds for a in 1:3, b in 1:3
        a == b && continue
        for j in 1:n, i in 1:n
            dbeta[i, j, a, b] = dr_src[i, j, a, b] + im * d2s_src[i, j, a, b]
        end
        mul!(
            @view(dbeta[:, :, a, b]),
            @view(ds_src[:, :, b]),
            @view(beta[:, :, a]),
            -one(ComplexF64),
            one(ComplexF64),
        )
        ldiv!(solver, @view(dbeta[:, :, a, b]))
    end

    vectors_adj = vectors'
    for a in 1:3
        fill!(@view(lower[:, :, a, a]), COMPLEX_ZERO)
        fill!(@view(band[:, :, a, a]), COMPLEX_ZERO)
    end
    for a in 1:3, b in (a + 1):3
        @inbounds for j in 1:n, i in 1:n
            tmp1[i, j] = dbeta[i, j, b, a] - dbeta[i, j, a, b]
        end
        mul!(
            tmp1,
            @view(beta[:, :, a]),
            @view(beta[:, :, b]),
            ComplexF64(0.0, -1.0),
            one(ComplexF64),
        )
        mul!(
            tmp1,
            @view(beta[:, :, b]),
            @view(beta[:, :, a]),
            ComplexF64(0.0, 1.0),
            one(ComplexF64),
        )
        mul!(@view(lower[:, :, a, b]), s_full, tmp1)
        mul!(tmp2, vectors_adj, @view(lower[:, :, a, b]))
        mul!(@view(band[:, :, a, b]), tmp2, vectors)
        @views lower[:, :, b, a] .= .-lower[:, :, a, b]
        @views band[:, :, b, a] .= .-band[:, :, a, b]
    end

    all(isfinite, lower) && all(isfinite, band) ||
        throw(ArgumentError("nonfinite localized metric connection curvature"))
    herm_res = 0.0
    anti_res = 0.0
    @views for a in 1:3, b in 1:3
        herm_res = max(herm_res, _frobenius_hermiticity_defect(band[:, :, a, b]))
        anti_res = max(anti_res, _frobenius_sum_norm(band[:, :, a, b], band[:, :, b, a]))
    end
    return (
        lower = lower,
        band = band,
        hermiticity_residual_angstrom2 = herm_res,
        antisymmetry_residual_angstrom2 = anti_res,
    )
end

"""Populate shared capability channels without using orthogonal gauge-derivative formulas."""
function compute_remaining!(workspace::MatrixElementWorkspace, model::NonorthogonalLocalizedModel)
    prepare_real_space!(workspace, model)
    data, plan = workspace.data, workspace.plan
    _has_capability(data.computed_mask, SPECTRUM) || error("compute_spectrum! must run first")
    data.spectrum_binding == _nonorthogonal_spectrum_binding(workspace, model) || error(
        "Workspace spectrum slot is bound to a different model, plan, or Fourier backend; call compute_spectrum! for the current configuration before compute_remaining!.",
    )
    _invalidate_numerical_capabilities!(data, plan)
    energies = data.spectrum.energies
    if data.hamiltonian !== nothing && data.hamiltonian.energy_differences !== nothing
        @inbounds for m in eachindex(energies), l in eachindex(energies)
            data.hamiltonian.energy_differences[l, m] = energies[l] - energies[m]
        end
    end
    geometry_required = any(
        kind -> has_capability(plan, kind),
        (
            INTERNAL_CONNECTION,
            INTERNAL_CONNECTION_DERIVATIVES,
            GAUGE_CORRECTION,
            BERRY_CONNECTION,
            VELOCITY_VERTICES,
        ),
    )
    needs_second_order = _nonorthogonal_needs_second_order_geometry(plan)
    needs_any_operator = _nonorthogonal_needs_first_order(plan)
    matrices =
        needs_any_operator ? _workspace_nonorthogonal_operators(workspace, model, data.kpoint) :
        nothing
    geometry =
        geometry_required ?
        _nonorthogonal_geometry(
            model,
            data.kpoint,
            data.spectrum,
            plan.degeneracy_threshold;
            denominator_regularization = plan.denominator_regularization,
            convention = plan.wannier_center_convention,
            source_matrices = matrices,
            second_order = needs_second_order,
            scratch = workspace.scratch,
        ) : nothing
    vectors = data.spectrum.eigenvectors
    vectors_adj = vectors'
    scratch = workspace.scratch
    if geometry !== nothing
        record = scratch.metric_diagnostics[data.spectrum]
        scratch.metric_diagnostics[data.spectrum] =
            merge(record, (scalar_geometry = geometry.diagnostics,))
        metrics = scratch.mesh_diagnostics
        isfinite(geometry.minimum_gap) && (
            metrics[:minimum_band_gap_ev] =
                min(get(metrics, :minimum_band_gap_ev, Inf), geometry.minimum_gap)
        )
        for key in (
            :denominator_regularization_ev,
            :ward_residual_angstrom,
            :berry_hermiticity_residual_angstrom,
            :tangent_metric_normalization_residual_angstrom,
            :physical_velocity_hermiticity_residual_ev_angstrom,
            :velocity_commutator_defect_ev_angstrom,
            :maximum_regularization_suppression,
            :energy_hessian_antisymmetry_ev_angstrom2,
            :exact_degenerate_ordered_pairs,
        )
            val = getproperty(geometry.diagnostics, key)
            val === nothing && continue
            metrics[key] = max(get(metrics, key, 0.0), val)
        end
        @views data.position.energy_derivatives .=
            geometry.energy_derivatives[:, 1:plan.spatial_dimension]
        if needs_second_order
            @views data.position.energy_second_derivatives .= geometry.energy_second_derivatives[
                :,
                1:plan.spatial_dimension,
                1:plan.spatial_dimension,
            ]
        end
    end
    if has_capability(plan, WANNIER_CURVATURE)
        curvature = _nonorthogonal_ambient_curvature(matrices, vectors; scratch = scratch)
        position = data.position
        @views position.wannier_curvature .=
            curvature.lower[:, :, 1:plan.spatial_dimension, 1:plan.spatial_dimension]
        @views position.hamiltonian_curvature .=
            curvature.band[:, :, 1:plan.spatial_dimension, 1:plan.spatial_dimension]
        record = scratch.metric_diagnostics[data.spectrum]
        scratch.metric_diagnostics[data.spectrum] = merge(
            record,
            (
                ambient_curvature = (
                    hermiticity_residual_angstrom2 = curvature.hermiticity_residual_angstrom2,
                    antisymmetry_residual_angstrom2 = curvature.antisymmetry_residual_angstrom2,
                    convention = :lower_metric_connection_curvature,
                ),
            ),
        )
        for key in (:hermiticity_residual_angstrom2, :antisymmetry_residual_angstrom2)
            outkey = Symbol("ambient_curvature_", key)
            scratch.mesh_diagnostics[outkey] =
                max(get(scratch.mesh_diagnostics, outkey, 0.0), getproperty(curvature, key))
        end
    end
    for a in 1:plan.spatial_dimension
        if data.hamiltonian !== nothing && data.hamiltonian.derivatives !== nothing
            if geometry !== nothing
                @views data.hamiltonian.derivatives[:, :, a] .=
                    geometry.hamiltonian_derivatives[:, :, a]
            else
                mul!(
                    scratch.diag_tmp1,
                    vectors_adj,
                    @view(matrices.hamiltonian_derivatives[:, :, a])
                )
                mul!(@view(data.hamiltonian.derivatives[:, :, a]), scratch.diag_tmp1, vectors)
            end
        end
        if data.hamiltonian !== nothing && data.hamiltonian.second_derivatives !== nothing
            for b in a:plan.spatial_dimension
                mul!(
                    scratch.diag_tmp1,
                    vectors_adj,
                    @view(matrices.hamiltonian_second_derivatives[:, :, a, b]),
                )
                mul!(
                    @view(data.hamiltonian.second_derivatives[:, :, a, b]),
                    scratch.diag_tmp1,
                    vectors,
                )
                if b != a
                    @views data.hamiltonian.second_derivatives[:, :, b, a] .=
                        data.hamiltonian.second_derivatives[:, :, a, b]
                end
            end
        end
        if data.position !== nothing
            position = data.position
            if position.wannier_gauge !== nothing
                if geometry !== nothing
                    @views position.wannier_gauge[:, :, a] .= geometry.localized_connection[:, :, a]
                else
                    @views position.wannier_gauge[:, :, a] .=
                        matrices.position[:, :, a] .+ im .* matrices.overlap_derivatives[:, :, a]
                end
            end
            if position.wannier_connection_derivatives !== nothing
                for b in 1:plan.spatial_dimension
                    @views position.wannier_connection_derivatives[:, :, a, b] .=
                        matrices.position_derivatives[:, :, a, b] .+
                        im .* matrices.overlap_second_derivatives[:, :, a, b]
                end
            end
            if geometry !== nothing
                position.internal_connection === nothing ||
                    (@views position.internal_connection[:, :, a] .=
                        geometry.band_connection[:, :, a])
                position.gauge_correction === nothing ||
                    (@views position.gauge_correction[:, :, a] .=
                        geometry.eigenvector_derivatives[:, :, a])
                position.berry_connection === nothing ||
                    (@views position.berry_connection[:, :, a] .=
                        geometry.berry_connection[:, :, a])
                position.velocity_vertices === nothing ||
                    (@views position.velocity_vertices[:, :, a] .=
                        geometry.velocity_vertices[:, :, a])
                if needs_second_order
                    for b in 1:plan.spatial_dimension
                        @views position.generalized_derivatives[:, :, a, b] .=
                            geometry.generalized_derivatives[:, :, a, b]
                        position.internal_connection_derivatives === nothing ||
                            (@views position.internal_connection_derivatives[:, :, a, b] .=
                                geometry.connection_derivatives[:, :, a, b])
                    end
                end
            end
        end
    end
    if data.position isa NonorthogonalPositionMatrixData
        data.position.second_order_generation[] =
            (geometry !== nothing && needs_second_order) ? data.generation : typemax(UInt64)
    end
    if data.position !== nothing && data.position.inverse_energy_differences !== nothing
        for l in eachindex(energies), m in eachindex(energies)
            data.position.inverse_energy_differences[l, m] =
                l == m ? 0.0 :
                plan.denominator_regularization == 0 ? inv(energies[m]-energies[l]) :
                (
                    energies[m]-energies[l]
                )/((energies[m]-energies[l])^2+plan.denominator_regularization^2)
        end
    end
    if has_capability(plan, OPTICAL_CUTOFF_VERTICES)
        _prepare_nonorthogonal_optical_cutoff!(
            data.position.optical_cutoff,
            matrices,
            data.spectrum,
            data.generation,
            plan.denominator_regularization,
            plan.wannier_center_convention,
        )
    end
    for kind in _ALL_MATRIX_ELEMENT_KINDS
        has_capability(plan, kind) || continue
        if kind == INTERNAL_CONNECTION_DERIVATIVES && !needs_second_order
            continue
        end
        if !_has_capability(data.computed_mask, kind)
            workspace.counts.capability_computations[kind] += 1
            data.computed_mask |= _capability_bit(kind)
        end
    end
    _record_numerical_parameters!(data, plan)
    return data
end

"""Return the retained D_eta dipoles and differentiated tangent for metric expert consumers.

This existing expert interface retains its original aliases and differentiated
D_eta prescription. It does not select the optional cutoff optical capability.
SHG uses cutoff_optical_position_vertices instead; other consumers are unchanged.

The independent intermediate width weights energy sums only. The orthogonal
Eq.19 correction is unavailable for this prescription and is never silently ignored.
"""
function optical_position_vertices(
    data::KPointMatrixData{H, P},
    eta,
    eta_correction;
    active_pairs = nothing,
) where {H, P <: NonorthogonalPositionMatrixData}
    isfinite(eta) && eta>0 ||
        throw(ArgumentError("SHG intermediate_regularization must be finite and positive in eV"))
    geometric_eta =
        isnan(data.position_regularization_ev) ? data.position.denominator_regularization_ev :
        data.position_regularization_ev
    isfinite(geometric_eta) && geometric_eta>0 || throw(
        ArgumentError(
            "NONORTHOGONAL_SHG_POSITIVE_GEOMETRY_REQUIRED: planned denominator_regularization must be finite and positive in eV",
        ),
    )
    eta_correction && throw(ArgumentError("NONORTHOGONAL_SHG_ETA_CORRECTION_UNSUPPORTED"))
    data.position.second_order_generation[] == data.generation || throw(
        ArgumentError(
            "NONORTHOGONAL_SECOND_ORDER_GEOMETRY_NOT_PREPARED: second-order geometry (generalized_derivatives) was not computed for this k-point generation; request INTERNAL_CONNECTION_DERIVATIVES, HAMILTONIAN_SECOND_DERIVATIVES, or OPTICAL_CUTOFF_VERTICES.",
        ),
    )
    data.berry_connection !== nothing && data.gauge_correction !== nothing || throw(
        ArgumentError(
            "NONORTHOGONAL_OPTICAL_VERTICES_INCOMPLETE: optical_position_vertices requires BERRY_CONNECTION and GAUGE_CORRECTION in the MatrixElementPlan.",
        ),
    )
    return data.berry_connection,
    data.berry_connection,
    data.position.generalized_derivatives,
    data.gauge_correction
end

"""Return optional metric r0/r_eta/Gcut/D0 in the anchored normalized source frame.

Only OPTICAL_CUTOFF_VERTICES prepares this capability. Its slot-owned source
jet retains the raw diagonal connection; the old parallel-gauge point diagonal
must not substitute for it. Geometry eta controls vertices and Gcut; the supplied
positive eta is the independent response energy-sum width, not a new geometry key.
No occupation, tensor selection, charge, volume or BZ weight is inserted here.
The intermediate r_eta aliases the existing slot-owned scalar dipole (including
its point-gauge diagonal). Only its off-diagonal entries enter SHG. The source
Abar diagonal used inside Gcut is retained independently. Other outputs are newly
allocated; active_pairs limits G only, not intermediate sums.
"""
function cutoff_optical_position_vertices(
    data::KPointMatrixData{H, P},
    eta,
    eta_correction;
    active_pairs = nothing,
) where {H, P <: NonorthogonalPositionMatrixData}
    isfinite(eta) && eta>0 ||
        throw(ArgumentError("SHG intermediate_regularization must be finite and positive in eV"))
    eta_correction && throw(ArgumentError("NONORTHOGONAL_SHG_ETA_CORRECTION_UNSUPPORTED"))
    cutoff=data.position.optical_cutoff
    cutoff !== nothing &&
    _has_capability(data.computed_mask, OPTICAL_CUTOFF_VERTICES) &&
    cutoff.generation==data.generation || throw(
        ArgumentError(
            "OPTICAL_CUTOFF_VERTICES must be requested and prepared for this k-point generation",
        ),
    )
    eta_g=cutoff.geometric_regularization_ev
    isfinite(eta_g) && eta_g>0 ||
        throw(ArgumentError("NONORTHOGONAL_SHG_POSITIVE_GEOMETRY_REQUIRED"))
    count=length(data.spectrum.energies)
    bare=zeros(ComplexF64, count, count, 3)
    regular=similar(bare)
    dipole=similar(bare)
    derivative=zeros(ComplexF64, count, count, 3, 3)
    commutator_a=zeros(ComplexF64, count, count)
    commutator_h=similar(commutator_a)
    optical_position_vertices!(
        bare,
        regular,
        dipole,
        nothing,
        derivative,
        commutator_a,
        commutator_h,
        cutoff.source,
        eta_g,
        false;
        active_pairs,
    )
    return dipole, data.berry_connection, derivative, bare
end

"""Return the isolated-band bare curvature in Angstrom squared for a metric endpoint.

The caller selects an isolated band; this does not define degenerate-block response
or prepare a global eta=0 scalar tangent. B=C'*(r+i*S_a)*C obeys B-B'=i*G,
so G is recovered from the prepared connection without dividing by a small gap.
For each ordered pair r0=(B+B')/2+i*(h-(E_n+E_m)*G/2)*I0(E_m-E_n).
I0 is the existing bare cutoff: the finite connection remains when I0=0.
The ambient metric curvature and both ordered position factors are retained.
No occupation, response threshold, width, charge or BZ factor is inserted.
"""
function isolated_band_curvature(
    data::KPointMatrixData{H, P},
    band::Int,
) where {H, P <: NonorthogonalPositionMatrixData}
    energies=data.spectrum.energies
    connection=data.internal_connection
    derivatives=data.hamiltonian_derivatives
    count=length(energies);
    dimension=size(connection, 3)
    row=zeros(ComplexF64, count, dimension);
    column=similar(row)
    for m in 1:count
        m==band && continue
        inverse=bare_energy_inverse(energies[m]-energies[band])
        reverse_inverse=bare_energy_inverse(energies[band]-energies[m])
        average=(energies[band]+energies[m])/2
        for a in 1:dimension
            forward=connection[band, m, a];
            reverse=connection[m, band, a]
            metric_forward=-im*(forward-conj(reverse))
            metric_reverse=-im*(reverse-conj(forward))
            finite_forward=(forward+conj(reverse))/2
            finite_reverse=(reverse+conj(forward))/2
            numerator_forward=derivatives[band, m, a]-average*metric_forward
            numerator_reverse=derivatives[m, band, a]-average*metric_reverse
            row[m, a]=iszero(inverse) ? finite_forward : finite_forward+im*numerator_forward*inverse
            column[
                m,
                a,
            ]=iszero(reverse_inverse) ? finite_reverse :
              finite_reverse+im*numerator_reverse*reverse_inverse
        end
    end
    curvature=zeros(Float64, dimension, dimension)
    for a in 1:dimension, b in 1:dimension
        a==b && continue
        value=real(data.hamiltonian_curvature[band, band, a, b])
        for m in 1:count
            m==band && continue
            value-=2imag(row[m, a]*column[m, b])
        end
        curvature[a, b]=value
    end
    return curvature
end
