const _MIXED_MEMORY_ENV = "WANNIERNLQG_MIXED_MEMORY_LIMIT_BYTES"
const _MIXED_DEFAULT_MEMORY_LIMIT = 1024^3

"""
Store the logical mixed-Fourier mesh and its conjugate integer real-space coordinates.
"""
struct MixedFourierGrid
    mesh::NTuple{3, Int}
    nkdiv::NTuple{3, Int}
    nkfft::NTuple{3, Int}
    factor_source::Symbol
    r_grid::Matrix{Int}
    origin::Vector{Float64}
    directions::Matrix{Float64}
end

"""
Store the capabilities packed lazily for one `MatrixElementPlan`.
"""
struct MixedFourierLayout
    groups::Vector{Symbol}
    channel_count::Int
end

# Map a Fourier operator-group symbol to its matrix capability; reject unknown groups.
@inline function _mixed_group_kind(group::Symbol)
    group === :dH && return HAMILTONIAN_DERIVATIVES
    group === :ddH && return HAMILTONIAN_SECOND_DERIVATIVES
    group === :A && return WANNIER_POSITION
    group === :dA && return INTERNAL_CONNECTION_DERIVATIVES
    group === :curlA && return WANNIER_CURVATURE
    group === :SS && return SPIN
    group === :SH && return SPIN_TIMES_HAMILTONIAN
    group === :SR && return SPIN_TIMES_POSITION
    group === :SHR && return SPIN_TIMES_HAMILTONIAN_POSITION
    error("Mixed Fourier group $(group) has no directional MatrixElementKind.")
end

# Return the scalar, active-axis, or active-pair channel count needed to pack one Fourier group.
@inline function _mixed_group_channel_count(plan::MatrixElementPlan, group::Symbol)
    group in (:H, :S) && return 1
    group === :curlA && return _position_curl_channel_count(plan)
    group in (:nao_dH, :nao_dS, :nao_r) && return 3
    group in (:nao_ddH, :nao_ddS, :nao_dr) && return 9
    kind = _mixed_group_kind(group)
    kind === HAMILTONIAN_SECOND_DERIVATIVES && return _hessian_channel_count(plan)
    return kind in
           (INTERNAL_CONNECTION_DERIVATIVES, SPIN_TIMES_POSITION, SPIN_TIMES_HAMILTONIAN_POSITION) ?
           _pair_channel_count(plan, kind) : _axis_channel_count(plan, kind)
end

"""One reusable FFT buffer, its plan, packed block, byte size, LRU access time, committed metadata digest, and committed degeneracy snapshot."""
mutable struct MixedFourierCacheEntry{N}
    block::NTuple{3, Int}
    buffer::Array{ComplexF64, N}
    plan::Any
    bytes::Int
    last_used::Int
    metadata_digest::UInt64
    committed_degeneracies::Vector{Int}
end

# Preserve 5-argument construction for internal callers and tests.
MixedFourierCacheEntry(
    block::NTuple{3, Int},
    buffer::Array{ComplexF64, N},
    plan,
    bytes::Int,
    last_used::Int,
) where {N} = MixedFourierCacheEntry{N}(block, buffer, plan, bytes, last_used, UInt64(0), Int[])

# Preserve 6-argument construction for internal callers and tests.
MixedFourierCacheEntry(
    block::NTuple{3, Int},
    buffer::Array{ComplexF64, N},
    plan,
    bytes::Int,
    last_used::Int,
    metadata_digest::UInt64,
) where {N} =
    MixedFourierCacheEntry{N}(block, buffer, plan, bytes, last_used, metadata_digest, Int[])

"""
Store memory-bounded FFT buffers for operator, offset, and block combinations.
"""
mutable struct MixedFourierBlockStore
    entries::Dict{Tuple{Symbol, NTuple{3, Float64}, NTuple{3, Int}}, MixedFourierCacheEntry}
    seen_offsets::Set{NTuple{3, Float64}}
    allocated_bytes::Int
    peak_allocated_bytes::Int
    memory_limit_bytes::Int
    pack_seconds::Float64
    fft_seconds::Float64
    extract_seconds::Float64
    fft_calls::Int
    cache_hits::Int
    evictions::Int
    access_clock::Int
    buffer_allocations::Int
    plan_builds::Int
    buffer_allocation_seconds::Float64
    plan_build_seconds::Float64
    repack_seconds::Float64
    phase_builds::Int
    phase_entries::Int
    phase_seconds::Float64
end

"""
Model, grid decomposition, capability layout and bounded FFT store for one matrix workspace.

Mutable base-point, logical/block indices and FFT indices identify the current extraction position.
"""
mutable struct MixedFourierProvider
    model::AbstractResponseModel
    grid::MixedFourierGrid
    layout::MixedFourierLayout
    store::MixedFourierBlockStore
    base_kpoint::Vector{Float64}
    logical_index::NTuple{3, Int}
    block::NTuple{3, Int}
    fft_index::NTuple{3, Int}
    pack_bins::Vector{Int}
    pack_indices::Dict{Symbol, Union{Nothing, Vector{Int}}}
    pack_factors::Vector{ComplexF64}
    pack_factors_staging::Vector{ComplexF64}
    pack_key::Union{Nothing, Tuple{NTuple{3, Int}, NTuple{3, Float64}}}
    pack_metadata_digest::UInt64
    geometry_metadata_digest::UInt64
    frozen_r_vectors::Matrix{Int}
    frozen_pack_bins::Vector{Int}
    frozen_grid_origin::NTuple{3, Float64}
    frozen_grid_directions::NTuple{9, Float64}
    pack_degeneracies::Vector{Int}
    reuse_completed_blocks::Bool
    # One workspace-owned value-major pack scratch, reused across groups and
    # offsets. Its reservation is deducted from the same original byte limit.
    pack_scratch::Union{Nothing, Matrix{ComplexF64}}
    pack_scratch_reserved_bytes::Int
    total_memory_limit_bytes::Int
end

const _MIXED_PROVIDER_LOCK = ReentrantLock()
const _MIXED_PROVIDERS = IdDict{Any, MixedFourierProvider}()
"""
Accumulated direct-Fourier wall time in seconds and call count for one instrumented workspace.
"""
mutable struct FourierTiming
    direct_seconds::Float64
    direct_calls::Int
    phase_calls::Int
    phase_entries::Int
    phase_seconds::Float64
end
const _FOURIER_TIMINGS = IdDict{Any, FourierTiming}()

"""
Attach a fresh zeroed Fourier timing record to the workspace and return it.

Registration is lock-protected; subsequent direct-transform calls accumulate seconds and counts in this record.
"""
function enable_fourier_timing!(workspace::MatrixElementWorkspace)
    return lock(_MIXED_PROVIDER_LOCK) do
        _FOURIER_TIMINGS[workspace] = FourierTiming(0.0, 0, 0, 0, 0.0)
    end
end

"""
Remove and return the workspace's Fourier timing record, or return `nothing` when timing was disabled.
"""
function disable_fourier_timing!(workspace::MatrixElementWorkspace)
    return lock(_MIXED_PROVIDER_LOCK) do
        pop!(_FOURIER_TIMINGS, workspace, nothing)
    end
end

# Add elapsed seconds and one call to an enabled workspace timing record; do nothing when instrumentation is absent.
function _record_direct_fourier!(workspace::MatrixElementWorkspace, seconds::Float64)
    timing = lock(_MIXED_PROVIDER_LOCK) do
        get(_FOURIER_TIMINGS, workspace, nothing)
    end
    timing === nothing && return nothing
    timing.direct_seconds += seconds
    timing.direct_calls += 1
    return nothing
end

# Record full-R phase preparation only in an explicitly instrumented workspace.
function _record_fourier_phase_factors!(
    workspace::MatrixElementWorkspace,
    entries::Int,
    seconds::Float64,
)
    timing = lock(_MIXED_PROVIDER_LOCK) do
        get(_FOURIER_TIMINGS, workspace, nothing)
    end
    timing === nothing && return nothing
    timing.phase_calls += 1
    timing.phase_entries += entries
    timing.phase_seconds += seconds
    return nothing
end

"""
Return direct-transform seconds/counts and the Mixed-FFT statistics for a workspace.

Missing instrumentation contributes zero direct time and calls; reading statistics does not reset counters.
"""
function fourier_timing_stats(workspace::MatrixElementWorkspace)
    timing = lock(_MIXED_PROVIDER_LOCK) do
        get(_FOURIER_TIMINGS, workspace, nothing)
    end
    provider_stats = mixed_fourier_stats(workspace)
    return (
        direct_seconds = timing === nothing ? 0.0 : timing.direct_seconds,
        direct_calls = timing === nothing ? 0 : timing.direct_calls,
        phase_calls = timing === nothing ? 0 : timing.phase_calls,
        phase_entries = timing === nothing ? 0 : timing.phase_entries,
        phase_seconds = timing === nothing ? 0.0 : timing.phase_seconds,
        mixed = provider_stats,
    )
end

# Normalize two mesh counts to a three-tuple with a singleton third axis; reject ranks other than two or three.
function _mixed_mesh_tuple(mesh)
    values = Tuple(Int(x) for x in mesh)
    return length(values) == 1 ? (values[1], 1, 1) :
           length(values) == 2 ? (values[1], values[2], 1) :
           length(values) == 3 ? values :
           error("mixed Fourier mesh must have one to three entries.")
end

# Normalize an optional positive two/three-dimensional decomposition factor, appending a singleton third axis when needed.
function _mixed_factor_tuple(value, label::AbstractString)
    value === nothing && return nothing
    values = Tuple(Int(x) for x in value)
    values =
        length(values) == 1 ? (values[1], 1, 1) :
        length(values) == 2 ? (values[1], values[2], 1) :
        length(values) == 3 ? values : error("$(label) must contain one to three integers.")
    all(>(0), values) || error("$(label) entries must be positive; got $(values).")
    return values
end

"""
Resolve positive `NKdiv` and `NKFFT` factors whose product equals the logical mesh.

At least one factor must be explicit; infer the other by exact division or reject incompatible factors. Return both factors and their provenance symbol.

Resolve mixed fourier factors.
"""
function resolve_mixed_fourier_factors(mesh, r_grid; nkdiv = nothing, nkfft = nothing)
    nkmesh = _mixed_mesh_tuple(mesh)
    requested_nkdiv = _mixed_factor_tuple(nkdiv, "NKdiv")
    requested_nkfft = _mixed_factor_tuple(nkfft, "NKFFT")

    if requested_nkdiv === nothing && requested_nkfft === nothing
        error("Mixed-FFT requires at least one explicit factor: NKdiv or NKFFT.")
    elseif requested_nkdiv === nothing
        all(nkmesh[axis] % requested_nkfft[axis] == 0 for axis in 1:3) ||
            error("NKFFT=$(requested_nkfft) must divide k_mesh=$(nkmesh) exactly.")
        resolved_nkdiv = ntuple(axis -> div(nkmesh[axis], requested_nkfft[axis]), 3)
        return resolved_nkdiv, requested_nkfft, :inferred_nkdiv
    elseif requested_nkfft === nothing
        all(nkmesh[axis] % requested_nkdiv[axis] == 0 for axis in 1:3) ||
            error("NKdiv=$(requested_nkdiv) must divide k_mesh=$(nkmesh) exactly.")
        resolved_nkfft = ntuple(axis -> div(nkmesh[axis], requested_nkdiv[axis]), 3)
        return requested_nkdiv, resolved_nkfft, :inferred_nkfft
    end

    expected = ntuple(axis -> requested_nkdiv[axis] * requested_nkfft[axis], 3)
    expected == nkmesh || error("NKdiv*NKFFT=$(expected) does not equal k_mesh=$(nkmesh).")
    return requested_nkdiv, requested_nkfft, :explicit
end

# Parse the configured per-workspace Mixed-FFT byte limit and reject noninteger or nonpositive values.
function _mixed_memory_limit()
    text = strip(get(ENV, _MIXED_MEMORY_ENV, string(_MIXED_DEFAULT_MEMORY_LIMIT)))
    value = try
        parse(Int, text)
    catch
        error("$(_MIXED_MEMORY_ENV) must be an integer byte count; got $(repr(text)).")
    end
    value > 0 || error("$(_MIXED_MEMORY_ENV) must be positive; got $(value).")
    return value
end

"""
Return the positive Mixed-FFT memory limit in bytes from its environment setting or package default.

Malformed or nonpositive settings raise an error before allocation.
"""
mixed_fourier_memory_limit() = _mixed_memory_limit()

"""
Return the integral Mixed-FFT grid and an empty diagnostic string after resolving explicit mesh factors.

Copy the integer real-space R grid; reject factors that do not multiply exactly to the requested mesh.
"""
function mixed_fourier_grid(model::AbstractResponseModel, mesh; nkdiv = nothing, nkfft = nothing)
    nkmesh = _mixed_mesh_tuple(mesh)
    r_grid = Matrix{Int}(model.r_vectors)
    resolved_nkdiv, resolved_nkfft, factor_source =
        resolve_mixed_fourier_factors(nkmesh, r_grid; nkdiv = nkdiv, nkfft = nkfft)
    return MixedFourierGrid(
        nkmesh,
        resolved_nkdiv,
        resolved_nkfft,
        factor_source,
        r_grid,
        zeros(Float64, 3),
        Matrix{Float64}(I, 3, 3),
    ),
    ""
end

"""
Return a Mixed-FFT slice grid when all projected R coordinates are integral within `tolerance`.

Geometry is in fractional reciprocal coordinates. Return `(nothing,reason)` for incommensurate projections; reject invalid mesh factors and require two mesh counts.
"""
function mixed_fourier_kslice_grid(
    model::AbstractResponseModel,
    mesh,
    origin::AbstractVector{<:Real},
    vector_1::AbstractVector{<:Real},
    vector_2::AbstractVector{<:Real};
    nkdiv = nothing,
    nkfft = nothing,
    tolerance::Float64 = 1e-12,
)
    nkmesh2 = Tuple(Int(x) for x in mesh)
    length(nkmesh2) == 2 || error("KSlice mixed Fourier mesh must have two entries.")
    nkmesh = (nkmesh2[1], nkmesh2[2], 1)
    directions = hcat(Float64.(vector_1), Float64.(vector_2), zeros(Float64, 3))
    projections = transpose(model.r_vectors) * directions[:, 1:2]
    rounded = round.(Int, projections)
    residual = maximum(abs, projections .- rounded; init = 0.0)
    if residual > tolerance
        reason = "KSlice R-vector integer residual $(residual) exceeds $(tolerance)"
        return nothing, reason
    end
    r_grid = zeros(Int, 3, model.num_r_vectors)
    r_grid[1:2, :] .= transpose(rounded)
    resolved_nkdiv, resolved_nkfft, factor_source =
        resolve_mixed_fourier_factors(nkmesh, r_grid; nkdiv = nkdiv, nkfft = nkfft)
    return MixedFourierGrid(
        nkmesh,
        resolved_nkdiv,
        resolved_nkfft,
        factor_source,
        r_grid,
        Float64.(origin),
        directions,
    ),
    ""
end

# Select operator groups needed by the matrix plan and retain the plan for compact Cartesian packing.
function MixedFourierLayout(plan::MatrixElementPlan)
    groups = Symbol[:H]
    channels = 1
    if has_capability(plan, HAMILTONIAN_DERIVATIVES)
        push!(groups, :dH)
        channels += _mixed_group_channel_count(plan, :dH)
    end
    if has_capability(plan, HAMILTONIAN_SECOND_DERIVATIVES)
        push!(groups, :ddH)
        channels += _mixed_group_channel_count(plan, :ddH)
    end
    if has_capability(plan, WANNIER_POSITION)
        push!(groups, :A)
        channels += _mixed_group_channel_count(plan, :A)
    end
    if has_capability(plan, INTERNAL_CONNECTION_DERIVATIVES)
        push!(groups, :dA)
        channels += _mixed_group_channel_count(plan, :dA)
    end
    if _uses_position_curl(plan) && _position_curl_channel_count(plan) > 0
        push!(groups, :curlA)
        channels += _mixed_group_channel_count(plan, :curlA)
    end
    if has_capability(plan, SPIN)
        push!(groups, :SS)
        channels += _mixed_group_channel_count(plan, :SS)
    end
    if has_capability(plan, SPIN_TIMES_HAMILTONIAN)
        push!(groups, :SH)
        channels += _mixed_group_channel_count(plan, :SH)
    end
    if has_capability(plan, SPIN_TIMES_POSITION)
        push!(groups, :SR)
        channels += _mixed_group_channel_count(plan, :SR)
    end
    if has_capability(plan, SPIN_TIMES_HAMILTONIAN_POSITION)
        push!(groups, :SHR)
        channels += _mixed_group_channel_count(plan, :SHR)
    end
    return MixedFourierLayout(groups, channels)
end

# Create an empty operator/offset cache with the configured byte limit and zero allocation, timing and hit counters.
function MixedFourierBlockStore(; memory_limit_bytes::Int = _mixed_memory_limit())
    return MixedFourierBlockStore(
        Dict{Tuple{Symbol, NTuple{3, Float64}, NTuple{3, Int}}, MixedFourierCacheEntry}(),
        Set{NTuple{3, Float64}}(),
        0,
        0,
        memory_limit_bytes,
        0.0,
        0.0,
        0.0,
        0,
        0,
        0,
        0,
        0,
        0,
        0.0,
        0.0,
        0.0,
        0,
        0,
        0.0,
    )
end

# Compute element-payload bytes for one cache entry's committed_degeneracies snapshot.
@inline function _mixed_entry_degeneracy_bytes(model::AbstractResponseModel)
    model isa NonorthogonalLocalizedModel && return 0
    return WorkspacePlanning.checked_array_bytes(Int, (model.num_r_vectors,))
end

# Compute total tracked cache-entry bytes (ComplexF64 FFT buffer plus committed_degeneracies payload).
function _mixed_entry_bytes(
    grid::MixedFourierGrid,
    model::AbstractResponseModel,
    plan::MatrixElementPlan,
    group::Symbol,
)
    channels = _mixed_group_channel_count(plan, group)
    buffer_bytes = WorkspacePlanning.checked_array_bytes(
        ComplexF64,
        (grid.nkfft..., model.num_orbitals, model.num_orbitals, channels),
    )
    return Base.checked_add(buffer_bytes, _mixed_entry_degeneracy_bytes(model))
end

# Reserve at most one largest-group value-major pack scratch for real-space models.
# Low-memory configurations fall back to the original pack layout without raising
# the memory allowance, changing the Fourier formula, or shrinking tight 2-block LRU budgets.
function _mixed_pack_scratch_bytes(grid, workspace, model, memory_limit_bytes::Int)
    (model isa TightBindingModel || model isa NonorthogonalLocalizedModel) || return 0
    memory_limit_bytes <= 0 && return 0
    largest = 0
    total_block = 0
    for group in _mixed_layout(workspace, model).groups
        _mixed_source(workspace, model, group) === nothing && continue
        bytes = _mixed_entry_bytes(grid, model, workspace.plan, group)
        largest = max(largest, bytes)
        try
            total_block = Base.checked_add(total_block, bytes)
        catch err
            err isa OverflowError && return 0
            rethrow()
        end
    end
    largest == 0 && return 0
    if _uses_position_curl(workspace.plan)
        return largest <= div(memory_limit_bytes, 2) ? largest : 0
    end
    needed = try
        Base.checked_add(Base.checked_mul(2, total_block), largest)
    catch err
        err isa OverflowError && return 0
        rethrow()
    end
    return (largest <= div(memory_limit_bytes, 2) && memory_limit_bytes >= needed) ? largest : 0
end

# Reject a provider if even its largest required single-group FFT buffer exceeds the workspace memory share.
function _mixed_preflight_provider!(
    provider::MixedFourierProvider,
    workspace::MatrixElementWorkspace,
)
    largest_group = :H
    largest_bytes = 0
    for group in provider.layout.groups
        source = _mixed_source(workspace, provider.model, group)
        source === nothing && continue
        bytes = _mixed_entry_bytes(provider.grid, provider.model, workspace.plan, group)
        if bytes > largest_bytes
            largest_group = group
            largest_bytes = bytes
        end
    end
    largest_bytes <= provider.store.memory_limit_bytes && return provider
    reason =
        "minimum mixed buffer group=$(largest_group), bytes=$(largest_bytes) exceeds " *
        "per-workspace share=$(provider.store.memory_limit_bytes)"
    error("Mixed Fourier memory/configuration error: $(reason)")
end

"""Select operator groups for the orthogonal workspace capability plan."""
_mixed_layout(workspace, model) = MixedFourierLayout(workspace.plan)

"""Retain the existing orthogonal grid contract without additional localized restrictions."""
_validate_mixed_model_grid(model, grid) = nothing

"""Return the declared replica degeneracy used to weight an orthogonal real-space cell."""
_mixed_r_degeneracy(model, cell) = model.r_degeneracies[cell]

# Mix one 64-bit word into a deterministic zero-allocation Mixed-FFT metadata digest.
@inline function _mixed_mix_u64(h::UInt64, v::UInt64)
    z = xor(h, v) * 0x9e3779b97f4a7c15
    return xor(z, z >> 30) * 0xbf58476d1ce4e5b9
end

# Convert one integer real-space coordinate entry into canonical 64-bit digest bits without dynamic dispatch.
@inline _mixed_coord_bits(val::Integer) = reinterpret(UInt64, Int64(val))
# Convert one floating-point real-space coordinate entry into canonical 64-bit digest bits without dynamic dispatch.
@inline _mixed_coord_bits(val::Real) = reinterpret(UInt64, Float64(val))

const _MIXED_GEOM_DIGEST_SEED = 0xcbf29ce484222325
const _MIXED_GEOM_R1_SEED = 0x9e3779b97f4a7c15
const _MIXED_GEOM_R2_SEED = 0xbf58476d1ce4e5b9
const _MIXED_GEOM_R3_SEED = 0x94d049bb133111eb
const _MIXED_DEG_DIGEST_SEED = 0x517cc1b727220a95

# Finalize four independent nonlinear geometry lanes (bin, r1, r2, r3) into one order-sensitive 64-bit digest.
@inline function _mixed_finalize_geom_lanes(hb::UInt64, h1::UInt64, h2::UInt64, h3::UInt64)
    h = _mixed_mix_u64(hb, h1)
    h = _mixed_mix_u64(h, h2)
    return _mixed_mix_u64(h, h3)
end

# Compute a zero-allocation digest over frozen Mixed-FFT real-space vector and bin geometry.
function _mixed_geometry_metadata_digest(model::M, pack_bins::Vector{Int}, nr::Int) where {M}
    hb = _MIXED_GEOM_DIGEST_SEED
    hb = _mixed_mix_u64(hb, UInt64(nr))
    rv = model.r_vectors
    nrows = size(rv, 1)
    hb = _mixed_mix_u64(hb, UInt64(nrows))
    hb = _mixed_mix_u64(hb, UInt64(size(rv, 2)))
    if nrows == 3
        h1 = _MIXED_GEOM_R1_SEED
        h2 = _MIXED_GEOM_R2_SEED
        h3 = _MIXED_GEOM_R3_SEED
        @inbounds for r in 1:nr
            hb = _mixed_mix_u64(hb, reinterpret(UInt64, Int64(pack_bins[r])))
            h1 = _mixed_mix_u64(h1, _mixed_coord_bits(rv[1, r]))
            h2 = _mixed_mix_u64(h2, _mixed_coord_bits(rv[2, r]))
            h3 = _mixed_mix_u64(h3, _mixed_coord_bits(rv[3, r]))
        end
        return _mixed_finalize_geom_lanes(hb, h1, h2, h3)
    end
    h = hb
    @inbounds for r in 1:nr
        h = _mixed_mix_u64(h, reinterpret(UInt64, Int64(pack_bins[r])))
        for axis in 1:nrows
            h = _mixed_mix_u64(h, _mixed_coord_bits(rv[axis, r]))
        end
    end
    return h
end

# Compute a zero-allocation dual-channel digest over real-space geometry plus orthogonal replica degeneracies.
function _mixed_phase_metadata_digest(model::M, pack_bins::Vector{Int}, nr::Int) where {M}
    geom_h = _mixed_geometry_metadata_digest(model, pack_bins, nr)
    model isa NonorthogonalLocalizedModel && return geom_h
    degs = model.r_degeneracies
    deg_h = _mixed_mix_u64(_MIXED_DEG_DIGEST_SEED, UInt64(nr))
    @inbounds for r in 1:nr
        deg_h = _mixed_mix_u64(deg_h, _mixed_coord_bits(degs[r]))
    end
    return _mixed_mix_u64(geom_h, deg_h)
end

# Return true when a cache entry carries a valid LocalComplexFFTPlan bound to its own buffer.
@inline function _mixed_entry_plan_valid(entry::MixedFourierCacheEntry)
    return entry.plan isa FFTBuffers.LocalComplexFFTPlan &&
           entry.plan.buffer === entry.buffer &&
           entry.plan.plan !== nothing
end

# Return true iff the model's current orthogonal replica degeneracies exactly match a committed integer snapshot element-by-element.
@inline function _mixed_degeneracies_match(
    model::M,
    committed::Vector{Int},
    nr::Int,
) where {M <: AbstractResponseModel}
    model isa NonorthogonalLocalizedModel && return true
    Base.require_one_based_indexing(committed)
    length(committed) == nr || return false
    degs = model.r_degeneracies
    @inbounds for r_index in 1:nr
        degs[r_index] == committed[r_index] || return false
    end
    return true
end

# Copy validated orthogonal replica degeneracies into a pre-sized private integer snapshot without allocating on matching length.
@inline function _mixed_copy_degeneracies!(
    dest::Vector{Int},
    model::M,
    nr::Int,
) where {M <: AbstractResponseModel}
    model isa NonorthogonalLocalizedModel && return dest
    degs = model.r_degeneracies
    length(dest) == nr || resize!(dest, nr)
    @inbounds for r_index in 1:nr
        dest[r_index] = Int(degs[r_index])
    end
    return dest
end

# Validate real-space cell degeneracy metadata before computing any Mixed-FFT phase factors.
function _validate_mixed_r_degeneracies(model, nr::Int)
    model isa NonorthogonalLocalizedModel && return nothing
    degs = model.r_degeneracies
    Base.require_one_based_indexing(degs)
    length(degs) >= nr || throw(
        DimensionMismatch("Mixed-FFT r_degeneracies length $(length(degs)) < num_r_vectors=$(nr)."),
    )
    @inbounds for r_index in 1:nr
        deg = degs[r_index]
        (isfinite(deg) && deg > 0) || throw(
            ArgumentError(
                "Mixed-FFT r_degeneracies[$(r_index)] must be finite and positive; got $(deg).",
            ),
        )
    end
    return nothing
end

# Invalidate any backend-specific direct operator cache sharing scratch buffers with Mixed extraction.
_invalidate_direct_operator_cache!(scratch) = nothing

"""
Register a Mixed-FFT provider for this workspace and model, with explicit grid factors and byte limit.

Set FFTW to one thread and preflight the required buffer size; incompatible memory configuration raises an error.
"""
function enable_mixed_fourier!(
    workspace::MatrixElementWorkspace,
    model::AbstractResponseModel,
    grid::MixedFourierGrid;
    memory_limit_bytes::Int = _mixed_memory_limit(),
)
    _validate_mixed_model_grid(model, grid)
    FFTW.set_num_threads(1)
    reserved = _mixed_pack_scratch_bytes(grid, workspace, model, memory_limit_bytes)
    bins = [
        1 +
        mod(grid.r_grid[1, r], grid.nkfft[1]) +
        grid.nkfft[1] * (
            mod(grid.r_grid[2, r], grid.nkfft[2]) +
            grid.nkfft[2] * mod(grid.r_grid[3, r], grid.nkfft[3])
        ) for r in 1:model.num_r_vectors
    ]
    geom_digest = _mixed_geometry_metadata_digest(model, bins, model.num_r_vectors)
    frozen_rv = copy(model.r_vectors)
    frozen_bins = copy(bins)
    Base.require_one_based_indexing(grid.origin, grid.directions)
    length(grid.origin) == 3 || throw(
        DimensionMismatch("Mixed-FFT grid.origin must have length 3; got $(length(grid.origin))."),
    )
    size(grid.directions) == (3, 3) || throw(
        DimensionMismatch(
            "Mixed-FFT grid.directions must have size (3, 3); got $(size(grid.directions)).",
        ),
    )
    frozen_origin = (Float64(grid.origin[1]), Float64(grid.origin[2]), Float64(grid.origin[3]))
    frozen_directions = (
        Float64(grid.directions[1, 1]),
        Float64(grid.directions[2, 1]),
        Float64(grid.directions[3, 1]),
        Float64(grid.directions[1, 2]),
        Float64(grid.directions[2, 2]),
        Float64(grid.directions[3, 2]),
        Float64(grid.directions[1, 3]),
        Float64(grid.directions[2, 3]),
        Float64(grid.directions[3, 3]),
    )
    (all(isfinite, frozen_origin) && all(isfinite, frozen_directions)) ||
        throw(ArgumentError("Mixed-FFT grid origin and directions must be finite."))
    init_pack_degs = model isa NonorthogonalLocalizedModel ? Int[] : zeros(Int, model.num_r_vectors)
    provider = MixedFourierProvider(
        model,
        grid,
        _mixed_layout(workspace, model),
        MixedFourierBlockStore(; memory_limit_bytes = memory_limit_bytes - reserved),
        zeros(Float64, 3),
        (0, 0, 0),
        (0, 0, 0),
        (0, 0, 0),
        bins,
        Dict{Symbol, Union{Nothing, Vector{Int}}}(),
        zeros(ComplexF64, model.num_r_vectors),
        zeros(ComplexF64, model.num_r_vectors),
        nothing,
        UInt64(0),
        geom_digest,
        frozen_rv,
        frozen_bins,
        frozen_origin,
        frozen_directions,
        init_pack_degs,
        false,
        nothing,
        reserved,
        memory_limit_bytes,
    )
    # A failing preflight must not leave a registered provider behind.
    _mixed_preflight_provider!(provider, workspace)
    lock(_MIXED_PROVIDER_LOCK) do
        _MIXED_PROVIDERS[workspace] = provider
    end
    _invalidate_direct_operator_cache!(workspace.scratch)
    return provider
end

"""
Detach and return the workspace's Mixed-FFT provider under the registry lock; return `nothing` if absent.
"""
function disable_mixed_fourier!(workspace::MatrixElementWorkspace)
    removed = lock(_MIXED_PROVIDER_LOCK) do
        pop!(_MIXED_PROVIDERS, workspace, nothing)
    end
    _invalidate_direct_operator_cache!(workspace.scratch)
    return removed
end

# Read a workspace's optional Mixed-FFT provider under the shared registry lock.
function _mixed_provider(workspace::MatrixElementWorkspace)
    return lock(_MIXED_PROVIDER_LOCK) do
        get(_MIXED_PROVIDERS, workspace, nothing)
    end
end

"""Report whether one workspace owns a Mixed-FFT provider, without exposing it."""
has_mixed_fourier_provider(workspace::MatrixElementWorkspace) =
    _mixed_provider(workspace) !== nothing

"""
Set the provider's base fractional point and derive its block/FFT indices from the logical mesh index.

Return `nothing` when Mixed-FFT is disabled; the optional index bypasses inference from the point coordinates.
"""
function begin_mixed_kpoint!(
    workspace::MatrixElementWorkspace,
    kpoint::AbstractVector{<:Real},
    logical_index::Union{Nothing, NTuple{3, Int}} = nothing,
)
    provider = _mixed_provider(workspace)
    provider === nothing && return nothing
    grid = provider.grid
    logical = if logical_index === nothing
        ntuple(i -> mod(round(Int, kpoint[i] * grid.mesh[i]), grid.mesh[i]), 3)
    else
        logical_index
    end
    copyto!(provider.base_kpoint, kpoint)
    provider.logical_index = logical
    provider.block = ntuple(i -> mod(logical[i], grid.nkdiv[i]), 3)
    provider.fft_index = ntuple(i -> mod(div(logical[i], grid.nkdiv[i]), grid.nkfft[i]), 3)
    return provider
end

# Round the displacement from the provider's base point to thirteen decimal digits for an offset cache key.
@inline function _mixed_delta_key(provider::MixedFourierProvider, kpoint)
    return ntuple(i -> round(Float64(kpoint[i] - provider.base_kpoint[i]); digits = 13), 3)
end

# Resolve a Fourier group to its prepared model/operator array, retaining the source's existing gauge.
@inline function _mixed_source(
    workspace::MatrixElementWorkspace,
    model::AbstractResponseModel,
    group::Symbol,
)
    group === :H && return model.hamiltonian_r
    group === :dH && return workspace.scratch.hamiltonian.gradient_real_space
    group === :ddH && return workspace.scratch.hamiltonian.hessian_real_space
    group === :A && return model.position_r
    group === :dA && return workspace.scratch.position.gradient_real_space
    group === :curlA && return workspace.scratch.position.curl_real_space
    group === :SS && return workspace.sources.spin.spin_r
    group === :SH && return workspace.sources.spin_velocity.spin_hamiltonian_r
    group === :SR && return workspace.sources.spin_velocity.spin_position_r
    group === :SHR && return workspace.sources.spin_velocity.spin_hamiltonian_position_r
    error("Unsupported mixed Fourier source group $(group).")
end

"""
Estimate resident buffers when every planned group is cached at each offset.
"""
function mixed_fourier_buffer_estimate(
    grid::MixedFourierGrid,
    workspace::MatrixElementWorkspace,
    model::AbstractResponseModel;
    offset_count::Int = 1,
    safety_factor::Float64 = 1.0,
    memory_limit_bytes::Int = _mixed_memory_limit(),
)
    offset_count > 0 || error("offset_count must be positive; got $(offset_count).")
    safety_factor >= 1.0 || error("safety_factor must be at least 1.0; got $(safety_factor).")
    layout = _mixed_layout(workspace, model)
    group_bytes = NamedTuple[]
    bytes_per_offset = 0
    largest_group = :H
    largest_group_bytes = 0
    for group in layout.groups
        source = _mixed_source(workspace, model, group)
        source === nothing && continue
        bytes = _mixed_entry_bytes(grid, model, workspace.plan, group)
        push!(group_bytes, (group = group, bytes = bytes))
        bytes_per_offset = Base.checked_add(bytes_per_offset, bytes)
        if bytes > largest_group_bytes
            largest_group = group
            largest_group_bytes = bytes
        end
    end
    fixed_scratch_bytes = _mixed_pack_scratch_bytes(grid, workspace, model, memory_limit_bytes)
    raw_bytes = WorkspacePlanning.checked_sum_bytes((
        Base.checked_mul(offset_count, bytes_per_offset),
        fixed_scratch_bytes,
    ))
    estimated_bytes = ceil(Int, safety_factor * raw_bytes)
    return (
        estimated_bytes = estimated_bytes,
        bytes_per_offset = bytes_per_offset,
        fixed_scratch_bytes = fixed_scratch_bytes,
        largest_group = largest_group,
        largest_group_bytes = largest_group_bytes,
        offset_count = offset_count,
        safety_factor = safety_factor,
        channel_count = layout.channel_count,
        groups = copy(layout.groups),
        group_bytes = group_bytes,
    )
end

# Find the least recently used entry, optionally restricted to a compatible operator group.
function _mixed_lru_key(store::MixedFourierBlockStore, group::Union{Nothing, Symbol} = nothing)
    oldest_key = nothing
    oldest_access = typemax(Int)
    for (key, entry) in store.entries
        (group === nothing || key[1] === group) && entry.last_used < oldest_access || continue
        oldest_key = key
        oldest_access = entry.last_used
    end
    return oldest_key
end

# Allocate or recycle one FFT buffer without exceeding the workspace byte limit, returning rollback metadata for atomic `_mixed_copy!` recovery.
function _mixed_allocate_entry_with_rollback!(
    provider::MixedFourierProvider,
    group::Symbol,
    delta::NTuple{3, Float64},
    plan::MatrixElementPlan,
)
    grid = provider.grid
    channels = _mixed_group_channel_count(plan, group)
    shape = (grid.nkfft..., provider.model.num_orbitals, provider.model.num_orbitals, channels)
    bytes = _mixed_entry_bytes(grid, provider.model, plan, group)
    store = provider.store
    key = (group, delta, provider.block)
    # A block-major owner never revisits its completed block. Reuse its same-group,
    # same-offset storage without changing pack order or relying on a larger cache.
    if provider.reuse_completed_blocks
        compatible_key = _mixed_lru_key(store, group)
        if compatible_key !== nothing &&
           compatible_key[2] == delta &&
           compatible_key[3] != provider.block
            candidate = store.entries[compatible_key]
            _mixed_entry_plan_valid(candidate) || throw(
                ArgumentError(
                    "Mixed-FFT cache entry requires a valid LocalComplexFFTPlan bound to entry.buffer.",
                ),
            )
            old_block = candidate.block
            old_digest = candidate.metadata_digest
            entry = pop!(store.entries, compatible_key)
            entry.block = (-1, -1, -1)
            entry.metadata_digest = UInt64(0)
            store.entries[key] = entry
            store.evictions += 1
            return entry, compatible_key, old_block, old_digest
        end
    end
    if store.allocated_bytes + bytes > store.memory_limit_bytes
        compatible_key = _mixed_lru_key(store, group)
        if compatible_key !== nothing
            candidate = store.entries[compatible_key]
            _mixed_entry_plan_valid(candidate) || throw(
                ArgumentError(
                    "Mixed-FFT cache entry requires a valid LocalComplexFFTPlan bound to entry.buffer.",
                ),
            )
            old_block = candidate.block
            old_digest = candidate.metadata_digest
            entry = pop!(store.entries, compatible_key)
            entry.block = (-1, -1, -1)
            entry.metadata_digest = UInt64(0)
            store.entries[key] = entry
            store.evictions += 1
            return entry, compatible_key, old_block, old_digest
        end
        while store.allocated_bytes + bytes > store.memory_limit_bytes
            victim_key = _mixed_lru_key(store)
            victim_key === nothing && error(
                "Mixed Fourier memory/configuration error: group=$(group) buffer exceeds " *
                "per-workspace limit=$(store.memory_limit_bytes) bytes.",
            )
            victim = pop!(store.entries, victim_key)
            store.allocated_bytes -= victim.bytes
            store.evictions += 1
        end
    end
    store.allocated_bytes + bytes <= store.memory_limit_bytes || error(
        "Internal mixed Fourier memory accounting error: requested $(bytes) bytes with " *
        "$(store.allocated_bytes)/$(store.memory_limit_bytes) bytes already allocated.",
    )
    # ESTIMATE planning does not read or write the array (FFTW.jl fft.jl).
    # _mixed_pack_and_fft! clears every element before its first numerical use.
    allocation_t0 = time_ns()
    buffer = Array{ComplexF64}(undef, shape)
    store.buffer_allocation_seconds += (time_ns() - allocation_t0) * 1e-9
    store.buffer_allocations += 1
    plan_t0 = time_ns()
    fft_plan = FFTBuffers.LocalComplexFFTPlan(
        buffer,
        (1, 2, 3);
        direction = :backward,
        flags = FFTW.ESTIMATE,
        execution = Val(:multiply),
    )
    store.plan_build_seconds += (time_ns() - plan_t0) * 1e-9
    store.plan_builds += 1
    init_entry_degs =
        provider.model isa NonorthogonalLocalizedModel ? Int[] :
        zeros(Int, provider.model.num_r_vectors)
    entry =
        MixedFourierCacheEntry((-1, -1, -1), buffer, fft_plan, bytes, 0, UInt64(0), init_entry_degs)
    store.entries[key] = entry
    store.allocated_bytes += bytes
    store.peak_allocated_bytes = max(store.peak_allocated_bytes, store.allocated_bytes)
    return entry, nothing, (-1, -1, -1), UInt64(0)
end

# Allocate or recycle one FFT buffer without exceeding the workspace byte limit.
function _mixed_allocate_entry!(
    provider::MixedFourierProvider,
    group::Symbol,
    delta::NTuple{3, Float64},
    plan::MatrixElementPlan,
)
    entry, _, _, _ = _mixed_allocate_entry_with_rollback!(provider, group, delta, plan)
    return entry
end

# Build compact Cartesian source indices, returning nothing when the selected payload already has dense storage order.
function _mixed_source_indices(source, plan::MatrixElementPlan, group::Symbol, num_orbitals::Int)
    group in
    (:H, :S, :dH, :ddH, :dA, :curlA, :nao_dH, :nao_dS, :nao_ddH, :nao_ddS, :nao_r, :nao_dr) &&
        return nothing
    kind = _mixed_group_kind(group)
    channels = _mixed_group_channel_count(plan, group)
    indices = Vector{Int}(undef, num_orbitals^2 * channels)
    output_index = 0
    if group in (:A, :SS, :SH)
        for channel in 1:channels
            direction = _axis_for_channel(plan, kind, channel)
            for orbital_column in 1:num_orbitals, orbital_row in 1:num_orbitals
                output_index += 1
                indices[output_index] =
                    orbital_row +
                    num_orbitals * (orbital_column - 1 + num_orbitals * (direction - 1))
            end
        end
    else
        first_direction_count = size(source, 3)
        for channel in 1:channels
            first_direction, second_direction = _pair_for_channel(plan, kind, channel)
            for orbital_column in 1:num_orbitals, orbital_row in 1:num_orbitals
                output_index += 1
                indices[output_index] =
                    orbital_row +
                    num_orbitals * (
                        orbital_column - 1 +
                        num_orbitals *
                        (first_direction - 1 + first_direction_count * (second_direction - 1))
                    )
            end
        end
    end
    source_value_count = prod(Base.front(size(source)))
    length(indices) == source_value_count &&
        all(index == position for (position, index) in pairs(indices)) &&
        return nothing
    return indices
end

# Pure side-effect-free preflight validation for low-memory cached Mixed-FFT packing before zeroing destination buffers.
function _validate_mixed_pack_cached(flattened, source_flat, bins, factors, indices)
    Base.require_one_based_indexing(flattened, source_flat, bins, factors)
    indices === nothing || Base.require_one_based_indexing(indices)
    nr = size(source_flat, 2)
    nv = indices === nothing ? size(source_flat, 1) : length(indices)
    nb = size(flattened, 1)
    length(bins) == length(factors) == nr || throw(DimensionMismatch("R metadata"))
    size(flattened, 2) == nv || throw(DimensionMismatch("pack destination width"))
    all(b -> 1 <= b <= nb, bins) || throw(BoundsError(flattened, bins))
    indices === nothing ||
        all(i -> 1 <= i <= size(source_flat, 1), indices) ||
        throw(BoundsError(source_flat, indices))
    (
        Base.mightalias(flattened, source_flat) ||
        Base.mightalias(flattened, bins) ||
        Base.mightalias(flattened, factors) ||
        (indices !== nothing && Base.mightalias(flattened, indices))
    ) && throw(ArgumentError("owned pack output aliases input"))
    return nothing
end

# Pack in the original R/value order, reusing geometric factors across operator groups.
function _mixed_pack_cached!(flattened, source_flat, bins, factors, indices)
    _validate_mixed_pack_cached(flattened, source_flat, bins, factors, indices)
    for r_index in axes(source_flat, 2)
        linear = bins[r_index]
        factor = factors[r_index]
        if indices === nothing
            for value_index in axes(source_flat, 1)
                flattened[linear, value_index] += factor * source_flat[value_index, r_index]
            end
        else
            for value_index in eachindex(indices)
                flattened[linear, value_index] +=
                    factor * source_flat[indices[value_index], r_index]
            end
        end
    end
    return flattened
end

# Pure side-effect-free preflight validation for contiguous zero-origin Mixed-FFT packing.
function _validate_mixed_contiguous_zero_pack(
    dest::AbstractMatrix{ComplexF64},
    source::AbstractMatrix{ComplexF64},
    bins::Vector{Int},
    factors::Vector{ComplexF64},
    indices::Union{Nothing, Vector{Int}},
    scratch::AbstractMatrix{ComplexF64},
)
    Base.require_one_based_indexing(dest, source, bins, factors, scratch)
    indices === nothing || Base.require_one_based_indexing(indices)
    nr = size(source, 2)
    nv = indices === nothing ? size(source, 1) : length(indices)
    nb = size(dest, 1)
    length(bins) == length(factors) == nr || throw(DimensionMismatch("R metadata"))
    size(dest, 2) == nv && size(scratch) == (nv, nb) ||
        throw(DimensionMismatch("pack scratch/destination"))
    all(b -> 1 <= b <= nb, bins) || throw(BoundsError(dest, bins))
    indices === nothing ||
        all(i -> 1 <= i <= size(source, 1), indices) ||
        throw(BoundsError(source, indices))
    (
        Base.mightalias(dest, scratch) ||
        any(
            x -> Base.mightalias(dest, x) || Base.mightalias(scratch, x),
            (source, bins, factors),
        ) ||
        (
            indices !== nothing &&
            (Base.mightalias(dest, indices) || Base.mightalias(scratch, indices))
        )
    ) && throw(ArgumentError("owned pack scratch/output aliases input"))
    return nothing
end

# Caller-owned, zero-origin pack hypothesis; no global scratch, no phase or FFT policy.
function _mixed_contiguous_zero_pack!(
    dest::AbstractMatrix{ComplexF64},
    source::AbstractMatrix{ComplexF64},
    bins::Vector{Int},
    factors::Vector{ComplexF64},
    indices::Union{Nothing, Vector{Int}},
    scratch::AbstractMatrix{ComplexF64},
)
    _validate_mixed_contiguous_zero_pack(dest, source, bins, factors, indices, scratch)
    fill!(scratch, 0)
    if indices===nothing
        for r in axes(source, 2)
            b=bins[r];
            factor=factors[r]
            @inbounds for v in axes(source, 1)
                scratch[v, b]+=factor*source[v, r]
            end
        end
    else
        for r in axes(source, 2)
            b=bins[r];
            factor=factors[r]
            @inbounds for v in eachindex(indices)
                scratch[v, b]+=factor*source[indices[v], r]
            end
        end
    end
    permutedims!(dest, scratch, (2, 1))
    dest
end

# Borrow the existing loaded Cartesian component arrays once per group pack.
# The same validated numerical pack kernel handles each component: no dense A
# materialization, changed R sum order, extra cache, or IO-owned computation.
# Pack a general 3D (n, n, nR) operator slice into (n^2, nb) scratch without calling abstract reshape().
function _mixed_contiguous_zero_pack_3d!(
    dest::AbstractMatrix{ComplexF64},
    source::AbstractArray{ComplexF64, 3},
    bins::Vector{Int},
    factors::Vector{ComplexF64},
    scratch::AbstractMatrix{ComplexF64},
)
    Base.require_one_based_indexing(dest, source, bins, factors, scratch)
    n1, n2, nr = size(source)
    nv = Base.checked_mul(n1, n2)
    nb = size(dest, 1)
    length(bins) == length(factors) == nr || throw(DimensionMismatch("R metadata"))
    size(dest, 2) == nv && size(scratch) == (nv, nb) ||
        throw(DimensionMismatch("pack scratch/destination"))
    all(b -> 1 <= b <= nb, bins) || throw(BoundsError(dest, bins))
    (
        Base.mightalias(dest, scratch) ||
        any(x -> Base.mightalias(dest, x) || Base.mightalias(scratch, x), (source, bins, factors))
    ) && throw(ArgumentError("owned pack scratch/output aliases input"))
    fill!(scratch, 0)
    @inbounds for r in 1:nr
        b = bins[r]
        factor = factors[r]
        v = 0
        for j in 1:n2, i in 1:n1
            v += 1
            scratch[v, b] += factor * source[i, j, r]
        end
    end
    permutedims!(dest, scratch, (2, 1))
    return dest
end

# Flatten a concrete 3D (n, n, nR) operator slice into a (n^2, nR) view without abstract ReshapedArray dispatch.
@inline function _pack_position_component!(
    dest_view::AbstractMatrix{ComplexF64},
    comp::Base.ReshapedArray{ComplexF64, 3, P, Tuple{}},
    pair_values::Int,
    nr::Int,
    bins::Vector{Int},
    factors::Vector{ComplexF64},
    scratch_view::AbstractMatrix{ComplexF64},
) where {P <: AbstractVector{ComplexF64}}
    p = parent(comp)
    length(p) == Base.checked_mul(pair_values, nr) ||
        throw(DimensionMismatch("reshaped operator length $(length(p)) != ($(pair_values), $(nr))"))
    component_flat = Base.ReshapedArray(p, (pair_values, nr), ())
    return _mixed_contiguous_zero_pack!(
        dest_view,
        component_flat,
        bins,
        factors,
        nothing,
        scratch_view,
    )
end

# Flatten a dense 3D position component array and pack it into the caller-owned scratch.
@inline function _pack_position_component!(
    dest_view::AbstractMatrix{ComplexF64},
    comp::Array{ComplexF64, 3},
    pair_values::Int,
    nr::Int,
    bins::Vector{Int},
    factors::Vector{ComplexF64},
    scratch_view::AbstractMatrix{ComplexF64},
)
    return _mixed_contiguous_zero_pack!(
        dest_view,
        reshape(comp, pair_values, nr),
        bins,
        factors,
        nothing,
        scratch_view,
    )
end

# Pack a general 3D position component array directly without abstract reshape dispatch.
@inline function _pack_position_component!(
    dest_view::AbstractMatrix{ComplexF64},
    comp::AbstractArray{ComplexF64, 3},
    pair_values::Int,
    nr::Int,
    bins::Vector{Int},
    factors::Vector{ComplexF64},
    scratch_view::AbstractMatrix{ComplexF64},
)
    return _mixed_contiguous_zero_pack_3d!(dest_view, comp, bins, factors, scratch_view)
end

# Validate trailing-R dimension and compute leading value count before flattening an operator source.
@inline function _checked_source_value_count(source::AbstractArray{ComplexF64}, nr::Int)
    Base.require_one_based_indexing(source)
    ndims(source) >= 2 || throw(
        DimensionMismatch("operator source must have at least 2 dimensions; got $(ndims(source))"),
    )
    nr >= 0 || throw(DimensionMismatch("num_r_vectors must be non-negative; got $(nr)"))
    size(source, ndims(source)) == nr || throw(
        DimensionMismatch(
            "operator source trailing R dimension $(size(source, ndims(source))) != expected $(nr)",
        ),
    )
    nv = prod(Base.front(size(source)))
    length(source) == Base.checked_mul(nv, nr) ||
        throw(DimensionMismatch("operator source length $(length(source)) != ($(nv), $(nr))"))
    return nv
end

# Flatten a general operator array to (values, nR) while unwrapping packed mmap ReshapedArray slices.
@inline function _flat_source_r_matrix(
    source::Base.ReshapedArray{ComplexF64, 3, P, Tuple{}},
    nr::Int,
) where {P <: AbstractVector{ComplexF64}}
    nv = _checked_source_value_count(source, nr)
    p = parent(source)
    length(p) == Base.checked_mul(nv, nr) ||
        throw(DimensionMismatch("reshaped operator length $(length(p)) != ($(nv), $(nr))"))
    return Base.ReshapedArray(p, (nv, nr), ())
end

# Flatten a dense ComplexF64 operator array directly to (values, nR).
@inline function _flat_source_r_matrix(source::Array{ComplexF64}, nr::Int)
    nv = _checked_source_value_count(source, nr)
    return reshape(source, nv, nr)
end

# Fallback flattening of an arbitrary AbstractArray operator source to (values, nR).
@inline function _flat_source_r_matrix(source::AbstractArray{ComplexF64}, nr::Int)
    nv = _checked_source_value_count(source, nr)
    return reshape(source, nv, nr)
end

# Pure side-effect-free preflight validation for packed Cartesian position Mixed-FFT packing.
function _validate_mixed_contiguous_position_pack(
    dest::AbstractMatrix{ComplexF64},
    source::PackedCartesianOperator{1, 4, C},
    bins::Vector{Int},
    factors::Vector{ComplexF64},
    indices::Union{Nothing, Vector{Int}},
    scratch::AbstractMatrix{ComplexF64},
) where {C}
    Base.require_one_based_indexing(dest, source, bins, factors, scratch)
    indices === nothing || Base.require_one_based_indexing(indices)
    n = size(source, 1)
    pair_values = Base.checked_mul(n, n)
    size(source, 2) == n && pair_values > 0 ||
        throw(DimensionMismatch("position component orbitals"))
    nr = size(source, 4)
    nv = size(dest, 2)
    rem(nv, pair_values) == 0 || throw(DimensionMismatch("position component values"))
    channels = div(nv, pair_values)
    length(bins) == length(factors) == nr || throw(DimensionMismatch("R metadata"))
    size(scratch) == (nv, size(dest, 1)) || throw(DimensionMismatch("pack scratch/destination"))
    all(b -> 1 <= b <= size(dest, 1), bins) || throw(BoundsError(dest, bins))
    indices === nothing ||
        length(indices) == nv ||
        throw(DimensionMismatch("position source indices"))
    directions = Vector{Int}(undef, channels)
    for channel in 1:channels
        first_value = (channel - 1) * pair_values + 1
        direction = indices === nothing ? channel : fld(indices[first_value] - 1, pair_values) + 1
        1 <= direction <= size(source, 3) || throw(BoundsError(source, direction))
        source.available[direction] ||
            throw(ArgumentError("requested Cartesian component was not loaded by the demand plan"))
        if indices !== nothing
            all(
                v -> indices[first_value + v - 1] == (direction - 1) * pair_values + v,
                1:pair_values,
            ) || throw(
                ArgumentError("position source indices must select complete Cartesian components"),
            )
        end
        directions[channel] = direction
    end
    (
        Base.mightalias(dest, scratch) ||
        any(
            x -> Base.mightalias(dest, x) || Base.mightalias(scratch, x),
            (bins, factors, source.components...),
        ) ||
        (
            indices !== nothing &&
            (Base.mightalias(dest, indices) || Base.mightalias(scratch, indices))
        )
    ) && throw(ArgumentError("owned pack scratch/output aliases input"))
    return (pair_values = pair_values, nr = nr, channels = channels, directions = directions)
end

# Pack selected Cartesian position components directly from a packed operator bundle into scratch.
function _mixed_contiguous_position_pack!(
    dest::AbstractMatrix{ComplexF64},
    source::PackedCartesianOperator{1, 4, C},
    bins::Vector{Int},
    factors::Vector{ComplexF64},
    indices::Union{Nothing, Vector{Int}},
    scratch::AbstractMatrix{ComplexF64},
) where {C}
    meta = _validate_mixed_contiguous_position_pack(dest, source, bins, factors, indices, scratch)
    pair_values = meta.pair_values
    nr = meta.nr
    directions = meta.directions
    for channel in 1:(meta.channels)
        values = ((channel - 1) * pair_values + 1):(channel * pair_values)
        _pack_position_component!(
            view(dest, :, values),
            source.components[directions[channel]],
            pair_values,
            nr,
            bins,
            factors,
            view(scratch, values, :),
        )
    end
    return dest
end

# Allocate once, before the first pack; logical reservation was already taken
# out of the FFT cache budget. A short group uses the leading rows of the same
# scratch. No cache entry can alias this independent allocation.
function _mixed_pack_scratch!(provider::MixedFourierProvider, values::Int)
    bytes = provider.pack_scratch_reserved_bytes
    bytes > 0 || return nothing
    bins = prod(provider.grid.nkfft)
    max_values = div(bytes, sizeof(ComplexF64) * bins)
    0 <= values <= max_values || throw(DimensionMismatch("pack scratch reservation"))
    if provider.pack_scratch === nothing
        provider.pack_scratch = Matrix{ComplexF64}(undef, max_values, bins)
    end
    return @view provider.pack_scratch[1:values, :]
end

# Return true if a writable buffer aliases a Mixed-FFT source array or any underlying component of a packed/nonorthogonal source.
@inline function _mixed_aliases_source(buf, source)
    if source isa PackedCartesianOperator
        comps = source.components
        @inbounds for idx in eachindex(comps)
            Base.mightalias(buf, comps[idx]) && return true
        end
        return false
    elseif source isa NonorthogonalFourierSource
        m = source.model
        return Base.mightalias(buf, m.hamiltonian_r) ||
               Base.mightalias(buf, m.overlap_r) ||
               Base.mightalias(buf, m.position_r)
    end
    return Base.mightalias(buf, source)
end

# Compute a zero-allocation phase_point tuple after validating grid origin, directions, mesh positivity, and offset finiteness.
@inline function _mixed_compute_phase_point(
    grid::MixedFourierGrid,
    block::NTuple{3, Int},
    delta::NTuple{3, Float64},
)
    origin = grid.origin
    directions = grid.directions
    Base.require_one_based_indexing(origin)
    Base.require_one_based_indexing(directions)
    length(origin) == 3 ||
        throw(DimensionMismatch("Mixed-FFT grid.origin must have length 3; got $(length(origin))."))
    size(directions) == (3, 3) || throw(
        DimensionMismatch(
            "Mixed-FFT grid.directions must have size (3, 3); got $(size(directions)).",
        ),
    )
    m1, m2, m3 = grid.mesh
    (m1 > 0 && m2 > 0 && m3 > 0) ||
        throw(ArgumentError("Mixed-FFT grid.mesh entries must be positive."))
    @inbounds begin
        o1 = origin[1]
        o2 = origin[2]
        o3 = origin[3]
        d11 = directions[1, 1]
        d21 = directions[2, 1]
        d31 = directions[3, 1]
        d12 = directions[1, 2]
        d22 = directions[2, 2]
        d32 = directions[3, 2]
        d13 = directions[1, 3]
        d23 = directions[2, 3]
        d33 = directions[3, 3]
    end
    δ1, δ2, δ3 = delta
    (
        isfinite(o1) &&
        isfinite(o2) &&
        isfinite(o3) &&
        isfinite(d11) &&
        isfinite(d21) &&
        isfinite(d31) &&
        isfinite(d12) &&
        isfinite(d22) &&
        isfinite(d32) &&
        isfinite(d13) &&
        isfinite(d23) &&
        isfinite(d33) &&
        isfinite(δ1) &&
        isfinite(δ2) &&
        isfinite(δ3)
    ) || throw(ArgumentError("Mixed-FFT grid origin, directions, and offset delta must be finite."))
    b1 = Float64(block[1]) / Float64(m1)
    b2 = Float64(block[2]) / Float64(m2)
    b3 = Float64(block[3]) / Float64(m3)
    p1 = (o1 + ((d11 * b1 + d12 * b2) + d13 * b3)) + δ1
    p2 = (o2 + ((d21 * b1 + d22 * b2) + d23 * b3)) + δ2
    p3 = (o3 + ((d31 * b1 + d32 * b2) + d33 * b3)) + δ3
    (isfinite(p1) && isfinite(p2) && isfinite(p3)) ||
        throw(ArgumentError("Mixed-FFT computed phase_point must be finite."))
    return (p1, p2, p3)
end

# Validate Mixed-FFT provider metadata via a function barrier onto the concrete model type without mutating any state.
function _mixed_validate_provider_and_metadata(
    provider::MixedFourierProvider,
    source,
    delta::NTuple{3, Float64},
)
    return _mixed_validate_provider_and_metadata(provider, provider.model, source, delta)
end

# Concrete-typed zero-allocation Mixed-FFT provider/metadata preflight fusing bounds, finiteness, degeneracy, exact frozen geometry equality, and auxiliary digest checks into one O(nr) pass.
function _mixed_validate_provider_and_metadata(
    provider::MixedFourierProvider,
    model::M,
    source,
    delta::NTuple{3, Float64},
) where {M <: AbstractResponseModel}
    provider.model === model || error("Mixed Fourier provider/model mismatch.")
    grid = provider.grid
    bins = provider.pack_bins
    factors = provider.pack_factors
    staging = provider.pack_factors_staging
    rv = model.r_vectors
    frv = provider.frozen_r_vectors
    fbins = provider.frozen_pack_bins
    pdegs = provider.pack_degeneracies
    Base.require_one_based_indexing(bins)
    Base.require_one_based_indexing(factors)
    Base.require_one_based_indexing(staging)
    Base.require_one_based_indexing(rv)
    Base.require_one_based_indexing(frv)
    Base.require_one_based_indexing(fbins)
    Base.require_one_based_indexing(pdegs)
    nr = model.num_r_vectors
    nr >= 0 || throw(DimensionMismatch("num_r_vectors must be non-negative; got $(nr)"))
    (
        size(rv, 1) == 3 &&
        size(rv, 2) >= nr &&
        length(factors) >= nr &&
        length(staging) >= nr &&
        length(bins) >= nr
    ) || throw(DimensionMismatch("Mixed-FFT provider R metadata incompatible with nr=$(nr)"))
    is_nonorth = model isa NonorthogonalLocalizedModel
    (
        Base.mightalias(factors, staging) ||
        Base.mightalias(bins, factors) ||
        Base.mightalias(bins, staging) ||
        Base.mightalias(factors, rv) ||
        Base.mightalias(staging, rv) ||
        Base.mightalias(factors, frv) ||
        Base.mightalias(staging, frv) ||
        Base.mightalias(factors, fbins) ||
        Base.mightalias(staging, fbins) ||
        Base.mightalias(factors, pdegs) ||
        Base.mightalias(staging, pdegs) ||
        Base.mightalias(bins, fbins) ||
        Base.mightalias(rv, frv) ||
        Base.mightalias(factors, grid.origin) ||
        Base.mightalias(staging, grid.origin) ||
        Base.mightalias(factors, grid.directions) ||
        Base.mightalias(staging, grid.directions) ||
        Base.mightalias(factors, grid.r_grid) ||
        Base.mightalias(staging, grid.r_grid) ||
        Base.mightalias(factors, provider.base_kpoint) ||
        Base.mightalias(staging, provider.base_kpoint) ||
        Base.mightalias(pdegs, grid.origin) ||
        Base.mightalias(pdegs, grid.directions) ||
        Base.mightalias(pdegs, grid.r_grid) ||
        Base.mightalias(pdegs, provider.base_kpoint) ||
        Base.mightalias(pdegs, bins) ||
        Base.mightalias(pdegs, rv) ||
        Base.mightalias(pdegs, frv) ||
        Base.mightalias(pdegs, fbins) ||
        _mixed_aliases_source(factors, source) ||
        _mixed_aliases_source(staging, source) ||
        _mixed_aliases_source(bins, source) ||
        _mixed_aliases_source(frv, source) ||
        _mixed_aliases_source(fbins, source) ||
        _mixed_aliases_source(pdegs, source) ||
        (
            !is_nonorth && (
                Base.mightalias(factors, model.r_degeneracies) ||
                Base.mightalias(staging, model.r_degeneracies) ||
                Base.mightalias(pdegs, model.r_degeneracies)
            )
        )
    ) && throw(
        ArgumentError(
            "Mixed-FFT phase factor buffers must not alias each other, bins, metadata, or source arrays.",
        ),
    )
    if !is_nonorth
        degs_pre = model.r_degeneracies
        Base.require_one_based_indexing(degs_pre)
        length(degs_pre) >= nr || throw(
            DimensionMismatch(
                "Mixed-FFT r_degeneracies length $(length(degs_pre)) < num_r_vectors=$(nr).",
            ),
        )
    end
    phase_point = _mixed_compute_phase_point(grid, provider.block, delta)
    fo = provider.frozen_grid_origin
    fd = provider.frozen_grid_directions
    o = grid.origin
    d = grid.directions
    @inbounds grid_affine_ok = (
        isequal(o[1], fo[1]) &&
        isequal(o[2], fo[2]) &&
        isequal(o[3], fo[3]) &&
        isequal(d[1, 1], fd[1]) &&
        isequal(d[2, 1], fd[2]) &&
        isequal(d[3, 1], fd[3]) &&
        isequal(d[1, 2], fd[4]) &&
        isequal(d[2, 2], fd[5]) &&
        isequal(d[3, 2], fd[6]) &&
        isequal(d[1, 3], fd[7]) &&
        isequal(d[2, 3], fd[8]) &&
        isequal(d[3, 3], fd[9])
    )
    grid_affine_ok || throw(
        ArgumentError(
            "Mixed-FFT grid.origin or grid.directions mutated after enable_mixed_fourier!; rebuild MixedFourierGrid and re-enable Mixed-FFT.",
        ),
    )
    nbins = prod(grid.nkfft)
    hb = _MIXED_GEOM_DIGEST_SEED
    hb = _mixed_mix_u64(hb, UInt64(nr))
    hb = _mixed_mix_u64(hb, UInt64(3))
    hb = _mixed_mix_u64(hb, UInt64(size(rv, 2)))
    h1 = _MIXED_GEOM_R1_SEED
    h2 = _MIXED_GEOM_R2_SEED
    h3 = _MIXED_GEOM_R3_SEED
    geom_shape_ok =
        (size(frv, 1) == 3 && size(frv, 2) == size(rv, 2) && length(fbins) == length(bins))
    geom_exact_match = geom_shape_ok
    has_bad_bin = false
    bad_bin = 0
    if is_nonorth
        @inbounds for r_index in 1:nr
            r1 = rv[1, r_index]
            r2 = rv[2, r_index]
            r3 = rv[3, r_index]
            (isfinite(r1) && isfinite(r2) && isfinite(r3)) || throw(
                ArgumentError(
                    "Mixed-FFT r_vectors contains nonfinite entry at r_index=$(r_index).",
                ),
            )
            bin = bins[r_index]
            if !has_bad_bin && !(1 <= bin <= nbins)
                has_bad_bin = true
                bad_bin = bin
            end
            if geom_exact_match
                geom_exact_match =
                    (bin == fbins[r_index]) & (r1 == frv[1, r_index]) & (r2 == frv[2, r_index]) &
                    (r3 == frv[3, r_index])
            end
            hb = _mixed_mix_u64(hb, reinterpret(UInt64, Int64(bin)))
            h1 = _mixed_mix_u64(h1, _mixed_coord_bits(r1))
            h2 = _mixed_mix_u64(h2, _mixed_coord_bits(r2))
            h3 = _mixed_mix_u64(h3, _mixed_coord_bits(r3))
        end
        has_bad_bin && throw(BoundsError(1:nbins, bad_bin))
        geom_h = _mixed_finalize_geom_lanes(hb, h1, h2, h3)
        meta_digest = geom_h
    else
        degs = model.r_degeneracies
        deg_h = _mixed_mix_u64(_MIXED_DEG_DIGEST_SEED, UInt64(nr))
        @inbounds for r_index in 1:nr
            r1 = rv[1, r_index]
            r2 = rv[2, r_index]
            r3 = rv[3, r_index]
            (isfinite(r1) && isfinite(r2) && isfinite(r3)) || throw(
                ArgumentError(
                    "Mixed-FFT r_vectors contains nonfinite entry at r_index=$(r_index).",
                ),
            )
            deg = degs[r_index]
            (isfinite(deg) && deg > 0) || throw(
                ArgumentError(
                    "Mixed-FFT r_degeneracies[$(r_index)] must be finite and positive; got $(deg).",
                ),
            )
            bin = bins[r_index]
            if !has_bad_bin && !(1 <= bin <= nbins)
                has_bad_bin = true
                bad_bin = bin
            end
            if geom_exact_match
                geom_exact_match =
                    (bin == fbins[r_index]) & (r1 == frv[1, r_index]) & (r2 == frv[2, r_index]) &
                    (r3 == frv[3, r_index])
            end
            hb = _mixed_mix_u64(hb, reinterpret(UInt64, Int64(bin)))
            h1 = _mixed_mix_u64(h1, _mixed_coord_bits(r1))
            h2 = _mixed_mix_u64(h2, _mixed_coord_bits(r2))
            h3 = _mixed_mix_u64(h3, _mixed_coord_bits(r3))
            deg_h = _mixed_mix_u64(deg_h, _mixed_coord_bits(deg))
        end
        has_bad_bin && throw(BoundsError(1:nbins, bad_bin))
        geom_h = _mixed_finalize_geom_lanes(hb, h1, h2, h3)
        meta_digest = _mixed_mix_u64(geom_h, deg_h)
    end
    (geom_exact_match && geom_h == provider.geometry_metadata_digest) || throw(
        ArgumentError(
            "Mixed-FFT model.r_vectors or pack_bins mutated after enable_mixed_fourier!; rebuild MixedFourierGrid and re-enable Mixed-FFT.",
        ),
    )
    return nr, phase_point, meta_digest
end

# Forward 6-argument Mixed-FFT repack calls through a concrete-model function barrier before packing and executing the FFT.
function _mixed_pack_and_fft!(
    entry::MixedFourierCacheEntry,
    provider::MixedFourierProvider,
    source,
    plan::MatrixElementPlan,
    group::Symbol,
    delta::NTuple{3, Float64},
)
    return _mixed_pack_and_fft!(entry, provider, provider.model, source, plan, group, delta)
end

# Concrete-typed atomic repack-and-FFT entry: validate all inputs before clearing or repacking one cache entry, then commit phase/store state only after FFT succeeds.
function _mixed_pack_and_fft!(
    entry::MixedFourierCacheEntry,
    provider::MixedFourierProvider,
    model::M,
    source,
    plan::MatrixElementPlan,
    group::Symbol,
    delta::NTuple{3, Float64},
) where {M <: AbstractResponseModel}
    repack_t0 = time_ns()
    provider.model === model || error("Mixed Fourier provider/model mismatch.")
    grid = provider.grid
    buffer = entry.buffer
    Base.require_one_based_indexing(buffer)
    _mixed_entry_plan_valid(entry) || throw(
        ArgumentError(
            "Mixed-FFT cache entry requires a valid LocalComplexFFTPlan bound to entry.buffer.",
        ),
    )
    nr, phase_point, meta_digest =
        _mixed_validate_provider_and_metadata(provider, model, source, delta)
    entry_degs = entry.committed_degeneracies
    Base.require_one_based_indexing(entry_degs)
    (
        Base.mightalias(provider.pack_factors, buffer) ||
        Base.mightalias(provider.pack_factors_staging, buffer) ||
        Base.mightalias(provider.pack_bins, buffer) ||
        Base.mightalias(provider.frozen_r_vectors, buffer) ||
        Base.mightalias(provider.frozen_pack_bins, buffer) ||
        Base.mightalias(provider.pack_degeneracies, buffer) ||
        Base.mightalias(entry_degs, buffer) ||
        entry_degs === provider.pack_degeneracies ||
        Base.mightalias(entry_degs, provider.pack_degeneracies) ||
        Base.mightalias(entry_degs, provider.pack_factors) ||
        Base.mightalias(entry_degs, provider.pack_factors_staging) ||
        Base.mightalias(entry_degs, provider.pack_bins) ||
        Base.mightalias(entry_degs, provider.frozen_r_vectors) ||
        Base.mightalias(entry_degs, provider.frozen_pack_bins) ||
        Base.mightalias(entry_degs, grid.origin) ||
        Base.mightalias(entry_degs, grid.directions) ||
        Base.mightalias(entry_degs, grid.r_grid) ||
        Base.mightalias(entry_degs, provider.base_kpoint) ||
        Base.mightalias(entry_degs, model.r_vectors) ||
        Base.mightalias(buffer, grid.origin) ||
        Base.mightalias(buffer, grid.directions) ||
        Base.mightalias(buffer, grid.r_grid) ||
        Base.mightalias(buffer, provider.base_kpoint) ||
        (
            !(model isa NonorthogonalLocalizedModel) &&
            Base.mightalias(entry_degs, model.r_degeneracies)
        ) ||
        _mixed_aliases_source(buffer, source) ||
        _mixed_aliases_source(entry_degs, source)
    ) && throw(
        ArgumentError(
            "Mixed-FFT entry buffer must not alias phase factors, bins, metadata snapshots, or source arrays.",
        ),
    )
    flattened = reshape(buffer, prod(grid.nkfft), :)
    scratch = _mixed_pack_scratch!(provider, size(flattened, 2))
    if scratch !== nothing
        (
            Base.mightalias(scratch, buffer) ||
            Base.mightalias(scratch, provider.pack_factors) ||
            Base.mightalias(scratch, provider.pack_factors_staging) ||
            Base.mightalias(scratch, provider.pack_bins) ||
            Base.mightalias(scratch, provider.frozen_r_vectors) ||
            Base.mightalias(scratch, provider.frozen_pack_bins) ||
            Base.mightalias(scratch, provider.pack_degeneracies) ||
            Base.mightalias(scratch, entry_degs) ||
            Base.mightalias(scratch, grid.origin) ||
            Base.mightalias(scratch, grid.directions) ||
            Base.mightalias(scratch, grid.r_grid) ||
            Base.mightalias(scratch, provider.base_kpoint) ||
            _mixed_aliases_source(scratch, source)
        ) && throw(
            ArgumentError(
                "Mixed-FFT pack scratch must not alias entry buffer, phase factors, bins, metadata snapshots, or source arrays.",
            ),
        )
    end
    is_nonorth_source = source isa NonorthogonalFourierSource
    is_packed_position_fast =
        !is_nonorth_source &&
        scratch !== nothing &&
        group === :A &&
        source isa PackedCartesianOperator{1, 4}
    source_flat =
        (is_nonorth_source || is_packed_position_fast) ? nothing : _flat_source_r_matrix(source, nr)
    if source_flat !== nothing
        (
            Base.mightalias(source_flat, buffer) ||
            Base.mightalias(source_flat, provider.pack_factors) ||
            Base.mightalias(source_flat, provider.pack_factors_staging) ||
            Base.mightalias(source_flat, provider.pack_degeneracies) ||
            Base.mightalias(source_flat, entry_degs) ||
            (scratch !== nothing && Base.mightalias(source_flat, scratch))
        ) && throw(
            ArgumentError(
                "Mixed-FFT flattened source must not alias entry buffer, phase factors, metadata snapshots, or pack scratch.",
            ),
        )
    end
    cached_indices = is_nonorth_source ? nothing : get(provider.pack_indices, group, missing)
    source_indices = if is_nonorth_source
        nothing
    elseif cached_indices === missing
        _mixed_source_indices(source, plan, group, model.num_orbitals)
    else
        cached_indices
    end
    # Complete side-effect-free preflight before touching entry.buffer, provider.pack_indices, pack_key, or pack_factors.
    if is_nonorth_source
        _validate_mixed_pack_nonorthogonal(
            flattened,
            source,
            provider.pack_bins,
            provider.pack_factors,
            scratch,
        )
    elseif scratch === nothing
        _validate_mixed_pack_cached(
            flattened,
            source_flat,
            provider.pack_bins,
            provider.pack_factors,
            source_indices,
        )
    elseif is_packed_position_fast
        _validate_mixed_contiguous_position_pack(
            flattened,
            source,
            provider.pack_bins,
            provider.pack_factors,
            source_indices,
            scratch,
        )
    else
        _validate_mixed_contiguous_zero_pack(
            flattened,
            source_flat,
            provider.pack_bins,
            provider.pack_factors,
            source_indices,
            scratch,
        )
    end
    pack_t0 = time_ns()
    key = (provider.block, delta)
    need_phase = (
        provider.pack_key != key ||
        provider.pack_metadata_digest != meta_digest ||
        !_mixed_degeneracies_match(model, provider.pack_degeneracies, nr)
    )
    phase_dt = 0.0
    active_factors = provider.pack_factors
    if need_phase
        phase_t0 = time_ns()
        staging = provider.pack_factors_staging
        rv = model.r_vectors
        p1, p2, p3 = phase_point
        @inbounds for r_index in 1:nr
            r1 = rv[1, r_index]
            r2 = rv[2, r_index]
            r3 = rv[3, r_index]
            deg = _mixed_r_degeneracy(model, r_index)
            val = cis(2pi * (r1 * p1 + r2 * p2 + r3 * p3)) / deg
            isfinite(val) || throw(
                ArgumentError("Mixed-FFT phase factor became nonfinite at r_index=$(r_index)."),
            )
            staging[r_index] = val
        end
        phase_dt = (time_ns() - phase_t0) * 1e-9
        active_factors = staging
    end
    try
        scratch === nothing && fill!(buffer, COMPLEX_ZERO)
        if is_nonorth_source
            _mixed_pack_nonorthogonal!(
                flattened,
                source,
                provider.pack_bins,
                active_factors,
                scratch,
            )
        elseif scratch === nothing
            _mixed_pack_cached!(
                flattened,
                source_flat,
                provider.pack_bins,
                active_factors,
                source_indices,
            )
        elseif group === :A && source isa PackedCartesianOperator{1, 4}
            _mixed_contiguous_position_pack!(
                flattened,
                source,
                provider.pack_bins,
                active_factors,
                source_indices,
                scratch,
            )
        else
            _mixed_contiguous_zero_pack!(
                flattened,
                source_flat,
                provider.pack_bins,
                active_factors,
                source_indices,
                scratch,
            )
        end
        pack_dt = (time_ns() - pack_t0) * 1e-9
        repack_dt = (time_ns() - repack_t0) * 1e-9
        fft_t0 = time_ns()
        FFTBuffers.execute_fft!(entry.plan)
        fft_dt = (time_ns() - fft_t0) * 1e-9
        # Commit staged phase factors, key, exact degeneracy snapshots, metadata digest, cached indices, counters, and entry block ONLY after FFT succeeds.
        if need_phase
            copyto!(provider.pack_factors, 1, provider.pack_factors_staging, 1, nr)
            _mixed_copy_degeneracies!(provider.pack_degeneracies, model, nr)
            provider.pack_key = key
            provider.pack_metadata_digest = meta_digest
            provider.store.phase_builds += 1
            provider.store.phase_entries += nr
            provider.store.phase_seconds += phase_dt
        end
        if !is_nonorth_source && cached_indices === missing
            provider.pack_indices[group] = source_indices
        end
        provider.store.pack_seconds += pack_dt
        provider.store.repack_seconds += repack_dt
        provider.store.fft_seconds += fft_dt
        provider.store.fft_calls += 1
        _mixed_copy_degeneracies!(entry.committed_degeneracies, model, nr)
        entry.block = provider.block
        entry.metadata_digest = meta_digest
    catch
        entry.block = (-2, -2, -2)
        entry.metadata_digest = UInt64(0)
        fill!(entry.committed_degeneracies, 0)
        rethrow()
    end
    return entry
end

# Dispatch a runtime group symbol to the typed Mixed-FFT extraction path; return false when that provider/group is unavailable.
function _mixed_copy!(
    destination,
    workspace::MatrixElementWorkspace,
    model::AbstractResponseModel,
    group::Symbol,
    kpoint::AbstractVector{<:Real},
)
    return _mixed_copy!(destination, workspace, model, Val(group), kpoint)
end

# Dispatch a runtime group symbol to the typed Mixed-FFT extraction path; return false when that provider/group is unavailable.
#
# Copy one compile-time Mixed-Fourier group into its caller-owned destination.
function _mixed_copy!(
    destination,
    workspace::MatrixElementWorkspace,
    model::M,
    ::Val{G},
    kpoint::AbstractVector{<:Real},
) where {G, M <: AbstractResponseModel}
    group = G
    provider = _mixed_provider(workspace)
    provider === nothing && return false
    provider.model === model || error("Mixed Fourier provider/model mismatch.")
    group in provider.layout.groups || return false
    delta = _mixed_delta_key(provider, kpoint)
    source = _mixed_source(workspace, model, group)
    source === nothing && return false
    Base.require_one_based_indexing(destination)
    pack_scratch = provider.pack_scratch
    (
        Base.mightalias(destination, provider.pack_factors) ||
        Base.mightalias(destination, provider.pack_factors_staging) ||
        Base.mightalias(destination, provider.pack_bins) ||
        Base.mightalias(destination, provider.frozen_r_vectors) ||
        Base.mightalias(destination, provider.frozen_pack_bins) ||
        Base.mightalias(destination, provider.pack_degeneracies) ||
        Base.mightalias(destination, provider.grid.origin) ||
        Base.mightalias(destination, provider.grid.directions) ||
        Base.mightalias(destination, provider.grid.r_grid) ||
        Base.mightalias(destination, provider.base_kpoint) ||
        Base.mightalias(destination, model.r_vectors) ||
        (
            !(model isa NonorthogonalLocalizedModel) &&
            Base.mightalias(destination, model.r_degeneracies)
        ) ||
        (pack_scratch !== nothing && Base.mightalias(destination, pack_scratch)) ||
        _mixed_aliases_source(destination, source)
    ) && throw(
        ArgumentError(
            "Mixed Fourier destination must not alias provider phase factors, bins, scratch, metadata, or source arrays.",
        ),
    )
    nr, _, meta_digest = _mixed_validate_provider_and_metadata(provider, model, source, delta)
    key = (group, delta, provider.block)
    entry = get(provider.store.entries, key, nothing)
    newly_inserted = false
    recycled_key = nothing
    recycled_block = (-1, -1, -1)
    recycled_digest = UInt64(0)
    cache_valid = false
    if entry === nothing
        entry, recycled_key, recycled_block, recycled_digest =
            _mixed_allocate_entry_with_rollback!(provider, group, delta, workspace.plan)
        entry === nothing && return false
        newly_inserted = true
    else
        (
            Base.mightalias(destination, entry.buffer) ||
            Base.mightalias(destination, entry.committed_degeneracies)
        ) && throw(
            ArgumentError("Mixed Fourier destination must not alias cached FFT entry buffer."),
        )
        cache_valid =
            entry.block == provider.block &&
            entry.metadata_digest == meta_digest &&
            _mixed_degeneracies_match(model, entry.committed_degeneracies, nr)
        if cache_valid
            provider.store.cache_hits += 1
        end
    end
    if !cache_valid
        try
            (
                Base.mightalias(destination, entry.buffer) ||
                Base.mightalias(destination, entry.committed_degeneracies)
            ) && throw(
                ArgumentError("Mixed Fourier destination must not alias cached FFT entry buffer."),
            )
            _mixed_pack_and_fft!(entry, provider, model, source, workspace.plan, group, delta)
        catch
            buffer_clobbered = (entry.block == (-2, -2, -2))
            if buffer_clobbered
                entry.block = (-1, -1, -1)
            end
            if newly_inserted && get(provider.store.entries, key, nothing) === entry
                delete!(provider.store.entries, key)
                if recycled_key !== nothing && !buffer_clobbered
                    entry.block = recycled_block
                    entry.metadata_digest = recycled_digest
                    provider.store.entries[recycled_key] = entry
                    provider.store.evictions = max(0, provider.store.evictions - 1)
                else
                    provider.store.allocated_bytes =
                        max(0, provider.store.allocated_bytes - entry.bytes)
                end
            end
            rethrow()
        end
    end
    if newly_inserted
        push!(provider.store.seen_offsets, delta)
    end
    provider.store.access_clock += 1
    entry.last_used = provider.store.access_clock
    extract_t0 = time_ns()
    m1, m2, m3 = provider.fft_index
    if group in (:H, :S)
        ndims(destination) == 2 || error("Mixed Fourier H destination must be a matrix.")
        @views destination .= entry.buffer[m1 + 1, m2 + 1, m3 + 1, :, :, 1]
    elseif ndims(destination) == 3
        size(destination, 3) == _mixed_group_channel_count(workspace.plan, group) || error(
            "Mixed Fourier destination channels $(size(destination, 3)) do not match planned $(_mixed_group_channel_count(workspace.plan, group)).",
        )
        @views destination .= entry.buffer[m1 + 1, m2 + 1, m3 + 1, :, :, :]
    elseif ndims(destination) == 4 && group in (:nao_ddH, :nao_ddS, :nao_dr)
        size(destination)[3:4] == (3, 3) ||
            error("localized Fourier jets require complete Cartesian pairs")
        @views reshape(destination, size(destination, 1), size(destination, 2), 9) .=
            entry.buffer[m1 + 1, m2 + 1, m3 + 1, :, :, :]
    elseif ndims(destination) == 4
        kind = _mixed_group_kind(group)
        kind in (
            HAMILTONIAN_SECOND_DERIVATIVES,
            INTERNAL_CONNECTION_DERIVATIVES,
            SPIN_TIMES_POSITION,
            SPIN_TIMES_HAMILTONIAN_POSITION,
        ) || error("Mixed Fourier group $(group) does not have pair-valued channels.")
        second_limit =
            kind in (SPIN_TIMES_POSITION, SPIN_TIMES_HAMILTONIAN_POSITION) ? 3 :
            workspace.plan.spatial_dimension
        size(destination, 3) == workspace.plan.spatial_dimension || error(
            "Mixed Fourier pair destination first-direction size $(size(destination, 3)) does not match spatial dimension $(workspace.plan.spatial_dimension).",
        )
        size(destination, 4) == second_limit || error(
            "Mixed Fourier pair destination second-direction size $(size(destination, 4)) does not match planned $(second_limit).",
        )
        fill!(destination, COMPLEX_ZERO)
        @views source_view = entry.buffer[m1 + 1, m2 + 1, m3 + 1, :, :, :]
        if kind == HAMILTONIAN_SECOND_DERIVATIVES
            for channel in axes(source_view, 3)
                first_direction, second_direction =
                    _hessian_pair_for_channel(workspace.plan, channel)
                if _pair_required(workspace.plan, kind, first_direction, second_direction)
                    @views destination[:, :, first_direction, second_direction] .=
                        source_view[:, :, channel]
                end
                if first_direction != second_direction &&
                   _pair_required(workspace.plan, kind, second_direction, first_direction)
                    @views destination[:, :, second_direction, first_direction] .=
                        source_view[:, :, channel]
                end
            end
        else
            for channel in axes(source_view, 3)
                first_direction, second_direction = _pair_for_channel(workspace.plan, kind, channel)
                @views destination[:, :, first_direction, second_direction] .=
                    source_view[:, :, channel]
            end
        end
    else
        error("Mixed Fourier directional destination rank $(ndims(destination)) must be 3 or 4.")
    end
    provider.store.extract_seconds += (time_ns() - extract_t0) * 1e-9
    return true
end

"""
Return a snapshot of provider mesh factors, cache memory, phase timings, FFT calls and hits, or `nothing` when no mixed provider is installed.
"""
function mixed_fourier_stats(workspace::MatrixElementWorkspace)
    provider = _mixed_provider(workspace)
    provider === nothing && return nothing
    store = provider.store
    return (
        # Keep allocated_bytes as the historical logical peak-buffer metric.
        # Neither current nor peak buffer bytes is an OS RSS measurement.
        allocated_bytes = store.peak_allocated_bytes,
        current_allocated_bytes = store.allocated_bytes,
        peak_allocated_bytes = store.peak_allocated_bytes,
        memory_limit_bytes = provider.total_memory_limit_bytes,
        fft_cache_memory_limit_bytes = store.memory_limit_bytes,
        pack_scratch_reserved_bytes = provider.pack_scratch_reserved_bytes,
        pack_scratch_allocated_bytes = provider.pack_scratch === nothing ? 0 :
                                       provider.pack_scratch_reserved_bytes,
        total_current_buffer_bytes = WorkspacePlanning.checked_sum_bytes((
            store.allocated_bytes,
            provider.pack_scratch === nothing ? 0 : provider.pack_scratch_reserved_bytes,
        )),
        packing_layout = provider.pack_scratch_reserved_bytes == 0 ? :original :
                         :value_major_scratch,
        buffer_allocations = store.buffer_allocations,
        plan_builds = store.plan_builds,
        buffer_allocation_seconds = store.buffer_allocation_seconds,
        plan_build_seconds = store.plan_build_seconds,
        repack_seconds = store.repack_seconds,
        fft_calls = store.fft_calls,
        cache_hits = store.cache_hits,
        evictions = store.evictions,
        pack_calls = store.fft_calls,
        phase_builds = store.phase_builds,
        phase_entries = store.phase_entries,
        phase_seconds = store.phase_seconds,
        pack_seconds = store.pack_seconds,
        fft_seconds = store.fft_seconds,
        extract_seconds = store.extract_seconds,
        channel_count = provider.layout.channel_count,
        groups = copy(provider.layout.groups),
        cache_entries = length(store.entries),
        offset_count = length(store.seen_offsets),
    )
end

"""
Enumerate the rank-owned logical mesh indices using deterministic Mixed-FFT block ownership.

Rank is zero-based; the returned indices preserve the mesh traversal used by the runtime.
When `block_weights` is `nothing`, blocks are assigned round-robin; when provided, blocks
are partitioned deterministically by `WorkspacePlanning.weighted_block_owners`.
"""
function mixed_fourier_local_k_indices(
    grid::MixedFourierGrid,
    rank::Int,
    size::Int;
    block_weights::Union{Nothing, AbstractVector{<:Integer}} = nothing,
)
    size > 0 && 0 <= rank < size || throw(ArgumentError("MIXED_FOURIER_LOCAL_K_OWNER"))
    owners = if block_weights === nothing
        nothing
    else
        blocks = Base.checked_mul(Base.checked_mul(grid.nkdiv[1], grid.nkdiv[2]), grid.nkdiv[3])
        Base.require_one_based_indexing(block_weights)
        length(block_weights) == blocks || throw(
            DimensionMismatch(
                "block_weights length $(length(block_weights)) must equal block count $(blocks)",
            ),
        )
        WorkspacePlanning.weighted_block_owners(block_weights, size)
    end
    indices = Int[]
    block_linear = 0
    n1, n2, _ = grid.mesh
    for l3 in 0:(grid.nkdiv[3] - 1), l2 in 0:(grid.nkdiv[2] - 1), l1 in 0:(grid.nkdiv[1] - 1)
        block_linear += 1
        owner = owners === nothing ? mod(block_linear - 1, size) : owners[block_linear]
        owner == rank || continue
        for m3 in 0:(grid.nkfft[3] - 1), m2 in 0:(grid.nkfft[2] - 1), m1 in 0:(grid.nkfft[1] - 1)
            i1 = l1 + grid.nkdiv[1] * m1
            i2 = l2 + grid.nkdiv[2] * m2
            i3 = l3 + grid.nkdiv[3] * m3
            push!(indices, 1 + i1 + n1 * (i2 + n2 * i3))
        end
    end
    return indices
end

# Runtime enables this only after constructing whole-block, non-revisiting ownership.
function _reuse_completed_mixed_blocks!(workspace::MatrixElementWorkspace)
    provider = _mixed_provider(workspace)
    provider === nothing && error("Completed-block reuse requires a mixed Fourier provider")
    provider.reuse_completed_blocks = true
    return nothing
end
