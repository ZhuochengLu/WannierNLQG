"""Release only the caller-provided worker set, in its original order.

Repeated calls and unprepared workers retain MatrixElements no-op semantics.
Timing cleanup is explicit; model storage, once-only guards and failure policy
remain owned by each response driver. No global provider scan is performed.
"""
function release_mixed_worker_buffers!(workspaces; timing::Bool = false)
    for workspace in workspaces
        disable_mixed_fourier!(workspace)
        timing && disable_fourier_timing!(workspace)
    end
    return nothing
end

"""Ordered whole-block access shared by response schedulers.

This describes evaluation ownership only. Response lanes and reductions remain
in their drivers. The existing MatrixElements enumerator defines point order.
"""
struct MixedBlockAccess
    indices::Vector{Int}
    block_count::Int
    points_per_block::Int
    rank::Int
    ranks::Int
end

"""Assign nonnegative integer block weights deterministically to zero-based ranks."""
weighted_block_owners(block_weights::AbstractVector{<:Integer}, ranks::Integer) =
    WorkspacePlanning.weighted_block_owners(block_weights, ranks)

# Count active evaluation k-points per Mixed-FFT nkdiv block in canonical (l1, l2, l3) order.
function _mixed_grid_block_weights(
    grid::MixedFourierGrid,
    evaluation_kpoint_indices::AbstractVector{<:Integer},
)
    Base.require_one_based_indexing(evaluation_kpoint_indices)
    all(>(0), grid.mesh) && all(>(0), grid.nkdiv) && all(>(0), grid.nkfft) ||
        throw(ArgumentError("MIXED_BLOCK_WEIGHTS_FACTORS"))
    all(Base.checked_mul(grid.nkdiv[i], grid.nkfft[i]) == grid.mesh[i] for i in 1:3) ||
        throw(DimensionMismatch("MIXED_BLOCK_WEIGHTS_MESH"))
    n1, n2, n3 = grid.mesh
    total = Base.checked_mul(Base.checked_mul(n1, n2), n3)
    d1, d2, d3 = grid.nkdiv
    blocks = Base.checked_mul(Base.checked_mul(d1, d2), d3)
    weights = zeros(Int, blocks)
    for k_raw in evaluation_kpoint_indices
        !(k_raw isa Bool) || throw(ArgumentError("MIXED_BLOCK_WEIGHTS_INDEX"))
        k_idx = Int(k_raw)
        1 <= k_idx <= total || throw(BoundsError(1:total, k_idx))
        z = k_idx - 1
        i1 = rem(z, n1)
        t = div(z, n1)
        i2 = rem(t, n2)
        i3 = div(t, n2)
        l1 = mod(i1, d1)
        l2 = mod(i2, d2)
        l3 = mod(i3, d3)
        block_linear = 1 + l1 + d1 * (l2 + d2 * l3)
        weights[block_linear] = Base.checked_add(weights[block_linear], 1)
    end
    return weights
end

# Validate mesh factorization and assign a deterministic mixed-grid block layout to this rank.
function mixed_block_access(
    grid,
    rank::Int,
    ranks::Int;
    block_weights::Union{Nothing, AbstractVector{<:Integer}} = nothing,
)
    ranks > 0 && 0 <= rank < ranks || throw(ArgumentError("MIXED_BLOCK_ACCESS_OWNER"))
    all(>(0), grid.mesh) && all(>(0), grid.nkdiv) && all(>(0), grid.nkfft) ||
        throw(ArgumentError("MIXED_BLOCK_ACCESS_FACTORS"))
    all(Base.checked_mul(grid.nkdiv[i], grid.nkfft[i]) == grid.mesh[i] for i in 1:3) ||
        throw(DimensionMismatch("MIXED_BLOCK_ACCESS_MESH"))
    blocks = Base.checked_mul(Base.checked_mul(grid.nkdiv[1], grid.nkdiv[2]), grid.nkdiv[3])
    perblock = Base.checked_mul(Base.checked_mul(grid.nkfft[1], grid.nkfft[2]), grid.nkfft[3])
    Base.checked_mul(blocks, perblock)
    expected_blocks = if block_weights === nothing
        length(rank:ranks:(blocks - 1))
    else
        Base.require_one_based_indexing(block_weights)
        length(block_weights) == blocks ||
            throw(DimensionMismatch("MIXED_BLOCK_ACCESS_WEIGHTS"))
        count(==(rank), weighted_block_owners(block_weights, ranks))
    end
    indices = mixed_fourier_local_k_indices(grid, rank, ranks; block_weights)
    length(indices) == Base.checked_mul(expected_blocks, perblock) ||
        error("MIXED_BLOCK_ACCESS_INCOMPLETE")
    return MixedBlockAccess(indices, blocks, perblock, rank, ranks)
end

"""Prepare each worker's existing channel-specific provider exactly once.

Workers must own distinct MatrixElementWorkspace objects. Channel selection,
q/shift cache keys, eviction, FFT plans and pack buffers stay in MatrixElements.
Completed-block reuse is enabled only when the caller proves non-revisiting
whole-block traversal. No universal derivative buffer is allocated here.
"""
function prepare_mixed_worker_buffers!(
    workspaces,
    model,
    grid;
    memory_limit_bytes::Int,
    completed_block_reuse::Bool = false,
)
    memory_limit_bytes > 0 || throw(ArgumentError("MIXED_WORKER_MEMORY_LIMIT"))
    # Validate the entire ownership set before mutating any workspace.
    for i in eachindex(workspaces), j in firstindex(workspaces):(i - 1)
        workspaces[i] === workspaces[j] && throw(ArgumentError("MIXED_WORKER_BUFFER_ALIAS"))
    end
    # This helper owns newly prepared providers only; never replace a caller's
    # existing provider or release one during another worker's setup failure.
    for workspace in workspaces
        !MatrixElements.has_mixed_fourier_provider(workspace) ||
            throw(ArgumentError("MIXED_WORKER_ALREADY_PREPARED"))
    end
    initialized = 0
    try
        for workspace in workspaces
            enable_mixed_fourier!(workspace, model, grid; memory_limit_bytes)
            initialized += 1
            completed_block_reuse && MatrixElements.reuse_completed_mixed_blocks!(workspace)
        end
    catch
        release_mixed_worker_buffers!(Iterators.take(workspaces, initialized))
        rethrow()
    end
    return nothing
end

"""Canonical integration lane of a physical point, independent of evaluation ownership."""
function response_point_lane(points::Int, lanes::Int, index::Int)
    points > 0 && 0 < lanes <= points && 1 <= index <= points ||
        throw(ArgumentError("RESPONSE_POINT_LANE_DOMAIN"))
    return fld(Base.checked_mul(index, lanes)-1, points)+1
end

"""Ordered response work units with explicit evaluation policy.

Canonical lanes reproduce the original per-rank traversal exactly. Whole blocks
change evaluation ownership only: the caller must route individual responses back
to canonical lanes before summation. No partial block sum is implied. This helper
allocates no channel, FFT or response buffer and does not select a physical policy.
"""
function response_access_units(
    points::Int,
    rank::Int,
    ranks::Int;
    grid = nothing,
    policy::Symbol = :canonical_lanes,
    block_weights::Union{Nothing, AbstractVector{<:Integer}} = nothing,
)
    points > 0 && ranks > 0 && 0 <= rank < ranks || throw(ArgumentError("RESPONSE_ACCESS_DOMAIN"))
    policy in (:canonical_lanes, :whole_blocks) || throw(ArgumentError("RESPONSE_ACCESS_POLICY"))
    lanes = _deterministic_integral_lane_count(points)
    Base.checked_mul(points, lanes)
    if grid !== nothing
        all(>(0), grid.mesh) && all(>(0), grid.nkdiv) && all(>(0), grid.nkfft) ||
            throw(ArgumentError("RESPONSE_ACCESS_FACTORS"))
        all(Base.checked_mul(grid.nkdiv[i], grid.nkfft[i]) == grid.mesh[i] for i in 1:3) ||
            throw(DimensionMismatch("RESPONSE_ACCESS_FACTORS"))
        Base.checked_mul(Base.checked_mul(grid.mesh[1], grid.mesh[2]), grid.mesh[3]) == points ||
            throw(DimensionMismatch("RESPONSE_ACCESS_MESH"))
    end
    if policy === :whole_blocks
        grid === nothing && throw(ArgumentError("RESPONSE_ACCESS_REQUIRES_MIXED"))
        return NTuple{3, Int}[
            (i, i, response_point_lane(points, lanes, i)) for
            i in mixed_block_access(grid, rank, ranks; block_weights).indices
        ]
    end
    return NTuple{3, Int}[
        (i, i, lane) for lane in _local_deterministic_integral_lanes(lanes, rank, ranks) for
        i in _deterministic_integral_lane_range(points, lanes, lane)
    ]
end

# Construct a response routing plan subject to point ownership, lane width and the configured memory limit.
function response_block_route_plan(
    ::Type{T},
    grid,
    points::Int,
    width::Int,
    rank::Int,
    ranks::Int,
    memory_limit_bytes::Int;
    block_weights::Union{Nothing, AbstractVector{<:Integer}} = nothing,
) where {T <: Union{Float64, ComplexF64}}
    points > 0 && width > 0 && ranks > 0 && 0 <= rank < ranks ||
        throw(ArgumentError("SPECTRAL_BLOCK_ROUTE_DOMAIN"))
    all(>(0), grid.mesh) && all(>(0), grid.nkdiv) && all(>(0), grid.nkfft) ||
        throw(ArgumentError("SPECTRAL_BLOCK_ROUTE_FACTORS"))
    lanes=_deterministic_integral_lane_count(points)
    owners = block_weights === nothing ? nothing : weighted_block_owners(block_weights, ranks)
    max_owned_blocks =
        owners === nothing ? 0 : maximum(count(==(r), owners) for r in 0:(ranks - 1); init = 0)
    sizes=try
        Base.checked_mul(points, lanes) # inverse original-lane lookup must not overflow
        meshpoints=Base.checked_mul(Base.checked_mul(grid.mesh[1], grid.mesh[2]), grid.mesh[3])
        meshpoints==points || throw(DimensionMismatch("SPECTRAL_BLOCK_ROUTE_MESH"))
        blocks=Base.checked_mul(Base.checked_mul(grid.nkdiv[1], grid.nkdiv[2]), grid.nkdiv[3])
        owners === nothing ||
            length(owners) == blocks ||
            throw(DimensionMismatch("SPECTRAL_BLOCK_ROUTE_WEIGHTS"))
        perblock=Base.checked_mul(Base.checked_mul(grid.nkfft[1], grid.nkfft[2]), grid.nkfft[3])
        Base.checked_mul(blocks, perblock)==points ||
            throw(DimensionMismatch("SPECTRAL_BLOCK_ROUTE_FACTORS"))
        rank_block_cap = owners === nothing ? cld(blocks, ranks) : max_owned_blocks
        maxsend=min(points, Base.checked_mul(rank_block_cap, perblock))
        maxrecv=min(points, Base.checked_mul(cld(lanes, ranks), cld(points, lanes)))
        max(Base.checked_mul(maxsend, width), Base.checked_mul(maxrecv, width)) <= typemax(Cint) ||
            return nothing
        values=Base.checked_mul(
            sizeof(T),
            Base.checked_mul(width, Base.checked_add(maxsend, maxrecv)),
        )
        # Include dense maps, enumerator and grouping copies, counts, written bits,
        # and conservative existing scheduler point-order storage, before allocating.
        indices=Base.checked_mul(
            8,
            Base.checked_add(
                Base.checked_mul(3, points),
                Base.checked_add(
                    Base.checked_mul(3, maxsend),
                    Base.checked_add(maxrecv, Base.checked_mul(8, ranks)),
                ),
            ),
        )
        overhead=Base.checked_add(Base.checked_mul(65, maxsend), 4096)
        bytes=Base.checked_add(values, Base.checked_add(indices, overhead))
        (bytes = bytes, maxsend = maxsend, maxrecv = maxrecv)
    catch err
        err isa OverflowError || rethrow()
        return nothing
    end
    sizes.bytes <= memory_limit_bytes || return nothing
    owner(i)=mod(response_point_lane(points, lanes, i)-1, ranks)
    orders=[mixed_block_access(grid, s, ranks; block_weights).indices for s in 0:(ranks - 1)]
    parts=[Int[] for _ in 1:ranks]
    for i in orders[rank + 1]
        push!(parts[owner(i) + 1], i)
    end
    sendpoints=reduce(vcat, parts; init = Int[])
    sendcounts=[Base.checked_mul(length(ids), width) for ids in parts]
    recvpoints=Int[];
    recvcounts=zeros(Int, ranks)
    for src in 1:ranks
        for i in orders[src]
            if owner(i)==rank
                push!(recvpoints, i)
                recvcounts[src]+=width
            end
        end
    end
    sendslots=zeros(Int, points);
    recvslots=zeros(Int, points)
    for (slot, i) in enumerate(sendpoints)
        1 <= i <= points && iszero(sendslots[i]) || error("SPECTRAL_ROUTE_SEND_PARTITION")
        sendslots[i]=slot
    end
    for (slot, i) in enumerate(recvpoints)
        1 <= i <= points && iszero(recvslots[i]) || error("SPECTRAL_ROUTE_RECEIVE_PARTITION")
        recvslots[i]=slot
    end
    local_lanes=_local_deterministic_integral_lanes(lanes, rank, ranks)
    expected=sum(
        length(_deterministic_integral_lane_range(points, lanes, l)) for l in local_lanes;
        init = 0,
    )
    length(recvpoints)==expected || error("SPECTRAL_ROUTE_RECEIVE_COUNT")
    for l in local_lanes, i in _deterministic_integral_lane_range(points, lanes, l)
        recvslots[i]>0 || error("SPECTRAL_ROUTE_RECEIVE_MISSING")
    end
    return (
        local_indices = orders[rank + 1],
        sendpoints = sendpoints,
        recvpoints = recvpoints,
        sendslots = sendslots,
        recvslots = recvslots,
        sendcounts = sendcounts,
        recvcounts = recvcounts,
        sendvalues = Vector{T}(undef, sum(sendcounts)),
        recvvalues = Vector{T}(undef, sum(recvcounts)),
        written = falses(length(sendpoints)),
        width = width,
        reserved_bytes = sizes.bytes,
        local_lanes = local_lanes,
    )
end

"""Store one complete point response without arithmetic or changing element order."""
function response_route_record!(route, index::Int, value::AbstractArray)
    1 <= index <= length(route.sendslots) || throw(BoundsError(route.sendslots, index))
    slot=route.sendslots[index]
    slot>0 && !route.written[slot] || error("RESPONSE_ROUTE_POINT_OWNERSHIP")
    eltype(value) === eltype(route.sendvalues) && length(value)==route.width ||
        throw(DimensionMismatch("RESPONSE_ROUTE_VALUE_LAYOUT"))
    Base.mightalias(value, route.sendvalues) && throw(ArgumentError("RESPONSE_ROUTE_ALIAS"))
    for (ordinal, i) in enumerate(eachindex(value))
        route.sendvalues[(slot - 1) * route.width + ordinal]=value[i]
    end
    route.written[slot]=true
    return nothing
end

"""Store one multiplicity-scaled point response into its canonical replay slot without summation."""
function response_route_record_scaled!(route, index::Int, weight::Float64, value::AbstractArray)
    1 <= index <= length(route.sendslots) || throw(BoundsError(route.sendslots, index))
    slot = route.sendslots[index]
    slot > 0 && !route.written[slot] || error("RESPONSE_ROUTE_POINT_OWNERSHIP")
    eltype(value) === eltype(route.sendvalues) && length(value) == route.width ||
        throw(DimensionMismatch("RESPONSE_ROUTE_VALUE_LAYOUT"))
    Base.mightalias(value, route.sendvalues) && throw(ArgumentError("RESPONSE_ROUTE_ALIAS"))
    base = (slot - 1) * route.width
    for (ordinal, i) in enumerate(eachindex(value))
        route.sendvalues[base + ordinal] = weight * value[i]
    end
    route.written[slot] = true
    return nothing
end

"""Exchange complete point values, then replay the original point order in each lane.

Response shape/weights/units remain with the caller. No block partial sums are used.
All ranks, including empty evaluation owners, enter the same collective checks.
"""
function response_route_finish!(route, buffers, points::Int, lanes::Int, comm)
    local_only = haskey(route, :local_only) && route.local_only
    target_eltype = local_only ? eltype(route.sendvalues) : eltype(route.recvvalues)
    valid=length(buffers)==lanes && all(route.written)
    valid &= all(eltype(b)===target_eltype && length(b)==route.width for b in buffers)
    valid &= all(
        !Base.mightalias(b, route.recvvalues) && !Base.mightalias(b, route.sendvalues) for
        b in buffers
    )
    valid &= all(
        !Base.mightalias(buffers[i], buffers[j]) for i in eachindex(buffers) for
        j in firstindex(buffers):(i - 1)
    )
    bundle_mpi_all_true(valid, comm) || throw(ArgumentError("RESPONSE_ROUTE_REPLAY_LAYOUT"))
    if local_only
        all(isfinite, route.sendvalues) || error("RESPONSE_ROUTE_NONFINITE")
        source = route.sendvalues
        slots = route.sendslots
    else
        bundle_mpi_exchange_responses!(
            route.sendvalues,
            route.sendcounts,
            route.recvvalues,
            route.recvcounts,
            comm,
        )
        bundle_mpi_all_true(all(isfinite, route.recvvalues), comm) ||
            error("RESPONSE_ROUTE_NONFINITE")
        source = route.recvvalues
        slots = route.recvslots
    end
    for lane in route.local_lanes
        target=buffers[lane]
        for index in _deterministic_integral_lane_range(points, lanes, lane)
            slot=slots[index]
            base=(slot - 1) * route.width
            for (ordinal, i) in enumerate(eachindex(target))
                target[i]+=source[base + ordinal]
            end
        end
    end
    return nothing
end

# Construct the regular sampling grid shared by integral and k-slice response drivers.
function _driver_sampling_grid(cfg::EffectiveTaskConfig, model, slice::Bool)
    return slice ?
           first(
        make_kslice_grid(
            collect(cfg.k_mesh),
            [1, 2],
            collect(cfg.kslice_origin),
            collect(cfg.kslice_vector_1),
            collect(cfg.kslice_vector_2),
        ),
    ) : _integral_k_grid(cfg, model)
end

# Construct the Mixed-FFT grid factory matching the active regular k-slice or BZ integral grid.
function _driver_mixed_grid_builder(cfg::EffectiveTaskConfig, model, slice::Bool)
    if slice
        origin = collect(cfg.kslice_origin)
        v1 = collect(cfg.kslice_vector_1)
        v2 = collect(cfg.kslice_vector_2)
        return (nd, nf) ->
            mixed_fourier_kslice_grid(model, cfg.k_mesh, origin, v1, v2; nkdiv = nd, nkfft = nf)
    end
    return (nd, nf) -> mixed_fourier_grid(model, cfg.k_mesh; nkdiv = nd, nkfft = nf)
end

# Return true only when the Fourier plan evaluates exclusively at the single central k-point (no companion/finite-q offsets).
function _driver_is_single_central_offset(cfg::EffectiveTaskConfig, fourier::FourierExecutionPlan)
    fourier.grid === nothing && return false
    cfg.photon_momentum_path === nothing || return false
    nonzero_photon_momentum(cfg.photon_momentum) && return false
    central = fourier_offset_string(((0, 0, 0), 0))
    return length(fourier.union_offset_signatures) == 1 &&
           only(fourier.union_offset_signatures) == central
end

# Authorize completed-block FFT buffer reuse strictly for single-central-offset, non-revisiting whole-block traversals.
function _mixed_completed_block_reuse_eligible(;
    cfg::EffectiveTaskConfig,
    fourier::FourierExecutionPlan,
    whole_block_order::Bool,
    has_revisit::Bool = false,
)
    return whole_block_order && !has_revisit && _driver_is_single_central_offset(cfg, fourier)
end

# Negotiate an MPI whole-block route plan and remaining FFT memory budget collectively across all ranks.
function _prepare_whole_block_route(
    ::Type{T},
    fourier::FourierExecutionPlan,
    workspace::MatrixElementWorkspace,
    model,
    points::Int,
    width::Int,
    rank::Int,
    ranks::Int,
    comm;
    eligible::Bool,
    max_route_bytes::Int = fourier.memory_limit_bytes,
    block_weights::Union{Nothing, AbstractVector{<:Integer}} = nothing,
) where {T <: Union{Float64, ComplexF64}}
    provider_limit = fourier.memory_limit_bytes
    route = nothing
    proposed =
        eligible && fourier.grid !== nothing && max_route_bytes > 0 ?
        response_block_route_plan(
            T,
            fourier.grid,
            points,
            width,
            rank,
            ranks,
            min(fourier.memory_limit_bytes, max_route_bytes);
            block_weights,
        ) : nothing
    feasible = proposed !== nothing
    if feasible
        remaining = fourier.memory_limit_bytes - proposed.reserved_bytes
        feasible =
            remaining > 0 &&
            MatrixElements.mixed_fourier_buffer_estimate(
                fourier.grid,
                workspace,
                model;
                memory_limit_bytes = remaining,
            ).estimated_bytes <= remaining
    end
    if bundle_mpi_all_true(feasible, comm)
        route = proposed
        provider_limit -= route.reserved_bytes
    end
    return (route = route, provider_limit = provider_limit)
end

# Build a non-revisiting whole-block work-unit schedule for independent k-slice rows.
function _whole_block_kslice_schedule(
    grid::MixedFourierGrid,
    rank::Int,
    ranks::Int;
    block_weights::Union{Nothing, AbstractVector{<:Integer}} = nothing,
)
    access = mixed_block_access(grid, rank, ranks; block_weights)
    perblock = access.points_per_block
    units = NTuple{3, Int}[
        (index, index, cld(pos, perblock)) for (pos, index) in enumerate(access.indices)
    ]
    point_order = Dict{Int, Int}(index => pos for (pos, index) in enumerate(access.indices))
    return (units = units, point_order = point_order)
end

# Build a non-revisiting whole-block work-unit schedule for sparse IBZ representatives using weighted_block_owners.
function _ibz_mixed_block_schedule(
    grid::MixedFourierGrid,
    representatives::AbstractVector{<:Integer},
    rank::Int,
    ranks::Int,
)
    Base.require_one_based_indexing(representatives)
    ranks > 0 && 0 <= rank < ranks || throw(ArgumentError("IBZ_BLOCK_SCHEDULE_OWNER"))
    weights = _mixed_grid_block_weights(grid, representatives)
    owners = weighted_block_owners(weights, ranks)
    n1, n2, n3 = grid.mesh
    total_points = Base.checked_mul(Base.checked_mul(n1, n2), n3)
    d1, d2, _ = grid.nkdiv
    nblocks = length(weights)
    by_block = [Tuple{Int, Int}[] for _ in 1:nblocks]
    seen = Set{Int}()
    for (eval_idx, rep_raw) in enumerate(representatives)
        k_idx = Int(rep_raw)
        1 <= k_idx <= total_points || throw(BoundsError(1:total_points, k_idx))
        k_idx in seen && throw(ArgumentError("IBZ_BLOCK_SCHEDULE_DUPLICATE_REPRESENTATIVE"))
        push!(seen, k_idx)
        z = k_idx - 1
        i1 = rem(z, n1)
        t = div(z, n1)
        i2 = rem(t, n2)
        i3 = div(t, n2)
        l1 = mod(i1, d1)
        l2 = mod(i2, d2)
        l3 = mod(i3, grid.nkdiv[3])
        b = 1 + l1 + d1 * (l2 + d2 * l3)
        owners[b] == rank && push!(by_block[b], (k_idx, eval_idx))
    end
    units = NTuple{3, Int}[]
    point_order = Dict{Int, Int}()
    pos = 0
    for b in 1:nblocks
        isempty(by_block[b]) && continue
        for (k_idx, eval_idx) in by_block[b]
            pos += 1
            push!(units, (k_idx, eval_idx, 1))
            point_order[k_idx] = pos
        end
    end
    return (units = units, point_order = point_order, block_weights = weights, owners = owners)
end

# Build a whole-block IBZ route plan decoupling weighted block evaluation from exact canonical-lane replay.
function _ibz_block_route_plan(
    ::Type{T},
    grid::MixedFourierGrid,
    representatives::AbstractVector{<:Integer},
    width::Int,
    rank::Int,
    ranks::Int,
    memory_limit_bytes::Int,
) where {T <: Union{Float64, ComplexF64}}
    Base.require_one_based_indexing(representatives)
    eval_points = length(representatives)
    eval_points > 0 && width > 0 && ranks > 0 && 0 <= rank < ranks ||
        throw(ArgumentError("IBZ_BLOCK_ROUTE_DOMAIN"))
    all(>(0), grid.mesh) && all(>(0), grid.nkdiv) && all(>(0), grid.nkfft) ||
        throw(ArgumentError("IBZ_BLOCK_ROUTE_FACTORS"))
    all(Base.checked_mul(grid.nkdiv[i], grid.nkfft[i]) == grid.mesh[i] for i in 1:3) ||
        throw(DimensionMismatch("IBZ_BLOCK_ROUTE_MESH"))
    lanes = _deterministic_integral_lane_count(eval_points)
    local_only = ranks == 1
    pre_check = try
        nblocks = Base.checked_mul(Base.checked_mul(grid.nkdiv[1], grid.nkdiv[2]), grid.nkdiv[3])
        # Persistent block tables: `weights` + `owners` (2 * sizeof(Int) * nblocks).
        # Build peak inside `weighted_block_owners`: `validated` + `order` + `sort!` workspace
        # (3 * sizeof(Int) * nblocks), totaling 5 * sizeof(Int) * nblocks live peak before allocation.
        block_persist_bytes = Base.checked_mul(2 * sizeof(Int), nblocks)
        block_build_temp_bytes = Base.checked_mul(3 * sizeof(Int), nblocks)
        min_send = cld(eval_points, ranks)
        min_value_bytes = Base.checked_mul(sizeof(T), Base.checked_mul(width, min_send))
        min_point_overhead = Base.checked_add(
            Base.checked_mul(160, eval_points),
            Base.checked_add(Base.checked_mul(64, ranks), 4096),
        )
        pre_bytes = Base.checked_add(
            Base.checked_add(block_persist_bytes, block_build_temp_bytes),
            Base.checked_add(min_value_bytes, min_point_overhead),
        )
        (
            nblocks = nblocks,
            block_persist_bytes = block_persist_bytes,
            block_build_temp_bytes = block_build_temp_bytes,
            pre_bytes = pre_bytes,
        )
    catch err
        err isa OverflowError || rethrow()
        return nothing
    end
    pre_check.pre_bytes <= memory_limit_bytes || return nothing

    weights = _mixed_grid_block_weights(grid, representatives)
    owners = weighted_block_owners(weights, ranks)
    sizes = try
        Base.checked_mul(eval_points, lanes)
        rank_send_points = zeros(Int, ranks)
        nonempty_blocks = 0
        for b in eachindex(weights)
            w = weights[b]
            w > 0 && (nonempty_blocks += 1)
            r = owners[b] + 1
            rank_send_points[r] = Base.checked_add(rank_send_points[r], w)
        end
        maxsend = maximum(rank_send_points; init = 0)
        maxrecv = min(eval_points, Base.checked_mul(cld(lanes, ranks), cld(eval_points, lanes)))
        if !local_only
            max(Base.checked_mul(maxsend, width), Base.checked_mul(maxrecv, width)) <= typemax(Cint) || return nothing
        end
        value_points = local_only ? maxsend : Base.checked_add(maxsend, maxrecv)
        values = Base.checked_mul(sizeof(T), Base.checked_mul(width, value_points))
        indices = Base.checked_mul(
            8,
            Base.checked_add(
                Base.checked_mul(3, eval_points),
                Base.checked_add(
                    Base.checked_mul(3, maxsend),
                    Base.checked_add(maxrecv, Base.checked_mul(8, ranks)),
                ),
            ),
        )
        overhead = Base.checked_add(Base.checked_mul(65, maxsend), 4096)
        block_bytes = Base.checked_add(
            pre_check.block_persist_bytes,
            Base.checked_mul(80, nonempty_blocks),
        )
        build_peak_bytes = Base.checked_add(
            pre_check.block_build_temp_bytes,
            Base.checked_mul(128, eval_points),
        )
        persistent_bytes = Base.checked_add(
            values,
            Base.checked_add(indices, Base.checked_add(overhead, block_bytes)),
        )
        bytes = Base.checked_add(persistent_bytes, build_peak_bytes)
        (bytes = bytes, maxsend = maxsend, maxrecv = maxrecv)
    catch err
        err isa OverflowError || rethrow()
        return nothing
    end
    sizes.bytes <= memory_limit_bytes || return nothing

    n1, n2, n3 = grid.mesh
    total_points = Base.checked_mul(Base.checked_mul(n1, n2), n3)
    d1, d2, d3 = grid.nkdiv
    by_block = Dict{Int, Vector{Tuple{Int, Int}}}()
    seen = Set{Int}()
    for (eval_idx, rep_raw) in enumerate(representatives)
        !(rep_raw isa Bool) || throw(ArgumentError("IBZ_BLOCK_ROUTE_REPRESENTATIVE"))
        k_idx = Int(rep_raw)
        1 <= k_idx <= total_points || throw(BoundsError(1:total_points, k_idx))
        k_idx in seen && throw(ArgumentError("IBZ_BLOCK_SCHEDULE_DUPLICATE_REPRESENTATIVE"))
        push!(seen, k_idx)
        z = k_idx - 1
        i1 = rem(z, n1)
        t = div(z, n1)
        i2 = rem(t, n2)
        i3 = div(t, n2)
        l1 = mod(i1, d1)
        l2 = mod(i2, d2)
        l3 = mod(i3, d3)
        b = 1 + l1 + d1 * (l2 + d2 * l3)
        bucket = get!(by_block, b) do
            Tuple{Int, Int}[]
        end
        push!(bucket, (k_idx, eval_idx))
    end
    rank_orders = [Tuple{Int, Int}[] for _ in 1:ranks]
    for b in sort!(collect(keys(by_block)))
        append!(rank_orders[owners[b] + 1], by_block[b])
    end
    local_pairs = rank_orders[rank + 1]
    units = NTuple{3, Int}[]
    point_order = Dict{Int, Int}()
    for (pos, (k_idx, eval_idx)) in enumerate(local_pairs)
        push!(units, (k_idx, eval_idx, 1))
        point_order[k_idx] = pos
    end

    owner(eval_idx) = mod(response_point_lane(eval_points, lanes, eval_idx) - 1, ranks)
    parts = [Int[] for _ in 1:ranks]
    for (_, eval_idx) in local_pairs
        push!(parts[owner(eval_idx) + 1], eval_idx)
    end
    sendpoints = reduce(vcat, parts; init = Int[])
    sendcounts = [Base.checked_mul(length(ids), width) for ids in parts]
    sendslots = zeros(Int, eval_points)
    for (slot, eval_idx) in enumerate(sendpoints)
        1 <= eval_idx <= eval_points && iszero(sendslots[eval_idx]) ||
            error("IBZ_ROUTE_SEND_PARTITION")
        sendslots[eval_idx] = slot
    end
    local_lanes = _local_deterministic_integral_lanes(lanes, rank, ranks)
    expected = sum(
        length(_deterministic_integral_lane_range(eval_points, lanes, l)) for l in local_lanes;
        init = 0,
    )
    if local_only
        length(sendpoints) == expected || error("IBZ_ROUTE_LOCAL_COUNT")
        return (
            units = units,
            point_order = point_order,
            sendpoints = sendpoints,
            recvpoints = sendpoints,
            sendslots = sendslots,
            recvslots = sendslots,
            sendcounts = sendcounts,
            recvcounts = sendcounts,
            sendvalues = Vector{T}(undef, sum(sendcounts)),
            recvvalues = Vector{T}(undef, 0),
            written = falses(length(sendpoints)),
            width = width,
            reserved_bytes = sizes.bytes,
            local_lanes = local_lanes,
            local_only = true,
            block_weights = weights,
            owners = owners,
        )
    end
    recvpoints = Int[]
    recvcounts = zeros(Int, ranks)
    for src in 1:ranks
        for (_, eval_idx) in rank_orders[src]
            if owner(eval_idx) == rank
                push!(recvpoints, eval_idx)
                recvcounts[src] = Base.checked_add(recvcounts[src], width)
            end
        end
    end
    recvslots = zeros(Int, eval_points)
    for (slot, eval_idx) in enumerate(recvpoints)
        1 <= eval_idx <= eval_points && iszero(recvslots[eval_idx]) ||
            error("IBZ_ROUTE_RECEIVE_PARTITION")
        recvslots[eval_idx] = slot
    end
    length(recvpoints) == expected || error("IBZ_ROUTE_RECEIVE_COUNT")
    for l in local_lanes, eval_idx in _deterministic_integral_lane_range(eval_points, lanes, l)
        recvslots[eval_idx] > 0 || error("IBZ_ROUTE_RECEIVE_MISSING")
    end
    return (
        units = units,
        point_order = point_order,
        sendpoints = sendpoints,
        recvpoints = recvpoints,
        sendslots = sendslots,
        recvslots = recvslots,
        sendcounts = sendcounts,
        recvcounts = recvcounts,
        sendvalues = Vector{T}(undef, sum(sendcounts)),
        recvvalues = Vector{T}(undef, sum(recvcounts)),
        written = falses(length(sendpoints)),
        width = width,
        reserved_bytes = sizes.bytes,
        local_lanes = local_lanes,
        local_only = false,
        block_weights = weights,
        owners = owners,
    )
end

# Collectively negotiate an IBZ whole-block canonical-replay route plan within the Mixed memory limit.
function _prepare_ibz_block_route(
    ::Type{T},
    fourier::FourierExecutionPlan,
    workspace::MatrixElementWorkspace,
    model,
    representatives::AbstractVector{<:Integer},
    width::Int,
    rank::Int,
    ranks::Int,
    comm;
    eligible::Bool,
    max_route_bytes::Int = fourier.memory_limit_bytes,
) where {T <: Union{Float64, ComplexF64}}
    provider_limit = fourier.memory_limit_bytes
    route = nothing
    proposed =
        eligible &&
        fourier.grid !== nothing &&
        max_route_bytes > 0 &&
        !isempty(representatives) &&
        width > 0 ?
        _ibz_block_route_plan(
            T,
            fourier.grid,
            representatives,
            width,
            rank,
            ranks,
            min(fourier.memory_limit_bytes, max_route_bytes),
        ) : nothing
    feasible = proposed !== nothing
    if feasible
        remaining = fourier.memory_limit_bytes - proposed.reserved_bytes
        feasible =
            remaining > 0 &&
            MatrixElements.mixed_fourier_buffer_estimate(
                fourier.grid,
                workspace,
                model;
                memory_limit_bytes = remaining,
            ).estimated_bytes <= remaining
    end
    if bundle_mpi_all_true(feasible, comm)
        route = proposed
        provider_limit -= route.reserved_bytes
    end
    return (route = route, provider_limit = provider_limit)
end

# Plan bounded canonical-lane whole-block batches that preserve exact ascending-k addition order per lane.
function _prepare_lane_block_batches(
    ::Type{T},
    fourier::FourierExecutionPlan,
    workspace::MatrixElementWorkspace,
    model,
    points::Int,
    lanes::Int,
    local_lanes::Vector{Int},
    point_element_shape::Tuple{Vararg{Int}},
    workers::Int;
    enabled::Bool,
) where {T <: Union{Float64, ComplexF64}}
    units = NTuple{3, Int}[]
    point_slots = Dict{Int, Int}()
    batch_targets = Vector{Vector{Int}}()
    empty_shape = (point_element_shape..., 0)
    if enabled && fourier.grid !== nothing && !isempty(local_lanes)
        plan_info = try
            max_lane_points = cld(points, lanes)
            one_lane_bytes = WorkspacePlanning.checked_array_bytes(
                T,
                (point_element_shape..., max_lane_points),
            )
            max_batch_lanes =
                workers == 1 ? length(local_lanes) : max(1, cld(length(local_lanes), workers))
            budget_for_pending = div(Base.checked_mul(3, fourier.memory_limit_bytes), 4)
            capacity =
                one_lane_bytes == 0 ? 0 :
                min(max_batch_lanes, div(budget_for_pending, one_lane_bytes))
            if capacity > 0
                pending_points = Base.checked_mul(max_lane_points, capacity)
                pending_shape = (point_element_shape..., pending_points)
                pending_bytes = WorkspacePlanning.checked_array_bytes(T, pending_shape)
                remaining_fft = fourier.memory_limit_bytes - pending_bytes
                min_fft =
                    remaining_fft > 0 ?
                    MatrixElements.mixed_fourier_buffer_estimate(
                        fourier.grid,
                        workspace,
                        model;
                        memory_limit_bytes = remaining_fft,
                    ).estimated_bytes : typemax(Int)
                if remaining_fft > 0 && min_fft <= remaining_fft
                    (capacity = capacity, pending_shape = pending_shape, pending_bytes = pending_bytes)
                else
                    nothing
                end
            else
                nothing
            end
        catch err
            err isa OverflowError || rethrow()
            nothing
        end
        if plan_info !== nothing
            block_points = mixed_block_access(fourier.grid, 0, 1).indices
            block_order =
                Dict{Int, Int}(point => ordinal for (ordinal, point) in enumerate(block_points))
            capacity = plan_info.capacity
            for start in 1:capacity:length(local_lanes)
                batch_id = length(batch_targets) + 1
                targets = Int[]
                batch_units = NTuple{3, Int}[]
                for lane in local_lanes[start:min(start + capacity - 1, end)]
                    for index in _deterministic_integral_lane_range(points, lanes, lane)
                        push!(targets, lane)
                        point_slots[index] = length(targets)
                        push!(batch_units, (index, index, batch_id))
                    end
                end
                push!(batch_targets, targets)
                seen_ordinals = falses(length(targets))
                for unit in batch_units
                    ord = point_slots[unit[1]]
                    (1 <= ord <= length(targets) && !seen_ordinals[ord]) || throw(
                        ArgumentError(
                            "DRIVER_PENDING_SLOT_BIJECTION: invalid batch ordinal $(ord)",
                        ),
                    )
                    seen_ordinals[ord] = true
                end
                all(seen_ordinals) ||
                    throw(ArgumentError("DRIVER_PENDING_SLOT_BIJECTION: incomplete batch ordinals"))
                sort!(batch_units; by = unit -> block_order[unit[1]])
                append!(units, batch_units)
            end
            point_order = Dict{Int, Int}(unit[1] => ordinal for (ordinal, unit) in enumerate(units))
            return (
                use_lane_blocks = true,
                units = units,
                point_order = point_order,
                point_slots = point_slots,
                batch_targets = batch_targets,
                pending_shape = plan_info.pending_shape,
                pending_bytes = plan_info.pending_bytes,
                batch_lane_capacity = capacity,
                has_revisit = length(batch_targets) > 1,
            )
        end
    end
    for lane in local_lanes, index in _deterministic_integral_lane_range(points, lanes, lane)
        push!(units, (index, index, lane))
    end
    return (
        use_lane_blocks = false,
        units = units,
        point_order = nothing,
        point_slots = point_slots,
        batch_targets = batch_targets,
        pending_shape = empty_shape,
        pending_bytes = 0,
        batch_lane_capacity = 0,
        has_revisit = true,
    )
end

# Store one whole-block point tensor and replay its canonical lane additions once all unique batch slots complete.
function _lane_block_record_and_flush!(
    pending_worker::AbstractArray{T},
    pending_count::Vector{Int},
    pending_lane::Vector{Int},
    batch_targets::Vector{Vector{Int}},
    point_slots::Dict{Int, Int},
    buffers,
    worker::Int,
    index::Int,
    batch_id::Int,
    value::AbstractArray{T},
    pending_filled::Union{Nothing, Vector{BitVector}} = nothing,
    pending_width::Union{Nothing, Vector{Int}} = nothing,
) where {T}
    Base.require_one_based_indexing(
        pending_worker,
        value,
        pending_count,
        pending_lane,
        batch_targets,
        buffers,
    )
    pending_worker isa DenseArray || throw(ArgumentError("DRIVER_PENDING_STORAGE_MUST_BE_DENSE"))
    (1 <= worker <= length(pending_count) && worker <= length(pending_lane)) ||
        throw(BoundsError(pending_count, worker))
    1 <= batch_id <= length(batch_targets) || throw(BoundsError(batch_targets, batch_id))
    targets = batch_targets[batch_id]
    Base.require_one_based_indexing(targets)
    ntargets = length(targets)
    ntargets > 0 || throw(ArgumentError("DRIVER_PENDING_EMPTY_TARGETS"))
    count_before = pending_count[worker]
    (0 <= count_before < ntargets) || throw(ArgumentError("DRIVER_PENDING_COUNT_INVALID"))
    if count_before > 0
        pending_lane[worker] == batch_id || error("DRIVER_PENDING_LANE_OWNERSHIP")
    end
    haskey(point_slots, index) || throw(KeyError(index))
    ordinal = point_slots[index]
    (1 <= ordinal <= ntargets) || throw(BoundsError(targets, ordinal))
    filled_worker = nothing
    if ntargets > 1 && pending_filled === nothing
        throw(ArgumentError("DRIVER_PENDING_FILLED_REQUIRED"))
    end
    if pending_filled !== nothing
        Base.require_one_based_indexing(pending_filled)
        1 <= worker <= length(pending_filled) || throw(BoundsError(pending_filled, worker))
        filled_worker = pending_filled[worker]
        Base.require_one_based_indexing(filled_worker)
        length(filled_worker) >= ntargets || throw(BoundsError(filled_worker, ntargets))
        if count_before > 0
            filled_worker[ordinal] && throw(ArgumentError("DRIVER_PENDING_DUPLICATE_SLOT"))
            filled_before = 0
            @inbounds for s in 1:ntargets
                filled_worker[s] && (filled_before += 1)
            end
            filled_before == count_before ||
                throw(ArgumentError("DRIVER_PENDING_SLOT_COUNT_MISMATCH"))
        end
    end
    width = length(value)
    if ndims(pending_worker) > 1
        # Always lock immutable per-slot layout across calls for multi-dimensional pending storage and reject mixing external pending_width mode.
        (
            ndims(pending_worker) == ndims(value) + 1 &&
            Base.front(size(pending_worker)) == size(value) &&
            size(pending_worker, ndims(pending_worker)) >= ntargets
        ) || throw(DimensionMismatch("DRIVER_PENDING_LAYOUT_REQUIRED"))
        pending_width === nothing || throw(DimensionMismatch("DRIVER_PENDING_WIDTH_MODE_MISMATCH"))
    elseif pending_width !== nothing
        Base.require_one_based_indexing(pending_width)
        1 <= worker <= length(pending_width) || throw(BoundsError(pending_width, worker))
        if count_before > 0
            pending_width[worker] == width ||
                throw(DimensionMismatch("DRIVER_PENDING_WIDTH_CHANGED"))
        end
    elseif ntargets > 1
        throw(DimensionMismatch("DRIVER_PENDING_LAYOUT_REQUIRED"))
    end
    base = Base.checked_mul(ordinal - 1, width)
    end_idx = Base.checked_add(base, width)
    end_idx <= length(pending_worker) || throw(BoundsError(pending_worker, end_idx))
    # Reject any pairwise aliasing among pending storage, input value, and all mutable/read control arrays.
    (
        Base.mightalias(pending_worker, value) ||
        Base.mightalias(pending_worker, targets) ||
        Base.mightalias(pending_worker, pending_count) ||
        Base.mightalias(pending_worker, pending_lane) ||
        Base.mightalias(pending_count, pending_lane) ||
        Base.mightalias(pending_count, targets) ||
        Base.mightalias(pending_lane, targets) ||
        Base.mightalias(pending_count, value) ||
        Base.mightalias(pending_lane, value) ||
        Base.mightalias(targets, value) ||
        (
            filled_worker !== nothing && (
                Base.mightalias(filled_worker, pending_worker) ||
                Base.mightalias(filled_worker, value) ||
                Base.mightalias(filled_worker, targets) ||
                Base.mightalias(filled_worker, pending_count) ||
                Base.mightalias(filled_worker, pending_lane)
            )
        ) ||
        (
            pending_width !== nothing && (
                Base.mightalias(pending_width, pending_worker) ||
                Base.mightalias(pending_width, value) ||
                Base.mightalias(pending_width, targets) ||
                Base.mightalias(pending_width, pending_count) ||
                Base.mightalias(pending_width, pending_lane) ||
                (filled_worker !== nothing && Base.mightalias(pending_width, filled_worker))
            )
        )
    ) && throw(ArgumentError("DRIVER_PENDING_VALUE_ALIAS"))
    # Validate all batch targets, fixed width matching buffers, writable element type, pending bounds, and non-aliasing on EVERY write before mutating state.
    for point_ordinal in 1:ntargets
        t_idx = targets[point_ordinal]
        checkbounds(buffers, t_idx)
        target = buffers[t_idx]
        Base.require_one_based_indexing(target)
        target isa DenseArray || throw(ArgumentError("DRIVER_PENDING_TARGET_MUST_BE_DENSE"))
        length(target) == width || throw(DimensionMismatch("DRIVER_PENDING_TARGET_LENGTH"))
        (
            promote_type(eltype(target), T) == eltype(target) &&
            promote_type(eltype(pending_worker), T) == eltype(pending_worker) &&
            promote_type(eltype(target), eltype(pending_worker)) == eltype(target)
        ) || throw(ArgumentError("DRIVER_PENDING_TARGET_ELTYPE"))
        src_base = Base.checked_mul(point_ordinal - 1, width)
        src_end = Base.checked_add(src_base, width)
        src_end <= length(pending_worker) || throw(BoundsError(pending_worker, src_end))
        (
            Base.mightalias(target, pending_worker) ||
            Base.mightalias(target, value) ||
            Base.mightalias(target, targets) ||
            Base.mightalias(target, pending_count) ||
            Base.mightalias(target, pending_lane) ||
            (filled_worker !== nothing && Base.mightalias(target, filled_worker)) ||
            (pending_width !== nothing && Base.mightalias(target, pending_width))
        ) && throw(ArgumentError("DRIVER_PENDING_TARGET_ALIAS"))
        for prev_ord in 1:(point_ordinal - 1)
            prev_idx = targets[prev_ord]
            prev_idx == t_idx && continue
            Base.mightalias(target, buffers[prev_idx]) &&
                throw(ArgumentError("DRIVER_PENDING_DISTINCT_LANE_ALIAS"))
        end
    end
    will_flush = (count_before + 1 == ntargets)
    if count_before == 0
        pending_lane[worker] = batch_id
        if pending_width !== nothing
            pending_width[worker] = width
        end
        if filled_worker !== nothing
            @inbounds for s in 1:ntargets
                filled_worker[s] = false
            end
        end
    end
    @inbounds for i in 1:width
        pending_worker[base + i] = value[i]
    end
    if filled_worker !== nothing
        @inbounds filled_worker[ordinal] = true
    end
    if will_flush
        for point_ordinal in 1:ntargets
            target = buffers[targets[point_ordinal]]
            src_base = Base.checked_mul(point_ordinal - 1, width)
            @inbounds for i in 1:width
                target[i] += pending_worker[src_base + i]
            end
        end
        if filled_worker !== nothing
            @inbounds for s in 1:ntargets
                filled_worker[s] = false
            end
        end
        if pending_width !== nothing
            pending_width[worker] = 0
        end
        pending_count[worker] = 0
    else
        pending_count[worker] = count_before + 1
    end
    return nothing
end

# Execute root-rank output writing under Stage 7 MPI collective exception synchronization.
function _driver_root_write_outputs(write_fn, rank::Int, ranks::Int, comm)
    root_outputs =
        ranks == 1 ? (rank == 0 ? write_fn() : String[]) :
        bundle_mpi_root_call(write_fn; root = 0, comm)
    return rank == 0 ? root_outputs : String[]
end
