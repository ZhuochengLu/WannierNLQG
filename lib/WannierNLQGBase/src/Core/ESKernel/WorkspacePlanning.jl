module WorkspacePlanning

export checked_array_bytes,
    checked_sum_bytes, workspace_envelope, batch_capacity, weighted_block_owners

# Validate explicit dimension and byte counts without accepting Bool controls.
function nonnegative_count(value::Integer)
    !(value isa Bool) && value>=0 || throw(ArgumentError("Nonnegative integer count required"))
    Int(value)
end

"""Compute array storage bytes with overflow rejection, including empty arrays.

Only the supplied element storage and dimensions are counted. Object headers,
native resources, replicas and simultaneously live scratch remain explicit
caller-provided budget items; this estimate is not an RSS admission guard.
"""
function checked_array_bytes(::Type{T}, dimensions::Tuple) where {T}
    isbitstype(T) || throw(ArgumentError("Concrete isbits element storage required"))
    count = 1
    for dimension in dimensions
        dimension isa Integer || throw(ArgumentError("Integer array dimensions required"))
        count = Base.checked_mul(count, nonnegative_count(dimension))
    end
    Base.checked_mul(count, sizeof(T))
end

"""Sum simultaneously live storage items with overflow and negative-count rejection."""
function checked_sum_bytes(items)
    total = 0
    for item in items
        item isa Integer || throw(ArgumentError("Integer storage bytes required"))
        total = Base.checked_add(total, nonnegative_count(item))
    end
    total
end

"""Check retained plus scratch storage against an explicit byte limit.

Returns a descriptive estimate only, not a process reservation. Unknown native
storage is recorded explicitly and must still be covered by the caller's RSS
guard. Inputs are not mutated and no allocation or host probe is performed here.
"""
function workspace_envelope(
    retained,
    scratch;
    limit_bytes::Integer,
    native_bytes_known::Bool = false,
)
    retained_bytes = checked_sum_bytes(retained)
    scratch_bytes = checked_sum_bytes(scratch)
    total_bytes = checked_sum_bytes((retained_bytes, scratch_bytes))
    total_bytes<=nonnegative_count(limit_bytes) ||
        throw(ArgumentError("Simultaneously live workspace exceeds explicit byte limit"))
    (; retained_bytes, scratch_bytes, total_bytes, native_bytes_known)
end

"""Return bounded item capacity after explicit fixed overhead and per-item storage.

No physical shape or batching policy is inferred. A zero capacity requests the
caller's existing fallback; it never authorizes a different numerical algorithm.
"""
function batch_capacity(
    items::Integer,
    per_item_bytes::Integer,
    overhead_bytes::Integer,
    limit_bytes::Integer,
)
    n=nonnegative_count(items);
    cost=nonnegative_count(per_item_bytes)
    overhead=nonnegative_count(overhead_bytes);
    limit=nonnegative_count(limit_bytes)
    min(n, max(0, limit-overhead)÷max(1, cost))
end

"""Assign nonnegative integer block weights to zero-based ranks deterministically.

Uses greedy longest-processing-time ordering `(-weight, block_index)`. For each
block, selects the destination rank by a strict three-level tie-breaking rule:
1. lowest accumulated rank weight (total load),
2. fewest already-assigned blocks on that rank,
3. lowest zero-based rank index.

Equal weights reproduce round-robin `mod(b - 1, ranks)`. Zero-weight blocks remain
explicitly assigned by the same rule without disturbing positive loads.
"""
function weighted_block_owners(weights::AbstractVector{<:Integer}, ranks::Integer)
    !(ranks isa Bool) && ranks > 0 || throw(ArgumentError("Positive integer rank count required"))
    Base.require_one_based_indexing(weights)
    nranks = Int(ranks)
    nblocks = length(weights)
    validated = Vector{Int}(undef, nblocks)
    total = 0
    for i in 1:nblocks
        w = nonnegative_count(weights[i])
        validated[i] = w
        total = Base.checked_add(total, w)
    end
    nblocks == 0 && return Int[]
    order = sort!(collect(1:nblocks); by = i -> (-validated[i], i))
    loads = zeros(Int, nranks)
    counts = zeros(Int, nranks)
    owners = Vector{Int}(undef, nblocks)
    for b in order
        best = 1
        best_load = loads[1]
        best_count = counts[1]
        for r in 2:nranks
            lr = loads[r]
            cr = counts[r]
            if lr < best_load || (lr == best_load && cr < best_count)
                best = r
                best_load = lr
                best_count = cr
            end
        end
        owners[b] = best - 1
        loads[best] = Base.checked_add(best_load, validated[b])
        counts[best] = best_count + 1
    end
    return owners
end

end
