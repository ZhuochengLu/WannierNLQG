# Convert one real-space column to an immutable lattice-vector key without allocation.
@inline function r_vector_key(r_vectors::Matrix{Int}, index::Int)
    return @inbounds (r_vectors[1, index], r_vectors[2, index], r_vectors[3, index])
end

# Apply `R_g = W_g R + T_g,b - T_g,a` for one Wannier pair without temporary arrays.
@inline function _map_real_space_vector(
    r_vector::NTuple{3, Int},
    plan::WannierSymmetryPlan,
    operation_index::Int,
    left_wannier::Int,
    right_wannier::Int,
)
    W = plan.operations[operation_index].rotation_fractional
    shifts = plan.wannier_shifts
    r1, r2, r3 = r_vector
    @inbounds begin
        m1 =
            W[1, 1] * r1 + W[1, 2] * r2 + W[1, 3] * r3 + shifts[1, right_wannier, operation_index] -
            shifts[1, left_wannier, operation_index]
        m2 =
            W[2, 1] * r1 + W[2, 2] * r2 + W[2, 3] * r3 + shifts[2, right_wannier, operation_index] -
            shifts[2, left_wannier, operation_index]
        m3 =
            W[3, 1] * r1 + W[3, 2] * r2 + W[3, 3] * r3 + shifts[3, right_wannier, operation_index] -
            shifts[3, left_wannier, operation_index]
    end
    return (m1, m2, m3)
end

# Match one composed Seitz operation inside the selected operation set.
function _operation_is_selected(
    rotation::Matrix{Int},
    translation::Vector{Float64},
    antiunitary::Bool,
    plan::WannierSymmetryPlan,
)
    for index in plan.operation_indices
        operation = plan.operations[index]
        operation.antiunitary == antiunitary || continue
        operation.rotation_fractional == rotation || continue
        residual = operation.translation_fractional .- translation
        residual .-= round.(residual)
        maximum(abs, residual) <= plan.tolerance && return true
    end
    return false
end

# Require a closed selected group with one unitary identity operation.
function _validate_selected_operation_group(plan::WannierSymmetryPlan)
    identity_rotation = Matrix{Int}(I, 3, 3)
    has_identity = any(plan.operation_indices) do index
        operation = plan.operations[index]
        operation.rotation_fractional == identity_rotation &&
            maximum(
                abs,
                operation.translation_fractional .- round.(operation.translation_fractional),
            ) <= plan.tolerance &&
            !operation.antiunitary
    end
    has_identity ||
        throw(ArgumentError("selected symmetry operations must contain the unitary identity"))
    for left_index in plan.operation_indices, right_index in plan.operation_indices
        left = plan.operations[left_index]
        right = plan.operations[right_index]
        rotation = left.rotation_fractional * right.rotation_fractional
        translation = mod.(
            left.rotation_fractional * right.translation_fractional .+ left.translation_fractional,
            1.0,
        )
        antiunitary = xor(left.antiunitary, right.antiunitary)
        _operation_is_selected(rotation, translation, antiunitary, plan) || throw(
            ArgumentError(
                "selected operation set is not closed: product $(left_index)*$(right_index) is absent",
            ),
        )
    end
    return nothing
end

# Return nonzero target-basis support for one source Wannier state.
function _representation_support(
    plan::WannierSymmetryPlan,
    operation_index::Int,
    source_wannier::Int,
)
    matrix = @view plan.representation_matrices[:, source_wannier, operation_index]
    return findall(value -> abs(value) > plan.tolerance, matrix)
end

# Compact per-operation cache derived from RealSpaceProjectionContext for zero-allocation loops.
struct _RealSpaceProjectionFastCache
    ops::Vector{Int}
    num_wannier::Int
    support::Matrix{Vector{Int}}
    rot_frac::Vector{NTuple{9, Int}}
    inv_rot_frac::Vector{NTuple{9, Int}}
    all_unimodular::Bool
    rot_cart_t::Vector{NTuple{9, Float64}}
    rot_cart::Vector{NTuple{9, Float64}}
    det_neg::Vector{Bool}
    antiunitary::Vector{Bool}
end

# Snapshot a WannierSymmetryPlan so caller-side mutations cannot desynchronize cached projection tables.
function _snapshot_wannier_symmetry_plan(plan::WannierSymmetryPlan)
    ops_copy = [
        SymmetryOperation(
            copy(op.rotation_fractional),
            copy(op.translation_fractional),
            copy(op.rotation_cartesian),
            op.antiunitary;
            check_cartesian_orthogonality = false,
        ) for op in plan.operations
    ]
    return WannierSymmetryPlan(
        ops_copy,
        copy(plan.representation_matrices),
        copy(plan.wannier_shifts);
        operation_indices = copy(plan.operation_indices),
        tolerance = plan.tolerance,
    )
end

# Precompute register-friendly per-operation tables from a validated symmetry plan and support map.
function _build_real_space_fast_cache(
    plan::WannierSymmetryPlan,
    representation_support::Dict{Tuple{Int, Int}, Vector{Int}},
)
    ops = copy(plan.operation_indices)
    nops = length(ops)
    nw = size(plan.representation_matrices, 1)
    support = Matrix{Vector{Int}}(undef, nops, nw)
    rot_frac = Vector{NTuple{9, Int}}(undef, nops)
    inv_rot_frac = Vector{NTuple{9, Int}}(undef, nops)
    rot_cart_t = Vector{NTuple{9, Float64}}(undef, nops)
    rot_cart = Vector{NTuple{9, Float64}}(undef, nops)
    det_neg = Vector{Bool}(undef, nops)
    antiunitary = Vector{Bool}(undef, nops)
    all_unimodular = true
    id3 = Matrix{Int}(I, 3, 3)
    for (op_pos, op_idx) in enumerate(ops)
        op = plan.operations[op_idx]
        W = op.rotation_fractional
        rot_frac[op_pos] =
            (W[1, 1], W[2, 1], W[3, 1], W[1, 2], W[2, 2], W[3, 2], W[1, 3], W[2, 3], W[3, 3])
        dW = round(Int, det(Float64.(W)))
        if abs(dW) == 1
            W_inv = round.(Int, inv(Float64.(W)))
            if W_inv * W == id3 && W * W_inv == id3
                inv_rot_frac[op_pos] = (
                    W_inv[1, 1],
                    W_inv[2, 1],
                    W_inv[3, 1],
                    W_inv[1, 2],
                    W_inv[2, 2],
                    W_inv[3, 2],
                    W_inv[1, 3],
                    W_inv[2, 3],
                    W_inv[3, 3],
                )
            else
                all_unimodular = false
                inv_rot_frac[op_pos] = (1, 0, 0, 0, 1, 0, 0, 0, 1)
            end
        else
            all_unimodular = false
            inv_rot_frac[op_pos] = (1, 0, 0, 0, 1, 0, 0, 0, 1)
        end
        R = op.rotation_cartesian
        rot_cart_t[op_pos] = (
            Float64(R[1, 1]),
            Float64(R[1, 2]),
            Float64(R[1, 3]),
            Float64(R[2, 1]),
            Float64(R[2, 2]),
            Float64(R[2, 3]),
            Float64(R[3, 1]),
            Float64(R[3, 2]),
            Float64(R[3, 3]),
        )
        rot_cart[op_pos] = (
            Float64(R[1, 1]),
            Float64(R[2, 1]),
            Float64(R[3, 1]),
            Float64(R[1, 2]),
            Float64(R[2, 2]),
            Float64(R[3, 2]),
            Float64(R[1, 3]),
            Float64(R[2, 3]),
            Float64(R[3, 3]),
        )
        det_neg[op_pos] = det(R) < 0.0
        antiunitary[op_pos] = op.antiunitary
        for w in 1:nw
            support[op_pos, w] = copy(representation_support[(op_idx, w)])
        end
    end
    return _RealSpaceProjectionFastCache(
        ops,
        nw,
        support,
        rot_frac,
        inv_rot_frac,
        all_unimodular,
        rot_cart_t,
        rot_cart,
        det_neg,
        antiunitary,
    )
end

# Compute a full-content SHA-256 fingerprint of a WannierSymmetryPlan with bounds-checked traversal only.
function _plan_content_digest(plan::WannierSymmetryPlan)::NTuple{32, UInt8}
    ctx = SHA.SHA256_CTX()
    meta = Int64[
        length(plan.operations),
        length(plan.operation_indices),
        size(plan.representation_matrices, 1),
        size(plan.representation_matrices, 2),
        size(plan.representation_matrices, 3),
        size(plan.wannier_shifts, 1),
        size(plan.wannier_shifts, 2),
        size(plan.wannier_shifts, 3),
    ]
    SHA.update!(ctx, reinterpret(UInt8, meta))
    SHA.update!(ctx, reinterpret(UInt8, Float64[plan.tolerance]))
    if !isempty(plan.operation_indices)
        SHA.update!(ctx, reinterpret(UInt8, vec(plan.operation_indices)))
    end
    for op in plan.operations
        op_meta = Int64[
            size(op.rotation_fractional, 1),
            size(op.rotation_fractional, 2),
            length(op.translation_fractional),
            size(op.rotation_cartesian, 1),
            size(op.rotation_cartesian, 2),
            op.antiunitary ? 1 : 0,
        ]
        SHA.update!(ctx, reinterpret(UInt8, op_meta))
        SHA.update!(ctx, reinterpret(UInt8, vec(op.rotation_fractional)))
        SHA.update!(ctx, reinterpret(UInt8, vec(op.translation_fractional)))
        SHA.update!(ctx, reinterpret(UInt8, vec(op.rotation_cartesian)))
    end
    SHA.update!(ctx, reinterpret(UInt8, vec(plan.representation_matrices)))
    SHA.update!(ctx, reinterpret(UInt8, vec(plan.wannier_shifts)))
    digest = SHA.digest!(ctx)
    return ntuple(i -> digest[i], 32)
end

"""
Cache invariant group validation and representation support for one projection workflow.
"""
struct RealSpaceProjectionContext
    plan::WannierSymmetryPlan
    representation_support::Dict{Tuple{Int, Int}, Vector{Int}}
    fast_cache::_RealSpaceProjectionFastCache
    plan_digest::NTuple{32, UInt8}
end

# Verify with bounds-checked traversal only that fast_cache matches plan and representation_support.
function _fast_cache_matches_plan(
    plan::WannierSymmetryPlan,
    representation_support::Dict{Tuple{Int, Int}, Vector{Int}},
    cache::_RealSpaceProjectionFastCache,
)::Bool
    nops_total = length(plan.operations)
    nw = size(plan.representation_matrices, 1)
    size(plan.representation_matrices, 2) == nw || return false
    size(plan.representation_matrices, 3) == nops_total || return false
    size(plan.wannier_shifts) == (3, nw, nops_total) || return false
    cache.num_wannier == nw || return false
    plan.operation_indices == cache.ops || return false
    nsel = length(cache.ops)
    length(cache.rot_frac) == nsel || return false
    length(cache.inv_rot_frac) == nsel || return false
    length(cache.rot_cart_t) == nsel || return false
    length(cache.rot_cart) == nsel || return false
    length(cache.det_neg) == nsel || return false
    length(cache.antiunitary) == nsel || return false
    size(cache.support) == (nsel, nw) || return false
    all_unimodular = true
    for op_pos in 1:nsel
        op_idx = cache.ops[op_pos]
        1 <= op_idx <= nops_total || return false
        op = plan.operations[op_idx]
        W = op.rotation_fractional
        R = op.rotation_cartesian
        size(W) == (3, 3) && size(R) == (3, 3) || return false
        rf = (W[1, 1], W[2, 1], W[3, 1], W[1, 2], W[2, 2], W[3, 2], W[1, 3], W[2, 3], W[3, 3])
        cache.rot_frac[op_pos] == rf || return false
        det_w =
            W[1, 1] * (W[2, 2] * W[3, 3] - W[2, 3] * W[3, 2]) -
            W[1, 2] * (W[2, 1] * W[3, 3] - W[2, 3] * W[3, 1]) +
            W[1, 3] * (W[2, 1] * W[3, 2] - W[2, 2] * W[3, 1])
        if abs(det_w) == 1
            inv_rf = (
                div(W[2, 2] * W[3, 3] - W[2, 3] * W[3, 2], det_w),
                div(W[2, 3] * W[3, 1] - W[2, 1] * W[3, 3], det_w),
                div(W[2, 1] * W[3, 2] - W[2, 2] * W[3, 1], det_w),
                div(W[1, 3] * W[3, 2] - W[1, 2] * W[3, 3], det_w),
                div(W[1, 1] * W[3, 3] - W[1, 3] * W[3, 1], det_w),
                div(W[1, 2] * W[3, 1] - W[1, 1] * W[3, 2], det_w),
                div(W[1, 2] * W[2, 3] - W[1, 3] * W[2, 2], det_w),
                div(W[1, 3] * W[2, 1] - W[1, 1] * W[2, 3], det_w),
                div(W[1, 1] * W[2, 2] - W[1, 2] * W[2, 1], det_w),
            )
            cache.inv_rot_frac[op_pos] == inv_rf || return false
        else
            all_unimodular = false
            cache.inv_rot_frac[op_pos] == (0, 0, 0, 0, 0, 0, 0, 0, 0) || return false
        end
        rc = (R[1, 1], R[2, 1], R[3, 1], R[1, 2], R[2, 2], R[3, 2], R[1, 3], R[2, 3], R[3, 3])
        rct = (R[1, 1], R[1, 2], R[1, 3], R[2, 1], R[2, 2], R[2, 3], R[3, 1], R[3, 2], R[3, 3])
        cache.rot_cart[op_pos] == rc || return false
        cache.rot_cart_t[op_pos] == rct || return false
        cache.det_neg[op_pos] == (det(R) < 0.0) || return false
        cache.antiunitary[op_pos] == op.antiunitary || return false
        for w in 1:nw
            haskey(representation_support, (op_idx, w)) || return false
            cache.support[op_pos, w] == representation_support[(op_idx, w)] || return false
        end
    end
    cache.all_unimodular == all_unimodular || return false
    return true
end

# Preserve three-argument construction while validating plan/cache pairing and pinning the full-plan content fingerprint.
function RealSpaceProjectionContext(
    plan::WannierSymmetryPlan,
    representation_support::Dict{Tuple{Int, Int}, Vector{Int}},
    fast_cache::_RealSpaceProjectionFastCache,
)
    _fast_cache_matches_plan(plan, representation_support, fast_cache) || throw(
        ArgumentError(
            "RealSpaceProjectionContext fast_cache does not match plan and representation_support",
        ),
    )
    return RealSpaceProjectionContext(
        plan,
        representation_support,
        fast_cache,
        _plan_content_digest(plan),
    )
end

# Preserve two-argument construction while isolating snapshots and eagerly populating fast tables.
function RealSpaceProjectionContext(
    plan::WannierSymmetryPlan,
    representation_support::Dict{Tuple{Int, Int}, Vector{Int}},
)
    plan_snapshot = _snapshot_wannier_symmetry_plan(plan)
    support_snapshot = Dict{Tuple{Int, Int}, Vector{Int}}(
        key => copy(value) for (key, value) in representation_support
    )
    return RealSpaceProjectionContext(
        plan_snapshot,
        support_snapshot,
        _build_real_space_fast_cache(plan_snapshot, support_snapshot),
        _plan_content_digest(plan_snapshot),
    )
end

# Verify that context.plan and context.fast_cache remain mutually consistent with the construction snapshot.
function _assert_projection_context_consistent(context::RealSpaceProjectionContext)
    plan = context.plan
    cache = context.fast_cache
    nops_total = length(plan.operations)
    nw = cache.num_wannier
    (
        length(plan.operation_indices) == length(cache.ops) &&
        size(plan.representation_matrices) == (nw, nw, nops_total) &&
        size(plan.wannier_shifts) == (3, nw, nops_total) &&
        all(idx -> 1 <= idx <= nops_total, plan.operation_indices)
    ) || throw(
        ArgumentError("RealSpaceProjectionContext plan dimensions were mutated after construction"),
    )
    _plan_content_digest(plan) == context.plan_digest || throw(
        ArgumentError("RealSpaceProjectionContext plan content was mutated after construction"),
    )
    _fast_cache_matches_plan(plan, context.representation_support, cache) || throw(
        ArgumentError(
            "RealSpaceProjectionContext fast_cache does not match plan or representation_support",
        ),
    )
    return cache
end

"""
Validate one symmetry plan and cache all nonzero representation support.
"""
function RealSpaceProjectionContext(plan::WannierSymmetryPlan)
    _validate_selected_operation_group(plan)
    num_wannier = size(plan.representation_matrices, 1)
    support = Dict{Tuple{Int, Int}, Vector{Int}}()
    for operation_index in plan.operation_indices, wannier in 1:num_wannier
        support[(operation_index, wannier)] =
            _representation_support(plan, operation_index, wannier)
    end
    return RealSpaceProjectionContext(plan, support)
end

# Read one scalar, vector, or rank-two Cartesian tensor from R-last storage.
function _operator_element(operator::RealSpaceOperator, left::Int, right::Int, r_index::Int)
    rank = operator.spec.cartesian_rank
    rank == 0 && return operator.data[left, right, r_index]
    rank == 1 && return copy(@view operator.data[left, right, :, r_index])
    rank == 2 && return copy(@view operator.data[left, right, :, :, r_index])
    throw(ArgumentError("Cartesian ranks above two are not supported"))
end

# Transform Cartesian tensor components from the target frame to the source frame.
function _transform_cartesian_to_source_frame(
    value,
    operation::SymmetryOperation,
    spec::RealSpaceOperatorSymmetrySpec,
)
    spec.rotate_cartesian || return copy(value)
    rank = spec.cartesian_rank
    rotated = if rank == 0
        value
    elseif rank == 1
        transpose(operation.rotation_cartesian) * value
    elseif rank == 2
        transpose(operation.rotation_cartesian) * value * operation.rotation_cartesian
    else
        throw(ArgumentError("Cartesian ranks above two are not supported"))
    end
    if det(operation.rotation_cartesian) < 0.0
        rotated *= spec.inversion_parity * (-1)^rank
    end
    return rotated
end

# Allocate one zero scalar, vector, or matrix for an operator specification.
function _zero_operator_element(spec::RealSpaceOperatorSymmetrySpec)
    spec.cartesian_rank == 0 && return zero(ComplexF64)
    spec.cartesian_rank == 1 && return zeros(ComplexF64, 3)
    spec.cartesian_rank == 2 && return zeros(ComplexF64, 3, 3)
    throw(ArgumentError("Cartesian ranks above two are not supported"))
end

# Rotate one mapped target element back to a source Wannier pair.
function _transform_operator_element_to_source_frame(
    operator::RealSpaceOperator,
    plan::WannierSymmetryPlan,
    operation_index::Int,
    left_wannier::Int,
    right_wannier::Int,
    mapped_r_index::Int,
    left_support::Vector{Int},
    right_support::Vector{Int},
)
    operation = plan.operations[operation_index]
    result = _zero_operator_element(operator.spec)
    representation = @view plan.representation_matrices[:, :, operation_index]
    for target_left in left_support, target_right in right_support
        coefficient =
            conj(representation[target_left, left_wannier]) *
            representation[target_right, right_wannier]
        value = _operator_element(operator, target_left, target_right, mapped_r_index)
        rotated = _transform_cartesian_to_source_frame(value, operation, operator.spec)
        result += coefficient .* rotated
    end
    if operation.antiunitary
        result = operator.spec.time_reversal_parity .* conj.(result)
    end
    return result
end

# Insert one scalar, vector, or matrix into R-last operator storage.
function _set_operator_element!(
    output,
    value,
    spec::RealSpaceOperatorSymmetrySpec,
    left::Int,
    right::Int,
    r_index::Int,
)
    rank = spec.cartesian_rank
    if rank == 0
        output[left, right, r_index] = value
    elseif rank == 1
        output[left, right, :, r_index] .= value
    elseif rank == 2
        output[left, right, :, :, r_index] .= value
    else
        throw(ArgumentError("Cartesian ranks above two are not supported"))
    end
    return output
end

# Return the maximum absolute value of one scalar or tensor element.
function _maximum_abs_operator_element(value)
    return value isa Number ? abs(value) : maximum(abs, value; init = 0.0)
end

# Build pair-specific and global symmetry-generated real-space support.
function _real_space_closure(operator::RealSpaceOperator, context::RealSpaceProjectionContext)
    plan = context.plan
    num_wannier = size(operator.data, 1)
    original = [r_vector_key(operator.r_vectors, index) for index in axes(operator.r_vectors, 2)]
    pair_support = Dict(
        (left, right) => Set{NTuple{3, Int}}() for left in 1:num_wannier for right in 1:num_wannier
    )
    global_support = Set{NTuple{3, Int}}()
    for source_left in 1:num_wannier, source_right in 1:num_wannier
        for r_vector in original, operation_index in plan.operation_indices
            mapped_r =
                _map_real_space_vector(r_vector, plan, operation_index, source_left, source_right)
            for target_left in context.representation_support[(operation_index, source_left)],
                target_right in context.representation_support[(operation_index, source_right)]

                push!(pair_support[(target_left, target_right)], mapped_r)
                push!(global_support, mapped_r)
            end
        end
    end
    preferred = [r_vector for r_vector in original if r_vector in global_support]
    preferred_set = Set(preferred)
    append!(preferred, sort!(collect(setdiff(global_support, preferred_set))))
    return pair_support, preferred
end

# Allocate output storage with the same Wannier/tensor axes and a new R axis.
function _symmetrized_operator_storage(operator::RealSpaceOperator, num_r_vectors::Int)
    dimensions = collect(size(operator.data))
    dimensions[end] = num_r_vectors
    return zeros(ComplexF64, Tuple(dimensions))
end

# Retain every input R block and only symmetry-generated blocks with nonzero accumulated data.
function _retained_r_indices(
    output,
    ordered_r_vectors::Vector{NTuple{3, Int}},
    original_set::Set{NTuple{3, Int}},
)
    return [
        index for (index, r_vector) in enumerate(ordered_r_vectors) if
        r_vector in original_set || any(!iszero, selectdim(output, ndims(output), index))
    ]
end

"""
Project one R-last real-space Wannier operator onto a selected symmetry group.

The group projector treats absent input R blocks as zero, constructs pairwise
symmetry-generated support deterministically, and applies
`R_g = W_g R + T_g,b - T_g,a`. Unitary/antiunitary basis transformations and
tensor parities come from the plan/spec. No Hermitianization, `-R` completion,
gauge repair, or implicit cutoff is applied; a cutoff must be explicitly
nonnegative. The input is not mutated.
"""
function symmetrize_real_space_operator(
    operator::RealSpaceOperator,
    plan::WannierSymmetryPlan;
    cutoff::Union{Nothing, Real} = nothing,
)
    return symmetrize_real_space_operator(
        operator,
        RealSpaceProjectionContext(plan);
        cutoff = cutoff,
    )
end

# Return the precomputed fast cache owned by one validated projection context.
_build_real_space_fast_cache(context::RealSpaceProjectionContext) = context.fast_cache

# Dense bounding-box lookup for integer 3D lattice vectors with sparse Dict fallback.
struct _RLookupTable
    use_grid::Bool
    o1::Int
    o2::Int
    o3::Int
    s1::Int
    s2::Int
    s3::Int
    grid::Array{Int, 3}
    fallback::Dict{NTuple{3, Int}, Int}
end

# Construct a cache-resident 3D lookup table for an ordered list of integer R tuples.
function _build_r_lookup_table(r_tuples::Vector{NTuple{3, Int}})
    isempty(r_tuples) && return _RLookupTable(
        false,
        0,
        0,
        0,
        0,
        0,
        0,
        Array{Int, 3}(undef, 0, 0, 0),
        Dict{NTuple{3, Int}, Int}(),
    )
    min1 = max1 = r_tuples[1][1]
    min2 = max2 = r_tuples[1][2]
    min3 = max3 = r_tuples[1][3]
    @inbounds for t in r_tuples
        t[1] < min1 && (min1 = t[1]);
        t[1] > max1 && (max1 = t[1])
        t[2] < min2 && (min2 = t[2]);
        t[2] > max2 && (max2 = t[2])
        t[3] < min3 && (min3 = t[3]);
        t[3] > max3 && (max3 = t[3])
    end
    s1 = max1 - min1 + 1
    s2 = max2 - min2 + 1
    s3 = max3 - min3 + 1
    if s1 > 0 && s2 > 0 && s3 > 0 && Int128(s1) * Int128(s2) * Int128(s3) <= 2_000_000
        grid = zeros(Int, s1, s2, s3)
        o1 = 1 - min1
        o2 = 1 - min2
        o3 = 1 - min3
        @inbounds for (idx, t) in enumerate(r_tuples)
            grid[t[1] + o1, t[2] + o2, t[3] + o3] = idx
        end
        return _RLookupTable(true, o1, o2, o3, s1, s2, s3, grid, Dict{NTuple{3, Int}, Int}())
    end
    dict = Dict{NTuple{3, Int}, Int}()
    sizehint!(dict, length(r_tuples))
    for (idx, t) in enumerate(r_tuples)
        dict[t] = idx
    end
    return _RLookupTable(false, 0, 0, 0, 0, 0, 0, Array{Int, 3}(undef, 0, 0, 0), dict)
end

# Look up one integer R tuple in O(1) without heap allocation.
@inline function _r_lookup(table::_RLookupTable, r1::Int, r2::Int, r3::Int)
    if table.use_grid
        i1 = r1 + table.o1
        i2 = r2 + table.o2
        i3 = r3 + table.o3
        if 1 <= i1 <= table.s1 && 1 <= i2 <= table.s2 && 1 <= i3 <= table.s3
            return @inbounds table.grid[i1, i2, i3]
        end
        return 0
    end
    return get(table.fallback, (r1, r2, r3), 0)
end

# Multiply a flattened 3x3 integer rotation tuple by an integer 3-vector.
@inline function _mul_int3(W::NTuple{9, Int}, v1::Int, v2::Int, v3::Int)
    return (
        W[1] * v1 + W[4] * v2 + W[7] * v3,
        W[2] * v1 + W[5] * v2 + W[8] * v3,
        W[3] * v1 + W[6] * v2 + W[9] * v3,
    )
end

# Transform one scalar (rank-0) real-space operator entry back to the source frame without allocation.
@inline function _transform_rank0_source_frame(
    data::Array{ComplexF64, 3},
    rep_mats::Array{ComplexF64, 3},
    op_idx::Int,
    left::Int,
    right::Int,
    mapped_r_index::Int,
    l_supp::Vector{Int},
    r_supp::Vector{Int},
    cart_parity::Float64,
    antiunitary::Bool,
    tr_parity::Float64,
)
    acc = zero(ComplexF64)
    @inbounds for tl in l_supp
        cl = conj(rep_mats[tl, left, op_idx])
        for tr in r_supp
            coeff = cl * rep_mats[tr, right, op_idx]
            val = data[tl, tr, mapped_r_index]
            rotated = cart_parity == 1.0 ? val : val * cart_parity
            acc += coeff * rotated
        end
    end
    return antiunitary ? (tr_parity * conj(acc)) : acc
end

# Transform one vector (rank-1) real-space operator entry back to the source frame without allocation.
@inline function _transform_rank1_source_frame(
    data::Array{ComplexF64, 4},
    rep_mats::Array{ComplexF64, 3},
    op_idx::Int,
    left::Int,
    right::Int,
    mapped_r_index::Int,
    l_supp::Vector{Int},
    r_supp::Vector{Int},
    rt::NTuple{9, Float64},
    rotate_cartesian::Bool,
    cart_parity::Float64,
    antiunitary::Bool,
    tr_parity::Float64,
)
    a1 = zero(ComplexF64)
    a2 = zero(ComplexF64)
    a3 = zero(ComplexF64)
    @inbounds for tl in l_supp
        cl = conj(rep_mats[tl, left, op_idx])
        for tr in r_supp
            coeff = cl * rep_mats[tr, right, op_idx]
            v1 = data[tl, tr, 1, mapped_r_index]
            v2 = data[tl, tr, 2, mapped_r_index]
            v3 = data[tl, tr, 3, mapped_r_index]
            if rotate_cartesian
                r1 = rt[1] * v1 + rt[4] * v2 + rt[7] * v3
                r2 = rt[2] * v1 + rt[5] * v2 + rt[8] * v3
                r3 = rt[3] * v1 + rt[6] * v2 + rt[9] * v3
                if cart_parity != 1.0
                    r1 *= cart_parity
                    r2 *= cart_parity
                    r3 *= cart_parity
                end
            else
                r1, r2, r3 = v1, v2, v3
            end
            a1 += coeff * r1
            a2 += coeff * r2
            a3 += coeff * r3
        end
    end
    if antiunitary
        return (tr_parity * conj(a1), tr_parity * conj(a2), tr_parity * conj(a3))
    end
    return (a1, a2, a3)
end

# Transform one rank-2 Cartesian tensor real-space operator entry back to the source frame without allocation.
@inline function _transform_rank2_source_frame!(
    acc::Matrix{ComplexF64},
    tmp::Matrix{ComplexF64},
    val_buf::Matrix{ComplexF64},
    data::Array{ComplexF64, 5},
    rep_mats::Array{ComplexF64, 3},
    op_idx::Int,
    left::Int,
    right::Int,
    mapped_r_index::Int,
    l_supp::Vector{Int},
    r_supp::Vector{Int},
    rt::NTuple{9, Float64},
    rc::NTuple{9, Float64},
    rotate_cartesian::Bool,
    cart_parity::Float64,
    antiunitary::Bool,
    tr_parity::Float64,
)
    fill!(acc, zero(ComplexF64))
    @inbounds for tl in l_supp
        cl = conj(rep_mats[tl, left, op_idx])
        for tr in r_supp
            coeff = cl * rep_mats[tr, right, op_idx]
            for c in 1:3, r in 1:3
                val_buf[r, c] = data[tl, tr, r, c, mapped_r_index]
            end
            if rotate_cartesian
                # Match Julia's left-to-right `(transpose(R) * value) * R` order exactly.
                for c in 1:3
                    v1 = val_buf[1, c]
                    v2 = val_buf[2, c]
                    v3 = val_buf[3, c]
                    tmp[1, c] = rt[1] * v1 + rt[4] * v2 + rt[7] * v3
                    tmp[2, c] = rt[2] * v1 + rt[5] * v2 + rt[8] * v3
                    tmp[3, c] = rt[3] * v1 + rt[6] * v2 + rt[9] * v3
                end
                for c in 1:3
                    rc1 = rc[3 * (c - 1) + 1]
                    rc2 = rc[3 * (c - 1) + 2]
                    rc3 = rc[3 * (c - 1) + 3]
                    for r in 1:3
                        rot_rc = tmp[r, 1] * rc1 + tmp[r, 2] * rc2 + tmp[r, 3] * rc3
                        if cart_parity != 1.0
                            rot_rc *= cart_parity
                        end
                        acc[r, c] += coeff * rot_rc
                    end
                end
            else
                for c in 1:3, r in 1:3
                    acc[r, c] += coeff * val_buf[r, c]
                end
            end
        end
    end
    if antiunitary
        @inbounds for i in eachindex(acc)
            acc[i] = tr_parity * conj(acc[i])
        end
    end
    return acc
end

# Fast op-outer scatter projection for rank-0, rank-1, and rank-2 operators under unimodular lattice operations.
function _symmetrize_real_space_fast(
    operator::RealSpaceOperator,
    cache::_RealSpaceProjectionFastCache,
    plan::WannierSymmetryPlan,
    cutoff_value::Union{Nothing, Float64},
)
    nr = size(operator.r_vectors, 2)
    nw = cache.num_wannier
    nops = length(cache.ops)
    original_r = [r_vector_key(operator.r_vectors, idx) for idx in 1:nr]
    original_set = Set(original_r)
    shifts = plan.wannier_shifts

    # Collect all distinct generated R_out = W_g^{-1} (R_in - (T_{g,right} - T_{g,left})) via unique delta-T.
    generated_set = Set{NTuple{3, Int}}()
    unique_dT = Set{NTuple{3, Int}}()
    for op_pos in 1:nops
        op_idx = cache.ops[op_pos]
        invW = cache.inv_rot_frac[op_pos]
        empty!(unique_dT)
        @inbounds for left in 1:nw
            isempty(cache.support[op_pos, left]) && continue
            tl1 = shifts[1, left, op_idx]
            tl2 = shifts[2, left, op_idx]
            tl3 = shifts[3, left, op_idx]
            for right in 1:nw
                isempty(cache.support[op_pos, right]) && continue
                push!(
                    unique_dT,
                    (
                        shifts[1, right, op_idx] - tl1,
                        shifts[2, right, op_idx] - tl2,
                        shifts[3, right, op_idx] - tl3,
                    ),
                )
            end
        end
        for r_in in original_r
            for dT in unique_dT
                r_out = _mul_int3(invW, r_in[1] - dT[1], r_in[2] - dT[2], r_in[3] - dT[3])
                r_out in original_set || push!(generated_set, r_out)
            end
        end
    end

    ordered_r_vectors = Vector{NTuple{3, Int}}(undef, nr + length(generated_set))
    copyto!(ordered_r_vectors, 1, original_r, 1, nr)
    if !isempty(generated_set)
        sorted_gen = sort!(collect(generated_set))
        copyto!(ordered_r_vectors, nr + 1, sorted_gen, 1, length(sorted_gen))
    end
    out_lookup = _build_r_lookup_table(ordered_r_vectors)
    output = _symmetrized_operator_storage(operator, length(ordered_r_vectors))
    rep_mats = plan.representation_matrices
    spec = operator.spec
    rank = spec.cartesian_rank
    tr_parity = Float64(spec.time_reversal_parity)
    rotate_cart = spec.rotate_cartesian
    inv_W_r = Vector{NTuple{3, Int}}(undef, nr)

    if rank == 0
        data0 = operator.data::Array{ComplexF64, 3}
        out0 = output::Array{ComplexF64, 3}
        for op_pos in 1:nops
            op_idx = cache.ops[op_pos]
            invW = cache.inv_rot_frac[op_pos]
            anti = cache.antiunitary[op_pos]
            cpar = (rotate_cart && cache.det_neg[op_pos]) ? Float64(spec.inversion_parity) : 1.0
            @inbounds for r_in_idx in 1:nr
                r_in = original_r[r_in_idx]
                inv_W_r[r_in_idx] = _mul_int3(invW, r_in[1], r_in[2], r_in[3])
            end
            for left in 1:nw
                l_supp = cache.support[op_pos, left]
                isempty(l_supp) && continue
                @inbounds tl1, tl2, tl3 =
                    shifts[1, left, op_idx], shifts[2, left, op_idx], shifts[3, left, op_idx]
                for right in 1:nw
                    r_supp = cache.support[op_pos, right]
                    isempty(r_supp) && continue
                    @inbounds d1, d2, d3 = tl1 - shifts[1, right, op_idx],
                    tl2 - shifts[2, right, op_idx],
                    tl3 - shifts[3, right, op_idx]
                    s1, s2, s3 = _mul_int3(invW, d1, d2, d3)
                    @inbounds for r_in_idx in 1:nr
                        wr = inv_W_r[r_in_idx]
                        out_idx = _r_lookup(out_lookup, wr[1] + s1, wr[2] + s2, wr[3] + s3)
                        out_idx == 0 && continue
                        out0[left, right, out_idx] += _transform_rank0_source_frame(
                            data0,
                            rep_mats,
                            op_idx,
                            left,
                            right,
                            r_in_idx,
                            l_supp,
                            r_supp,
                            cpar,
                            anti,
                            tr_parity,
                        )
                    end
                end
            end
        end
        @inbounds for idx in eachindex(out0)
            val = out0[idx] / nops
            if cutoff_value !== nothing && abs(val) <= cutoff_value
                out0[idx] = zero(ComplexF64)
            else
                out0[idx] = val
            end
        end
    elseif rank == 1
        data1 = operator.data::Array{ComplexF64, 4}
        out1 = output::Array{ComplexF64, 4}
        for op_pos in 1:nops
            op_idx = cache.ops[op_pos]
            invW = cache.inv_rot_frac[op_pos]
            rt = cache.rot_cart_t[op_pos]
            anti = cache.antiunitary[op_pos]
            cpar = (rotate_cart && cache.det_neg[op_pos]) ? Float64(-spec.inversion_parity) : 1.0
            @inbounds for r_in_idx in 1:nr
                r_in = original_r[r_in_idx]
                inv_W_r[r_in_idx] = _mul_int3(invW, r_in[1], r_in[2], r_in[3])
            end
            for left in 1:nw
                l_supp = cache.support[op_pos, left]
                isempty(l_supp) && continue
                @inbounds tl1, tl2, tl3 =
                    shifts[1, left, op_idx], shifts[2, left, op_idx], shifts[3, left, op_idx]
                for right in 1:nw
                    r_supp = cache.support[op_pos, right]
                    isempty(r_supp) && continue
                    @inbounds d1, d2, d3 = tl1 - shifts[1, right, op_idx],
                    tl2 - shifts[2, right, op_idx],
                    tl3 - shifts[3, right, op_idx]
                    s1, s2, s3 = _mul_int3(invW, d1, d2, d3)
                    @inbounds for r_in_idx in 1:nr
                        wr = inv_W_r[r_in_idx]
                        out_idx = _r_lookup(out_lookup, wr[1] + s1, wr[2] + s2, wr[3] + s3)
                        out_idx == 0 && continue
                        v1, v2, v3 = _transform_rank1_source_frame(
                            data1,
                            rep_mats,
                            op_idx,
                            left,
                            right,
                            r_in_idx,
                            l_supp,
                            r_supp,
                            rt,
                            rotate_cart,
                            cpar,
                            anti,
                            tr_parity,
                        )
                        out1[left, right, 1, out_idx] += v1
                        out1[left, right, 2, out_idx] += v2
                        out1[left, right, 3, out_idx] += v3
                    end
                end
            end
        end
        @inbounds for r_idx in axes(out1, 4), right in 1:nw, left in 1:nw
            v1 = out1[left, right, 1, r_idx] / nops
            v2 = out1[left, right, 2, r_idx] / nops
            v3 = out1[left, right, 3, r_idx] / nops
            if cutoff_value !== nothing && max(abs(v1), abs(v2), abs(v3)) <= cutoff_value
                out1[left, right, 1, r_idx] = zero(ComplexF64)
                out1[left, right, 2, r_idx] = zero(ComplexF64)
                out1[left, right, 3, r_idx] = zero(ComplexF64)
            else
                out1[left, right, 1, r_idx] = v1
                out1[left, right, 2, r_idx] = v2
                out1[left, right, 3, r_idx] = v3
            end
        end
    else
        data2 = operator.data::Array{ComplexF64, 5}
        out2 = output::Array{ComplexF64, 5}
        acc2 = zeros(ComplexF64, 3, 3)
        tmp2 = zeros(ComplexF64, 3, 3)
        val2 = zeros(ComplexF64, 3, 3)
        for op_pos in 1:nops
            op_idx = cache.ops[op_pos]
            invW = cache.inv_rot_frac[op_pos]
            rt = cache.rot_cart_t[op_pos]
            rc = cache.rot_cart[op_pos]
            anti = cache.antiunitary[op_pos]
            cpar = (rotate_cart && cache.det_neg[op_pos]) ? Float64(spec.inversion_parity) : 1.0
            @inbounds for r_in_idx in 1:nr
                r_in = original_r[r_in_idx]
                inv_W_r[r_in_idx] = _mul_int3(invW, r_in[1], r_in[2], r_in[3])
            end
            for left in 1:nw
                l_supp = cache.support[op_pos, left]
                isempty(l_supp) && continue
                @inbounds tl1, tl2, tl3 =
                    shifts[1, left, op_idx], shifts[2, left, op_idx], shifts[3, left, op_idx]
                for right in 1:nw
                    r_supp = cache.support[op_pos, right]
                    isempty(r_supp) && continue
                    @inbounds d1, d2, d3 = tl1 - shifts[1, right, op_idx],
                    tl2 - shifts[2, right, op_idx],
                    tl3 - shifts[3, right, op_idx]
                    s1, s2, s3 = _mul_int3(invW, d1, d2, d3)
                    @inbounds for r_in_idx in 1:nr
                        wr = inv_W_r[r_in_idx]
                        out_idx = _r_lookup(out_lookup, wr[1] + s1, wr[2] + s2, wr[3] + s3)
                        out_idx == 0 && continue
                        _transform_rank2_source_frame!(
                            acc2,
                            tmp2,
                            val2,
                            data2,
                            rep_mats,
                            op_idx,
                            left,
                            right,
                            r_in_idx,
                            l_supp,
                            r_supp,
                            rt,
                            rc,
                            rotate_cart,
                            cpar,
                            anti,
                            tr_parity,
                        )
                        for c in 1:3, r in 1:3
                            out2[left, right, r, c, out_idx] += acc2[r, c]
                        end
                    end
                end
            end
        end
        @inbounds for r_idx in axes(out2, 5), right in 1:nw, left in 1:nw
            max_abs_val = 0.0
            for c in 1:3, r in 1:3
                v = out2[left, right, r, c, r_idx] / nops
                out2[left, right, r, c, r_idx] = v
                av = abs(v)
                av > max_abs_val && (max_abs_val = av)
            end
            if cutoff_value !== nothing && max_abs_val <= cutoff_value
                for c in 1:3, r in 1:3
                    out2[left, right, r, c, r_idx] = zero(ComplexF64)
                end
            end
        end
    end

    retained_indices = _retained_r_indices(output, ordered_r_vectors, original_set)
    retained_vectors = ordered_r_vectors[retained_indices]
    retained_output = selectdim(output, ndims(output), retained_indices)
    vectors = Matrix{Int}(undef, 3, length(retained_vectors))
    @inbounds for (col, t) in enumerate(retained_vectors)
        vectors[1, col] = t[1]
        vectors[2, col] = t[2]
        vectors[3, col] = t[3]
    end
    generated = [vector for vector in retained_vectors if vector ∉ original_set]
    generated_vectors = Matrix{Int}(undef, 3, length(generated))
    @inbounds for (col, t) in enumerate(generated)
        generated_vectors[1, col] = t[1]
        generated_vectors[2, col] = t[2]
        generated_vectors[3, col] = t[3]
    end
    result_operator = RealSpaceOperator(operator.spec, vectors, retained_output)
    return RealSpaceSymmetrizationResult(
        result_operator,
        nr,
        generated_vectors,
        copy(plan.operation_indices),
    )
end

# Generic reference projector independent of the unimodular Array{ComplexF64} fast path.
function _symmetrize_real_space_operator_reference(
    operator::RealSpaceOperator,
    context::RealSpaceProjectionContext,
    cutoff_value::Union{Nothing, Float64},
)
    plan = context.plan
    pair_support, ordered_r_vectors = _real_space_closure(operator, context)
    input_r_index = Dict(
        r_vector_key(operator.r_vectors, index) => index for index in axes(operator.r_vectors, 2)
    )
    output_r_index = Dict(value => index for (index, value) in enumerate(ordered_r_vectors))
    output = _symmetrized_operator_storage(operator, length(ordered_r_vectors))
    num_wannier = size(operator.data, 1)
    num_selected_operations = length(plan.operation_indices)
    for left in 1:num_wannier, right in 1:num_wannier
        for r_vector in pair_support[(left, right)]
            average = _zero_operator_element(operator.spec)
            for operation_index in plan.operation_indices
                mapped_r = _map_real_space_vector(r_vector, plan, operation_index, left, right)
                mapped_r_index = get(input_r_index, mapped_r, 0)
                mapped_r_index == 0 && continue
                average += _transform_operator_element_to_source_frame(
                    operator,
                    plan,
                    operation_index,
                    left,
                    right,
                    mapped_r_index,
                    context.representation_support[(operation_index, left)],
                    context.representation_support[(operation_index, right)],
                )
            end
            average /= num_selected_operations
            cutoff_value !== nothing &&
                _maximum_abs_operator_element(average) <= cutoff_value &&
                continue
            _set_operator_element!(
                output,
                average,
                operator.spec,
                left,
                right,
                output_r_index[r_vector],
            )
        end
    end
    original_set = Set(keys(input_r_index))
    retained_indices = _retained_r_indices(output, ordered_r_vectors, original_set)
    retained_vectors = ordered_r_vectors[retained_indices]
    retained_output = selectdim(output, ndims(output), retained_indices)
    vectors = reduce(hcat, collect.(retained_vectors))
    generated = [vector for vector in retained_vectors if vector ∉ original_set]
    generated_vectors = isempty(generated) ? zeros(Int, 3, 0) : reduce(hcat, collect.(generated))
    result_operator = RealSpaceOperator(operator.spec, vectors, retained_output)
    return RealSpaceSymmetrizationResult(
        result_operator,
        size(operator.r_vectors, 2),
        generated_vectors,
        copy(plan.operation_indices),
    )
end

# Project with workflow-invariant group validation and representation support already cached.
function symmetrize_real_space_operator(
    operator::RealSpaceOperator,
    context::RealSpaceProjectionContext;
    cutoff::Union{Nothing, Real} = nothing,
)
    plan = context.plan
    size(operator.data, 1) == size(plan.representation_matrices, 1) ||
        throw(ArgumentError("operator and symmetry-plan Wannier dimensions disagree"))
    cutoff_value = cutoff === nothing ? nothing : Float64(cutoff)
    cutoff_value === nothing ||
        (isfinite(cutoff_value) && cutoff_value >= 0.0) ||
        throw(ArgumentError("cutoff must be finite and nonnegative when supplied"))
    cache = _assert_projection_context_consistent(context)
    if operator.spec.cartesian_rank in (0, 1, 2) && operator.data isa Array{ComplexF64}
        if cache.all_unimodular
            return _symmetrize_real_space_fast(operator, cache, plan, cutoff_value)
        end
    end
    return _symmetrize_real_space_operator_reference(operator, context, cutoff_value)
end

# Generic reference covariance evaluator independent of the Array{ComplexF64} fast path.
function _maximum_real_space_covariance_error_reference(
    operator::RealSpaceOperator,
    context::RealSpaceProjectionContext,
)
    plan = context.plan
    num_wannier = size(operator.data, 1)
    input_r_index = Dict(
        r_vector_key(operator.r_vectors, index) => index for index in axes(operator.r_vectors, 2)
    )
    maximum_error = 0.0
    for operation_index in plan.operation_indices,
        left in 1:num_wannier,
        right in 1:num_wannier,
        r_index in axes(operator.r_vectors, 2)

        r_vector = r_vector_key(operator.r_vectors, r_index)
        mapped_r = _map_real_space_vector(r_vector, plan, operation_index, left, right)
        mapped_index = get(input_r_index, mapped_r, 0)
        expected = if mapped_index == 0
            _zero_operator_element(operator.spec)
        else
            _transform_operator_element_to_source_frame(
                operator,
                plan,
                operation_index,
                left,
                right,
                mapped_index,
                context.representation_support[(operation_index, left)],
                context.representation_support[(operation_index, right)],
            )
        end
        source = _operator_element(operator, left, right, r_index)
        err = _maximum_abs_operator_element(source .- expected)
        isnan(err) && return NaN
        err > maximum_error && (maximum_error = err)
    end
    return maximum_error
end

"""
Return the maximum selected-operation covariance residual of an operator.

Missing mapped R blocks are zero. The comparison uses the same basis, tensor,
antiunitary, and time-reversal conventions as the group projector and does not
modify or normalize the operator.
"""
function maximum_real_space_covariance_error(operator::RealSpaceOperator, plan::WannierSymmetryPlan)
    return maximum_real_space_covariance_error(operator, RealSpaceProjectionContext(plan))
end

# Evaluate covariance with the same prevalidated projection context as the projector.
function maximum_real_space_covariance_error(
    operator::RealSpaceOperator,
    context::RealSpaceProjectionContext,
)
    plan = context.plan
    nr = size(operator.r_vectors, 2)
    num_wannier = size(operator.data, 1)
    spec = operator.spec
    rank = spec.cartesian_rank
    cache = _assert_projection_context_consistent(context)
    if rank in (0, 1, 2) && operator.data isa Array{ComplexF64}
        original_r = [r_vector_key(operator.r_vectors, idx) for idx in 1:nr]
        r_table = _build_r_lookup_table(original_r)
        rep_mats = plan.representation_matrices
        shifts = plan.wannier_shifts
        tr_parity = Float64(spec.time_reversal_parity)
        rotate_cart = spec.rotate_cartesian
        rot_W_r = Vector{NTuple{3, Int}}(undef, nr)
        maximum_error = 0.0
        if rank == 0
            data0 = operator.data::Array{ComplexF64, 3}
            for op_pos in eachindex(cache.ops)
                op_idx = cache.ops[op_pos]
                W = cache.rot_frac[op_pos]
                anti = cache.antiunitary[op_pos]
                cpar = (rotate_cart && cache.det_neg[op_pos]) ? Float64(spec.inversion_parity) : 1.0
                @inbounds for r_idx in 1:nr
                    r_vec = original_r[r_idx]
                    rot_W_r[r_idx] = _mul_int3(W, r_vec[1], r_vec[2], r_vec[3])
                end
                for left in 1:num_wannier
                    l_supp = cache.support[op_pos, left]
                    @inbounds tl1, tl2, tl3 =
                        shifts[1, left, op_idx], shifts[2, left, op_idx], shifts[3, left, op_idx]
                    for right in 1:num_wannier
                        r_supp = cache.support[op_pos, right]
                        @inbounds dt1, dt2, dt3 = shifts[1, right, op_idx] - tl1,
                        shifts[2, right, op_idx] - tl2,
                        shifts[3, right, op_idx] - tl3
                        @inbounds for r_idx in 1:nr
                            wr = rot_W_r[r_idx]
                            mapped_index = _r_lookup(r_table, wr[1] + dt1, wr[2] + dt2, wr[3] + dt3)
                            expected = if mapped_index == 0 || isempty(l_supp) || isempty(r_supp)
                                zero(ComplexF64)
                            else
                                _transform_rank0_source_frame(
                                    data0,
                                    rep_mats,
                                    op_idx,
                                    left,
                                    right,
                                    mapped_index,
                                    l_supp,
                                    r_supp,
                                    cpar,
                                    anti,
                                    tr_parity,
                                )
                            end
                            err = abs(data0[left, right, r_idx] - expected)
                            isnan(err) && return NaN
                            err > maximum_error && (maximum_error = err)
                        end
                    end
                end
            end
            return maximum_error
        elseif rank == 1
            data1 = operator.data::Array{ComplexF64, 4}
            for op_pos in eachindex(cache.ops)
                op_idx = cache.ops[op_pos]
                W = cache.rot_frac[op_pos]
                rt = cache.rot_cart_t[op_pos]
                anti = cache.antiunitary[op_pos]
                cpar =
                    (rotate_cart && cache.det_neg[op_pos]) ? Float64(-spec.inversion_parity) : 1.0
                @inbounds for r_idx in 1:nr
                    r_vec = original_r[r_idx]
                    rot_W_r[r_idx] = _mul_int3(W, r_vec[1], r_vec[2], r_vec[3])
                end
                for left in 1:num_wannier
                    l_supp = cache.support[op_pos, left]
                    @inbounds tl1, tl2, tl3 =
                        shifts[1, left, op_idx], shifts[2, left, op_idx], shifts[3, left, op_idx]
                    for right in 1:num_wannier
                        r_supp = cache.support[op_pos, right]
                        @inbounds dt1, dt2, dt3 = shifts[1, right, op_idx] - tl1,
                        shifts[2, right, op_idx] - tl2,
                        shifts[3, right, op_idx] - tl3
                        @inbounds for r_idx in 1:nr
                            wr = rot_W_r[r_idx]
                            mapped_index = _r_lookup(r_table, wr[1] + dt1, wr[2] + dt2, wr[3] + dt3)
                            e1, e2, e3 = if mapped_index == 0 || isempty(l_supp) || isempty(r_supp)
                                (zero(ComplexF64), zero(ComplexF64), zero(ComplexF64))
                            else
                                _transform_rank1_source_frame(
                                    data1,
                                    rep_mats,
                                    op_idx,
                                    left,
                                    right,
                                    mapped_index,
                                    l_supp,
                                    r_supp,
                                    rt,
                                    rotate_cart,
                                    cpar,
                                    anti,
                                    tr_parity,
                                )
                            end
                            d1 = abs(data1[left, right, 1, r_idx] - e1)
                            d2 = abs(data1[left, right, 2, r_idx] - e2)
                            d3 = abs(data1[left, right, 3, r_idx] - e3)
                            (isnan(d1) || isnan(d2) || isnan(d3)) && return NaN
                            d1 > maximum_error && (maximum_error = d1)
                            d2 > maximum_error && (maximum_error = d2)
                            d3 > maximum_error && (maximum_error = d3)
                        end
                    end
                end
            end
            return maximum_error
        else
            data2 = operator.data::Array{ComplexF64, 5}
            acc2 = zeros(ComplexF64, 3, 3)
            tmp2 = zeros(ComplexF64, 3, 3)
            val2 = zeros(ComplexF64, 3, 3)
            for op_pos in eachindex(cache.ops)
                op_idx = cache.ops[op_pos]
                W = cache.rot_frac[op_pos]
                rt = cache.rot_cart_t[op_pos]
                rc = cache.rot_cart[op_pos]
                anti = cache.antiunitary[op_pos]
                cpar = (rotate_cart && cache.det_neg[op_pos]) ? Float64(spec.inversion_parity) : 1.0
                @inbounds for r_idx in 1:nr
                    r_vec = original_r[r_idx]
                    rot_W_r[r_idx] = _mul_int3(W, r_vec[1], r_vec[2], r_vec[3])
                end
                for left in 1:num_wannier
                    l_supp = cache.support[op_pos, left]
                    @inbounds tl1, tl2, tl3 =
                        shifts[1, left, op_idx], shifts[2, left, op_idx], shifts[3, left, op_idx]
                    for right in 1:num_wannier
                        r_supp = cache.support[op_pos, right]
                        @inbounds dt1, dt2, dt3 = shifts[1, right, op_idx] - tl1,
                        shifts[2, right, op_idx] - tl2,
                        shifts[3, right, op_idx] - tl3
                        @inbounds for r_idx in 1:nr
                            wr = rot_W_r[r_idx]
                            mapped_index = _r_lookup(r_table, wr[1] + dt1, wr[2] + dt2, wr[3] + dt3)
                            if mapped_index == 0 || isempty(l_supp) || isempty(r_supp)
                                for c in 1:3, r in 1:3
                                    err = abs(data2[left, right, r, c, r_idx])
                                    isnan(err) && return NaN
                                    err > maximum_error && (maximum_error = err)
                                end
                            else
                                _transform_rank2_source_frame!(
                                    acc2,
                                    tmp2,
                                    val2,
                                    data2,
                                    rep_mats,
                                    op_idx,
                                    left,
                                    right,
                                    mapped_index,
                                    l_supp,
                                    r_supp,
                                    rt,
                                    rc,
                                    rotate_cart,
                                    cpar,
                                    anti,
                                    tr_parity,
                                )
                                for c in 1:3, r in 1:3
                                    err = abs(data2[left, right, r, c, r_idx] - acc2[r, c])
                                    isnan(err) && return NaN
                                    err > maximum_error && (maximum_error = err)
                                end
                            end
                        end
                    end
                end
            end
            return maximum_error
        end
    end

    return _maximum_real_space_covariance_error_reference(operator, context)
end
