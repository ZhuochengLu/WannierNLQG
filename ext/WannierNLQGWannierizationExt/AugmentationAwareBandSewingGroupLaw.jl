# Retain the exact operation/k-point context whenever one strict maximum changes.
function _strict_update_maximum!(maxima, contexts, key::AbstractString, value::Real, context)
    numeric = Float64(value)
    if !haskey(contexts, key) || _strict_exceeds(numeric, maxima[key])
        maxima[key] = numeric
        contexts[key] = repr(context)
    end
    return nothing
end

const _STRICT_GROUP_LAW_COMBINATION_LABELS = ("UU", "UA", "AU", "AA")

# Serialize rank and conditioning evidence for one worst-case group-law block.
function _strict_group_law_matrix_context(prefix::AbstractString, matrix::AbstractMatrix)
    singular_values = svdvals(matrix)
    tolerance =
        isempty(singular_values) ? 0.0 :
        max(size(matrix)...) * eps(Float64) * maximum(singular_values)
    numerical_rank = count(>(tolerance), singular_values)
    condition_estimate =
        isempty(singular_values) || minimum(singular_values) <= tolerance ? Inf :
        maximum(singular_values) / minimum(singular_values)
    return Dict(
        "$(prefix)_singular_values" => join(singular_values, ","),
        "$(prefix)_rank" => string(numerical_rank),
        "$(prefix)_condition_estimate" => string(condition_estimate),
    )
end

# Build the exact worst-case dictionary matching RepresentationGroupLaw._group_law_worst_case_context.
function _strict_group_law_worst_case_context(
    representation::BandRepresentation,
    product_table,
    left_index::Int,
    right_index::Int,
    product_index::Int,
    source_kpoint::Int,
    intermediate_kpoint::Int,
    target_kpoint::Int,
    left_matrix::AbstractMatrix,
    right_matrix::AbstractMatrix,
    product_matrix::AbstractMatrix,
    phase::ComplexF64,
    factor::ComplexF64,
    composed::AbstractMatrix,
)
    residual_matrix = composed .- factor .* product_matrix
    translation = @view product_table.translation_differences[:, left_index, right_index]
    context = Dict(
        "combination" => _STRICT_GROUP_LAW_COMBINATION_LABELS[group_law_combination_index(
            representation.operations[left_index].antiunitary,
            representation.operations[right_index].antiunitary,
        )],
        "left_operation" => string(left_index),
        "right_operation" => string(right_index),
        "product_operation" => string(product_index),
        "left_operation_key" => product_table.canonical_keys[left_index],
        "right_operation_key" => product_table.canonical_keys[right_index],
        "product_operation_key" => product_table.canonical_keys[product_index],
        "source_kpoint" => string(source_kpoint),
        "intermediate_kpoint" => string(intermediate_kpoint),
        "target_kpoint" => string(target_kpoint),
        "source_kpoint_fractional" =>
            join(@view(representation.kpoints_fractional[source_kpoint, :]), ","),
        "intermediate_kpoint_fractional" =>
            join(@view(representation.kpoints_fractional[intermediate_kpoint, :]), ","),
        "target_kpoint_fractional" =>
            join(@view(representation.kpoints_fractional[target_kpoint, :]), ","),
        "left_reciprocal_shift" => join(
            @view(representation.reciprocal_shifts[:, left_index, intermediate_kpoint]),
            ",",
        ),
        "right_reciprocal_shift" =>
            join(@view(representation.reciprocal_shifts[:, right_index, source_kpoint]), ","),
        "product_reciprocal_shift" =>
            join(@view(representation.reciprocal_shifts[:, product_index, source_kpoint]), ","),
        "integer_translation_cocycle" => join(translation, ","),
        "translation_phase_real" => string(real(phase)),
        "translation_phase_imag" => string(imag(phase)),
        "translation_phase_argument" => string(angle(phase)),
        "double_group_factor" => string(product_table.spinor_factors[left_index, right_index]),
        "final_factor_real" => string(real(factor)),
        "final_factor_imag" => string(imag(factor)),
        "max_abs_residual" => string(maximum(abs, residual_matrix)),
        "frobenius_residual" => string(norm(residual_matrix)),
    )
    merge!(context, _strict_group_law_matrix_context("left", left_matrix))
    merge!(context, _strict_group_law_matrix_context("right", right_matrix))
    merge!(context, _strict_group_law_matrix_context("product", product_matrix))
    return context
end

# Compute reciprocal-shift cocycle residual once for a representation using precomputed reciprocal actions.
function _strict_reciprocal_shift_residual(
    representation::BandRepresentation,
    product_table,
    op_reciprocal_actions::Vector{Matrix{Float64}},
)
    nk = size(representation.kpoint_map, 2)
    nops = length(representation.operations)
    kpts = representation.kpoints_fractional
    kmap = representation.kpoint_map
    rshifts = representation.reciprocal_shifts
    maximum_shift_residual = 0.0
    @inbounds for source_kpoint in 1:nk, operation_index in 1:nops
        sign = representation.operations[operation_index].antiunitary ? -1.0 : 1.0
        a = op_reciprocal_actions[operation_index]
        target_kpoint = kmap[operation_index, source_kpoint]
        sk1 = kpts[source_kpoint, 1]
        sk2 = kpts[source_kpoint, 2]
        sk3 = kpts[source_kpoint, 3]
        t1 = sign * (a[1, 1] * sk1 + a[1, 2] * sk2 + a[1, 3] * sk3)
        t2 = sign * (a[2, 1] * sk1 + a[2, 2] * sk2 + a[2, 3] * sk3)
        t3 = sign * (a[3, 1] * sk1 + a[3, 2] * sk2 + a[3, 3] * sk3)
        r1 = kpts[target_kpoint, 1] + rshifts[1, operation_index, source_kpoint]
        r2 = kpts[target_kpoint, 2] + rshifts[2, operation_index, source_kpoint]
        r3 = kpts[target_kpoint, 3] + rshifts[3, operation_index, source_kpoint]
        res = max(abs(t1 - r1), abs(t2 - r2), abs(t3 - r3))
        _strict_exceeds(res, maximum_shift_residual) && (maximum_shift_residual = res)
    end
    @inbounds for source_kpoint in 1:nk, left_index in 1:nops, right_index in 1:nops
        product_index = product_table.product_indices[left_index, right_index]
        product_index == 0 && continue
        intermediate_kpoint = kmap[right_index, source_kpoint]
        composed_kpoint = kmap[left_index, intermediate_kpoint]
        product_kpoint = kmap[product_index, source_kpoint]
        composed_kpoint == product_kpoint || continue
        sign = representation.operations[left_index].antiunitary ? -1.0 : 1.0
        a = op_reciprocal_actions[left_index]
        rh1 = rshifts[1, right_index, source_kpoint]
        rh2 = rshifts[2, right_index, source_kpoint]
        rh3 = rshifts[3, right_index, source_kpoint]
        s1 =
            rshifts[1, left_index, intermediate_kpoint] +
            sign * (a[1, 1] * rh1 + a[1, 2] * rh2 + a[1, 3] * rh3) -
            rshifts[1, product_index, source_kpoint]
        s2 =
            rshifts[2, left_index, intermediate_kpoint] +
            sign * (a[2, 1] * rh1 + a[2, 2] * rh2 + a[2, 3] * rh3) -
            rshifts[2, product_index, source_kpoint]
        s3 =
            rshifts[3, left_index, intermediate_kpoint] +
            sign * (a[3, 1] * rh1 + a[3, 2] * rh2 + a[3, 3] * rh3) -
            rshifts[3, product_index, source_kpoint]
        res = max(abs(s1), abs(s2), abs(s3))
        _strict_exceeds(res, maximum_shift_residual) && (maximum_shift_residual = res)
    end
    return maximum_shift_residual
end

# Evaluate one concrete (k, l, r) group-law and projective/cocycle step without Union boxing.
function _strict_group_law_accumulate_step!(
    group_residuals::Vector{Float64},
    group_worst_cases::Vector{Dict{String, String}},
    projective_residuals::Vector{Float64},
    cocycle_residuals::Vector{Float64},
    projective_worst_cases::Vector{Dict{String, String}},
    composed::Matrix{ComplexF64},
    left_mat::AbstractMatrix{ComplexF64},
    right_mat::AbstractMatrix{ComplexF64},
    canonical_mat::AbstractMatrix{ComplexF64},
    phase::ComplexF64,
    factor::ComplexF64,
    channel::Int,
    check_group::Bool,
    representation::BandRepresentation,
    product_table,
    left_index::Int,
    right_index::Int,
    product_index::Int,
    source_kpoint::Int,
    intermediate_kpoint::Int,
    product_kpoint::Int,
)
    nt, ns = size(composed)
    local_group_residual = 0.0
    canonical_norm = 0.0
    inner_prod = 0.0 + 0.0im
    if check_group
        @inbounds for j in 1:ns, i in 1:nt
            c = canonical_mat[i, j]
            z = composed[i, j]
            d = abs(z - factor * c)
            _strict_exceeds(d, local_group_residual) && (local_group_residual = d)
            canonical_norm += abs2(c)
            inner_prod += conj(c) * z
        end
        if _strict_exceeds(local_group_residual, group_residuals[channel])
            group_residuals[channel] = local_group_residual
            group_worst_cases[channel] = _strict_group_law_worst_case_context(
                representation,
                product_table,
                left_index,
                right_index,
                product_index,
                source_kpoint,
                intermediate_kpoint,
                product_kpoint,
                left_mat,
                right_mat,
                canonical_mat,
                phase,
                factor,
                composed,
            )
        end
    else
        @inbounds for j in 1:ns, i in 1:nt
            c = canonical_mat[i, j]
            z = composed[i, j]
            canonical_norm += abs2(c)
            inner_prod += conj(c) * z
        end
    end
    fitted_overlap = canonical_norm > 0.0 ? inner_prod / canonical_norm : 0.0 + 0.0im
    abs_overlap = abs(fitted_overlap)
    fitted_phase = abs_overlap > eps(Float64) ? fitted_overlap / abs_overlap : 0.0 + 0.0im
    if fitted_phase == 0.0
        projective_residual = Inf
        cocycle_residual = Inf
    else
        projective_residual = 0.0
        @inbounds for j in 1:ns, i in 1:nt
            d = abs(composed[i, j] - fitted_phase * canonical_mat[i, j])
            _strict_exceeds(d, projective_residual) && (projective_residual = d)
        end
        cocycle_residual = abs(fitted_phase - factor)
    end
    if _strict_exceeds(
        max(projective_residual, cocycle_residual),
        max(projective_residuals[channel], cocycle_residuals[channel]),
    )
        projective_worst_cases[channel] = Dict(
            "left_operation" => string(left_index),
            "right_operation" => string(right_index),
            "product_operation" => string(product_index),
            "source_kpoint" => string(source_kpoint),
            "intermediate_kpoint" => string(intermediate_kpoint),
            "product_kpoint" => string(product_kpoint),
            "projective_residual" => string(projective_residual),
            "cocycle_phase_residual" => string(cocycle_residual),
            "fitted_phase" => string(fitted_phase),
            "expected_phase" => string(factor),
        )
    end
    projective_residuals[channel] = max(projective_residuals[channel], projective_residual)
    cocycle_residuals[channel] = max(cocycle_residuals[channel], cocycle_residual)
    return nothing
end

# Check one (k, l, r) reciprocal-shift cocycle tolerance when global shift residual exceeds threshold.
@inline function _strict_pair_shift_ok(
    precomputed_shift_residual::Float64,
    shift_tolerance::Float64,
    left_anti::Bool,
    a::Matrix{Float64},
    rshifts::Array{Int, 3},
    left_index::Int,
    right_index::Int,
    product_index::Int,
    source_kpoint::Int,
    intermediate_kpoint::Int,
)
    precomputed_shift_residual <= shift_tolerance && return true
    sign = left_anti ? -1.0 : 1.0
    @inbounds begin
        rh1 = rshifts[1, right_index, source_kpoint]
        rh2 = rshifts[2, right_index, source_kpoint]
        rh3 = rshifts[3, right_index, source_kpoint]
        ls1 =
            rshifts[1, left_index, intermediate_kpoint] +
            sign * (a[1, 1] * rh1 + a[1, 2] * rh2 + a[1, 3] * rh3) -
            rshifts[1, product_index, source_kpoint]
        ls2 =
            rshifts[2, left_index, intermediate_kpoint] +
            sign * (a[2, 1] * rh1 + a[2, 2] * rh2 + a[2, 3] * rh3) -
            rshifts[2, product_index, source_kpoint]
        ls3 =
            rshifts[3, left_index, intermediate_kpoint] +
            sign * (a[3, 1] * rh1 + a[3, 2] * rh2 + a[3, 3] * rh3) -
            rshifts[3, product_index, source_kpoint]
    end
    return max(abs(ls1), abs(ls2), abs(ls3)) <= shift_tolerance
end

# Concrete full-band group-law + projective loop with zero Union dispatch and zero allocations.
function _strict_fused_group_law_full!(
    group_residuals::Vector{Float64},
    group_worst_cases::Vector{Dict{String, String}},
    projective_residuals::Vector{Float64},
    cocycle_residuals::Vector{Float64},
    projective_worst_cases::Vector{Dict{String, String}},
    sewing::Array{ComplexF64, 4},
    kmap::Matrix{Int},
    kpts::Matrix{Float64},
    rshifts::Array{Int, 3},
    prod_idx_table::Matrix{Int},
    trans_diffs::Array{Int, 3},
    spinor_factors::Matrix{ComplexF64},
    op_anti::Vector{Bool},
    channels::Matrix{Int},
    op_reciprocal_actions::Vector{Matrix{Float64}},
    shift_tolerance::Float64,
    precomputed_shift_residual::Float64,
    representation::BandRepresentation,
    product_table,
)
    nb = size(sewing, 1)
    nops = size(kmap, 1)
    nk = size(kmap, 2)
    right_buf = Matrix{ComplexF64}(undef, nb, nb)
    composed = Matrix{ComplexF64}(undef, nb, nb)
    for source_kpoint in 1:nk, left_index in 1:nops, right_index in 1:nops
        @inbounds product_index = prod_idx_table[left_index, right_index]
        product_index == 0 && continue
        @inbounds begin
            intermediate_kpoint = kmap[right_index, source_kpoint]
            composed_kpoint = kmap[left_index, intermediate_kpoint]
            product_kpoint = kmap[product_index, source_kpoint]
            left_anti = op_anti[left_index]
            kdot =
                kpts[product_kpoint, 1] * trans_diffs[1, left_index, right_index] +
                kpts[product_kpoint, 2] * trans_diffs[2, left_index, right_index] +
                kpts[product_kpoint, 3] * trans_diffs[3, left_index, right_index]
            channel = channels[left_index, right_index]
            sfactor = spinor_factors[left_index, right_index]
        end
        phase = cis(-2.0 * pi * kdot)
        factor = sfactor * phase
        check_group =
            composed_kpoint == product_kpoint && _strict_pair_shift_ok(
                precomputed_shift_residual,
                shift_tolerance,
                left_anti,
                op_reciprocal_actions[left_index],
                rshifts,
                left_index,
                right_index,
                product_index,
                source_kpoint,
                intermediate_kpoint,
            )
        left_mat = @view sewing[:, :, left_index, intermediate_kpoint]
        canonical_mat = @view sewing[:, :, product_index, source_kpoint]
        if left_anti
            raw_right = @view sewing[:, :, right_index, source_kpoint]
            @inbounds for idx in eachindex(right_buf)
                right_buf[idx] = conj(raw_right[idx])
            end
            mul!(composed, left_mat, right_buf)
            _strict_group_law_accumulate_step!(
                group_residuals,
                group_worst_cases,
                projective_residuals,
                cocycle_residuals,
                projective_worst_cases,
                composed,
                left_mat,
                right_buf,
                canonical_mat,
                phase,
                factor,
                channel,
                check_group,
                representation,
                product_table,
                left_index,
                right_index,
                product_index,
                source_kpoint,
                intermediate_kpoint,
                product_kpoint,
            )
        else
            right_mat = @view sewing[:, :, right_index, source_kpoint]
            mul!(composed, left_mat, right_mat)
            _strict_group_law_accumulate_step!(
                group_residuals,
                group_worst_cases,
                projective_residuals,
                cocycle_residuals,
                projective_worst_cases,
                composed,
                left_mat,
                right_mat,
                canonical_mat,
                phase,
                factor,
                channel,
                check_group,
                representation,
                product_table,
                left_index,
                right_index,
                product_index,
                source_kpoint,
                intermediate_kpoint,
                product_kpoint,
            )
        end
    end
    return nothing
end

# Concrete ragged-mask group-law + projective loop using pooled Matrix{ComplexF64} buffers.
function _strict_fused_group_law_ragged!(
    group_residuals::Vector{Float64},
    group_worst_cases::Vector{Dict{String, String}},
    projective_residuals::Vector{Float64},
    cocycle_residuals::Vector{Float64},
    projective_worst_cases::Vector{Dict{String, String}},
    sewing::Array{ComplexF64, 4},
    kmap::Matrix{Int},
    kpts::Matrix{Float64},
    rshifts::Array{Int, 3},
    prod_idx_table::Matrix{Int},
    trans_diffs::Array{Int, 3},
    spinor_factors::Matrix{ComplexF64},
    op_anti::Vector{Bool},
    channels::Matrix{Int},
    op_reciprocal_actions::Vector{Matrix{Float64}},
    mask_indices::Vector{Vector{Int}},
    shift_tolerance::Float64,
    precomputed_shift_residual::Float64,
    representation::BandRepresentation,
    product_table,
)
    nops = size(kmap, 1)
    nk = size(kmap, 2)
    left_pool = Dict{Tuple{Int, Int}, Matrix{ComplexF64}}()
    right_pool = Dict{Tuple{Int, Int}, Matrix{ComplexF64}}()
    canon_pool = Dict{Tuple{Int, Int}, Matrix{ComplexF64}}()
    comp_pool = Dict{Tuple{Int, Int}, Matrix{ComplexF64}}()
    for source_kpoint in 1:nk
        src_idx = mask_indices[source_kpoint]
        ns = length(src_idx)
        ns == 0 && continue
        for left_index in 1:nops, right_index in 1:nops
            @inbounds product_index = prod_idx_table[left_index, right_index]
            product_index == 0 && continue
            @inbounds begin
                intermediate_kpoint = kmap[right_index, source_kpoint]
                composed_kpoint = kmap[left_index, intermediate_kpoint]
                product_kpoint = kmap[product_index, source_kpoint]
            end
            int_idx = mask_indices[intermediate_kpoint]
            tgt_idx = mask_indices[product_kpoint]
            ni = length(int_idx)
            nt = length(tgt_idx)
            (ni == 0 || nt == 0) && continue
            left_mat = get!(left_pool, (nt, ni)) do
                Matrix{ComplexF64}(undef, nt, ni)
            end
            right_mat = get!(right_pool, (ni, ns)) do
                Matrix{ComplexF64}(undef, ni, ns)
            end
            canonical_mat = get!(canon_pool, (nt, ns)) do
                Matrix{ComplexF64}(undef, nt, ns)
            end
            composed = get!(comp_pool, (nt, ns)) do
                Matrix{ComplexF64}(undef, nt, ns)
            end
            @inbounds left_anti = op_anti[left_index]
            @inbounds for j in 1:ni
                cj = int_idx[j]
                for i in 1:nt
                    left_mat[i, j] = sewing[tgt_idx[i], cj, left_index, intermediate_kpoint]
                end
            end
            if left_anti
                @inbounds for j in 1:ns
                    cj = src_idx[j]
                    for i in 1:ni
                        right_mat[i, j] = conj(sewing[int_idx[i], cj, right_index, source_kpoint])
                    end
                end
            else
                @inbounds for j in 1:ns
                    cj = src_idx[j]
                    for i in 1:ni
                        right_mat[i, j] = sewing[int_idx[i], cj, right_index, source_kpoint]
                    end
                end
            end
            @inbounds for j in 1:ns
                cj = src_idx[j]
                for i in 1:nt
                    canonical_mat[i, j] = sewing[tgt_idx[i], cj, product_index, source_kpoint]
                end
            end
            mul!(composed, left_mat, right_mat)
            @inbounds begin
                kdot =
                    kpts[product_kpoint, 1] * trans_diffs[1, left_index, right_index] +
                    kpts[product_kpoint, 2] * trans_diffs[2, left_index, right_index] +
                    kpts[product_kpoint, 3] * trans_diffs[3, left_index, right_index]
                channel = channels[left_index, right_index]
                sfactor = spinor_factors[left_index, right_index]
            end
            phase = cis(-2.0 * pi * kdot)
            factor = sfactor * phase
            check_group =
                composed_kpoint == product_kpoint && _strict_pair_shift_ok(
                    precomputed_shift_residual,
                    shift_tolerance,
                    left_anti,
                    op_reciprocal_actions[left_index],
                    rshifts,
                    left_index,
                    right_index,
                    product_index,
                    source_kpoint,
                    intermediate_kpoint,
                )
            _strict_group_law_accumulate_step!(
                group_residuals,
                group_worst_cases,
                projective_residuals,
                cocycle_residuals,
                projective_worst_cases,
                composed,
                left_mat,
                right_mat,
                canonical_mat,
                phase,
                factor,
                channel,
                check_group,
                representation,
                product_table,
                left_index,
                right_index,
                product_index,
                source_kpoint,
                intermediate_kpoint,
                product_kpoint,
            )
        end
    end
    return nothing
end

# Fused single-pass group-law and projective/cocycle validator sharing one BLAS matmul per (k, l, r).
function _strict_raw_group_law_and_projective_diagnostics(
    representation::BandRepresentation,
    product_table,
    validation_masks::Vector{BitVector},
    op_reciprocal_actions::Vector{Matrix{Float64}},
    shift_tolerance::Float64,
    precomputed_shift_residual::Float64,
)
    all(isfinite, representation.sewing_matrices) ||
        throw(ArgumentError("NONFINITE_SEWING_BLOCK: required sewing data must be finite"))
    nb = size(representation.sewing_matrices, 1)
    nops = length(representation.operations)
    mask_indices = [findall(mask) for mask in validation_masks]
    all_full = all(indices -> length(indices) == nb, mask_indices)
    all_empty = all(isempty, mask_indices)
    if all_empty
        zeros4 = (0.0, 0.0, 0.0, 0.0)
        empty4 = (
            Dict{String, String}(),
            Dict{String, String}(),
            Dict{String, String}(),
            Dict{String, String}(),
        )
        return (
            group_residuals = zeros4,
            reciprocal_cocycle_residual = precomputed_shift_residual,
            group_worst_cases = empty4,
            projective_residuals = zeros4,
            cocycle_residuals = zeros4,
            projective_worst_cases = empty4,
        )
    end
    group_residuals = zeros(Float64, 4)
    group_worst_cases = [Dict{String, String}() for _ in 1:4]
    projective_residuals = zeros(Float64, 4)
    cocycle_residuals = zeros(Float64, 4)
    projective_worst_cases = [Dict{String, String}() for _ in 1:4]

    sewing = representation.sewing_matrices::Array{ComplexF64, 4}
    kmap = representation.kpoint_map::Matrix{Int}
    kpts = representation.kpoints_fractional::Matrix{Float64}
    rshifts = representation.reciprocal_shifts::Array{Int, 3}
    prod_idx_table = product_table.product_indices::Matrix{Int}
    trans_diffs = product_table.translation_differences::Array{Int, 3}
    spinor_factors = Matrix{ComplexF64}(product_table.spinor_factors)
    op_anti = Bool[op.antiunitary for op in representation.operations]
    channels = Matrix{Int}(undef, nops, nops)
    for l in 1:nops, r in 1:nops
        channels[l, r] = group_law_combination_index(op_anti[l], op_anti[r])
    end

    if all_full
        _strict_fused_group_law_full!(
            group_residuals,
            group_worst_cases,
            projective_residuals,
            cocycle_residuals,
            projective_worst_cases,
            sewing,
            kmap,
            kpts,
            rshifts,
            prod_idx_table,
            trans_diffs,
            spinor_factors,
            op_anti,
            channels,
            op_reciprocal_actions,
            shift_tolerance,
            precomputed_shift_residual,
            representation,
            product_table,
        )
    else
        _strict_fused_group_law_ragged!(
            group_residuals,
            group_worst_cases,
            projective_residuals,
            cocycle_residuals,
            projective_worst_cases,
            sewing,
            kmap,
            kpts,
            rshifts,
            prod_idx_table,
            trans_diffs,
            spinor_factors,
            op_anti,
            channels,
            op_reciprocal_actions,
            mask_indices,
            shift_tolerance,
            precomputed_shift_residual,
            representation,
            product_table,
        )
    end
    return (
        group_residuals = Tuple(group_residuals),
        reciprocal_cocycle_residual = precomputed_shift_residual,
        group_worst_cases = Tuple(group_worst_cases),
        projective_residuals = Tuple(projective_residuals),
        cocycle_residuals = Tuple(cocycle_residuals),
        projective_worst_cases = Tuple(projective_worst_cases),
    )
end

"""
Separate projective closure from the prescribed translation/spin cocycle.

The common group-law validator below remains the absolute gate. This audit
additionally fits only one unit-modulus scalar to each product, reports the
remaining matrix residual, and compares that scalar with the exact cocycle.
"""
function _strict_raw_projective_diagnostics(
    representation::BandRepresentation,
    product_table,
    validation_masks::Union{Nothing, Vector{BitVector}} = nothing,
)
    nb = size(representation.sewing_matrices, 1)
    nk = size(representation.kpoint_map, 2)
    masks = validation_masks === nothing ? [trues(nb) for _ in 1:nk] : validation_masks
    op_reciprocal_actions = [
        Matrix{Float64}(transpose(inv(op.rotation_fractional))) for op in representation.operations
    ]
    fused = _strict_raw_group_law_and_projective_diagnostics(
        representation,
        product_table,
        masks,
        op_reciprocal_actions,
        Inf,
        0.0,
    )
    return fused.projective_residuals, fused.cocycle_residuals, fused.projective_worst_cases
end

# Format complex spectral fingerprints without locale- or display-mode drift.
_strict_spectrum_value(value::Complex) = @sprintf("%.17e%+.17ei", real(value), imag(value))

"""
Serialize raw little-group eigenvalue/corepresentation-square fingerprints.

For a unitary little-group operation the energy-block eigenvalues are stored.
For an antiunitary operation, whose eigenvalues are not gauge invariants, the
eigenvalues of `B*conj(B)` are stored instead. The identity is omitted because
it contains only block dimensions already present in the representation.
"""
function _strict_little_group_spectrum_records(representation::BandRepresentation, product_table)
    records = String[]
    for representative in representation.irreducible_indices,
        operation_index in eachindex(representation.operations)

        operation_index == product_table.identity_index && continue
        representation.kpoint_map[operation_index, representative] == representative || continue
        operation = representation.operations[operation_index]
        labels = @view representation.band_block_labels[:, representative]
        for label in sort!(unique(Vector(labels)))
            indices = findall(==(label), labels)
            block = Matrix(
                @view representation.sewing_matrices[
                    indices,
                    indices,
                    operation_index,
                    representative,
                ]
            )
            spectral_matrix = operation.antiunitary ? block * conj(block) : block
            values = ComplexF64.(eigvals(spectral_matrix))
            all(isfinite, values) || throw(
                ArgumentError("NONFINITE_LITTLE_GROUP_SPECTRUM: raw sewing spectrum is non-finite"),
            )
            sort!(values; by = value -> (angle(value), real(value), imag(value)))
            kind = operation.antiunitary ? "antiunitary_square" : "unitary"
            push!(
                records,
                join(
                    (
                        "k=$(representative)",
                        "operation=$(operation_index)",
                        "operation_key=$(canonical_band_operation_key(operation))",
                        "block=$(first(indices)):$(last(indices))",
                        "kind=$(kind)",
                        "trace=$(_strict_spectrum_value(ComplexF64(tr(spectral_matrix))))",
                        "eigenvalues=$(join(_strict_spectrum_value.(values), ','))",
                    ),
                    ';',
                ),
            )
        end
    end
    return records
end

"""Validate the complete native source reference before PAW preparation.

The reference includes declared POTCAR/OUTCAR inputs for VASP.  It provides
actual-data comparison, not content-hash authentication.
"""
function _strict_source_definition(
    source::AbstractWavefunctionSource,
    native::NativeWavefunctionData,
)
    definition = native.source_definition
    definition === nothing && throw(ArgumentError("NATIVE_SOURCE_COMPLETE_DEFINITION_REQUIRED"))
    IO.validate_scientific_source_collection(_star_current_source_files(source), definition)
    return definition
end

# Compute single-pass spectral and unitarity diagnostics for one raw block, optionally computing its polar factor.
function _strict_block_spectral_diagnostics(
    block::AbstractMatrix{ComplexF64},
    unitarity_scratch::Matrix{ComplexF64};
    compute_polar::Bool = false,
)
    m, n = size(block)
    required_rank = min(m, n)
    if m == 0 || n == 0
        return (
            source_band_count = n,
            target_band_count = m,
            required_rank = required_rank,
            numerical_rank = 0,
            rank_threshold = 0.0,
            sigma_min = 0.0,
            sigma_max = 0.0,
            condition_estimate = Inf,
            left_unitarity_residual = 0.0,
            right_unitarity_residual = 0.0,
            singular_values = Float64[],
            polar = nothing,
        )
    end
    if compute_polar
        decomposition = svd(block)
        singular_values = decomposition.S
        polar = decomposition.U * decomposition.Vt
    else
        singular_values = svdvals(block)
        polar = nothing
    end
    all(isfinite, singular_values) ||
        throw(ArgumentError("NONFINITE_SEWING_SPECTRUM: singular values must be finite"))
    sigma_max = maximum(singular_values)
    sigma_min = minimum(singular_values)
    rank_threshold = max(m, n) * eps(Float64) * max(sigma_max, 1.0)
    numerical_rank = count(>(rank_threshold), singular_values)
    left_residual, right_residual = _strict_unitarity_residuals!(unitarity_scratch, block)
    return (
        source_band_count = n,
        target_band_count = m,
        required_rank = required_rank,
        numerical_rank = numerical_rank,
        rank_threshold = rank_threshold,
        sigma_min = sigma_min,
        sigma_max = sigma_max,
        condition_estimate = sigma_min > 0.0 ? sigma_max / sigma_min : Inf,
        left_unitarity_residual = left_residual,
        right_unitarity_residual = right_residual,
        singular_values = singular_values,
        polar = polar,
    )
end

# Push one canonical scoped diagnostic record in the exact schema consumed by persistence/workflow.
function _strict_push_scoped_diagnostic!(
    raw_diagnostics::Vector{Any},
    scope::Symbol,
    diag,
    source_kpoint::Int,
    target_kpoint::Int,
    operation_index::Int,
    operation_key::String,
)
    empty_scope = diag.source_band_count == 0 || diag.target_band_count == 0
    push!(
        raw_diagnostics,
        Dict{String, Any}(
            "kind" => scope == :full ? "full" : "qualification_scope",
            "scope" => String(scope),
            "source_band_count" => diag.source_band_count,
            "target_band_count" => diag.target_band_count,
            "required_rank" => diag.required_rank,
            "numerical_rank" => diag.numerical_rank,
            "rank_threshold" => diag.rank_threshold,
            "sigma_min" => diag.sigma_min,
            "sigma_max" => diag.sigma_max,
            "condition_estimate" => diag.condition_estimate,
            "left_unitarity_residual" => diag.left_unitarity_residual,
            "right_unitarity_residual" => diag.right_unitarity_residual,
            "unitarity_residual" =>
                max(diag.left_unitarity_residual, diag.right_unitarity_residual),
            "status" =>
                empty_scope ? "EMPTY_SCOPE" :
                diag.source_band_count == diag.target_band_count ? "REPORT_ONLY" :
                "DIMENSION_MISMATCH",
            "source_kpoint" => source_kpoint,
            "target_kpoint" => target_kpoint,
            "operation" => operation_index,
            "operation_key" => operation_key,
        ),
    )
    return nothing
end

# Compute Frobenius distance ||polar - block||_F / sqrt(n) without allocating (polar - block).
function _strict_normalized_polar_correction(
    polar::AbstractMatrix{ComplexF64},
    block::AbstractMatrix{ComplexF64},
)
    accum = 0.0
    @inbounds for idx in eachindex(polar)
        accum += abs2(polar[idx] - block[idx])
    end
    return sqrt(accum / size(block, 2))
end
