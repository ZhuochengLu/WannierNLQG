"""Apply a semilinear operation to a matrix on cold setup and certification paths."""
_fast_op_action(antiunitary::Bool, matrix) = antiunitary ? conj(matrix) : matrix

"""Reject absent, reordered or mismatched magnetic operation inventories."""
function _fast_validate_operation_inventory(rep, plan; symmetry_tolerance = 1e-8)
    length(rep.operations) == length(plan.operations) > 0 ||
        throw(ArgumentError("SAWF operation inventories disagree or are empty"))
    for op in eachindex(rep.operations)
        source, target = rep.operations[op], plan.operations[op]
        diff = source.translation_fractional - target.translation_fractional
        source.antiunitary == target.antiunitary &&
        source.rotation_fractional == target.rotation_fractional &&
        maximum(abs, diff .- round.(diff)) <= symmetry_tolerance ||
            throw(ArgumentError("SAWF operation inventories disagree at operation $op"))
    end
    return nothing
end

"""Validate magnetic inputs and precompute target stars, stabilizers and property maps."""
function _fast_star_gauge(input, rep, plan; symmetry_tolerance = 1e-8, covariance_tolerance = 1e-9)
    symmetry_tolerance = Float64(symmetry_tolerance)
    covariance_tolerance = Float64(covariance_tolerance)
    isfinite(symmetry_tolerance) &&
    symmetry_tolerance > 0 &&
    isfinite(covariance_tolerance) &&
    covariance_tolerance > 0 || throw(ArgumentError("SAWF tolerances must be finite and positive"))
    _fast_validate_operation_inventory(rep, plan; symmetry_tolerance)
    nw, nk, nops = input.num_wann, size(input.kpoints, 1), length(rep.operations)
    input.num_bands >= nw > 0 || throw(ArgumentError("SAWF requires num_bands >= num_wann > 0"))
    size(rep.energies_ev) == (input.num_bands, nk) &&
    size(rep.sewing_matrices) == (input.num_bands, input.num_bands, nops, nk) &&
    size(plan.representation_matrices) == (nw, nw, nops) &&
    size(plan.wannier_shifts) == (3, nw, nops) &&
    size(rep.kpoint_map) == (nops, nk) ||
        throw(ArgumentError("SAWF representation dimensions disagree with input"))
    rep.mp_grid == input.mp_grid &&
    size(rep.kpoints_fractional) == size(input.kpoints) &&
    maximum(abs, rep.kpoints_fractional - input.kpoints) <= 1e-6 &&
    maximum(abs, rep.real_lattice - input.real_lattice) <= 1e-4 ||
        throw(ArgumentError("SAWF mesh or lattice disagrees with input"))
    !isempty(rep.irreducible_indices) &&
    length(rep.full_to_irreducible) == length(rep.full_to_operation) == nk ||
        throw(ArgumentError("SAWF requires a complete irreducible mesh mapping"))
    representatives = Int.(rep.irreducible_indices)
    all(r -> 1 <= r <= nk, representatives) &&
    length(unique(representatives)) == length(representatives) ||
        throw(ArgumentError("SAWF irreducible representatives are invalid"))
    representative_for = zeros(Int, nk)
    counts = zeros(Int, length(representatives))
    conjugator = zeros(ComplexF64, nw, nw, nk)
    for k in 1:nk
        ibz = rep.full_to_irreducible[k]
        1 <= ibz <= length(representatives) ||
            throw(ArgumentError("SAWF irreducible mapping is out of range"))
        r, op = representatives[ibz], rep.full_to_operation[k]
        1 <= op <= nops && rep.kpoint_map[op, r] == k ||
            throw(ArgumentError("SAWF star operation does not map its representative"))
        representative_for[k] = r
        counts[ibz] += 1
        matrix = target_representation(plan, rep, op, r)
        norm(matrix' * matrix - I) <= symmetry_tolerance ||
            throw(ArgumentError("SAWF star conjugator is not unitary"))
        conjugator[:, :, k] .= matrix
    end
    all(>(0), counts) || throw(ArgumentError("SAWF contains an empty star"))
    star_antiunitary = BitVector([rep.operations[op].antiunitary for op in rep.full_to_operation])
    stab_antiunitary = Vector{BitVector}(undef, length(representatives))
    stab_unitary_indices = Vector{Vector{Int}}(undef, length(representatives))
    stabilizers = Vector{Array{ComplexF64, 3}}(undef, length(representatives))
    for (ibz, r) in enumerate(representatives)
        little_group = [op for op in 1:nops if rep.kpoint_map[op, r] == r]
        isempty(little_group) && throw(ArgumentError("SAWF little group is empty"))
        flags = BitVector([rep.operations[op].antiunitary for op in little_group])
        unitary_indices = findall(!, flags)
        n_unitary, n_anti = length(unitary_indices), count(flags)
        n_unitary > 0 && (n_anti == 0 || n_anti == n_unitary) ||
            throw(ArgumentError("SAWF little group lacks a valid index-2 unitary subgroup"))
        stab_antiunitary[ibz] = flags
        stab_unitary_indices[ibz] = unitary_indices
        stabs = zeros(ComplexF64, nw, nw, length(little_group))
        for (j, op) in enumerate(little_group)
            matrix = target_representation(plan, rep, op, r)
            norm(matrix' * matrix - I) <= symmetry_tolerance ||
                throw(ArgumentError("SAWF stabilizer is not unitary"))
            stabs[:, :, j] .= matrix
        end
        stabilizers[ibz] = stabs
    end
    lattice_transpose = transpose(rep.real_lattice)
    inverse_transpose = inv(lattice_transpose)
    center_linear = zeros(Float64, 3nw, 3nw)
    center_offset = zeros(Float64, 3nw)
    spread_linear = zeros(Float64, nw, nw)
    for op in 1:nops
        matrix = @view plan.representation_matrices[:, :, op]
        rotation =
            lattice_transpose * Float64.(rep.operations[op].rotation_fractional) * inverse_transpose
        translation = rep.operations[op].translation_fractional
        for source in 1:nw
            offset = lattice_transpose * (translation .- @view(plan.wannier_shifts[:, source, op]))
            for target in 1:nw
                weight = abs2(matrix[target, source]) / nops
                spread_linear[target, source] += weight
                for gamma in 1:3
                    row = target + (gamma - 1) * nw
                    center_offset[row] += weight * offset[gamma]
                    for alpha in 1:3
                        column = source + (alpha - 1) * nw
                        center_linear[row, column] += weight * rotation[gamma, alpha]
                    end
                end
            end
        end
    end
    all(isfinite, center_linear) && all(isfinite, center_offset) && all(isfinite, spread_linear) ||
        throw(ArgumentError("SAWF property maps contain nonfinite values"))
    return FastStarGauge(
        rep,
        plan,
        representatives,
        representative_for,
        counts,
        conjugator,
        stabilizers,
        center_linear,
        center_offset,
        spread_linear,
        Float64(symmetry_tolerance),
        Float64(covariance_tolerance),
        any(op -> op.antiunitary, rep.operations),
        star_antiunitary,
        stab_antiunitary,
        stab_unitary_indices,
    )
end

"""Compatibility wrapper for callers of the original unitary gauge constructor."""
_fast_unitary_star_gauge(args...; kwargs...) = _fast_star_gauge(args...; kwargs...)

"""Measure the maximum full-BZ sewing/target frame-covariance Frobenius residual."""
function _fast_frame_covariance_error(frames, rep, plan; outer_indices = nothing)
    error = 0.0
    for k in axes(frames, 3), op in eachindex(rep.operations)
        target = rep.kpoint_map[op, k]
        matrix = target_representation(plan, rep, op, k)
        if outer_indices === nothing
            sewing = @view rep.sewing_matrices[:, :, op, k]
            error = max(
                error,
                norm(
                    @view(frames[:, :, target]) -
                    sewing *
                    _fast_op_action(rep.operations[op].antiunitary, @view(frames[:, :, k])) *
                    matrix',
                ),
            )
        else
            source_outer, target_outer = outer_indices[k], outer_indices[target]
            sewing = @view rep.sewing_matrices[target_outer, source_outer, op, k]
            error = max(
                error,
                norm(
                    @view(frames[target_outer, :, target]) -
                    sewing *
                    _fast_op_action(
                        rep.operations[op].antiunitary,
                        @view(frames[source_outer, :, k])
                    ) *
                    matrix',
                ),
            )
        end
    end
    return error
end

"""Expand IBZ frames through sewing matrices without overwriting source representatives."""
function _fast_expand_sawf_frames!(frames, rep, plan; outer_indices = nothing)
    expanded = similar(frames)
    outer_indices === nothing || fill!(expanded, zero(ComplexF64))
    for k in axes(frames, 3)
        r = rep.irreducible_indices[rep.full_to_irreducible[k]]
        op = rep.full_to_operation[k]
        matrix = target_representation(plan, rep, op, r)
        if outer_indices === nothing
            sewing = @view rep.sewing_matrices[:, :, op, r]
            expanded[:, :, k] .=
                sewing *
                _fast_op_action(rep.operations[op].antiunitary, @view(frames[:, :, r])) *
                matrix'
        else
            source_outer, target_outer = outer_indices[r], outer_indices[k]
            sewing = @view rep.sewing_matrices[target_outer, source_outer, op, r]
            expanded[target_outer, :, k] .=
                sewing *
                _fast_op_action(rep.operations[op].antiunitary, @view(frames[source_outer, :, r])) *
                matrix'
        end
    end
    copyto!(frames, expanded)
    return nothing
end

"""Project polar AMN frames into little-group intertwiners, then expand and certify them."""
function _fast_initial_sawf_frames(amn, sym::FastStarGauge; max_iter = 20, tol = 1e-12)
    max_iter > 0 && isfinite(tol) && tol >= 0 ||
        throw(ArgumentError("invalid SAWF initialization iteration/tolerance controls"))
    frames = _fast_initial_frames(amn)
    rep, plan = sym.representation, sym.plan
    ibz_frames = Vector{Matrix{ComplexF64}}(undef, length(sym.representatives))
    for iteration in 1:max_iter
        delta = 0.0
        for (ibz, r) in enumerate(sym.representatives)
            projected = zeros(ComplexF64, size(frames, 1), size(frames, 2))
            count = 0
            for op in eachindex(rep.operations)
                rep.kpoint_map[op, r] == r || continue
                sewing = @view rep.sewing_matrices[:, :, op, r]
                matrix = target_representation(plan, rep, op, r)
                projected .+=
                    sewing *
                    _fast_op_action(rep.operations[op].antiunitary, @view(frames[:, :, r])) *
                    matrix'
                count += 1
            end
            projected ./= count
            factor = svd(projected)
            minimum(factor.S) > 1e-8 ||
                throw(ArgumentError("rank-deficient SAWF initial projection"))
            updated = factor.U * factor.Vt
            delta = max(delta, maximum(abs, updated - @view(frames[:, :, r])))
            ibz_frames[ibz] = updated
        end
        for (ibz, r) in enumerate(sym.representatives)
            frames[:, :, r] .= ibz_frames[ibz]
        end
        _fast_expand_sawf_frames!(frames, rep, plan)
        delta <= tol && break
    end
    _fast_isometry_error(frames) <= 1e-9 ||
        throw(ArgumentError("SAWF initial frame isometry error exceeds 1e-9"))
    _fast_frame_covariance_error(frames, rep, plan) <= sym.covariance_tolerance ||
        throw(ArgumentError("SAWF initial frame covariance error exceeds tolerance"))
    return frames
end

"""Measure outer/frozen/free subblock sewing unitarity and cross-block mixing."""
function _fast_window_sewing_audit(windows, rep)
    nk = size(rep.kpoints_fractional, 1)
    max_outer = 0.0
    max_frozen = 0.0
    max_free = 0.0
    max_mix = 0.0
    worst_kind = :outer
    worst_val = 0.0
    worst_k = 1
    worst_op = 1
    for k in 1:nk, op in eachindex(rep.operations)
        target = rep.kpoint_map[op, k]
        1 <= target <= nk || throw(ArgumentError("SAWF sewing target is out of range"))
        outer, frozen, free = windows.outer[k], windows.frozen[k], windows.free[k]
        target_outer = windows.outer[target]
        target_frozen, target_free = windows.frozen[target], windows.free[target]
        length(target_outer) == length(outer) && length(target_frozen) == length(frozen) ||
            throw(ArgumentError("SAWF sewing maps incompatible windows"))
        sewing = @view rep.sewing_matrices[target_outer, outer, op, k]
        e_outer = norm(sewing' * sewing - I)
        if e_outer > max_outer
            max_outer = e_outer
            if e_outer > worst_val
                worst_kind, worst_val, worst_k, worst_op = :outer, e_outer, k, op
            end
        end
        if !isempty(frozen)
            sewing_frozen = @view rep.sewing_matrices[target_frozen, frozen, op, k]
            e_frozen = norm(sewing_frozen' * sewing_frozen - I)
            if e_frozen > max_frozen
                max_frozen = e_frozen
                if e_frozen > worst_val
                    worst_kind, worst_val, worst_k, worst_op = :frozen, e_frozen, k, op
                end
            end
            e_mix = max(
                norm(@view(rep.sewing_matrices[target_free, frozen, op, k])),
                norm(@view(rep.sewing_matrices[target_frozen, free, op, k])),
            )
            if e_mix > max_mix
                max_mix = e_mix
                if e_mix > worst_val
                    worst_kind, worst_val, worst_k, worst_op = :frozen_free_mix, e_mix, k, op
                end
            end
        end
        if !isempty(free)
            sewing_free = @view rep.sewing_matrices[target_free, free, op, k]
            e_free = norm(sewing_free' * sewing_free - I)
            if e_free > max_free
                max_free = e_free
                if e_free > worst_val
                    worst_kind, worst_val, worst_k, worst_op = :free, e_free, k, op
                end
            end
        end
    end
    return (; max_outer, max_frozen, max_free, max_mix, worst_kind, worst_val, worst_k, worst_op)
end

"""Clone a BandRepresentation and polar-clean active outer/frozen/free sewing subblocks."""
function _fast_polar_clean_window_representation(windows, rep)
    cleaned = copy(rep.sewing_matrices)
    nk = size(rep.kpoints_fractional, 1)
    for k in 1:nk, op in eachindex(rep.operations)
        target = rep.kpoint_map[op, k]
        outer, frozen, free = windows.outer[k], windows.frozen[k], windows.free[k]
        target_outer = windows.outer[target]
        target_frozen, target_free = windows.frozen[target], windows.free[target]
        if isempty(frozen)
            block = Matrix{ComplexF64}(@view cleaned[target_outer, outer, op, k])
            factor = svd(block)
            cleaned[target_outer, outer, op, k] .= factor.U * factor.Vt
        else
            f_block = Matrix{ComplexF64}(@view cleaned[target_frozen, frozen, op, k])
            f_factor = svd(f_block)
            cleaned[target_frozen, frozen, op, k] .= f_factor.U * f_factor.Vt
            cleaned[target_free, frozen, op, k] .= zero(ComplexF64)
            cleaned[target_frozen, free, op, k] .= zero(ComplexF64)
            if !isempty(free)
                u_block = Matrix{ComplexF64}(@view cleaned[target_free, free, op, k])
                u_factor = svd(u_block)
                cleaned[target_free, free, op, k] .= u_factor.U * u_factor.Vt
            end
        end
    end
    return SymmetryFoundation.BandRepresentation(
        rep.schema_version,
        rep.source_code,
        rep.spinor,
        rep.real_lattice,
        rep.reciprocal_lattice,
        rep.mp_grid,
        rep.kpoints_fractional,
        rep.energies_ev,
        rep.operations,
        rep.kpoint_map,
        rep.reciprocal_shifts,
        cleaned,
        rep.band_block_labels,
        rep.irreducible_indices,
        rep.full_to_irreducible,
        rep.full_to_operation;
        conventions = rep.conventions,
        input_sha256 = rep.input_sha256,
        input_definitions = rep.input_definitions,
    )
end

"""Certify star-constant windows and closed magnetic sewing on included bands only."""
function _fast_validate_sawf_windows(windows, sym::FastStarGauge; strict_trim_skew::Bool = true)
    rep = sym.representation
    nk, nb = size(rep.kpoints_fractional, 1), size(rep.sewing_matrices, 1)
    length(windows.outer) == length(windows.frozen) == length(windows.free) == nk ||
        throw(ArgumentError("SAWF window dimensions disagree with mesh"))
    nw = size(sym.conjugator, 1)
    for k in 1:nk
        r = sym.representative_for[k]
        outer, frozen, free = windows.outer[k], windows.frozen[k], windows.free[k]
        if !(outer == windows.outer[r] && frozen == windows.frozen[r])
            diff_outer = symdiff(outer, windows.outer[r])
            diff_frozen = symdiff(frozen, windows.frozen[r])
            throw(
                ArgumentError(
                    "SAWF outer/frozen windows break a k star at k=$k (representative r=$r; " *
                    "outer_diff=$diff_outer, frozen_diff=$diff_frozen); move dis_win/dis_froz " *
                    "boundaries away from star-degenerate band energies",
                ),
            )
        end
        all(b -> 1 <= b <= nb, outer) &&
        length(unique(outer)) == length(outer) &&
        length(unique(frozen)) == length(frozen) &&
        all(b -> b in outer, frozen) &&
        free == setdiff(outer, frozen) &&
        length(frozen) <= nw <= length(outer) ||
            throw(ArgumentError("invalid SAWF outer/frozen/free window partition"))
    end
    audit = _fast_window_sewing_audit(windows, rep)
    if audit.max_outer > sym.symmetry_tolerance
        edge_lo = first(windows.outer[audit.worst_k])
        edge_hi = last(windows.outer[audit.worst_k])
        e_lo = rep.energies_ev[edge_lo, audit.worst_k]
        e_hi = rep.energies_ev[edge_hi, audit.worst_k]
        throw(
            ArgumentError(
                "non-unitary SAWF outer sewing (max_residual=$(audit.max_outer) > " *
                "symmetry_tolerance=$(sym.symmetry_tolerance) at k=$(audit.worst_k), " *
                "op=$(audit.worst_op), outer_bands=$(edge_lo):$(edge_hi) [$(e_lo), $(e_hi)] eV; " *
                "adjust dis_win_min/max away from degenerate multiplets or pass " *
                "clean_window_sewing=true if residual is bounded finite-cutoff leakage from a wider BandRepresentation)",
            ),
        )
    end
    if audit.max_frozen > sym.symmetry_tolerance
        throw(
            ArgumentError(
                "non-unitary SAWF frozen sewing (max_residual=$(audit.max_frozen) > " *
                "symmetry_tolerance=$(sym.symmetry_tolerance) at k=$(audit.worst_k), op=$(audit.worst_op))",
            ),
        )
    end
    if audit.max_mix > sym.symmetry_tolerance
        throw(
            ArgumentError(
                "SAWF sewing mixes frozen and free bands (max_mixing=$(audit.max_mix) > " *
                "symmetry_tolerance=$(sym.symmetry_tolerance) at k=$(audit.worst_k), op=$(audit.worst_op))",
            ),
        )
    end
    if audit.max_free > sym.symmetry_tolerance
        throw(
            ArgumentError(
                "non-unitary SAWF free sewing (max_residual=$(audit.max_free) > " *
                "symmetry_tolerance=$(sym.symmetry_tolerance) at k=$(audit.worst_k), op=$(audit.worst_op))",
            ),
        )
    end
    if rep.spinor
        identity_rotation = Matrix{Int}(I, 3, 3)
        for (theta_op, operation) in enumerate(rep.operations)
            operation.antiunitary &&
            operation.rotation_fractional == identity_rotation &&
            maximum(
                abs,
                operation.translation_fractional .- round.(operation.translation_fractional),
            ) <= sym.symmetry_tolerance || continue
            for r in sym.representatives
                rep.kpoint_map[theta_op, r] == r || continue
                blocks = (windows.outer[r], windows.frozen[r], windows.free[r])
                all(block -> iseven(length(block)), blocks) ||
                    throw(ArgumentError("spinor TRIM windows must contain complete Kramers pairs"))
                strict_trim_skew || continue
                for block in blocks
                    isempty(block) && continue
                    sewing = @view rep.sewing_matrices[block, block, theta_op, r]
                    maximum(abs, sewing + transpose(sewing)) <= max(sym.symmetry_tolerance, 1e-8) ||
                        throw(ArgumentError("spinor TRIM sewing is not skew-symmetric"))
                end
            end
        end
    end
    return nothing
end

const _FAST_SEWING_MACHINE_TOL = 1.0e-13
const _FAST_SEWING_CLEAN_HARD_CAP = 1.0e-3

"""Validate SAWF windows and optionally polar-clean bounded subblock sewing leakage."""
function _fast_prepare_sawf_windows(
    input,
    windows,
    sym::FastStarGauge;
    clean_window_sewing::Bool = false,
    window_sewing_clean_tolerance::Real = 1.0e-4,
    strict_trim_skew::Bool = true,
    require_raw_closure::Bool = false,
)
    clean_tol = Float64(window_sewing_clean_tolerance)
    isfinite(clean_tol) && 0.0 < clean_tol <= _FAST_SEWING_CLEAN_HARD_CAP || throw(
        ArgumentError(
            "window_sewing_clean_tolerance must lie in (0, 1e-3] to avoid masking split multiplets",
        ),
    )
    rep = sym.representation
    nk, nb = size(rep.kpoints_fractional, 1), size(rep.sewing_matrices, 1)
    length(windows.outer) == length(windows.frozen) == length(windows.free) == nk ||
        throw(ArgumentError("SAWF window dimensions disagree with mesh"))
    nw = size(sym.conjugator, 1)
    for k in 1:nk
        r = sym.representative_for[k]
        outer, frozen, free = windows.outer[k], windows.frozen[k], windows.free[k]
        if !(outer == windows.outer[r] && frozen == windows.frozen[r])
            diff_outer = symdiff(outer, windows.outer[r])
            diff_frozen = symdiff(frozen, windows.frozen[r])
            prefix = require_raw_closure ? "COREPRESENTATION_BLOCK_NOT_CLOSED: " : ""
            throw(
                ArgumentError(
                    "$(prefix)SAWF outer/frozen windows break a k star at k=$k (representative r=$r; " *
                    "outer_diff=$diff_outer, frozen_diff=$diff_frozen); move dis_win/dis_froz " *
                    "boundaries away from star-degenerate band energies",
                ),
            )
        end
        all(b -> 1 <= b <= nb, outer) &&
        length(unique(outer)) == length(outer) &&
        length(unique(frozen)) == length(frozen) &&
        all(b -> b in outer, frozen) &&
        free == setdiff(outer, frozen) &&
        length(frozen) <= nw <= length(outer) ||
            throw(ArgumentError("invalid SAWF outer/frozen/free window partition"))
    end
    raw_audit = _fast_window_sewing_audit(windows, rep)
    raw_max = max(raw_audit.max_outer, raw_audit.max_frozen, raw_audit.max_free, raw_audit.max_mix)
    if require_raw_closure && raw_max > sym.symmetry_tolerance
        throw(
            ArgumentError(
                "COREPRESENTATION_BLOCK_NOT_CLOSED: PDWF SAWF outer/frozen masks truncate a symmetry representation or magnetic corepresentation block " *
                "(raw max_residual=$(raw_max) > symmetry_tolerance=$(sym.symmetry_tolerance) at " *
                "k=$(raw_audit.worst_k), op=$(raw_audit.worst_op), kind=$(raw_audit.worst_kind); " *
                "e_outer=$(raw_audit.max_outer), e_frozen=$(raw_audit.max_frozen), e_free=$(raw_audit.max_free), e_mix=$(raw_audit.max_mix)); " *
                "clean_window_sewing=true cannot override raw representation closure failure",
            ),
        )
    end
    if raw_max <= min(sym.symmetry_tolerance, _FAST_SEWING_MACHINE_TOL)
        _fast_validate_sawf_windows(windows, sym; strict_trim_skew)
        return sym,
        (;
            cleaned = false,
            max_raw_unitarity_error = raw_max,
            max_cleaned_unitarity_error = raw_max,
            max_cross_leakage = raw_audit.max_mix,
            worst_k = raw_audit.worst_k,
            worst_op = raw_audit.worst_op,
        )
    end
    if raw_max <= sym.symmetry_tolerance
        # Window already satisfies symmetry_tolerance, yet raw_max > 1e-13 can violate downstream
        # 1e-12 isometry or 1e-9/1e-10 frozen-containment frame gates when slicing a wider rep.
        _fast_validate_sawf_windows(windows, sym; strict_trim_skew)
        auto_clean_ceiling = min(
            sym.symmetry_tolerance,
            sym.covariance_tolerance,
            clean_tol,
            _FAST_SEWING_CLEAN_HARD_CAP,
        )
        optin_clean_ceiling = min(clean_tol, _FAST_SEWING_CLEAN_HARD_CAP)
        if !(
            raw_max <= auto_clean_ceiling ||
            (clean_window_sewing && raw_max <= optin_clean_ceiling)
        )
            edge_lo = first(windows.outer[raw_audit.worst_k])
            edge_hi = last(windows.outer[raw_audit.worst_k])
            e_lo = rep.energies_ev[edge_lo, raw_audit.worst_k]
            e_hi = rep.energies_ev[edge_hi, raw_audit.worst_k]
            throw(
                ArgumentError(
                    "SAWF window sewing subblock residual ($(raw_max)) at k=$(raw_audit.worst_k), " *
                    "op=$(raw_audit.worst_op), kind=$(raw_audit.worst_kind), " *
                    "outer_bands=$(edge_lo):$(edge_hi) [$(e_lo), $(e_hi)] eV exceeds " *
                    "auto-clean ceiling ($(auto_clean_ceiling)) and downstream frame invariants " *
                    "(1e-12 isometry / 1e-9 frozen); pass clean_window_sewing=true if bounded (<= $(optin_clean_ceiling)) " *
                    "or adjust dis_win_min/max and dis_froz_min/max",
                ),
            )
        end
    elseif !clean_window_sewing
        # Delegate to strict validator so callers receive full diagnostic context.
        _fast_validate_sawf_windows(windows, sym; strict_trim_skew)
    elseif raw_max > clean_tol
        edge_lo = first(windows.outer[raw_audit.worst_k])
        edge_hi = last(windows.outer[raw_audit.worst_k])
        e_lo = rep.energies_ev[edge_lo, raw_audit.worst_k]
        e_hi = rep.energies_ev[edge_hi, raw_audit.worst_k]
        throw(
            ArgumentError(
                "SAWF window sewing leakage ($(raw_max)) exceeds " *
                "window_sewing_clean_tolerance=$(clean_tol) at k=$(raw_audit.worst_k), " *
                "op=$(raw_audit.worst_op), kind=$(raw_audit.worst_kind), " *
                "outer_bands=$(edge_lo):$(edge_hi) [$(e_lo), $(e_hi)] eV; " *
                "window likely splits a degenerate multiplet — adjust dis_win_min/max or dis_froz_min/max",
            ),
        )
    end
    cleaned_rep = _fast_polar_clean_window_representation(windows, rep)
    cleaned_sym = _fast_star_gauge(
        input,
        cleaned_rep,
        sym.plan;
        symmetry_tolerance = sym.symmetry_tolerance,
        covariance_tolerance = sym.covariance_tolerance,
    )
    _fast_validate_sawf_windows(windows, cleaned_sym; strict_trim_skew)
    cleaned_audit = _fast_window_sewing_audit(windows, cleaned_rep)
    cleaned_max = max(
        cleaned_audit.max_outer,
        cleaned_audit.max_frozen,
        cleaned_audit.max_free,
        cleaned_audit.max_mix,
    )
    return cleaned_sym,
    (;
        cleaned = true,
        max_raw_unitarity_error = raw_max,
        max_cleaned_unitarity_error = cleaned_max,
        max_cross_leakage = raw_audit.max_mix,
        worst_k = raw_audit.worst_k,
        worst_op = raw_audit.worst_op,
    )
end

"""Subtract frozen characters from the target and reject impossible free representations."""
function _fast_sawf_free_characters(windows, sym::FastStarGauge)
    rep, plan = sym.representation, sym.plan
    characters = Vector{Vector{ComplexF64}}(undef, length(sym.representatives))
    for (ibz, r) in enumerate(sym.representatives)
        frozen = windows.frozen[r]
        values = ComplexF64[]
        for op in eachindex(rep.operations)
            rep.kpoint_map[op, r] == r && !rep.operations[op].antiunitary || continue
            frozen_sewing = @view rep.sewing_matrices[frozen, frozen, op, r]
            push!(
                values,
                LinearAlgebra.tr(target_representation(plan, rep, op, r)) -
                LinearAlgebra.tr(frozen_sewing),
            )
        end
        character_norm = sum(abs2, values) / length(values)
        multiplicity = round(character_norm)
        needed = size(sym.conjugator, 1) - length(frozen)
        isfinite(character_norm) &&
        multiplicity >= 0 &&
        abs(character_norm - multiplicity) <= max(1e-5, 100 * sym.symmetry_tolerance) &&
        (needed == 0 || multiplicity >= 1) ||
            throw(ArgumentError("SAWF free target has an invalid character norm"))
        characters[ibz] = values
    end
    return characters
end

# Retract a full-rank intertwiner without inventing missing representation components.
function _fast_sawf_polar(matrix, label)
    factor = svd(matrix)
    all(isfinite, factor.S) && !isempty(factor.S) && minimum(factor.S) > 1e-8 ||
        throw(ArgumentError("rank-deficient SAWF $label"))
    return factor.U * factor.Vt
end

"""Certify covariant Wannier frames without consulting excluded sewing rows or columns."""
function _fast_check_sawf_frames(frames, windows, sym::FastStarGauge)
    all(isfinite, frames) && _fast_isometry_error(frames) <= 1e-9 ||
        throw(ArgumentError("SAWF frame isometry error exceeds 1e-9"))
    _fast_outside_support_error(frames, windows.outer) == 0.0 ||
        throw(ArgumentError("SAWF frame leaves outer window"))
    _fast_frozen_residual(frames, windows.frozen) <= 1e-9 ||
        throw(ArgumentError("SAWF frame loses frozen bands"))
    _fast_frame_covariance_error(
        frames,
        sym.representation,
        sym.plan;
        outer_indices = windows.outer,
    ) <= sym.covariance_tolerance ||
        throw(ArgumentError("SAWF frame covariance error exceeds tolerance"))
    return nothing
end

"""Initialize covariant Wannier frames and an identical frozen/free-split SMV subspace."""
function _fast_initial_sawf_disentanglement_frames(
    amn,
    windows,
    sym::FastStarGauge;
    max_iter = 20,
    tol = 1e-12,
    strict_trim_skew::Bool = true,
)
    max_iter > 0 && isfinite(tol) && tol >= 0 ||
        throw(ArgumentError("invalid SAWF initialization iteration/tolerance controls"))
    _fast_validate_sawf_windows(windows, sym; strict_trim_skew)
    _fast_sawf_free_characters(windows, sym)
    rep, plan = sym.representation, sym.plan
    nb, nw, nk = size(amn.data)
    frames = zeros(ComplexF64, nb, nw, nk)
    z_frames = zeros(ComplexF64, nb, nw, nk)
    q_free = Vector{Matrix{ComplexF64}}(undef, nk)
    for r in sym.representatives
        outer, frozen, free = windows.outer[r], windows.frozen[r], windows.free[r]
        nf, needed = length(frozen), nw - length(frozen)
        little_group = [op for op in eachindex(rep.operations) if rep.kpoint_map[op, r] == r]
        if nf == 0
            current = Matrix{ComplexF64}(@view amn.data[outer, :, r])
            for iteration in 1:max_iter
                projected = zeros(ComplexF64, length(outer), nw)
                for op in little_group
                    sewing = @view rep.sewing_matrices[outer, outer, op, r]
                    projected .+=
                        sewing *
                        _fast_op_action(rep.operations[op].antiunitary, current) *
                        target_representation(plan, rep, op, r)'
                end
                projected ./= length(little_group)
                updated = _fast_sawf_polar(projected, "outer-window AMN")
                delta = norm(updated - current)
                current = updated
                delta <= tol && break
            end
            frames[outer, :, r] = current
            q_free[r] = current
        else
            embedding = zeros(ComplexF64, nw, nf)
            for op in little_group
                matrix = target_representation(plan, rep, op, r)
                sewing = @view rep.sewing_matrices[frozen, frozen, op, r]
                embedding .+=
                    matrix *
                    _fast_op_action(
                        rep.operations[op].antiunitary,
                        @view(amn.data[frozen, :, r])',
                    ) *
                    sewing'
            end
            embedding ./= length(little_group)
            w_frozen = _fast_sawf_polar(embedding, "frozen-window AMN")
            frames[frozen, :, r] = w_frozen'
            q_free[r] = zeros(ComplexF64, length(free), needed)
            if needed > 0
                complement = Matrix{ComplexF64}(I, nw, nw) - w_frozen * w_frozen'
                spectrum = LinearAlgebra.eigen(LinearAlgebra.Hermitian(complement))
                minimum(@view spectrum.values[(nf + 1):nw]) >= 1 - 1e-6 ||
                    throw(ArgumentError("invalid SAWF frozen target complement"))
                w_free = spectrum.vectors[:, (nf + 1):nw]
                projected = zeros(ComplexF64, length(free), nw)
                for op in little_group
                    sewing = @view rep.sewing_matrices[free, free, op, r]
                    matrix = target_representation(plan, rep, op, r)
                    projected .+=
                        sewing *
                        _fast_op_action(
                            rep.operations[op].antiunitary,
                            @view(amn.data[free, :, r])
                        ) *
                        matrix'
                end
                projected ./= length(little_group)
                q_free[r] = _fast_sawf_polar(projected * w_free, "free-window AMN")
                frames[free, :, r] = q_free[r] * w_free'
            end
        end
    end
    _fast_expand_sawf_frames!(frames, rep, plan; outer_indices = windows.outer)
    for k in 1:nk
        r = sym.representative_for[k]
        frozen, free = windows.frozen[k], windows.free[k]
        nf, needed = length(frozen), nw - length(frozen)
        for (column, band) in enumerate(frozen)
            z_frames[band, column, k] = 1.0
        end
        if needed > 0
            op = rep.full_to_operation[k]
            basis =
                k == r ? q_free[r] :
                rep.sewing_matrices[free, windows.free[r], op, r] *
                _fast_op_action(rep.operations[op].antiunitary, q_free[r])
            z_frames[free, (nf + 1):nw, k] = basis
        end
    end
    _fast_check_sawf_frames(frames, windows, sym)
    _fast_check_subspace(z_frames, windows)
    return (; frames, z_frames)
end

"""Precompute free-band star sewing and IBZ representation certificates for SMV."""
function _fast_sawf_disentanglement_workspace(z_frames, windows, mmn, stencil, sym::FastStarGauge)
    dw = _fast_disentanglement_workspace(z_frames, windows, mmn, stencil)
    rep = sym.representation
    nk, nw = size(z_frames, 3), size(z_frames, 2)
    star_free = Vector{Matrix{ComplexF64}}(undef, nk)
    for k in 1:nk
        r, op = sym.representative_for[k], rep.full_to_operation[k]
        star_free[k] = rep.sewing_matrices[windows.free[k], windows.free[r], op, r]
    end
    stab_free = Vector{Array{ComplexF64, 3}}(undef, length(sym.representatives))
    for (ibz, r) in enumerate(sym.representatives)
        little_group = [op for op in eachindex(rep.operations) if rep.kpoint_map[op, r] == r]
        stab_free[ibz] = rep.sewing_matrices[windows.free[r], windows.free[r], little_group, r]
    end
    max_nfree = maximum(length, windows.free)
    max_needed = maximum(frozen -> nw - length(frozen), windows.frozen)
    return FastSawfDisentanglementWorkspace(
        dw,
        star_free,
        stab_free,
        sym.stab_antiunitary,
        sym.stab_unitary_indices,
        _fast_sawf_free_characters(windows, sym),
        [
            zeros(ComplexF64, length(windows.free[r]), length(windows.free[r])) for
            r in sym.representatives
        ],
        [
            zeros(ComplexF64, length(windows.free[r]), length(windows.free[r])) for
            r in sym.representatives
        ],
        [
            zeros(ComplexF64, length(windows.free[r]), length(windows.free[r])) for
            r in sym.representatives
        ],
        zeros(ComplexF64, max_nfree, max_nfree),
        zeros(ComplexF64, max_nfree, max_nfree),
        zeros(ComplexF64, max_nfree, max_needed),
        zeros(ComplexF64, max_needed, max_needed),
        zeros(ComplexF64, max_nfree, max_needed),
        sym.symmetry_tolerance,
        max(1e-7, 100.0 * sym.symmetry_tolerance),
        max(1e-6, 100.0 * sqrt(Float64(max(1, max_needed))) * sym.symmetry_tolerance),
    )
end

# Average both triangles rather than choosing a side after symmetry GEMMs.
function _fast_sawf_hermitianize!(matrix)
    @inbounds for column in axes(matrix, 2)
        matrix[column, column] = real(matrix[column, column])
        for row in 1:(column - 1)
            value = 0.5 * (matrix[row, column] + conj(matrix[column, row]))
            matrix[row, column] = value
            matrix[column, row] = conj(value)
        end
    end
    return nothing
end

"""Pull full-BZ Z to IBZ, average over stabilizers, then damp in the same IBZ gauge."""
function _fast_sawf_symmetrize_z!(
    sw::FastSawfDisentanglementWorkspace,
    sym::FastStarGauge,
    z_mix_ratio::Float64,
    first_step::Bool,
)
    for matrix in sw.z_star
        fill!(matrix, zero(ComplexF64))
    end
    @inbounds for k in axes(sw.dw.frames, 3)
        ibz = sym.representation.full_to_irreducible[k]
        nfree = size(sw.star_free[k], 1)
        nfree == 0 && continue
        left = @view sw.z_scratch1[1:nfree, 1:nfree]
        right = @view sw.z_scratch2[1:nfree, 1:nfree]
        mul!(left, sw.dw.z_curr[k], sw.star_free[k])
        mul!(right, sw.star_free[k]', left)
        for column in 1:nfree, row in 1:nfree
            sw.z_star[ibz][row, column] +=
                sym.star_antiunitary[k] ? conj(right[row, column]) : right[row, column]
        end
    end
    @inbounds for ibz in eachindex(sym.representatives)
        z_star, z_sym = sw.z_star[ibz], sw.z_sym[ibz]
        nfree = size(z_star, 1)
        weight = inv(Float64(sym.counts[ibz]))
        for index in eachindex(z_star)
            z_star[index] *= weight
        end
        _fast_sawf_hermitianize!(z_star)
        fill!(z_sym, zero(ComplexF64))
        nfree == 0 && continue
        left = @view sw.z_scratch1[1:nfree, 1:nfree]
        right = @view sw.z_scratch2[1:nfree, 1:nfree]
        stabs = sw.stab_free[ibz]
        for j in axes(stabs, 3)
            matrix = @view stabs[:, :, j]
            mul!(left, z_star, matrix)
            mul!(right, matrix', left)
            for column in 1:nfree, row in 1:nfree
                z_sym[row, column] +=
                    sym.stab_antiunitary[ibz][j] ? conj(right[row, column]) : right[row, column]
            end
        end
        weight = inv(Float64(size(stabs, 3)))
        for index in eachindex(z_sym)
            z_sym[index] *= weight
        end
        _fast_sawf_hermitianize!(z_sym)
        if z_mix_ratio < 1.0
            previous = sw.z_prev_ibz[ibz]
            if first_step
                copyto!(previous, z_sym)
            else
                for index in eachindex(previous)
                    previous[index] =
                        z_mix_ratio * z_sym[index] + (1.0 - z_mix_ratio) * previous[index]
                end
            end
            copyto!(z_sym, previous)
            _fast_sawf_hermitianize!(z_sym)
        end
    end
    return nothing
end

"""Check both G-invariance and target characters using the same two compact GEMMs."""
function _fast_sawf_candidate_matches!(sw::FastSawfDisentanglementWorkspace, ibz, candidate)
    nfree, needed = size(candidate)
    left = @view sw.char_left[1:nfree, 1:needed]
    matrix = @view sw.char_mat[1:needed, 1:needed]
    stabs = sw.stab_free[ibz]
    cand_conj = @view sw.cand_conj[1:nfree, 1:needed]
    flags = sw.stab_antiunitary[ibz]
    if any(flags)
        @inbounds for column in 1:needed, row in 1:nfree
            cand_conj[row, column] = conj(candidate[row, column])
        end
    end
    u_idx = 0
    @inbounds for j in axes(stabs, 3)
        is_a = flags[j]
        if is_a
            mul!(left, @view(stabs[:, :, j]), cand_conj)
        else
            mul!(left, @view(stabs[:, :, j]), candidate)
        end
        mul!(matrix, candidate', left)
        trace_value, frob2 = zero(ComplexF64), 0.0
        for column in 1:needed, row in 1:needed
            value = matrix[row, column]
            frob2 += abs2(value)
            if !is_a && row == column
                trace_value += value
            end
        end
        abs(frob2 - needed) <= sw.invariance_tolerance || return false
        if !is_a
            u_idx += 1
            abs(trace_value - sw.target_free_chars[ibz][u_idx]) <= sw.character_tolerance ||
                return false
        end
    end
    return true
end

# Partition an ordered Hermitian spectrum without splitting a numerically degenerate cluster.
function _fast_sawf_spectral_clusters(values, tolerance)
    clusters = UnitRange{Int}[]
    first = 1
    for last in 1:length(values)
        if last == length(values) || abs(values[last + 1] - values[first]) > tolerance
            push!(clusters, first:last)
            first = last + 1
        end
    end
    return clusters
end

# Deterministic dense Hermitian probes have no random state or basis-vector preference ties.
function _fast_sawf_seed(dimension, probe)
    seed = zeros(ComplexF64, dimension, dimension)
    for column in 1:dimension
        seed[column, column] = sin((column + 1) * (probe + 0.37)) + column / dimension
        for row in 1:(column - 1)
            value = cis(0.71row * column + 0.23probe * (row + column)) / (1 + abs(row - column))
            seed[row, column], seed[column, row] = value, conj(value)
        end
    end
    return seed / max(1.0, norm(seed))
end

"""Refine a degenerate invariant eigenspace using deterministic Hermitian commutant probes."""
function _fast_sawf_refine_blocks!(blocks, basis, stabs, stab_anti, previous_projector, tolerance)
    dimension = size(basis, 2)
    if dimension > 1
        for probe in 1:16
            seed = previous_projector + 0.125 * _fast_sawf_seed(size(basis, 1), probe)
            averaged = zeros(ComplexF64, size(seed))
            for j in axes(stabs, 3)
                matrix = @view stabs[:, :, j]
                rot = matrix' * seed * matrix
                averaged .+= stab_anti[j] ? conj(rot) : rot
            end
            averaged ./= size(stabs, 3)
            restricted = basis' * averaged * basis
            _fast_sawf_hermitianize!(restricted)
            spectrum = LinearAlgebra.eigen(LinearAlgebra.Hermitian(restricted))
            clusters = _fast_sawf_spectral_clusters(spectrum.values, tolerance)
            length(clusters) == 1 && continue
            for cluster in reverse(clusters)
                refined = basis * spectrum.vectors[:, cluster]
                _fast_sawf_refine_blocks!(
                    blocks,
                    refined,
                    stabs,
                    stab_anti,
                    previous_projector,
                    tolerance,
                )
            end
            return nothing
        end
    end
    push!(blocks, basis)
    return nothing
end

"""Select the highest-scoring target-character sum of invariant blocks, within 4096 states."""
function _fast_sawf_fallback_subspace!(sw, sym, ibz, r, eig_vectors, eig_values)
    dw, stabs = sw.dw, sw.stab_free[ibz]
    nfree, needed = size(dw.f_free[r])
    maxabs = maximum(abs, eig_values)
    cluster_tolerance = max(1e-7, 1e-7 * max(1.0, maxabs), 100 * sym.symmetry_tolerance)
    clusters = _fast_sawf_spectral_clusters(eig_values, cluster_tolerance)
    previous_projector = dw.f_free[r] * dw.f_free[r]'
    blocks = Matrix{ComplexF64}[]
    # Spectral clusters enter in descending mean eigenvalue order.
    for cluster in reverse(clusters)
        _fast_sawf_refine_blocks!(
            blocks,
            Matrix{ComplexF64}(@view eig_vectors[:, cluster]),
            stabs,
            sw.stab_antiunitary[ibz],
            previous_projector,
            max(1e-9, 10 * sym.symmetry_tolerance),
        )
    end
    dimensions = [size(block, 2) for block in blocks]
    scores = [real(LinearAlgebra.tr(block' * sw.z_sym[ibz] * block)) for block in blocks]
    characters = [
        [
            LinearAlgebra.tr(block' * @view(stabs[:, :, j]) * block) for
            j in sw.stab_unitary_indices[ibz]
        ] for block in blocks
    ]
    # Exact dimension-only suffix optimization supplies an admissible search bound.
    count = length(blocks)
    bound = fill(-Inf, count + 1, needed + 1)
    bound[count + 1, 1] = 0.0
    for index in count:-1:1, remaining in 0:needed
        bound[index, remaining + 1] = bound[index + 1, remaining + 1]
        if dimensions[index] <= remaining
            bound[index, remaining + 1] = max(
                bound[index, remaining + 1],
                scores[index] + bound[index + 1, remaining - dimensions[index] + 1],
            )
        end
    end
    initial = (;
        index = 1,
        remaining = needed,
        score = 0.0,
        upper = bound[1, needed + 1],
        characters = zeros(ComplexF64, length(sw.stab_unitary_indices[ibz])),
        chosen = Int[],
    )
    frontier = [initial]
    states = 0
    while !isempty(frontier) && states < 4096
        best = 1
        for index in 2:length(frontier)
            frontier[index].upper > frontier[best].upper && (best = index)
        end
        state = frontier[best]
        deleteat!(frontier, best)
        states += 1
        isfinite(state.upper) || continue
        if state.remaining == 0
            maximum(abs, state.characters - sw.target_free_chars[ibz]) <= sw.character_tolerance ||
                continue
            selected = hcat((blocks[index] for index in state.chosen)...)
            _fast_sawf_candidate_matches!(sw, ibz, selected) || continue
            copyto!(dw.f_free[r], selected)
            return nothing
        end
        index = state.index
        index > count && continue
        # Take before skip makes score ties deterministic and preserves spectral order.
        if dimensions[index] <= state.remaining
            remaining = state.remaining - dimensions[index]
            score = state.score + scores[index]
            push!(
                frontier,
                (;
                    index = index + 1,
                    remaining,
                    score,
                    upper = score + bound[index + 1, remaining + 1],
                    characters = state.characters + characters[index],
                    chosen = [state.chosen; index],
                ),
            )
        end
        push!(
            frontier,
            (;
                index = index + 1,
                remaining = state.remaining,
                score = state.score,
                upper = state.score + bound[index + 1, state.remaining + 1],
                characters = state.characters,
                chosen = state.chosen,
            ),
        )
    end
    throw(ArgumentError("SAWF target-character subspace not found within 4096 search states"))
end

"""Advance IBZ SMV subspaces with invariant/character checks, then expand exact split frames."""
function _fast_sawf_disentangle_step!(
    sw::FastSawfDisentanglementWorkspace,
    sym::FastStarGauge,
    z_mix_ratio::Float64,
    first_step::Bool,
)
    _fast_sawf_symmetrize_z!(sw, sym, z_mix_ratio, first_step)
    dw = sw.dw
    for (ibz, r) in enumerate(sym.representatives)
        nfree, needed = size(dw.f_free[r])
        needed == 0 && continue
        if nfree == needed
            @inbounds for column in 1:needed, row in 1:nfree
                dw.f_free[r][row, column] = row == column
            end
            _fast_sawf_candidate_matches!(sw, ibz, dw.f_free[r]) ||
                throw(ArgumentError("SAWF full free block does not match target characters"))
        else
            eig_vectors = @view dw.eig_buf[1:nfree, 1:nfree]
            copyto!(eig_vectors, sw.z_sym[ibz])
            eig_values = @view dw.eig_vals[1:nfree]
            _fast_heev!(
                eig_vectors,
                eig_values,
                dw.heev_work,
                dw.heev_rwork,
                dw.heev_lwork,
                dw.heev_info,
            )
            candidate = @view eig_vectors[:, (nfree - needed + 1):nfree]
            if _fast_sawf_candidate_matches!(sw, ibz, candidate)
                @inbounds for column in 1:needed, row in 1:nfree
                    dw.f_free[r][row, column] = candidate[row, column]
                end
            else
                _fast_sawf_fallback_subspace!(sw, sym, ibz, r, eig_vectors, eig_values)
            end
        end
    end
    fill!(dw.trial_frames, zero(ComplexF64))
    nw = size(dw.frames, 2)
    for k in axes(dw.frames, 3)
        r = sym.representative_for[k]
        frozen, free = dw.frozen[k], dw.free[k]
        nf, needed = length(frozen), nw - length(frozen)
        @inbounds for column in 1:nf
            dw.trial_frames[frozen[column], column, k] = 1.0
        end
        if needed > 0
            if k != r
                if sym.star_antiunitary[k]
                    nfree = size(dw.f_free[r], 1)
                    cand_conj = @view sw.cand_conj[1:nfree, 1:needed]
                    @inbounds for column in 1:needed, row in 1:nfree
                        cand_conj[row, column] = conj(dw.f_free[r][row, column])
                    end
                    mul!(dw.f_free[k], sw.star_free[k], cand_conj)
                else
                    mul!(dw.f_free[k], sw.star_free[k], dw.f_free[r])
                end
            end
            @inbounds for column in 1:needed, row in eachindex(free)
                dw.trial_frames[free[row], nf + column, k] = dw.f_free[k][row, column]
            end
        end
    end
    copyto!(dw.frames, dw.trial_frames)
    return nothing
end

"""Run symmetry-constrained SMV with B1 invariant spread and identical relative stopping."""
function _fast_sawf_disentangle!(
    sw,
    mmn,
    stencil,
    sym,
    dis_num_iter,
    dis_conv_tol,
    dis_conv_window,
    z_mix_ratio,
)
    omega_i_0 = _fast_assemble_z_and_omega_i!(sw.dw, mmn, stencil)
    history = Float64[omega_i_0]
    sizehint!(history, dis_num_iter + 1)
    z_steps = 0
    z_converged = dis_num_iter == 0
    for step in 1:dis_num_iter
        _fast_sawf_disentangle_step!(sw, sym, z_mix_ratio, step == 1)
        z_steps += 1
        push!(history, _fast_assemble_z_and_omega_i!(sw.dw, mmn, stencil))
        if dis_conv_window > 0 &&
           WannierContracts.wannier_stage_stability(history, dis_conv_tol; relative = true) >=
           dis_conv_window
            z_converged = true
            break
        end
    end
    return (;
        z_steps,
        z_converged,
        z_initial_omega_i = omega_i_0,
        z_final_omega_i = last(history),
        z_history = history,
    )
end

# Project a subspace-coordinate seed into Hom(D, L_sub) with unit group normalization.
function _fast_sawf_intertwiner(seed, subspace_actions, target_actions, antiunitary)
    projected = zeros(ComplexF64, size(seed))
    for j in eachindex(subspace_actions)
        projected .+=
            subspace_actions[j] * _fast_op_action(antiunitary[j], seed) * target_actions[j]'
    end
    return projected / length(subspace_actions)
end

"""Complete only null AMN blocks with reference/seeded intertwiners inside a sealed subspace."""
function _fast_sawf_complete_intertwiner(overlap, subspace_actions, targets, antiunitary, reference)
    factor = svd(overlap)
    all(isfinite, factor.S) || throw(ArgumentError("nonfinite SAWF subspace AMN"))
    rank = count(>(1e-8), factor.S)
    nw = size(overlap, 1)
    rank == nw && return factor.U * factor.Vt
    left_null = factor.U[:, (rank + 1):nw]
    right_null = factor.V[:, (rank + 1):nw]
    partial = factor.U[:, 1:rank] * factor.Vt[1:rank, :]
    accumulated = zeros(ComplexF64, nw - rank, nw - rank)
    for probe in 0:16
        if probe == 0
            reference === nothing && continue
            seed = reference
        else
            # Complex, nonsymmetric probes also connect inequivalent coordinate bases.
            seed = [
                cis(0.31row * column + 0.17probe * row + 0.53probe * column) +
                (row == column ? sin(row + probe) : 0.0) for row in 1:nw, column in 1:nw
            ]
        end
        projected = _fast_sawf_intertwiner(seed, subspace_actions, targets, antiunitary)
        residual = left_null' * projected * right_null
        scale = norm(residual)
        isfinite(scale) && scale > 1e-12 || continue
        residual ./= scale
        # Accumulation permits several rank-deficient probes to complete distinct irreps.
        accumulated .+= residual / (probe + 1)
        completion = svd(accumulated)
        minimum(completion.S) > 1e-8 || continue
        return partial + left_null * (completion.U * completion.Vt) * right_null'
    end
    throw(ArgumentError("rank-deficient SAWF sealed-subspace intertwiner completion"))
end

"""Align the sealed Z subspace covariantly to D, preserving its projector and frozen bands."""
function _fast_extract_and_align_sawf_subspace!(
    frames,
    amn,
    windows,
    sym::FastStarGauge;
    reference_frames = nothing,
)
    rep, plan = sym.representation, sym.plan
    for r in sym.representatives
        outer = windows.outer[r]
        subspace = Matrix{ComplexF64}(@view frames[outer, :, r])
        subspace_actions, targets = Matrix{ComplexF64}[], Matrix{ComplexF64}[]
        antiunitary = BitVector()
        for op in eachindex(rep.operations)
            rep.kpoint_map[op, r] == r || continue
            sewing = @view rep.sewing_matrices[outer, outer, op, r]
            is_a = rep.operations[op].antiunitary
            push!(subspace_actions, subspace' * sewing * _fast_op_action(is_a, subspace))
            push!(antiunitary, is_a)
            push!(targets, target_representation(plan, rep, op, r))
        end
        overlap = subspace' * @view(amn.data[outer, :, r])
        averaged = _fast_sawf_intertwiner(overlap, subspace_actions, targets, antiunitary)
        reference =
            reference_frames === nothing ? nothing :
            subspace' * @view(reference_frames[outer, :, r])
        rotation = _fast_sawf_complete_intertwiner(
            averaged,
            subspace_actions,
            targets,
            antiunitary,
            reference,
        )
        for polish in 1:3
            projected = _fast_sawf_intertwiner(rotation, subspace_actions, targets, antiunitary)
            updated = _fast_sawf_polar(projected, "sealed-subspace polar polish")
            delta = norm(updated - rotation)
            rotation = updated
            delta <= 1e-13 && break
        end
        fill!(@view(frames[:, :, r]), zero(ComplexF64))
        frames[outer, :, r] = subspace * rotation
    end
    _fast_expand_sawf_frames!(frames, rep, plan; outer_indices = windows.outer)
    _fast_check_sawf_frames(frames, windows, sym)
    return nothing
end

"""Return Cartesian trial centers in the supplied projection basis order."""
function _fast_initial_sawf_centers(
    basis::WannierProjection.WannierProjectionBasis,
    rep::SymmetryFoundation.BandRepresentation,
)
    centers = zeros(Float64, basis.num_wannier, 3)
    for block in basis.blocks, center in axes(block.positions_fractional, 2)
        cartesian = transpose(@view(block.positions_fractional[:, center])) * rep.real_lattice
        for wannier in @view block.indices[:, center]
            centers[wannier, :] .= vec(cartesian)
        end
    end
    return centers
end

"""Project a square matrix to its anti-Hermitian part without heap storage."""
function _fast_antihermitian!(matrix)
    @inbounds for column in axes(matrix, 2)
        matrix[column, column] = ComplexF64(0, imag(matrix[column, column]))
        for row in 1:(column - 1)
            value = 0.5 * (matrix[row, column] - conj(matrix[column, row]))
            matrix[row, column] = value
            matrix[column, row] = -conj(value)
        end
    end
    return nothing
end

"""Finish unconstrained centers and spreads in the original accumulation order."""
function _fast_finalize_objective!(w, ::FastUnconstrainedGauge)
    @inbounds for orbital in eachindex(w.spreads)
        square = 0.0
        for axis in 1:3
            delta = w.center_delta[orbital, axis]
            w.centers[orbital, axis] = w.phase_reference[orbital, axis] + delta
            square += delta * delta
        end
        w.spreads[orbital] = w.spread_raw[orbital] - square
    end
    return nothing
end

"""Apply precomputed affine center and scalar spread group averages without temporaries."""
function _fast_finalize_objective!(w, sym::FastStarGauge)
    @inbounds for index in eachindex(w.center_raw)
        w.center_raw[index] = w.phase_reference[index] + w.center_delta[index]
    end
    @inbounds for row in eachindex(w.centers)
        value = sym.center_offset[row]
        for column in eachindex(w.center_raw)
            value += sym.center_linear[row, column] * w.center_raw[column]
        end
        w.centers[row] = value
        w.center_delta[row] = value - w.phase_reference[row]
    end
    @inbounds for orbital in eachindex(w.spread_raw)
        square = 0.0
        for axis in 1:3
            square += w.center_delta[orbital, axis]^2
        end
        w.spread_raw[orbital] -= square
    end
    mul!(w.spreads, sym.spread_linear, w.spread_raw)
    return nothing
end

"""Keep the original unconstrained in-place anti-Hermitian gradient projection."""
function _fast_project_gradient!(w, ::FastUnconstrainedGauge)
    for k in axes(w.gradient, 3)
        _fast_antihermitian!(@view w.gradient[:, :, k])
    end
    return nothing
end

"""Pull gradients to IBZ, project over stabilizers and expand the constrained generators."""
function _fast_project_gradient!(w, sym::FastStarGauge)
    fill!(w.star_sum, 0)
    nw = size(w.gradient, 1)
    @inbounds for k in axes(w.gradient, 3)
        r = sym.representative_for[k]
        matrix = @view sym.conjugator[:, :, k]
        mul!(w.left, matrix', @view(w.gradient[:, :, k]))
        mul!(w.right, w.left, matrix)
        for column in 1:nw, row in 1:nw
            w.star_sum[row, column, r] +=
                sym.star_antiunitary[k] ? conj(w.right[row, column]) : w.right[row, column]
        end
    end
    @inbounds for (ibz, r) in enumerate(sym.representatives)
        weight = inv(Float64(sym.counts[ibz]))
        for column in 1:nw, row in 1:nw
            w.star_sum[row, column, r] *= weight
        end
        stabs = sym.stabilizers[ibz]
        fill!(@view(w.gradient[:, :, r]), 0)
        for s in axes(stabs, 3)
            matrix = @view stabs[:, :, s]
            mul!(w.left, matrix', @view(w.star_sum[:, :, r]))
            mul!(w.right, w.left, matrix)
            for column in 1:nw, row in 1:nw
                w.gradient[row, column, r] +=
                    sym.stab_antiunitary[ibz][s] ? conj(w.right[row, column]) : w.right[row, column]
            end
        end
        weight = inv(Float64(size(stabs, 3)))
        for column in 1:nw, row in 1:nw
            w.gradient[row, column, r] *= weight
        end
        _fast_antihermitian!(@view w.gradient[:, :, r])
        copyto!(@view(w.star_sum[:, :, r]), @view(w.gradient[:, :, r]))
    end
    for k in axes(w.gradient, 3)
        r = sym.representative_for[k]
        matrix = @view sym.conjugator[:, :, k]
        if sym.star_antiunitary[k]
            @inbounds for column in 1:nw, row in 1:nw
                w.right[row, column] = conj(w.star_sum[row, column, r])
            end
            mul!(w.left, matrix, w.right)
        else
            mul!(w.left, matrix, @view(w.star_sum[:, :, r]))
        end
        mul!(@view(w.gradient[:, :, k]), w.left, matrix')
        _fast_antihermitian!(@view w.gradient[:, :, k])
    end
    return nothing
end
