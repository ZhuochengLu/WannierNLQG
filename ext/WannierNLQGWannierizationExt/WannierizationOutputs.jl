# Resolve the neutral, fixed sibling output names from a requested checkpoint.
function _wannierization_output_paths(config::WannierizationConfig)
    checkpoint=config.checkpoint.checkpoint_hdf5
    model=config.output.model_file
    model===nothing && checkpoint===nothing && return nothing
    if model===nothing
        endswith(checkpoint, ".wannierization.h5") ||
            throw(ArgumentError("checkpoint must end with .wannierization.h5"))
        model=checkpoint[1:(end - length(".wannierization.h5"))]*".h5"
    end
    model=abspath(model);
    endswith(model, ".h5") || throw(ArgumentError("output.model_file must end with .h5"))
    stem=model[1:(end - 3)]
    return (
        checkpoint = checkpoint,
        validated = nothing,
        log = stem*".out",
        packed = model,
        wannier = stem*"_tb.dat",
        tb_symmetry_json = nothing,
        report = stem*".json",
    )
end

# Keep the explicit checkpoint API while giving its sibling model the current filenames.
function _wannierization_output_paths(checkpoint::AbstractString)
    endswith(checkpoint, ".wannierization.h5") ||
        throw(ArgumentError("checkpoint must end with .wannierization.h5"))
    stem=abspath(checkpoint)[1:(end - length(".wannierization.h5"))]
    return (
        checkpoint = abspath(checkpoint),
        validated = nothing,
        log = stem*".out",
        packed = stem*".h5",
        wannier = stem*"_tb.dat",
        tb_symmetry_json = nothing,
        report = stem*".json",
    )
end

# Render absent report values explicitly instead of silently printing `nothing`.
_report_value(value) = value === nothing ? "NOT_AVAILABLE" : string(value)

# Display paths only; never change the paths used by readers or checkpoint writers.
function _report_path(path, root)
    path === nothing && return "NOT_WRITTEN"
    isempty(string(path)) && return "NOT_WRITTEN"
    relative = relpath(abspath(path), abspath(root))
    return relative == ".." || startswith(relative, "../") ? "<external>/$(basename(path))" :
           replace(relative, '\\' => '/')
end

# Publish every original diagnostic atomically as one JSON record per line.
function _write_diagnostic_records(path, diagnostics)
    temporary, stream = mktemp(dirname(path); cleanup = false)
    try
        for (index, diagnostic) in enumerate(diagnostics)
            JSON3.write(
                stream,
                (
                    record = index,
                    severity = String(diagnostic.severity),
                    code = String(diagnostic.code),
                    message = diagnostic.message,
                    context = diagnostic.context,
                ),
            )
            println(stream)
        end
        close(stream)
        mv(temporary, path; force = true)
    finally
        isopen(stream) && close(stream)
        isfile(temporary) && rm(temporary; force = true)
    end
    return path
end

# Group presentation records by severity and code without modifying their audit payloads.
function _diagnostic_groups(diagnostics)
    groups = Dict{Tuple{Symbol, Symbol}, Vector{WannierizationDiagnostic}}()
    for diagnostic in diagnostics
        push!(
            get!(groups, (diagnostic.severity, diagnostic.code), WannierizationDiagnostic[]),
            diagnostic,
        )
    end
    return sort!(
        collect(groups);
        by = entry ->
            (findfirst(==(first(entry)[1]), (:error, :warning, :info)), String(first(entry)[2])),
    )
end

# Summarize repeated INFO records while retaining warning messages and failed gates.
function _write_diagnostic_summary(io, groups)
    for ((severity, code), records) in groups
        iterations = sort!(
            unique([
                n for d in records for
                n in (tryparse(Int, get(d.context, "iteration", "")),) if n !== nothing
            ]),
        )
        span = isempty(iterations) ? "" : ", iterations=$(first(iterations))-$(last(iterations))"
        println(io, uppercase(String(severity)), "  ", code, "  count=", length(records), span)
        important =
            severity != :info ||
            any(d -> get(d.context, "gate_result", get(d.context, "result", "")) == "FAIL", records)
        selected = important ? records : records[1:1]
        for message in unique([d.message for d in selected])
            println(io, "  ", message)
        end
        for d in records
            get(d.context, "gate_result", get(d.context, "result", "")) == "FAIL" || continue
            println(
                io,
                "  gate_result=FAIL",
                haskey(d.context, "iteration") ? " iteration=$(d.context["iteration"])" : "",
            )
        end
    end
end

const _TB_REPORT_LABELS = Dict(
    "hamiltonian_covariance_relative_max" => ("Hamiltonian", "Covariance", "1"),
    "hamiltonian_hermiticity_max_ev" => ("Hamiltonian", "Hermiticity", "eV"),
    "hamiltonian_projection_idempotence_max_ev" =>
        ("Hamiltonian", "Projection idempotence", "eV"),
    "centerless_position_covariance_relative_max" => ("Position", "Centerless covariance", "1"),
    "position_hermiticity_max_angstrom" => ("Position", "Hermiticity", "Å"),
    "centerless_position_projection_idempotence_max_angstrom" =>
        ("Position", "Projection idempotence", "Å"),
    "kstar_spectral_residual_ev" => ("Spectral", "k-star residual", "eV"),
    "wcc_symmetry_orbit_residual_angstrom" => ("Centers", "WCC orbit residual", "Å"),
)
# Limit human-readable values to three significant digits; preserve absent measurements.
_report_number(value) = value === nothing ? "N/A" : @sprintf("%.2e", value)
# Compute display ratios only when a finite positive limit is available.
_metric_ratio(metric) =
    metric.value === nothing || metric.threshold === nothing || metric.threshold == 0 ? nothing :
    metric.value / metric.threshold
# Report recorded qualification boundaries without inferring full-space eligibility.
function _write_tb_scope(io, summary; omit_unavailable::Bool = false)
    for key in (
        "qualification_scope",
        "target_anchor",
        "target_scope_production_eligible",
        "scoped_production_eligible",
        "global_production_eligible",
    )
        value = get(summary, key, "NOT_RECORDED")
        omit_unavailable && value in ("NOT_APPLICABLE", "NOT_RECORDED", "NOT_RUN") && continue
        println(io, key, " = ", value)
    end
end

# Render typed TB qualification metrics without changing their scientific status or precision.
function _write_tb_report(io, qualification; measured_only::Bool = false, compact::Bool = false)
    metrics = sort!(
        [
            metric for metric in qualification.metrics if
            !measured_only || (metric.value !== nothing && isfinite(metric.value))
        ];
        by = m -> begin
            category, label, _ = get(_TB_REPORT_LABELS, m.name, ("Other", m.name, "?"))
            (
                something(
                    findfirst(
                        ==(category),
                        ("Hamiltonian", "Position", "Spectral", "Centers", "Other"),
                    ),
                    5,
                ),
                label,
            )
        end,
    )
    if !compact
        println(
            io,
            "Result: $(qualification.overall) ($(count(m -> m.status == "PASS", metrics))/$(length(metrics)) checks PASS)",
        )
        ratios = [(something(_metric_ratio(m)), m) for m in metrics if _metric_ratio(m) !== nothing]
        if !isempty(ratios)
            ratio, metric = last(sort!(ratios; by = first))
            println(
                io,
                "Largest value/limit: ",
                @sprintf("%.3g", ratio),
                " [",
                get(_TB_REPORT_LABELS, metric.name, ("Other", metric.name, "?"))[2],
                "]",
            )
        end
        println(
            io,
            "Note: symmetry PASS does not imply Wannierization convergence or production eligibility.",
        )
    end
    if compact
        @printf(
            io,
            "%-12s %-24s %12s %12s %-4s %s\n",
            "Category",
            "Check",
            "Value",
            "Limit",
            "Unit",
            "Status"
        )
    else
        @printf(
            io,
            "%-12s %-24s %-9s %-9s %-4s %-7s %s\n",
            "Category",
            "Check",
            "Value",
            "Limit",
            "Unit",
            "Ratio",
            "Status"
        )
    end
    for metric in metrics
        category, label, unit = get(_TB_REPORT_LABELS, metric.name, ("Other", metric.name, "?"))
        ratio = _metric_ratio(metric)
        ratio_text =
            ratio === nothing ? "N/A" : 0 < ratio < 0.001 ? "<0.001" : @sprintf("%.3f", ratio)
        if compact
            characters = collect(label)
            label_lines = [
                String(characters[i:min(i + 23, length(characters))]) for
                i in 1:24:length(characters)
            ]
            @printf(
                io,
                "%-12s %-24s %12s %12s %-4s %s\n",
                category,
                first(label_lines),
                _report_number(metric.value),
                _report_number(metric.threshold),
                unit,
                metric.status
            )
            for continuation in label_lines[2:end]
                @printf(io, "%-12s %-24s\n", "", continuation)
            end
        else
            @printf(
                io,
                "%-12s %-24s %-9s %-9s %-4s %-7s %s\n",
                category,
                label,
                _report_number(metric.value),
                _report_number(metric.threshold),
                unit,
                ratio_text,
                metric.status
            )
        end
        compact ||
            metric.status == "PASS" ||
            isempty(metric.reason) ||
            println(io, "  reason: ", metric.reason)
    end
    if !compact
        println(io, "\nDefinitions:")
        for (index, metric) in enumerate(metrics)
            println(
                io,
                "[$index] ",
                get(_TB_REPORT_LABELS, metric.name, ("Other", metric.name, "?"))[2],
            )
            line = "  "
            for word in split(metric.convention)
                if length(line) + length(word) > 92
                    println(io, line)
                    line = "  "
                end
                line *= word * " "
            end
            println(io, rstrip(line))
        end
    end
end

# Write a file through a sibling temporary path and replace it only after close.
function _atomic_wannier_tb(
    filename,
    model;
    comment,
    byte_sink = nothing,
    return_receipt::Bool = false,
)
    path = abspath(filename)
    mkpath(dirname(path))
    temporary, io = mktemp(dirname(path); cleanup = false)
    close(io)
    completed = false
    local receipt
    try
        receipt = write_wannier_tb(
            temporary,
            model;
            comment,
            overwrite = true,
            byte_sink,
            return_receipt = true,
        )
        IO.atomic_file_replace(temporary, path)
        completed = true
    finally
        !completed && isfile(temporary) && rm(temporary; force = true)
    end
    return return_receipt ? (; path, bytes = receipt.bytes) : path
end

# Build the exact Hamiltonian/position inventory expected by Packed HDF5 v5.
function _tb_operators(model)
    return Dict(
        Core.REAL_SPACE_HAMILTONIAN => Core.RealSpaceOperator(
            Core.RealSpaceOperatorSymmetrySpec(Core.REAL_SPACE_HAMILTONIAN, 0, 1, 1),
            model.r_vectors,
            model.hamiltonian_r,
        ),
        Core.REAL_SPACE_POSITION => Core.RealSpaceOperator(
            Core.RealSpaceOperatorSymmetrySpec(Core.REAL_SPACE_POSITION, 1, -1, 1),
            model.r_vectors,
            model.position_r,
        ),
    )
end

# Derive the Convention-II centers serialized in the position home cell.
function _tb_centers(model)
    home =
        only(findall(index -> all(iszero, @view(model.r_vectors[:, index])), 1:model.num_r_vectors))
    centers = zeros(Float64, model.num_orbitals, 3)
    for wf in 1:model.num_orbitals, direction in 1:3
        centers[wf, direction] = real(model.position_r[wf, wf, direction, home])
    end
    return centers
end

# Validate R/-R adjoint closure for one R-last matrix or Cartesian matrix field.
function _real_space_hermiticity_error(values, r_vectors)
    index = Dict(Tuple(r_vectors[:, position]) => position for position in axes(r_vectors, 2))
    length(index) == size(r_vectors, 2) || error("TB R-vector support contains duplicates")
    maximum_error = 0.0
    for position in axes(r_vectors, 2)
        partner = get(index, Tuple(-r_vectors[:, position]), nothing)
        partner === nothing && error("TB R-vector support is not closed under R -> -R")
        if ndims(values) == 3
            maximum_error = max(
                maximum_error,
                maximum(abs, @view(values[:, :, position]) - @view(values[:, :, partner])'),
            )
        else
            for direction in axes(values, 3)
                maximum_error = max(
                    maximum_error,
                    maximum(
                        abs,
                        @view(values[:, :, direction, position]) -
                        @view(values[:, :, direction, partner])',
                    ),
                )
            end
        end
    end
    return maximum_error
end

# Export the exact retained accepted state. Finite residuals are measurements;
# ordinary export does not apply a second polar repair or change its subspace.
function _prepare_wannierization_tb_state(result, config::WannierizationConfig)
    result.restart_state === nothing && return result, "NO_VALID_STATE", Inf, Inf, false
    all(isfinite, result.v_matrix) || return result, "NO_VALID_STATE", Inf, Inf, false
    restart = something(result.restart_state)
    projector_drift = 0.0
    if restart.fixed_subspace_projectors !== nothing || restart.fixed_subspace_frames !== nothing
        restart.fixed_subspace_projectors !== nothing &&
        restart.fixed_subspace_frames !== nothing ||
            throw(ArgumentError("sealed fixed-subspace checkpoint state is incomplete"))
        size(something(restart.fixed_subspace_projectors), 3) == size(result.v_matrix, 3) ||
            throw(ArgumentError("sealed fixed-subspace mesh disagrees with the accepted frame"))
        projector_drift = maximum(
            norm(
                @view(result.v_matrix[:, :, kpoint]) * @view(result.v_matrix[:, :, kpoint])' -
                @view(something(restart.fixed_subspace_projectors)[:, :, kpoint]),
            ) for kpoint in axes(result.v_matrix, 3)
        )
        isfinite(projector_drift) ||
            throw(ArgumentError("FATAL_INTEGRITY: nonfinite fixed projector drift"))
    end
    num_wannier = size(result.v_matrix, 2)
    identity = Matrix{ComplexF64}(I, num_wannier, num_wannier)
    isometry_before = maximum(
        maximum(
            abs,
            @view(result.v_matrix[:, :, kpoint])' * @view(result.v_matrix[:, :, kpoint]) - identity;
            init = 0.0,
        ) for kpoint in axes(result.v_matrix, 3)
    )
    frozen = _summary_residual(result.input_summary, "hard_gate_frozen")
    isfinite(isometry_before) && isfinite(frozen) ||
        throw(ArgumentError("FATAL_INTEGRITY: nonfinite accepted-state residual"))
    quality =
        max(isometry_before, frozen, projector_drift) > config.input.representation_tolerance ?
        "NUMERICAL_WARNING" : "PASS"
    return result, quality, isometry_before, isometry_before, false
end

const _STANDARD_LINE_SEARCH_CODES = (
    :SPREAD_INCREASE_BACKTRACKING_EXHAUSTED,
    :SPREAD_GRADIENT_LINE_SEARCH_FAILED,
    :LOCALIZATION_BACKTRACKING_EXHAUSTED,
    :LOCALIZATION_LINE_SEARCH_EXHAUSTED,
    :NON_DESCENT_LOCALIZATION_DIRECTION,
    :NONFINITE_LOCALIZATION_DIRECTION,
)

"""Read one finite-gate residual from a string-valued solver summary."""
function _summary_residual(summary, key)
    value = tryparse(Float64, get(summary, key, ""))
    return value === nothing ? Inf : something(value)
end

# Recognize measured construction-quality failures, not names containing error keywords.
function _standard_construction_quality_error(diagnostic::WannierizationDiagnostic)
    context = diagnostic.context
    code = diagnostic.code
    key =
        if code in (
            :MMN_STENCIL_COMPLETENESS_FAILED,
            :TARGET_SYMMETRY_TANGENT_RESIDUAL_FAILED,
            :SOLVER_TRIAL_COVARIANCE_FAILED,
            :SOLVER_TRIAL_TARGET_SYMMETRY_FAILED,
        )
            "value"
        elseif code == :EMPIRICAL_COVARIANCE_BUDGET_VACUOUS
            "maximum_group_law_residual"
        elseif code in (
            :REQUIRED_BLOCK_UNITARITY_FAILED,
            :ANTIUNITARY_GROUP_LAW_FAILED,
            :TARGET_REPRESENTATION_GROUP_LAW_FAILED,
            :THETA_SQUARED_FAILED,
            :ANTIUNITARY_PROJECTOR_COVARIANCE_FAILED,
            :KRAMERS_BLOCK_NOT_CLOSED,
            :COREPRESENTATION_BLOCK_NOT_CLOSED,
        )
            "maximum_error"
        else
            return false
        end
    residual = tryparse(Float64, get(context, key, ""))
    residual !== nothing && isfinite(residual) && residual >= 0.0 || return false
    # Non-finite numeric context never qualifies as a finite quality warning.
    for key in ("threshold", "tolerance", "strict_upper_bound")
        haskey(context, key) || continue
        number = tryparse(Float64, context[key])
        number !== nothing && isfinite(number) || return false
    end
    if code in (:KRAMERS_BLOCK_NOT_CLOSED, :COREPRESENTATION_BLOCK_NOT_CLOSED)
        source_rank = tryparse(Int, get(context, "source_rank", ""))
        target_rank = tryparse(Int, get(context, "target_rank", ""))
        source_rank !== nothing && source_rank >= 0 && source_rank == target_rank || return false
        if code == :KRAMERS_BLOCK_NOT_CLOSED &&
           get(context, "source_kpoint", "") == get(context, "target_kpoint", "")
            iseven(source_rank) || return false
        end
    end
    return true
end

# Qualify only the last accepted solver boundary.  A rejected line-search trial
# never enters result.v_matrix/restart_state, so this gate cannot publish it.
function _accepted_state_tb_export_gate(result, config::WannierizationConfig)
    any(
        d -> get(d.context, "compatibility_admission", "") == "REJECTED_STRICT",
        result.diagnostics,
    ) && return (
        allowed = false,
        classification = "UNAVAILABLE",
        reason = "STRICT_COMPATIBILITY_ADMISSION_REJECTED",
        minimum_rank = 0,
        required_rank = size(result.v_matrix, 2),
        isometry_residual = Inf,
    )
    result.status in (IO_FAILURE, INVALID_INPUT) && return (
        allowed = false,
        classification = "UNAVAILABLE",
        reason = "HARD_TERMINAL_FAILURE: $(result.status)",
        minimum_rank = 0,
        required_rank = size(result.v_matrix, 2),
        isometry_residual = Inf,
    )
    schedule = get(result.input_summary, "optimizer_schedule", "")
    schedule == String(config.solver.acceleration.schedule) || return (
        allowed = false,
        classification = "UNAVAILABLE",
        # An absent schedule means the solver never reached the preparation
        # boundary that stamps it; only a present-but-different schedule is a
        # genuine identity mismatch.
        reason = isempty(schedule) ? "SOLVER_NOT_REACHED" : "SOLVER_SCHEDULE_IDENTITY_MISMATCH",
        minimum_rank = 0,
        required_rank = size(result.v_matrix, 2),
        isometry_residual = Inf,
    )
    validate_ordinary_construction_policy(config.input.construction_policy)
    classification =
        result.status == COMPLETED &&
        get(result.input_summary, "construction_quality_failed", "false") != "true" &&
        !any(diagnostic -> diagnostic.severity == :warning, result.diagnostics) ? "AVAILABLE" :
        "AVAILABLE_WITH_QUALITY_WARNINGS"
    result.restart_state !== nothing &&
    result.wannier_chk !== nothing &&
    get(result.input_summary, "has_accepted_state", "false") == "true" || return (
        allowed = false,
        classification = "UNAVAILABLE",
        reason = "NO_VALID_ACCEPTED_STATE",
        minimum_rank = 0,
        required_rank = size(result.v_matrix, 2),
        isometry_residual = Inf,
    )
    restart = something(result.restart_state)
    chk = something(result.wannier_chk)
    accepted_iteration = tryparse(Int, get(result.input_summary, "last_accepted_iteration", ""))
    accepted_iteration !== nothing &&
    something(accepted_iteration) == restart.iteration &&
    restart.frames == result.v_matrix &&
    restart.centers_cartesian == result.wannier_centers_cartesian &&
    restart.spreads_angstrom2 == result.spreads_angstrom2 &&
    chk.v_matrix == result.v_matrix &&
    chk.wannier_centers_cart == result.wannier_centers_cartesian || return (
        allowed = false,
        classification = "UNAVAILABLE",
        reason = "ACCEPTED_STATE_CHECKPOINT_MISMATCH",
        minimum_rank = 0,
        required_rank = size(result.v_matrix, 2),
        isometry_residual = Inf,
    )
    wannierization_result_is_finite(result) || return (
        allowed = false,
        classification = "UNAVAILABLE",
        reason = "NONFINITE_ACCEPTED_STATE",
        minimum_rank = 0,
        required_rank = size(result.v_matrix, 2),
        isometry_residual = Inf,
    )
    nb, nw, nk = size(result.v_matrix)
    nb >= nw > 0 && nk > 0 || return (
        allowed = false,
        classification = "UNAVAILABLE",
        reason = "INVALID_ACCEPTED_STATE_DIMENSIONS",
        minimum_rank = 0,
        required_rank = nw,
        isometry_residual = Inf,
    )
    minimum_rank = nw
    isometry_residual = 0.0
    for kpoint in 1:nk
        frame = @view result.v_matrix[:, :, kpoint]
        singular_values = svdvals(frame)
        threshold = max(
            config.input.representation_tolerance,
            eps(Float64) * max(size(frame)...) * maximum(singular_values; init = 0.0),
        )
        minimum_rank = min(minimum_rank, count(value -> value > threshold, singular_values))
        isometry_residual = max(
            isometry_residual,
            maximum(abs, frame' * frame - Matrix{ComplexF64}(I, nw, nw); init = 0.0),
        )
    end
    minimum_rank == nw || return (
        allowed = false,
        classification = "UNAVAILABLE",
        reason = "RANK_DEFICIENT_ACCEPTED_FRAME",
        minimum_rank,
        required_rank = nw,
        isometry_residual,
    )
    isfinite(isometry_residual) || return (
        allowed = false,
        classification = "UNAVAILABLE",
        reason = "ACCEPTED_FRAME_ORTHOGONALITY_FAILED",
        minimum_rank,
        required_rank = nw,
        isometry_residual,
    )
    if restart.fixed_subspace_projectors !== nothing || restart.fixed_subspace_frames !== nothing
        restart.fixed_subspace_projectors !== nothing &&
        restart.fixed_subspace_frames !== nothing || return (
            allowed = false,
            classification = "UNAVAILABLE",
            reason = "INCOMPLETE_FIXED_SUBSPACE_STATE",
            minimum_rank,
            required_rank = nw,
            isometry_residual,
        )
        fixed_projector_drift = maximum(
            norm(
                @view(result.v_matrix[:, :, kpoint]) * @view(result.v_matrix[:, :, kpoint])' -
                @view(something(restart.fixed_subspace_projectors)[:, :, kpoint]),
            ) for kpoint in 1:nk
        )
        fixed_projector_tolerance =
            get(result.input_summary, "effective_algorithm_profile", "") ==
            "smv_fletcher_reeves_two_stage" ? 1.0e-10 : 1.0e-12
        isfinite(fixed_projector_drift) || return (
            allowed = false,
            classification = "UNAVAILABLE",
            reason = "FIXED_SUBSPACE_PROJECTOR_DRIFT",
            minimum_rank,
            required_rank = nw,
            isometry_residual,
        )
    end
    frozen_residual = _summary_residual(result.input_summary, "hard_gate_frozen")
    isfinite(frozen_residual) || return (
        allowed = false,
        classification = "UNAVAILABLE",
        reason = "FROZEN_EMBEDDING_FAILED",
        minimum_rank,
        required_rank = nw,
        isometry_residual,
    )
    for key in ("hard_gate_isometry", "hard_gate_covariance", "hard_gate_target_symmetry")
        haskey(result.input_summary, key) || continue
        key == "hard_gate_target_symmetry" &&
            get(result.input_summary, "symmetry_constraints_applied", "true") != "true" &&
            continue
        isfinite(_summary_residual(result.input_summary, key)) || return (
            allowed = false,
            classification = "UNAVAILABLE",
            reason = "NONFINITE_REQUIRED_RESIDUAL: $(key)",
            minimum_rank,
            required_rank = nw,
            isometry_residual,
        )
    end
    # Only explicit, known later-trial stops and finite measured quality may
    # coexist with an independently verified legal accepted state. Unknown
    # errors remain blocking, including future diagnostic codes.
    blocking_errors = [
        diagnostic.code for
        diagnostic in result.diagnostics if diagnostic.severity == :error && !(
            diagnostic.code in _STANDARD_LINE_SEARCH_CODES ||
            _standard_construction_quality_error(diagnostic)
        )
    ]
    errors_allowed = isempty(blocking_errors)
    errors_allowed || return (
        allowed = false,
        classification = "UNAVAILABLE",
        reason = "HARD_ERROR_PRESENT: " * join(string.(blocking_errors), ", "),
        minimum_rank,
        required_rank = nw,
        isometry_residual,
    )
    return (
        allowed = true,
        classification,
        reason = "STRUCTURAL_GATE_PASS",
        minimum_rank,
        required_rank = nw,
        isometry_residual,
    )
end

"""Return whether a result passes the accepted-state TB structural gate."""
function _accepted_state_tb_export_allowed(result, config::WannierizationConfig)
    return _accepted_state_tb_export_gate(result, config).allowed
end

# Numerical thresholds qualify quality; they are not Standard integrity gates.
function _export_numerical_check!(records, policy, code, value, threshold)
    isfinite(value) || throw(ArgumentError("FATAL_INTEGRITY: $(code) is nonfinite"))
    failed = value > threshold
    push!(
        records,
        Dict{String, Any}(
            "code" => code,
            "severity" => failed ? "warning" : "info",
            "message" => failed ? "NUMERICAL_WARNING" : "WITHIN_REFERENCE_THRESHOLD",
            "context" => Dict(
                "value" => value,
                "threshold" => threshold,
                "gate_result" => failed ? "FAIL" : "PASS",
                "classification" => failed ? "NUMERICAL_WARNING" : "PASS",
            ),
        ),
    )
    validate_ordinary_construction_policy(policy)
    return failed
end

# Inspect only declared numerical audit pairs; provenance/identity errors are never demoted.
function _profile_export_numerical_checks!(records, policy, metadata, prefix = "FULL")
    metadata isa AbstractDict || return false
    warning = false
    for (value_key, tolerance_key) in (
        ("exchange_hermiticity_max_absolute_ev", "exchange_hermiticity_tolerance_ev"),
        ("pair_wigner_seitz_roundtrip_residual", "pair_wigner_seitz_roundtrip_tolerance"),
    )
        if haskey(metadata, value_key) && haskey(metadata, tolerance_key)
            value, tolerance = metadata[value_key], metadata[tolerance_key]
            # Explicit non-applicability uses null/NaN in the existing profile schema.
            applicable =
                value_key == "exchange_hermiticity_max_absolute_ev" ? value !== nothing :
                get(metadata, "pair_wigner_seitz_roundtrip_status", "NOT_APPLICABLE") !=
                "NOT_APPLICABLE"
            if applicable
                warning |= _export_numerical_check!(
                    records,
                    policy,
                    prefix * ":" * value_key,
                    value,
                    tolerance,
                )
            end
        end
    end
    for (key, value) in metadata
        value isa AbstractDict || continue
        warning |=
            _profile_export_numerical_checks!(records, policy, value, prefix * ":" * String(key))
    end
    return warning
end

# Export one authoritative Packed HDF5 model and optionally transfer its owned operators.
function _export_wannierization_tb(
    result,
    eig,
    mmn,
    config::WannierizationConfig,
    paths,
    operator_symmetry_plan;
    operator_target_contract::Union{Nothing, WannierOperatorTargetContract} = nothing,
    return_operators::Bool = false,
    resolved_profile_sources = nothing,
    operator_profile_snapshot_reference = nothing,
    precomputed_links::Union{Nothing, Array{ComplexF64, 4}} = nothing,
)
    converged = result.status in (COMPLETED, COMPLETED_WITH_WARNINGS)
    symmetry_applied = get(result.input_summary, "symmetry_constraints_applied", "true") == "true"
    accepted_state_gate = _accepted_state_tb_export_gate(result, config)
    accepted_state_exportable = accepted_state_gate.allowed
    accepted_state_exportable || throw(
        ArgumentError(
            "FATAL_INTEGRITY: tight-binding export rejected status=$(result.status): $(accepted_state_gate.reason)",
        ),
    )
    wannierization_result_is_finite(result) ||
        throw(ArgumentError("tight-binding construction rejects non-finite SAWF arrays"))
    # Resolve the mutually exclusive selection once; every downstream gate below is
    # driven by the resolved inventory/source closure, not by the raw profile label.
    operator_selection = _resolved_operator_selection(config)
    if _operator_selection_requires_target_contract(operator_selection)
        operator_target_contract === nothing && throw(
            ArgumentError(
                "OPERATOR_TARGET_CONTRACT_REQUIRED: qualified-source operator selection export",
            ),
        )
        recorded_contract = get(
            result.input_summary,
            "operator_profile_preflight_operator_target_contract_definition",
            "MISSING",
        )
        recorded_contract == something(operator_target_contract).definition || throw(
            ArgumentError(
                "OPERATOR_TARGET_CONTRACT_MISMATCH: terminal checkpoint does not bind the preflight target",
            ),
        )
        _validate_operator_profile_preflight_snapshot(
            result,
            config;
            resolved_sources = resolved_profile_sources,
            snapshot_reference = operator_profile_snapshot_reference,
        )
    end
    prepared, numerical_quality, isometry_before, isometry_after, polar_repaired =
        _prepare_wannierization_tb_state(result, config)
    numerical_quality == "NO_VALID_STATE" &&
        throw(ArgumentError("tight-binding construction has no finite accepted state"))
    construction_diagnostics = Dict{String, Any}()
    band_hamiltonian = authoritative_band_hamiltonian(config, eig)
    declared_authority = get(result.input_summary, "authoritative_hamiltonian", "")
    isempty(declared_authority) ||
        declared_authority == band_hamiltonian.authority ||
        throw(
            ArgumentError(
                "HAMILTONIAN_REFERENCE_MISMATCH: result declares $(declared_authority) but export data authority is $(band_hamiltonian.authority)",
            ),
        )
    model = build_wannier_tight_binding_model(
        prepared,
        band_hamiltonian,
        mmn;
        construction_diagnostics,
        construction_policy = config.input.construction_policy,
        precomputed_links = polar_repaired ? nothing : precomputed_links,
    )
    all(isfinite, model.lattice) &&
    all(isfinite, model.hamiltonian_r) &&
    all(isfinite, model.position_r) || error("constructed TB contains non-finite arrays")
    hamiltonian_hermiticity = _real_space_hermiticity_error(model.hamiltonian_r, model.r_vectors)
    position_hermiticity = _real_space_hermiticity_error(model.position_r, model.r_vectors)
    export_checks = Dict{String, Any}[]
    policy = config.input.construction_policy
    numerical_warning = false
    begin
        for diagnostic in result.diagnostics
            _standard_construction_quality_error(diagnostic) || continue
            numerical_warning = true
            push!(
                export_checks,
                Dict(
                    "code" => String(diagnostic.code),
                    "severity" => "warning",
                    "message" => "NUMERICAL_WARNING",
                    "context" => merge(
                        copy(diagnostic.context),
                        Dict("classification" => "NUMERICAL_WARNING"),
                    ),
                ),
            )
        end
        numerical_warning |= _export_numerical_check!(
            export_checks,
            policy,
            "ACCEPTED_FRAME_ISOMETRY",
            isometry_before,
            config.input.representation_tolerance,
        )
        numerical_warning |= _export_numerical_check!(
            export_checks,
            policy,
            "FROZEN_EMBEDDING",
            _summary_residual(result.input_summary, "hard_gate_frozen"),
            config.input.representation_tolerance,
        )
        restart = something(result.restart_state)
        if restart.fixed_subspace_projectors !== nothing
            drift = maximum(
                norm(
                    @view(result.v_matrix[:, :, k]) * @view(result.v_matrix[:, :, k])' -
                    @view(something(restart.fixed_subspace_projectors)[:, :, k])
                ) for k in axes(result.v_matrix, 3)
            )
            threshold =
                get(result.input_summary, "effective_algorithm_profile", "") ==
                "smv_fletcher_reeves_two_stage" ? 1.0e-10 : 1.0e-12
            numerical_warning |= _export_numerical_check!(
                export_checks,
                policy,
                "FIXED_SUBSPACE_PROJECTOR_DRIFT",
                drift,
                threshold,
            )
        end
        if !converged
            numerical_warning = true
            push!(
                export_checks,
                Dict(
                    "code" => "SOLVER_NOT_CONVERGED",
                    "severity" => "warning",
                    "message" => "NUMERICAL_WARNING",
                    "context" => Dict(
                        "status" => string(result.status),
                        "convergence_tolerance" => config.solver.stage_controls.conv_tol,
                    ),
                ),
            )
        end
    end
    for (code, value, threshold) in (
        ("HAMILTONIAN_HERMITICITY", hamiltonian_hermiticity, 1.0e-10),
        ("POSITION_HERMITICITY", position_hermiticity, 1.0e-10),
        (
            "HAMILTONIAN_FOURIER_ROUNDTRIP",
            construction_diagnostics["hamiltonian_fourier_roundtrip_residual"],
            1.0e-10,
        ),
        (
            "POSITION_FOURIER_ROUNDTRIP",
            construction_diagnostics["position_fourier_roundtrip_residual"],
            1.0e-10,
        ),
    )
        numerical_warning |= _export_numerical_check!(export_checks, policy, code, value, threshold)
    end
    hermiticity_warning = max(hamiltonian_hermiticity, position_hermiticity) > 1.0e-10
    (numerical_warning || hermiticity_warning) && (numerical_quality = "NUMERICAL_WARNING")
    keep_tb = config.output.write_model_tb || :model_tb in config.output.tb_output_formats
    isfile(paths.packed) && throw(
        ArgumentError(
            "FATAL_INTEGRITY: export requires a new attempt; existing Packed TB is immutable",
        ),
    )
    keep_tb &&
        isfile(paths.wannier) &&
        throw(
            ArgumentError(
                "FATAL_INTEGRITY: export requires a new attempt; existing text TB is immutable",
            ),
        )
    exchange, exchange_io = mktemp(dirname(paths.packed); cleanup = false)
    close(exchange_io)
    mode_label =
        effective_wannierization_mode(config) == :ordinary ? "ordinary full-BZ MLWF" : "SAWF"
    quality_failed =
        any(
            diagnostic ->
                diagnostic.severity == :error ||
                get(diagnostic.context, "gate_result", "") == "FAIL",
            result.diagnostics,
        ) || get(result.input_summary, "construction_quality_failed", "false") == "true"
    construction_gate_records = String(
        JSON3.write([
            Dict(
                "code" => String(diagnostic.code),
                "severity" => String(diagnostic.severity),
                "message" => diagnostic.message,
                "context" => diagnostic.context,
            ) for diagnostic in result.diagnostics
        ]),
    )
    model_availability =
        quality_failed || !converged ? "AVAILABLE_WITH_QUALITY_WARNINGS" : "AVAILABLE"
    comment =
        "Created by WannierNLQG $(mode_label); status=$(result.status); " *
        "classification=$(model_availability); converged=$(converged)"
    tb_path = exchange
    packed_publication_identity = nothing
    # Packed output consumes the original in-memory result, never a text round trip.
    export_model = model
    centers = _tb_centers(export_model)
    center_delta_fractional =
        (centers - prepared.wannier_centers_cartesian) * inv(export_model.lattice)
    center_delta_fractional .-= round.(center_delta_fractional)
    numerical_warning |= _export_numerical_check!(
        export_checks,
        policy,
        "WANNIER_CENTER_CONSISTENCY",
        maximum(abs, center_delta_fractional * export_model.lattice; init = 0.0),
        1.0e-8,
    )
    numerical_warning && (numerical_quality = "NUMERICAL_WARNING")
    quality_failed |= numerical_warning || numerical_quality != "PASS"
    model_availability =
        quality_failed || !converged ? "AVAILABLE_WITH_QUALITY_WARNINGS" : "AVAILABLE"
    existing_records = JSON3.read(construction_gate_records, Vector{Dict{String, Any}})
    append!(existing_records, export_checks)
    construction_gate_records = String(JSON3.write(existing_records))
    fractional = centers * inv(export_model.lattice)
    export_status =
        converged && numerical_quality == "PASS" && !hermiticity_warning ? "EXPORTED" :
        "EXPORTED_WITH_WARNING"
    # The solver state machine only advances restart_state after every finite,
    # isometry, frozen-containment, covariance, and target-symmetry gate passes.
    # Numerical termination diagnostics therefore do not invalidate the retained
    # accepted boundary for downstream diagnostic validation.
    solver_validation_ready =
        result.restart_state !== nothing &&
        get(result.input_summary, "has_accepted_state", "false") == "true" &&
        (
            !symmetry_applied ||
            get(result.input_summary, "representation_compatible", "false") == "true"
        ) &&
        wannierization_result_is_finite(result)
    solver_eligible =
        converged &&
        solver_validation_ready &&
        all(diagnostic -> diagnostic.severity != :error, result.diagnostics)
    production_eligible = false
    hard_gate_frozen = tryparse(Float64, get(result.input_summary, "hard_gate_frozen", "Inf"))
    numerical_validity = if numerical_quality == "NO_VALID_STATE"
        "NO_VALID_STATE"
    elseif numerical_quality == "INVALID_ACCEPTED_STATE"
        "INVALID_FROZEN"
    elseif isometry_before > 1.0e-8
        polar_repaired ? "WARNING_ISOMETRY_REPAIRED" : "WARNING_ISOMETRY"
    elseif something(hard_gate_frozen, Inf) > 1.0e-6
        "WARNING_FROZEN"
    else
        "VALID"
    end
    geometry = Dict(
        "wannier_center_policy" => "validate",
        "real_space_replica_policy" => "minimum_distance",
        "production_eligible" => production_eligible,
        "authoritative_hamiltonian" =>
            get(result.input_summary, "authoritative_hamiltonian", "native_dft"),
        "authoritative_hamiltonian_sha256" =>
            get(result.input_summary, "authoritative_hamiltonian_sha256", "LEGACY_NATIVE_DFT"),
        "scoped_production_eligible" =>
            production_eligible &&
            get(result.input_summary, "scoped_production_eligible", "false") == "true",
        "global_production_eligible" => false,
        "minimum_distance_materialized" => true,
        "mp_grid" => collect(something(result.wannier_chk).mp_grid),
        "wannier_center_tolerance" => 1.0e-8,
        "wigner_seitz_tolerance" => 1.0e-5,
        "wigner_seitz_search_size" => 3,
        "raw_wannier_centers_cartesian" => centers,
        "raw_wannier_centers_fractional" => fractional,
        "final_wannier_centers_cartesian" => centers,
        "final_wannier_centers_fractional" => fractional,
        "center_alignment_lattice_shifts" => zeros(Int, size(centers)),
        # The actual R vectors are in this same bundle. This is a location label,
        # not a content fingerprint or an assertion of external authentication.
        "replica_mapping_reference" => "embedded-materialized-r-vectors/no-content-authentication",
    )
    status_metadata = Dict(
        "operator_profile" => String(IO.resolved_operator_profile(operator_selection)),
        "requested_wannierization_mode" => String(config.input.wannierization_mode),
        "effective_wannierization_mode" => String(effective_wannierization_mode(config)),
        "representation_source" => String(representation_source(config)),
        "symmetry_constraints_applied" => symmetry_applied,
        "covariance_applicability" => symmetry_applied ? "APPLICABLE" : "NOT_APPLICABLE",
        "effective_symmetry_operation_count" =>
            parse(Int, get(result.input_summary, "effective_symmetry_operation_count", "0")),
        "effective_antiunitary_operation_count" =>
            parse(Int, get(result.input_summary, "effective_antiunitary_operation_count", "0")),
        "requested_initializer" => get(
            result.input_summary,
            "requested_initializer",
            String(config.solver.initialization),
        ),
        "effective_initializer" => get(
            result.input_summary,
            "effective_initializer",
            String(config.solver.initialization),
        ),
        "initializer_algorithm_version" =>
            get(result.input_summary, "initializer_algorithm_version", "NOT_RECORDED"),
        "initialization_status" =>
            get(result.input_summary, "initialization_status", "UNKNOWN"),
        "wannierization_status" => string(result.status),
        "solver_status" => get(result.input_summary, "solver_status", string(result.status)),
        "solver_convergence" => get(
            result.input_summary,
            "solver_convergence",
            converged ? "CONVERGED" : "UNKNOWN",
        ),
        "converged" => converged,
        "convergence_class" => converged ? "CONVERGED" : "NONCONVERGED",
        "model_availability" => model_availability,
        "construction_policy" => String(config.input.construction_policy),
        "construction_gate_records_json" => construction_gate_records,
        "quality_review_recommended" => quality_failed || numerical_warning || !converged,
        "construction_quality_failed" => quality_failed,
        "numerical_validity" => numerical_validity,
        "numerical_quality" => numerical_quality,
        "tb_export_status" => export_status,
        "authoritative_hamiltonian" => band_hamiltonian.authority,
        "scoped_production_eligible" =>
            production_eligible &&
            get(result.input_summary, "scoped_production_eligible", "false") == "true",
        "global_production_eligible" => false,
        "energy_shift_qualification" => get(
            result.input_summary,
            "energy_shift_qualification",
            "legacy_energy_shift_hard_gate",
        ),
        "maximum_energy_shift_audit_reference_ev" => get(
            result.input_summary,
            "maximum_energy_shift_audit_reference_ev",
            "NOT_APPLICABLE",
        ),
        "rms_energy_shift_audit_reference_ev" =>
            get(result.input_summary, "rms_energy_shift_audit_reference_ev", "NOT_APPLICABLE"),
        "target_energy_shift_audit_status" =>
            get(result.input_summary, "target_energy_shift_audit_status", "NOT_APPLICABLE"),
        "symmetrized_parent_energy_shift_audit_status" => get(
            result.input_summary,
            "symmetrized_parent_energy_shift_audit_status",
            "NOT_APPLICABLE",
        ),
        "residual_gate_phase" =>
            get(result.input_summary, "residual_gate_phase", "legacy_pre_symmetrization"),
        "raw_preflight_diagnostic_status" => get(
            result.input_summary,
            "raw_preflight_diagnostic_status",
            "NOT_AVAILABLE_LEGACY_SCHEMA",
        ),
        "native_difference_qualification" =>
            get(result.input_summary, "native_difference_qualification", "legacy_hard_gate"),
        "native_difference_audit_status" =>
            get(result.input_summary, "native_difference_audit_status", "NOT_APPLICABLE"),
        "qualification_scope" =>
            get(result.input_summary, "qualification_scope", "full_parent"),
        "target_authority" => get(result.input_summary, "target_authority", "NOT_APPLICABLE"),
        "parent_audit_policy" =>
            get(result.input_summary, "parent_audit_policy", "legacy_hard_gate"),
        "disentanglement_outer_mask_definition" =>
            get(result.input_summary, "disentanglement_outer_mask_definition", "NOT_RECORDED"),
        "disentanglement_frozen_mask_definition" =>
            get(result.input_summary, "disentanglement_frozen_mask_definition", "NOT_RECORDED"),
        "target_subspace_contract_definition" =>
            get(result.input_summary, "target_subspace_contract_definition", "NOT_RECORDED"),
        "target_leakage_semantics" => get(
            result.input_summary,
            "target_leakage_semantics",
            "LEGACY_AMPLITUDE_LEAKAGE_CONTRACT",
        ),
        "target_leakage_formula_definition" =>
            get(result.input_summary, "target_leakage_formula_definition", "NOT_RECORDED"),
        "target_leakage_threshold" =>
            get(result.input_summary, "target_leakage_threshold", "NOT_RECORDED"),
        "target_anchor" => get(result.input_summary, "target_anchor", "NOT_APPLICABLE"),
        "target_complement_completion" =>
            get(result.input_summary, "target_complement_completion", "NOT_APPLICABLE"),
        "target_complement_max_element_ev" =>
            get(result.input_summary, "target_complement_max_element_ev", "NOT_APPLICABLE"),
        "auxiliary_parent_qualification" =>
            get(result.input_summary, "auxiliary_parent_qualification", "legacy_hard_gate"),
        "symmetrized_target_subspace_status" =>
            get(result.input_summary, "symmetrized_target_subspace_status", "NOT_APPLICABLE"),
        "auxiliary_parent_audit_status" =>
            get(result.input_summary, "auxiliary_parent_audit_status", "NOT_APPLICABLE"),
        "target_scope_production_eligible" =>
            get(result.input_summary, "target_scope_production_eligible", "false") == "true",
        "artifact_class" => converged ? "STANDARD" : "NONCONVERGED_STANDARD",
        "production_eligible" => production_eligible,
        "quality_review_recommended" => quality_failed || !converged,
        "physics_qualification" => "NOT_ESTABLISHED_BY_SINGLE_CALCULATION",
        "tb_usability" =>
            model_availability == "AVAILABLE" ? "MODEL_AVAILABLE" :
            "MODEL_AVAILABLE_WITH_QUALITY_WARNINGS",
        "solver_validation_ready" => solver_validation_ready,
        "stopping_reason" => checkpoint_stopping_reason(result),
        "iterations_completed" => isempty(result.history) ? 0 : last(result.history).iteration,
        "last_attempted_iteration" =>
            parse(Int, get(result.input_summary, "last_attempted_iteration", "-1")),
        "last_accepted_iteration" =>
            parse(Int, get(result.input_summary, "last_accepted_iteration", "-1")),
        "last_persisted_iteration" =>
            parse(Int, get(result.input_summary, "last_persisted_iteration", "-1")),
        # HDF operator manifests use NaN for an unmeasured optional numeric
        # scalar; the human status remains SKIPPED_ZERO_STEPS/NOT_RUN.
        "convergence_metric" =>
            isempty(result.history) ? NaN : last(result.history).spread_standard_deviation,
        "convergence_tolerance" => config.solver.stage_controls.conv_tol,
        "checkpoint_publication_identity" => "",
        "input_sha256" => get(result.input_summary, "input_sha256", ""),
        "spread_metric" => get(result.input_summary, "spread_metric", ""),
        "amn_sha256" => get(result.input_summary, "amn_sha256", ""),
        "projection_basis_definition" =>
            get(result.input_summary, "projection_basis_definition", ""),
        "finite_difference_stencil_sha256" =>
            get(result.input_summary, "finite_difference_stencil_sha256", ""),
        "optimizer_strategy" => get(result.input_summary, "optimizer_strategy", ""),
        "projector_residual" =>
            isempty(result.history) || last(result.history).diagnostics === nothing ? NaN :
            something(last(result.history).diagnostics).projector_residual,
        "z_residual" =>
            isempty(result.history) || last(result.history).diagnostics === nothing ? NaN :
            something(last(result.history).diagnostics).z_residual,
        (
            isempty(result.history) ||
            last(result.history).diagnostics === nothing ||
            !hasproperty(something(last(result.history).diagnostics), :u_residual) ?
            Pair{String, Any}[] :
            ["u_residual" => something(last(result.history).diagnostics).u_residual]
        )...,
        "isometry_before_export" => isometry_before,
        "isometry_after_export" => isometry_after,
        "polar_repaired_for_export" => polar_repaired,
        "frozen_residual" => something(hard_gate_frozen, Inf),
        "hamiltonian_hermiticity_residual" => hamiltonian_hermiticity,
        "position_hermiticity_residual" => position_hermiticity,
        "export_readback_validation" => "NOT_PERFORMED",
        "hamiltonian_fourier_roundtrip_residual" =>
            construction_diagnostics["hamiltonian_fourier_roundtrip_residual"],
        "position_fourier_roundtrip_residual" =>
            construction_diagnostics["position_fourier_roundtrip_residual"],
        "fourier_roundtrip_gate_tolerance" =>
            construction_diagnostics["fourier_roundtrip_gate_tolerance"],
    )
    ordinary_report = _ordinary_accepted_state_report(result, config)
    merge!(status_metadata, ordinary_report)
    temporary, io = mktemp(dirname(paths.packed); cleanup = false)
    close(io)
    completed = false
    local profile_operators
    try
        profile_operators, profile_provenance = _assemble_wannierization_operator_profile(
            export_model,
            prepared,
            mmn,
            config,
            band_hamiltonian,
            operator_symmetry_plan,
            target_contract = operator_target_contract,
        )
        if _profile_export_numerical_checks!(export_checks, policy, profile_provenance)
            numerical_quality = "NUMERICAL_WARNING"
            export_status = "EXPORTED_WITH_WARNING"
            quality_failed = true
            model_availability = "AVAILABLE_WITH_QUALITY_WARNINGS"
            status_metadata["numerical_quality"] = numerical_quality
            status_metadata["tb_export_status"] = export_status
            status_metadata["model_availability"] = model_availability
            status_metadata["construction_quality_failed"] = true
            status_metadata["physics_qualification"] = "NOT_ESTABLISHED_BY_SINGLE_CALCULATION"
        end
        # Include Full audits once, after assembly, in both persisted and returned records.
        construction_gate_records = String(
            JSON3.write(
                vcat(
                    [
                        Dict(
                            "code" => String(d.code),
                            "severity" => String(d.severity),
                            "message" => d.message,
                            "context" => d.context,
                        ) for d in result.diagnostics
                    ],
                    export_checks,
                ),
            ),
        )
        status_metadata["construction_gate_records_json"] = construction_gate_records
        bundle_geometry = geometry
        bundle_status_metadata = status_metadata
        if Core.REAL_SPACE_SPIN in IO.resolved_operator_inventory(operator_selection)
            qualification = profile_provenance["operator_qualification"]
            families = qualification["families"]
            spin_family = families["spin"]
            spin_status = String(spin_family["overall"])
            spin_reason = String(spin_family["reason"])
            if get(spin_family, "pair_wigner_seitz_roundtrip_status", "NOT_APPLICABLE") ==
               "NUMERICAL_WARNING" ||
               get(profile_provenance, "uiu_generation_status", "PASS") == "EXPORTED_WITH_WARNING"
                numerical_quality = "NUMERICAL_WARNING"
                export_status = "EXPORTED_WITH_WARNING"
                quality_failed = true
                model_availability = "AVAILABLE_WITH_QUALITY_WARNINGS"
                status_metadata["numerical_quality"] = numerical_quality
                status_metadata["tb_export_status"] = export_status
                status_metadata["model_availability"] = model_availability
                status_metadata["construction_quality_failed"] = true
                status_metadata["physics_qualification"] = "NOT_ESTABLISHED_BY_SINGLE_CALCULATION"
            end
            if spin_status != "PASS"
                bundle_geometry = copy(geometry)
                bundle_geometry["production_eligible"] = false
                bundle_geometry["scoped_production_eligible"] = false
                bundle_status_metadata = copy(status_metadata)
                bundle_status_metadata["production_eligible"] = false
                bundle_status_metadata["scoped_production_eligible"] = false
                bundle_status_metadata["quality_review_recommended"] = true
                bundle_status_metadata["physics_qualification"] = "NOT_ESTABLISHED_BY_SINGLE_CALCULATION"
                bundle_status_metadata["spin_family_qualification"] = spin_status
                bundle_status_metadata["spin_family_qualification_reason"] = spin_reason
            end
        end
        receipt = IO.write_real_space_operator_bundle(
            temporary,
            export_model.lattice,
            export_model.r_degeneracies,
            profile_operators;
            overwrite = true,
            content_authentication = false,
            return_receipt = true,
            provenance = merge(
                Dict(
                    "source" => "WannierNLQG Wannierization",
                    "effective_wannierization_mode" =>
                        String(effective_wannierization_mode(config)),
                    "authoritative_hamiltonian" => band_hamiltonian.authority,
                    "authoritative_hamiltonian_definition" => band_hamiltonian.definition,
                    "authoritative_hamiltonian_algorithm_version" =>
                        band_hamiltonian.algorithm_version,
                    "authoritative_hamiltonian_input_definitions" =>
                        copy(band_hamiltonian.input_definitions),
                    "authoritative_hamiltonian_policy_definition" =>
                        star_authoritative_hamiltonian_definition(
                            config.input.authoritative_hamiltonian,
                        ),
                ),
                profile_provenance,
            ),
            geometry = bundle_geometry,
            eligibility = bundle_status_metadata,
        )
        packed_publication_identity = receipt.publication_identity
        if receipt.numerical_quality == "NUMERICAL_WARNING"
            numerical_quality = "NUMERICAL_WARNING"
            export_status = "EXPORTED_WITH_WARNING"
            quality_failed = true
            model_availability = "AVAILABLE_WITH_QUALITY_WARNINGS"
            for metadata in (status_metadata, bundle_status_metadata)
                merge!(
                    metadata,
                    Dict(
                        "numerical_quality"=>numerical_quality,
                        "tb_export_status"=>export_status,
                        "construction_quality_failed"=>true,
                        "model_availability"=>model_availability,
                        "production_eligible"=>false,
                        "physics_qualification"=>"NOT_ESTABLISHED_BY_SINGLE_CALCULATION",
                    ),
                )
            end
        end
        keep_tb && _atomic_wannier_tb(tb_path, model; comment)
        # Writer close/commit succeeded; retain atomic final publication, without payload readback.
        keep_tb && mv(tb_path, paths.wannier; force = policy != :standard)
        policy==:standard &&
            ispath(paths.packed) &&
            error("refusing to overwrite an existing successful Packed output")
        IO.atomic_file_replace(temporary, paths.packed)
        isfile(temporary*".commit.toml") && rm(temporary*".commit.toml")
        completed = true
    finally
        # Failed temporary payloads remain evidence, never recognized as published outputs.
        completed && !keep_tb && isfile(tb_path) && rm(tb_path; force = true)
    end
    text_metadata = ""
    exported = (
        paths.packed,
        keep_tb ? paths.wannier : nothing,
        Dict(
            "numerical_quality" => numerical_quality,
            "tb_export_status" => export_status,
            "export_isometry_before" => string(isometry_before),
            "export_isometry_after" => string(isometry_after),
            "export_polar_repaired" => string(polar_repaired),
            "tb_hamiltonian_hermiticity" => string(hamiltonian_hermiticity),
            "tb_position_hermiticity" => string(position_hermiticity),
            "export_readback_validation" => "NOT_PERFORMED",
            "tb_hamiltonian_fourier_roundtrip_residual" =>
                string(construction_diagnostics["hamiltonian_fourier_roundtrip_residual"]),
            "tb_position_fourier_roundtrip_residual" =>
                string(construction_diagnostics["position_fourier_roundtrip_residual"]),
            "tb_fourier_roundtrip_gate_tolerance" =>
                string(construction_diagnostics["fourier_roundtrip_gate_tolerance"]),
            "model_availability" => model_availability,
            "construction_policy" => String(config.input.construction_policy),
            "construction_gate_records_json" => construction_gate_records,
            "wannierization_quality_metadata" => text_metadata,
            "quality_review_recommended" =>
                string(quality_failed || numerical_warning || !converged),
            "construction_quality_failed" => string(quality_failed),
            ordinary_report...,
        ),
    )
    return return_operators ? (exported..., profile_operators) : exported
end

# Atomically retain the latest fully eligible checkpoint.
function _atomic_checkpoint_copy(source, destination)
    temporary, io = mktemp(dirname(destination); cleanup = false)
    close(io)
    completed = false
    try
        observed=IO.with_scientific_source(realpath(source)) do filename
            published=read_checkpoint_publication(filename)
            cp(filename, temporary; force = true)
            published
        end
        published=observed.value
        filesize(temporary)==observed.state.bytes || error("IncompleteAcceptedCheckpointCopy")
        schema,
        version,
        identity=HDF5.h5open(temporary, "r") do handle
            attributes=HDF5.attributes(handle)
            (
                String(read(attributes["schema"])),
                String(read(attributes["schema_version"])),
                String(required_attribute(handle, "publication_identity")),
            )
        end
        identity==published.identity || error("AcceptedCheckpointCopyPublicationMismatch")
        IO.atomic_file_replace(temporary, destination)
        IO.write_scientific_file_publication(
            destination;
            artifact_schema = schema,
            artifact_version = version,
            publication_identity = identity,
        )
        completed = true
    finally
        !completed && isfile(temporary) && rm(temporary; force = true)
    end
    return destination
end

# Bind one already validated packed TB to the exact terminal checkpoint without
# changing its scientific operator payload.  Both containers must already hold
# the same canonical final-TB qualification payload.
function _bind_packed_checkpoint_publication!(packed_path, checkpoint_path)
    packed_publication=IO.read_real_space_operator_bundle_manifest(packed_path).publication_identity
    published = read_checkpoint_publication(checkpoint_path)
    identity = published.identity
    HDF5.h5open(packed_path, "r+") do handle
        qualification = read_tb_symmetry_qualification_group(
            handle;
            missing_reason = "PACKED_TB_QUALIFICATION_FIELD_ABSENT",
        )
        same_tb_symmetry_qualification(qualification, published.qualification) || throw(
            ArgumentError(
                "packed TB and terminal checkpoint final-TB qualification payloads disagree",
            ),
        )
        root_attributes = HDF5.attributes(handle)
        # Retire an obsolete reference, never write a generation into a SHA field.
        haskey(root_attributes, "checkpoint_sha256") &&
            HDF5.delete_attribute(handle, "checkpoint_sha256")
        haskey(root_attributes, "checkpoint_publication_identity") &&
            HDF5.delete_attribute(handle, "checkpoint_publication_identity")
        root_attributes["checkpoint_publication_identity"] = identity
        if haskey(handle, "diagnostics")
            diagnostics = handle["diagnostics"]
            attributes = HDF5.attributes(diagnostics)
            haskey(attributes, "checkpoint_sha256") &&
                HDF5.delete_attribute(diagnostics, "checkpoint_sha256")
            haskey(attributes, "checkpoint_publication_identity") &&
                HDF5.delete_attribute(diagnostics, "checkpoint_publication_identity")
            attributes["checkpoint_publication_identity"] = identity
        end
        HDF5.flush(handle)
    end
    IO.write_scientific_file_publication(
        packed_path;
        artifact_schema = IO.OPERATOR_BUNDLE_SCHEMA,
        artifact_version = IO.OPERATOR_BUNDLE_SCHEMA_VERSION,
        publication_identity = packed_publication,
    )
    return identity
end

# Recompute diagnostics from an accepted frame, including export-only legacy checkpoints.
# No physical sewing information is inferred from identity bookkeeping or WIN target actions.
function _ordinary_accepted_state_report(result, config; representation = nothing)
    effective_wannierization_mode(config) == :ordinary || return Dict{String, String}()
    isempty(result.v_matrix) && return Dict(
        "ordinary_accepted_frame_diagnostic_status" => "NOT_RUN",
        "ordinary_accepted_frame_diagnostic_reason" => "accepted V matrix is unavailable",
        "ordinary_physical_band_sewing_status" => "NOT_RUN",
        "ordinary_physical_band_sewing_reason" => "nontrivial physical band sewing overlaps are unavailable",
    )
    isometry = 0.0
    idempotence = 0.0
    for kpoint in axes(result.v_matrix, 3)
        frame = @view result.v_matrix[:, :, kpoint]
        isometry = max(isometry, maximum(abs, frame' * frame - I; init = 0.0))
        projector = frame * frame'
        idempotence = max(idempotence, maximum(abs, projector * projector - projector; init = 0.0))
    end
    all(isfinite, (isometry, idempotence)) || throw(
        ArgumentError("ordinary accepted-frame report contains nonfinite scientific residuals"),
    )
    report = Dict(
        "ordinary_accepted_frame_isometry_residual" => string(isometry),
        "ordinary_accepted_projector_idempotence_residual" => string(idempotence),
        "ordinary_accepted_frame_diagnostic_source" => "ACCEPTED_V_MATRIX_RECOMPUTED",
        "ordinary_accepted_frame_diagnostic_status" => "MEASURED",
        "ordinary_physical_band_sewing_status" => "NOT_RUN",
        "ordinary_physical_band_sewing_reason" => "nontrivial physical band sewing overlaps are unavailable; accepted frames and WIN target actions do not determine band-representation covariance",
    )
    if representation !== nothing &&
       get(representation.conventions, "sewing_role", "") == "identity_only_no_symmetry"
        residual = 0.0
        for kpoint in axes(representation.sewing_matrices, 4)
            sewing = @view representation.sewing_matrices[:, :, 1, kpoint]
            residual = max(residual, maximum(abs, sewing' * sewing - I; init = 0.0))
        end
        isfinite(residual) || throw(ArgumentError("ordinary identity sewing report is nonfinite"))
        report["ordinary_identity_sewing_unitarity_residual"] = string(residual)
        report["ordinary_identity_sewing_measurement_scope"] = "IDENTITY_BOOKKEEPING_ONLY"
    end
    return report
end
