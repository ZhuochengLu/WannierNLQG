"""
Build a report table from recorded stage durations, keeping bundle and k-loop timers distinct.
"""
function progress_timing_lines(ctx::ProgressContext)
    stage_labels = Dict(
        "read" => "model read",
        "kloop" => "k-loop",
        "reduce" => "deterministic reduce",
        "write" => "write outputs",
        "done" => "last task bundle",
    )
    lines = String[
        "TIMING",
        "  +----------------------+------------+",
        "  | stage                | seconds    |",
        "  +----------------------+------------+",
    ]
    for stage in ("read", "kloop", "reduce", "write", "done")
        if haskey(ctx.stage_seconds, stage)
            push!(
                lines,
                @sprintf(
                    "  | %-20s | %10s |",
                    stage_labels[stage],
                    progress_compact_seconds(ctx.stage_seconds[stage]),
                ),
            )
        end
    end
    push!(
        lines,
        @sprintf(
            "  | %-20s | %10s |",
            "wall total",
            progress_compact_seconds(progress_elapsed(ctx))
        )
    )
    push!(lines, "  +----------------------+------------+")
    push!(lines, "")
    return lines
end

"""Return `(task_id, summary)` from a Pair, two-tuple, or named record."""
function progress_response_symmetry_record(record)
    if record isa Pair
        return String(record.first), record.second
    elseif record isa Tuple && length(record) == 2
        return String(record[1]), record[2]
    elseif record isa NamedTuple && hasproperty(record, :task_id) && hasproperty(record, :summary)
        return String(record.task_id), record.summary
    end
    throw(ArgumentError("Invalid response symmetry record $(repr(record))."))
end

"""Read a string-keyed group-report field without imposing a concrete mapping type."""
function progress_group_report_field(mapping, key::AbstractString, default = nothing)
    mapping isa AbstractDict || return default
    return haskey(mapping, key) ? mapping[key] : default
end

"""Return full/active machine identities, excluding display and input-basis fields."""
function progress_group_identity_signature(summary)
    classification =
        hasproperty(summary, :group_classification) ? summary.group_classification :
        progress_group_report_field(summary, "group_classification", Dict())
    active =
        hasproperty(summary, :active_constraint_group) ? summary.active_constraint_group :
        progress_group_report_field(summary, "active_constraint_group", Dict())
    full = progress_group_report_field(classification, "full_magnetic_point_group", Dict())
    required = ("magnetic_point_group_number", "operation_digest")
    all(key -> progress_group_report_field(full, key) !== nothing, required) || return nothing
    all(key -> progress_group_report_field(active, key) !== nothing, required) || return nothing
    return (
        (
            role = "full_magnetic_point_group",
            magnetic_point_group_number = progress_group_report_field(
                full,
                "magnetic_point_group_number",
            ),
            operation_digest = progress_group_report_field(full, "operation_digest"),
        ),
        (
            role = "active_constraint_group",
            magnetic_point_group_number = progress_group_report_field(
                active,
                "magnetic_point_group_number",
            ),
            operation_digest = progress_group_report_field(active, "operation_digest"),
        ),
    )
end

"""Return the full/active exact basis payloads used only to detect multi-basis bundles."""
function progress_group_basis_signature(summary)
    classification =
        hasproperty(summary, :group_classification) ? summary.group_classification :
        progress_group_report_field(summary, "group_classification", Dict())
    active =
        hasproperty(summary, :active_constraint_group) ? summary.active_constraint_group :
        progress_group_report_field(summary, "active_constraint_group", Dict())
    full = progress_group_report_field(classification, "full_magnetic_point_group", Dict())
    return progress_json_value((
        progress_group_report_field(full, "basis_transform_to_input"),
        progress_group_report_field(active, "basis_transform_to_input"),
    ))
end

"""Replace basis-dependent aggregate fields by an explicit multi-input-bases status."""
function progress_mark_multiple_input_bases(classification, active)
    merged_classification = deepcopy(classification)
    merged_active = deepcopy(active)
    merged_classification["status"] = "MULTIPLE_INPUT_BASES"
    merged_active["status"] = "MULTIPLE_INPUT_BASES"
    full = progress_group_report_field(
        merged_classification,
        "full_magnetic_point_group",
        Dict{String, Any}(),
    )
    full["basis_transform_to_input"] = Dict("status" => "MULTIPLE_INPUT_BASES")
    merged_classification["full_magnetic_point_group"] = full
    merged_active["basis_transform_to_input"] = Dict("status" => "MULTIPLE_INPUT_BASES")
    return merged_classification, merged_active
end

"""Combine ordered per-task symmetry reports for the existing complete human renderer."""
function progress_aggregate_response_symmetry_summaries(records)
    task_records = Tuple{String, Any}[]
    for record in records
        task_id, summary = progress_response_symmetry_record(record)
        isempty(keys(summary)) || push!(task_records, (task_id, summary))
    end
    isempty(task_records) && return NamedTuple()
    human_summaries = NamedTuple[]
    warnings = String[]
    for (task_id, summary) in task_records
        for human_summary in summary.human_summaries
            push!(
                human_summaries,
                merge(human_summary, (; title = "TASK $(task_id) — $(human_summary.title)")),
            )
        end
        append!(warnings, ["TASK $(task_id): $(warning)" for warning in summary.symmetry_warnings])
    end
    distinct(field) = unique(string(getproperty(summary, field)) for (_, summary) in task_records)
    joined(field) = join(distinct(field), ", ")
    first_summary = first(task_records)[2]
    function group_value(summary, field)
        if hasproperty(summary, field)
            return getproperty(summary, field)
        elseif summary isa AbstractDict && haskey(summary, field)
            return summary[field]
        elseif summary isa AbstractDict && haskey(summary, string(field))
            return summary[string(field)]
        end
        return field == :point_group_generators ?
               Dict("status" => "UNRESOLVED", "generators" => Any[]) :
               Dict("status" => "UNRESOLVED")
    end
    identity_signatures =
        [progress_group_identity_signature(summary) for (_, summary) in task_records]
    common_group_identity = if all(signature -> signature !== nothing, identity_signatures)
        all(signature == first(identity_signatures) for signature in identity_signatures)
    else
        reference = progress_json_value((
            group_value(first_summary, :group_classification),
            group_value(first_summary, :active_constraint_group),
        ))
        all(
            progress_json_value((
                group_value(summary, :group_classification),
                group_value(summary, :active_constraint_group),
            )) == reference for (_, summary) in task_records
        )
    end
    multiple_input_bases =
        common_group_identity &&
        !all(
            progress_group_basis_signature(summary) ==
            progress_group_basis_signature(first_summary) for (_, summary) in task_records
        )
    if !common_group_identity
        push!(
            warnings,
            "TASK bundle contains distinct response-symmetry groups; group classification remains per-task in machine-readable summaries",
        )
    elseif multiple_input_bases
        push!(
            warnings,
            "TASK bundle contains one response-symmetry identity in multiple input bases; basis-dependent group details remain per-task in machine-readable summaries",
        )
    end
    aggregate_classification = group_value(first_summary, :group_classification)
    aggregate_active = group_value(first_summary, :active_constraint_group)
    if multiple_input_bases
        aggregate_classification, aggregate_active =
            progress_mark_multiple_input_bases(aggregate_classification, aggregate_active)
    end
    return (
        status = joined(:status),
        policy = joined(:policy),
        kmesh_mode = joined(:kmesh_mode),
        numerical_tensor_projection_applied = any(
            summary.numerical_tensor_projection_applied for (_, summary) in task_records
        ),
        summary_file = join(
            ["$(task_id): $(summary.summary_file)" for (task_id, summary) in task_records],
            ", ",
        ),
        human_summaries = human_summaries,
        symmetry_warning_count = length(warnings),
        symmetry_warnings = warnings,
        group_classification = common_group_identity ? aggregate_classification :
                               Dict("status" => "MULTIPLE_TASK_GROUPS"),
        active_constraint_group = common_group_identity ? aggregate_active :
                                  Dict("status" => "MULTIPLE_TASK_GROUPS"),
        point_group_generators = !common_group_identity ?
                                 Dict("status" => "MULTIPLE_TASK_GROUPS", "generators" => Any[]) :
                                 multiple_input_bases ?
                                 Dict("status" => "MULTIPLE_INPUT_BASES", "generators" => Any[]) :
                                 group_value(first_summary, :point_group_generators),
    )
end

"""Format one exact rational basis transform for the deterministic human report."""
function progress_group_basis_text(group)
    basis = get(group, "basis_transform_to_input", Dict())
    get(basis, "status", nothing) == "MULTIPLE_INPUT_BASES" && return "MULTIPLE_INPUT_BASES"
    rows = get(basis, "numerator_rows", Any[])
    denominator = get(basis, "denominator", nothing)
    length(rows) == 3 && denominator isa Integer || return "NOT_RECORDED"
    matrix_text = join(["[" * join(string.(row), " ") * "]" for row in rows], "; ")
    prefix = denominator == 1 ? "" : "1/$(denominator) * "
    return "$(prefix)$(matrix_text); v_input=B*v_canonical"
end

"""
Emit final outputs, metadata path, family/backend/symmetry summaries and timing records under the progress lock.

This reporting step does not change the numerical run's qualification or recompute results.
"""
function progress_run_done!(
    outputs::Vector{String},
    metadata_path::String;
    family_counts = NamedTuple[],
    fourier_summary = NamedTuple(),
    response_symmetry_summary = NamedTuple(),
    response_symmetry_summaries = NamedTuple[],
    band_summary = NamedTuple(),
    replica_summary = NamedTuple(),
    qualification_summary = NamedTuple(),
)
    ctx = ACTIVE_PROGRESS[]
    ctx === nothing && return nothing
    effective_response_symmetry_summary =
        isempty(response_symmetry_summaries) ? response_symmetry_summary :
        progress_aggregate_response_symmetry_summaries(response_symmetry_summaries)
    Base.lock(ctx.lock)
    try
        progress_emit_text!(ctx, "")
        progress_emit_text!(ctx, "OUTPUTS")
        progress_emit_text!(ctx, "  +---------------+--------------------------------------+")
        progress_emit_text!(ctx, "  | kind          | path                                 |")
        progress_emit_text!(ctx, "  +---------------+--------------------------------------+")
        rows =
            Pair{String, String}["result $(idx)" => output for (idx, output) in enumerate(outputs)]
        isempty(metadata_path) || push!(rows, "metadata" => metadata_path)
        append!(rows, ["progress log" => ctx.out_path, "progress json" => ctx.jsonl_path])
        for (label, path) in rows
            for (index, chunk) in
                enumerate(progress_text_chunks(progress_display_path(ctx, path), 36))
                progress_emit_text!(
                    ctx,
                    "  | " * rpad(index == 1 ? label : "", 13) * " | " * rpad(chunk, 36) * " |",
                )
            end
        end
        progress_emit_text!(ctx, "  +---------------+--------------------------------------+")
        progress_emit_text!(ctx, "")
        progress_emit_lines!(ctx, progress_timing_lines(ctx))
        if !isempty(keys(replica_summary))
            progress_emit_text!(ctx, "REPLICA")
            progress_emit_text!(
                ctx,
                "  policy=$(replica_summary.requested_policy) -> $(replica_summary.effective_policy), source=$(replica_summary.source)",
            )
            progress_emit_text!(
                ctx,
                "  R=$(replica_summary.input_num_r_vectors) -> $(replica_summary.effective_num_r_vectors), materialized=$(replica_summary.input_minimum_distance_materialized) -> $(replica_summary.output_minimum_distance_materialized)",
            )
            progress_emit_text!(
                ctx,
                "  mp_grid=$(replica_summary.mp_grid), tolerance=$(replica_summary.wigner_seitz_tolerance), search_size=$(replica_summary.wigner_seitz_search_size), transformed=$(replica_summary.replica_transformed_this_run)",
            )
            progress_emit_text!(
                ctx,
                "  mapping scheme=$(replica_summary.mapping_reference_schema), wsvec=$(isnothing(replica_summary.wsvec_file) ? "not provided" : progress_display_path(ctx, replica_summary.wsvec_file))",
            )
            progress_emit_text!(
                ctx,
                "  normalization scalar=$(replica_summary.scalar_degeneracy_applied), pair=$(replica_summary.pair_degeneracy_applied)",
            )
            progress_emit_text!(ctx, "")
        end
        if !isempty(keys(effective_response_symmetry_summary))
            progress_emit_text!(ctx, "RESPONSE SYMMETRY")
            progress_emit_text!(ctx, "")
            progress_emit_text!(ctx, "  OVERVIEW")
            progress_emit_text!(
                ctx,
                progress_kv_line("status", effective_response_symmetry_summary.status),
            )
            progress_emit_text!(
                ctx,
                progress_kv_line("policy", effective_response_symmetry_summary.policy),
            )
            progress_emit_text!(
                ctx,
                progress_kv_line("k-mesh mode", effective_response_symmetry_summary.kmesh_mode),
            )
            progress_emit_text!(
                ctx,
                progress_kv_line(
                    "numerical tensor projection",
                    effective_response_symmetry_summary.numerical_tensor_projection_applied,
                ),
            )
            progress_emit_text!(
                ctx,
                progress_kv_line(
                    "machine-readable",
                    effective_response_symmetry_summary.summary_file,
                ),
            )
            classification = effective_response_symmetry_summary.group_classification
            active_group = effective_response_symmetry_summary.active_constraint_group
            progress_emit_text!(ctx, "")
            progress_emit_text!(ctx, "  GROUP CLASSIFICATION")
            if get(classification, "status", nothing) in ("UNRESOLVED", "MULTIPLE_TASK_GROUPS")
                progress_emit_text!(
                    ctx,
                    progress_kv_line("status", get(classification, "status", "UNRESOLVED")),
                )
            else
                structural = get(classification, "structural_space_group", Dict())
                structural_point = get(classification, "structural_point_group", Dict())
                magnetic = get(classification, "magnetic_space_group", Dict())
                full_magnetic_point = get(classification, "full_magnetic_point_group", Dict())
                progress_emit_text!(
                    ctx,
                    progress_kv_line(
                        "space group",
                        "$(get(structural, "hermann_mauguin", "UNRESOLVED")) " *
                        "(#$(get(structural, "international_number", "?")); " *
                        "Hall $(get(structural, "hall_symbol", "?")), " *
                        "hall=$(get(structural, "hall_number", "?")), " *
                        "setting=$(get(structural, "setting", "?")))",
                    ),
                )
                progress_emit_text!(
                    ctx,
                    progress_kv_line(
                        "ordinary point group",
                        get(structural_point, "hermann_mauguin", "UNRESOLVED"),
                    ),
                )
                progress_emit_text!(
                    ctx,
                    progress_kv_line(
                        "magnetic space group",
                        "$(get(magnetic, "type", "UNRESOLVED")); " *
                        "UNI=$(get(magnetic, "uni_number", "NOT_RECORDED")); " *
                        "BNS=$(get(magnetic, "bns_number", "NOT_RECORDED")); " *
                        "OG=$(get(magnetic, "og_number", "NOT_RECORDED"))",
                    ),
                )
                progress_emit_text!(
                    ctx,
                    progress_kv_line(
                        "full magnetic point group H-M (display)",
                        get(full_magnetic_point, "hermann_mauguin", "UNRESOLVED"),
                    ),
                )
                progress_emit_text!(
                    ctx,
                    progress_kv_line(
                        "active constraint group H-M (display)",
                        get(active_group, "hermann_mauguin", "UNRESOLVED"),
                    ),
                )
                for (label, group) in (
                    ("full magnetic point group", full_magnetic_point),
                    ("active constraint group", active_group),
                )
                    progress_emit_text!(
                        ctx,
                        progress_kv_line(
                            "$(label) identity",
                            "class=$(get(group, "magnetic_point_group_number", "?"))",
                        ),
                    )
                    progress_emit_text!(
                        ctx,
                        progress_kv_line(
                            "$(label) display convention",
                            "$(get(group, "symbol_convention", "NOT_RECORDED")); " *
                            "equivalent axis notation=$(get(group, "equivalent_axis_notation", "NOT_RECORDED"))",
                        ),
                    )
                    progress_emit_text!(
                        ctx,
                        progress_kv_line(
                            "$(label) basis transform to input",
                            progress_group_basis_text(group),
                        ),
                    )
                end
                progress_emit_text!(
                    ctx,
                    progress_kv_line(
                        "time reversal included",
                        get(active_group, "include_time_reversal", "NOT_RECORDED"),
                    ),
                )
                progress_emit_text!(
                    ctx,
                    progress_kv_line(
                        "active operations",
                        "order=$(get(active_group, "group_order", "?")), " *
                        "unitary=$(get(active_group, "unitary_operation_count", "?")), " *
                        "antiunitary=$(get(active_group, "antiunitary_operation_count", "?"))",
                    ),
                )
                progress_emit_text!(
                    ctx,
                    progress_kv_line(
                        "detector",
                        "artifact Spglib $(get(active_group, "spglib_version", "NOT_RECORDED")); " *
                        "classifier $(get(active_group, "classifier_spglib_version", "NOT_RECORDED")); " *
                        "symprec=$(get(active_group, "symprec_angstrom", "?")) Angstrom; " *
                        "Seitz tolerance=$(get(active_group, "seitz_translation_tolerance_fractional", "?")) fractional; " *
                        "stability=$(get(active_group, "tolerance_stability", "UNRESOLVED"))",
                    ),
                )
            end
            generator_report = effective_response_symmetry_summary.point_group_generators
            progress_emit_text!(ctx, "")
            progress_emit_text!(ctx, "  POINT-GROUP GENERATORS")
            if get(generator_report, "closure_verified", false) !== true
                progress_emit_text!(
                    ctx,
                    progress_kv_line("status", get(generator_report, "status", "UNRESOLVED")),
                )
            else
                progress_emit_text!(
                    ctx,
                    "    canonical-order greedy irredundant set; not claimed globally minimum",
                )
                for generator in get(generator_report, "generators", Any[])
                    rows = get(generator, "rotation_fractional", Any[])
                    matrix_text = join(["[" * join(string.(row), " ") * "]" for row in rows], "; ")
                    progress_emit_text!(
                        ctx,
                        "    #$(get(generator, "sequence", "?")) " *
                        "$(get(generator, "kind", "?")) " *
                        "$(get(generator, "operation_symbol", "?")) " *
                        "W=$(matrix_text) source=$(get(generator, "source_operation_index", "?"))",
                    )
                end
                progress_emit_text!(
                    ctx,
                    "    closure=PASS reconstructed_order=$(get(generator_report, "reconstructed_group_order", "?"))",
                )
            end
            for summary in effective_response_symmetry_summary.human_summaries
                progress_emit_text!(ctx, "")
                progress_emit_text!(ctx, "  $(summary.title)")
                progress_emit_text!(ctx, "")
                progress_emit_text!(ctx, "    CONVENTION")
                convention_order =
                    summary.quantity in SPIN_HALL_QUANTITIES ?
                    "      component order: (alpha, beta, gamma) = (spin-current direction, electric-field direction, spin-polarization axis)" :
                    "      component order: output/current axes first; optical field indices (b,c) last"
                progress_emit_text!(ctx, convention_order)
                progress_emit_text!(
                    ctx,
                    "      time reversal: $(summary.time_reversal.description)",
                )
                progress_emit_text!(ctx, "")
                progress_emit_text!(ctx, "    CARTESIAN COMPONENTS")
                is_shc = summary.quantity in SPIN_HALL_QUANTITIES
                is_dc_shc = summary.quantity == :spin_hall_conductivity
                if is_shc
                    progress_emit_text!(
                        ctx,
                        @sprintf(
                            "      %-12s %-18s %-18s %-14s %-22s",
                            "Component",
                            "i-type (T-even)",
                            "c-type (T-odd)",
                            "Real part",
                            "Imaginary part",
                        ),
                    )
                    for component in summary.real_imaginary_components
                        i_status =
                            hasproperty(component, :pre_frequency_i_type) ?
                            uppercase(string(component.pre_frequency_i_type)) :
                            uppercase(string(component.real_part))
                        c_status =
                            hasproperty(component, :pre_frequency_c_type) ?
                            uppercase(string(component.pre_frequency_c_type)) :
                            uppercase(string(component.imaginary_part))
                        re_status = uppercase(string(component.real_part))
                        im_status =
                            is_dc_shc ? "IDENTICALLY_ZERO (DC)" :
                            uppercase(string(component.imaginary_part))
                        progress_emit_text!(
                            ctx,
                            @sprintf(
                                "      %-12s %-18s %-18s %-14s %-22s",
                                component.component,
                                i_status,
                                c_status,
                                re_status,
                                im_status,
                            ),
                        )
                    end
                else
                    progress_emit_text!(
                        ctx,
                        @sprintf(
                            "      %-18s %-18s %-18s",
                            "Component",
                            "Real part",
                            "Imaginary part"
                        ),
                    )
                    for component in summary.real_imaginary_components
                        progress_emit_text!(
                            ctx,
                            @sprintf(
                                "      %-18s %-18s %-18s",
                                component.component,
                                uppercase(string(component.real_part)),
                                uppercase(string(component.imaginary_part)),
                            ),
                        )
                    end
                end
                progress_emit_text!(ctx, "")
                progress_emit_text!(ctx, "    SYMMETRY RELATIONS")
                progress_emit_text!(ctx, "")
                first_rel_hdr =
                    is_shc ? "      i-type channel (T-even, Im M_nm)" : "      Real part"
                second_rel_hdr =
                    is_shc ? "      c-type channel (T-odd, Re M_nm)" : "      Imaginary part"
                n_total_comp = length(summary.real_imaginary_components)
                progress_emit_text!(ctx, first_rel_hdr)
                if isempty(summary.real_symmetry_relations)
                    if is_shc &&
                       n_total_comp > 0 &&
                       all(
                           c ->
                               hasproperty(c, :pre_frequency_i_type) &&
                               c.pre_frequency_i_type == :forbidden,
                           summary.real_imaginary_components,
                       )
                        progress_emit_text!(
                            ctx,
                            "        all $(n_total_comp) components forbidden by symmetry",
                        )
                    elseif is_shc
                        progress_emit_text!(
                            ctx,
                            "        (no inter-component relations among allowed i-type components)",
                        )
                    else
                        progress_emit_text!(ctx, "        (none)")
                    end
                else
                    for relation in summary.real_symmetry_relations
                        progress_emit_text!(ctx, "        $(relation)")
                    end
                end
                progress_emit_text!(ctx, "")
                progress_emit_text!(ctx, second_rel_hdr)
                if isempty(summary.imaginary_symmetry_relations)
                    if is_shc &&
                       n_total_comp > 0 &&
                       all(
                           c ->
                               hasproperty(c, :pre_frequency_c_type) &&
                               c.pre_frequency_c_type == :forbidden,
                           summary.real_imaginary_components,
                       )
                        progress_emit_text!(
                            ctx,
                            "        all $(n_total_comp) components forbidden by symmetry",
                        )
                    elseif is_shc
                        progress_emit_text!(
                            ctx,
                            "        (no inter-component relations among allowed c-type components)",
                        )
                    else
                        progress_emit_text!(ctx, "        (none)")
                    end
                else
                    for relation in summary.imaginary_symmetry_relations
                        progress_emit_text!(ctx, "        $(relation)")
                    end
                end
                if summary.calculated_component !== nothing
                    progress_emit_text!(ctx, "")
                    progress_emit_text!(ctx, "    CALCULATED COMPONENT")
                    calculated = summary.calculated_component
                    if hasproperty(calculated, :status)
                        progress_emit_text!(
                            ctx,
                            "  " * progress_kv_line("component", calculated.component),
                        )
                        progress_emit_text!(
                            ctx,
                            "  " * progress_kv_line("status", calculated.status),
                        )
                    else
                        progress_emit_text!(
                            ctx,
                            "  " * progress_kv_line("component", calculated.component),
                        )
                        if is_shc && hasproperty(calculated, :pre_frequency_i_type)
                            progress_emit_text!(
                                ctx,
                                "  " * progress_kv_line(
                                    "i-type (T-even)",
                                    uppercase(string(calculated.pre_frequency_i_type)),
                                ),
                            )
                        end
                        if is_shc && hasproperty(calculated, :pre_frequency_c_type)
                            progress_emit_text!(
                                ctx,
                                "  " * progress_kv_line(
                                    "c-type (T-odd)",
                                    uppercase(string(calculated.pre_frequency_c_type)),
                                ),
                            )
                        end
                        progress_emit_text!(
                            ctx,
                            "  " *
                            progress_kv_line("Real part", uppercase(string(calculated.real_part))),
                        )
                        progress_emit_text!(
                            ctx,
                            "  " * progress_kv_line(
                                "Imaginary part",
                                is_dc_shc ? "IDENTICALLY_ZERO (DC)" :
                                uppercase(string(calculated.imaginary_part)),
                            ),
                        )
                    end
                end
                progress_emit_text!(ctx, "")
                progress_emit_text!(ctx, "    QUALIFICATION")
                progress_emit_text!(ctx, "  " * progress_kv_line("status", summary.qualification))
                progress_emit_text!(
                    ctx,
                    "  " * progress_kv_line("note", summary.qualification_note),
                )
            end
            if effective_response_symmetry_summary.symmetry_warning_count > 0
                progress_emit_text!(ctx, "")
                progress_emit_text!(ctx, "  WARNINGS")
                for warning in effective_response_symmetry_summary.symmetry_warnings
                    progress_emit_text!(ctx, "    $(warning)")
                end
            end
            progress_emit_text!(ctx, "")
        end
        if hasproperty(band_summary, :effective_windows)
            progress_emit_text!(ctx, "BAND SELECTION")
            for (name, value) in pairs(band_summary)
                display_value = name === :groups && value === nothing ? "all bands" : value
                progress_emit_text!(ctx, "  " * progress_kv_line(string(name), display_value))
            end
            progress_emit_text!(ctx, "")
        elseif !isempty(keys(band_summary))
            progress_emit_text!(ctx, "BAND")
            progress_emit_text!(
                ctx,
                "  k-points=$(band_summary.total_kpoints), max Hermiticity residual=$(band_summary.maximum_hermiticity_residual)",
            )
            progress_emit_text!(
                ctx,
                "  replica=$(band_summary.requested_replica_policy) -> $(band_summary.effective_replica_policy), qualification=$(band_summary.qualification)",
            )
            progress_emit_text!(ctx, "")
        end
        if !isempty(keys(qualification_summary))
            progress_emit_text!(ctx, "INPUT AND NUMERICAL STATUS")
            progress_emit_text!(
                ctx,
                "  execution_eligible=$(qualification_summary.execution_eligible)",
            )
            progress_emit_text!(ctx, "  status=$(qualification_summary.qualification_status)")
            progress_emit_text!(
                ctx,
                "  measured_quality_warning=$(qualification_summary.quality_review_recommended)",
            )
            progress_emit_text!(ctx, "")
        end
        progress_emit_text!(ctx, "DONE")
        progress_emit_text!(ctx, "  elapsed      : $(progress_hms(progress_elapsed(ctx)))")
        progress_write_jsonl_event!(
            ctx,
            "run_done";
            extra = [
                "outputs" => outputs,
                "metadata_path" => metadata_path,
                "progress_out_path" => ctx.out_path,
                "progress_jsonl_path" => ctx.jsonl_path,
                "stage_seconds" => copy(ctx.stage_seconds),
                "family_counts" => family_counts,
                "fourier_summary" => fourier_summary,
                "response_symmetry_summary" => response_symmetry_summary,
                "response_symmetry_summaries" => response_symmetry_summaries,
                "band_summary" => band_summary,
                "replica_summary" => replica_summary,
                "qualification_summary" => qualification_summary,
                "system_summary" => ctx.system_summary,
            ],
        )
    finally
        Base.unlock(ctx.lock)
    end
    return nothing
end

"""
Format an exception and append a FAILED text line plus `run_failed` JSONL event; no-op without active progress.
"""
function progress_run_failed!(err)
    ctx = ACTIVE_PROGRESS[]
    ctx === nothing && return nothing
    message = sprint(showerror, err)
    Base.lock(ctx.lock)
    try
        progress_emit_text!(ctx, "[$(progress_hms(progress_elapsed(ctx)))] FAILED   $(message)")
        extra = Pair{String, Any}["error_message" => message]
        if err isa ResponseQualificationError
            summary = response_qualification_summary(err.qualification)
            append!(
                extra,
                Pair{String, Any}[
                    "error_code" => err.code,
                    "execution_eligible" => summary.execution_eligible,
                    "qualification_status" => summary.qualification_status,
                    "production_eligible" => summary.production_eligible,
                    "qualification_reasons" => summary.reasons,
                    "conflicting_contracts" => summary.conflicting_contracts,
                    "unverified_contracts" => summary.unverified_contracts,
                    "input_qualification" => summary.input_qualification,
                ],
            )
        end
        progress_write_jsonl_event!(ctx, "run_failed"; extra)
    finally
        Base.unlock(ctx.lock)
    end
    return nothing
end

"""Merge measured workspace diagnostics over actual evaluations, threads and MPI ranks.

Counts describe eigensystem evaluations (including distinct batch slots), not a
claimed unique point inventory. This performs no model solve or source-tree audit.
"""
function progress_localized_run_diagnostics!(workspaces, comm)
    local_metrics = Dict{Symbol, Float64}()
    function merge_metrics!(target, source)
        for (key, value) in source
            if key in
               (:spectrum_evaluations, :numerical_warning_evaluations, :raw_spectrum_evaluations)
                target[key] = get(target, key, 0.0) + value
            elseif key in (:minimum_metric_eigenvalue, :minimum_band_gap_ev)
                target[key] = min(get(target, key, Inf), value)
            else
                target[key] = max(get(target, key, 0.0), value)
            end
        end
    end
    metric_workspace = false
    for workspace in workspaces
        applicable(nonorthogonal_metric_diagnostics, workspace) || continue
        metric_workspace = true
        record = nonorthogonal_metric_diagnostics(workspace; scope = :workspace)
        record.status == :evaluated && merge_metrics!(local_metrics, record.measurements)
    end
    metric_workspace || return nothing
    rank = bundle_mpi_comm_rank(comm)
    metrics = Dict{Symbol, Float64}()
    for owner in 0:(bundle_mpi_comm_size(comm) - 1)
        packet = bundle_mpi_bcast(rank == owner ? local_metrics : nothing, owner, comm)
        merge_metrics!(metrics, packet)
    end
    raw_evaluated = get(metrics, :raw_spectrum_evaluations, 0.0) > 0.0
    raw_status =
        isempty(metrics) ? :not_evaluated :
        (raw_evaluated ? :evaluated : :not_evaluated_raw_not_retained)
    raw_measurements = if raw_evaluated
        (
            original_normalized_eigen_residual = metrics[:original_normalized_eigen_residual],
            original_metric_normalization_residual = metrics[:original_metric_normalization_residual],
            original_metric_projection_effect = metrics[:original_metric_projection_effect],
        )
    else
        (
            original_normalized_eigen_residual = nothing,
            original_metric_normalization_residual = nothing,
            original_metric_projection_effect = nothing,
        )
    end
    record = (
        status = isempty(metrics) ? :not_evaluated : :evaluated,
        scope = :complete_executed_task,
        measurements = metrics,
        raw_diagnostics_status = raw_status,
        raw_measurements = raw_measurements,
        count_semantics = "actual eigensystem evaluations; cached visits excluded",
        residual_semantics = "maxima over executed evaluations; minimum metric eigenvalue is a minimum",
    )
    ctx = ACTIVE_PROGRESS[]
    if rank == 0 && ctx !== nothing
        Base.lock(ctx.lock) do
            ctx.system_summary["localized_eigensystem_run"] = record
            progress_write_jsonl_event!(
                ctx,
                "localized_eigensystem_run";
                extra = ["localized_eigensystem_run" => record],
            )
            if !isempty(metrics)
                progress_emit_text!(
                    ctx,
                    "  Generalized eigensystem evaluations: $(Int(metrics[:spectrum_evaluations])); warnings: $(Int(metrics[:numerical_warning_evaluations]))",
                )
                progress_emit_text!(
                    ctx,
                    "  Effective maxima: eigen residual=$(metrics[:effective_normalized_eigen_residual]); metric normalization=$(metrics[:effective_metric_normalization_residual])",
                )
                if raw_evaluated
                    progress_emit_text!(
                        ctx,
                        "  Raw-input maxima: eigen residual=$(metrics[:original_normalized_eigen_residual]); metric normalization=$(metrics[:original_metric_normalization_residual]); metric condition maximum=$(metrics[:condition_number])",
                    )
                else
                    progress_emit_text!(
                        ctx,
                        "  Raw-input maxima: raw arrays not retained; not evaluated; metric condition maximum=$(metrics[:condition_number])",
                    )
                end
            end
        end
    end
    return record
end
