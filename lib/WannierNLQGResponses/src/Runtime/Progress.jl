using Dates
using Printf

"""
Mutable root-rank progress state: configuration, paths, timing counters, current task and a lock protecting text/JSONL emission.

The active instance owns report formatting and stage timing only; it does not own numerical accumulators.
"""
mutable struct ProgressContext
    enabled::Bool
    out_path::String
    jsonl_path::String
    start_time::Float64
    cfg::EffectiveTaskConfig
    specs::Vector{NormalizedTaskSpec}
    task_display_records::Vector{NamedTuple}
    current_task_label::String
    run_dir::String
    model_file::String
    model_identity::String
    num_orbitals::Int
    system_name::String
    k_mesh::Union{NTuple{1, Int}, NTuple{2, Int}, NTuple{3, Int}}
    photon_energies::Vector{Float64}
    mpi_size::Int
    execution_mode::String
    matrix_families::Vector{String}
    verbosity::Symbol
    stage_seconds::Dict{String, Float64}
    system_summary::Dict{String, Any}
    write_seconds::Float64
    header_written::Bool
    lock::ReentrantLock
end

const ACTIVE_PROGRESS = Ref{Any}(nothing)

"""
Normalize diagnostic/normal/quiet verbosity aliases; reject unknown selector text.
"""
function progress_verbosity_symbol(value::AbstractString)
    key = _canonical_key(value)
    if key in ("diagnostic", "debug", "detailed")
        return :diagnostic
    elseif key in ("normal", "standard")
        return :normal
    elseif key in ("quiet", "minimal")
        return :quiet
    end
    error("Invalid progress_verbosity=$(value); use \"diagnostic\", \"normal\", or \"quiet\".")
end

"""
Return the product of the one-, two-, or three-dimensional logical k-mesh counts.
"""
function progress_total_k(k_mesh::Union{NTuple{1, Int}, NTuple{2, Int}, NTuple{3, Int}})
    return prod(k_mesh)
end

"""
Render mesh dimensions separated by ` x ` for the runtime report.
"""
function progress_k_mesh_label(k_mesh::Union{NTuple{1, Int}, NTuple{2, Int}, NTuple{3, Int}})
    return join(k_mesh, " x ")
end

"""
Return the current UTC timestamp with millisecond precision and a trailing `Z`.
"""
function progress_timestamp()
    return Dates.format(Dates.now(Dates.UTC), "yyyy-mm-ddTHH:MM:SS.sss") * "Z"
end

"""
Format a nonnegative finite duration as hours:minutes:seconds, or `--:--:--` for invalid durations.
"""
function progress_hms(seconds::Real)
    if !isfinite(seconds) || seconds < 0
        return "--:--:--"
    end
    total = floor(Int, seconds)
    h = total ÷ 3600
    m = (total % 3600) ÷ 60
    s = total % 60
    return @sprintf("%02d:%02d:%02d", h, m, s)
end

"""
Format finite seconds to three decimals with an `s` suffix; display `n/a` for nonfinite values.
"""
function progress_compact_seconds(seconds::Real)
    return isfinite(seconds) ? @sprintf("%.3fs", seconds) : "n/a"
end

"""
Format a finite real value with six significant digits, or `n/a` for nonfinite values.
"""
function progress_format_number(value::Real)
    v = Float64(value)::Float64
    return isfinite(v) ? @sprintf("%.6g", v) : "n/a"
end

"""
Show run-local paths relatively and abbreviate external paths to their parent/basename with an external marker.
"""
function progress_display_path(ctx::ProgressContext, path::AbstractString)
    isempty(path) && return ""
    abs_path = abspath(path)
    abs_run_dir = abspath(ctx.run_dir)
    rel = try
        relpath(abs_path, abs_run_dir)
    catch
        String(path)
    end
    if isabspath(rel) || rel == ".." || startswith(rel, "../")
        return "<external>/" * basename(abs_path)
    end
    return isempty(rel) ? "." : rel
end

"""
Render a fixed-width ASCII progress bar from a percentage clamped to 0–100; nonfinite values count as zero.
"""
function progress_bar(percent::Real; width::Int = 24)
    clamped = isfinite(percent) ? clamp(percent, 0.0, 100.0) : 0.0
    filled = round(Int, width * clamped / 100.0)
    return "[" * repeat("#", filled) * repeat(".", width - filled) * "]"
end

"""
Truncate a string to the requested display width, adding an ellipsis when at least four characters fit.
"""
function progress_text_chunks(value::AbstractString, width::Int)
    chars = collect(value)
    isempty(chars) && return [""]
    return [
        String(chars[index:min(index + width - 1, length(chars))]) for
        index in 1:width:length(chars)
    ]
end

"""Truncate a human-readable value to a bounded display length."""
function progress_short_text(value::AbstractString, width::Int)
    text = String(value)
    length(text) <= width && return text
    width <= 3 && return first(text, width)
    return first(text, width - 3) * "..."
end

"""
Return wall-clock seconds since the progress context's recorded run start.
"""
function progress_elapsed(ctx::ProgressContext)
    return time() - ctx.start_time
end

"""
Escape backslash, double quote, newline, carriage return and tab for progress JSON string values.
"""
function progress_json_escape(value::AbstractString)
    escaped = replace(value, "\\" => "\\\\")
    escaped = replace(escaped, "\"" => "\\\"")
    escaped = replace(escaped, "\n" => "\\n")
    escaped = replace(escaped, "\r" => "\\r")
    escaped = replace(escaped, "\t" => "\\t")
    return escaped
end

"""
Serialize supported progress values to JSON text: nonfinite reals and nothing become null, collections recurse, and dictionary keys are sorted.

Symbols and fallback objects serialize as strings; this helper neither writes files nor mutates inputs.
"""
progress_json_value(value::Nothing) = "null"
"""
Serialize supported progress values to JSON text: nonfinite reals and nothing become null, collections recurse, and dictionary keys are sorted.

Symbols and fallback objects serialize as strings; this helper neither writes files nor mutates inputs.
"""
progress_json_value(value::Bool) = value ? "true" : "false"
"""
Serialize supported progress values to JSON text: nonfinite reals and nothing become null, collections recurse, and dictionary keys are sorted.

Symbols and fallback objects serialize as strings; this helper neither writes files nor mutates inputs.
"""
progress_json_value(value::Integer) = string(value)
"""
Serialize supported progress values to JSON text: nonfinite reals and nothing become null, collections recurse, and dictionary keys are sorted.

Symbols and fallback objects serialize as strings; this helper neither writes files nor mutates inputs.
"""
function progress_json_value(value::Real)
    return isfinite(value) ? string(value) : "null"
end
"""
Serialize supported progress values to JSON text: nonfinite reals and nothing become null, collections recurse, and dictionary keys are sorted.

Symbols and fallback objects serialize as strings; this helper neither writes files nor mutates inputs.
"""
progress_json_value(value::Symbol) = progress_json_value(string(value))
"""
Serialize supported progress values to JSON text: nonfinite reals and nothing become null, collections recurse, and dictionary keys are sorted.

Symbols and fallback objects serialize as strings; this helper neither writes files nor mutates inputs.
"""
progress_json_value(value::AbstractString) = "\"" * progress_json_escape(value) * "\""
"""
Serialize supported progress values to JSON text: nonfinite reals and nothing become null, collections recurse, and dictionary keys are sorted.

Symbols and fallback objects serialize as strings; this helper neither writes files nor mutates inputs.
"""
Base.@nospecializeinfer Base.@noinline function progress_json_value(
    @nospecialize(values::AbstractVector)
)
    return "[" * join(progress_json_value.(values), ",") * "]"
end
"""
Serialize supported progress values to JSON text: nonfinite reals and nothing become null, collections recurse, and dictionary keys are sorted.

Symbols and fallback objects serialize as strings; this helper neither writes files nor mutates inputs.
"""
Base.@nospecializeinfer Base.@noinline function progress_json_value(@nospecialize(values::Tuple))
    return progress_json_value(collect(values))
end
"""
Serialize supported progress values to JSON text: nonfinite reals and nothing become null, collections recurse, and dictionary keys are sorted.

Symbols and fallback objects serialize as strings; this helper neither writes files nor mutates inputs.
"""
Base.@nospecializeinfer Base.@noinline function progress_json_value(
    @nospecialize(value::NamedTuple)
)
    json_pairs = [
        "\"" * progress_json_escape(string(k)) * "\":" * progress_json_value(v) for
        (k, v) in zip(keys(value), values(value))
    ]
    return "{" * join(json_pairs, ",") * "}"
end
"""
Serialize supported progress values to JSON text: nonfinite reals and nothing become null, collections recurse, and dictionary keys are sorted.

Symbols and fallback objects serialize as strings; this helper neither writes files nor mutates inputs.
"""
Base.@nospecializeinfer Base.@noinline function progress_json_value(
    @nospecialize(value::AbstractDict)
)
    entries = collect(pairs(value))
    sort!(entries; by = entry -> string(entry.first))
    json_pairs = [
        "\"" * progress_json_escape(string(k)) * "\":" * progress_json_value(v) for
        (k, v) in entries
    ]
    return "{" * join(json_pairs, ",") * "}"
end
"""
Serialize supported progress values to JSON text: nonfinite reals and nothing become null, collections recurse, and dictionary keys are sorted.

Symbols and fallback objects serialize as strings; this helper neither writes files nor mutates inputs.
"""
progress_json_value(value) = progress_json_value(string(value))

"""
Append a timestamped event with elapsed seconds and supplied extra fields to the context's JSONL file.
"""
function progress_write_jsonl_event!(
    ctx::ProgressContext,
    event::AbstractString;
    extra = Pair{String, Any}[],
)
    pairs = Pair{String, Any}[
        "event" => String(event),
        "timestamp" => progress_timestamp(),
        "elapsed_seconds" => progress_elapsed(ctx),
        "task" => "task_bundle",
        "task_label" => ctx.current_task_label,
        "tasks" => [
            (id = record.id, label = record.spec.label) for record in ctx.task_display_records
        ],
        "calculation" => unique(
            string(record.spec.calculation) for record in ctx.task_display_records
        ),
        "execution_mode" => ctx.execution_mode,
        "matrix_families" => ctx.matrix_families,
        "rank" => 0,
        "mpi_size" => ctx.mpi_size,
    ]
    append!(pairs, extra)
    line =
        "{" *
        join(
            ["\"" * progress_json_escape(k) * "\":" * progress_json_value(v) for (k, v) in pairs],
            ",",
        ) *
        "}"
    open(ctx.jsonl_path, "a") do io
        println(io, line)
    end
    return nothing
end

"""
Append one newline-terminated report line to the context's text output file.
"""
function progress_append_text!(ctx::ProgressContext, line::AbstractString)
    open(ctx.out_path, "a") do io
        println(io, line)
    end
    return nothing
end

"""
Append a report line to disk, print it to stdout and flush stdout; return nothing.
"""
function progress_emit_text!(ctx::ProgressContext, line::AbstractString)
    progress_append_text!(ctx, line)
    println(line)
    flush(stdout)
    return nothing
end

"""
Emit report lines in order through the shared text-file/stdout writer.
"""
function progress_emit_lines!(ctx::ProgressContext, lines::Vector{String})
    for line in lines
        progress_emit_text!(ctx, line)
    end
    return nothing
end

"""
Describe the photon-energy range and count in eV, with explicit empty and singleton forms.
"""
function progress_photon_energy_summary(photon_energies::Vector{Float64})
    if isempty(photon_energies)
        return "(empty)"
    elseif length(photon_energies) == 1
        return @sprintf("%.6f eV  (1 point)", photon_energies[1])
    end
    return @sprintf(
        "%.6f -> %.6f eV  (%d points)",
        minimum(photon_energies),
        maximum(photon_energies),
        length(photon_energies)
    )
end

"""
Format one indented report key/value pair with a fixed minimum key width.
"""
function progress_kv_line(label::AbstractString, value)
    return @sprintf("    %-18s : %s", label, string(value))
end

"""Return whether a normalized task is dispatched by the dedicated band-spectrum executor."""
function progress_is_band_structure_task(spec::NormalizedTaskSpec)
    definition = task_definition(spec.quantity, spec.method, spec.calculation)
    definition === nothing && error("Missing TaskDefinition for $(spec.label).")
    return definition.executor == EXECUTOR_BAND_STRUCTURE
end

"""
Build report lines for effective band-path or response numerical controls without writing them.
"""
function progress_numerics_lines(ctx::ProgressContext)
    cfg = ctx.cfg
    if progress_is_band_structure_task(ctx.specs[1])
        point_count =
            sum(cfg.kpoints_per_segment) - length(cfg.kpoints_per_segment) +
            length(cfg.kpath_branches)
        return String[
            "NUMERICS",
            "  K path",
            progress_kv_line("nodes", length(cfg.kpath_nodes)),
            progress_kv_line("segments", length(cfg.kpoints_per_segment)),
            progress_kv_line("total k-points", point_count),
            progress_kv_line("points/segment", cfg.kpoints_per_segment),
            progress_kv_line("E_ref", "$(cfg.fermi_energy) eV"),
            progress_kv_line("Hermiticity tol", cfg.band_hermiticity_tolerance),
            progress_kv_line("replica policy", cfg.real_space_replica_policy),
            progress_kv_line(
                "wsvec file",
                isnothing(cfg.wsvec_file) ? "not provided" :
                progress_display_path(ctx, cfg.wsvec_file),
            ),
            progress_kv_line("mp_grid", isnothing(cfg.mp_grid) ? "not provided" : cfg.mp_grid),
            "",
        ]
    end
    photon_energy_range =
        isempty(ctx.photon_energies) ? "(empty)" :
        @sprintf("%.6f -> %.6f eV", minimum(ctx.photon_energies), maximum(ctx.photon_energies),)
    shc_task = all(s -> s.quantity in SPIN_HALL_QUANTITIES, ctx.specs) && cfg.spin_hall !== nothing
    smearing_lines = if shc_task
        shc_b = cfg.spin_hall.broadening_ev
        String[
            progress_kv_line(
                "type",
                iszero(shc_b) ? "Lorentzian (clean intrinsic limit)" : "Lorentzian",
            ),
            progress_kv_line("broadening_ev", @sprintf("%.6g eV", shc_b)),
            progress_kv_line("input_semantics", cfg.spin_hall.input_semantics),
        ]
    else
        String[
            progress_kv_line("type", cfg.broadening_type),
            progress_kv_line("broadening", @sprintf("%.6g eV", cfg.broadening)),
            progress_kv_line(
                "denominator_regularization",
                @sprintf("%.6g eV", cfg.denominator_regularization),
            ),
            progress_kv_line("transition_window_factor", cfg.transition_window_factor),
        ]
    end
    tensor_lines = if any(s -> s.calculation == :kslice, ctx.specs)
        String[progress_kv_line("tensor_indices", cfg.tensor_indices)]
    elseif all(s -> s.quantity == :band_structure, ctx.specs)
        String[]
    else
        String[progress_kv_line("tensor_selection", "full tensor (integral)")]
    end
    lines = String[
        "NUMERICS",
        "  Mesh",
        progress_kv_line("k mesh", progress_k_mesh_label(ctx.k_mesh)),
        progress_kv_line("total k-points", progress_total_k(ctx.k_mesh)),
        progress_kv_line("dimension", cfg.spatial_dimension),
        progress_kv_line("replica policy", cfg.real_space_replica_policy),
        progress_kv_line(
            "wsvec file",
            isnothing(cfg.wsvec_file) ? "not provided" : progress_display_path(ctx, cfg.wsvec_file),
        ),
        progress_kv_line("mp_grid", isnothing(cfg.mp_grid) ? "not provided" : cfg.mp_grid),
        "",
        "  Energy grid",
        progress_kv_line("photon_energies range", photon_energy_range),
        progress_kv_line("photon_energies points", length(ctx.photon_energies)),
        progress_kv_line(
            "fermi energies",
            isempty(cfg.fermi_energies) ? "$(cfg.fermi_energy) eV" :
            "$(first(cfg.fermi_energies)) -> $(last(cfg.fermi_energies)) eV ($(length(cfg.fermi_energies)) points)",
        ),
        progress_kv_line("temperature", "$(cfg.temperature) K"),
        "",
        "  Smearing / screening",
        smearing_lines...,
        "",
        "  Bands / tensor",
        progress_kv_line(
            "band_window_size",
            cfg.band_window_size == -1 ? "all bands" : cfg.band_window_size,
        ),
        tensor_lines...,
        progress_kv_line(
            "band_selection",
            cfg.band_selection == -1 ? "all bands" : cfg.band_selection,
        ),
        "",
        "  Momentum / finite difference",
        progress_kv_line("photon_momentum", "$(cfg.photon_momentum) Ang^-1"),
        progress_kv_line(
            "finite_difference_step",
            cfg.derivative_backend == :analytic ?
            "not applicable (analytic derivative backend)" :
            "$(cfg.finite_difference_step) Ang^-1",
        ),
    ]
    if ctx.specs[1].calculation == :kslice
        append!(
            lines,
            String[
                "",
                "  K-slice geometry",
                progress_kv_line("origin", cfg.kslice_origin),
                progress_kv_line("vector_1", cfg.kslice_vector_1),
                progress_kv_line("vector_2", cfg.kslice_vector_2),
            ],
        )
    end
    if Symbol(_canonical_key(cfg.response_symmetry_kmesh_mode)) == :full &&
       !cfg.response_symmetry_report_enabled
        append!(lines, String["", progress_kv_line("response symmetry report", "DISABLED")])
    else
        append!(
            lines,
            String[
                "",
                "  Response symmetry",
                progress_kv_line(
                    "status",
                    cfg.response_symmetry_file === nothing ? "NOT_CONFIGURED" : "CONFIGURED",
                ),
                progress_kv_line("report_enabled", cfg.response_symmetry_report_enabled),
                progress_kv_line(
                    "artifact",
                    cfg.response_symmetry_file === nothing ? "NOT_CONFIGURED" :
                    cfg.response_symmetry_file,
                ),
                progress_kv_line("policy", cfg.response_symmetry_policy),
                progress_kv_line("kmesh_mode", cfg.response_symmetry_kmesh_mode),
            ],
        )
    end
    push!(lines, "")
    return lines
end

"""
List the expected task output basenames using validated band/subspace and real/imaginary naming rules.
"""
function progress_output_names(
    ctx::ProgressContext,
    spec::NormalizedTaskSpec,
    cfg::EffectiveTaskConfig = ctx.cfg,
)
    if spec.quantity in SPIN_HALL_QUANTITIES
        return string(spec.quantity, spec.calculation == :kslice ? "_kslice.dat" : ".dat")
    elseif spec.quantity == :intrinsic_ahc
        return "intrinsic_ahc_total.dat"
    elseif spec.quantity == :linear_transport
        return "linear_transport_drude.dat, linear_transport_quantum_metric.dat, " *
               "linear_transport_berry_curvature.dat, linear_transport_total.dat"
    elseif spec.quantity == :linear_optical_response
        return "linear_optical_response_drude.dat, linear_optical_response_quantum_metric.dat, " *
               "linear_optical_response_berry_curvature.dat, linear_optical_response_total.dat"
    elseif spec.quantity == :orbital_magnetization
        return "orbital_magnetization_srocc.dat, orbital_magnetization_cmocc.dat, " *
               "orbital_magnetization_total.dat"
    elseif spec.quantity in BERRY_MULTIPOLE_QUANTITIES
        stem =
            ctx.system_name *
            (spec.quantity == :berry_curvature_dipole_conductivity ? "_bcdc" : "_bcqc") *
            (spec.calculation == :kslice ? "k" : "")
        return "$(stem)_moments.dat, $(stem)_conductivity.dat"
    elseif spec.quantity == :second_harmonic_generation
        names =
            cfg.shg_response == :susceptibility ? ("chi",) :
            cfg.shg_response == :conductivity ? ("sigma",) : ("chi", "sigma")
        comp =
            spec.calculation == :kslice ? join("xyz"[axis] for axis in cfg.tensor_indices) :
            "<comp>"
        return join(("shg_$(name)_$(comp).dat" for name in names), ", ")
    elseif spec.quantity == :jerk_current
        proj = cfg.third_order === nothing ? :ordered : cfg.third_order.projection
        comp =
            spec.calculation == :kslice ? join("xyz"[axis] for axis in cfg.tensor_indices) :
            "<comp>"
        return "jc_G_$(proj)_$(comp).dat"
    elseif spec.quantity == :third_harmonic_generation
        opts = cfg.third_order
        forms =
            opts === nothing ? ("regrouped",) :
            opts.formulation == :both ? ("unregrouped", "regrouped") :
            opts.formulation == :unregrouped ? ("unregrouped",) : ("regrouped",)
        obs =
            opts === nothing ? ("sigma", "chi") :
            opts.response == :both ? ("sigma", "chi") :
            opts.response == :conductivity ? ("sigma",) : ("chi",)
        comp =
            spec.calculation == :kslice ? join("xyz"[axis] for axis in cfg.tensor_indices) :
            "<comp>"
        return join(("thg_$(form)_$(ob)_$(comp).dat" for form in forms for ob in obs), ", ")
    elseif spec.quantity == :band_structure
        return join(
            (
                result_filename(ctx.system_name, spec.quantity, spec.method, spec.calculation),
                "$(ctx.system_name)_kpath.json",
            ),
            ", ",
        )
    end
    if spec.calculation == :kslice
        if is_band_resolved_real_kslice_quantity(spec.quantity)
            num_orbitals = ctx.num_orbitals
            groups =
                spec.quantity == :berry_curvature ?
                normalize_berry_band_selection(cfg.band_selection, num_orbitals) :
                normalize_quantum_metric_band_selection(cfg.band_selection, num_orbitals)
            outputs = String[
                result_filename(
                    ctx.system_name,
                    spec.quantity,
                    spec.method,
                    spec.calculation;
                    band = band_group_output_label(group),
                ) for group in groups
            ]
            if isempty(groups) || real_kslice_band_groups_include_sum(groups)
                push!(
                    outputs,
                    result_filename(
                        ctx.system_name,
                        spec.quantity,
                        spec.method,
                        spec.calculation;
                        band = :sum,
                    ),
                )
            end
            return join(outputs, ", ")
        elseif is_interband_quantum_geometry_quantity(spec.quantity)
            return result_filename(ctx.system_name, spec.quantity, spec.method, spec.calculation)
        elseif is_target_group_real_kslice_quantity(spec.quantity)
            num_orbitals = ctx.num_orbitals
            groups = if spec.quantity == :berry_curvature_dipole
                validate_berry_curvature_dipole_band_selection(cfg.band_selection, num_orbitals)
            elseif spec.quantity == :berry_curvature_quadrupole
                validate_berry_curvature_quadrupole_band_selection(cfg.band_selection, num_orbitals)
            elseif spec.quantity == :quantum_metric_dipole
                validate_quantum_metric_dipole_band_selection(cfg.band_selection, num_orbitals)
            elseif spec.quantity == :quantum_metric_quadrupole
                validate_quantum_metric_quadrupole_band_selection(cfg.band_selection, num_orbitals)
            else
                validate_quantum_christoffel_band_selection(cfg.band_selection, num_orbitals)
            end
            return join(
                (
                    result_filename(
                        ctx.system_name,
                        spec.quantity,
                        spec.method,
                        spec.calculation;
                        band = band_group_output_label(group),
                    ) for group in groups
                ),
                ", ",
            )
        end
        return join(
            (
                result_filename(
                    ctx.system_name,
                    spec.quantity,
                    spec.method,
                    spec.calculation;
                    part = :r,
                ),
                result_filename(
                    ctx.system_name,
                    spec.quantity,
                    spec.method,
                    spec.calculation;
                    part = :i,
                ),
            ),
            ", ",
        )
    end
    return result_filename(ctx.system_name, spec.quantity, spec.method, spec.calculation)
end

"""Prefix every comma-separated output basename with its public task directory."""
function progress_prefix_task_outputs(task_id::AbstractString, outputs::AbstractString)
    return join((joinpath(task_id, strip(output)) for output in split(outputs, ',')), ", ")
end

"""
Resolve a task's matrix-family label through its registry definition; reject missing definitions.
"""
function progress_spec_family_label(spec::NormalizedTaskSpec, cfg::EffectiveTaskConfig)
    definition = task_definition(spec.quantity, spec.method, spec.calculation)
    definition === nothing && error("Missing TaskDefinition for $(spec.label).")
    return matrix_family_label(definition, cfg)
end

"""
Return the reciprocal lattice used in the system report via the shared row-lattice conversion.
"""
function progress_reciprocal_lattice(lattice)
    return reciprocal_lattice(lattice)
end

"""
Format one labeled three-component lattice row with its explicit unit string.
"""
function progress_lattice_line(label::AbstractString, row, unit::AbstractString)
    x1 = Float64(row[1])::Float64
    x2 = Float64(row[2])::Float64
    x3 = Float64(row[3])::Float64
    return @sprintf(
        "    %-2s  %12.6f  %12.6f  %12.6f  %s",
        String(label)::String,
        x1,
        x2,
        x3,
        String(unit)::String
    )
end

"""
Build the ordered task table with quantity, method, calculation, matrix family and expected output columns.
"""
function progress_task_table_lines(ctx::ProgressContext)
    records = ctx.task_display_records
    isempty(records) && return String["TASK BUNDLE", "  (empty)", ""]
    row_labels = ("quantity", "method", "calculation", "matrix family", "output")
    row_values = [
        begin
            output = progress_output_names(ctx, record.spec, record.cfg)
            length(records) > 1 && (output = progress_prefix_task_outputs(record.id, output))
            String[
                canonical_quantity_name(record.spec.quantity),
                canonical_method_name(record.spec.method),
                canonical_calculation_name(record.spec.calculation),
                progress_spec_family_label(record.spec, record.cfg),
                output,
            ]
        end for record in records
    ]
    field_width = maximum(length, ("field", row_labels...))
    column_widths = [
        max(
            length(String(record.id)),
            maximum(length(row_values[index][row]) for row in eachindex(row_labels)),
        ) for (index, record) in pairs(records)
    ]
    column_widths = clamp.(column_widths, 8, 36)
    border =
        "  +" *
        repeat("-", field_width + 2) *
        "+" *
        join((repeat("-", width + 2) * "+" for width in column_widths))
    function table_rows(label::AbstractString, values)
        chunks = [
            progress_text_chunks(string(value), width) for
            (value, width) in zip(values, column_widths)
        ]
        return [
            "  | " *
            rpad(index == 1 ? label : "", field_width) *
            " | " *
            join(
                [
                    rpad(index <= length(parts) ? parts[index] : "", width) for
                    (parts, width) in zip(chunks, column_widths)
                ],
                " | ",
            ) *
            " |" for index in 1:maximum(length, chunks)
        ]
    end
    lines = String["TASK BUNDLE", border]
    append!(lines, table_rows("field", [record.id for record in records]))
    push!(lines, border)
    for (row, label) in pairs(row_labels)
        append!(lines, table_rows(label, [values[row] for values in row_values]))
    end
    push!(lines, border)
    push!(lines, "")
    return lines
end

"""
Build system-report lines from the recorded model hash, orbitals, R count and real/reciprocal lattice geometry.
"""
function progress_system_lines(ctx::ProgressContext)
    summary = ctx.system_summary
    lattice = summary["lattice_vectors_ang"]
    reciprocal = summary["reciprocal_lattice_vectors_inv_ang"]
    lines = String[
        "SYSTEM",
        @sprintf("  %-18s : %s", "Model file", progress_display_path(ctx, ctx.model_file)),
        @sprintf("  %-18s : %d", "Wannier orbitals", Int(summary["num_orbitals"])::Int),
        @sprintf("  %-18s : %d", "R points", Int(summary["num_r_vectors"])::Int),
        @sprintf(
            "  %-18s : %s Ang^3",
            "Cell volume",
            progress_format_number(Float64(summary["cell_volume_ang3"])::Float64)
        ),
        "",
        "  Real-space lattice vectors (Ang)",
        progress_lattice_line("a1", lattice[1], "Ang"),
        progress_lattice_line("a2", lattice[2], "Ang"),
        progress_lattice_line("a3", lattice[3], "Ang"),
        "",
        "  Reciprocal lattice vectors (1/Ang)",
        progress_lattice_line("b1", reciprocal[1], "1/Ang"),
        progress_lattice_line("b2", reciprocal[2], "1/Ang"),
        progress_lattice_line("b3", reciprocal[3], "1/Ang"),
        "",
        "  Convention: row-lattice, R_cart = R_frac(row) * lattice; q_frac = lattice * q_cart / 2pi",
        "",
    ]
    if haskey(summary, "localized_representation")
        representation = summary["localized_representation"]
        raw_retained = get(summary, "localized_raw_arrays_retained", true)
        retention_note = raw_retained ? "raw input retained" : "raw arrays not retained"
        append!(lines, ["  Localized operators: consistent effective H/S/r; $(retention_note)"])
        for (label, values) in
            (("Raw defects", representation.raw), ("Effective defects", representation.effective))
            push!(
                lines,
                "  $(label): H=$(values.hamiltonian_max_entry_ev) eV; S=$(values.overlap_max_entry); r=$(values.position_translation_max_entry_angstrom) Ang",
            )
        end
        adjustment = representation.adjustment
        push!(
            lines,
            "  Adjustment: H=$(adjustment.hamiltonian_max_entry_ev) eV; S=$(adjustment.overlap_max_entry); r=$(adjustment.position_max_entry_angstrom) Ang",
        )
        push!(lines, "  Reporting warning: $(representation.exceeds_reporting_tolerance)")
        push!(lines, "")
    end
    return lines
end

"""Resolve the response progress cadence in percent from explicit configuration or the new environment variable."""
function effective_progress_percent_interval(cfg::EffectiveTaskConfig)
    configured = cfg.progress_percent_interval
    interval =
        configured === nothing ? env_int("WANNIERNLQG_PROGRESS_PERCENT_INTERVAL", 5) : configured
    1 <= interval <= 100 || throw(
        ArgumentError(
            "Invalid progress percent interval=$(interval); use an integer from 1 through 100.",
        ),
    )
    return Int(interval)
end

"""
Return true once when completion first crosses a configured percentage milestone.

The atomic milestone makes concurrent workers monotone and duplicate-free. Completion always emits at 100%.
"""
function progress_percent_milestone_crossed!(
    last_milestone::Threads.Atomic{Int},
    completed::Integer,
    total::Integer,
    interval::Integer,
)
    total <= 0 && return false
    actual_percent = clamp(fld(100 * Int(completed), Int(total)), 0, 100)
    candidate = completed >= total ? 100 : fld(actual_percent, interval) * interval
    candidate <= 0 && return false
    while true
        previous = last_milestone[]
        candidate <= previous && return false
        Threads.atomic_cas!(last_milestone, previous, candidate) == previous && return true
    end
end

"""
Describe progress verbosity, percentage cadence and MPI/thread execution controls from the active context.
"""
function progress_run_control_lines(ctx::ProgressContext)
    cfg = ctx.cfg
    interval = effective_progress_percent_interval(cfg)
    return String[
        "RUN CONTROLS",
        @sprintf("  %-18s : %s", "progress enabled", "true"),
        @sprintf("  %-18s : %s", "verbosity", "$(ctx.verbosity)  (quiet | normal | diagnostic)"),
        @sprintf("  %-18s : every %d%%", "interval", interval),
        @sprintf(
            "  %-18s : %s",
            "timing",
            "stage timers; k-loop progress uses k-loop elapsed time"
        ),
        "",
    ]
end

include("ProgressHeader.jl")
include("ProgressEvents.jl")
include("ProgressSummary.jl")
