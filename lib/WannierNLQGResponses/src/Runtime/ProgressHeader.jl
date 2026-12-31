"""
Truncate the text report, emit the banner/task/numerics/control header, and mark the header as written.
"""
function progress_write_header!(ctx::ProgressContext)
    cfg = ctx.cfg
    open(ctx.out_path, "w") do io
    end
    lines = String[
        repeat("=", 88),
        " WannierNLQG runtime report",
        repeat("=", 88),
        "BANNER",
        "  Started      : $(Dates.format(Dates.now(), "yyyy-mm-dd HH:MM:SS"))",
        "  Julia        : $(VERSION)",
        "  Parallel     : MPI ranks=$(ctx.mpi_size), Julia threads/rank=$(Threads.nthreads())",
        "  Execution    : $(ctx.execution_mode)",
        "  Output prefix: $(ctx.system_name)",
        "  Run directory: $(progress_display_path(ctx, ctx.run_dir))",
        "  Progress log : $(progress_display_path(ctx, ctx.out_path))",
        "  Progress JSON: $(progress_display_path(ctx, ctx.jsonl_path))",
        "",
    ]
    append!(lines, progress_system_lines(ctx))
    append!(lines, progress_task_table_lines(ctx))
    append!(lines, progress_numerics_lines(ctx))
    append!(lines, progress_run_control_lines(ctx))
    progress_emit_lines!(ctx, lines)
    ctx.header_written = true
    return nothing
end

"""
Capture owned full row-lattice geometry from the loaded model for metadata and progress.

The snapshot uses Angstrom and never authenticates a source file or borrows model storage.
"""
function runtime_model_geometry(model)
    lattice = model.lattice
    size(lattice) == (3, 3) && all(isfinite, lattice) && det(lattice) != 0 ||
        throw(ArgumentError("loaded model lattice must be finite nonsingular 3x3"))
    return (
        schema = "wanniernlqg.model-geometry/1",
        lattice_rows_angstrom = [Float64[lattice[i, j] for j in 1:3] for i in 1:3],
        lattice_convention = "row-lattice: R_cart = R_frac(row) * lattice; q_frac = lattice * q_cart / 2pi",
    )
end

"""
Record model dimensions and lattice geometry under the progress lock and emit the corresponding system event.

Return without side effects when no progress context is active.
"""
function progress_system_summary!(model)
    ctx = ACTIVE_PROGRESS[]
    ctx === nothing && return nothing
    Base.lock(ctx.lock)
    try
        geometry = runtime_model_geometry(model)
        lattice = model.lattice
        reciprocal = progress_reciprocal_lattice(lattice)
        cell_volume = abs(det(lattice))
        ctx.system_summary = Dict{String, Any}(
            "model_file" => ctx.model_file,
            "model_identity" => ctx.model_identity,
            "num_orbitals" => model.num_orbitals,
            "num_r_vectors" => model.num_r_vectors,
            "cell_volume_ang3" => cell_volume,
            "lattice_vectors_ang" => geometry.lattice_rows_angstrom,
            "reciprocal_lattice_vectors_inv_ang" =>
                [Float64[reciprocal[i, j] for j in 1:3] for i in 1:3],
            "lattice_convention" => geometry.lattice_convention,
        )
        if model isa NonorthogonalLocalizedModel
            ctx.system_summary["localized_representation"] = model.representation_diagnostics
            ctx.system_summary["localized_raw_arrays_retained"] = model.raw_arrays_retained
        end
        if !ctx.header_written
            progress_write_header!(ctx)
            progress_write_jsonl_event!(
                ctx,
                "system_summary";
                extra = ["system_summary" => ctx.system_summary],
            )
        end
    finally
        Base.unlock(ctx.lock)
    end
    return nothing
end

"""
Emit a timestamped notice to text/stdout and JSONL under the context lock; return false when progress is inactive.
"""
function progress_notice!(message::AbstractString)
    ctx = ACTIVE_PROGRESS[]
    ctx === nothing && return false
    Base.lock(ctx.lock)
    try
        line = "[$(progress_hms(progress_elapsed(ctx)))] NOTICE    $(message)"
        progress_emit_text!(ctx, line)
        progress_write_jsonl_event!(ctx, "notice"; extra = ["message" => String(message)])
    finally
        Base.unlock(ctx.lock)
    end
    return true
end

"""
Record the chosen Fourier backend, explicit factors and memory/decomposition summary under the progress lock.
"""
function progress_fourier_line(summary; grid = nothing, local_kpoints = nothing, lanes = nothing)
    getfieldvalue(key, default) =
        summary isa AbstractDict ? get(summary, string(key), default) :
        hasproperty(summary, key) ? getproperty(summary, key) : default
    backend = string(getfieldvalue(:backend, "unknown"))
    tasks = getfieldvalue(:task_signatures, String[])
    parts = String["FOURIER   " * backend]
    isempty(tasks) || push!(parts, "task=" * join(tasks, ","))
    isnothing(grid) || push!(parts, "grid=" * join(grid, "x"))
    isnothing(local_kpoints) || push!(parts, "local_kpoints=$(local_kpoints)")
    isnothing(lanes) || push!(parts, "lanes=$(lanes)")
    source = string(getfieldvalue(:factor_source, "not_applicable"))
    if startswith(source, "auto_fallback_")
        push!(parts, "fallback=" * replace(source, "auto_fallback_" => ""))
    elseif backend != "direct"
        push!(parts, "FFT workspace bytes=$(getfieldvalue(:estimated_memory_bytes, 0))")
    end
    return join(parts, " | ")
end

"""Emit one human plan line and preserve its complete structured Fourier audit event."""
function progress_fourier_backend!(
    summary::NamedTuple;
    grid = nothing,
    local_kpoints = nothing,
    lanes = nothing,
)
    ctx = ACTIVE_PROGRESS[]
    ctx === nothing && return nothing
    Base.lock(ctx.lock)
    try
        line =
            "[$(progress_hms(progress_elapsed(ctx)))] " *
            progress_fourier_line(summary; grid, local_kpoints, lanes)
        progress_emit_text!(ctx, line)
        extra = Pair{String, Any}[string(key) => getproperty(summary, key) for key in keys(summary)]
        append!(
            extra,
            ["display_grid" => grid, "local_kpoints" => local_kpoints, "reduction_lanes" => lanes],
        )
        progress_write_jsonl_event!(ctx, "fourier_backend"; extra)
    finally
        Base.unlock(ctx.lock)
    end
    return nothing
end

"""
Record the immutable response-symmetry execution contract before the k loop.
"""
function progress_response_symmetry!(summary::NamedTuple)
    ctx = ACTIVE_PROGRESS[]
    ctx === nothing && return nothing
    Base.lock(ctx.lock)
    try
        line =
            "[$(progress_hms(progress_elapsed(ctx)))] SYMMETRY  status=$(summary.status) " *
            "policy=$(summary.policy) representatives=$(summary.representative_kpoint_count)/$(summary.full_kpoint_count) " *
            "reduction_factor=$(@sprintf("%.6g", Float64(summary.reduction_factor)::Float64))"
        progress_emit_text!(ctx, line)
        progress_emit_text!(ctx, "  artifact=$(summary.artifact_file)")
        progress_emit_text!(
            ctx,
            "  kmesh_mode=$(summary.kmesh_mode), numerical_tensor_projection_applied=$(summary.numerical_tensor_projection_applied)",
        )
        if summary.symmetry_warning_count > 0
            progress_emit_text!(ctx, "  warnings=$(summary.symmetry_warning_count)")
            for warning in summary.symmetry_warnings
                progress_emit_text!(ctx, "  WARNING: $(warning)")
            end
        end
        progress_write_jsonl_event!(
            ctx,
            "response_symmetry_plan";
            extra = [string(key) => getproperty(summary, key) for key in keys(summary)],
        )
    finally
        Base.unlock(ctx.lock)
    end
    return nothing
end

"""Record the unified execution/production qualification before the numerical loop."""
function progress_response_qualification!(qualification::ResponseQualificationResult)
    ctx = ACTIVE_PROGRESS[]
    ctx === nothing && return nothing
    summary = response_qualification_summary(qualification)
    Base.lock(ctx.lock)
    try
        progress_emit_text!(
            ctx,
            "[$(progress_hms(progress_elapsed(ctx)))] INPUT     " *
            "execution=$(summary.execution_eligible) status=$(summary.qualification_status)",
        )
        # Detailed historical qualification and contract records remain in the
        # structured event. They do not label an ordinary calculation non-research.
        progress_write_jsonl_event!(
            ctx,
            "response_qualification";
            extra = [string(key) => getproperty(summary, key) for key in keys(summary)],
        )
    finally
        Base.unlock(ctx.lock)
    end
    return nothing
end

"""
Create root-rank progress state and initialize report/event files when enabled.

Non-root or disabled execution clears the active context; configuration and matrix-family labels are retained for later reporting.
"""
function progress_start!(
    cfg::EffectiveTaskConfig,
    ctx::RunContext,
    execution_mode::AbstractString = "fused_kloop",
    matrix_families::Vector{String} = String[],
    ;
    task_display_records = nothing,
)
    if !cfg.progress_enabled || !mpi_is_root_process()
        ACTIVE_PROGRESS[] = nothing
        return nothing
    end

    display_records = if task_display_records === nothing
        NamedTuple[(id = "task_$(index)", spec = spec, cfg = cfg) for (index, spec) in pairs(ctx.specs)]
    else
        NamedTuple[
            (id = String(record.id), spec = record.spec, cfg = record.cfg) for
            record in task_display_records
        ]
    end
    progress_ctx = ProgressContext(
        true,
        ctx.progress_out_path,
        ctx.progress_jsonl_path,
        time(),
        cfg,
        ctx.specs,
        display_records,
        "",
        ctx.run_dir,
        ctx.model_file,
        ctx.model_identity,
        ctx.num_orbitals,
        ctx.system_name,
        cfg.k_mesh,
        Float64[x for x in cfg.photon_energies],
        mpi_process_size(),
        String(execution_mode),
        String[x for x in matrix_families],
        progress_verbosity_symbol(cfg.progress_verbosity),
        Dict{String, Float64}(),
        Dict{String, Any}(),
        0.0,
        false,
        ReentrantLock(),
    )
    ACTIVE_PROGRESS[] = progress_ctx
    try
        open(progress_ctx.out_path, "w") do io
        end
        open(progress_ctx.jsonl_path, "w") do io
        end
        band_calculation = progress_is_band_structure_task(ctx.specs[1])
        total_k_global =
            band_calculation ?
            sum(cfg.kpoints_per_segment) - length(cfg.kpoints_per_segment) +
            length(cfg.kpath_branches) : progress_total_k(cfg.k_mesh)
        progress_write_jsonl_event!(
            progress_ctx,
            "run_start";
            extra = [
                "run_dir" => ctx.run_dir,
                "model_file" => ctx.model_file,
                "system_name" => ctx.system_name,
                "k_mesh" => band_calculation ? nothing : collect(cfg.k_mesh),
                "kpath_nodes" => band_calculation ? cfg.kpath_nodes : nothing,
                "kpoints_per_segment" => band_calculation ? cfg.kpoints_per_segment : nothing,
                "photon_energies" => cfg.photon_energies,
                "photon_energy_summary" => Dict(
                    "min" =>
                        isempty(cfg.photon_energies) ? nothing : minimum(cfg.photon_energies),
                    "max" =>
                        isempty(cfg.photon_energies) ? nothing : maximum(cfg.photon_energies),
                    "count" => length(cfg.photon_energies),
                ),
                "total_k_global" => total_k_global,
                "progress_out_path" => ctx.progress_out_path,
                "progress_jsonl_path" => ctx.progress_jsonl_path,
                "screen_output" => true,
            ],
        )
    catch
        ACTIVE_PROGRESS[] = nothing
        rethrow()
    end
    return nothing
end

"""
Set the active task label and emit its start notification under the progress lock.
"""
function progress_task_start!(spec::NormalizedTaskSpec)
    ctx = ACTIVE_PROGRESS[]
    ctx === nothing && return nothing
    Base.lock(ctx.lock)
    try
        ctx.current_task_label = spec.label
        progress_emit_text!(
            ctx,
            "[$(progress_hms(progress_elapsed(ctx)))] TASK      start $(spec.label)",
        )
        progress_write_jsonl_event!(
            ctx,
            "task_start";
            extra = [
                "quantity" => string(spec.quantity),
                "method" => string(spec.method),
                "calculation" => string(spec.calculation),
            ],
        )
    finally
        Base.unlock(ctx.lock)
    end
    return nothing
end

"""
Record task completion and its output paths under the progress lock; no-op without active progress.
"""
function progress_task_done!(spec::NormalizedTaskSpec, outputs::Vector{String})
    ctx = ACTIVE_PROGRESS[]
    ctx === nothing && return nothing
    Base.lock(ctx.lock)
    try
        ctx.current_task_label = spec.label
        progress_emit_text!(
            ctx,
            "[$(progress_hms(progress_elapsed(ctx)))] TASK      done $(spec.label)",
        )
        progress_write_jsonl_event!(ctx, "task_done"; extra = ["outputs" => outputs])
    finally
        Base.unlock(ctx.lock)
    end
    return nothing
end

"""
Release the active progress context reference without deleting its report files.
"""
function progress_clear!()
    ACTIVE_PROGRESS[] = nothing
    return nothing
end
