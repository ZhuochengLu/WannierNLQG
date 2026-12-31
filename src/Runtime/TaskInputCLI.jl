# Consume a required option value, rejecting missing arguments and flag-like tokens.
function _cli_next_option_value(options, index::Int, key::AbstractString)
    next_index = index + 1
    next_index <= length(options) || throw(ArgumentError("$(key) requires a value"))
    value = options[next_index]
    startswith(value, "--") && throw(ArgumentError("$(key) requires a value, got option $(value)"))
    return value, next_index
end

# Handle the dedicated `list-tasks [--sampling KIND] [--source KIND] [--json]` subcommand.
function _task_input_cli_list_tasks(options)
    sampling = nothing
    source = nothing
    as_json = false
    index = 1
    while index <= length(options)
        option = options[index]
        if option == "--sampling"
            sampling === nothing || throw(ArgumentError("Repeated --sampling."))
            sampling, index = _cli_next_option_value(options, index, "--sampling")
        elseif option == "--source"
            source === nothing || throw(ArgumentError("Repeated --source."))
            source, index = _cli_next_option_value(options, index, "--source")
        elseif option == "--json"
            as_json && throw(ArgumentError("Repeated --json."))
            as_json = true
        else
            throw(ArgumentError("Unknown CLI option $(option)."))
        end
        index += 1
    end
    rows = list_tasks(; sampling, source)
    print(as_json ? _format_list_tasks_json(rows) : _format_list_tasks_table(rows))
    return 0
end

# CLI implementation owned by Runtime so actual workload compilation can persist.
# Preserves original command parsing, printed output, errors and return codes.
function task_input_cli(arguments)
    help =
        "Usage:\n" *
        "  julia --project=PACKAGE scripts/wanniernlqg.jl check INPUT.toml [--records DIRECTORY]\n" *
        "  julia --project=PACKAGE scripts/wanniernlqg.jl explain INPUT.toml [--verbose] [--records DIRECTORY]\n" *
        "  julia --project=PACKAGE scripts/wanniernlqg.jl run INPUT.toml --records DIRECTORY\n" *
        "  julia --project=PACKAGE scripts/wanniernlqg.jl init INPUT.toml [--workflow response|wannierization|symmetrization|mesh_screening] [--workflow-mode MODE]\n" *
        "  julia --project=PACKAGE scripts/wanniernlqg.jl init INPUT.toml [--task SPEC]... [--method METHOD] [--sampling KIND] [--source KIND] [--symmetry VALUE] [--from-model PATH]\n" *
        "  julia --project=PACKAGE scripts/wanniernlqg.jl list-tasks [--sampling KIND] [--source KIND] [--json]"
    isempty(arguments) && throw(ArgumentError(help))
    first(arguments) in ("-h", "--help") && (println(help); return 0)
    if first(arguments) == "list-tasks"
        return _task_input_cli_list_tasks(arguments[2:end])
    end
    length(arguments) >= 2 || throw(ArgumentError(help))
    action, path = arguments[1:2]
    action in ("init", "check", "explain", "run") || throw(ArgumentError(help))
    (isempty(strip(path)) || startswith(path, "--")) && throw(
        ArgumentError(
            "$(action) requires a positional INPUT.toml path before options (use ./$(path) for a filename starting with \"--\"); got $(repr(path))",
        ),
    )
    options = arguments[3:end]
    verbose = false
    records = nothing
    workflow = nothing
    workflow_mode = nothing
    task_specs = String[]
    method = nothing
    sampling = nothing
    source = nothing
    symmetry = nothing
    from_model = nothing
    index = 1
    while index <= length(options)
        option = options[index]
        if option == "--verbose"
            verbose && throw(ArgumentError("Repeated --verbose."))
            verbose = true
        elseif option == "--workflow"
            action == "init" || throw(ArgumentError("--workflow is only available for init"))
            workflow === nothing || throw(ArgumentError("Repeated --workflow."))
            workflow, index = _cli_next_option_value(options, index, "--workflow")
        elseif option == "--workflow-mode"
            action == "init" || throw(ArgumentError("--workflow-mode is only available for init"))
            workflow_mode === nothing || throw(ArgumentError("Repeated --workflow-mode."))
            workflow_mode, index = _cli_next_option_value(options, index, "--workflow-mode")
        elseif option == "--task"
            action == "init" || throw(ArgumentError("--task is only available for init"))
            value, index = _cli_next_option_value(options, index, "--task")
            push!(task_specs, value)
        elseif option == "--method"
            action == "init" || throw(ArgumentError("--method is only available for init"))
            method === nothing || throw(ArgumentError("Repeated --method."))
            method, index = _cli_next_option_value(options, index, "--method")
        elseif option == "--sampling"
            action == "init" || throw(ArgumentError("--sampling is only available for init"))
            sampling === nothing || throw(ArgumentError("Repeated --sampling."))
            sampling, index = _cli_next_option_value(options, index, "--sampling")
        elseif option == "--source"
            action == "init" || throw(ArgumentError("--source is only available for init"))
            source === nothing || throw(ArgumentError("Repeated --source."))
            source, index = _cli_next_option_value(options, index, "--source")
        elseif option == "--symmetry"
            action == "init" || throw(ArgumentError("--symmetry is only available for init"))
            symmetry === nothing || throw(ArgumentError("Repeated --symmetry."))
            symmetry, index = _cli_next_option_value(options, index, "--symmetry")
        elseif option == "--from-model"
            action == "init" || throw(ArgumentError("--from-model is only available for init"))
            from_model === nothing || throw(ArgumentError("Repeated --from-model."))
            from_model, index = _cli_next_option_value(options, index, "--from-model")
        elseif option == "--records"
            records === nothing || throw(ArgumentError("Repeated --records."))
            records, index = _cli_next_option_value(options, index, "--records")
        else
            throw(ArgumentError("Unknown CLI option $(option)."))
        end
        index += 1
    end
    if action == "init"
        created = init_template(
            path;
            overwrite = false,
            workflow = something(workflow, "response"),
            mode = workflow_mode,
            tasks = isempty(task_specs) ? nothing : task_specs,
            method,
            sampling,
            source,
            symmetry,
            from_model,
        )
        println("Created template: ", created)
        return 0
    end
    action in ("check", "explain", "run") || throw(ArgumentError(help))
    input = read_task_input(path)
    if action == "run"
        records===nothing &&
            !(
                input isa WorkflowInputResolution &&
                input.config isa Wannierization.WannierizationConfig
            ) &&
            throw(
                ArgumentError(
                    "this task requires --records DIRECTORY (example: julia --project=. scripts/wanniernlqg.jl run $(path) --records /path/to/new-records)",
                ),
            )
        result = run_task_input(input; record_directory = records)
        if hasproperty(result, :diagnostics) && any(d->d.severity==:error, result.diagnostics)
            throw(
                ErrorException(
                    "workflow reported errors; see the scientific output and JSON validation records",
                ),
            )
        end
        if result isa RunResult
            println("Run completed: ", result.run_dir)
        else
            println("Workflow completed: ", typeof(result))
        end
    elseif action == "explain"
        print(explain_task_input(input; verbose))
        records === nothing || write_task_input_resolution(input, records)
    else
        println(input.metadata["status"])
        isempty(input.pending) || println("Pending: ", join(input.pending, ", "))
        records === nothing || write_task_input_resolution(input, records)
        return isempty(input.pending) ? 0 : 2
    end
    return 0
end
