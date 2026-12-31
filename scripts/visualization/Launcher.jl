module VisualizationLauncher

"""Launch the shared Python renderer without changing numerical result files."""
function launch_visualization(
    kind::AbstractString,
    args::Vector{String},
    entry_script::AbstractString,
)
    python_index = findfirst(==("--python"), args)
    env_python = strip(get(ENV, "WANNIERNLQG_VISUALIZATION_PYTHON", ""))
    python_request = isempty(env_python) ? "python3" : env_python
    forwarded = copy(args)
    if python_index !== nothing
        if python_index >= length(forwarded)
            println(stderr, "ERROR: --python requires an executable path or command name")
            return 2
        end
        python_request = forwarded[python_index + 1]
        deleteat!(forwarded, python_index:(python_index + 1))
    end
    python =
        isabspath(python_request) ? (isfile(python_request) ? python_request : "") :
        something(Sys.which(python_request), "")
    if isempty(python)
        println(
            stderr,
            "ERROR: Python executable not found: $(python_request) " *
            "(pass --python /path/to/python3 or set WANNIERNLQG_VISUALIZATION_PYTHON)",
        )
        return 2
    end
    backend = joinpath(@__DIR__, "cli.py")
    if !isfile(backend)
        println(stderr, "ERROR: visualization backend is missing: $(backend)")
        return 2
    end
    command = `$(python) $(backend) $(kind) --entry-script $(abspath(entry_script)) $(forwarded)`
    process = run(ignorestatus(command))
    return Int(process.exitcode)
end

end
