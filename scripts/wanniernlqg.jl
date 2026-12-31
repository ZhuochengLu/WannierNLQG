#!/usr/bin/env julia
using WannierNLQG

using WannierNLQG.Runtime: task_input_cli

function _strip_embedded_stacktrace(message::AbstractString)
    text = String(message)
    if startswith(text, "global root setup failed:\n")
        text = text[(length("global root setup failed:\n") + 1):end]
    end
    idx = findfirst("\nStacktrace:\n", text)
    if idx !== nothing
        text = text[1:(first(idx) - 1)]
    end
    return strip(text)
end

function _format_cli_error(exception)
    if exception isa ErrorException
        msg = _strip_embedded_stacktrace(exception.msg)
        return isempty(msg) ? "ERROR: command failed" : "ERROR: " * msg
    elseif exception isa ArgumentError
        msg = _strip_embedded_stacktrace(exception.msg)
        return "ArgumentError: " * msg
    end
    return _strip_embedded_stacktrace(sprint(showerror, exception))
end

if abspath(PROGRAM_FILE) == @__FILE__
    try
        exit(task_input_cli(ARGS))
    catch exception
        exception isa InterruptException && rethrow()
        println(stderr, _format_cli_error(exception))
        exit(1)
    end
end
