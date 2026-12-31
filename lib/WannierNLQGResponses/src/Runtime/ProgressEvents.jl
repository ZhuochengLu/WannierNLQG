"""
Convert a leading bracketed debug stage to its report label, using INFO when no stage is present.
"""
function progress_stage_from_message(message::AbstractString)
    matched = match(r"^\[([^\]]+)\]", message)
    matched === nothing && return "INFO"
    stage = lowercase(matched.captures[1])
    stage == "kloop" && return "K-LOOP"
    return uppercase(replace(stage, "_" => " "))
end

"""
Return the lowercase leading bracketed stage key, or `info` for untagged messages.
"""
function progress_stage_key(message::AbstractString)
    matched = match(r"^\[([^\]]+)\]", message)
    matched === nothing && return "info"
    return lowercase(matched.captures[1])
end

"""
Remove one leading bracketed stage prefix and following whitespace from a debug message.
"""
function progress_message_body(message::AbstractString)
    return replace(String(message), r"^\[[^\]]+\]\s*" => "")
end

"""
Parse the first regex capture as Int, returning nothing for a missing match or failed parse.
"""
function progress_int_capture(pattern::Regex, message::AbstractString)
    matched = match(pattern, message)
    matched === nothing && return nothing
    return tryparse(Int, matched.captures[1])
end

"""
Parse the first regex capture as Float64, returning nothing for a missing match or failed parse.
"""
function progress_float_capture(pattern::Regex, message::AbstractString)
    matched = match(pattern, message)
    matched === nothing && return nothing
    return tryparse(Float64, matched.captures[1])
end

"""
Return the first regex capture as text, or nothing when the pattern does not match.
"""
function progress_string_capture(pattern::Regex, message::AbstractString)
    matched = match(pattern, message)
    matched === nothing && return nothing
    return matched.captures[1]
end

"""
Format a k-loop progress message with completed counts, rate/ETA, elapsed time and active/skipped totals.

Preserve rank-local counts and explicitly marked estimated global counts; return nothing when completion fields are absent.
"""
function progress_kloop_text(ctx::ProgressContext, message::AbstractString)
    matched = match(r"finished=(\d+)/(\d+)", message)
    matched === nothing && return nothing
    completed = parse(Int, matched.captures[1])
    total_local = parse(Int, matched.captures[2])
    local_finished = match(r"local_finished=(\d+)/(\d+)", message)
    local_finished_text =
        local_finished === nothing ? "$(completed)/$(total_local)" :
        "$(local_finished.captures[1])/$(local_finished.captures[2])"
    active = progress_int_capture(r"active=(\d+)", message)
    skipped = progress_int_capture(r"skipped=(\d+)", message)
    represented_weight = progress_int_capture(r"represented_weight=(\d+)", message)
    elapsed = progress_float_capture(r"elapsed=([0-9.]+)s", message)
    elapsed_value = isnothing(elapsed) ? NaN : elapsed
    global_scope = occursin(r"\bscope=global\b", message)
    total_work_items = something(
        progress_int_capture(r"total_work_items_global=(\d+)", message),
        progress_total_k(ctx.k_mesh),
    )
    estimated_global =
        global_scope ? min(total_work_items, completed) :
        ctx.mpi_size > 1 ? min(total_work_items, completed * max(ctx.mpi_size, 1)) : completed
    active_text = isnothing(active) ? "-" : string(active)
    skipped_text = isnothing(skipped) ? "-" : string(skipped)

    if ctx.verbosity == :diagnostic
        estimated_time_remaining =
            (isfinite(elapsed_value) && completed > 0) ?
            elapsed_value / completed * max(total_local - completed, 0) : NaN
        rate = (isfinite(elapsed_value) && elapsed_value > 0) ? completed / elapsed_value : NaN
        percent = total_local > 0 ? 100.0 * completed / total_local : 100.0
        rate_text = isfinite(rate) ? @sprintf("%.2f points/s", rate) : "n/a"
        line = @sprintf(
            "  %-11s %-12s %-26s %6.1f%%  %10s  %8s  %8s  %8s  %8s",
            global_scope ? local_finished_text : "$(completed)/$(total_local)",
            ctx.mpi_size > 1 && !global_scope ? "~$(estimated_global)/$(total_work_items)" :
            "$(estimated_global)/$(total_work_items)",
            progress_bar(percent),
            percent,
            rate_text,
            progress_hms(estimated_time_remaining),
            progress_hms(elapsed_value),
            active_text,
            skipped_text,
        )
        return isnothing(represented_weight) ? line : line * "  represented=$(represented_weight)"
    end

    percent = total_work_items > 0 ? 100.0 * estimated_global / total_work_items : 100.0
    rate = (isfinite(elapsed_value) && elapsed_value > 0) ? estimated_global / elapsed_value : NaN
    estimated_time_remaining =
        (isfinite(elapsed_value) && estimated_global > 0) ?
        elapsed_value / estimated_global * max(total_work_items - estimated_global, 0) : NaN
    rate_text = isfinite(rate) ? @sprintf("%.2f points/s", rate) : "n/a"
    if ctx.mpi_size > 1
        line = @sprintf(
            "  %-10s %-10s %-26s %6.1f%%  %9s  %8s  %8s  %7s  %7s",
            global_scope ? "$(estimated_global)/$(total_work_items)" :
            "~$(estimated_global)/$(total_work_items)",
            global_scope ? local_finished_text : "$(completed)/$(total_local)",
            progress_bar(percent),
            percent,
            rate_text,
            progress_hms(estimated_time_remaining),
            progress_hms(elapsed_value),
            active_text,
            skipped_text,
        )
        return isnothing(represented_weight) ? line : line * "  represented=$(represented_weight)"
    end
    line = @sprintf(
        "  %-10s %-26s %6.1f%%  %9s  %8s  %8s  %7s  %7s",
        "$(estimated_global)/$(total_work_items)",
        progress_bar(percent),
        percent,
        rate_text,
        progress_hms(estimated_time_remaining),
        progress_hms(elapsed_value),
        active_text,
        skipped_text,
    )
    return isnothing(represented_weight) ? line : line * "  represented=$(represented_weight)"
end

"""
Format the k-loop start block with local/global mesh counts, interval and timing policy for the current verbosity.
"""
function progress_kloop_start_text(ctx::ProgressContext, message::AbstractString)
    local_total = progress_int_capture(r"local_k_points=(\d+)", message)
    interval = progress_int_capture(r"progress_percent_interval=(\d+)", message)
    total_work_items = something(
        progress_int_capture(r"total_work_items_global=(\d+)", message),
        progress_total_k(ctx.k_mesh),
    )
    full_grid_k_points = something(
        progress_int_capture(r"full_grid_k_points=(\d+)", message),
        progress_total_k(ctx.k_mesh),
    )
    slow_k = progress_float_capture(r"slow_k_seconds=([0-9.]+)", message)
    local_text = isnothing(local_total) ? "unknown" : string(local_total)
    interval_text = isnothing(interval) ? "unknown" : string(interval)
    slow_text = isnothing(slow_k) ? "unknown" : progress_compact_seconds(slow_k)
    if ctx.verbosity == :diagnostic
        return join(
            String[
                "K-LOOP",
                "  local/global work     : $(local_text) / $(total_work_items)",
                "  full-grid k-points    : $(full_grid_k_points)",
                "  progress update       : every $(interval_text)%",
                "  slow-k threshold      : $(slow_text)",
                "",
                "  local       global       progress                     percent        rate       ETA   elapsed    active   skipped",
            ],
            "\n",
        )
    end
    lines = String[
        "K-LOOP",
        "  total work items     : $(total_work_items)",
        "  full-grid k-points  : $(full_grid_k_points)",
        "  MPI ranks            : $(ctx.mpi_size)",
        "  update cadence       : every $(interval_text)%",
        "  slow-k warning       : $(slow_text)",
    ]
    if ctx.mpi_size > 1
        push!(lines, "  k-points/rank       : $(local_text)")
        push!(lines, "")
        push!(
            lines,
            "  global     local/rank progress                     percent     rate      ETA     elapsed   active  skipped",
        )
    else
        push!(lines, "")
        push!(
            lines,
            "  done       progress                     percent     rate      ETA     elapsed   active  skipped",
        )
    end
    return join(lines, "\n")
end

"""
Format final local completion, active/skipped totals and loop time, labeling global estimates under MPI.
"""
function progress_kloop_end_text(ctx::ProgressContext, message::AbstractString)
    finished = match(r"finished=(\d+)/(\d+)", message)
    finished_text =
        finished === nothing ? "unknown" : "$(finished.captures[1])/$(finished.captures[2])"
    active = progress_int_capture(r"active=(\d+)", message)
    skipped = progress_int_capture(r"skipped=(\d+)", message)
    elapsed = progress_float_capture(r"elapsed=([0-9.]+)s", message)
    active_text = isnothing(active) ? "-" : string(active)
    skipped_text = isnothing(skipped) ? "-" : string(skipped)
    elapsed_text = isnothing(elapsed) ? "n/a" : progress_compact_seconds(elapsed)
    represented_weight = progress_int_capture(r"represented_weight=(\d+)", message)
    represented_text =
        isnothing(represented_weight) ? "" : ", represented full-grid weight=$(represented_weight)"
    global_scope = occursin(r"\bscope=global\b", message)
    if ctx.verbosity == :diagnostic || finished === nothing
        scope_text = global_scope ? "global representatives" : "local representatives"
        return "  completed $(finished_text) $(scope_text)$(represented_text); active=$(active_text), skipped=$(skipped_text), k-loop elapsed=$(elapsed_text)"
    end
    local_done = parse(Int, finished.captures[1])
    local_total = parse(Int, finished.captures[2])
    total_work_items = something(
        progress_int_capture(r"total_work_items_global=(\d+)", message),
        progress_total_k(ctx.k_mesh),
    )
    estimated_global =
        global_scope ? min(total_work_items, local_done) :
        ctx.mpi_size > 1 ? min(total_work_items, local_done * max(ctx.mpi_size, 1)) : local_done
    done_text =
        global_scope ? "$(estimated_global)/$(total_work_items) global work items" :
        ctx.mpi_size > 1 ?
        "~$(estimated_global)/$(total_work_items) global work items; local/rank=$(local_done)/$(local_total)" :
        "$(estimated_global)/$(total_work_items) work items"
    return "  completed $(done_text)$(represented_text); active=$(active_text), skipped=$(skipped_text), k-loop elapsed=$(elapsed_text)"
end

"""
Translate debug messages into elapsed-time/stage report lines, dispatching k-loop start/progress/end formats specially.
"""
function progress_text_line(ctx::ProgressContext, message::AbstractString, rank::Integer)
    stage = rpad(progress_stage_from_message(message), 9)
    if startswith(message, "[kloop] start")
        return progress_kloop_start_text(ctx, message)
    elseif startswith(message, "[kloop] end")
        return progress_kloop_end_text(ctx, message)
    end
    if startswith(message, "[kloop] progress")
        text = progress_kloop_text(ctx, message)
        isnothing(text) || return text
    elseif startswith(message, "[reduce] end")
        elapsed_value = progress_float_capture(r"elapsed=([0-9.]+)s", message)
        return (
            "REDUCE" *
            "\n" *
            "  deterministic task reductions completed in $(isnothing(elapsed_value) ? "n/a" : progress_compact_seconds(elapsed_value))"
        )
    elseif startswith(message, "[write] end")
        output_path = progress_string_capture(r"output_path=(.*?)(?: elapsed=[0-9.]+s)?$", message)
        elapsed_value = progress_float_capture(r"elapsed=([0-9.]+)s", message)
        output_text =
            isnothing(output_path) ? "result file" : progress_display_path(ctx, output_path)
        elapsed_text = isnothing(elapsed_value) ? "n/a" : progress_compact_seconds(elapsed_value)
        return ("WRITE" * "\n" * "  wrote $(output_text) in $(elapsed_text)")
    end
    elapsed = progress_hms(progress_elapsed(ctx))
    body = progress_message_body(message)
    if rank != 0
        body = "[rank $(rank)] " * body
    end
    return "[$(elapsed)] $(stage) $(body)"
end

"""
Store a parsed duration under its stage name; ignore an absent duration.
"""
function progress_store_stage_seconds!(ctx::ProgressContext, stage::AbstractString, seconds)
    isnothing(seconds) && return nothing
    ctx.stage_seconds[String(stage)] =
        stage in ("read", "reduce") ? get(ctx.stage_seconds, String(stage), 0.0) + seconds : seconds
    return nothing
end

"""
Decode recognized debug messages into an event name and structured fields, updating stage timing when present.

Preserve the raw message and return a nothing event for unrecognized messages.
"""
function progress_debug_event(ctx::ProgressContext, message::AbstractString)
    extra = Pair{String, Any}["raw_message" => String(message)]
    lower = lowercase(String(message))
    stage = progress_stage_key(message)

    if startswith(message, "[kloop] start")
        local_total = progress_int_capture(r"local_k_points=(\d+)", message)
        total_work_items = progress_int_capture(r"total_work_items_global=(\d+)", message)
        full_grid_k_points = progress_int_capture(r"full_grid_k_points=(\d+)", message)
        percent_interval = progress_int_capture(r"progress_percent_interval=(\d+)", message)
        push!(extra, "stage" => "kloop")
        isnothing(local_total) || push!(extra, "total_k_local" => local_total)
        push!(
            extra,
            "total_work_items_global" => something(total_work_items, progress_total_k(ctx.k_mesh)),
        )
        push!(
            extra,
            "full_grid_k_points" => something(full_grid_k_points, progress_total_k(ctx.k_mesh)),
        )
        isnothing(percent_interval) || push!(extra, "progress_percent_interval" => percent_interval)
        return "kloop_start", extra
    elseif startswith(message, "[kloop] progress")
        matched = match(r"finished=(\d+)/(\d+)", message)
        if matched !== nothing
            completed = parse(Int, matched.captures[1])
            total_local = parse(Int, matched.captures[2])
            total_work_items = something(
                progress_int_capture(r"total_work_items_global=(\d+)", message),
                progress_total_k(ctx.k_mesh),
            )
            elapsed = progress_float_capture(r"elapsed=([0-9.]+)s", message)
            global_scope = occursin(r"\bscope=global\b", message)
            completed_global =
                global_scope ? min(total_work_items, completed) :
                ctx.mpi_size > 1 ? min(total_work_items, completed * max(ctx.mpi_size, 1)) :
                completed
            estimated_time_remaining =
                (!isnothing(elapsed) && completed > 0) ?
                elapsed / completed * max(total_local - completed, 0) : nothing
            rate = isnothing(elapsed) ? nothing : elapsed > 0 ? completed / elapsed : 0.0
            if global_scope
                push!(extra, "completed_k_global" => completed)
                push!(extra, "total_k_global" => total_local)
                local_finished = match(r"local_finished=(\d+)/(\d+)", message)
                if local_finished !== nothing
                    push!(extra, "completed_k_root_rank" => parse(Int, local_finished.captures[1]))
                    push!(extra, "total_k_root_rank" => parse(Int, local_finished.captures[2]))
                end
            else
                push!(extra, "completed_k_local" => completed)
                push!(extra, "total_k_local" => total_local)
            end
            push!(extra, "estimated_completed_k_global" => completed_global)
            global_scope && push!(extra, "completion_scope" => "global")
            push!(extra, "total_work_items_global" => total_work_items)
            push!(
                extra,
                "percent_complete" =>
                    (total_work_items > 0 ? 100.0 * completed_global / total_work_items : 100.0),
            )
            isnothing(estimated_time_remaining) ||
                push!(extra, "eta_seconds" => estimated_time_remaining)
            isnothing(rate) || push!(extra, "rate_k_per_second" => rate)
        end
        represented_weight = progress_int_capture(r"represented_weight=(\d+)", message)
        isnothing(represented_weight) || push!(
            extra,
            (
                occursin(r"\bscope=global\b", message) ? "represented_full_grid_weight_global" :
                "represented_full_grid_weight_local"
            ) => represented_weight,
        )
        active = progress_int_capture(r"active=(\d+)", message)
        skipped = progress_int_capture(r"skipped=(\d+)", message)
        isnothing(active) || push!(extra, "active" => active)
        isnothing(skipped) || push!(extra, "skipped" => skipped)
        return "kloop_progress", extra
    elseif startswith(message, "[kloop] slow")
        kpoint_index = progress_int_capture(r"kpoint_index=(\d+)", message)
        total_seconds = progress_float_capture(r"total=([0-9.]+)s", message)
        isnothing(kpoint_index) || push!(extra, "kpoint_index" => kpoint_index)
        isnothing(total_seconds) || push!(extra, "kpoint_seconds" => total_seconds)
        return "slow_k", extra
    elseif startswith(message, "[write]")
        output_path = progress_string_capture(r"output_path=(.*?)(?: elapsed=[0-9.]+s)?$", message)
        elapsed = progress_float_capture(r"elapsed=([0-9.]+)s", message)
        push!(extra, "stage" => "write")
        push!(extra, "status" => occursin(" end", lower) ? "end" : "start")
        isnothing(output_path) || push!(extra, "output_path" => output_path)
        if !isnothing(elapsed)
            push!(extra, "stage_seconds" => elapsed)
            if occursin(" end", lower)
                ctx.write_seconds += elapsed
                ctx.stage_seconds["write"] = ctx.write_seconds
            end
        end
        return "write_output", extra
    elseif occursin(" start", lower)
        push!(extra, "stage" => stage)
        return "stage_start", extra
    elseif occursin(" end", lower) || startswith(message, "[done]")
        elapsed = progress_float_capture(r"elapsed=([0-9.]+)s", message)
        progress_store_stage_seconds!(ctx, stage, elapsed)
        push!(extra, "stage" => stage)
        isnothing(elapsed) || push!(extra, "stage_seconds" => elapsed)
        return "stage_end", extra
    end
    return nothing, extra
end

"""
Apply header readiness and diagnostic/normal/quiet filtering to a debug message without changing event records.
"""
function progress_should_record_text(ctx::ProgressContext, message::AbstractString, event)
    ctx.header_written || return false
    ctx.verbosity == :diagnostic && return true
    if ctx.verbosity == :quiet
        return startswith(message, "[kloop] start") ||
               event == "kloop_progress" ||
               startswith(message, "[kloop] end")
    end
    startswith(message, "[fourier]") && return false
    startswith(message, "[degeneracy]") && return false
    startswith(message, "[kloop] slow") && return false
    startswith(message, "[setup]") && return false
    startswith(message, "[read]") && return false
    startswith(message, "[reduce] start") && return false
    startswith(message, "[write] start") && return false
    startswith(message, "[done]") && return false
    return true
end

"""
Record root-rank debug messages in text and JSONL according to verbosity under the context lock.

Return false for inactive/disabled contexts or non-root ranks.
"""
function progress_record_debug_message!(message::AbstractString, rank::Integer)
    ctx = ACTIVE_PROGRESS[]
    (ctx === nothing || !ctx.enabled || rank != 0) && return false
    Base.lock(ctx.lock)
    try
        event, extra = progress_debug_event(ctx, message)
        if progress_should_record_text(ctx, message, event)
            progress_emit_text!(ctx, progress_text_line(ctx, message, rank))
        end
        isnothing(event) || progress_write_jsonl_event!(ctx, event; extra = extra)
    finally
        Base.unlock(ctx.lock)
    end
    return true
end
