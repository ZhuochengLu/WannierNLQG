"""Shared terminal states and accepted-stage stopping arithmetic."""
module WannierContracts

"""Typed terminal state for one SAWF construction attempt."""
@enum WannierizationStatus::UInt8 begin
    IN_PROGRESS_CHECKPOINT
    COMPLETED
    COMPLETED_WITH_WARNINGS
    MAX_ITERATIONS
    REPRESENTATION_INCOMPATIBLE
    REPRESENTATION_VALIDATION_UNDETERMINED
    SINGULAR_LOCALIZATION
    INVALID_INPUT
    IO_FAILURE
    LOCALIZATION_FAILED
end

# Recompute consecutive acceptance from retained objective history, including a
# changed threshold on restart. No missing predecessor is invented.
function wannier_stage_stability(values, tolerance; relative::Bool)
    count = 0
    for index in length(values):-1:2
        previous, current = values[index - 1], values[index]
        isfinite(previous) && isfinite(current) || break
        change =
            relative ?
            (
                iszero(previous) ? (iszero(current) ? 0.0 : Inf) :
                abs(current-previous)/abs(previous)
            ) : abs(current-previous)
        change <= tolerance || break
        count += 1
    end
    return count
end

end
