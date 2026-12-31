"""Build target center phases through the shared symmetry-foundation implementation."""
function target_representation(
    plan::WannierSymmetryPlan,
    representation::BandRepresentation,
    operation_index::Int,
    source_kpoint::Int,
    plan_operation_index::Int = operation_index,
)
    return SymmetryFoundation.target_representation(
        plan,
        representation,
        operation_index,
        source_kpoint,
        plan_operation_index,
    )
end

"""Materialize complete-block outer and frozen masks from energies."""
function window_masks_from_energies(
    config::Union{WannierizationConfig, BandRepresentationPreparationConfig},
    energies::AbstractMatrix{<:Real},
    band_block_labels::AbstractMatrix{<:Integer},
)
    input = config isa WannierizationConfig ? config.input : config
    size(energies) == size(band_block_labels) ||
        throw(ArgumentError("energy and block-label dimensions disagree"))
    num_bands, num_kpoints = size(energies)
    outer_masks = [falses(num_bands) for _ in 1:num_kpoints]
    frozen_masks = [falses(num_bands) for _ in 1:num_kpoints]
    for kpoint in 1:num_kpoints
        outer = complete_window_indices(
            @view(energies[:, kpoint]),
            @view(band_block_labels[:, kpoint]),
            input.outer_min_ev,
            input.outer_max_ev,
        )
        selected_frozen_labels = Set{Int}()
        if input.frozen_min_ev <= input.frozen_max_ev
            for band in 1:num_bands
                input.frozen_min_ev <= energies[band, kpoint] <= input.frozen_max_ev &&
                    push!(selected_frozen_labels, band_block_labels[band, kpoint])
            end
        end
        for (explicit_kpoint, band) in input.frozen_states
            explicit_kpoint == kpoint || continue
            1 <= band <= num_bands || throw(
                ArgumentError("explicit frozen band $(band) is out of range at k-point $(kpoint)"),
            )
            push!(selected_frozen_labels, band_block_labels[band, kpoint])
        end
        frozen =
            findall(label -> label in selected_frozen_labels, @view(band_block_labels[:, kpoint]))
        outer_masks[kpoint][outer] .= true
        frozen_masks[kpoint][frozen] .= true
        all(band -> outer_masks[kpoint][band], frozen) || throw(
            ArgumentError("frozen bands are not a subset of outer bands at k-point $(kpoint)"),
        )
    end
    return outer_masks, frozen_masks
end
