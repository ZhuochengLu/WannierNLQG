# Conventional injection-current response.

"""Read the ordinary band velocity without changing the shared Hamiltonian payload."""
_injection_band_velocity(data::KPointMatrixData, band, axis) =
    data.hamiltonian_derivatives[band, band, axis]
"""Use the metric Hellmann-Feynman slope for a localized nonorthogonal frame."""
_injection_band_velocity(
    data::KPointMatrixData{H, P},
    band,
    axis,
) where {H, P <: NonorthogonalPositionMatrixData} = data.position.energy_derivatives[band, axis]

"""
The stored Hamiltonian-gauge factor is
`(v_mm^a-v_nn^a) A_nm^c A_mn^b` at `[n,m,a,b,c]`. `a` is the injected-current
direction and `(b,c)` are optical-field directions. Dense and compact-pair paths
use the same n-major pair order. Occupations, delta broadening, charge/time
prefactors, cell volume, and k-point normalization are intentionally applied by
Runtime after this mutation. Runtime reports one ordered-field injection-rate
contribution; the conjugate-frequency outer factor `2` and steady-state `tau`
conversion are external to this kernel.
"""
function compute_injection_current_kernel!(
    response_kernel::Array{ComplexF64, 5},
    data::KPointMatrixData,
    band_start::Int64,
    band_end::Int64,
    spatial_dimension::Int64,
    ;
    active_pair_mask::Union{Nothing, AbstractMatrix{Bool}} = nothing,
    active_pairs_nmajor::Union{Nothing, AbstractVector{NTuple{2, Int}}} = nothing,
    active_pair_count::Int = -1,
    tensor_indices::Union{Nothing, AbstractVector{<:Integer}} = nothing,
)
    _clear_response_kernel!(response_kernel, tensor_indices)
    if active_pairs_nmajor !== nothing
        pair_count = _compact_injection_pair_count(active_pairs_nmajor, active_pair_count)
        if tensor_indices === nothing
            @inbounds for pair_index in 1:pair_count
                n, m = active_pairs_nmajor[pair_index]
                for a in 1:spatial_dimension
                    velocity_diff =
                        _injection_band_velocity(data, m, a) - _injection_band_velocity(data, n, a)
                    for b in 1:spatial_dimension
                        for c in 1:spatial_dimension
                            response_kernel[n, m, a, b, c] =
                                velocity_diff *
                                data.berry_connection[n, m, c] *
                                data.berry_connection[m, n, b]
                        end
                    end
                end
            end
        else
            a, b, c = tensor_indices
            @inbounds for pair_index in 1:pair_count
                n, m = active_pairs_nmajor[pair_index]
                velocity_diff =
                    _injection_band_velocity(data, m, a) - _injection_band_velocity(data, n, a)
                response_kernel[n, m, a, b, c] =
                    velocity_diff * data.berry_connection[n, m, c] * data.berry_connection[m, n, b]
            end
        end
        return response_kernel
    end
    if tensor_indices === nothing
        @inbounds for n in band_start:band_end
            for m in band_start:band_end
                active_pair_mask !== nothing && !active_pair_mask[n, m] && continue
                for a in 1:spatial_dimension
                    velocity_diff =
                        _injection_band_velocity(data, m, a) - _injection_band_velocity(data, n, a)
                    for b in 1:spatial_dimension
                        for c in 1:spatial_dimension
                            response_kernel[n, m, a, b, c] =
                                velocity_diff *
                                data.berry_connection[n, m, c] *
                                data.berry_connection[m, n, b]
                        end
                    end
                end
            end
        end
    else
        a, b, c = tensor_indices
        @inbounds for n in band_start:band_end
            for m in band_start:band_end
                active_pair_mask !== nothing && !active_pair_mask[n, m] && continue
                velocity_diff =
                    _injection_band_velocity(data, m, a) - _injection_band_velocity(data, n, a)
                response_kernel[n, m, a, b, c] =
                    velocity_diff * data.berry_connection[n, m, c] * data.berry_connection[m, n, b]
            end
        end
    end
    return response_kernel
end

"""
The passed prefactor produces
one ordered-field injection-rate contribution; it does not include the
conjugate-frequency outer factor `2` or the steady-state `tau`.
"""
function accumulate_injection_current_response!(
    local_response::Array{ComplexF64, 4},
    response_kernel::Array{ComplexF64, 5},
    occupation_differences::Matrix{Float64},
    delta::Array{Float64, 3},
    prefactor,
    band_start::Int64,
    band_end::Int64,
    spatial_dimension::Int64,
    ;
    active_pairs_nmajor::Union{Nothing, AbstractVector{NTuple{2, Int}}} = nothing,
    active_pair_count::Int = -1,
    frequency_weight_scratch::Union{Nothing, AbstractVector{Float64}} = nothing,
    _frequency_contraction_scratch::Union{Nothing, _FrequencyContractionScratch} = nothing,
)
    Base.require_one_based_indexing(local_response, response_kernel, occupation_differences, delta)
    active_pairs_nmajor !== nothing && Base.require_one_based_indexing(active_pairs_nmajor)
    frequency_weight_scratch !== nothing &&
        Base.require_one_based_indexing(frequency_weight_scratch)
    1 <= spatial_dimension <= 3 ||
        throw(ArgumentError("spatial_dimension must be in 1:3; got $(spatial_dimension)."))
    num_photon_energies = size(delta, 1)
    num_orbitals = size(occupation_differences, 1)
    size(local_response, 1) >= num_photon_energies &&
    size(local_response, 2) >= spatial_dimension &&
    size(local_response, 3) >= spatial_dimension &&
    size(local_response, 4) >= spatial_dimension &&
    size(response_kernel, 3) >= spatial_dimension &&
    size(response_kernel, 4) >= spatial_dimension &&
    size(response_kernel, 5) >= spatial_dimension || throw(
        DimensionMismatch(
            "accumulate_injection_current_response! buffer dimensions are incompatible.",
        ),
    )
    (
        Base.mightalias(local_response, response_kernel) ||
        Base.mightalias(local_response, occupation_differences) ||
        Base.mightalias(local_response, delta) ||
        (active_pairs_nmajor !== nothing && Base.mightalias(local_response, active_pairs_nmajor)) ||
        (
            frequency_weight_scratch !== nothing &&
            Base.mightalias(local_response, frequency_weight_scratch)
        )
    ) && throw(
        ArgumentError(
            "accumulate_injection_current_response! local_response must not alias inputs or scratch.",
        ),
    )
    if frequency_weight_scratch !== nothing
        (
            Base.mightalias(frequency_weight_scratch, response_kernel) ||
            Base.mightalias(frequency_weight_scratch, occupation_differences) ||
            Base.mightalias(frequency_weight_scratch, delta) ||
            (
                active_pairs_nmajor !== nothing &&
                Base.mightalias(frequency_weight_scratch, active_pairs_nmajor)
            )
        ) && throw(
            ArgumentError(
                "accumulate_injection_current_response! frequency_weight_scratch must not alias inputs.",
            ),
        )
    end
    if _frequency_contraction_scratch !== nothing
        fcs = _frequency_contraction_scratch
        _validate_frequency_contraction_scratch_basics(fcs)
        (
            _scratch_aliases_array(fcs, local_response) ||
            _scratch_aliases_array(fcs, response_kernel) ||
            _scratch_aliases_array(fcs, occupation_differences) ||
            _scratch_aliases_array(fcs, delta) ||
            (active_pairs_nmajor !== nothing && _scratch_aliases_array(fcs, active_pairs_nmajor)) ||
            (
                frequency_weight_scratch !== nothing &&
                _scratch_aliases_array(fcs, frequency_weight_scratch)
            )
        ) && throw(
            ArgumentError(
                "accumulate_injection_current_response! _frequency_contraction_scratch must not alias outputs or read inputs.",
            ),
        )
    end
    use_frequency_scratch =
        _use_injection_frequency_scratch(frequency_weight_scratch, num_photon_energies)
    if active_pairs_nmajor !== nothing
        pair_count = _compact_injection_pair_count(active_pairs_nmajor, active_pair_count)
        max_n = min(size(occupation_differences, 1), size(response_kernel, 1), size(delta, 2))
        max_m = min(size(occupation_differences, 2), size(response_kernel, 2), size(delta, 3))
        if pair_count > 0
            (1 <= band_start <= band_end && band_end <= max_n && band_end <= max_m) || throw(
                DimensionMismatch(
                    "accumulate_injection_current_response! band window exceeds input dimensions.",
                ),
            )
            for pair_index in 1:pair_count
                n, m = active_pairs_nmajor[pair_index]
                (band_start <= n <= band_end && band_start <= m <= band_end) ||
                    throw(BoundsError(occupation_differences, (n, m)))
            end
        end
        if use_frequency_scratch
            @inbounds for pair_index in 1:pair_count
                n, m = active_pairs_nmajor[pair_index]
                for energy_index in 1:num_photon_energies
                    frequency_weight_scratch[energy_index] =
                        occupation_differences[n, m] * delta[energy_index, n, m]
                end
                for c in 1:spatial_dimension
                    for b in 1:spatial_dimension
                        for a in 1:spatial_dimension
                            kernel = response_kernel[n, m, a, b, c]
                            for energy_index in 1:num_photon_energies
                                weight = frequency_weight_scratch[energy_index]
                                if weight != 0.0
                                    cweight = prefactor * weight
                                    local_response[energy_index, a, b, c] += cweight * kernel
                                end
                            end
                        end
                    end
                end
            end
        else
            @inbounds for energy_index in 1:num_photon_energies
                for pair_index in 1:pair_count
                    n, m = active_pairs_nmajor[pair_index]
                    weight = occupation_differences[n, m] * delta[energy_index, n, m]
                    if weight == 0.0
                        continue
                    end
                    cweight = prefactor * weight
                    for c in 1:spatial_dimension
                        for b in 1:spatial_dimension
                            for a in 1:spatial_dimension
                                local_response[energy_index, a, b, c] +=
                                    cweight * response_kernel[n, m, a, b, c]
                            end
                        end
                    end
                end
            end
        end
        return local_response
    end
    if band_start <= band_end
        (
            1 <= band_start &&
            band_end <= size(occupation_differences, 1) &&
            band_end <= size(occupation_differences, 2) &&
            band_end <= size(response_kernel, 1) &&
            band_end <= size(response_kernel, 2) &&
            band_end <= size(delta, 2) &&
            band_end <= size(delta, 3)
        ) || throw(
            DimensionMismatch(
                "accumulate_injection_current_response! band window exceeds input dimensions.",
            ),
        )
        band_count = band_end - band_start + 1
    else
        band_count = 0
    end
    can_use_flattened_contraction =
        size(local_response, 1) == num_photon_energies &&
        size(local_response, 2) == spatial_dimension &&
        size(local_response, 3) == spatial_dimension &&
        size(local_response, 4) == spatial_dimension &&
        size(response_kernel, 1) == num_orbitals &&
        size(response_kernel, 2) == num_orbitals &&
        size(response_kernel, 3) == spatial_dimension &&
        size(response_kernel, 4) == spatial_dimension &&
        size(response_kernel, 5) == spatial_dimension &&
        size(occupation_differences, 2) == num_orbitals &&
        size(delta, 2) == num_orbitals &&
        size(delta, 3) == num_orbitals
    frequency_contraction_strategy =
        can_use_flattened_contraction ?
        _select_frequency_contraction_strategy(
            num_photon_energies,
            band_count^2,
            active_pairs_nmajor,
            _frequency_contraction_scratch,
        ) : :scalar
    if frequency_contraction_strategy !== :scalar
        return _accumulate_frequency_contraction_prototype!(
            local_response,
            response_kernel,
            occupation_differences,
            delta,
            prefactor,
            band_start,
            band_end,
            band_start,
            band_end,
            _frequency_contraction_scratch,
            strategy = frequency_contraction_strategy,
            pair_order = :nmajor,
        )
    end
    @inbounds for energy_index in 1:num_photon_energies
        for n in band_start:band_end
            for m in band_start:band_end
                weight = occupation_differences[n, m] * delta[energy_index, n, m]
                if weight == 0.0
                    continue
                end
                cweight = prefactor * weight
                for c in 1:spatial_dimension
                    for b in 1:spatial_dimension
                        for a in 1:spatial_dimension
                            local_response[energy_index, a, b, c] +=
                                cweight * response_kernel[n, m, a, b, c]
                        end
                    end
                end
            end
        end
    end
    return local_response
end

"""
The passed prefactor produces
one ordered-field injection-rate contribution; it does not include the
conjugate-frequency outer factor `2` or the steady-state `tau`.
"""
function injection_current_component(
    response_kernel::Array{ComplexF64, 5},
    occupation_differences::AbstractMatrix{Float64},
    delta::AbstractMatrix{Float64},
    prefactor,
    tensor_indices::Vector{Int},
    band_start::Int64,
    band_end::Int64,
    ;
    active_pairs_nmajor::Union{Nothing, AbstractVector{NTuple{2, Int}}} = nothing,
    active_pair_count::Int = -1,
)
    a, b, c = tensor_indices
    value = COMPLEX_ZERO
    if active_pairs_nmajor !== nothing
        pair_count = _compact_injection_pair_count(active_pairs_nmajor, active_pair_count)
        @inbounds for pair_index in 1:pair_count
            n, m = active_pairs_nmajor[pair_index]
            weight = occupation_differences[n, m] * delta[n, m]
            if weight != 0.0
                value += prefactor * weight * response_kernel[n, m, a, b, c]
            end
        end
        return value
    end
    @inbounds for n in band_start:band_end
        for m in band_start:band_end
            weight = occupation_differences[n, m] * delta[n, m]
            if weight != 0.0
                value += prefactor * weight * response_kernel[n, m, a, b, c]
            end
        end
    end
    return value
end
