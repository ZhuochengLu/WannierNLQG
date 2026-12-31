"""
The stored Hamiltonian-gauge factor is
`(J_mm^{a,s}-J_nn^{a,s}) A_nm^c A_mn^b` at `[n,m,a,s,b,c]`, where `a` is the
flow direction and `s` the spin-polarization axis. Compact and dense paths retain
the same transition order. The spin-velocity capability must already be present;
this routine neither constructs operators nor applies occupations, broadening,
physical prefactors, or k-point normalization.
"""
function compute_injection_spin_current_kernel!(
    response_kernel::Array{ComplexF64, 6},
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
                    for s in 1:3
                        spin_velocity_diff =
                            data.spin_velocity.hamiltonian_gauge[m, m, a, s] -
                            data.spin_velocity.hamiltonian_gauge[n, n, a, s]
                        for b in 1:spatial_dimension
                            for c in 1:spatial_dimension
                                response_kernel[n, m, a, s, b, c] =
                                    spin_velocity_diff *
                                    data.berry_connection[n, m, c] *
                                    data.berry_connection[m, n, b]
                            end
                        end
                    end
                end
            end
        else
            a, s, b, c = tensor_indices
            @inbounds for pair_index in 1:pair_count
                n, m = active_pairs_nmajor[pair_index]
                spin_velocity_diff =
                    data.spin_velocity.hamiltonian_gauge[m, m, a, s] -
                    data.spin_velocity.hamiltonian_gauge[n, n, a, s]
                response_kernel[n, m, a, s, b, c] =
                    spin_velocity_diff *
                    data.berry_connection[n, m, c] *
                    data.berry_connection[m, n, b]
            end
        end
        return response_kernel
    end
    if tensor_indices === nothing
        @inbounds for n in band_start:band_end
            for m in band_start:band_end
                active_pair_mask !== nothing && !active_pair_mask[n, m] && continue
                for a in 1:spatial_dimension
                    for s in 1:3
                        spin_velocity_diff =
                            data.spin_velocity.hamiltonian_gauge[m, m, a, s] -
                            data.spin_velocity.hamiltonian_gauge[n, n, a, s]
                        for b in 1:spatial_dimension
                            for c in 1:spatial_dimension
                                response_kernel[n, m, a, s, b, c] =
                                    spin_velocity_diff *
                                    data.berry_connection[n, m, c] *
                                    data.berry_connection[m, n, b]
                            end
                        end
                    end
                end
            end
        end
    else
        a, s, b, c = tensor_indices
        @inbounds for n in band_start:band_end
            for m in band_start:band_end
                active_pair_mask !== nothing && !active_pair_mask[n, m] && continue
                spin_velocity_diff =
                    data.spin_velocity.hamiltonian_gauge[m, m, a, s] -
                    data.spin_velocity.hamiltonian_gauge[n, n, a, s]
                response_kernel[n, m, a, s, b, c] =
                    spin_velocity_diff *
                    data.berry_connection[n, m, c] *
                    data.berry_connection[m, n, b]
            end
        end
    end
    return response_kernel
end

"""
Add occupation- and broadening-weighted injection spin kernels to `local_response[energy,a,spin,b,c]` and return it.

Use ordered `(n,m)` pairs, preserving active-pair order when supplied. The caller supplies the physical prefactor; no lifetime or k-mesh normalization is introduced here.
"""
function accumulate_injection_spin_current_response!(
    local_response::Array{ComplexF64, 5},
    response_kernel::Array{ComplexF64, 6},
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
    size(local_response, 3) >= 3 &&
    size(local_response, 4) >= spatial_dimension &&
    size(local_response, 5) >= spatial_dimension &&
    size(response_kernel, 3) >= spatial_dimension &&
    size(response_kernel, 4) >= 3 &&
    size(response_kernel, 5) >= spatial_dimension &&
    size(response_kernel, 6) >= spatial_dimension || throw(
        DimensionMismatch(
            "accumulate_injection_spin_current_response! buffer dimensions are incompatible.",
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
            "accumulate_injection_spin_current_response! local_response must not alias inputs or scratch.",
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
                "accumulate_injection_spin_current_response! frequency_weight_scratch must not alias inputs.",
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
                "accumulate_injection_spin_current_response! _frequency_contraction_scratch must not alias outputs or read inputs.",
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
                    "accumulate_injection_spin_current_response! band window exceeds input dimensions.",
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
                        for s in 1:3
                            for a in 1:spatial_dimension
                                kernel = response_kernel[n, m, a, s, b, c]
                                for energy_index in 1:num_photon_energies
                                    weight = frequency_weight_scratch[energy_index]
                                    if weight != 0.0
                                        cweight = prefactor * weight
                                        local_response[energy_index, a, s, b, c] += cweight * kernel
                                    end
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
                    weight == 0.0 && continue
                    cweight = prefactor * weight
                    for c in 1:spatial_dimension
                        for b in 1:spatial_dimension
                            for s in 1:3
                                for a in 1:spatial_dimension
                                    local_response[energy_index, a, s, b, c] +=
                                        cweight * response_kernel[n, m, a, s, b, c]
                                end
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
                "accumulate_injection_spin_current_response! band window exceeds input dimensions.",
            ),
        )
        band_count = band_end - band_start + 1
    else
        band_count = 0
    end
    can_use_flattened_contraction =
        size(local_response, 1) == num_photon_energies &&
        size(local_response, 2) == spatial_dimension &&
        size(local_response, 3) == 3 &&
        size(local_response, 4) == spatial_dimension &&
        size(local_response, 5) == spatial_dimension &&
        size(response_kernel, 1) == num_orbitals &&
        size(response_kernel, 2) == num_orbitals &&
        size(response_kernel, 3) == spatial_dimension &&
        size(response_kernel, 4) == 3 &&
        size(response_kernel, 5) == spatial_dimension &&
        size(response_kernel, 6) == spatial_dimension &&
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
                weight == 0.0 && continue
                cweight = prefactor * weight
                for c in 1:spatial_dimension
                    for b in 1:spatial_dimension
                        for s in 1:3
                            for a in 1:spatial_dimension
                                local_response[energy_index, a, s, b, c] +=
                                    cweight * response_kernel[n, m, a, s, b, c]
                            end
                        end
                    end
                end
            end
        end
    end
    return local_response
end

"""
Sum one `(a,spin,b,c)` injection-spin component over ordered band pairs at a single photon energy.

Multiply the kernel by the supplied occupation differences, delta weights and prefactor; inputs remain unmodified and no k-point normalization is added.
"""
function injection_spin_current_component(
    response_kernel::Array{ComplexF64, 6},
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
    a, s, b, c = tensor_indices
    value = COMPLEX_ZERO
    if active_pairs_nmajor !== nothing
        pair_count = _compact_injection_pair_count(active_pairs_nmajor, active_pair_count)
        @inbounds for pair_index in 1:pair_count
            n, m = active_pairs_nmajor[pair_index]
            weight = occupation_differences[n, m] * delta[n, m]
            if weight != 0.0
                value += prefactor * weight * response_kernel[n, m, a, s, b, c]
            end
        end
        return value
    end
    @inbounds for n in band_start:band_end
        for m in band_start:band_end
            weight = occupation_differences[n, m] * delta[n, m]
            if weight != 0.0
                value += prefactor * weight * response_kernel[n, m, a, s, b, c]
            end
        end
    end
    return value
end

"""
Compute one injection-spin component directly from prepared matrix data.

Retain the Array6 kernel/component methods for full tensors and expert callers.
This single-component consumer evaluates the same kernel expression and ordered
pair sum without storing the intermediate tensor. Dense inactive mask entries
still contribute the cleared complex zero when their weight is nonzero; do not
skip those additions or regroup the prefactor, weight and complex product.
"""
function injection_spin_current_component(
    data::KPointMatrixData,
    occupation_differences::AbstractMatrix{Float64},
    delta::AbstractMatrix{Float64},
    prefactor,
    tensor_indices::Vector{Int},
    band_start::Int64,
    band_end::Int64,
    ;
    active_pair_mask::Union{Nothing, AbstractMatrix{Bool}} = nothing,
    active_pairs_nmajor::Union{Nothing, AbstractVector{NTuple{2, Int}}} = nothing,
    active_pair_count::Int = -1,
)
    a, s, b, c = tensor_indices
    value = COMPLEX_ZERO
    if active_pairs_nmajor !== nothing
        pair_count = _compact_injection_pair_count(active_pairs_nmajor, active_pair_count)
        @inbounds for pair_index in 1:pair_count
            n, m = active_pairs_nmajor[pair_index]
            spin_velocity_diff =
                data.spin_velocity.hamiltonian_gauge[m, m, a, s] -
                data.spin_velocity.hamiltonian_gauge[n, n, a, s]
            kernel =
                spin_velocity_diff * data.berry_connection[n, m, c] * data.berry_connection[m, n, b]
            weight = occupation_differences[n, m] * delta[n, m]
            if weight != 0.0
                value += prefactor * weight * kernel
            end
        end
        return value
    end
    @inbounds for n in band_start:band_end
        for m in band_start:band_end
            kernel = COMPLEX_ZERO
            if active_pair_mask === nothing || active_pair_mask[n, m]
                spin_velocity_diff =
                    data.spin_velocity.hamiltonian_gauge[m, m, a, s] -
                    data.spin_velocity.hamiltonian_gauge[n, n, a, s]
                kernel =
                    spin_velocity_diff *
                    data.berry_connection[n, m, c] *
                    data.berry_connection[m, n, b]
            end
            weight = occupation_differences[n, m] * delta[n, m]
            if weight != 0.0
                value += prefactor * weight * kernel
            end
        end
    end
    return value
end
