# Unified shift-current integral and k-slice calculations.
# Conventional shift-current conductivity from a Wannier tight-binding model.

using LinearAlgebra
using Printf

const _GENERALIZED_DERIVATIVE_STRATEGIES = (:auto, :scalar, :rectangular_gemm, :full_gemm)
const _GENERALIZED_DERIVATIVE_GEMM_MIN_ORBITALS = 64
const _GENERALIZED_DERIVATIVE_GEMM_MIN_BANDS = 32
const _GENERALIZED_DERIVATIVE_GEMM_MIN_PAIR_DENSITY = 0.70
const _GENERALIZED_DERIVATIVE_FULL_GEMM_MIN_ORBITALS = 64

# Choose scalar, full GEMM or rectangular GEMM from orbital/window size and required-pair density; keep QHC on its scalar path.
function _select_conventional_generalized_derivative_strategy(
    num_orbitals::Int,
    band_count::Int,
    required_pair_count::Int;
    qhc::Bool = false,
)
    num_orbitals > 0 || return :scalar
    band_count > 0 || return :scalar
    required_pair_count > 0 || return :scalar
    # The fixed N=16/32/64/128 calibration showed full GEMM slower than scalar QHC
    # even for the largest disjoint half/half band selection. Keep the prototype as
    # an oracle only; production QHC stays on the exact scalar summation order.
    qhc && return :scalar
    pair_density = required_pair_count / (band_count * band_count)
    if num_orbitals < _GENERALIZED_DERIVATIVE_GEMM_MIN_ORBITALS ||
       band_count < _GENERALIZED_DERIVATIVE_GEMM_MIN_BANDS ||
       pair_density < _GENERALIZED_DERIVATIVE_GEMM_MIN_PAIR_DENSITY
        return :scalar
    end
    if band_count == num_orbitals
        return num_orbitals >= _GENERALIZED_DERIVATIVE_FULL_GEMM_MIN_ORBITALS ? :full_gemm : :scalar
    end
    return :rectangular_gemm
end

# Combine one internal connection derivative with supplied connection/Hamiltonian commutators and the regularized band denominator.
@inline function _conventional_generalized_position_derivative_from_commutators(
    data::KPointMatrixData,
    n::Int,
    m::Int,
    a::Int,
    b::Int,
    connection_commutator::ComplexF64,
    hamiltonian_commutator::ComplexF64,
)
    endpoint_AD =
        data.internal_connection[n, n, a] * data.gauge_correction[n, m, b] -
        data.gauge_correction[n, n, b] * data.internal_connection[n, m, a]
    endpoint_HD =
        data.hamiltonian_derivatives[n, n, a] * data.gauge_correction[n, m, b] -
        data.gauge_correction[n, n, b] * data.hamiltonian_derivatives[n, m, a]
    if m != n
        endpoint_AD +=
            data.internal_connection[n, m, a] * data.gauge_correction[m, m, b] -
            data.gauge_correction[n, m, b] * data.internal_connection[m, m, a]
        endpoint_HD +=
            data.hamiltonian_derivatives[n, m, a] * data.gauge_correction[m, m, b] -
            data.gauge_correction[n, m, b] * data.hamiltonian_derivatives[m, m, a]
    end
    sum_AD = connection_commutator - endpoint_AD
    sum_HD = hamiltonian_commutator - endpoint_HD
    AD_bit =
        (data.internal_connection[n, n, b] - data.internal_connection[m, m, b]) *
        data.gauge_correction[n, m, a] +
        (data.internal_connection[n, n, a] - data.internal_connection[m, m, a]) *
        data.gauge_correction[n, m, b]
    AA_bit =
        (data.internal_connection[n, n, b] - data.internal_connection[m, m, b]) *
        data.internal_connection[n, m, a]
    DV_bit =
        (data.hamiltonian_derivatives[n, n, b] - data.hamiltonian_derivatives[m, m, b]) *
        data.gauge_correction[n, m, a] +
        (data.hamiltonian_derivatives[n, n, a] - data.hamiltonian_derivatives[m, m, a]) *
        data.gauge_correction[n, m, b]
    return data.internal_connection_derivatives[n, m, a, b] + AD_bit - 1.0im * AA_bit +
           sum_AD +
           1.0im *
           (data.hamiltonian_second_derivatives[n, m, a, b] + sum_HD + DV_bit) *
           (-data.inverse_energy_differences[n, m])
end

# Prepare selected connection/Hamiltonian commutators with full or rectangular matrix products in the supplied scratch.
function _prepare_conventional_generalized_derivative_commutators!(
    scratch::_ConventionalGeneralizedDerivativeScratch,
    data::KPointMatrixData,
    a::Int,
    b::Int,
    band_start::Int,
    band_end::Int,
    strategy::Symbol,
)
    if strategy === :full_gemm
        mul!(
            scratch.connection_commutator,
            @view(data.internal_connection[:, :, a]),
            @view(data.gauge_correction[:, :, b]),
        )
        mul!(
            scratch.product_scratch,
            @view(data.gauge_correction[:, :, b]),
            @view(data.internal_connection[:, :, a]),
        )
        @inbounds for column in axes(scratch.connection_commutator, 2)
            for row in axes(scratch.connection_commutator, 1)
                scratch.connection_commutator[row, column] -= scratch.product_scratch[row, column]
            end
        end
        mul!(
            scratch.hamiltonian_commutator,
            @view(data.hamiltonian_derivatives[:, :, a]),
            @view(data.gauge_correction[:, :, b]),
        )
        mul!(
            scratch.product_scratch,
            @view(data.gauge_correction[:, :, b]),
            @view(data.hamiltonian_derivatives[:, :, a]),
        )
        @inbounds for column in axes(scratch.hamiltonian_commutator, 2)
            for row in axes(scratch.hamiltonian_commutator, 1)
                scratch.hamiltonian_commutator[row, column] -= scratch.product_scratch[row, column]
            end
        end
        return scratch
    end
    strategy === :rectangular_gemm || error("Unsupported GEMM strategy=$(strategy).")
    band_range = band_start:band_end
    connection_commutator = @view scratch.connection_commutator[band_range, band_range]
    hamiltonian_commutator = @view scratch.hamiltonian_commutator[band_range, band_range]
    product_scratch = @view scratch.product_scratch[band_range, band_range]
    mul!(
        connection_commutator,
        @view(data.internal_connection[band_range, :, a]),
        @view(data.gauge_correction[:, band_range, b]),
    )
    mul!(
        product_scratch,
        @view(data.gauge_correction[band_range, :, b]),
        @view(data.internal_connection[:, band_range, a]),
    )
    @inbounds for column in axes(connection_commutator, 2)
        for row in axes(connection_commutator, 1)
            connection_commutator[row, column] -= product_scratch[row, column]
        end
    end
    mul!(
        hamiltonian_commutator,
        @view(data.hamiltonian_derivatives[band_range, :, a]),
        @view(data.gauge_correction[:, band_range, b]),
    )
    mul!(
        product_scratch,
        @view(data.gauge_correction[band_range, :, b]),
        @view(data.hamiltonian_derivatives[:, band_range, a]),
    )
    @inbounds for column in axes(hamiltonian_commutator, 2)
        for row in axes(hamiltonian_commutator, 1)
            hamiltonian_commutator[row, column] -= product_scratch[row, column]
        end
    end
    return scratch
end

# Read the prepared GEMM commutator entries and assemble one generalized-position derivative in the original Cartesian index order.
@inline function _conventional_generalized_position_derivative_gemm_element(
    data::KPointMatrixData,
    scratch::_ConventionalGeneralizedDerivativeScratch,
    n::Int,
    m::Int,
    a::Int,
    b::Int,
)
    return _conventional_generalized_position_derivative_from_commutators(
        data,
        n,
        m,
        a,
        b,
        scratch.connection_commutator[n, m],
        scratch.hamiltonian_commutator[n, m],
    )
end

"""
Return a conventional generalized-position derivative between ordered Hamiltonian-gauge bands.

Combine internal derivatives, connection commutators and Hamiltonian terms using the precomputed regularized inverse energy difference; `(a,b)` retain the implementation's derivative/connection order. Inputs must contain all prerequisite capabilities.
"""
@inline function conventional_generalized_position_derivative_element(
    data::KPointMatrixData,
    n::Int,
    m::Int,
    a::Int,
    b::Int,
    num_orbitals::Int,
)
    sum_AD = COMPLEX_ZERO
    sum_HD = COMPLEX_ZERO
    @inbounds for l in 1:num_orbitals
        if l != n && l != m
            sum_AD +=
                data.internal_connection[n, l, a] * data.gauge_correction[l, m, b] -
                data.gauge_correction[n, l, b] * data.internal_connection[l, m, a]
            sum_HD +=
                data.hamiltonian_derivatives[n, l, a] * data.gauge_correction[l, m, b] -
                data.gauge_correction[n, l, b] * data.hamiltonian_derivatives[l, m, a]
        end
    end
    AD_bit =
        (data.internal_connection[n, n, b] - data.internal_connection[m, m, b]) *
        data.gauge_correction[n, m, a] +
        (data.internal_connection[n, n, a] - data.internal_connection[m, m, a]) *
        data.gauge_correction[n, m, b]
    AA_bit =
        (data.internal_connection[n, n, b] - data.internal_connection[m, m, b]) *
        data.internal_connection[n, m, a]
    DV_bit =
        (data.hamiltonian_derivatives[n, n, b] - data.hamiltonian_derivatives[m, m, b]) *
        data.gauge_correction[n, m, a] +
        (data.hamiltonian_derivatives[n, n, a] - data.hamiltonian_derivatives[m, m, a]) *
        data.gauge_correction[n, m, b]
    return data.internal_connection_derivatives[n, m, a, b] + AD_bit - 1.0im * AA_bit +
           sum_AD +
           1.0im *
           (data.hamiltonian_second_derivatives[n, m, a, b] + sum_HD + DV_bit) *
           (-data.inverse_energy_differences[n, m])
end

# Count band pairs required by the current active mask and tensor request before selecting scalar or GEMM evaluation.
function _count_conventional_generalized_derivative_pairs(
    band_start::Int,
    band_end::Int,
    active_pair_mask::Union{Nothing, AbstractMatrix{Bool}},
    tensor_indices,
)
    active_pair_mask === nothing && return (band_end - band_start + 1)^2
    pair_count = 0
    if tensor_indices === nothing
        @inbounds for n in band_start:band_end
            for m in band_start:band_end
                (active_pair_mask[n, m] || active_pair_mask[m, n]) && (pair_count += 1)
            end
        end
    else
        @inbounds for n in band_start:band_end
            for m in band_start:band_end
                active_pair_mask[n, m] && (pair_count += n == m ? 1 : 2)
            end
        end
    end
    return pair_count
end

# Fill requested generalized derivatives from precomputed commutators, consuming already-validated normalized pair slices.
function _compute_conventional_generalized_position_derivative_gemm!(
    generalized_position_derivative::Array{ComplexF64, 4},
    data::KPointMatrixData,
    scratch::_ConventionalGeneralizedDerivativeScratch,
    band_start::Int,
    band_end::Int,
    spatial_dimension::Int,
    strategy::Symbol;
    active_pair_mask::Union{Nothing, AbstractMatrix{Bool}} = nothing,
    active_pairs_nmajor::Union{Nothing, AbstractVector{NTuple{2, Int}}} = nothing,
    active_pair_count::Int = 0,
    derivative_required_pairs_nmajor::Union{Nothing, AbstractVector{NTuple{2, Int}}} = nothing,
    derivative_pair_count::Int = 0,
    tensor_indices::Union{Nothing, AbstractVector{<:Integer}} = nothing,
)
    if tensor_indices === nothing
        derivative_pairs = derivative_required_pairs_nmajor
        required_pair_count = derivative_pair_count
        @inbounds for a in 1:spatial_dimension
            for b in 1:spatial_dimension
                _prepare_conventional_generalized_derivative_commutators!(
                    scratch,
                    data,
                    a,
                    b,
                    band_start,
                    band_end,
                    strategy,
                )
                if derivative_pairs === nothing
                    for n in band_start:band_end
                        for m in band_start:band_end
                            if active_pair_mask !== nothing &&
                               !active_pair_mask[n, m] &&
                               !active_pair_mask[m, n]
                                continue
                            end
                            generalized_position_derivative[n, m, a, b] =
                                _conventional_generalized_position_derivative_gemm_element(
                                    data,
                                    scratch,
                                    n,
                                    m,
                                    a,
                                    b,
                                )
                        end
                    end
                else
                    for pair_index in 1:required_pair_count
                        n, m = derivative_pairs[pair_index]
                        generalized_position_derivative[n, m, a, b] =
                            _conventional_generalized_position_derivative_gemm_element(
                                data,
                                scratch,
                                n,
                                m,
                                a,
                                b,
                            )
                    end
                end
            end
        end
        return generalized_position_derivative
    end

    a, b, c = tensor_indices
    pair_count = active_pair_count
    _prepare_conventional_generalized_derivative_commutators!(
        scratch,
        data,
        c,
        a,
        band_start,
        band_end,
        strategy,
    )
    if active_pairs_nmajor === nothing
        @inbounds for n in band_start:band_end
            for m in band_start:band_end
                active_pair_mask !== nothing && !active_pair_mask[n, m] && continue
                generalized_position_derivative[n, m, c, a] =
                    _conventional_generalized_position_derivative_gemm_element(
                        data,
                        scratch,
                        n,
                        m,
                        c,
                        a,
                    )
                if b == c
                    generalized_position_derivative[m, n, b, a] =
                        _conventional_generalized_position_derivative_gemm_element(
                            data,
                            scratch,
                            m,
                            n,
                            b,
                            a,
                        )
                end
            end
        end
    else
        @inbounds for pair_index in 1:pair_count
            n, m = active_pairs_nmajor[pair_index]
            generalized_position_derivative[n, m, c, a] =
                _conventional_generalized_position_derivative_gemm_element(
                    data,
                    scratch,
                    n,
                    m,
                    c,
                    a,
                )
            if b == c
                generalized_position_derivative[m, n, b, a] =
                    _conventional_generalized_position_derivative_gemm_element(
                        data,
                        scratch,
                        m,
                        n,
                        b,
                        a,
                    )
            end
        end
    end
    b == c && return generalized_position_derivative

    _prepare_conventional_generalized_derivative_commutators!(
        scratch,
        data,
        b,
        a,
        band_start,
        band_end,
        strategy,
    )
    if active_pairs_nmajor === nothing
        @inbounds for n in band_start:band_end
            for m in band_start:band_end
                active_pair_mask !== nothing && !active_pair_mask[n, m] && continue
                generalized_position_derivative[m, n, b, a] =
                    _conventional_generalized_position_derivative_gemm_element(
                        data,
                        scratch,
                        m,
                        n,
                        b,
                        a,
                    )
            end
        end
    else
        @inbounds for pair_index in 1:pair_count
            n, m = active_pairs_nmajor[pair_index]
            generalized_position_derivative[m, n, b, a] =
                _conventional_generalized_position_derivative_gemm_element(
                    data,
                    scratch,
                    m,
                    n,
                    b,
                    a,
                )
        end
    end
    return generalized_position_derivative
end

# Fill selected shift-current tensor entries from prepared generalized-position derivatives and Berry connections.
function _assemble_conventional_shift_current_kernel_from_derivative!(
    response_kernel::Array{ComplexF64, 5},
    generalized_position_derivative::Array{ComplexF64, 4},
    data::KPointMatrixData,
    band_start::Int,
    band_end::Int,
    spatial_dimension::Int;
    active_pair_mask::Union{Nothing, AbstractMatrix{Bool}} = nothing,
    active_pairs_nmajor::Union{Nothing, AbstractVector{NTuple{2, Int}}} = nothing,
    active_pair_count::Int = -1,
    tensor_indices::Union{Nothing, AbstractVector{<:Integer}} = nothing,
)
    if active_pairs_nmajor !== nothing
        pair_count = active_pair_count < 0 ? length(active_pairs_nmajor) : active_pair_count
        if tensor_indices === nothing
            @inbounds for pair_index in 1:pair_count
                n, m = active_pairs_nmajor[pair_index]
                for a in 1:spatial_dimension
                    for b in 1:spatial_dimension
                        for c in 1:spatial_dimension
                            response_kernel[n, m, a, b, c] =
                                -1.0im * (
                                    generalized_position_derivative[n, m, c, a] *
                                    data.berry_connection[m, n, b] -
                                    generalized_position_derivative[m, n, b, a] *
                                    data.berry_connection[n, m, c]
                                )
                        end
                    end
                end
            end
        else
            a, b, c = tensor_indices
            @inbounds for pair_index in 1:pair_count
                n, m = active_pairs_nmajor[pair_index]
                response_kernel[n, m, a, b, c] =
                    -1.0im * (
                        generalized_position_derivative[n, m, c, a] *
                        data.berry_connection[m, n, b] -
                        generalized_position_derivative[m, n, b, a] *
                        data.berry_connection[n, m, c]
                    )
            end
        end
        return response_kernel
    end
    if tensor_indices === nothing
        @inbounds for n in band_start:band_end
            for m in band_start:band_end
                active_pair_mask !== nothing && !active_pair_mask[n, m] && continue
                for a in 1:spatial_dimension
                    for b in 1:spatial_dimension
                        for c in 1:spatial_dimension
                            response_kernel[n, m, a, b, c] =
                                -1.0im * (
                                    generalized_position_derivative[n, m, c, a] *
                                    data.berry_connection[m, n, b] -
                                    generalized_position_derivative[m, n, b, a] *
                                    data.berry_connection[n, m, c]
                                )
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
                response_kernel[n, m, a, b, c] =
                    -1.0im * (
                        generalized_position_derivative[n, m, c, a] *
                        data.berry_connection[m, n, b] -
                        generalized_position_derivative[m, n, b, a] *
                        data.berry_connection[n, m, c]
                    )
            end
        end
    end
    return response_kernel
end

# Zero-allocation binary search of (n, m) in a strictly n-major sorted pair slice.
@inline function _sc_contains_sorted_pair(
    pairs::AbstractVector{NTuple{2, Int}},
    count::Int,
    target::NTuple{2, Int},
)
    lo = 1
    hi = count
    @inbounds while lo <= hi
        mid = (lo + hi) >>> 1
        cur = pairs[mid]
        if cur == target
            return true
        elseif cur < target
            lo = mid + 1
        else
            hi = mid - 1
        end
    end
    return false
end

# Validate band window bounds and normalize active/derivative pair prefixes to the single canonical bidirectional union.
function _normalize_conventional_band_window_and_pairs(
    num_orbitals::Int,
    band_start::Int,
    band_end::Int,
    active_pair_mask::Union{Nothing, AbstractMatrix{Bool}},
    active_pairs::Union{Nothing, AbstractVector{NTuple{2, Int}}},
    active_pair_count::Int,
    derivative_pairs::Union{Nothing, AbstractVector{NTuple{2, Int}}},
    derivative_pair_count::Int;
    require_derivative_union::Bool = true,
    active_pair_order::Symbol = :nmajor,
)
    num_orbitals >= 0 ||
        throw(ArgumentError("num_orbitals must be non-negative; got $(num_orbitals)."))
    (active_pair_order === :nmajor || active_pair_order === :mmajor) || throw(
        ArgumentError("active_pair_order must be :nmajor or :mmajor; got $(active_pair_order)."),
    )
    (1 <= band_start && band_start <= band_end && band_end <= num_orbitals) || throw(
        ArgumentError(
            "Invalid band window $(band_start):$(band_end) for num_orbitals=$(num_orbitals).",
        ),
    )
    (active_pair_count == -1 || active_pair_count >= 0) || throw(
        ArgumentError("active_pair_count must be -1 or non-negative; got $(active_pair_count)."),
    )
    (derivative_pair_count == -1 || derivative_pair_count >= 0) || throw(
        ArgumentError(
            "derivative_pair_count must be -1 or non-negative; got $(derivative_pair_count).",
        ),
    )
    if active_pairs === nothing && active_pair_count != -1
        throw(
            ArgumentError(
                "active_pair_count=$(active_pair_count) requires explicit active_pairs_nmajor.",
            ),
        )
    end
    if derivative_pairs === nothing && derivative_pair_count != -1
        throw(
            ArgumentError(
                "derivative_pair_count=$(derivative_pair_count) requires explicit derivative_required_pairs_nmajor.",
            ),
        )
    end
    if active_pair_mask !== nothing
        Base.require_one_based_indexing(active_pair_mask)
        (size(active_pair_mask, 1) >= band_end && size(active_pair_mask, 2) >= band_end) ||
            throw(DimensionMismatch("active_pair_mask smaller than band_end=$(band_end)."))
    end
    pair_count = 0
    active_strict_nmajor = (active_pair_order === :nmajor)
    if active_pairs !== nothing
        Base.require_one_based_indexing(active_pairs)
        pair_count = active_pair_count == -1 ? length(active_pairs) : active_pair_count
        0 <= pair_count <= length(active_pairs) || throw(BoundsError(active_pairs, pair_count))
        for pair_index in 1:pair_count
            n, m = active_pairs[pair_index]
            (band_start <= n <= band_end && band_start <= m <= band_end) ||
                throw(BoundsError((band_start:band_end, band_start:band_end), (n, m)))
            if pair_index > 1
                pn, pm = active_pairs[pair_index - 1]
                ordered =
                    active_pair_order === :nmajor ? (pn < n || (pn == n && pm < m)) :
                    (pm < m || (pm == m && pn < n))
                ordered || throw(
                    ArgumentError(
                        "active_pairs must be strictly sorted in $(active_pair_order) order without duplicates; invalid transition $((pn, pm)) -> $((n, m)).",
                    ),
                )
            end
        end
    end
    band_count = band_end - band_start + 1
    if derivative_pairs !== nothing
        Base.require_one_based_indexing(derivative_pairs)
        deriv_count = derivative_pair_count == -1 ? length(derivative_pairs) : derivative_pair_count
        0 <= deriv_count <= length(derivative_pairs) ||
            throw(BoundsError(derivative_pairs, deriv_count))
        strict_sorted = true
        for pair_index in 1:deriv_count
            n, m = derivative_pairs[pair_index]
            (band_start <= n <= band_end && band_start <= m <= band_end) ||
                throw(BoundsError((band_start:band_end, band_start:band_end), (n, m)))
            if pair_index > 1
                pn, pm = derivative_pairs[pair_index - 1]
                if pn == n && pm == m
                    throw(
                        ArgumentError(
                            "Duplicate pair $((n, m)) in derivative_required_pairs_nmajor.",
                        ),
                    )
                elseif !(pn < n || (pn == n && pm < m))
                    strict_sorted = false
                end
            end
        end
        seen_deriv = nothing
        if !strict_sorted
            seen_deriv = falses(band_count, band_count)
            @inbounds for pair_index in 1:deriv_count
                n, m = derivative_pairs[pair_index]
                rn = n - band_start + 1
                rm = m - band_start + 1
                seen_deriv[rn, rm] && throw(
                    ArgumentError("Duplicate pair $((n, m)) in derivative_required_pairs_nmajor."),
                )
                seen_deriv[rn, rm] = true
            end
        end
        # Enforce strict set equality between the explicit derivative prefix and the canonical bidirectional union.
        if active_pairs !== nothing
            if strict_sorted && active_strict_nmajor
                for pair_index in 1:pair_count
                    n, m = active_pairs[pair_index]
                    (
                        _sc_contains_sorted_pair(derivative_pairs, deriv_count, (n, m)) &&
                        _sc_contains_sorted_pair(derivative_pairs, deriv_count, (m, n))
                    ) || throw(
                        ArgumentError(
                            "derivative_required_pairs_nmajor must cover both forward and reverse active pair $((n, m)).",
                        ),
                    )
                end
                for pair_index in 1:deriv_count
                    n, m = derivative_pairs[pair_index]
                    (
                        _sc_contains_sorted_pair(active_pairs, pair_count, (n, m)) ||
                        _sc_contains_sorted_pair(active_pairs, pair_count, (m, n))
                    ) || throw(
                        ArgumentError(
                            "derivative_required_pairs_nmajor contains extraneous pair $((n, m)) outside canonical active bidirectional union.",
                        ),
                    )
                end
            else
                if seen_deriv === nothing
                    seen_deriv = falses(band_count, band_count)
                    @inbounds for pair_index in 1:deriv_count
                        n, m = derivative_pairs[pair_index]
                        seen_deriv[n - band_start + 1, m - band_start + 1] = true
                    end
                end
                expected_union = falses(band_count, band_count)
                @inbounds for pair_index in 1:pair_count
                    n, m = active_pairs[pair_index]
                    rn = n - band_start + 1
                    rm = m - band_start + 1
                    expected_union[rn, rm] = true
                    expected_union[rm, rn] = true
                end
                seen_deriv == expected_union || throw(
                    ArgumentError(
                        "derivative_required_pairs_nmajor must exactly equal the canonical bidirectional union of active_pairs_nmajor.",
                    ),
                )
            end
        elseif active_pair_mask !== nothing
            expected_count = 0
            @inbounds for n in band_start:band_end
                for m in band_start:band_end
                    (active_pair_mask[n, m] || active_pair_mask[m, n]) && (expected_count += 1)
                end
            end
            deriv_count == expected_count || throw(
                ArgumentError(
                    "derivative_required_pairs_nmajor length $(deriv_count) != canonical mask bidirectional union count $(expected_count).",
                ),
            )
            @inbounds for pair_index in 1:deriv_count
                n, m = derivative_pairs[pair_index]
                (active_pair_mask[n, m] || active_pair_mask[m, n]) || throw(
                    ArgumentError(
                        "derivative_required_pairs_nmajor pair $((n, m)) is not in canonical active_pair_mask bidirectional union.",
                    ),
                )
            end
        else
            expected_count = band_count * band_count
            deriv_count == expected_count || throw(
                ArgumentError(
                    "derivative_required_pairs_nmajor length $(deriv_count) != full band-window bidirectional count $(expected_count).",
                ),
            )
        end
        return pair_count, derivative_pairs, deriv_count
    elseif active_pairs !== nothing
        require_derivative_union || return pair_count, nothing, 0
        # Build the canonical deduplicated union of {(n, m), (m, n)} over the validated active prefix.
        seen = falses(band_count, band_count)
        union_pairs = NTuple{2, Int}[]
        sizehint!(union_pairs, min(band_count * band_count, 2 * pair_count))
        @inbounds for pair_index in 1:pair_count
            n, m = active_pairs[pair_index]
            rn = n - band_start + 1
            rm = m - band_start + 1
            if !seen[rn, rm]
                seen[rn, rm] = true
                push!(union_pairs, (n, m))
            end
            if !seen[rm, rn]
                seen[rm, rn] = true
                push!(union_pairs, (m, n))
            end
        end
        return pair_count, union_pairs, length(union_pairs)
    end
    return 0, nothing, 0
end

# Check one write target against every matrix-element, mask, pair-list, and component-selector read input without allocation.
@inline function _check_conventional_write_target_aliases(
    target,
    ic,
    gc,
    hd,
    icd,
    hsd,
    ied,
    bc,
    active_pair_mask,
    active_pairs_nmajor,
    derivative_required_pairs_nmajor,
    component_selector,
)
    (
        Base.mightalias(target, ic) ||
        Base.mightalias(target, gc) ||
        Base.mightalias(target, hd) ||
        Base.mightalias(target, icd) ||
        Base.mightalias(target, hsd) ||
        Base.mightalias(target, ied) ||
        Base.mightalias(target, bc) ||
        (active_pair_mask !== nothing && Base.mightalias(target, active_pair_mask)) ||
        (active_pairs_nmajor !== nothing && Base.mightalias(target, active_pairs_nmajor)) ||
        (
            derivative_required_pairs_nmajor !== nothing &&
            Base.mightalias(target, derivative_required_pairs_nmajor)
        ) ||
        (component_selector !== nothing && Base.mightalias(target, component_selector))
    ) && throw(
        ArgumentError(
            "Conventional shift-current write buffer must not alias any matrix-element, mask, pair-list, or component read input.",
        ),
    )
    return nothing
end

# Validate all seven KPointMatrixData capabilities, 1-based indexing, orbital/Cartesian sizes, and full write×read non-aliasing before any write.
function _validate_conventional_shift_current_workspace_and_aliases(
    response_kernel::Array{ComplexF64, 5},
    generalized_position_derivative::Array{ComplexF64, 4},
    data::KPointMatrixData,
    num_orbitals::Int,
    spatial_dimension::Int,
    active_pair_mask,
    active_pairs_nmajor,
    derivative_required_pairs_nmajor,
    component_selector,
)
    ic = data.internal_connection
    gc = data.gauge_correction
    hd = data.hamiltonian_derivatives
    icd = data.internal_connection_derivatives
    hsd = data.hamiltonian_second_derivatives
    ied = data.inverse_energy_differences
    bc = data.berry_connection
    (
        ic !== nothing &&
        gc !== nothing &&
        hd !== nothing &&
        icd !== nothing &&
        hsd !== nothing &&
        ied !== nothing &&
        bc !== nothing
    ) || throw(
        ArgumentError(
            "Conventional shift-current kernel requires all seven KPointMatrixData capabilities (internal_connection, gauge_correction, hamiltonian_derivatives, internal_connection_derivatives, hamiltonian_second_derivatives, inverse_energy_differences, berry_connection).",
        ),
    )
    Base.require_one_based_indexing(
        response_kernel,
        generalized_position_derivative,
        ic,
        gc,
        hd,
        icd,
        hsd,
        ied,
        bc,
    )
    (
        size(response_kernel, 1) >= num_orbitals &&
        size(response_kernel, 2) >= num_orbitals &&
        size(response_kernel, 3) >= spatial_dimension &&
        size(response_kernel, 4) >= spatial_dimension &&
        size(response_kernel, 5) >= spatial_dimension &&
        size(generalized_position_derivative, 1) >= num_orbitals &&
        size(generalized_position_derivative, 2) >= num_orbitals &&
        size(generalized_position_derivative, 3) >= spatial_dimension &&
        size(generalized_position_derivative, 4) >= spatial_dimension &&
        ndims(ic) == 3 &&
        size(ic, 1) == num_orbitals &&
        size(ic, 2) == num_orbitals &&
        size(ic, 3) >= spatial_dimension &&
        ndims(gc) == 3 &&
        size(gc, 1) == num_orbitals &&
        size(gc, 2) == num_orbitals &&
        size(gc, 3) >= spatial_dimension &&
        ndims(hd) == 3 &&
        size(hd, 1) == num_orbitals &&
        size(hd, 2) == num_orbitals &&
        size(hd, 3) >= spatial_dimension &&
        ndims(icd) == 4 &&
        size(icd, 1) == num_orbitals &&
        size(icd, 2) == num_orbitals &&
        size(icd, 3) >= spatial_dimension &&
        size(icd, 4) >= spatial_dimension &&
        ndims(hsd) == 4 &&
        size(hsd, 1) == num_orbitals &&
        size(hsd, 2) == num_orbitals &&
        size(hsd, 3) >= spatial_dimension &&
        size(hsd, 4) >= spatial_dimension &&
        ndims(ied) == 2 &&
        size(ied, 1) == num_orbitals &&
        size(ied, 2) == num_orbitals &&
        ndims(bc) == 3 &&
        size(bc, 1) == num_orbitals &&
        size(bc, 2) == num_orbitals &&
        size(bc, 3) >= spatial_dimension
    ) || throw(
        DimensionMismatch(
            "Conventional shift-current output or KPointMatrixData arrays are incompatible with (num_orbitals=$(num_orbitals), spatial_dimension=$(spatial_dimension)).",
        ),
    )
    Base.mightalias(response_kernel, generalized_position_derivative) && throw(
        ArgumentError(
            "Shift-current response_kernel and generalized_position_derivative must not alias.",
        ),
    )
    _check_conventional_write_target_aliases(
        response_kernel,
        ic,
        gc,
        hd,
        icd,
        hsd,
        ied,
        bc,
        active_pair_mask,
        active_pairs_nmajor,
        derivative_required_pairs_nmajor,
        component_selector,
    )
    _check_conventional_write_target_aliases(
        generalized_position_derivative,
        ic,
        gc,
        hd,
        icd,
        hsd,
        ied,
        bc,
        active_pair_mask,
        active_pairs_nmajor,
        derivative_required_pairs_nmajor,
        component_selector,
    )
    return nothing
end

# Validate GEMM commutator scratch dimensions, 1-based indexing, and non-aliasing against all write/read buffers before zeroing outputs.
function _validate_generalized_derivative_gemm_buffers(
    scratch::_ConventionalGeneralizedDerivativeScratch,
    response_kernel::Array{ComplexF64, 5},
    generalized_position_derivative::Array{ComplexF64, 4},
    data::KPointMatrixData,
    num_orbitals::Int,
    band_end::Int,
    spatial_dimension::Int,
    strategy::Symbol,
    active_pair_mask = nothing,
    active_pairs_nmajor = nothing,
    derivative_required_pairs_nmajor = nothing,
    component_selector = nothing,
)
    ic = data.internal_connection
    gc = data.gauge_correction
    hd = data.hamiltonian_derivatives
    icd = data.internal_connection_derivatives
    hsd = data.hamiltonian_second_derivatives
    ied = data.inverse_energy_differences
    bc = data.berry_connection
    Base.require_one_based_indexing(
        scratch.connection_commutator,
        scratch.hamiltonian_commutator,
        scratch.product_scratch,
        ic,
        gc,
        hd,
        bc,
    )
    if strategy === :full_gemm
        exact_dims = (num_orbitals, num_orbitals)
        size(scratch.connection_commutator) == exact_dims &&
        size(scratch.hamiltonian_commutator) == exact_dims &&
        size(scratch.product_scratch) == exact_dims || throw(
            DimensionMismatch(
                "Generalized-derivative full GEMM scratch must match exact size $(exact_dims); got $((size(scratch.connection_commutator), size(scratch.hamiltonian_commutator), size(scratch.product_scratch))).",
            ),
        )
        size(ic, 1) == num_orbitals &&
        size(ic, 2) == num_orbitals &&
        size(ic, 3) >= spatial_dimension &&
        size(gc, 1) == num_orbitals &&
        size(gc, 2) == num_orbitals &&
        size(gc, 3) >= spatial_dimension &&
        size(hd, 1) == num_orbitals &&
        size(hd, 2) == num_orbitals &&
        size(hd, 3) >= spatial_dimension || throw(
            DimensionMismatch(
                "Matrix-element arrays must have exact orbital axes ($(num_orbitals), $(num_orbitals)) and spatial_dimension >= $(spatial_dimension) for full GEMM.",
            ),
        )
    else
        size(scratch.connection_commutator, 1) >= band_end &&
        size(scratch.connection_commutator, 2) >= band_end &&
        size(scratch.hamiltonian_commutator, 1) >= band_end &&
        size(scratch.hamiltonian_commutator, 2) >= band_end &&
        size(scratch.product_scratch, 1) >= band_end &&
        size(scratch.product_scratch, 2) >= band_end || throw(
            DimensionMismatch(
                "Generalized-derivative rectangular GEMM scratch is smaller than required ($(band_end), $(band_end)).",
            ),
        )
        size(ic, 1) == num_orbitals &&
        size(ic, 2) == num_orbitals &&
        size(ic, 3) >= spatial_dimension &&
        size(gc, 1) == num_orbitals &&
        size(gc, 2) == num_orbitals &&
        size(gc, 3) >= spatial_dimension &&
        size(hd, 1) == num_orbitals &&
        size(hd, 2) == num_orbitals &&
        size(hd, 3) >= spatial_dimension || throw(
            DimensionMismatch(
                "Matrix-element arrays must have exact orbital axes ($(num_orbitals), $(num_orbitals)) and spatial_dimension >= $(spatial_dimension) for rectangular GEMM.",
            ),
        )
    end
    sc1 = scratch.connection_commutator
    sc2 = scratch.hamiltonian_commutator
    sc3 = scratch.product_scratch
    (
        Base.mightalias(sc1, sc2) ||
        Base.mightalias(sc1, sc3) ||
        Base.mightalias(sc2, sc3) ||
        Base.mightalias(sc1, response_kernel) ||
        Base.mightalias(sc1, generalized_position_derivative) ||
        Base.mightalias(sc2, response_kernel) ||
        Base.mightalias(sc2, generalized_position_derivative) ||
        Base.mightalias(sc3, response_kernel) ||
        Base.mightalias(sc3, generalized_position_derivative)
    ) && throw(
        ArgumentError(
            "Generalized-derivative GEMM scratch matrices must not alias each other or output buffers.",
        ),
    )
    _check_conventional_write_target_aliases(
        sc1,
        ic,
        gc,
        hd,
        icd,
        hsd,
        ied,
        bc,
        active_pair_mask,
        active_pairs_nmajor,
        derivative_required_pairs_nmajor,
        component_selector,
    )
    _check_conventional_write_target_aliases(
        sc2,
        ic,
        gc,
        hd,
        icd,
        hsd,
        ied,
        bc,
        active_pair_mask,
        active_pairs_nmajor,
        derivative_required_pairs_nmajor,
        component_selector,
    )
    _check_conventional_write_target_aliases(
        sc3,
        ic,
        gc,
        hd,
        icd,
        hsd,
        ied,
        bc,
        active_pair_mask,
        active_pairs_nmajor,
        derivative_required_pairs_nmajor,
        component_selector,
    )
    return nothing
end

# Return the exact deduplicated union pair count from the already-normalized derivative pair list or active pair mask.
function _count_deduplicated_derivative_union_pairs(
    band_start::Int,
    band_end::Int,
    active_pair_mask::Union{Nothing, AbstractMatrix{Bool}},
    normalized_derivative_pairs::Union{Nothing, AbstractVector{NTuple{2, Int}}},
    normalized_derivative_count::Int,
)
    normalized_derivative_pairs !== nothing && return normalized_derivative_count
    return _count_conventional_generalized_derivative_pairs(
        band_start,
        band_end,
        active_pair_mask,
        nothing,
    )
end

"""
For the band pair `(n,m)` and Cartesian indices `(a,b,c)`, this stores the
length-gauge bracket built from the generalized position derivative
`r_nm;c^a` and Hamiltonian-gauge Berry connections. The first two array indices
are ordered exactly as the transition screen; compact pair lists preserve the
dense n-major summation order. This routine applies no occupation, broadening,
charge, cell-volume, or k-point prefactor and mutates only caller-owned kernels.
"""
function compute_conventional_shift_current_kernel!(
    response_kernel::Array{ComplexF64, 5},
    generalized_position_derivative::Array{ComplexF64, 4},
    data::KPointMatrixData,
    band_start::Int64,
    band_end::Int64,
    num_orbitals::Int64,
    spatial_dimension::Int64,
    ;
    active_pair_mask::Union{Nothing, AbstractMatrix{Bool}} = nothing,
    active_pairs_nmajor::Union{Nothing, AbstractVector{NTuple{2, Int}}} = nothing,
    active_pair_count::Int = -1,
    derivative_required_pairs_nmajor::Union{Nothing, AbstractVector{NTuple{2, Int}}} = nothing,
    derivative_pair_count::Int = -1,
    tensor_indices::Union{Nothing, AbstractVector{<:Integer}} = nothing,
    _generalized_derivative_scratch::Union{Nothing, _ConventionalGeneralizedDerivativeScratch} = nothing,
    _generalized_derivative_strategy::Symbol = :auto,
)
    1 <= spatial_dimension <= 3 ||
        throw(ArgumentError("spatial_dimension must be in 1:3; got $(spatial_dimension)."))
    pair_count, norm_derivative_pairs, norm_deriv_count =
        _normalize_conventional_band_window_and_pairs(
            Int(num_orbitals),
            Int(band_start),
            Int(band_end),
            active_pair_mask,
            active_pairs_nmajor,
            active_pair_count,
            derivative_required_pairs_nmajor,
            derivative_pair_count,
        )
    _validate_conventional_shift_current_workspace_and_aliases(
        response_kernel,
        generalized_position_derivative,
        data,
        Int(num_orbitals),
        Int(spatial_dimension),
        active_pair_mask,
        active_pairs_nmajor,
        derivative_required_pairs_nmajor,
        tensor_indices,
    )
    norm_tensor_indices = nothing
    ti_a = 0
    ti_b = 0
    ti_c = 0
    if tensor_indices !== nothing
        Base.require_one_based_indexing(tensor_indices)
        length(tensor_indices) == 3 || throw(
            ArgumentError("tensor_indices must have length 3; got $(length(tensor_indices))."),
        )
        ti_a, ti_b, ti_c = Int(tensor_indices[1]), Int(tensor_indices[2]), Int(tensor_indices[3])
        (
            1 <= ti_a <= spatial_dimension &&
            1 <= ti_b <= spatial_dimension &&
            1 <= ti_c <= spatial_dimension
        ) || throw(BoundsError(response_kernel, (1, 1, ti_a, ti_b, ti_c)))
        norm_tensor_indices =
            tensor_indices isa Vector{Int} ? tensor_indices : Int[ti_a, ti_b, ti_c]
    end
    _generalized_derivative_strategy in _GENERALIZED_DERIVATIVE_STRATEGIES || error(
        "Unsupported generalized-derivative strategy=$(_generalized_derivative_strategy); " *
        "expected one of $(_GENERALIZED_DERIVATIVE_STRATEGIES).",
    )
    selected_strategy = :scalar
    if _generalized_derivative_scratch !== nothing && _generalized_derivative_strategy !== :scalar
        band_count = Int(band_end - band_start + 1)
        if _generalized_derivative_strategy === :auto
            if num_orbitals >= _GENERALIZED_DERIVATIVE_GEMM_MIN_ORBITALS &&
               band_count >= _GENERALIZED_DERIVATIVE_GEMM_MIN_BANDS
                required_pair_count = _count_deduplicated_derivative_union_pairs(
                    Int(band_start),
                    Int(band_end),
                    active_pair_mask,
                    norm_derivative_pairs,
                    norm_deriv_count,
                )
                selected_strategy = _select_conventional_generalized_derivative_strategy(
                    Int(num_orbitals),
                    band_count,
                    required_pair_count,
                )
            end
        else
            selected_strategy = _generalized_derivative_strategy
        end
        if selected_strategy !== :scalar
            _validate_generalized_derivative_gemm_buffers(
                _generalized_derivative_scratch,
                response_kernel,
                generalized_position_derivative,
                data,
                Int(num_orbitals),
                Int(band_end),
                Int(spatial_dimension),
                selected_strategy,
                active_pair_mask,
                active_pairs_nmajor,
                derivative_required_pairs_nmajor,
                tensor_indices,
            )
        end
    end
    _clear_response_kernel!(response_kernel, norm_tensor_indices)
    if norm_tensor_indices === nothing
        fill!(generalized_position_derivative, COMPLEX_ZERO)
    else
        fill!(@view(generalized_position_derivative[:, :, ti_c, ti_a]), COMPLEX_ZERO)
        ti_b == ti_c ||
            fill!(@view(generalized_position_derivative[:, :, ti_b, ti_a]), COMPLEX_ZERO)
    end

    if selected_strategy !== :scalar
        _compute_conventional_generalized_position_derivative_gemm!(
            generalized_position_derivative,
            data,
            _generalized_derivative_scratch,
            band_start,
            band_end,
            spatial_dimension,
            selected_strategy;
            active_pair_mask = active_pair_mask,
            active_pairs_nmajor = active_pairs_nmajor,
            active_pair_count = pair_count,
            derivative_required_pairs_nmajor = norm_derivative_pairs,
            derivative_pair_count = norm_deriv_count,
            tensor_indices = norm_tensor_indices,
        )
        return _assemble_conventional_shift_current_kernel_from_derivative!(
            response_kernel,
            generalized_position_derivative,
            data,
            band_start,
            band_end,
            spatial_dimension;
            active_pair_mask = active_pair_mask,
            active_pairs_nmajor = active_pairs_nmajor,
            active_pair_count = pair_count,
            tensor_indices = norm_tensor_indices,
        )
    end

    if active_pairs_nmajor !== nothing
        derivative_pairs = norm_derivative_pairs
        required_pair_count = norm_deriv_count
        if norm_tensor_indices === nothing
            @inbounds for pair_index in 1:required_pair_count
                n, m = derivative_pairs[pair_index]
                for a in 1:spatial_dimension
                    for b in 1:spatial_dimension
                        generalized_position_derivative[n, m, a, b] =
                            conventional_generalized_position_derivative_element(
                                data,
                                n,
                                m,
                                a,
                                b,
                                num_orbitals,
                            )
                    end
                end
            end
            @inbounds for pair_index in 1:pair_count
                n, m = active_pairs_nmajor[pair_index]
                for a in 1:spatial_dimension
                    for b in 1:spatial_dimension
                        for c in 1:spatial_dimension
                            response_kernel[n, m, a, b, c] =
                                -1.0im * (
                                    generalized_position_derivative[n, m, c, a] *
                                    data.berry_connection[m, n, b] -
                                    generalized_position_derivative[m, n, b, a] *
                                    data.berry_connection[n, m, c]
                                )
                        end
                    end
                end
            end
        else
            a, b, c = ti_a, ti_b, ti_c
            @inbounds for pair_index in 1:pair_count
                n, m = active_pairs_nmajor[pair_index]
                derivative_nm = conventional_generalized_position_derivative_element(
                    data,
                    n,
                    m,
                    c,
                    a,
                    num_orbitals,
                )
                derivative_mn = conventional_generalized_position_derivative_element(
                    data,
                    m,
                    n,
                    b,
                    a,
                    num_orbitals,
                )
                generalized_position_derivative[n, m, c, a] = derivative_nm
                generalized_position_derivative[m, n, b, a] = derivative_mn
                response_kernel[n, m, a, b, c] =
                    -1.0im * (
                        derivative_nm * data.berry_connection[m, n, b] -
                        derivative_mn * data.berry_connection[n, m, c]
                    )
            end
        end
        return response_kernel
    end

    if norm_tensor_indices === nothing
        @inbounds for n in band_start:band_end
            for m in band_start:band_end
                if active_pair_mask !== nothing &&
                   !active_pair_mask[n, m] &&
                   !active_pair_mask[m, n]
                    continue
                end
                for a in 1:spatial_dimension
                    for b in 1:spatial_dimension
                        generalized_position_derivative[n, m, a, b] =
                            conventional_generalized_position_derivative_element(
                                data,
                                n,
                                m,
                                a,
                                b,
                                num_orbitals,
                            )
                    end
                end
            end
        end

        @inbounds for n in band_start:band_end
            for m in band_start:band_end
                active_pair_mask !== nothing && !active_pair_mask[n, m] && continue
                for a in 1:spatial_dimension
                    for b in 1:spatial_dimension
                        for c in 1:spatial_dimension
                            # Store the manuscript-oriented response_kernel[n,m] with
                            # n=valence and m=conduction:
                            # \mathcal{Q}_{nm}^{abc} =
                            # -i[(D_a r^c_nm)r^b_mn - (D_a r^b_mn)r^c_nm].
                            # The explicit -i belongs to the code array response_kernel here,
                            # so prefactor, occupation_differences, delta, and response_kernel follow the formula
                            # convention directly.
                            response_kernel[n, m, a, b, c] =
                                -1.0im * (
                                    generalized_position_derivative[n, m, c, a] *
                                    data.berry_connection[m, n, b] -
                                    generalized_position_derivative[m, n, b, a] *
                                    data.berry_connection[n, m, c]
                                )
                        end
                    end
                end
            end
        end
    else
        a, b, c = ti_a, ti_b, ti_c
        @inbounds for n in band_start:band_end
            for m in band_start:band_end
                active_pair_mask !== nothing && !active_pair_mask[n, m] && continue
                derivative_nm = conventional_generalized_position_derivative_element(
                    data,
                    n,
                    m,
                    c,
                    a,
                    num_orbitals,
                )
                derivative_mn = conventional_generalized_position_derivative_element(
                    data,
                    m,
                    n,
                    b,
                    a,
                    num_orbitals,
                )
                generalized_position_derivative[n, m, c, a] = derivative_nm
                generalized_position_derivative[m, n, b, a] = derivative_mn
                response_kernel[n, m, a, b, c] =
                    -1.0im * (
                        derivative_nm * data.berry_connection[m, n, b] -
                        derivative_mn * data.berry_connection[n, m, c]
                    )
            end
        end
    end
    return response_kernel
end

# Compute selected conventional shift-current components while deduplicating shared generalized-derivative slices.
function _compute_conventional_shift_current_selected_kernel!(
    response_kernel::Array{ComplexF64, 5},
    generalized_position_derivative::Array{ComplexF64, 4},
    data::KPointMatrixData,
    band_start::Int64,
    band_end::Int64,
    num_orbitals::Int64,
    spatial_dimension::Int64,
    component_tuples::Vector{NTuple{3, Int}};
    active_pair_mask::Union{Nothing, AbstractMatrix{Bool}} = nothing,
    active_pairs_nmajor::Union{Nothing, AbstractVector{NTuple{2, Int}}} = nothing,
    active_pair_count::Int = -1,
    derivative_required_pairs_nmajor::Union{Nothing, AbstractVector{NTuple{2, Int}}} = nothing,
    derivative_pair_count::Int = -1,
    _generalized_derivative_scratch::Union{Nothing, _ConventionalGeneralizedDerivativeScratch} = nothing,
    _generalized_derivative_strategy::Symbol = :auto,
)
    Base.require_one_based_indexing(component_tuples)
    1 <= spatial_dimension <= 3 ||
        throw(ArgumentError("spatial_dimension must be in 1:3; got $(spatial_dimension)."))
    pair_count, norm_derivative_pairs, norm_deriv_count =
        _normalize_conventional_band_window_and_pairs(
            Int(num_orbitals),
            Int(band_start),
            Int(band_end),
            active_pair_mask,
            active_pairs_nmajor,
            active_pair_count,
            derivative_required_pairs_nmajor,
            derivative_pair_count,
        )
    _validate_conventional_shift_current_workspace_and_aliases(
        response_kernel,
        generalized_position_derivative,
        data,
        Int(num_orbitals),
        Int(spatial_dimension),
        active_pair_mask,
        active_pairs_nmajor,
        derivative_required_pairs_nmajor,
        component_tuples,
    )
    _generalized_derivative_strategy in _GENERALIZED_DERIVATIVE_STRATEGIES || error(
        "Unsupported generalized-derivative strategy=$(_generalized_derivative_strategy); " *
        "expected one of $(_GENERALIZED_DERIVATIVE_STRATEGIES).",
    )
    fwd_mask = UInt16(0)
    rev_mask = UInt16(0)
    for (a, b, c) in component_tuples
        1 <= a <= spatial_dimension && 1 <= b <= spatial_dimension && 1 <= c <= spatial_dimension ||
            throw(BoundsError(response_kernel, (1, 1, a, b, c)))
        fwd_mask |= UInt16(1) << ((c - 1) * 3 + (a - 1))
        rev_mask |= UInt16(1) << ((b - 1) * 3 + (a - 1))
    end
    isempty(component_tuples) && return response_kernel
    any_mask = fwd_mask | rev_mask

    use_gemm = false
    selected_strategy = :scalar
    if _generalized_derivative_scratch !== nothing && _generalized_derivative_strategy !== :scalar
        band_count = Int(band_end - band_start + 1)
        if _generalized_derivative_strategy === :auto
            if num_orbitals >= _GENERALIZED_DERIVATIVE_GEMM_MIN_ORBITALS &&
               band_count >= _GENERALIZED_DERIVATIVE_GEMM_MIN_BANDS
                required_pair_count = _count_deduplicated_derivative_union_pairs(
                    Int(band_start),
                    Int(band_end),
                    active_pair_mask,
                    norm_derivative_pairs,
                    norm_deriv_count,
                )
                selected_strategy = _select_conventional_generalized_derivative_strategy(
                    Int(num_orbitals),
                    band_count,
                    required_pair_count,
                )
            end
        else
            selected_strategy = _generalized_derivative_strategy
        end
        use_gemm = selected_strategy !== :scalar
        if use_gemm
            _validate_generalized_derivative_gemm_buffers(
                _generalized_derivative_scratch,
                response_kernel,
                generalized_position_derivative,
                data,
                Int(num_orbitals),
                Int(band_end),
                Int(spatial_dimension),
                selected_strategy,
                active_pair_mask,
                active_pairs_nmajor,
                derivative_required_pairs_nmajor,
                component_tuples,
            )
        end
    end

    # All validation succeeded; clear only target slices before computing derivatives and kernel.
    for (a, b, c) in component_tuples
        fill!(@view(response_kernel[:, :, a, b, c]), COMPLEX_ZERO)
    end
    for a in 1:spatial_dimension, d in 1:spatial_dimension
        bit = UInt16(1) << ((d - 1) * 3 + (a - 1))
        (any_mask & bit) == 0 && continue
        fill!(@view(generalized_position_derivative[:, :, d, a]), COMPLEX_ZERO)
    end
    for a in 1:spatial_dimension, d in 1:spatial_dimension
        bit = UInt16(1) << ((d - 1) * 3 + (a - 1))
        (any_mask & bit) == 0 && continue
        need_fwd = (fwd_mask & bit) != 0
        need_rev = (rev_mask & bit) != 0
        if use_gemm
            _prepare_conventional_generalized_derivative_commutators!(
                _generalized_derivative_scratch,
                data,
                d,
                a,
                band_start,
                band_end,
                selected_strategy,
            )
            if active_pairs_nmajor !== nothing
                @inbounds for pair_index in 1:pair_count
                    n, m = active_pairs_nmajor[pair_index]
                    if need_fwd
                        generalized_position_derivative[n, m, d, a] =
                            _conventional_generalized_position_derivative_gemm_element(
                                data,
                                _generalized_derivative_scratch,
                                n,
                                m,
                                d,
                                a,
                            )
                    end
                    if need_rev
                        generalized_position_derivative[m, n, d, a] =
                            _conventional_generalized_position_derivative_gemm_element(
                                data,
                                _generalized_derivative_scratch,
                                m,
                                n,
                                d,
                                a,
                            )
                    end
                end
            else
                @inbounds for n in band_start:band_end, m in band_start:band_end
                    active_pair_mask !== nothing && !active_pair_mask[n, m] && continue
                    if need_fwd
                        generalized_position_derivative[n, m, d, a] =
                            _conventional_generalized_position_derivative_gemm_element(
                                data,
                                _generalized_derivative_scratch,
                                n,
                                m,
                                d,
                                a,
                            )
                    end
                    if need_rev
                        generalized_position_derivative[m, n, d, a] =
                            _conventional_generalized_position_derivative_gemm_element(
                                data,
                                _generalized_derivative_scratch,
                                m,
                                n,
                                d,
                                a,
                            )
                    end
                end
            end
        else
            if active_pairs_nmajor !== nothing
                @inbounds for pair_index in 1:pair_count
                    n, m = active_pairs_nmajor[pair_index]
                    if need_fwd
                        generalized_position_derivative[n, m, d, a] =
                            conventional_generalized_position_derivative_element(
                                data,
                                n,
                                m,
                                d,
                                a,
                                num_orbitals,
                            )
                    end
                    if need_rev
                        generalized_position_derivative[m, n, d, a] =
                            conventional_generalized_position_derivative_element(
                                data,
                                m,
                                n,
                                d,
                                a,
                                num_orbitals,
                            )
                    end
                end
            else
                @inbounds for n in band_start:band_end, m in band_start:band_end
                    active_pair_mask !== nothing && !active_pair_mask[n, m] && continue
                    if need_fwd
                        generalized_position_derivative[n, m, d, a] =
                            conventional_generalized_position_derivative_element(
                                data,
                                n,
                                m,
                                d,
                                a,
                                num_orbitals,
                            )
                    end
                    if need_rev
                        generalized_position_derivative[m, n, d, a] =
                            conventional_generalized_position_derivative_element(
                                data,
                                m,
                                n,
                                d,
                                a,
                                num_orbitals,
                            )
                    end
                end
            end
        end
    end

    if active_pairs_nmajor !== nothing
        @inbounds for (a, b, c) in component_tuples
            for pair_index in 1:pair_count
                n, m = active_pairs_nmajor[pair_index]
                response_kernel[n, m, a, b, c] =
                    -1.0im * (
                        generalized_position_derivative[n, m, c, a] *
                        data.berry_connection[m, n, b] -
                        generalized_position_derivative[m, n, b, a] *
                        data.berry_connection[n, m, c]
                    )
            end
        end
    else
        @inbounds for (a, b, c) in component_tuples
            for n in band_start:band_end, m in band_start:band_end
                active_pair_mask !== nothing && !active_pair_mask[n, m] && continue
                response_kernel[n, m, a, b, c] =
                    -1.0im * (
                        generalized_position_derivative[n, m, c, a] *
                        data.berry_connection[m, n, b] -
                        generalized_position_derivative[m, n, b, a] *
                        data.berry_connection[n, m, c]
                    )
            end
        end
    end
    return response_kernel
end

"""
Add occupation/broadening-weighted conventional kernels into `local_response[energy,a,b,c]`.

Multiply by the supplied prefactor, preserve active-pair traversal when provided, and reuse optional contraction scratch. Return the mutated tensor without k-mesh normalization.
"""
function accumulate_conventional_response!(
    local_response::Array{ComplexF64, 4},
    response_kernel::Array{ComplexF64, 5},
    occupation_differences::Matrix{Float64},
    delta::Array{Float64, 3},
    prefactor,
    band_start::Int64,
    band_end::Int64,
    spatial_dimension::Int64,
    ;
    active_pairs_mmajor::Union{Nothing, AbstractVector{NTuple{2, Int}}} = nothing,
    active_pair_count::Int = -1,
    frequency_weights::Union{Nothing, Vector{Float64}} = nothing,
    _frequency_contraction_scratch::Union{Nothing, _FrequencyContractionScratch} = nothing,
)
    Base.require_one_based_indexing(local_response, response_kernel, occupation_differences, delta)
    num_orbitals = min(size(occupation_differences, 1), size(occupation_differences, 2))
    pair_count, _, _ = _normalize_conventional_band_window_and_pairs(
        num_orbitals,
        Int(band_start),
        Int(band_end),
        nothing,
        active_pairs_mmajor,
        active_pair_count,
        nothing,
        -1;
        require_derivative_union = false,
        active_pair_order = :mmajor,
    )
    (
        Base.mightalias(local_response, response_kernel) ||
        Base.mightalias(local_response, occupation_differences) ||
        Base.mightalias(local_response, delta) ||
        (active_pairs_mmajor !== nothing && Base.mightalias(local_response, active_pairs_mmajor))
    ) && throw(
        ArgumentError(
            "accumulate_conventional_response! local_response must not alias response_kernel, occupation_differences, delta, or active_pairs_mmajor.",
        ),
    )
    if frequency_weights !== nothing
        Base.require_one_based_indexing(frequency_weights)
        (
            Base.mightalias(frequency_weights, local_response) ||
            Base.mightalias(frequency_weights, response_kernel) ||
            Base.mightalias(frequency_weights, occupation_differences) ||
            Base.mightalias(frequency_weights, delta) ||
            (
                active_pairs_mmajor !== nothing &&
                Base.mightalias(frequency_weights, active_pairs_mmajor)
            )
        ) && throw(
            ArgumentError(
                "accumulate_conventional_response! frequency_weights must not alias response outputs or read inputs.",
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
            (active_pairs_mmajor !== nothing && _scratch_aliases_array(fcs, active_pairs_mmajor)) ||
            (frequency_weights !== nothing && _scratch_aliases_array(fcs, frequency_weights))
        ) && throw(
            ArgumentError(
                "accumulate_conventional_response! _frequency_contraction_scratch must not alias outputs or read inputs.",
            ),
        )
    end
    1 <= spatial_dimension <= 3 ||
        throw(ArgumentError("spatial_dimension must be in 1:3; got $(spatial_dimension)."))
    num_photon_energies = size(delta, 1)
    size(local_response, 1) == num_photon_energies &&
    size(local_response, 2) >= spatial_dimension &&
    size(local_response, 3) >= spatial_dimension &&
    size(local_response, 4) >= spatial_dimension &&
    size(response_kernel, 1) >= band_end &&
    size(response_kernel, 2) >= band_end &&
    size(response_kernel, 3) >= spatial_dimension &&
    size(response_kernel, 4) >= spatial_dimension &&
    size(response_kernel, 5) >= spatial_dimension &&
    size(delta, 2) >= band_end &&
    size(delta, 3) >= band_end || throw(
        DimensionMismatch("accumulate_conventional_response! buffer dimensions are incompatible."),
    )
    if active_pairs_mmajor !== nothing
        @inbounds for energy_index in 1:num_photon_energies
            for pair_index in 1:pair_count
                n, m = active_pairs_mmajor[pair_index]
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
        return local_response
    end
    band_count = band_end - band_start + 1
    can_use_flattened_contraction =
        size(local_response, 2) == spatial_dimension &&
        size(local_response, 3) == spatial_dimension &&
        size(local_response, 4) == spatial_dimension &&
        size(response_kernel, 1) == num_orbitals &&
        size(response_kernel, 2) == num_orbitals &&
        size(response_kernel, 3) == spatial_dimension &&
        size(response_kernel, 4) == spatial_dimension &&
        size(response_kernel, 5) == spatial_dimension &&
        size(occupation_differences, 1) == num_orbitals &&
        size(occupation_differences, 2) == num_orbitals &&
        size(delta, 2) == num_orbitals &&
        size(delta, 3) == num_orbitals
    frequency_contraction_strategy =
        can_use_flattened_contraction ?
        _select_frequency_contraction_strategy(
            num_photon_energies,
            band_count^2,
            active_pairs_mmajor,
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
            pair_order = :mmajor,
        )
    end
    use_pair_tensor_frequency =
        frequency_weights !== nothing &&
        length(frequency_weights) >= num_photon_energies &&
        num_photon_energies >= 200 &&
        band_count >= 32
    if use_pair_tensor_frequency
        @inbounds for m in band_start:band_end
            for n in band_start:band_end
                for energy_index in 1:num_photon_energies
                    frequency_weights[energy_index] =
                        occupation_differences[n, m] * delta[energy_index, n, m]
                end
                for c in 1:spatial_dimension
                    for b in 1:spatial_dimension
                        for a in 1:spatial_dimension
                            kernel = response_kernel[n, m, a, b, c]
                            for energy_index in 1:num_photon_energies
                                weight = frequency_weights[energy_index]
                                weight == 0.0 && continue
                                cweight = prefactor * weight
                                local_response[energy_index, a, b, c] += cweight * kernel
                            end
                        end
                    end
                end
            end
        end
        return local_response
    end
    @inbounds for energy_index in 1:num_photon_energies
        for m in band_start:band_end
            for n in band_start:band_end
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
Sum one `(a,b,c)` conventional response component over weighted band pairs at a single photon energy.

The caller supplies occupation differences, delta weights and the physical prefactor; preserve selected pair order without mutating the kernel.
"""
function conventional_component_response(
    response_kernel::Array{ComplexF64, 5},
    occupation_differences::AbstractMatrix{Float64},
    delta::AbstractMatrix{Float64},
    prefactor,
    tensor_indices::Vector{Int},
    band_start::Int64,
    band_end::Int64,
    ;
    active_pairs_mmajor::Union{Nothing, AbstractVector{NTuple{2, Int}}} = nothing,
    active_pair_count::Int = -1,
)
    Base.require_one_based_indexing(response_kernel, occupation_differences, delta, tensor_indices)
    length(tensor_indices) == 3 ||
        throw(ArgumentError("tensor_indices must have length 3; got $(length(tensor_indices))."))
    a, b, c = tensor_indices
    checkbounds(response_kernel, 1, 1, a, b, c)
    num_orbitals = min(size(occupation_differences, 1), size(occupation_differences, 2))
    pair_count, _, _ = _normalize_conventional_band_window_and_pairs(
        num_orbitals,
        Int(band_start),
        Int(band_end),
        nothing,
        active_pairs_mmajor,
        active_pair_count,
        nothing,
        -1;
        require_derivative_union = false,
        active_pair_order = :mmajor,
    )
    (
        size(response_kernel, 1) >= band_end &&
        size(response_kernel, 2) >= band_end &&
        size(delta, 1) >= band_end &&
        size(delta, 2) >= band_end
    ) || throw(
        DimensionMismatch(
            "conventional_component_response buffers are smaller than band_end=$(band_end).",
        ),
    )
    value = COMPLEX_ZERO
    if active_pairs_mmajor !== nothing
        @inbounds for pair_index in 1:pair_count
            n, m = active_pairs_mmajor[pair_index]
            weight = occupation_differences[n, m] * delta[n, m]
            if weight != 0.0
                value += prefactor * weight * response_kernel[n, m, a, b, c]
            end
        end
        return value
    end
    @inbounds for m in band_start:band_end
        for n in band_start:band_end
            weight = occupation_differences[n, m] * delta[n, m]
            if weight != 0.0
                value += prefactor * weight * response_kernel[n, m, a, b, c]
            end
        end
    end
    return value
end
