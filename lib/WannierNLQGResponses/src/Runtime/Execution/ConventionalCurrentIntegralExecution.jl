# Zero-allocation binary search of (n, m) in a strictly n-major sorted active-pair list.
@inline function _contains_sorted_nmajor_pair(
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

# Verify that active_pairs_nmajor and active_pairs_mmajor stay within band_start:band_end and represent the exact same pair multiset.
function _validate_active_pair_lists_match(
    nmajor::AbstractVector{NTuple{2, Int}},
    ncount::Int,
    mmajor::AbstractVector{NTuple{2, Int}},
    mcount::Int,
    band_start::Int,
    band_end::Int,
)
    Base.require_one_based_indexing(nmajor, mmajor)
    (0 <= ncount <= length(nmajor)) || throw(BoundsError(nmajor, ncount))
    (0 <= mcount <= length(mmajor)) || throw(BoundsError(mmajor, mcount))
    ncount == mcount || throw(
        DimensionMismatch(
            "Active pair counts disagree between nmajor ($(ncount)) and mmajor ($(mcount)).",
        ),
    )
    n_strict = true
    m_strict = true
    for i in 1:ncount
        n1, m1 = nmajor[i]
        (band_start <= n1 <= band_end && band_start <= m1 <= band_end) ||
            throw(BoundsError((band_start:band_end, band_start:band_end), (n1, m1)))
        n2, m2 = mmajor[i]
        (band_start <= n2 <= band_end && band_start <= m2 <= band_end) ||
            throw(BoundsError((band_start:band_end, band_start:band_end), (n2, m2)))
        if i > 1
            pn1, pm1 = nmajor[i - 1]
            (pn1 < n1 || (pn1 == n1 && pm1 < m1)) || (n_strict = false)
            pn2, pm2 = mmajor[i - 1]
            (pm2 < m2 || (pm2 == m2 && pn2 < n2)) || (m_strict = false)
        end
    end
    if n_strict && m_strict
        for i in 1:mcount
            _contains_sorted_nmajor_pair(nmajor, ncount, mmajor[i]) || throw(
                ArgumentError(
                    "Active pair sets disagree between nmajor and mmajor at $(mmajor[i]).",
                ),
            )
        end
        return ncount
    end
    sorted_n = sort!(collect(@view(nmajor[1:ncount])))
    sorted_m = sort!(collect(@view(mmajor[1:mcount])))
    sorted_n == sorted_m ||
        throw(ArgumentError("Active pair multisets disagree between nmajor and mmajor."))
    return ncount
end

# Validate that component_vectors and component_tuples share one consistent, 1-based canonical representation.
function _validate_selected_component_representations(
    component_vectors::Vector{Vector{Int}},
    component_tuples::Vector{NTuple{N, Int}},
) where {N}
    Base.require_one_based_indexing(component_vectors, component_tuples)
    length(component_vectors) == length(component_tuples) || throw(
        DimensionMismatch(
            "component_vectors length $(length(component_vectors)) != component_tuples length $(length(component_tuples)).",
        ),
    )
    for idx in eachindex(component_vectors, component_tuples)
        vec = component_vectors[idx]
        tup = component_tuples[idx]
        Base.require_one_based_indexing(vec)
        length(vec) == N || throw(
            DimensionMismatch(
                "component_vectors[$(idx)] length $(length(vec)) != tuple rank $(N).",
            ),
        )
        for d in 1:N
            vec[d] == tup[d] || throw(
                ArgumentError(
                    "component_vectors[$(idx)]=$(vec) does not match component_tuples[$(idx)]=$(tup).",
                ),
            )
        end
    end
    return nothing
end

# Accumulate only the raw tensor components touched by the invariant basis without splats or per-k allocations.
function _accumulate_selected_conventional_shift_current!(
    target::AbstractArray{ComplexF64, 4},
    component_tuples::Vector{NTuple{3, Int}},
    ws,
    data,
    transition_screen,
    prefactor,
    band_start,
    band_end,
    num_orbitals,
    spatial_dimension,
)
    Base.require_one_based_indexing(
        target,
        ws.response_kernel,
        transition_screen.occupation_differences,
        transition_screen.delta,
        component_tuples,
    )
    1 <= spatial_dimension <= 3 ||
        throw(ArgumentError("spatial_dimension must be in 1:3; got $(spatial_dimension)."))
    (1 <= band_start && band_start <= band_end && band_end <= num_orbitals) || throw(
        ArgumentError(
            "Invalid band window $(band_start):$(band_end) for num_orbitals=$(num_orbitals).",
        ),
    )
    occ = transition_screen.occupation_differences
    delta = transition_screen.delta
    kernel = ws.response_kernel
    nE = size(delta, 1)
    size(target, 1) == nE ||
        throw(DimensionMismatch("target frequency axis != delta frequency axis"))
    (
        size(occ, 1) >= band_end &&
        size(occ, 2) >= band_end &&
        size(delta, 2) >= band_end &&
        size(delta, 3) >= band_end &&
        size(kernel, 1) >= num_orbitals &&
        size(kernel, 2) >= num_orbitals
    ) || throw(BoundsError(occ, (band_start, band_end)))
    for (a, b, c) in component_tuples
        (
            1 <= a <= spatial_dimension &&
            1 <= b <= spatial_dimension &&
            1 <= c <= spatial_dimension
        ) || throw(BoundsError(target, (1, a, b, c)))
        checkbounds(target, 1:nE, a, b, c)
        checkbounds(kernel, 1, 1, a, b, c)
    end
    active_pairs_nmajor =
        transition_screen.use_active_pair_list ? transition_screen.active_pairs_nmajor : nothing
    active_pairs_mmajor =
        transition_screen.use_active_pair_list ? transition_screen.active_pairs_mmajor : nothing
    derivative_required_pairs_nmajor =
        transition_screen.use_active_pair_list ?
        transition_screen.derivative_required_pairs_nmajor : nothing
    pair_count = 0
    if active_pairs_nmajor !== nothing || active_pairs_mmajor !== nothing
        (active_pairs_nmajor !== nothing && active_pairs_mmajor !== nothing) ||
            throw(ArgumentError("Both active_pairs_nmajor and active_pairs_mmajor are required."))
        pair_count = _validate_active_pair_lists_match(
            active_pairs_nmajor,
            transition_screen.active_pairs_nmajor_length,
            active_pairs_mmajor,
            transition_screen.active_pairs_mmajor_length,
            Int(band_start),
            Int(band_end),
        )
    end
    _compute_conventional_shift_current_selected_kernel!(
        ws.response_kernel,
        ws.generalized_position_derivative,
        data,
        band_start,
        band_end,
        num_orbitals,
        spatial_dimension,
        component_tuples;
        active_pair_mask = transition_screen.active_pair_mask,
        active_pairs_nmajor = active_pairs_nmajor,
        active_pair_count = active_pairs_nmajor === nothing ? -1 :
                            transition_screen.active_pairs_nmajor_length,
        derivative_required_pairs_nmajor = derivative_required_pairs_nmajor,
        derivative_pair_count = derivative_required_pairs_nmajor === nothing ? -1 :
                                transition_screen.derivative_required_pairs_nmajor_length,
        _generalized_derivative_scratch = ws.generalized_derivative_scratch,
    )
    if active_pairs_mmajor !== nothing
        @inbounds for (a, b, c) in component_tuples
            for pair_index in 1:pair_count
                n, m = active_pairs_mmajor[pair_index]
                occ_nm = occ[n, m]
                kval = kernel[n, m, a, b, c]
                for energy_index in 1:nE
                    weight = occ_nm * delta[energy_index, n, m]
                    weight == 0.0 && continue
                    target[energy_index, a, b, c] += (prefactor * weight) * kval
                end
            end
        end
    else
        @inbounds for (a, b, c) in component_tuples
            for m in band_start:band_end, n in band_start:band_end
                occ_nm = occ[n, m]
                kval = kernel[n, m, a, b, c]
                for energy_index in 1:nE
                    weight = occ_nm * delta[energy_index, n, m]
                    weight == 0.0 && continue
                    target[energy_index, a, b, c] += (prefactor * weight) * kval
                end
            end
        end
    end
    return target
end

# Accumulate selected raw injection-current tensor components without splats or per-k allocations.
function _accumulate_selected_injection_current!(
    target::AbstractArray{ComplexF64, 4},
    component_vectors::Vector{Vector{Int}},
    component_tuples::Vector{NTuple{3, Int}},
    response_kernel,
    data,
    transition_screen,
    prefactor,
    band_start,
    band_end,
    spatial_dimension,
)
    Base.require_one_based_indexing(
        target,
        response_kernel,
        transition_screen.occupation_differences,
        transition_screen.delta,
    )
    _validate_selected_component_representations(component_vectors, component_tuples)
    1 <= spatial_dimension <= 3 ||
        throw(ArgumentError("spatial_dimension must be in 1:3; got $(spatial_dimension)."))
    active_pairs =
        transition_screen.use_active_pair_list ? transition_screen.active_pairs_nmajor : nothing
    occ = transition_screen.occupation_differences
    delta = transition_screen.delta
    nE = size(delta, 1)
    size(target, 1) == nE ||
        throw(DimensionMismatch("target frequency axis != delta frequency axis"))
    (
        1 <= band_start &&
        band_start <= band_end &&
        band_end <= size(occ, 1) &&
        band_end <= size(occ, 2) &&
        band_end <= size(delta, 2) &&
        band_end <= size(delta, 3) &&
        band_end <= size(response_kernel, 1) &&
        band_end <= size(response_kernel, 2)
    ) || throw(BoundsError(occ, (band_start, band_end)))
    pair_count = 0
    if active_pairs !== nothing
        Base.require_one_based_indexing(active_pairs)
        pair_count = transition_screen.active_pairs_nmajor_length
        0 <= pair_count <= length(active_pairs) || throw(BoundsError(active_pairs, pair_count))
        for pair_index in 1:pair_count
            n, m = active_pairs[pair_index]
            (band_start <= n <= band_end && band_start <= m <= band_end) ||
                throw(BoundsError((band_start:band_end, band_start:band_end), (n, m)))
        end
    end
    for (a, b, c) in component_tuples
        (
            1 <= a <= spatial_dimension &&
            1 <= b <= spatial_dimension &&
            1 <= c <= spatial_dimension
        ) || throw(BoundsError(target, (1, a, b, c)))
        checkbounds(target, 1:nE, a, b, c)
        checkbounds(response_kernel, 1, 1, a, b, c)
    end
    for idx in eachindex(component_vectors, component_tuples)
        component = component_vectors[idx]
        a, b, c = component_tuples[idx]
        compute_injection_current_kernel!(
            response_kernel,
            data,
            band_start,
            band_end,
            spatial_dimension,
            active_pair_mask = transition_screen.active_pair_mask,
            active_pairs_nmajor = active_pairs,
            active_pair_count = active_pairs === nothing ? -1 :
                                transition_screen.active_pairs_nmajor_length,
            tensor_indices = component,
        )
        if active_pairs !== nothing
            @inbounds for pair_index in 1:pair_count
                n, m = active_pairs[pair_index]
                occ_nm = occ[n, m]
                kval = response_kernel[n, m, a, b, c]
                for energy_index in 1:nE
                    weight = occ_nm * delta[energy_index, n, m]
                    weight == 0.0 && continue
                    target[energy_index, a, b, c] += (prefactor * weight) * kval
                end
            end
        else
            @inbounds for n in band_start:band_end, m in band_start:band_end
                occ_nm = occ[n, m]
                kval = response_kernel[n, m, a, b, c]
                for energy_index in 1:nE
                    weight = occ_nm * delta[energy_index, n, m]
                    weight == 0.0 && continue
                    target[energy_index, a, b, c] += (prefactor * weight) * kval
                end
            end
        end
    end
    return target
end

# Accumulate selected raw injection-spin-current tensor components without splats or per-k allocations.
function _accumulate_selected_injection_spin_current!(
    target::AbstractArray{ComplexF64, 5},
    component_vectors::Vector{Vector{Int}},
    component_tuples::Vector{NTuple{4, Int}},
    response_kernel,
    data,
    transition_screen,
    prefactor,
    band_start,
    band_end,
    spatial_dimension,
)
    Base.require_one_based_indexing(
        target,
        response_kernel,
        transition_screen.occupation_differences,
        transition_screen.delta,
    )
    _validate_selected_component_representations(component_vectors, component_tuples)
    1 <= spatial_dimension <= 3 ||
        throw(ArgumentError("spatial_dimension must be in 1:3; got $(spatial_dimension)."))
    active_pairs =
        transition_screen.use_active_pair_list ? transition_screen.active_pairs_nmajor : nothing
    occ = transition_screen.occupation_differences
    delta = transition_screen.delta
    nE = size(delta, 1)
    size(target, 1) == nE ||
        throw(DimensionMismatch("target frequency axis != delta frequency axis"))
    (
        1 <= band_start &&
        band_start <= band_end &&
        band_end <= size(occ, 1) &&
        band_end <= size(occ, 2) &&
        band_end <= size(delta, 2) &&
        band_end <= size(delta, 3) &&
        band_end <= size(response_kernel, 1) &&
        band_end <= size(response_kernel, 2)
    ) || throw(BoundsError(occ, (band_start, band_end)))
    pair_count = 0
    if active_pairs !== nothing
        Base.require_one_based_indexing(active_pairs)
        pair_count = transition_screen.active_pairs_nmajor_length
        0 <= pair_count <= length(active_pairs) || throw(BoundsError(active_pairs, pair_count))
        for pair_index in 1:pair_count
            n, m = active_pairs[pair_index]
            (band_start <= n <= band_end && band_start <= m <= band_end) ||
                throw(BoundsError((band_start:band_end, band_start:band_end), (n, m)))
        end
    end
    for (a, s, b, c) in component_tuples
        (
            1 <= a <= spatial_dimension &&
            1 <= s <= 3 &&
            1 <= b <= spatial_dimension &&
            1 <= c <= spatial_dimension
        ) || throw(BoundsError(target, (1, a, s, b, c)))
        checkbounds(target, 1:nE, a, s, b, c)
        checkbounds(response_kernel, 1, 1, a, s, b, c)
    end
    for idx in eachindex(component_vectors, component_tuples)
        component = component_vectors[idx]
        a, s, b, c = component_tuples[idx]
        compute_injection_spin_current_kernel!(
            response_kernel,
            data,
            band_start,
            band_end,
            spatial_dimension,
            active_pair_mask = transition_screen.active_pair_mask,
            active_pairs_nmajor = active_pairs,
            active_pair_count = active_pairs === nothing ? -1 :
                                transition_screen.active_pairs_nmajor_length,
            tensor_indices = component,
        )
        if active_pairs !== nothing
            @inbounds for pair_index in 1:pair_count
                n, m = active_pairs[pair_index]
                occ_nm = occ[n, m]
                kval = response_kernel[n, m, a, s, b, c]
                for energy_index in 1:nE
                    weight = occ_nm * delta[energy_index, n, m]
                    weight == 0.0 && continue
                    target[energy_index, a, s, b, c] += (prefactor * weight) * kval
                end
            end
        else
            @inbounds for n in band_start:band_end, m in band_start:band_end
                occ_nm = occ[n, m]
                kval = response_kernel[n, m, a, s, b, c]
                for energy_index in 1:nE
                    weight = occ_nm * delta[energy_index, n, m]
                    weight == 0.0 && continue
                    target[energy_index, a, s, b, c] += (prefactor * weight) * kval
                end
            end
        end
    end
    return target
end

# Accumulate selected raw shift-spin-current tensor components without splats or duplicate vertex builds.
function _accumulate_selected_shift_spin_current!(
    target::AbstractArray{ComplexF64, 5},
    component_vectors::Vector{Vector{Int}},
    component_tuples::Vector{NTuple{4, Int}},
    ws,
    data,
    transition_screen,
    cfg,
    prefactor,
    band_start,
    band_end,
    spatial_dimension,
)
    Base.require_one_based_indexing(
        target,
        ws.response_kernel,
        transition_screen.occupation_differences,
        transition_screen.delta,
        data.energy_differences,
    )
    _validate_selected_component_representations(component_vectors, component_tuples)
    active_pairs =
        transition_screen.use_active_pair_list ? transition_screen.active_pairs_nmajor : nothing
    occ = transition_screen.occupation_differences
    delta = transition_screen.delta
    ediff = data.energy_differences
    eta = cfg.denominator_regularization
    kernel = ws.response_kernel
    nE = size(delta, 1)
    size(target, 1) == nE ||
        throw(DimensionMismatch("target frequency axis != delta frequency axis"))
    1 <= spatial_dimension <= 3 ||
        throw(ArgumentError("spatial_dimension must be in 1:3; got $(spatial_dimension)."))
    (
        1 <= band_start &&
        band_start <= band_end &&
        band_end <= size(occ, 1) &&
        band_end <= size(occ, 2) &&
        band_end <= size(ediff, 1) &&
        band_end <= size(ediff, 2) &&
        band_end <= size(delta, 2) &&
        band_end <= size(delta, 3) &&
        band_end <= size(kernel, 1) &&
        band_end <= size(kernel, 2)
    ) || throw(BoundsError(occ, (band_start, band_end)))
    pair_count = 0
    if active_pairs !== nothing
        Base.require_one_based_indexing(active_pairs)
        pair_count = transition_screen.active_pairs_nmajor_length
        0 <= pair_count <= length(active_pairs) || throw(BoundsError(active_pairs, pair_count))
        for pair_index in 1:pair_count
            n, m = active_pairs[pair_index]
            (band_start <= n <= band_end && band_start <= m <= band_end) ||
                throw(BoundsError((band_start:band_end, band_start:band_end), (n, m)))
        end
    end
    for (a, s, b, c) in component_tuples
        (
            1 <= a <= spatial_dimension &&
            1 <= s <= 3 &&
            1 <= b <= spatial_dimension &&
            1 <= c <= spatial_dimension
        ) || throw(BoundsError(target, (1, a, s, b, c)))
        checkbounds(target, 1:nE, a, s, b, c)
        checkbounds(kernel, 1, 1, a, s, b, c)
    end
    # Vertices depend on (a, s, {b, c}) and are symmetric under swapping optical axes (b, c).
    vertex_mask = UInt64(0)
    for idx in eachindex(component_vectors, component_tuples)
        component = component_vectors[idx]
        a, s, b, c = component_tuples[idx]
        lo, hi = b <= c ? (b, c) : (c, b)
        pair_slot = lo == 1 ? (hi - 1) : (lo == 2 ? (hi + 1) : 5)
        vbit = UInt64(1) << (((a - 1) * 3 + (s - 1)) * 6 + pair_slot)
        if (vertex_mask & vbit) == 0
            compute_shift_spin_current_vertices!(
                ws,
                eta,
                spatial_dimension,
                tensor_indices = component,
            )
            vertex_mask |= vbit
        end
        compute_shift_spin_current_kernel!(
            ws,
            band_start,
            band_end,
            spatial_dimension;
            active_pair_mask = transition_screen.active_pair_mask,
            active_pairs_nmajor = active_pairs,
            active_pair_count = active_pairs === nothing ? -1 :
                                transition_screen.active_pairs_nmajor_length,
            tensor_indices = component,
        )
        if active_pairs !== nothing
            @inbounds for pair_index in 1:pair_count
                n, m = active_pairs[pair_index]
                occ_nm = occ[n, m]
                ew = shift_spin_current_energy_weight(ediff[n, m], eta)
                kval = kernel[n, m, a, s, b, c]
                for energy_index in 1:nE
                    weight = occ_nm * delta[energy_index, n, m]
                    weight == 0.0 && continue
                    ew == 0.0 && continue
                    target[energy_index, a, s, b, c] += (prefactor * ew * weight) * kval
                end
            end
        else
            @inbounds for n in band_start:band_end, m in band_start:band_end
                occ_nm = occ[n, m]
                ew = shift_spin_current_energy_weight(ediff[n, m], eta)
                kval = kernel[n, m, a, s, b, c]
                for energy_index in 1:nE
                    weight = occ_nm * delta[energy_index, n, m]
                    weight == 0.0 && continue
                    ew == 0.0 && continue
                    target[energy_index, a, s, b, c] += (prefactor * ew * weight) * kval
                end
            end
        end
    end
    return target
end

# Evaluate active conventional charge/spin current tasks at one point and accumulate into their assigned deterministic lane buffers.
function _run_integral_conventional_current_family!(
    kpoint::Vector{Float64},
    transition_screen::TransitionScreenWorkspace,
    worker_id::Int,
    model::AbstractResponseModel,
    ws::ShiftCurrentConventionalWorkspace,
    injection_qg::Union{Nothing, Array{ComplexF64, 5}},
    spin_injection_qg,
    shift_spin_ws,
    sc_state,
    ic_state,
    isc_state,
    ssc_state,
    cfg::EffectiveTaskConfig,
    num_kpoints::Int,
    cell_volume::Float64,
    num_orbitals::Int,
    spatial_dimension::Int,
    counter::BundleFamilyCounter,
    ;
    kpoint_weight::Int = 1,
    scratch_worker_id::Int = worker_id,
)
    scratch = ws.scratch
    data = ws.data
    if !transition_screen.active
        Threads.atomic_add!(counter.skipped, 1)
        return false
    end

    compute_kpoint!(
        data,
        scratch,
        model,
        kpoint;
        denominator_regularization = cfg.denominator_regularization,
        spatial_dimension = spatial_dimension,
    )
    band_start = transition_screen.band_start
    band_end = transition_screen.band_end
    occupation_differences = transition_screen.occupation_differences
    delta = transition_screen.delta
    use_active_pair_list = transition_screen.use_active_pair_list
    active_pairs_nmajor = use_active_pair_list ? transition_screen.active_pairs_nmajor : nothing
    active_pairs_mmajor = use_active_pair_list ? transition_screen.active_pairs_mmajor : nothing
    derivative_required_pairs_nmajor =
        use_active_pair_list ? transition_screen.derivative_required_pairs_nmajor : nothing

    if sc_state !== nothing
        # Length-gauge formula prefactor with e_el=-|ELEMENTARY_CHARGE_C| and eV delta conversion.
        prefactor =
            kpoint_weight * REDUCED_PLANCK_CONSTANT_EV_S * pi * (-ELEMENTARY_CHARGE_C)^3 /
            (2.0 * REDUCED_PLANCK_CONSTANT_J_S^2 * num_kpoints * cell_volume)
        target = integral_accumulator_target(sc_state, worker_id, scratch_worker_id)
        component_tuples = integral_symmetry_component_tuples_3(sc_state)
        if component_tuples === nothing
            compute_conventional_shift_current_kernel!(
                ws.response_kernel,
                ws.generalized_position_derivative,
                data,
                band_start,
                band_end,
                num_orbitals,
                spatial_dimension,
                active_pair_mask = transition_screen.active_pair_mask,
                active_pairs_nmajor = active_pairs_nmajor,
                active_pair_count = active_pairs_nmajor === nothing ? -1 :
                                    transition_screen.active_pairs_nmajor_length,
                derivative_required_pairs_nmajor = derivative_required_pairs_nmajor,
                derivative_pair_count = derivative_required_pairs_nmajor === nothing ? -1 :
                                        transition_screen.derivative_required_pairs_nmajor_length,
                _generalized_derivative_scratch = ws.generalized_derivative_scratch,
            )
            accumulate_conventional_response!(
                target,
                ws.response_kernel,
                occupation_differences,
                delta,
                prefactor,
                band_start,
                band_end,
                spatial_dimension,
                active_pairs_mmajor = active_pairs_mmajor,
                active_pair_count = active_pairs_mmajor === nothing ? -1 :
                                    transition_screen.active_pairs_mmajor_length,
                frequency_weights = ws.frequency_weights,
                _frequency_contraction_scratch = ws.frequency_contraction_scratch,
            )
        else
            _accumulate_selected_conventional_shift_current!(
                target,
                component_tuples,
                ws,
                data,
                transition_screen,
                prefactor,
                band_start,
                band_end,
                num_orbitals,
                spatial_dimension,
            )
        end
    end

    if ic_state !== nothing
        # One ordered-field injection rate; the conjugate-order factor 2 and tau are external.
        prefactor =
            kpoint_weight * -pi * ELEMENTARY_CHARGE_C^3 /
            (REDUCED_PLANCK_CONSTANT_J_S^2 * num_kpoints * cell_volume)
        target = integral_accumulator_target(ic_state, worker_id, scratch_worker_id)
        components = integral_symmetry_component_vectors(ic_state)
        if components === nothing
            compute_injection_current_kernel!(
                injection_qg,
                data,
                band_start,
                band_end,
                spatial_dimension,
                active_pair_mask = transition_screen.active_pair_mask,
                active_pairs_nmajor = active_pairs_nmajor,
                active_pair_count = transition_screen.active_pairs_nmajor_length,
            )
            accumulate_injection_current_response!(
                target,
                injection_qg,
                occupation_differences,
                delta,
                prefactor,
                band_start,
                band_end,
                spatial_dimension,
                active_pairs_nmajor = active_pairs_nmajor,
                active_pair_count = transition_screen.active_pairs_nmajor_length,
                frequency_weight_scratch = ws.frequency_weights,
                _frequency_contraction_scratch = ws.frequency_contraction_scratch,
            )
        else
            _accumulate_selected_injection_current!(
                target,
                components,
                something(integral_symmetry_component_tuples_3(ic_state)),
                injection_qg,
                data,
                transition_screen,
                prefactor,
                band_start,
                band_end,
                spatial_dimension,
            )
        end
    end

    if isc_state !== nothing
        # Pauli-normalized ordered-field rate; conjugate ordering, tau, and hbar/2 are external.
        # After multiplication by -|e|, the identity channel has the same prefactor as IC.
        prefactor =
            kpoint_weight * pi * ELEMENTARY_CHARGE_C^2 /
            (REDUCED_PLANCK_CONSTANT_J_S^2 * num_kpoints * cell_volume)
        target = integral_accumulator_target(isc_state, worker_id, scratch_worker_id)
        components = integral_symmetry_component_vectors(isc_state)
        if components === nothing
            compute_injection_spin_current_kernel!(
                spin_injection_qg,
                data,
                band_start,
                band_end,
                spatial_dimension,
                active_pair_mask = transition_screen.active_pair_mask,
                active_pairs_nmajor = active_pairs_nmajor,
                active_pair_count = transition_screen.active_pairs_nmajor_length,
            )
            accumulate_injection_spin_current_response!(
                target,
                spin_injection_qg,
                occupation_differences,
                delta,
                prefactor,
                band_start,
                band_end,
                spatial_dimension,
                active_pairs_nmajor = active_pairs_nmajor,
                active_pair_count = transition_screen.active_pairs_nmajor_length,
                frequency_weight_scratch = ws.frequency_weights,
                _frequency_contraction_scratch = ws.spin_frequency_contraction_scratch,
            )
        else
            _accumulate_selected_injection_spin_current!(
                target,
                components,
                something(integral_symmetry_component_tuples_4(isc_state)),
                spin_injection_qg,
                data,
                transition_screen,
                prefactor,
                band_start,
                band_end,
                spatial_dimension,
            )
        end
    end

    if ssc_state !== nothing
        # Pauli-normalized (+omega,-omega) ordered-field response; hbar/2 is external.
        # For S=I, multiplying by -|e| gives the same (a,b,c) SC component only in the
        # nondegenerate resonant eta -> 0 limit.
        prefactor =
            kpoint_weight * 1.0im * REDUCED_PLANCK_CONSTANT_EV_S * pi * ELEMENTARY_CHARGE_C^2 /
            (2.0 * REDUCED_PLANCK_CONSTANT_J_S^2 * num_kpoints * cell_volume)
        target = integral_accumulator_target(ssc_state, worker_id, scratch_worker_id)
        components = integral_symmetry_component_vectors(ssc_state)
        if components === nothing
            compute_shift_spin_current_vertices!(
                shift_spin_ws,
                cfg.denominator_regularization,
                spatial_dimension,
            )
            compute_shift_spin_current_kernel!(
                shift_spin_ws,
                band_start,
                band_end,
                spatial_dimension;
                active_pair_mask = transition_screen.active_pair_mask,
                active_pairs_nmajor = active_pairs_nmajor,
                active_pair_count = transition_screen.active_pairs_nmajor_length,
            )
            accumulate_shift_spin_current_response!(
                target,
                shift_spin_ws.response_kernel,
                occupation_differences,
                delta,
                data.energy_differences,
                cfg.denominator_regularization,
                prefactor,
                band_start,
                band_end,
                spatial_dimension,
                active_pairs_nmajor = active_pairs_nmajor,
                active_pair_count = transition_screen.active_pairs_nmajor_length,
                frequency_weights = shift_spin_ws.frequency_weights,
                frequency_pair_weights = shift_spin_ws.frequency_pair_weights,
                _frequency_contraction_scratch = shift_spin_ws.frequency_contraction_scratch,
            )
        else
            _accumulate_selected_shift_spin_current!(
                target,
                components,
                something(integral_symmetry_component_tuples_4(ssc_state)),
                shift_spin_ws,
                data,
                transition_screen,
                cfg,
                prefactor,
                band_start,
                band_end,
                spatial_dimension,
            )
        end
    end

    Threads.atomic_add!(counter.active, 1)
    return true
end
