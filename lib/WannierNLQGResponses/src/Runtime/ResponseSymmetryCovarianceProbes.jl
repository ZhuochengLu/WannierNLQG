# Select deterministic mesh and off-mesh interior probe seeds for runtime covariance verification.
function _runtime_symmetry_probe_seeds(cfg::EffectiveTaskConfig, orbits, adaptive::Bool)
    mesh = _response_symmetry_mesh3(cfg.k_mesh)
    mesh_seeds = Vector{Float64}[]
    seen = Set{NTuple{3, Int}}()
    function push_seed!(dest, kvec)
        wrapped = Float64[mod(kvec[a], 1.0) for a in 1:3]
        key = ntuple(a -> round(Int, wrapped[a] * 1.0e9), 3)
        key in seen && return
        push!(seen, key)
        push!(dest, wrapped)
    end
    if !isempty(orbits.representatives)
        # Seed 1: highest-multiplicity interior representative (maximal directional coverage).
        max_idx = argmax(orbits.multiplicities)
        c1 = _response_symmetry_decode_index(orbits.representatives[max_idx], mesh)
        push_seed!(mesh_seeds, Float64[c1[1] / mesh[1], c1[2] / mesh[2], c1[3] / mesh[3]])
        # Seed 2: Gamma / lowest-multiplicity high-symmetry point (catches degeneracy breaking in 1 eval).
        min_idx = argmin(orbits.multiplicities)
        c2 = _response_symmetry_decode_index(orbits.representatives[min_idx], mesh)
        push_seed!(mesh_seeds, Float64[c2[1] / mesh[1], c2[2] / mesh[2], c2[3] / mesh[3]])
        # Seed 3: secondary distinct representative if available.
        if length(orbits.representatives) > 2
            mid_idx = cld(length(orbits.representatives), 2)
            c3 = _response_symmetry_decode_index(orbits.representatives[mid_idx], mesh)
            push_seed!(mesh_seeds, Float64[c3[1] / mesh[1], c3[2] / mesh[2], c3[3] / mesh[3]])
        end
    end
    offmesh_seeds = Vector{Float64}[]
    irr1 = Float64[mesh[1] > 1 ? 0.137 : 0.0, mesh[2] > 1 ? 0.271 : 0.0, mesh[3] > 1 ? 0.389 : 0.0]
    push_seed!(offmesh_seeds, irr1)
    if adaptive
        irr2 =
            Float64[mesh[1] > 1 ? 0.413 : 0.0, mesh[2] > 1 ? 0.197 : 0.0, mesh[3] > 1 ? 0.083 : 0.0]
        push_seed!(offmesh_seeds, irr2)
    end
    return (mesh_seeds = mesh_seeds, offmesh_seeds = offmesh_seeds)
end

# Return indices of a deterministic spanning operation subset for off-mesh interior probes.
function _runtime_symmetry_offmesh_op_indices(operations::Vector{ResponseSymmetryOperation})
    n = length(operations)
    n <= 16 && return collect(1:n)
    selected = Int[]
    push!(selected, 1)
    # Include inversion and first antiunitary operation if present, plus deterministic stride up to 16.
    inv_idx = findfirst(
        op -> !op.antiunitary && op.rotation_fractional == -Matrix{Int}(I, 3, 3),
        operations,
    )
    inv_idx !== nothing && push!(selected, inv_idx)
    anti_idx = findfirst(op -> op.antiunitary, operations)
    anti_idx !== nothing && push!(selected, anti_idx)
    pt_idx = findfirst(
        op -> op.antiunitary && op.rotation_fractional == -Matrix{Int}(I, 3, 3),
        operations,
    )
    pt_idx !== nothing && push!(selected, pt_idx)
    stride = max(1, fld(n, 12))
    for i in 1:stride:n
        push!(selected, i)
    end
    return sort!(unique!(selected))[1:min(16, length(selected))]
end

# Compare cached probe spectrum and multi-channel response integrands across all (seed, op, target) probes.
function _runtime_symmetry_compare_probes(
    eval_fn,
    probe_triples::Vector{Tuple{Vector{Float64}, Int, Vector{Float64}}},
    channel_actions::Vector{Vector{Matrix{Float64}}},
    floor_scale::Float64,
)
    cache = Dict{NTuple{3, Int}, Any}()
    function cached_eval(kvec::Vector{Float64})
        wrapped = Float64[mod(kvec[a], 1.0) for a in 1:3]
        key = ntuple(a -> round(Int, wrapped[a] * 1.0e9), 3)
        return get!(cache, key) do
            eval_fn(wrapped)
        end
    end
    nch = length(channel_actions)
    ch_max_abs = zeros(Float64, nch)
    ch_scale = zeros(Float64, nch)
    eig_max_abs = 0.0
    eig_scale = 0.0
    nonfinite_count = 0
    for (k_src, op_idx, k_dst) in probe_triples
        src = cached_eval(k_src)
        dst = cached_eval(k_dst)
        if !all(isfinite, src.energies) || !all(isfinite, dst.energies)
            nonfinite_count += 1
        else
            for i in eachindex(src.energies)
                es = src.energies[i]
                ed = dst.energies[i]
                eig_scale = max(eig_scale, abs(es), abs(ed))
                eig_max_abs = max(eig_max_abs, abs(ed - es))
            end
        end
        for c in 1:nch
            smat = src.channels[c]
            dmat = dst.channels[c]
            expected = channel_actions[c][op_idx] * smat
            for idx in eachindex(dmat)
                av = dmat[idx]
                ev = expected[idx]
                if !isfinite(av) || !isfinite(ev)
                    nonfinite_count += 1
                    continue
                end
                ch_scale[c] = max(ch_scale[c], abs(av), abs(ev))
                ch_max_abs[c] = max(ch_max_abs[c], abs(av - ev))
            end
        end
    end
    overall_scale = maximum(ch_scale; init = 0.0)
    max_eig_rel = eig_max_abs / max(eig_scale, 1.0)
    max_int_rel = 0.0
    for c in 1:nch
        denom = max(ch_scale[c], floor_scale, 1.0e-11 * overall_scale)
        max_int_rel = max(max_int_rel, ch_max_abs[c] / denom)
    end
    return (
        nonfinite_count = nonfinite_count,
        max_residual = max(max_eig_rel, max_int_rel),
        max_eig_rel = max_eig_rel,
        max_int_rel = max_int_rel,
        evaluated_kpoints = length(cache),
    )
end

# Verify actual runtime spectrum and response-integrand covariance on the loaded TightBindingModel for expanded responses.
function _verify_runtime_response_covariance(
    cfg::EffectiveTaskConfig,
    specs::Vector{NormalizedTaskSpec},
    loaded,
    active_operations::Vector{ResponseSymmetryOperation},
    orbits,
    effective_tol::Float64,
    lattice_tol::Float64,
)
    if loaded === nothing || !(loaded.model isa TightBindingModel)
        return (
            pass = false,
            max_residual = nothing,
            reason = "runtime TightBindingModel unavailable for expanded symmetry covariance verification",
            evaluated_kpoints = 0,
        )
    end
    model = loaded.model
    nops = length(active_operations)
    # Verify fractional/Cartesian rotation consistency against the actual loaded model lattice.
    lt = transpose(model.lattice)
    lt_inv = inv(lt)
    rec_rots = Vector{Matrix{Int}}(undef, nops)
    for (op_idx, op) in enumerate(active_operations)
        expected_cart = lt * Float64.(op.rotation_fractional) * lt_inv
        lat_res = maximum(abs, expected_cart - op.rotation_cartesian)
        if !isfinite(lat_res) || lat_res > lattice_tol
            return (
                pass = false,
                max_residual = lat_res,
                reason = "operation $(op_idx) Cartesian rotation disagrees with loaded model lattice (residual=$(lat_res) > $(lattice_tol))",
                evaluated_kpoints = 0,
            )
        end
        rec_rot = round.(Int, inv(op.rotation_fractional)')
        op.rotation_fractional' * rec_rot == Matrix{Int}(I, 3, 3) || return (
            pass = false,
            max_residual = nothing,
            reason = "operation $(op_idx) fractional rotation has no exact integer reciprocal inverse",
            evaluated_kpoints = 0,
        )
        op.antiunitary && (rec_rot .*= -1)
        rec_rots[op_idx] = rec_rot
    end
    nops <= 1 && return (pass = true, max_residual = 0.0, reason = "", evaluated_kpoints = 0)
    adaptive = cfg.integration_algorithm isa HAdaptiveCubature
    seeds = _runtime_symmetry_probe_seeds(cfg, orbits, adaptive)
    offmesh_ops = _runtime_symmetry_offmesh_op_indices(active_operations)
    probe_triples = Tuple{Vector{Float64}, Int, Vector{Float64}}[]
    for ks in seeds.mesh_seeds, op_idx in 1:nops
        push!(probe_triples, (ks, op_idx, Float64.(rec_rots[op_idx] * ks)))
    end
    for ks in seeds.offmesh_seeds, op_idx in offmesh_ops
        push!(probe_triples, (ks, op_idx, Float64.(rec_rots[op_idx] * ks)))
    end

    worst_residual = 0.0
    total_evals = 0
    for spec in specs
        q = spec.quantity
        q in _LEGACY_PHOTOGALVANIC_SYMMETRY_QUANTITIES && continue
        try
            res =
                if q in (
                    :linear_optical_response,
                    :linear_transport,
                    :intrinsic_ahc,
                    :orbital_magnetization,
                )
                    intrinsic = q == :intrinsic_ahc
                    orbital = q == :orbital_magnetization
                    optical = q == :linear_optical_response
                    projector = spec.method == :projector
                    plan = bundle_matrix_element_plan([spec], cfg)
                    ws = MatrixElementWorkspace(model, plan)
                    prepare_real_space!(ws, model)
                    band_mask =
                        intrinsic || orbital ?
                        _spectral_response_band_mask(cfg, model.num_orbitals) : nothing
                    completion = finite_model_orbital_completion(model.num_orbitals)
                    family = Val(q)
                    energies_axis = optical ? cfg.photon_energies : cfg.fermi_energies
                    nE = length(energies_axis)
                    actions_q = [
                        response_symmetry_action_matrix(
                            q,
                            3,
                            op.rotation_cartesian,
                            op.antiunitary;
                            component_part = :real,
                        ) for op in active_operations
                    ]
                    nterms = intrinsic ? 1 : orbital ? 3 : 4
                    channel_actions = [actions_q for _ in 1:nterms]
                    val_scale =
                        (!intrinsic && !orbital) ?
                        inv(abs(integration_cell_measure(cfg, model)) * 1.0e-30) : 1.0
                    floor_scale = intrinsic ? 1.0e-3 : orbital ? 1.0e-4 : 1.0e-3
                    eval_fn = function (kpt::Vector{Float64})
                        data = intrinsic ? nothing : compute_kpoint!(ws, model, kpt)
                        geometry = if intrinsic
                            MatrixElements.prepare_intrinsic_hall_geometry!(ws, model, kpt)
                        else
                            spectral_response_geometry(
                                data;
                                gap_tolerance = orbital ? 0.0 : cfg.spectral_gap_tolerance,
                            )
                        end
                        eigs = sort(copy(geometry.energies))
                        val = if intrinsic
                            berry = intrinsic_hall_fermi_sea(
                                geometry,
                                cfg.fermi_energies;
                                method = projector ? :Projector : :Matrix,
                                temperature = cfg.temperature,
                                band_mask,
                            )
                            reshape(berry, nE, 3, 3, 1)
                        elseif orbital
                            evaluate_spectral_response(
                                geometry,
                                completion,
                                cfg,
                                family,
                                projector;
                                band_mask,
                            )
                        else
                            evaluate_spectral_response(geometry, completion, cfg, family, projector)
                        end
                        ch_list = Matrix{ComplexF64}[]
                        ncomp = orbital ? 3 : 9
                        for t in 1:nterms
                            mat = Matrix{ComplexF64}(undef, ncomp, nE)
                            if orbital
                                for e in 1:nE, a in 1:3
                                    mat[a, e] = val[e, a, 1, t]
                                end
                            else
                                idx = 0
                                for a in 1:3, b in 1:3
                                    idx += 1
                                    for e in 1:nE
                                        mat[idx, e] = val[e, a, b, t] * val_scale
                                    end
                                end
                            end
                            push!(ch_list, mat)
                        end
                        return (energies = eigs, channels = ch_list)
                    end
                    _runtime_symmetry_compare_probes(
                        eval_fn,
                        probe_triples,
                        channel_actions,
                        floor_scale,
                    )
                elseif q == :second_harmonic_generation
                    plan = bundle_matrix_element_plan([spec], cfg)
                    ws = MatrixElementWorkspace(model, plan)
                    prepare_real_space!(ws, model)
                    nW = length(cfg.photon_energies)
                    buf = zeros(ComplexF64, nW, length(SECOND_HARMONIC_COMPONENTS), 7, 4)
                    full_tuples = response_component_tuples(:second_harmonic_generation, 3)
                    full_idx = Dict(comp => idx for (idx, comp) in enumerate(full_tuples))
                    act_i = [
                        response_symmetry_action_matrix(
                            q,
                            3,
                            op.rotation_cartesian,
                            op.antiunitary;
                            component_part = :i_type,
                        ) for op in active_operations
                    ]
                    act_c = [
                        response_symmetry_action_matrix(
                            q,
                            3,
                            op.rotation_cartesian,
                            op.antiunitary;
                            component_part = :c_type,
                        ) for op in active_operations
                    ]
                    channel_actions = Vector{Matrix{Float64}}[]
                    for term in 1:7
                        push!(channel_actions, act_i, act_c, act_i, act_c)
                    end
                    eval_fn = function (kpt::Vector{Float64})
                        data = compute_kpoint!(ws, model, kpt)
                        eigs = sort(copy(data.spectrum.energies))
                        fill!(buf, 0.0 + 0.0im)
                        second_harmonic_response!(
                            buf,
                            data,
                            cfg.photon_energies,
                            SECOND_HARMONIC_COMPONENTS;
                            fermi_energy = cfg.fermi_energy,
                            temperature = cfg.temperature,
                            broadening = cfg.broadening,
                            low_frequency_broadening = cfg.shg_low_frequency_broadening,
                            gaussian = cfg.broadening_type == "Gaussian",
                            intermediate_regularization = cfg.shg_intermediate_regularization,
                            eta_correction = cfg.shg_eta_correction,
                            degeneracy_threshold = cfg.degeneracy_threshold,
                            split_time_reversal = true,
                        )
                        ch_list = Matrix{ComplexF64}[]
                        for term in 1:7, slot in 1:4
                            mat = zeros(ComplexF64, 27, nW)
                            for (c_idx, (a, b, c)) in enumerate(SECOND_HARMONIC_COMPONENTS)
                                i1 = full_idx[(a, b, c)]
                                i2 = full_idx[(a, c, b)]
                                for w in 1:nW
                                    v = buf[w, c_idx, term, slot]
                                    mat[i1, w] = v
                                    mat[i2, w] = v
                                end
                            end
                            push!(ch_list, mat)
                        end
                        return (energies = eigs, channels = ch_list)
                    end
                    _runtime_symmetry_compare_probes(
                        eval_fn,
                        probe_triples,
                        channel_actions,
                        1.0e-4,
                    )
                elseif q == :third_harmonic_generation
                    plan = bundle_matrix_element_plan([spec], cfg)
                    ws = MatrixElementWorkspace(model, plan)
                    prepare_real_space!(ws, model)
                    thg_ws = ThirdHarmonicWorkspace(model.num_orbitals)
                    options = something(cfg.third_order)
                    nW = length(cfg.photon_energies)
                    buf = zeros(ComplexF64, nW, length(THIRD_HARMONIC_COMPONENTS), 4, 2, 2)
                    full_tuples = response_component_tuples(:third_harmonic_generation, 3)
                    full_idx = Dict(comp => idx for (idx, comp) in enumerate(full_tuples))
                    act_u = [
                        response_symmetry_action_matrix(
                            q,
                            3,
                            op.rotation_cartesian,
                            false;
                            component_part = :real,
                        ) for op in active_operations
                    ]
                    form_slots =
                        options.formulation == :unregrouped ? (1,) :
                        options.formulation == :regrouped ? (2,) : (1, 2)
                    channel_actions = [act_u for _ in 1:(length(form_slots) * 2 * 4)]
                    eval_fn = function (kpt::Vector{Float64})
                        data = compute_kpoint!(ws, model, kpt)
                        eigs = sort(copy(data.spectrum.energies))
                        fill!(buf, 0.0 + 0.0im)
                        third_harmonic_response!(
                            buf,
                            thg_ws,
                            data,
                            cfg.photon_energies,
                            THIRD_HARMONIC_COMPONENTS;
                            fermi_energy = cfg.fermi_energy,
                            temperature = cfg.temperature,
                            policy = options.frequency_policy,
                            eta_correction = options.eta_correction,
                            exact_occupations = options.exact_occupations,
                            formulation = options.formulation,
                        )
                        ch_list = Matrix{ComplexF64}[]
                        for fm in form_slots, obs in 1:2, term in 1:4
                            mat = zeros(ComplexF64, 81, nW)
                            for (c_idx, (phi, c, b, a)) in enumerate(THIRD_HARMONIC_COMPONENTS)
                                for w in 1:nW
                                    v = buf[w, c_idx, term, obs, fm]
                                    for (x, y, z) in (
                                        (c, b, a),
                                        (c, a, b),
                                        (b, c, a),
                                        (b, a, c),
                                        (a, c, b),
                                        (a, b, c),
                                    )
                                        mat[full_idx[(phi, x, y, z)], w] = v
                                    end
                                end
                            end
                            push!(ch_list, mat)
                        end
                        return (energies = eigs, channels = ch_list)
                    end
                    _runtime_symmetry_compare_probes(
                        eval_fn,
                        probe_triples,
                        channel_actions,
                        1.0e-4,
                    )
                elseif q == :jerk_current
                    plan = bundle_matrix_element_plan([spec], cfg)
                    ws = MatrixElementWorkspace(model, plan)
                    prepare_real_space!(ws, model)
                    jc_ws = JerkCurrentGeometry(model.num_orbitals)
                    occ = zeros(Float64, model.num_orbitals)
                    sel = make_external_band_window_workspace(
                        model.num_orbitals;
                        band_selection = cfg.band_selection,
                    )
                    options = something(cfg.third_order)
                    nW = length(cfg.photon_energies)
                    buf = zeros(ComplexF64, nW, length(JERK_CURRENT_COMPONENTS))
                    full_tuples = response_component_tuples(:jerk_current, 3)
                    full_idx = Dict(comp => idx for (idx, comp) in enumerate(full_tuples))
                    act_re = [
                        response_symmetry_action_matrix(
                            q,
                            3,
                            op.rotation_cartesian,
                            op.antiunitary;
                            component_part = :real,
                        ) for op in active_operations
                    ]
                    act_im = [
                        response_symmetry_action_matrix(
                            q,
                            3,
                            op.rotation_cartesian,
                            op.antiunitary;
                            component_part = :imaginary,
                        ) for op in active_operations
                    ]
                    channel_actions = [act_re, act_im]
                    eval_fn = function (kpt::Vector{Float64})
                        data = compute_kpoint!(ws, model, kpt)
                        eigs = sort(copy(data.spectrum.energies))
                        _prepare_transition_selection_window!(
                            sel,
                            cfg,
                            data.spectrum,
                            model.num_orbitals;
                            degeneracy_threshold = 0.0,
                            require_complete_groups = false,
                        )
                        fill!(buf, 0.0 + 0.0im)
                        jerk_current_response!(
                            buf,
                            jc_ws,
                            occ,
                            data,
                            cfg.photon_energies,
                            JERK_CURRENT_COMPONENTS;
                            fermi_energy = cfg.fermi_energy,
                            temperature = cfg.temperature,
                            broadening = cfg.broadening,
                            gaussian = cfg.broadening_type == "Gaussian",
                            regularization = cfg.denominator_regularization,
                            transition_window_factor = cfg.transition_window_factor,
                            band_window_size = cfg.band_window_size,
                            projection = :ordered,
                            external_selection = sel,
                            band_window = (sel.band_start, sel.band_end),
                        )
                        m_re = zeros(Float64, 81, nW)
                        m_im = zeros(Float64, 81, nW)
                        for (c_idx, comp) in enumerate(JERK_CURRENT_COMPONENTS)
                            fi = full_idx[comp]
                            for w in 1:nW
                                m_re[fi, w] = real(buf[w, c_idx])
                                m_im[fi, w] = imag(buf[w, c_idx])
                            end
                        end
                        return (energies = eigs, channels = Matrix{Float64}[m_re, m_im])
                    end
                    _runtime_symmetry_compare_probes(
                        eval_fn,
                        probe_triples,
                        channel_actions,
                        1.0e-4,
                    )
                elseif q in BERRY_MULTIPOLE_QUANTITIES
                    settings = something(cfg.berry_multipole)
                    Nrank = q == :berry_curvature_dipole_conductivity ? 3 : 4
                    full_comps = response_component_tuples(q, 3)
                    full_tp = Responses.BerryMultipoleTensorPlan(full_comps)
                    plan = bundle_matrix_element_plan(
                        [spec],
                        cfg;
                        berry_multipole_tensor_plan_override = full_tp,
                    )
                    batch = KPointBatchWorkspace(model, plan, KPointOffset[KPointOffset()])
                    ws = batch.matrix_elements
                    prepare_real_space!(ws, model)
                    offsets =
                        cfg.derivative_backend == :finite_difference ?
                        finite_difference_step_matrix(model, cfg.finite_difference_step) :
                        zeros(3, 3)
                    gws = Responses.make_berry_multipole_geometry(
                        ws,
                        batch,
                        full_tp,
                        settings.local_derivative_order;
                        surface = settings.parameters.integral_form == :fermi_surface,
                        derivative_backend = cfg.derivative_backend,
                        finite_difference_vectors = offsets,
                        gap_tolerance = cfg.degeneracy_threshold,
                    )
                    mom_qty =
                        q == :berry_curvature_dipole_conductivity ? :berry_curvature_dipole :
                        :berry_curvature_quadrupole
                    full_m_tuples = response_component_tuples(mom_qty, 3)
                    full_m_idx = Dict(comp => idx for (idx, comp) in enumerate(full_m_tuples))
                    nE = length(cfg.fermi_energies)
                    mbuf = zeros(Float64, nE, length(full_tp.moment_components))
                    act_m = [
                        response_symmetry_action_matrix(
                            mom_qty,
                            3,
                            op.rotation_cartesian,
                            op.antiunitary;
                            component_part = :real,
                        ) for op in active_operations
                    ]
                    eval_fn = function (kpt::Vector{Float64})
                        Responses.prepare_berry_multipole_geometry!(
                            gws,
                            model,
                            kpt;
                            denominator_regularization = cfg.denominator_regularization,
                            gap_tolerance = cfg.degeneracy_threshold,
                            finite_difference_step = cfg.finite_difference_step,
                        )
                        eigs = sort(copy(ws.data.spectrum.energies))
                        Responses.berry_multipole_moments!(
                            mbuf,
                            gws,
                            cfg.fermi_energies,
                            settings.parameters,
                        )
                        mat = zeros(Float64, length(full_m_tuples), nE)
                        for (ec_idx, comp) in enumerate(full_tp.moment_components), e in 1:nE
                            val = mbuf[e, ec_idx]
                            if Nrank == 3
                                a, b, c = comp
                                mat[full_m_idx[(a, b, c)], e] = val
                                mat[full_m_idx[(b, a, c)], e] = -val
                            else
                                a, b, c, d = comp
                                mat[full_m_idx[(a, b, c, d)], e] = val
                                mat[full_m_idx[(b, a, c, d)], e] = -val
                                if c != d
                                    mat[full_m_idx[(a, b, d, c)], e] = val
                                    mat[full_m_idx[(b, a, d, c)], e] = -val
                                end
                            end
                        end
                        return (energies = eigs, channels = Matrix{Float64}[mat])
                    end
                    _runtime_symmetry_compare_probes(eval_fn, probe_triples, [act_m], 1.0e-7)
                elseif q in (:photon_drag_shift_current, :photon_drag_injection_current)
                    plan = bundle_matrix_element_plan([spec], cfg)
                    sdim = Int(cfg.spatial_dimension)
                    act_re = [
                        response_symmetry_action_matrix(
                            q,
                            sdim,
                            op.rotation_cartesian,
                            op.antiunitary;
                            component_part = :real,
                        ) for op in active_operations
                    ]
                    act_im = [
                        response_symmetry_action_matrix(
                            q,
                            sdim,
                            op.rotation_cartesian,
                            op.antiunitary;
                            component_part = :imaginary,
                        ) for op in active_operations
                    ]
                    q_groups = if cfg.photon_momentum_path !== nothing
                        [
                            (g.photon_momentum, cfg.photon_energies[g.row_indices]) for
                            g in cfg.photon_momentum_path.groups
                        ]
                    else
                        [(cfg.photon_momentum, cfg.photon_energies)]
                    end
                    cell_vol = integration_cell_measure(cfg, model)
                    wc_c = extract_wannier_centers(model)
                    wc_d = zeros(Float64, 3, model.num_orbitals)
                    for n in 1:model.num_orbitals
                        wc_d[:, n] .= real_space_cartesian_to_fractional(wc_c[:, n], model.lattice)
                    end
                    p_c = cfg.finite_difference_step * Matrix{Float64}(I, 3, 3)
                    fd_d = zeros(Float64, 3, 3)
                    for i in 1:3
                        fd_d[:, i] .= reciprocal_cartesian_to_fractional(p_c[:, i], model.lattice)
                    end
                    comp_tuples = response_component_tuples(q, sdim)
                    ncomp = length(comp_tuples)
                    offsets_pd = [
                        KPointOffset((0, 0, 0), 0),
                        KPointOffset((0, 0, 0), -1),
                        KPointOffset((0, 0, 0), 1),
                    ]
                    for a in 1:sdim
                        svec = ntuple(j -> j == a ? 1 : 0, 3)
                        mvec = ntuple(j -> j == a ? -1 : 0, 3)
                        push!(
                            offsets_pd,
                            KPointOffset(svec, -1),
                            KPointOffset(mvec, -1),
                            KPointOffset(svec, 1),
                            KPointOffset(mvec, 1),
                        )
                    end
                    batch = KPointBatchWorkspace(model, plan, offsets_pd)
                    ws = batch.matrix_elements
                    prepare_real_space!(ws, model)
                    val_data = matrix_data!(batch, KPointOffset((0, 0, 0), -1))
                    cond_data = matrix_data!(batch, KPointOffset((0, 0, 0), 1))
                    cal_band_geo =
                        _effective_window_band_count(cfg.band_window_size, model.num_orbitals)
                    eval_fn = function (kpt::Vector{Float64})
                        compute_spectrum!(ws, model, kpt)
                        eigs = sort(copy(ws.data.spectrum.energies))
                        ch_re = Matrix{Float64}[]
                        ch_im = Matrix{Float64}[]
                        for (qv_cart, q_omegas) in q_groups
                            q_frac = reciprocal_cartesian_to_fractional(
                                collect(Float64, qv_cart),
                                model.lattice,
                            )
                            nW = length(q_omegas)
                            scr = make_photon_drag_transition_screen_workspace(
                                model.num_orbitals,
                                model.num_r_vectors,
                                nW;
                                matrix_elements = ws,
                                valence_data = val_data,
                                conduction_data = cond_data,
                            )
                            q_cfg =
                                cfg.photon_momentum_path === nothing ? cfg :
                                EffectiveTaskConfig(;
                                    merge(
                                        _configuration_fields(cfg),
                                        (
                                            photon_momentum = collect(Float64, qv_cart),
                                            photon_energies = collect(Float64, q_omegas),
                                            photon_momentum_path = nothing,
                                        ),
                                    )...,
                                )
                            _prepare_photon_drag_transition_screen!(
                                scr,
                                kpt,
                                q_frac,
                                q_cfg,
                                model,
                                model.num_orbitals,
                            )
                            out_arr = zeros(ComplexF64, nW, sdim, sdim, sdim)
                            probe_state = (
                                worker_data = [out_arr],
                                tensor_symmetry_plan = nothing,
                                spec = spec,
                            )
                            probe_counter = BundleFamilyCounter("runtime_cov_probe")
                            if q == :photon_drag_shift_current
                                gws = make_geometric_loop_response_workspace(
                                    model.num_orbitals,
                                    model.num_r_vectors,
                                    sdim,
                                    nW;
                                    matrix_elements = ws,
                                    matrix_batch = batch,
                                    valence_central_common = val_data,
                                    conduction_central_common = cond_data,
                                )
                                _run_integral_geometric_loop_shift_current_family!(
                                    kpt,
                                    1,
                                    model,
                                    gws,
                                    q_frac,
                                    fd_d,
                                    wc_d,
                                    probe_state,
                                    Int[],
                                    q_cfg,
                                    1,
                                    cell_vol,
                                    model.num_orbitals,
                                    sdim,
                                    cal_band_geo,
                                    probe_counter;
                                    photon_drag_transition_screen = scr,
                                )
                            else
                                pws = make_photon_drag_injection_current_conventional_workspace(
                                    model.num_orbitals,
                                    model.num_r_vectors,
                                    sdim,
                                    nW;
                                    photon_energies = q_omegas,
                                    denominator_regularization = cfg.denominator_regularization,
                                    matrix_elements = ws,
                                    valence_data = val_data,
                                    conduction_data = cond_data,
                                )
                                _run_integral_photon_drag_injection_current_family!(
                                    kpt,
                                    scr,
                                    1,
                                    model,
                                    pws,
                                    q_frac,
                                    wc_d,
                                    probe_state,
                                    Int[],
                                    q_cfg,
                                    1,
                                    cell_vol,
                                    model.num_orbitals,
                                    sdim,
                                    probe_counter,
                                )
                            end
                            m_re = zeros(Float64, ncomp, nW)
                            m_im = zeros(Float64, ncomp, nW)
                            for (c_idx, (a, b, c)) in enumerate(comp_tuples), w in 1:nW
                                v = out_arr[w, a, b, c]
                                m_re[c_idx, w] = real(v)
                                m_im[c_idx, w] = imag(v)
                            end
                            push!(ch_re, m_re)
                            push!(ch_im, m_im)
                        end
                        return (energies = eigs, channels = vcat(ch_re, ch_im))
                    end
                    ch_actions = vcat([act_re for _ in q_groups], [act_im for _ in q_groups])
                    _runtime_symmetry_compare_probes(eval_fn, probe_triples, ch_actions, 1.0e-6)
                elseif q in SPIN_HALL_QUANTITIES
                    sdim = Int(cfg.spatial_dimension)
                    settings = something(cfg.spin_hall)
                    finite_model = settings.input_semantics == :defined_finite_model
                    spin_source =
                        finite_model ?
                        (
                            loaded.spin !== nothing ? loaded.spin :
                            loaded.spin_velocity isa SpinVelocityRealSpaceData ?
                            loaded.spin_velocity.spin : loaded.spin_velocity
                        ) : nothing
                    spin_vel_source = finite_model ? nothing : loaded.spin_velocity
                    plan = bundle_matrix_element_plan([spec], cfg)
                    ws = MatrixElementWorkspace(
                        model,
                        plan,
                        MatrixElementSources(; spin = spin_source, spin_velocity = spin_vel_source),
                    )
                    prepare_real_space!(ws, model)
                    energy_axis, evaluate_shc!, occupation = _spin_hall_scan(quantity_id(q), cfg)
                    nE = length(energy_axis)
                    full_comps = response_component_tuples(q, sdim)
                    ncomp = length(full_comps)
                    shc_ws = Responses.SpinHall.make_spin_hall_worker_workspace(
                        model.num_orbitals,
                        sdim,
                        nE;
                        finite_model,
                    )
                    buf = zeros(ComplexF64, nE, ncomp, 2)
                    act_i = [
                        response_symmetry_action_matrix(
                            q,
                            sdim,
                            op.rotation_cartesian,
                            op.antiunitary;
                            component_part = :i_type,
                        ) for op in active_operations
                    ]
                    act_c = [
                        response_symmetry_action_matrix(
                            q,
                            sdim,
                            op.rotation_cartesian,
                            op.antiunitary;
                            component_part = :c_type,
                        ) for op in active_operations
                    ]
                    vel_axes = collect(1:sdim)
                    sv_pairs = Tuple{Int, Int}[(a, s) for a in 1:sdim for s in 1:3]
                    # Normalize out the constant SI prefactor (~2.4e-24) to O(1) atomic-area scale.
                    inv_pref = inv(Responses.SpinHall.SPIN_HALL_KPOINT_PREFACTOR_SI)
                    eval_fn = function (kpt::Vector{Float64})
                        data = compute_kpoint!(ws, model, kpt)
                        eigs = sort(copy(data.spectrum.energies))
                        evaluate_shc!(
                            buf,
                            shc_ws,
                            data,
                            full_comps,
                            energy_axis;
                            occupation...,
                            temperature = cfg.temperature,
                            broadening_ev = settings.broadening_ev,
                            gap_tolerance = cfg.spectral_gap_tolerance,
                            finite_model,
                            split_time_reversal = true,
                            velocity_axes = vel_axes,
                            spin_velocity_pairs = sv_pairs,
                        )
                        mat_i = Matrix{ComplexF64}(undef, ncomp, nE)
                        mat_c = Matrix{ComplexF64}(undef, ncomp, nE)
                        for e in 1:nE, c_idx in 1:ncomp
                            mat_i[c_idx, e] = buf[e, c_idx, 1] * inv_pref
                            mat_c[c_idx, e] = buf[e, c_idx, 2] * inv_pref
                        end
                        return (energies = eigs, channels = Matrix{ComplexF64}[mat_i, mat_c])
                    end
                    _runtime_symmetry_compare_probes(eval_fn, probe_triples, [act_i, act_c], 1.0e-6)
                else
                    return (
                        pass = false,
                        max_residual = nothing,
                        reason = "unsupported expanded symmetry quantity $(q) for runtime covariance verification",
                        evaluated_kpoints = total_evals,
                    )
                end
            total_evals += res.evaluated_kpoints
            if res.nonfinite_count > 0
                return (
                    pass = false,
                    max_residual = Inf,
                    reason = "runtime covariance probe for $(q) produced $(res.nonfinite_count) nonfinite entries",
                    evaluated_kpoints = total_evals,
                )
            end
            worst_residual = max(worst_residual, res.max_residual)
            if res.max_residual > effective_tol
                return (
                    pass = false,
                    max_residual = worst_residual,
                    reason = "runtime integrand/spectrum covariance residual $(res.max_residual) for $(q) exceeds effective tolerance $(effective_tol) (eig=$(res.max_eig_rel), integrand=$(res.max_int_rel))",
                    evaluated_kpoints = total_evals,
                )
            end
        catch exc
            if _is_scientific_probe_rejection_error(exc)
                return (
                    pass = false,
                    max_residual = nothing,
                    reason = "runtime covariance verification for $(q) hit scientific singularity/degeneracy: $(sprint(showerror, exc))",
                    evaluated_kpoints = total_evals,
                )
            end
            rethrow()
        end
    end
    return (
        pass = true,
        max_residual = worst_residual,
        reason = "",
        evaluated_kpoints = total_evals,
    )
end

# Validate one artifact against a task bundle and build its runtime plan.
function _build_response_symmetry_execution_plan(
    cfg::EffectiveTaskConfig,
    ctx::RunContext,
    specs::Vector{NormalizedTaskSpec},
    artifact_file::String;
    loaded = nothing,
)
    if cfg.native_model_input isa NonorthogonalLocalizedInput ||
       (loaded !== nothing && loaded.model isa NonorthogonalLocalizedModel)
        error(
            "response_symmetry_file is unsupported for nonorthogonal localized models; run on the full mesh.",
        )
    end
    cfg.native_model_input === nothing ||
        return build_native_response_symmetry_plan(cfg, ctx, specs, artifact_file; loaded)
    artifact = read_response_symmetry_artifact(artifact_file)
    policy = _response_symmetry_policy(cfg.response_symmetry_policy)
    kmesh_mode = _response_symmetry_kmesh_mode(cfg.response_symmetry_kmesh_mode)
    calculation = only(unique(spec.calculation for spec in specs))
    finite_region = cfg.integration_bounds !== nothing
    adaptive = cfg.integration_algorithm isa HAdaptiveCubature
    explanation_only = calculation == :kslice || kmesh_mode == :full || finite_region
    quantities = unique(spec.quantity for spec in specs)
    if !explanation_only &&
       any(q -> q in (:intrinsic_ahc, :orbital_magnetization), quantities) &&
       cfg.band_selection != -1
        throw(
            ArgumentError(
                "Response symmetry IBZ reduction for intrinsic_ahc/orbital_magnetization requires band_selection=-1 (all bands) or kmesh_mode=\"full\".",
            ),
        )
    end
    # Format1's explicit external checksum remains at its adapter boundary until
    # that format migrates. Ordinary context identity is a local source lifetime.
    artifact.model_sha256 == checksum_file(ctx.model_file) || error(
        "response symmetry artifact model SHA-256 does not match its declared runtime source.",
    )
    # `strict` continues to enforce structural parsing, model identity, and explicit
    # contract consistency. Recorded publication flags remain structured provenance.
    warning_messages = _response_artifact_warning_messages(artifact)
    append!(warning_messages, _validate_response_artifact_declared_checks(artifact))
    point_group_warnings = _validate_response_point_group(
        artifact.operations;
        cartesian_tolerance = artifact.cartesian_rotation_policy == "group_invariant_metric" ?
                              1.0e-12 : 1.0e-8,
        fail_on_cartesian_residual = artifact.cartesian_rotation_policy == "group_invariant_metric",
    )
    append!(warning_messages, point_group_warnings)
    effective = _response_symmetry_effective_operations(cfg, specs, artifact.operations)
    active_operations = effective.operations
    if length(active_operations) != length(artifact.operations)
        sub_warnings = _validate_response_point_group(
            active_operations;
            cartesian_tolerance = artifact.cartesian_rotation_policy == "group_invariant_metric" ? 1.0e-12 : 1.0e-8,
            fail_on_cartesian_residual = artifact.cartesian_rotation_policy ==
                                         "group_invariant_metric",
        )
        append!(point_group_warnings, sub_warnings)
        append!(warning_messages, sub_warnings)
    end
    group_report = try
        response_symmetry_group_report(artifact.payload; strict = false)
    catch exception
        message = "response symmetry group classification is unresolved: $(sprint(showerror, exception))"
        @warn message
        push!(warning_messages, message)
        Dict{String, Any}(
            "status" => "UNRESOLVED",
            "warnings" => [message],
            "group_classification" => Dict("status" => "UNRESOLVED"),
            "active_constraint_group" => Dict("status" => "UNRESOLVED"),
            "generators" => Dict("status" => "UNRESOLVED"),
            "classification_source" => Dict("status" => "NOT_RECORDED"),
        )
    end
    append!(warning_messages, String.(get(group_report, "warnings", String[])))
    group_report["effective_constraint_subgroup"] = Dict{String, Any}(
        "kind" => effective.constraint_kind,
        "operation_count" => length(active_operations),
        "full_operation_count" => length(artifact.operations),
        "q_vectors_inv_ang" => effective.q_vectors,
    )
    if :third_harmonic_generation in quantities
        group_report["third_harmonic_full_magnetic_classification"] =
            _third_harmonic_full_magnetic_annotation(3, artifact.operations)
    end
    has_expanded_quantity = any(q -> !(q in _LEGACY_PHOTOGALVANIC_SYMMETRY_QUANTITIES), quantities)
    effective_cov_status = artifact.qualification_status
    effective_cov_residual = artifact.covariance_max_relative_residual
    effective_cov_tol =
        has_expanded_quantity ?
        min(artifact.covariance_tolerance, EXPANDED_SYMMETRY_MAX_COVARIANCE_TOLERANCE) :
        artifact.covariance_tolerance

    if has_expanded_quantity
        admission_reasons = String[]
        whole_domain_certified = false
        if !explanation_only &&
           :orbital_magnetization in quantities &&
           (
               (loaded !== nothing && loaded.orbital !== nothing) ||
               cfg.orbital_input_semantics != :defined_finite_model
           )
            push!(
                admission_reasons,
                "orbital_magnetization with external material_completion operators lacks independent F/B/C covariance qualification for the active magnetic group",
            )
        end
        if !explanation_only
            append!(
                admission_reasons,
                _runtime_symmetry_declared_failures(
                    artifact,
                    point_group_warnings,
                    effective_cov_tol,
                ),
            )
        end
        lat_tol = artifact.cartesian_rotation_policy == "group_invariant_metric" ? 1.0e-10 : 1.0e-7
        # Enforce whole-domain coverage evidence before allowing expanded numerical symmetry reduction:
        # only Path A (runtime-verified real-space Wannier representation D_g over all R blocks and
        # derivative orders) or a trivial single-operation identity group is accepted; artifacts lacking
        # symmetry.wannier_representation fail closed regardless of declared sealed/PASS metadata.
        if !explanation_only && isempty(admission_reasons)
            sym_obj = get(artifact.payload, "symmetry", nothing)
            has_rep_payload =
                sym_obj isa AbstractDict &&
                get(sym_obj, "wannier_representation", nothing) !== nothing
            if length(active_operations) <= 1 && !has_rep_payload
                whole_domain_certified = true
            else
                rs_check = _verify_real_space_representation_whole_domain(
                    artifact,
                    loaded,
                    cfg,
                    ctx,
                    specs,
                    active_operations,
                    effective_cov_tol,
                    lat_tol,
                )
                if rs_check.present
                    group_report["real_space_representation_verification"] = rs_check.summary
                    if rs_check.max_residual !== nothing
                        effective_cov_residual =
                            effective_cov_residual === nothing ? rs_check.max_residual :
                            max(effective_cov_residual, rs_check.max_residual)
                    end
                    if rs_check.pass
                        whole_domain_certified = true
                    else
                        push!(admission_reasons, rs_check.reason)
                    end
                else
                    push!(
                        admission_reasons,
                        "external Format-1 artifact lacks symmetry.wannier_representation for runtime real-space whole-domain verification",
                    )
                end
            end
        end
        # Overlay runtime response-integrand covariance probes to catch degeneracy/gauge-mixing failures.
        if !explanation_only && isempty(admission_reasons)
            trial_orbits =
                adaptive ?
                (
                    representatives = collect(1:prod(cfg.k_mesh)),
                    multiplicities = ones(Int, prod(cfg.k_mesh)),
                    full_kpoint_count = prod(cfg.k_mesh),
                ) : response_symmetry_kmesh_orbits(cfg.k_mesh, active_operations)
            rt_check = _verify_runtime_response_covariance(
                cfg,
                specs,
                loaded,
                active_operations,
                trial_orbits,
                effective_cov_tol,
                lat_tol,
            )
            if rt_check.max_residual !== nothing
                effective_cov_residual =
                    effective_cov_residual === nothing ? rt_check.max_residual :
                    max(effective_cov_residual, rt_check.max_residual)
            end
            group_report["runtime_covariance_verification"] = Dict{String, Any}(
                "status" => rt_check.pass ? "PASS" : "FAIL",
                "measured_max_residual" => rt_check.max_residual,
                "effective_tolerance" => effective_cov_tol,
                "evaluated_kpoints" => rt_check.evaluated_kpoints,
            )
            if !rt_check.pass
                push!(admission_reasons, rt_check.reason)
            end
        end
        # Enforce the effective covariance cap on the final merged residual.
        if !explanation_only && isempty(admission_reasons)
            if effective_cov_residual === nothing ||
               !isfinite(effective_cov_residual) ||
               effective_cov_residual > effective_cov_tol
                push!(
                    admission_reasons,
                    "merged covariance residual $(effective_cov_residual) exceeds effective tolerance $(effective_cov_tol)",
                )
            end
        end
        group_report["whole_domain_coverage_certified"] =
            whole_domain_certified && isempty(admission_reasons) && !explanation_only
        if isempty(admission_reasons) &&
           !explanation_only &&
           whole_domain_certified &&
           effective_cov_status == "NOT_RUN"
            effective_cov_status = "RUNTIME_VERIFIED"
        end
        if !isempty(admission_reasons)
            effective_cov_status = "FAIL"
            joined = join(admission_reasons, "; ")
            if !explanation_only && policy == :strict
                error(
                    "RESPONSE_SYMMETRY_COVARIANCE_REJECTED: $(joined); use a covariance-qualified model or policy=\"diagnostic\".",
                )
            elseif !explanation_only && policy == :diagnostic
                fallback_msg = "response symmetry covariance is unqualified under diagnostic policy ($(joined)); falling back to full k-mesh without IBZ/tensor reduction"
                @warn fallback_msg
                push!(warning_messages, fallback_msg)
                explanation_only = true
            end
        end
    else
        # Preserve legacy 4-quantity photogalvanic qualification handling.
        if artifact.qualification_status != "PASS"
            message =
                "response symmetry integrand covariance status is " *
                "$(artifact.qualification_status)"
            @warn "$(message); retaining the computed result"
            push!(warning_messages, "$(message); retaining the computed result")
        end
        if artifact.covariance_max_relative_residual !== nothing &&
           artifact.covariance_max_relative_residual > artifact.covariance_tolerance
            message =
                "response symmetry integrand covariance residual " *
                "$(artifact.covariance_max_relative_residual) exceeds tolerance " *
                "$(artifact.covariance_tolerance)"
            @warn "$(message); retaining the computed result"
            push!(warning_messages, "$(message); retaining the computed result")
        end
    end

    orbits = if explanation_only || adaptive
        count = prod(cfg.k_mesh)
        (
            representatives = collect(1:count),
            multiplicities = ones(Int, count),
            full_kpoint_count = count,
        )
    else
        response_symmetry_kmesh_orbits(cfg.k_mesh, active_operations)
    end
    tensor_plans = ResponseTensorSymmetryPlan[
        _response_tensor_symmetry_plan(
            quantity,
            _response_symmetry_tensor_spatial_dimension(quantity, cfg.spatial_dimension),
            active_operations;
            numerical_reduction = !explanation_only,
        ) for quantity in quantities
    ]
    for tensor_plan in tensor_plans
        if tensor_plan.projector_idempotence_residual > 1.0e-10
            push!(
                warning_messages,
                "quantity=$(tensor_plan.quantity) projector idempotence residual " *
                "$(tensor_plan.projector_idempotence_residual) exceeds 1.0e-10",
            )
        end
    end
    unique!(warning_messages)
    status = :COMPUTATION_READY
    return ResponseSymmetryExecutionPlan(
        artifact.source_path,
        artifact.artifact_sha256,
        artifact.schema,
        artifact.sealed,
        artifact.production_eligible,
        artifact.model_sha256,
        artifact.structure_sha256,
        policy,
        kmesh_mode,
        explanation_only,
        status,
        effective_cov_status,
        effective_cov_residual,
        effective_cov_tol,
        warning_messages,
        active_operations,
        orbits.representatives,
        orbits.multiplicities,
        orbits.full_kpoint_count,
        tensor_plans,
        group_report,
    )
end

"""
Root-read and broadcast an immutable symmetry plan when symmetry is enabled.
"""
function prepare_response_symmetry_execution_plan(
    cfg::EffectiveTaskConfig,
    ctx::RunContext,
    specs::Vector{NormalizedTaskSpec},
    comm = bundle_mpi_comm_world();
    loaded = nothing,
)
    kmesh_mode = _response_symmetry_kmesh_mode(cfg.response_symmetry_kmesh_mode)
    if kmesh_mode == :full && !cfg.response_symmetry_report_enabled
        cfg.response_symmetry_file === nothing || error(
            "response_symmetry_kmesh_mode=\"full\" with " *
            "response_symmetry_report_enabled=false cannot load response_symmetry_file.",
        )
        return nothing
    end
    kmesh_mode == :full &&
        cfg.response_symmetry_file === nothing &&
        error(
            "response_symmetry_kmesh_mode=\"full\" with " *
            "response_symmetry_report_enabled=true requires response_symmetry_file.",
        )
    cfg.response_symmetry_file === nothing && return nothing
    configured = strip(something(cfg.response_symmetry_file))
    isempty(configured) && error("response_symmetry_file must be nothing or a non-empty path.")
    case_root = resolve_case_root(cfg.case_root)
    artifact_file =
        isabspath(configured) ? normpath(configured) : normpath(joinpath(case_root, configured))
    plan = bundle_mpi_root_call(
        () -> Base.invokelatest(
            _build_response_symmetry_execution_plan,
            cfg,
            ctx,
            specs,
            artifact_file;
            loaded,
        );
        comm,
        preserve_serial_exception = true,
    )
    calculated_components = if any(spec -> spec.calculation == :kslice, specs)
        Dict(spec.quantity => cfg.tensor_indices for spec in specs)
    else
        Dict{Symbol, Any}()
    end
    bundle_mpi_root_call(; comm, preserve_serial_exception = true) do
        Base.invokelatest(
            _write_response_symmetry_summary,
            plan,
            ctx.run_dir;
            calculated_components,
        )
        nothing
    end
    return plan
end
