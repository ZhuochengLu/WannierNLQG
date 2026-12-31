"""Retain ordinary input eligibility; material convergence remains separate evidence."""
function third_order_response_qualification(base)
    return ResponseQualificationResult(
        base.execution_eligible,
        base.qualification_status,
        base.production_eligible,
        base.quality_review_recommended,
        base.reasons,
        base.verified_contracts,
        vcat(base.unverified_contracts, ["third_order.material_convergence"]),
        base.conflicting_contracts,
        base.input_qualification,
    )
end

"""SI conversion from raw eV/Angstrom kernels and the shared model/domain measure.

Periodic BZ and slice values retain the original three-dimensional reference-cell
normalization. A selected Cartesian region retains its original domain fraction.
Response-layer sheet and effective-thickness conversions are not applied.
"""
function third_order_si_factors(model, jerk, cfg = nothing)
    charge=1.602176634e-19
    hbar=1.054571817e-34
    epsilon0=8.8541878128e-12
    volume=abs(det(model.lattice))
    measure_factor=1e-10/(cfg===nothing ? volume : abs(integration_cell_measure(cfg, model)))
    return jerk ? (2pi*charge^4/hbar^3*measure_factor,) :
           (charge^2/hbar*measure_factor, charge/epsilon0*measure_factor)
end

# Reconstruct third-harmonic (unitary subgroup H) or jerk-current (full magnetic group M) tensors and zero forbidden slots exactly.
function _reconstruct_third_order_symmetry_result!(
    result::Array{ComplexF64, 5},
    raw_result::Array{ComplexF64, 5},
    components,
    eval_components,
    tensor_plan::ResponseTensorSymmetryPlan,
    jerk::Bool,
    projection::Symbol,
)
    Base.require_one_based_indexing(result, raw_result)
    fill!(result, 0.0 + 0.0im)
    if !jerk
        full_tuples = response_component_tuples(:third_harmonic_generation, 3)
        full_idx = Dict(comp => idx for (idx, comp) in enumerate(full_tuples))
        forb = _response_symmetry_forbidden_mask(tensor_plan.projector)
        v81 = zeros(ComplexF64, 81)
        p81 = zeros(ComplexF64, 81)
        for form in axes(raw_result, 5),
            obs in axes(raw_result, 4),
            term in axes(raw_result, 3),
            f in axes(raw_result, 1)

            fill!(v81, 0.0 + 0.0im)
            for (ec_idx, (phi, c, b, a)) in enumerate(eval_components)
                val = raw_result[f, ec_idx, term, obs, form]
                for (x, y, z) in ((c, b, a), (c, a, b), (b, c, a), (b, a, c), (a, c, b), (a, b, c))
                    v81[full_idx[(phi, x, y, z)]] = val
                end
            end
            _project_response_vector!(p81, v81, tensor_plan.basis, forb)
            for (c_idx, comp) in enumerate(components)
                fi = full_idx[comp]
                result[f, c_idx, term, obs, form] = forb[fi] ? 0.0 + 0.0im : p81[fi]
            end
        end
        return result
    end
    full_tuples = response_component_tuples(:jerk_current, 3)
    full_idx = Dict(comp => idx for (idx, comp) in enumerate(full_tuples))
    ri_proj = _response_real_imaginary_projectors(tensor_plan)
    re_forb = _response_symmetry_forbidden_mask(ri_proj.real_projector)
    im_forb = _response_symmetry_forbidden_mask(ri_proj.imaginary_projector)
    v_re = zeros(Float64, 81)
    v_im = zeros(Float64, 81)
    p_re = zeros(Float64, 81)
    p_im = zeros(Float64, 81)
    for f in axes(raw_result, 1)
        fill!(v_re, 0.0)
        fill!(v_im, 0.0)
        for (ec_idx, comp) in enumerate(eval_components)
            fi = full_idx[comp]
            val = raw_result[f, ec_idx, 1, 1, 1]
            v_re[fi] = real(val)
            v_im[fi] = imag(val)
        end
        _project_response_vector!(p_re, v_re, ri_proj.real_basis, re_forb)
        _project_response_vector!(p_im, v_im, ri_proj.imaginary_basis, im_forb)
        for (c_idx, comp) in enumerate(components)
            fi = full_idx[comp]
            rv = projection == :antisymmetric || re_forb[fi] ? 0.0 : p_re[fi]
            iv = projection == :symmetric || im_forb[fi] ? 0.0 : p_im[fi]
            result[f, c_idx, 1, 1, 1] = complex(rv, iv)
        end
    end
    return result
end

"""
Prepare third-order using the existing shared sampling scheduler, Fourier planner and MPI lanes.

The same response kernel serves BZ integration and planar densities. Lane ownership
is independent of thread/rank counts. The retained input model defines spin counting;
one electron per explicit model state is used, including spinor models.
"""
function prepare_third_order(
    cfg,
    ctx,
    specs;
    prepare_only = false,
    block_local_order = false,
    progress_owner = true,
    shared_sources = nothing,
    mixed_memory_limit_bytes = mixed_fourier_memory_limit(),
    evaluation_policy::Symbol = :canonical_lanes,
)
    evaluation_policy in (:canonical_lanes, :whole_blocks) ||
        throw(ArgumentError("THG_EVALUATION_POLICY"))
    spec = only(specs)
    slice = spec.calculation == :kslice
    adaptive=cfg.integration_algorithm isa HAdaptiveCubature
    adaptive_result=Ref{Any}(nothing)
    loaded = shared_sources === nothing ? load_runtime_model_and_sources(ctx, cfg) : shared_sources
    cleanup_workspaces = MatrixElementWorkspace[]
    cleaned = Ref(false)
    function cleanup!()
        cleaned[] && return nothing
        cleaned[] = true
        release_mixed_worker_buffers!(cleanup_workspaces; timing = true)
        shared_sources === nothing && release_runtime_storage!(loaded)
        return nothing
    end
    try
        model = loaded.model
        comm = bundle_mpi_comm_world()
        rank = bundle_mpi_comm_rank(comm)
        ranks = bundle_mpi_comm_size(comm)
        workers = Threads.nthreads()
        response_symmetry_plan =
            prepare_response_symmetry_execution_plan(cfg, ctx, specs, comm; loaded)
        calculated_response_components =
            slice ? Dict{Symbol, Any}(spec.quantity => cfg.tensor_indices) : Dict{Symbol, Any}()
        response_symmetry_plan === nothing || progress_response_symmetry!(
            response_symmetry_metadata(
                response_symmetry_plan;
                calculated_components = calculated_response_components,
            ),
        )
        qualification = third_order_response_qualification(
            assess_response_qualification(loaded.manifest, ctx, cfg, specs; response_symmetry_plan),
        )
        progress_response_qualification!(qualification)
        options = something(cfg.third_order)
        jerk = spec.quantity == :jerk_current
        numerical_sym_plan =
            response_symmetry_plan === nothing || response_symmetry_plan.explanation_only || slice ?
            nothing : response_symmetry_plan
        sym_tensor_plan =
            numerical_sym_plan === nothing ? nothing :
            response_tensor_symmetry_plan(numerical_sym_plan, spec.quantity)
        sym_ibz = numerical_sym_plan !== nothing && !adaptive
        components =
            slice ? [Tuple(Int.(cfg.tensor_indices))] :
            isempty(options.components) ?
            (jerk ? JERK_CURRENT_COMPONENTS : THIRD_HARMONIC_COMPONENTS) :
            collect(options.components)
        eval_components = if sym_tensor_plan !== nothing
            if !jerk
                full_idx = Dict(
                    comp => idx for (idx, comp) in
                    enumerate(response_component_tuples(:third_harmonic_generation, 3))
                )
                allowed_set = Set(sym_tensor_plan.raw_component_indices)
                [comp for comp in THIRD_HARMONIC_COMPONENTS if full_idx[comp] in allowed_set]
            else
                full_tuples = response_component_tuples(:jerk_current, 3)
                ri_proj = _response_real_imaginary_projectors(sym_tensor_plan)
                re_forb = _response_symmetry_forbidden_mask(ri_proj.real_projector)
                im_forb = _response_symmetry_forbidden_mask(ri_proj.imaginary_projector)
                if options.projection == :symmetric
                    [full_tuples[i] for i in eachindex(full_tuples) if !re_forb[i]]
                elseif options.projection == :antisymmetric
                    [full_tuples[i] for i in eachindex(full_tuples) if !im_forb[i]]
                else
                    [full_tuples[i] for i in eachindex(full_tuples) if !re_forb[i] || !im_forb[i]]
                end
            end
        else
            components
        end
        sym_all_forbidden = sym_tensor_plan !== nothing && isempty(eval_components)
        plan = bundle_matrix_element_plan(specs, cfg)
        workspaces = [MatrixElementWorkspace(model, plan) for _ in 1:workers]
        append!(cleanup_workspaces, workspaces)
        count = model.num_orbitals
        response_workspaces =
            jerk ? [JerkCurrentGeometry(count) for _ in 1:workers] :
            [ThirdHarmonicWorkspace(count) for _ in 1:workers]
        occupations = [zeros(count) for _ in 1:workers]
        selection_windows =
            jerk ?
            [
                make_external_band_window_workspace(count; band_selection = cfg.band_selection) for
                _ in 1:workers
            ] : ExternalBandWindowWorkspace[]
        for workspace in workspaces
            fourier_timing_enabled() && enable_fourier_timing!(workspace)
            prepare_real_space!(workspace, model)
        end
        grid = _driver_sampling_grid(cfg, model, slice)
        points = length(grid)
        eval_points = sym_ibz ? length(numerical_sym_plan.representatives) : points
        builder = _driver_mixed_grid_builder(cfg, model, slice)
        fourier = if sym_ibz
            build_fourier_execution_plan(
                cfg,
                specs,
                model,
                first(workspaces),
                ranks,
                workers,
                builder;
                rank_memory_limit_bytes = mixed_memory_limit_bytes,
                evaluation_kpoint_indices = numerical_sym_plan.representatives,
            )
        else
            build_fourier_execution_plan(
                cfg,
                specs,
                model,
                first(workspaces),
                ranks,
                workers,
                builder;
                rank_memory_limit_bytes = mixed_memory_limit_bytes,
            )
        end
        point_shape = (
            length(cfg.photon_energies),
            length(eval_components),
            jerk ? 1 : 4,
            jerk ? 1 : 2,
            jerk ? 1 : 2,
        )
        point_width = foldl(Base.checked_mul, point_shape; init = 1)
        ibz_route_plan = _prepare_ibz_block_route(
            ComplexF64,
            fourier,
            first(workspaces),
            model,
            sym_ibz ? numerical_sym_plan.representatives : Int[],
            point_width,
            rank,
            ranks,
            comm;
            eligible = block_local_order &&
                       sym_ibz &&
                       !sym_all_forbidden &&
                       !slice &&
                       !adaptive &&
                       workers == 1 &&
                       _driver_is_single_central_offset(cfg, fourier),
            max_route_bytes = div(3 * fourier.memory_limit_bytes, 4),
        )
        ibz_route = ibz_route_plan.route
        ibz_mixed_blocks = ibz_route !== nothing
        route_plan = _prepare_whole_block_route(
            ComplexF64,
            fourier,
            first(workspaces),
            model,
            points,
            point_width,
            rank,
            ranks,
            comm;
            eligible = evaluation_policy === :whole_blocks &&
                       !sym_ibz &&
                       !slice &&
                       !adaptive &&
                       ranks > 1 &&
                       workers == 1 &&
                       _driver_is_single_central_offset(cfg, fourier),
        )
        route = route_plan.route
        route_seconds = Ref(0.0)
        lanes = adaptive ? 1 : _deterministic_integral_lane_count(eval_points)
        local_lanes = _local_deterministic_integral_lanes(lanes, rank, ranks)
        slice_block_order =
            slice && block_local_order && _driver_is_single_central_offset(cfg, fourier)
        lane_batches = _prepare_lane_block_batches(
            ComplexF64,
            fourier,
            first(workspaces),
            model,
            points,
            lanes,
            local_lanes,
            point_shape,
            workers;
            enabled = block_local_order &&
                      !sym_ibz &&
                      !slice &&
                      !adaptive &&
                      route === nothing &&
                      _driver_is_single_central_offset(cfg, fourier),
        )
        use_lane_blocks = route === nothing && !slice && !sym_ibz && lane_batches.use_lane_blocks
        pending = [
            Array{ComplexF64}(
                undef,
                use_lane_blocks ? lane_batches.pending_shape : (0, 0, 0, 0, 0, 0),
            ) for _ in 1:workers
        ]
        pending_count = zeros(Int, workers)
        pending_lane = zeros(Int, workers)
        pending_filled_cap =
            (use_lane_blocks && !isempty(lane_batches.batch_targets)) ?
            maximum(length, lane_batches.batch_targets) : 0
        pending_filled = [falses(pending_filled_cap) for _ in 1:workers]
        provider_limit =
            route !== nothing ? route_plan.provider_limit :
            ibz_route !== nothing ? ibz_route_plan.provider_limit :
            fourier.memory_limit_bytes - (use_lane_blocks ? lane_batches.pending_bytes : 0)
        completed_block_reuse = _mixed_completed_block_reuse_eligible(;
            cfg,
            fourier,
            whole_block_order = route !== nothing ||
                                use_lane_blocks ||
                                slice_block_order ||
                                ibz_mixed_blocks,
            has_revisit = use_lane_blocks && lane_batches.has_revisit,
        )
        if fourier.grid !== nothing
            prepare_mixed_worker_buffers!(
                workspaces,
                model,
                fourier.grid;
                memory_limit_bytes = provider_limit,
                completed_block_reuse,
            )
        end
        rows = slice ? points : length(cfg.photon_energies)
        buffers = [
            zeros(
                ComplexF64,
                rows,
                length(eval_components),
                jerk ? 1 : 4,
                jerk ? 1 : 2,
                jerk ? 1 : 2,
            ) for _ in 1:(slice ? 1 : lanes)
        ]
        scratch = [
            zeros(
                ComplexF64,
                length(cfg.photon_energies),
                length(eval_components),
                jerk ? 1 : 4,
                jerk ? 1 : 2,
                jerk ? 1 : 2,
            ) for _ in 1:workers
        ]
        kpoints = [zeros(3) for _ in 1:workers]
        coordinates = zeros(rows, slice ? 4 : 1)
        if slice
            point = zeros(3)
            for index in 1:points
                kslice_kpoint!(point, grid, index)
                coordinates[index, 1:3] .= point
                coordinates[index, 4] = only(cfg.photon_energies)
            end
        else
            coordinates[:, 1] .= cfg.photon_energies
        end
        factors = third_order_si_factors(model, jerk, cfg)
        diagnostic_buffers = [zeros(Int, 1) for _ in 1:workers]
        gap_diagnostic_buffers = [zeros(2) for _ in 1:workers]
        completed = Threads.Atomic{Int}(0)
        lock = ReentrantLock()
        started = time()
        progress_system_summary!(model)
        progress_task_start!(spec)
        progress_fourier_backend!(fourier_execution_summary(cfg, fourier, workspaces))
        function point_value!(worker, point)
            workspace = workspaces[worker]
            data = compute_kpoint!(workspace, model, point)
            values = scratch[worker]
            if jerk
                selection = selection_windows[worker]
                _prepare_transition_selection_window!(
                    selection,
                    cfg,
                    data.spectrum,
                    count;
                    degeneracy_threshold = 0.0,
                    require_complete_groups = false,
                )
                jerk_current_response!(
                    view(values,:,:,1,1,1),
                    response_workspaces[worker],
                    occupations[worker],
                    data,
                    cfg.photon_energies,
                    eval_components;
                    fermi_energy = cfg.fermi_energy,
                    temperature = cfg.temperature,
                    broadening = cfg.broadening,
                    gaussian = cfg.broadening_type=="Gaussian",
                    regularization = cfg.denominator_regularization,
                    transition_window_factor = cfg.transition_window_factor,
                    band_window_size = cfg.band_window_size,
                    projection = options.projection,
                    external_selection = selection,
                    band_window = (selection.band_start, selection.band_end),
                )
            else
                try
                    third_harmonic_response!(
                        values,
                        response_workspaces[worker],
                        data,
                        cfg.photon_energies,
                        eval_components;
                        fermi_energy = cfg.fermi_energy,
                        temperature = cfg.temperature,
                        policy = options.frequency_policy,
                        eta_correction = options.eta_correction,
                        exact_occupations = options.exact_occupations,
                        formulation = options.formulation,
                    )
                catch exception
                    if exception isa ArgumentError &&
                       occursin("THG_UNRESOLVED_DEGENERACY", sprint(showerror, exception))
                        throw(
                            ArgumentError(
                                "$(sprint(showerror,exception)); fractional k=$(Tuple(point))",
                            ),
                        )
                    end
                    rethrow()
                end
            end
            all(isfinite, values) ||
                error("Nonfinite third-order response at fractional k $(Tuple(point))")
            return values
        end
        function record_point_diagnostics!(worker, lane)
            geometry = jerk ? response_workspaces[worker] : response_workspaces[worker].geometry
            diagnostic_buffers[worker] .+= geometry.diagnostics
            gap_diagnostic_buffers[worker][1]=max(
                gap_diagnostic_buffers[worker][1],
                inv(geometry.gap_diagnostics[1]),
            )
            gap_diagnostic_buffers[worker][2]=max(
                gap_diagnostic_buffers[worker][2],
                geometry.gap_diagnostics[2],
            )
            return nothing
        end
        point_evaluators = [
            ResponsePointEvaluator(
                point_value!,
                worker,
                (
                    shape = size(scratch[worker]),
                    prefactor = :raw_third_order_density,
                    arbitrary_k = fourier.grid === nothing,
                ),
            ) for worker in 1:workers
        ]
        function consume_point!(worker, index, lane, values)
            record_point_diagnostics!(worker, lane)
            if route !== nothing
                response_route_record!(route, index, values)
            elseif ibz_route !== nothing
                weight = Float64(numerical_sym_plan.multiplicities[index])
                response_route_record_scaled!(ibz_route, index, weight, values)
            elseif use_lane_blocks
                _lane_block_record_and_flush!(
                    pending[worker],
                    pending_count,
                    pending_lane,
                    lane_batches.batch_targets,
                    lane_batches.point_slots,
                    buffers,
                    worker,
                    index,
                    lane,
                    values,
                    pending_filled,
                )
            elseif slice
                buffers[1][index, :, :, :, :] .= @view values[1, :, :, :, :]
            elseif sym_ibz
                weight = Float64(numerical_sym_plan.multiplicities[index])
                buffers[lane] .+= weight .* values
            else
                buffers[lane] .+= values
            end
            done = Threads.atomic_add!(completed, 1) + 1
            if done == 1 || done % max(1, eval_points ÷ 100) == 0
                bundle_debug_log(
                    lock,
                    "[kloop] third-order finished=$(done) eval_k_points=$(eval_points) full_grid_k_points=$(points) elapsed=$(time()-started)s",
                )
            end
            return nothing
        end
        locate_point! = if slice
            kslice_kpoint!
        elseif sym_ibz
            (point, g, eval_idx) ->
                integral_kpoint!(point, g, numerical_sym_plan.representatives[eval_idx])
        else
            integral_kpoint!
        end
        execute_point! = ResponseGridConsumer(
            point_evaluators,
            grid,
            kpoints,
            locate_point!,
            response_grid_request(workspaces, fourier.grid, grid, slice),
            consume_point!,
        )
        function execute_adaptive!(worker, index, lane)
            domain=response_integration_domain(cfg)
            if sym_all_forbidden
                measure_dom, _ = _integration_normalization(domain, :domain_average)
                adaptive_result[] = ResponseIntegralResult(
                    zeros(ComplexF64, size(scratch[worker])),
                    0.0,
                    0,
                    :symmetry_forbidden_analytic_zero,
                    true,
                    measure_dom,
                    :domain_average,
                    :maximum_absolute_complex_entry,
                    cfg.integration_algorithm.max_evaluations,
                )
                return nothing
            end
            function adaptive_units!(values)
                record_point_diagnostics!(worker, lane)
                for quantity in axes(values, 4)
                    values[:, :, :, quantity, :] .*= factors[quantity]
                end
                return values
            end
            evaluator = ResponseNodeEvaluator(
                point_evaluators[worker],
                domain,
                model;
                transform! = adaptive_units!,
            )
            adaptive_result[]=integrate_response_mpi(
                evaluator,
                domain,
                cfg.integration_algorithm;
                normalization = :domain_average,
            )
            return nothing
        end
        function finish!()
            all(iszero, pending_count) || error("THIRD_ORDER_PENDING_LANE_INCOMPLETE")
            if route !== nothing
                t0 = time_ns()
                response_route_finish!(route, buffers, points, lanes, comm)
                route_seconds[] = (time_ns() - t0) * 1e-9
            elseif ibz_route !== nothing
                t0 = time_ns()
                response_route_finish!(ibz_route, buffers, eval_points, lanes, comm)
                route_seconds[] = (time_ns() - t0) * 1e-9
            end
            raw_result = zeros(
                ComplexF64,
                rows,
                length(eval_components),
                jerk ? 1 : 4,
                jerk ? 1 : 2,
                jerk ? 1 : 2,
            )
            if !adaptive && !isempty(eval_components)
                for buffer in buffers
                    reduced = bundle_mpi_reduce_sum(buffer, 0, comm)
                    rank == 0 && (raw_result .+= reduced)
                end
            end
            local_diagnostics = zeros(Int, 1)
            for buffer in diagnostic_buffers
                local_diagnostics .+= buffer
            end
            diagnostics = bundle_mpi_reduce_sum(local_diagnostics, 0, comm)
            local_gap_diagnostics = zeros(2)
            for buffer in gap_diagnostic_buffers
                local_gap_diagnostics .= max.(local_gap_diagnostics, buffer)
            end
            gap_diagnostics = bundle_mpi_reduce_max(local_gap_diagnostics, 0, comm)
            selection_summary =
                jerk ? _external_band_selection_summary(selection_windows, cfg, 0, rank, comm) :
                NamedTuple()
            outputs = _driver_root_write_outputs(rank, ranks, comm) do
                if adaptive
                    raw_result .= adaptive_result[].value
                else
                    for quantity in axes(raw_result, 4)
                        raw_result[:, :, :, quantity, :] .*=
                            factors[quantity] / (slice ? 1 : points)
                    end
                end
                result = if sym_tensor_plan !== nothing
                    reconstructed = zeros(
                        ComplexF64,
                        rows,
                        length(components),
                        jerk ? 1 : 4,
                        jerk ? 1 : 2,
                        jerk ? 1 : 2,
                    )
                    _reconstruct_third_order_symmetry_result!(
                        reconstructed,
                        raw_result,
                        components,
                        eval_components,
                        sym_tensor_plan,
                        jerk,
                        options.projection,
                    )
                    reconstructed
                else
                    raw_result
                end
                response_diagnostics = (;
                    minimum_gap_ev = inv(gap_diagnostics[1]),
                    velocity_dipole_identity_max_abs = gap_diagnostics[2],
                    endpoint_protection_ev = 1e-12,
                    bare_rotation_protection_ev = 1e-7,
                    exact_gap_pairs = diagnostics[1],
                    regularization_ev = cfg.denominator_regularization,
                    prescription = "distribution_broadening",
                    occupation_derivative_mode = options.exact_occupations ? "fermi_dirac" :
                                                 "shg_gaussian",
                )
                if jerk
                    response_diagnostics = merge(
                        response_diagnostics,
                        (;
                            occupation_derivative_mode = "NOT_APPLICABLE",
                            occupation_policy = "core-fermi-dirac/1",
                            band_selection = selection_summary,
                            selection_grouping_rule = "existing numerical equality only; no response degeneracy threshold",
                        ),
                    )
                end
                written = write_third_order(
                    ctx.run_dir,
                    coordinates,
                    result,
                    components;
                    jerk,
                    projection = options.projection,
                    formulation = options.formulation,
                    response = options.response,
                    output = options.output,
                    digits = resolved_response_output_digits(cfg, 16),
                    slice,
                    domain_metadata = integration_domain_metadata(cfg),
                    effective_dimension = integration_output_dimension(cfg),
                    diagnostics = response_diagnostics,
                )
                if adaptive
                    push!(
                        written,
                        write_response_integration_diagnostics(
                            ctx.run_dir,
                            adaptive_result[],
                            cfg.integration_algorithm,
                            cfg,
                        ),
                    )
                end
                return written
            end
            progress_task_done!(spec, outputs)
            active_route = route !== nothing ? route : ibz_route
            return FusedBundleRunResult(
                outputs,
                [string(spec.quantity)],
                NamedTuple[],
                merge(
                    fourier_execution_summary(cfg, fourier, workspaces),
                    (
                        requested_evaluation_policy = String(evaluation_policy),
                        effective_evaluation_policy = sym_all_forbidden ?
                                                      "ibz_symmetry_forbidden_zero" :
                                                      ibz_mixed_blocks ?
                                                      "ibz_weighted_whole_blocks_canonical_replay" :
                                                      sym_ibz ? "ibz_canonical_lanes" :
                                                      route !== nothing ?
                                                      "whole_blocks_canonical_replay" :
                                                      use_lane_blocks ?
                                                      "bounded_batch_block_evaluation_canonical_lane_sum" :
                                                      slice_block_order ?
                                                      "whole_block_slice_evaluation" :
                                                      "canonical_lanes",
                        completed_block_reuse = completed_block_reuse,
                        route_reserved_bytes = active_route === nothing ? 0 :
                                               active_route.reserved_bytes,
                        route_send_bytes = active_route === nothing ? 0 :
                                           sizeof(active_route.sendvalues),
                        route_receive_bytes = active_route === nothing ? 0 :
                                              sizeof(active_route.recvvalues),
                        response_route_seconds = route_seconds[],
                    ),
                ),
                response_symmetry_plan === nothing ? NamedTuple() :
                response_symmetry_metadata(
                    response_symmetry_plan;
                    calculated_components = calculated_response_components,
                ),
                NamedTuple(),
                runtime_replica_summary(loaded.replica_summary),
                qualification,
                runtime_model_geometry(model),
            )
        end
        if adaptive
            units = [(1, 1, 1)]
            point_order = nothing
        elseif sym_all_forbidden
            units = NTuple{3, Int}[]
            point_order = nothing
        elseif ibz_mixed_blocks
            units = ibz_route.units
            point_order = ibz_route.point_order
        elseif sym_ibz
            units = NTuple{3, Int}[]
            for lane in local_lanes,
                eval_idx in _deterministic_integral_lane_range(eval_points, lanes, lane)

                push!(units, (numerical_sym_plan.representatives[eval_idx], eval_idx, lane))
            end
            point_order = nothing
        elseif route !== nothing
            units = NTuple{3, Int}[(index, index, 1) for index in route.local_indices]
            point_order = Dict{Int, Int}(unit[1] => ordinal for (ordinal, unit) in enumerate(units))
        elseif slice_block_order
            slice_sched = _whole_block_kslice_schedule(fourier.grid, rank, ranks)
            units = slice_sched.units
            point_order = slice_sched.point_order
        elseif use_lane_blocks
            units = lane_batches.units
            point_order = lane_batches.point_order
        else
            units = response_access_units(
                points,
                rank,
                ranks;
                grid = fourier.grid,
                policy = :canonical_lanes,
            )
            point_order = nothing
        end
        prepared = PreparedResponseTask(
            units,
            adaptive ? execute_adaptive! : execute_point!,
            finish!,
            cleanup!,
            point_order,
            nothing,
            nothing,
            point_evaluators,
        )
        prepare_only && return prepared
        try
            execute_prepared_tasks!([prepared])
            return finish!()
        finally
            cleanup!()
        end
    catch
        cleanup!()
        rethrow()
    end
end
