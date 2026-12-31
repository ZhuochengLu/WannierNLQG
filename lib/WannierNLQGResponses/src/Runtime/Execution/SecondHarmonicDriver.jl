# Reconstruct full 18-component SHG susceptibility and conductivity by separately projecting i-type (T-even) and c-type (T-odd) channels.
function _reconstruct_shg_symmetry_result!(
    result::Array{ComplexF64, 4},
    raw_result::Array{ComplexF64, 4},
    components,
    eval_components,
    tensor_plan::ResponseTensorSymmetryPlan,
)
    Base.require_one_based_indexing(result, raw_result)
    full_tuples = response_component_tuples(:second_harmonic_generation, 3)
    full_idx = Dict(comp => idx for (idx, comp) in enumerate(full_tuples))
    i_forb = _response_symmetry_forbidden_mask(tensor_plan.projector)
    c_forb = _response_symmetry_forbidden_mask(tensor_plan.imaginary_projector)
    both_forb = i_forb .& c_forb
    v_chi_i = zeros(ComplexF64, 27)
    v_chi_c = zeros(ComplexF64, 27)
    v_sig_i = zeros(ComplexF64, 27)
    v_sig_c = zeros(ComplexF64, 27)
    p_chi_i = zeros(ComplexF64, 27)
    p_chi_c = zeros(ComplexF64, 27)
    p_sig_i = zeros(ComplexF64, 27)
    p_sig_c = zeros(ComplexF64, 27)
    fill!(result, 0.0 + 0.0im)
    for term in 1:7, f in axes(raw_result, 1)
        fill!(v_chi_i, 0.0 + 0.0im)
        fill!(v_chi_c, 0.0 + 0.0im)
        fill!(v_sig_i, 0.0 + 0.0im)
        fill!(v_sig_c, 0.0 + 0.0im)
        for (ec_idx, (a, b, c)) in enumerate(eval_components)
            idx1 = full_idx[(a, b, c)]
            idx2 = full_idx[(a, c, b)]
            ci = raw_result[f, ec_idx, term, 1]
            cc = raw_result[f, ec_idx, term, 2]
            si = raw_result[f, ec_idx, term, 3]
            sc = raw_result[f, ec_idx, term, 4]
            v_chi_i[idx1] = ci
            v_chi_i[idx2] = ci
            v_chi_c[idx1] = cc
            v_chi_c[idx2] = cc
            v_sig_i[idx1] = si
            v_sig_i[idx2] = si
            v_sig_c[idx1] = sc
            v_sig_c[idx2] = sc
        end
        _project_response_vector!(p_chi_i, v_chi_i, tensor_plan.basis, i_forb)
        _project_response_vector!(p_chi_c, v_chi_c, tensor_plan.imaginary_basis, c_forb)
        _project_response_vector!(p_sig_i, v_sig_i, tensor_plan.basis, i_forb)
        _project_response_vector!(p_sig_c, v_sig_c, tensor_plan.imaginary_basis, c_forb)
        for (c_idx, comp) in enumerate(components)
            fi = full_idx[comp]
            if both_forb[fi]
                result[f, c_idx, term, 1] = 0.0 + 0.0im
                result[f, c_idx, term, 2] = 0.0 + 0.0im
            else
                result[f, c_idx, term, 1] = p_chi_i[fi] + p_chi_c[fi]
                result[f, c_idx, term, 2] = p_sig_i[fi] + p_sig_c[fi]
            end
        end
    end
    return result
end

"""
Prepare SHG using the existing shared sampling scheduler, Fourier planner and MPI lanes.

The same response kernel serves BZ integration and planar densities. Lane ownership
is independent of thread/rank counts. The retained input model defines spin counting;
one electron per explicit model state is used, including spinor models.
"""
function prepare_second_harmonic(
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
        throw(ArgumentError("SHG_EVALUATION_POLICY"))
    spec = only(specs)
    slice = spec.calculation == :kslice
    adaptive = cfg.integration_algorithm isa HAdaptiveCubature
    adaptive_result = Ref{Any}(nothing)
    adaptive && bundle_mpi_initialize()
    loaded = shared_sources === nothing ? load_runtime_model_and_sources(ctx, cfg) : shared_sources
    cleanup_workspaces = MatrixElementWorkspace[]
    cleaned = Ref(false)
    function cleanup!()
        cleaned[] && return nothing
        cleaned[] = true
        release_mixed_worker_buffers!(cleanup_workspaces)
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
        qualification =
            assess_response_qualification(loaded.manifest, ctx, cfg, specs; response_symmetry_plan)
        progress_response_qualification!(qualification)
        numerical_sym_plan =
            response_symmetry_plan === nothing || response_symmetry_plan.explanation_only || slice ?
            nothing : response_symmetry_plan
        sym_tensor_plan =
            numerical_sym_plan === nothing ? nothing :
            response_tensor_symmetry_plan(numerical_sym_plan, spec.quantity)
        sym_ibz = numerical_sym_plan !== nothing && !adaptive
        split_tr = sym_tensor_plan !== nothing
        num_quantities = split_tr ? 4 : 2
        components = slice ? [Tuple(Int.(cfg.tensor_indices))] : SECOND_HARMONIC_COMPONENTS
        eval_components = if sym_tensor_plan !== nothing
            full_shg_index = Dict(
                comp => idx for (idx, comp) in
                enumerate(response_component_tuples(:second_harmonic_generation, 3))
            )
            allowed_set = Set(sym_tensor_plan.raw_component_indices)
            [comp for comp in components if full_shg_index[comp] in allowed_set]
        else
            components
        end
        sym_all_forbidden =
            sym_tensor_plan !== nothing && (
                (
                    size(sym_tensor_plan.basis, 2) == 0 &&
                    size(sym_tensor_plan.imaginary_basis, 2) == 0
                ) || isempty(eval_components)
            )
        plan = bundle_matrix_element_plan(specs, cfg)
        workspaces = [MatrixElementWorkspace(model, plan) for _ in 1:workers]
        append!(cleanup_workspaces, workspaces)
        for workspace in workspaces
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
        ibz_point_width = Base.checked_mul(
            length(cfg.photon_energies),
            Base.checked_mul(length(eval_components), Base.checked_mul(7, num_quantities)),
        )
        ibz_route_plan = _prepare_ibz_block_route(
            ComplexF64,
            fourier,
            first(workspaces),
            model,
            sym_ibz ? numerical_sym_plan.representatives : Int[],
            ibz_point_width,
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
            Base.checked_mul(length(cfg.photon_energies), Base.checked_mul(length(components), 14)),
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
            (length(cfg.photon_energies), length(components), 7, 2),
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
                use_lane_blocks ? lane_batches.pending_shape : (0, 0, 0, 0, 0),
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
            zeros(ComplexF64, rows, length(eval_components), 7, num_quantities) for
            _ in 1:(slice ? 1 : lanes)
        ]
        scratch = [
            zeros(
                ComplexF64,
                length(cfg.photon_energies),
                length(eval_components),
                7,
                num_quantities,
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
        volume = abs(integration_cell_measure(cfg, model))
        factors = (
            1.602176634e-19 / (8.8541878128e-12 * volume) * 1e12,
            1.602176634e-19^2 / (1.054571817e-34 * volume),
        )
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
            second_harmonic_response!(
                values,
                data,
                cfg.photon_energies,
                eval_components;
                fermi_energy = cfg.fermi_energy,
                temperature = cfg.temperature,
                broadening = cfg.broadening,
                low_frequency_broadening = cfg.shg_low_frequency_broadening,
                gaussian = cfg.broadening_type == "Gaussian",
                intermediate_regularization = cfg.shg_intermediate_regularization,
                eta_correction = cfg.shg_eta_correction,
                degeneracy_threshold = cfg.degeneracy_threshold,
                split_time_reversal = split_tr,
            )
            all(isfinite, values) || error("Nonfinite SHG response at fractional k $(Tuple(point))")
            return values
        end
        point_evaluators = [
            ResponsePointEvaluator(
                point_value!,
                worker,
                (
                    shape = size(scratch[worker]),
                    prefactor = :raw_shg_density,
                    arbitrary_k = fourier.grid === nothing,
                ),
            ) for worker in 1:workers
        ]
        function consume_point!(worker, index, lane, values)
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
                buffers[1][index, :, :, :] .= @view values[1, :, :, :]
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
                    "[kloop] SHG finished=$(done) eval_k_points=$(eval_points) full_grid_k_points=$(points) elapsed=$(time()-started)s",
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
        domain = adaptive ? response_integration_domain(cfg) : nothing
        function adaptive_units!(values)
            if split_tr
                values[:, :, :, 1:2] .*= factors[1]
                values[:, :, :, 3:4] .*= factors[2]
            else
                for quantity in 1:2
                    values[:, :, :, quantity] .*= factors[quantity]
                end
            end
            return values
        end
        evaluator = ResponseNodeEvaluator(
            first(point_evaluators),
            domain,
            model;
            transform! = adaptive_units!,
        )
        function execute_adaptive!(worker, index, lane)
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
            adaptive_result[] = integrate_response_mpi(
                evaluator,
                domain,
                cfg.integration_algorithm;
                normalization = :domain_average,
            )
            return nothing
        end
        function finish!()
            all(iszero, pending_count) || error("SHG_PENDING_LANE_INCOMPLETE")
            if route !== nothing
                t0=time_ns()
                response_route_finish!(route, buffers, points, lanes, comm)
                route_seconds[]=(time_ns()-t0)*1e-9
            elseif ibz_route !== nothing
                t0 = time_ns()
                response_route_finish!(ibz_route, buffers, eval_points, lanes, comm)
                route_seconds[] = (time_ns() - t0) * 1e-9
            end
            bundle_mpi_collective_call(; enabled = true, comm) do
                progress_localized_run_diagnostics!(workspaces, comm)
            end
            raw_result = zeros(ComplexF64, rows, length(eval_components), 7, num_quantities)
            if !adaptive && !isempty(eval_components)
                for buffer in buffers
                    reduced = bundle_mpi_reduce_sum(buffer, 0, comm)
                    rank == 0 && (raw_result .+= reduced)
                end
            end
            outputs = _driver_root_write_outputs(rank, ranks, comm) do
                if adaptive
                    raw_result .= adaptive_result[].value
                elseif split_tr
                    raw_result[:, :, :, 1:2] .*= factors[1] / points
                    raw_result[:, :, :, 3:4] .*= factors[2] / points
                else
                    for quantity in 1:2
                        raw_result[:, :, :, quantity] .*= factors[quantity] / (slice ? 1 : points)
                    end
                end
                result = if split_tr
                    reconstructed = zeros(ComplexF64, rows, length(components), 7, 2)
                    _reconstruct_shg_symmetry_result!(
                        reconstructed,
                        raw_result,
                        components,
                        eval_components,
                        sym_tensor_plan,
                    )
                    reconstructed
                else
                    raw_result
                end
                written = write_second_harmonic(
                    ctx.run_dir,
                    coordinates,
                    result,
                    components,
                    SECOND_HARMONIC_TERMS;
                    output = cfg.shg_output,
                    response = cfg.shg_response,
                    digits = resolved_response_output_digits(cfg, 12),
                    slice,
                    integration_dimension = integration_output_dimension(cfg),
                    region = cfg.integration_bounds !== nothing,
                    domain_metadata = integration_domain_metadata(cfg),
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
                ["second_harmonic_generation"],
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
                        route_reserved_bytes = active_route===nothing ? 0 :
                                               active_route.reserved_bytes,
                        route_send_bytes = active_route===nothing ? 0 :
                                           sizeof(active_route.sendvalues),
                        route_receive_bytes = active_route===nothing ? 0 :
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
