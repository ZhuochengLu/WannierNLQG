"""Actual dimension and d-dimensional measure, independent of the three tensor axes."""
function berry_multipole_integration_measure(cfg, model)
    dimension = cfg.integration_bounds === nothing ? length(cfg.k_mesh) : integration_dimension(cfg)
    if native_direct_low_dimensional(cfg)
        # A strictly 1D physical model has zero Berry two-form. The same padded
        # three-axis kernel computes that zero; no transverse dynamics is added.
        cfg.integration_bounds === nothing && return 3, inv(abs(det(model.lattice)))
        # Same physical d-domain, now expressed per completed 3D reference cell.
        # The raw moment tensor and its adaptive error norm remain unchanged.
        return 3, inv(abs(integration_cell_measure(cfg, model)))
    end
    dimension in (2, 3) ||
        throw(ArgumentError("BCD/BCQ conductivity supports 2D sheet or 3D bulk integration"))
    if cfg.integration_bounds === nothing
        cell =
            dimension == 2 ? norm(cross(model.lattice[1, :], model.lattice[2, :])) :
            abs(det(model.lattice))
        isfinite(cell) && cell > 0 || throw(ArgumentError("invalid physical cell measure"))
        return dimension, inv(cell)
    end
    lower, upper = cfg.integration_bounds
    measure =
        cfg.integration_affine_region === nothing ?
        prod(upper[axis] - lower[axis] for axis in 1:3 if upper[axis] > lower[axis]) :
        cfg.integration_affine_region.measure
    isfinite(measure) && measure > 0 ||
        throw(ArgumentError("invalid Cartesian integration measure"))
    return dimension, measure / (2pi)^dimension
end

const BERRY_MULTIPOLE_FINITE_REGION_WARNING = "\u6709\u9650\u533a\u57df\u79ef\u5206；\u672a\u5305\u542b\u8fb9\u754c\u4fee\u6b63，\u4e0d\u4fdd\u8bc1\u4e0d\u540c\u5206\u90e8\u79ef\u5206\u8868\u8fbe\u5728\u8be5\u533a\u57df\u5185\u76f8\u7b49。\u8bf7\u8bc4\u4f30\u622a\u65ad\u53ca\u533a\u57df\u5916\u8d21\u732e。"

# Expand canonical symmetry-evaluated Berry multipole moments, project onto the invariant subspace, and extract requested moment channels.
function _reconstruct_berry_multipole_moments!(
    dest::Matrix{Float64},
    raw_moments::Matrix{Float64},
    tensor_plan::Responses.BerryMultipoleTensorPlan{N},
    eval_tensor_plan::Responses.BerryMultipoleTensorPlan{N},
    moment_quantity::Symbol,
    moment_basis::Matrix{Float64},
    moment_forb::BitVector,
) where {N}
    Base.require_one_based_indexing(dest, raw_moments)
    full_tuples = response_component_tuples(moment_quantity, 3)
    full_idx = Dict(comp => idx for (idx, comp) in enumerate(full_tuples))
    nfull = length(full_tuples)
    src = zeros(Float64, nfull)
    proj = zeros(Float64, nfull)
    fill!(dest, 0.0)
    for mu in axes(raw_moments, 1)
        fill!(src, 0.0)
        for (ec_idx, comp) in enumerate(eval_tensor_plan.moment_components)
            val = raw_moments[mu, ec_idx]
            if N == 3
                a, b, c = comp
                src[full_idx[(a, b, c)]] = val
                src[full_idx[(b, a, c)]] = -val
            else
                a, b, c, d = comp
                src[full_idx[(a, b, c, d)]] = val
                src[full_idx[(b, a, c, d)]] = -val
                if c != d
                    src[full_idx[(a, b, d, c)]] = val
                    src[full_idx[(b, a, d, c)]] = -val
                end
            end
        end
        _project_response_vector!(proj, src, moment_basis, moment_forb)
        for (c_idx, comp) in enumerate(tensor_plan.moment_components)
            fi = full_idx[comp]
            dest[mu, c_idx] = moment_forb[fi] ? 0.0 : proj[fi]
        end
    end
    return dest
end

# Construct the symmetry-reduced Berry multipole moment plan and projector for full-BZ integration.
function _berry_multipole_symmetry_setup(
    tensor_plan::Responses.BerryMultipoleTensorPlan{N, K},
    spec::NormalizedTaskSpec,
    numerical_sym_plan::ResponseSymmetryExecutionPlan,
    sym_tensor_plan::ResponseTensorSymmetryPlan,
    adaptive::Bool,
) where {N, K}
    moment_quantity =
        spec.quantity == :berry_curvature_dipole_conductivity ? :berry_curvature_dipole :
        :berry_curvature_quadrupole
    moment_proj_raw = response_symmetry_projector(
        moment_quantity,
        3,
        numerical_sym_plan.operations;
        component_part = :real,
    )
    moment_basis = response_symmetry_basis(moment_proj_raw; tolerance = 1.0e-12)
    moment_proj = moment_basis * transpose(moment_basis)
    moment_forb = _response_symmetry_forbidden_mask(moment_proj)
    full_tuples = response_component_tuples(moment_quantity, 3)
    full_idx = Dict(comp => idx for (idx, comp) in enumerate(full_tuples))
    cond_tuples = response_component_tuples(spec.quantity, 3)
    cond_idx = Dict(comp => idx for (idx, comp) in enumerate(cond_tuples))
    cond_forb = _response_symmetry_forbidden_mask(sym_tensor_plan.projector)
    # Include only the minimal symmetry-projection partners needed for the requested moment components.
    partner_needed = falses(length(full_tuples))
    for req_comp in tensor_plan.moment_components
        req_i = full_idx[req_comp]
        moment_forb[req_i] && continue
        for j in eachindex(full_tuples)
            abs(moment_proj[req_i, j]) > 1.0e-12 && (partner_needed[j] = true)
        end
    end
    eval_moments = NTuple{N, Int}[]
    for (idx, comp) in enumerate(full_tuples)
        moment_forb[idx] && continue
        canonical = N == 3 ? (comp[1] < comp[2]) : (comp[1] < comp[2] && comp[3] <= comp[4])
        canonical || continue
        equiv_indices = if N == 3
            a, b, c = comp
            (full_idx[(a, b, c)], full_idx[(b, a, c)])
        else
            a, b, c, d = comp
            c == d ? (full_idx[(a, b, c, d)], full_idx[(b, a, c, d)]) :
            (
                full_idx[(a, b, c, d)],
                full_idx[(b, a, c, d)],
                full_idx[(a, b, d, c)],
                full_idx[(b, a, d, c)],
            )
        end
        any(ei -> partner_needed[ei], equiv_indices) && push!(eval_moments, comp)
    end
    # Only skip k-point evaluation when BOTH every requested moment AND every requested conductivity
    # component are symmetry-forbidden (e.g., chiral 432 allows Levi-Civita moments even when conductivity vanishes).
    all_requested_cond_forbidden = all(comp -> cond_forb[cond_idx[comp]], tensor_plan.components)
    sym_all_forbidden = isempty(eval_moments) && all_requested_cond_forbidden
    effective_moments = sym_all_forbidden ? tensor_plan.moment_components : eval_moments
    eval_tensor_plan =
        sym_all_forbidden ? tensor_plan :
        Responses.BerryMultipoleTensorPlan{N, K}(
            tensor_plan.components,
            effective_moments,
            NTuple{K, Int}[],
        )
    return (
        moment_quantity = moment_quantity,
        moment_basis = moment_basis,
        moment_forb = moment_forb,
        cond_idx = cond_idx,
        cond_forb = cond_forb,
        eval_tensor_plan = eval_tensor_plan,
        sym_all_forbidden = sym_all_forbidden,
    )
end

"""BCD/BCQ consumer of the existing scheduler, cubature, MPI and ownership ports."""
function prepare_berry_multipole(
    cfg,
    ctx,
    specs;
    prepare_only = false,
    progress_owner = true,
    shared_sources = nothing,
    mixed_memory_limit_bytes = mixed_fourier_memory_limit(),
)
    spec = only(specs)
    settings = something(cfg.berry_multipole)
    parameters = settings.parameters
    tensor_plan = berry_multipole_tensor_plan(settings)
    slice = spec.calculation == :kslice
    adaptive = cfg.integration_algorithm isa HAdaptiveCubature
    loaded = shared_sources === nothing ? load_runtime_model_and_sources(ctx, cfg) : shared_sources
    matrix_workers = MatrixElementWorkspace[]
    cleaned = Ref(false)
    function cleanup!()
        cleaned[] && return nothing
        cleaned[] = true
        release_mixed_worker_buffers!(matrix_workers; timing = true)
        shared_sources === nothing && release_runtime_storage!(loaded)
        return nothing
    end
    try
        model = loaded.model
        model isa Union{TightBindingModel, AnalyticKModel} ||
            throw(ArgumentError("orthogonal BCD/BCQ model required"))
        # Slice values carry a local SI density, with no physical integration dimension
        # or lattice/plane measure applied. Three Cartesian tensor axes are retained.
        dimension, measure = slice ? (3, 1.0) : berry_multipole_integration_measure(cfg, model)
        comm = bundle_mpi_comm_world()
        rank, ranks = bundle_mpi_comm_rank(comm), bundle_mpi_comm_size(comm)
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
        if model isa AnalyticKModel && cfg.derivative_backend != :finite_difference
            maximum_order = settings.local_derivative_order + 1
            for order in 1:maximum_order
                MatrixElements.geometry_hamiltonian_derivative_source(model.input, order)
                MatrixElements.geometry_position_derivative_source(model.input, order)
            end
        end
        qualification =
            assess_response_qualification(loaded.manifest, ctx, cfg, specs; response_symmetry_plan)
        progress_response_qualification!(qualification)
        # Finite Cartesian regions never undergo IBZ reduction or symmetry projection.
        numerical_sym_plan =
            response_symmetry_plan === nothing ||
            response_symmetry_plan.explanation_only ||
            slice ||
            cfg.integration_bounds !== nothing ? nothing : response_symmetry_plan
        sym_tensor_plan =
            numerical_sym_plan === nothing ? nothing :
            response_tensor_symmetry_plan(numerical_sym_plan, spec.quantity)
        sym_ibz = numerical_sym_plan !== nothing && !adaptive
        sym_setup =
            sym_tensor_plan === nothing ? nothing :
            _berry_multipole_symmetry_setup(
                tensor_plan,
                spec,
                numerical_sym_plan,
                sym_tensor_plan,
                adaptive,
            )
        eval_tensor_plan = sym_setup === nothing ? tensor_plan : sym_setup.eval_tensor_plan
        sym_all_forbidden = sym_setup === nothing ? false : sym_setup.sym_all_forbidden
        plan = bundle_matrix_element_plan(
            specs,
            cfg;
            berry_multipole_tensor_plan_override = eval_tensor_plan,
        )
        batches =
            [KPointBatchWorkspace(model, plan, KPointOffset[KPointOffset()]) for _ in 1:workers]
        append!(matrix_workers, [batch.matrix_elements for batch in batches])
        for worker in matrix_workers
            prepare_real_space!(worker, model)
        end
        grid = _driver_sampling_grid(cfg, model, slice)
        points = length(grid)
        eval_points = sym_ibz ? length(numerical_sym_plan.representatives) : points
        fourier = if sym_ibz
            build_fourier_execution_plan(
                cfg,
                specs,
                model,
                first(matrix_workers),
                ranks,
                workers,
                _driver_mixed_grid_builder(cfg, model, slice);
                rank_memory_limit_bytes = mixed_memory_limit_bytes,
                evaluation_kpoint_indices = numerical_sym_plan.representatives,
            )
        else
            build_fourier_execution_plan(
                cfg,
                specs,
                model,
                first(matrix_workers),
                ranks,
                workers,
                _driver_mixed_grid_builder(cfg, model, slice);
                rank_memory_limit_bytes = mixed_memory_limit_bytes,
            )
        end
        fourier.grid === nothing ||
            throw(ArgumentError("BCD/BCQ first scope requires Direct; no implicit provider switch"))
        geometry_bytes =
            plan.geometry_derivatives === nothing ? 0 :
            MatrixElements.orthogonal_geometry_storage_bytes(
                model.num_orbitals,
                plan.geometry_derivatives,
            )
        # Count declared new storage through the maintained ESKernel mechanism.
        # Response contraction temporaries and callback/AD/native/compiler
        # storage remain outside this retained-array estimate and RSS-guarded.
        planning = WorkspacePlanning
        lanes = adaptive || slice ? 1 : _deterministic_integral_lane_count(eval_points)
        local_components = Responses.berry_multipole_local_components(
            eval_tensor_plan,
            settings.local_derivative_order,
        )
        envelope = planning.workspace_envelope(
            (
                Base.checked_mul(workers, geometry_bytes),
                planning.checked_array_bytes(
                    Float64,
                    (workers, model.num_orbitals, length(local_components) + 4),
                ),
                planning.checked_array_bytes(
                    Float64,
                    (
                        lanes + workers + 1,
                        length(cfg.fermi_energies),
                        length(eval_tensor_plan.moment_components),
                    ),
                ),
                planning.checked_array_bytes(
                    Float64,
                    (
                        slice ? points : 0,
                        length(cfg.fermi_energies),
                        2length(tensor_plan.moment_components) + length(tensor_plan.components),
                    ),
                ),
            ),
            ();
            limit_bytes = mixed_memory_limit_bytes,
            native_bytes_known = false,
        )
        offsets =
            cfg.derivative_backend == :finite_difference ?
            finite_difference_step_matrix(model, cfg.finite_difference_step) : zeros(3, 3)
        geometry_workers = [
            Responses.make_berry_multipole_geometry(
                matrix_workers[i],
                batches[i],
                eval_tensor_plan,
                settings.local_derivative_order;
                surface = parameters.integral_form == :fermi_surface,
                derivative_backend = cfg.derivative_backend,
                finite_difference_vectors = offsets,
                gap_tolerance = cfg.degeneracy_threshold,
            ) for i in 1:workers
        ]
        buffers = [
            zeros(length(cfg.fermi_energies), length(eval_tensor_plan.moment_components)) for
            _ in 1:lanes
        ]
        scratch = [similar(first(buffers)) for _ in 1:workers]
        slice_values = zeros(
            slice ? points : 0,
            length(cfg.fermi_energies),
            length(tensor_plan.moment_components),
        )
        kpoints = [zeros(3) for _ in 1:workers]
        worker_errors = Union{Nothing, Exception}[nothing for _ in 1:workers]
        adaptive_result = Ref{Any}(nothing)
        progress_system_summary!(model)
        progress_task_start!(spec)
        progress_fourier_backend!(fourier_execution_summary(cfg, fourier, matrix_workers))
        cfg.integration_bounds === nothing || runtime_notice(BERRY_MULTIPOLE_FINITE_REGION_WARNING)
        function point_value!(worker, point)
            try
                Responses.prepare_berry_multipole_geometry!(
                    geometry_workers[worker],
                    model,
                    point;
                    denominator_regularization = cfg.denominator_regularization,
                    gap_tolerance = cfg.degeneracy_threshold,
                    finite_difference_step = cfg.finite_difference_step,
                )
                return Responses.berry_multipole_moments!(
                    scratch[worker],
                    geometry_workers[worker],
                    cfg.fermi_energies,
                    parameters,
                )
            catch exception
                throw(
                    ArgumentError(
                        "BCD/BCQ point $(Tuple(point)) failed: $(sprint(showerror, exception))",
                    ),
                )
            end
        end
        point_evaluators = [
            ResponsePointEvaluator(
                point_value!,
                worker,
                (
                    shape = size(scratch[worker]),
                    prefactor = :raw_berry_multipole_moment,
                    arbitrary_k = fourier.grid === nothing,
                ),
            ) for worker in 1:workers
        ]
        function consume_point!(worker, index, lane, value)
            if slice
                slice_values[index, :, :] .= value
            elseif sym_ibz
                weight = Float64(numerical_sym_plan.multiplicities[index])
                buffers[lane] .+= weight .* value
            else
                buffers[lane] .+= value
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
        grid_consumer = ResponseGridConsumer(
            point_evaluators,
            grid,
            kpoints,
            locate_point!,
            response_grid_request(matrix_workers, fourier.grid, grid, slice),
            consume_point!,
        )
        function execute_point!(worker, index, lane)
            worker_errors[worker] === nothing || return nothing
            try
                grid_consumer(worker, index, lane)
            catch exception
                # A failing owner must not strand peers inside the subsequent
                # reduction. Keep the actual error, skip this failed worker's
                # remaining visits, and reject collectively before any output.
                # No placeholder contribution is published as a valid result.
                worker_errors[worker] = exception
            end
            return nothing
        end
        function execute_adaptive!(worker, index, lane)
            domain = response_integration_domain(cfg)
            if sym_all_forbidden
                measure_dom, _ = _integration_normalization(domain, :domain_average)
                adaptive_result[] = ResponseIntegralResult(
                    zeros(Float64, size(scratch[worker])),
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
            evaluator = ResponseNodeEvaluator(point_evaluators[worker], domain, model)
            adaptive_result[] = integrate_response_mpi(
                evaluator,
                domain,
                cfg.integration_algorithm;
                normalization = :domain_average,
                comm,
            )
            return nothing
        end
        function finish!()
            for owner in 0:(ranks - 1)
                bundle_mpi_root_call(; root = owner, comm) do
                    failure = findfirst(error -> error !== nothing, worker_errors)
                    failure === nothing || throw(worker_errors[failure])
                    nothing
                end
            end
            moments =
                slice ? bundle_mpi_reduce_sum(slice_values, 0, comm) : zeros(size(first(buffers)))
            if slice
                nothing
            elseif adaptive
                rank == 0 && (moments .= adaptive_result[].value)
            else
                for buffer in buffers
                    reduced = bundle_mpi_reduce_sum(buffer, 0, comm)
                    rank == 0 && (moments .+= reduced)
                end
                rank == 0 && (moments ./= points)
            end
            gaps = zeros(Float64, ranks)
            gaps[rank + 1] = minimum(workspace.minimum_gap_ev for workspace in geometry_workers)
            global_gaps = bundle_mpi_reduce_sum(gaps, 0, comm)
            outputs = _driver_root_write_outputs(rank, ranks, comm) do
                written = String[]
                slice || (moments .*= measure)
                final_moments = if sym_setup !== nothing && !slice
                    reconstructed = zeros(
                        Float64,
                        length(cfg.fermi_energies),
                        length(tensor_plan.moment_components),
                    )
                    _reconstruct_berry_multipole_moments!(
                        reconstructed,
                        moments,
                        tensor_plan,
                        eval_tensor_plan,
                        sym_setup.moment_quantity,
                        sym_setup.moment_basis,
                        sym_setup.moment_forb,
                    )
                    reconstructed
                else
                    moments
                end
                conductivity = if slice
                    density = zeros(points, 1, length(tensor_plan.components))
                    for index in 1:points
                        # Reuse the original field/current contraction and SI multiplier.
                        # Its bulk factor expects an A^-3 integrated moment. Multiplying
                        # by m^3 converts the raw local moment to the SI k-density;
                        # no cell, slice area, mesh divisor or (2pi)^-d enters here.
                        density[index, :, :] .=
                            Responses.berry_multipole_dc_components(
                                view(final_moments,index,:,:),
                                tensor_plan,
                                parameters;
                                spatial_dimension = 3,
                            ) .* 1e-30
                    end
                    density
                else
                    dc = Responses.berry_multipole_dc_components(
                        final_moments,
                        tensor_plan,
                        parameters;
                        spatial_dimension = dimension,
                    )
                    if sym_setup !== nothing
                        for (c_idx, comp) in enumerate(tensor_plan.components)
                            sym_setup.cond_forb[sym_setup.cond_idx[comp]] && (dc[:, c_idx] .= 0.0)
                        end
                    end
                    dc
                end
                tensor_rank = length(first(tensor_plan.components))
                moment_unit =
                    tensor_rank == 3 ? (dimension == 3 ? "dimensionless" : "Angstrom") :
                    (dimension == 3 ? "Angstrom" : "Angstrom^2")
                conductivity_unit =
                    tensor_rank == 3 ? (dimension == 3 ? "A/V^2" : "A*m/V^2") :
                    (dimension == 3 ? "A*m/V^3" : "A*m^2/V^3")
                minimum_gap = minimum(global_gaps)
                metadata = merge(
                    integration_domain_metadata(cfg),
                    (;
                        integral_form = parameters.integral_form,
                        derivative_backend_requested = cfg.derivative_backend_was_explicit ?
                                                       cfg.derivative_backend :
                                                       "not specified",
                        derivative_backend_effective = cfg.derivative_backend,
                        temperature_k = cfg.temperature,
                        relaxation_time_fs = parameters.relaxation_time_fs,
                        fs_kind = parameters.integral_form == :fermi_sea ?
                                  "not applicable" :
                                  cfg.temperature > 0 ? "thermal Fermi-Dirac" : "gaussian",
                        eta_fs_ev = parameters.eta_fs_ev === nothing ? "not applicable" :
                                    parameters.eta_fs_ev,
                        denominator_regularization_ev = cfg.denominator_regularization,
                        finite_difference_step_A_inverse = cfg.derivative_backend ==
                                                           :finite_difference ?
                                                           cfg.finite_difference_step :
                                                           "not applicable",
                        raw_hamiltonian_derivative_source = model isa AnalyticKModel ?
                                                            (
                            cfg.derivative_backend == :finite_difference ?
                            "existing raw-source resolver; explicit H1=$(model.input.derivatives[1] !== nothing); fallback=$(model.input.derivative_method)" :
                            string(
                                MatrixElements.geometry_hamiltonian_derivative_source(
                                    model.input,
                                    settings.local_derivative_order + 1,
                                ),
                            )
                        ) : "exact real-space Fourier derivative",
                        raw_position_derivative_source = model isa AnalyticKModel ?
                                                         (
                            cfg.derivative_backend == :finite_difference ?
                            "existing raw-source resolver; explicit A1=$(haskey(model.input.operators, :position_derivative)); basis=$(model.input.basis); fallback=$(model.input.derivative_method)" :
                            string(
                                MatrixElements.geometry_position_derivative_source(
                                    model.input,
                                    settings.local_derivative_order + 1,
                                ),
                            )
                        ) : "exact real-space Fourier derivative",
                        minimum_gap_ev = isfinite(minimum_gap) ? minimum_gap :
                                         "no complementary band",
                        isolation_threshold_ev = cfg.degeneracy_threshold,
                        spin_counting = "one contribution per explicit state; no extra factor two",
                        band_selection = "all explicit isolated bands; no occupation-based isolation exemption",
                        curvature_input_semantics = "full orthogonal H and declared position connection; no omitted-operator zero substitution",
                        model_periodicity = model isa AnalyticKModel ? model.input.periodic : true,
                        parent_metadata_file = joinpath(ctx.run_dir, "metadata.txt"),
                        physical_integration_dimension = native_direct_low_dimensional(cfg) ? native_physical_dimension(
                            cfg.native_model_input,
                        ) : dimension,
                        response_measure = dimension == 2 ? "sheet" : "bulk",
                        integration_average_to_measure_factor = measure,
                        boundary_corrections = "not included",
                        finite_region_warning = cfg.integration_bounds === nothing ?
                                                "not applicable (complete periodic grid)" :
                                                BERRY_MULTIPOLE_FINITE_REGION_WARNING,
                        executed_points = adaptive ? adaptive_result[].evaluations :
                                          sym_all_forbidden ? 0 : eval_points,
                        declared_buffer_bytes = envelope.total_bytes,
                        buffer_estimate_scope = "known retained arrays only; contraction temporaries, AD, native and compiler storage excluded; process RSS guard retained",
                        native_and_AD_storage_in_estimate = "unknown; separate process RSS guard retained",
                    ),
                )
                stem = ctx.system_name * (tensor_rank == 3 ? "_bcdc" : "_bcqc")
                if slice
                    metadata = merge(
                        metadata,
                        (;
                            scope = "unweighted local conductivity k-density",
                            physical_integration_dimension = "not applied",
                            response_measure = "local SI density; no sheet/bulk normalization",
                            integration_average_to_measure_factor = "not applied",
                            coordinates = "reciprocal fractional kx ky kz",
                            integration_contract = "integrate with d^d k_SI/(2pi)^d, or average full periodic fractional grid then divide by physical cell measure in m^d",
                            local_expression_contract = "selected FS or sea expression; no pointwise integration-by-parts equivalence claimed",
                            moment_unit = tensor_rank == 3 ? "Angstrom^3" : "Angstrom^4",
                        ),
                    )
                    coordinates = zeros(points, 3)
                    point = zeros(3)
                    for index in 1:points
                        kslice_kpoint!(point, grid, index)
                        coordinates[index, :] .= point
                    end
                    append!(
                        written,
                        write_berry_multipole_kslice(
                            ctx.run_dir,
                            stem * "k",
                            coordinates,
                            cfg.fermi_energies,
                            cfg.temperature,
                            parameters.relaxation_time_fs,
                            moments,
                            tensor_plan.moment_components,
                            conductivity,
                            tensor_plan.components;
                            moment_unit = tensor_rank == 3 ? "Angstrom^3" : "Angstrom^4",
                            conductivity_unit = tensor_rank == 3 ? "A*m^3/V^2 k_integrand" :
                                                "A*m^4/V^3 k_integrand",
                            metadata,
                            digits = resolved_response_output_digits(cfg),
                        ),
                    )
                else
                    append!(
                        written,
                        write_berry_multipole_dc(
                            ctx.run_dir,
                            stem,
                            cfg.fermi_energies,
                            cfg.temperature,
                            parameters.relaxation_time_fs,
                            final_moments,
                            tensor_plan.moment_components,
                            conductivity,
                            tensor_plan.components;
                            moment_unit,
                            conductivity_unit,
                            metadata,
                            digits = resolved_response_output_digits(cfg),
                        ),
                    )
                end
                adaptive && push!(
                    written,
                    write_response_integration_diagnostics(
                        ctx.run_dir,
                        adaptive_result[],
                        cfg.integration_algorithm,
                        cfg,
                    ),
                )
                return written
            end
            progress_task_done!(spec, outputs)
            return FusedBundleRunResult(
                outputs,
                [string(spec.quantity)],
                NamedTuple[],
                fourier_execution_summary(cfg, fourier, matrix_workers),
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
        units = if adaptive
            [(1, 1, 1)]
        elseif sym_all_forbidden
            NTuple{3, Int}[]
        elseif sym_ibz
            local_lanes = _local_deterministic_integral_lanes(lanes, rank, ranks)
            ibz_units = NTuple{3, Int}[]
            for lane in local_lanes,
                eval_idx in _deterministic_integral_lane_range(eval_points, lanes, lane)

                push!(ibz_units, (numerical_sym_plan.representatives[eval_idx], eval_idx, lane))
            end
            ibz_units
        else
            response_access_units(points, rank, ranks; policy = :canonical_lanes)
        end
        prepared = PreparedResponseTask(
            units,
            adaptive ? execute_adaptive! : execute_point!,
            finish!,
            cleanup!;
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
