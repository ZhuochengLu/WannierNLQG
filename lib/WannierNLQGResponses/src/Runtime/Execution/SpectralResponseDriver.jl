# Only scheduling and owned response storage live here. The existing full
# Matrix/Projector geometry and the original deterministic lane sums are reused.
_spectral_block_route_plan(
    grid,
    points::Int,
    width::Int,
    rank::Int,
    ranks::Int,
    memory_limit_bytes::Int,
) = response_block_route_plan(Float64, grid, points, width, rank, ranks, memory_limit_bytes)

# Write each locally owned spectral point once into its declared send slot and tensor-lane order.
function _spectral_route_record!(route, index, value, energies, components, terms)
    slot=route.sendslots[index]
    slot>0 && !route.written[slot] || error("SPECTRAL_ROUTE_POINT_OWNERSHIP")
    ordinal=0
    for term in eachindex(terms), component in components, e in eachindex(energies)
        ordinal+=1
        route.sendvalues[(slot - 1) * route.width + ordinal]=value[
            e,
            component[1],
            component[2],
            term,
        ]
    end
    ordinal==route.width || error("SPECTRAL_ROUTE_RESPONSE_SHAPE")
    route.written[slot]=true
    return nothing
end

# Collectively reject missing spectral slots before exchanging and placing the response lanes.
function _spectral_route_finish!(route, buffers, points, lanes, energies, components, terms, comm)
    bundle_mpi_all_true(all(route.written), comm) || error("SPECTRAL_ROUTE_INCOMPLETE")
    bundle_mpi_exchange_responses!(
        route.sendvalues,
        route.sendcounts,
        route.recvvalues,
        route.recvcounts,
        comm,
    )
    bundle_mpi_all_true(all(isfinite, route.recvvalues), comm) || error("SPECTRAL_ROUTE_NONFINITE")
    for lane in route.local_lanes
        target=buffers[lane]
        for index in _deterministic_integral_lane_range(points, lanes, lane)
            slot=route.recvslots[index];
            ordinal=0
            for term in eachindex(terms), c in eachindex(components), e in eachindex(energies)
                ordinal+=1
                target[1, e, c, term]+=route.recvvalues[(slot - 1) * route.width + ordinal]
            end
        end
    end
    return nothing
end

# Write one multiplicity-scaled IBZ spectral point into its canonical-replay send slot.
function _spectral_ibz_route_record!(
    route,
    eval_idx::Int,
    weight::Float64,
    value,
    energies,
    components,
    terms,
    orbital::Bool,
)
    1 <= eval_idx <= length(route.sendslots) || throw(BoundsError(route.sendslots, eval_idx))
    slot = route.sendslots[eval_idx]
    slot > 0 && !route.written[slot] || error("SPECTRAL_IBZ_ROUTE_POINT_OWNERSHIP")
    T = eltype(route.sendvalues)
    base = (slot - 1) * route.width
    ordinal = 0
    for term in eachindex(terms), component in components, e in eachindex(energies)
        ordinal += 1
        a = component[1]
        b = orbital ? 1 : component[2]
        scaled = weight * value[e, a, b, term]
        route.sendvalues[base + ordinal] =
            T === Float64 ? Float64(real(scaled)) : ComplexF64(scaled)
    end
    ordinal == route.width || error("SPECTRAL_IBZ_ROUTE_RESPONSE_SHAPE")
    route.written[slot] = true
    return nothing
end

# Exchange (if multi-rank) and replay IBZ spectral points into canonical lanes in ascending eval_idx order.
function _spectral_ibz_route_finish!(
    route,
    buffers,
    eval_points::Int,
    lanes::Int,
    energies,
    components,
    terms,
    comm,
)
    local_only = haskey(route, :local_only) && route.local_only
    valid = length(buffers) == lanes && all(route.written)
    bundle_mpi_all_true(valid, comm) || error("SPECTRAL_IBZ_ROUTE_INCOMPLETE")
    if local_only
        all(isfinite, route.sendvalues) || error("SPECTRAL_IBZ_ROUTE_NONFINITE")
        source = route.sendvalues
        slots = route.sendslots
    else
        bundle_mpi_exchange_responses!(
            route.sendvalues,
            route.sendcounts,
            route.recvvalues,
            route.recvcounts,
            comm,
        )
        bundle_mpi_all_true(all(isfinite, route.recvvalues), comm) ||
            error("SPECTRAL_IBZ_ROUTE_NONFINITE")
        source = route.recvvalues
        slots = route.recvslots
    end
    for lane in route.local_lanes
        target = buffers[lane]
        for eval_idx in _deterministic_integral_lane_range(eval_points, lanes, lane)
            slot = slots[eval_idx]
            base = (slot - 1) * route.width
            ordinal = 0
            for term in eachindex(terms), c in eachindex(components), e in eachindex(energies)
                ordinal += 1
                target[1, e, c, term] += source[base + ordinal]
            end
        end
    end
    return nothing
end

"""Dispatch to independently owned physical kernels after interpolation; no formulas live here."""
function evaluate_spectral_response(geometry, completion, cfg, ::Val{:linear_transport}, projector)
    value=linear_transport_response(
        geometry;
        projector,
        fermi_energies = cfg.fermi_energies,
        temperature = cfg.temperature,
        gamma_intra_ev = cfg.gamma_intra_ev,
        gamma_inter_ev = cfg.gamma_inter_ev,
        fs_kind = cfg.fs_kind,
        eta_fs_ev = cfg.eta_fs_ev,
    )
    return ComplexF64.(value)
end

"""Evaluate the optical module with its complete frequency axis."""
function evaluate_spectral_response(
    geometry,
    completion,
    cfg,
    ::Val{:linear_optical_response},
    projector,
)
    return linear_optical_response(
        geometry,
        cfg.photon_energies;
        projector,
        fermi_energy = cfg.fermi_energy,
        temperature = cfg.temperature,
        gamma_intra_ev = cfg.gamma_intra_ev,
        gamma_inter_ev = cfg.gamma_inter_ev,
        fs_kind = cfg.fs_kind,
        eta_fs_ev = cfg.eta_fs_ev,
    )
end

"""Evaluate the static axial-vector module, without a photon-frequency parameter."""
function evaluate_spectral_response(
    geometry,
    completion,
    cfg,
    ::Val{:orbital_magnetization},
    projector;
    band_mask = nothing,
)
    value=orbital_magnetization_response(
        geometry,
        completion;
        projector,
        denominator_regularization = cfg.denominator_regularization,
        fermi_energies = cfg.fermi_energies,
        temperature = cfg.temperature,
        band_mask,
    )
    return reshape(ComplexF64.(value), length(cfg.fermi_energies), 3, 1, 3)
end

# Project spectral response tensor channels through the symmetry basis and zero forbidden slots exactly.
function _apply_spectral_tensor_symmetry!(
    result::Array{ComplexF64, 4},
    spec::NormalizedTaskSpec,
    tensor_plan::ResponseTensorSymmetryPlan,
    components,
    terms,
)
    Base.require_one_based_indexing(result)
    ncomp = length(components)
    ncomp == size(tensor_plan.projector, 1) || throw(
        DimensionMismatch(
            "spectral symmetry component count $(ncomp) disagrees with projector $(size(tensor_plan.projector))",
        ),
    )
    if spec.quantity == :orbital_magnetization
        forb = _response_symmetry_forbidden_mask(tensor_plan.projector)
        src = zeros(Float64, ncomp)
        dst = zeros(Float64, ncomp)
        for e in axes(result, 2)
            for term in 1:2
                for c in 1:ncomp
                    src[c] = real(result[1, e, c, term])
                end
                _project_response_vector!(dst, src, tensor_plan.basis, forb)
                for c in 1:ncomp
                    result[1, e, c, term] = complex(dst[c], 0.0)
                end
            end
            for c in 1:ncomp
                result[1, e, c, 3] =
                    forb[c] ? 0.0 + 0.0im : (result[1, e, c, 1] + result[1, e, c, 2])
            end
        end
        return result
    elseif spec.quantity == :intrinsic_ahc
        forb = _response_symmetry_forbidden_mask(tensor_plan.projector)
        src = zeros(Float64, ncomp)
        dst = zeros(Float64, ncomp)
        for e in axes(result, 2)
            for c in 1:ncomp
                src[c] = real(result[1, e, c, 1])
            end
            _project_response_vector!(dst, src, tensor_plan.basis, forb)
            for c in 1:ncomp
                result[1, e, c, 1] = complex(dst[c], 0.0)
            end
        end
        return result
    elseif spec.quantity in (:linear_optical_response, :linear_transport)
        pure_real = spec.quantity == :linear_transport
        s_sym = Responses._response_intrinsic_symmetry_projector(:quantum_metric, 3)
        s_anti = Responses._response_intrinsic_symmetry_projector(:berry_curvature, 3)
        basis_sym =
            response_symmetry_basis(s_sym * tensor_plan.projector * s_sym; tolerance = 1.0e-12)
        basis_anti =
            response_symmetry_basis(s_anti * tensor_plan.projector * s_anti; tolerance = 1.0e-12)
        forb_sym = _response_symmetry_forbidden_mask(basis_sym * transpose(basis_sym))
        forb_anti = _response_symmetry_forbidden_mask(basis_anti * transpose(basis_anti))
        forb_total = forb_sym .& forb_anti
        src = zeros(ComplexF64, ncomp)
        dst = zeros(ComplexF64, ncomp)
        for e in axes(result, 2)
            for term in (1, 2, 3)
                basis = term == 3 ? basis_anti : basis_sym
                forb = term == 3 ? forb_anti : forb_sym
                for c in 1:ncomp
                    val = result[1, e, c, term]
                    src[c] = pure_real ? complex(real(val), 0.0) : val
                end
                _project_response_vector!(dst, src, basis, forb)
                for c in 1:ncomp
                    result[1, e, c, term] = pure_real ? complex(real(dst[c]), 0.0) : dst[c]
                end
            end
            for c in 1:ncomp
                if forb_total[c]
                    result[1, e, c, 4] = 0.0 + 0.0im
                else
                    tot = result[1, e, c, 1] + result[1, e, c, 2] + result[1, e, c, 3]
                    result[1, e, c, 4] = pure_real ? complex(real(tot), 0.0) : tot
                end
            end
        end
        return result
    end
    throw(ArgumentError("unsupported spectral symmetry quantity $(spec.quantity)"))
end

# Resolve one state group once; worker callbacks only read the shared mask.
function _spectral_response_band_mask(cfg, num_orbitals)
    _validate_single_state_group(cfg.band_selection)
    cfg.band_selection == -1 && return nothing
    groups = normalize_berry_band_selection(cfg.band_selection, num_orbitals)
    mask = falses(num_orbitals)
    mask[only(groups)] .= true
    return mask
end

"""Prepare first-order tasks with existing deterministic Fourier/sampling/MPI execution.

Each task owns its response accumulators. BZ lane ordering is independent of
thread/rank counts. K-slice points retain all requested optical frequencies.
"""
function prepare_spectral_response(
    cfg,
    ctx,
    specs;
    prepare_only = false,
    block_local_order = false,
    progress_owner = true,
    shared_sources = nothing,
    mixed_memory_limit_bytes = mixed_fourier_memory_limit(),
)
    spec=only(specs);
    slice=spec.calculation==:kslice
    adaptive = cfg.integration_algorithm isa HAdaptiveCubature
    adaptive_result = Ref{Any}(nothing)
    orbital=spec.quantity==:orbital_magnetization
    intrinsic=spec.quantity==:intrinsic_ahc
    optical=spec.quantity==:linear_optical_response
    loaded=shared_sources===nothing ? load_runtime_model_and_sources(ctx, cfg) : shared_sources
    cleanup_workspaces = MatrixElementWorkspace[]
    diagnose = fourier_timing_enabled()
    cleaned = Ref(false)
    function cleanup!()
        cleaned[] && return nothing
        cleaned[] = true
        release_mixed_worker_buffers!(cleanup_workspaces; timing = diagnose)
        shared_sources===nothing && release_runtime_storage!(loaded)
        return nothing
    end
    try
        model=loaded.model
        comm=bundle_mpi_comm_world();
        rank=bundle_mpi_comm_rank(comm);
        ranks=bundle_mpi_comm_size(comm)
        workers=Threads.nthreads()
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
        band_mask =
            intrinsic || orbital ? _spectral_response_band_mask(cfg, model.num_orbitals) : nothing
        qualification=assess_response_qualification(
            loaded.manifest,
            ctx,
            cfg,
            specs;
            response_symmetry_plan,
        )
        progress_response_qualification!(qualification)
        if orbital && cfg.orbital_input_semantics!=:defined_finite_model
            loaded.orbital!==nothing || error(
                "ORBITAL_MATERIAL_COMPLETION_REQUIRED: a qualified operator bundle is required",
            )
        end
        orbital &&
            model isa NonorthogonalLocalizedModel &&
            loaded.orbital!==nothing &&
            throw(ArgumentError("NONORTHOGONAL_MATERIAL_COMPLETION_UNSUPPORTED"))
        numerical_sym_plan =
            response_symmetry_plan === nothing || response_symmetry_plan.explanation_only || slice ?
            nothing : response_symmetry_plan
        sym_tensor_plan =
            numerical_sym_plan === nothing ? nothing :
            response_tensor_symmetry_plan(numerical_sym_plan, spec.quantity)
        sym_ibz = numerical_sym_plan !== nothing && !adaptive
        sym_all_forbidden =
            sym_tensor_plan !== nothing &&
            !(orbital && cfg.orbital_input_semantics == :defined_finite_model) &&
            size(sym_tensor_plan.basis, 2) == 0 &&
            size(sym_tensor_plan.imaginary_basis, 2) == 0
        execution_diagnostics = diagnose ? PreparedExecutionDiagnostics() : nothing
        point_phase_seconds = zeros(Float64, 4, workers)
        finish_phase_seconds = zeros(Float64, 2)
        # Only the isolated orthogonal static AHC Mixed consumer needs curl rather
        # than complete position jets. Direct/Auto and all other consumers stay full.
        curl_only =
            intrinsic && model isa TightBindingModel && normalized_fourier_backend(cfg) == :mixed
        plan=bundle_matrix_element_plan(specs, cfg; curvature_curl_only = curl_only)
        workspaces=[MatrixElementWorkspace(model, plan) for _ in 1:workers]
        append!(cleanup_workspaces, workspaces)
        for workspace in workspaces
            prepare_real_space!(workspace, model)
            diagnose && enable_fourier_timing!(workspace)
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
        components=slice ? [Tuple(Int.(cfg.tensor_indices))] :
                   orbital ? [(a,) for a in 1:3] : [(a, b) for a in 1:3 for b in 1:3]
        energies=optical ? cfg.photon_energies : copy(cfg.fermi_energies)
        terms=intrinsic ? (:total,) :
              orbital ? (:srocc, :cmocc, :total) :
              (:drude, :quantum_metric, :berry_curvature, :total)
        lanes=adaptive ? 1 : _deterministic_integral_lane_count(eval_points)
        buffer_elements=(slice ? points : lanes)*length(energies)*length(components)*length(terms)
        16buffer_elements<=mixed_memory_limit_bytes || error(
            "SPECTRAL_RESPONSE_MEMORY_LIMIT: split the requested slice frequency axis across tasks",
        )
        buffers=[
            zeros(
                ComplexF64,
                slice ? points : 1,
                length(energies),
                length(components),
                length(terms),
            ) for _ in 1:(slice ? 1 : lanes)
        ]
        # Hall/transport return Float64 values; complex optical/orbital retain ComplexF64.
        pending_eltype = spec.quantity in (:intrinsic_ahc, :linear_transport) ? Float64 : ComplexF64
        local_lanes = _local_deterministic_integral_lanes(lanes, rank, ranks)
        point_width =
            Base.checked_mul(length(energies), Base.checked_mul(length(components), length(terms)))
        ibz_route_plan = _prepare_ibz_block_route(
            pending_eltype,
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
        route_family = intrinsic && curl_only && ranks > 1
        route_plan = _prepare_whole_block_route(
            Float64,
            fourier,
            first(workspaces),
            model,
            points,
            point_width,
            rank,
            ranks,
            comm;
            eligible = route_family &&
                       !sym_ibz &&
                       workers == 1 &&
                       block_local_order &&
                       !slice &&
                       !adaptive &&
                       model.position_r isa PackedCartesianOperator{1, 4},
            max_route_bytes = div(3 * fourier.memory_limit_bytes, 4),
        )
        route = route_plan.route
        slice_block_order =
            slice && block_local_order && _driver_is_single_central_offset(cfg, fourier)
        lane_batches = _prepare_lane_block_batches(
            pending_eltype,
            fourier,
            first(workspaces),
            model,
            points,
            lanes,
            local_lanes,
            (length(energies), length(components), length(terms)),
            workers;
            enabled = block_local_order &&
                      !sym_ibz &&
                      !slice &&
                      !adaptive &&
                      route === nothing &&
                      _driver_is_single_central_offset(cfg, fourier),
        )
        use_lane_blocks = route === nothing && !slice && !sym_ibz && lane_batches.use_lane_blocks
        batch_lane_capacity = use_lane_blocks ? lane_batches.batch_lane_capacity : 0
        pending_bytes = use_lane_blocks ? lane_batches.pending_bytes : 0
        point_slots = lane_batches.point_slots
        batch_targets = lane_batches.batch_targets
        if sym_all_forbidden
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
        else
            units = lane_batches.units
            point_order = lane_batches.point_order
        end
        pending = [
            Array{pending_eltype}(
                undef,
                use_lane_blocks ? lane_batches.pending_shape : (0, 0, 0, 0),
            ) for _ in 1:workers
        ]
        pending_count = zeros(Int, workers)
        pending_lane = zeros(Int, workers)
        provider_limit =
            route !== nothing ? route_plan.provider_limit :
            ibz_route !== nothing ? ibz_route_plan.provider_limit :
            fourier.memory_limit_bytes - (use_lane_blocks ? pending_bytes : 0)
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
        active_route = route !== nothing ? route : ibz_route
        traversal = Dict(
            "policy" =>
                sym_all_forbidden ? "ibz_symmetry_forbidden_zero" :
                ibz_mixed_blocks ? "ibz_weighted_whole_blocks_canonical_replay" :
                sym_ibz ? "ibz_canonical_lanes" :
                route !== nothing ? "whole_block_evaluation_route_original_canonical_lanes" :
                use_lane_blocks ? "bounded_batch_block_evaluation_canonical_lane_sum" :
                slice_block_order ? "whole_block_slice_evaluation" : "canonical_points",
            "whole_block_owner_route" => active_route !== nothing,
            "completed_block_reuse" => completed_block_reuse,
            "route_reserved_bytes" =>
                active_route === nothing ? 0 : active_route.reserved_bytes,
            "route_send_bytes" =>
                active_route === nothing ? 0 : sizeof(active_route.sendvalues),
            "route_receive_bytes" =>
                active_route === nothing ? 0 : sizeof(active_route.recvvalues),
            "response_route_seconds" => 0.0,
            "canonical_lane_count" => lanes,
            "batch_lane_capacity" => use_lane_blocks ? batch_lane_capacity : 0,
            "batch_count" => length(batch_targets),
            "pending_bytes_per_worker" => use_lane_blocks ? pending_bytes : 0,
            "pending_value_type" => string(pending_eltype),
            "fft_limit_bytes_per_worker" => provider_limit,
            "worker_envelope_bytes" => fourier.memory_limit_bytes,
            "sums_preserve_original_point_order" => true,
        )
        kpoints=[zeros(3) for _ in 1:workers]
        completion=finite_model_orbital_completion(model.num_orbitals)
        family=Val(spec.quantity);
        projector=spec.method==:projector
        progress_system_summary!(model);
        progress_task_start!(spec)
        progress_fourier_backend!(fourier_execution_summary(cfg, fourier, workspaces))
        function point_value!(worker, point)
            workspace = workspaces[worker]
            phase_t0 = diagnose ? time_ns() : UInt64(0)
            data=intrinsic ? nothing : compute_kpoint!(workspace, model, point)
            diagnose && (point_phase_seconds[1, worker] += (time_ns() - phase_t0) * 1e-9)
            phase_t0 = diagnose ? time_ns() : UInt64(0)
            geometry = if intrinsic
                MatrixElements.prepare_intrinsic_hall_geometry!(workspace, model, point)
            else
                spectral_response_geometry(
                    data;
                    gap_tolerance = orbital ? 0.0 : cfg.spectral_gap_tolerance,
                )
            end
            diagnose && (point_phase_seconds[2, worker] += (time_ns() - phase_t0) * 1e-9)
            if orbital && cfg.orbital_input_semantics==:defined_finite_model
                maximum(abs, geometry.curvature)<=1e-9 || error(
                    "ORBITAL_FINITE_MODEL_NOT_FLAT: external geometry cannot be silently set to zero",
                )
            end
            point_completion=orbital && loaded.orbital!==nothing ?
                             orbital_completion(loaded.orbital, model, workspace) : completion
            phase_t0 = diagnose ? time_ns() : UInt64(0)
            value = if intrinsic
                berry=intrinsic_hall_fermi_sea(
                    geometry,
                    cfg.fermi_energies;
                    method = projector ? :Projector : :Matrix,
                    temperature = cfg.temperature,
                    band_mask,
                )
                reshape(
                    (-Responses.RESPONSE_CHARGE_C^2/Responses.RESPONSE_HBAR_JS*1e-20) .* berry,
                    length(cfg.fermi_energies),
                    3,
                    3,
                    1,
                )
            elseif orbital
                evaluate_spectral_response(
                    geometry,
                    point_completion,
                    cfg,
                    family,
                    projector;
                    band_mask,
                )
            else
                evaluate_spectral_response(geometry, point_completion, cfg, family, projector)
            end
            diagnose && (point_phase_seconds[3, worker] += (time_ns() - phase_t0) * 1e-9)
            all(isfinite, value) || error("Nonfinite spectral response at point $(Tuple(point))")
            return value
        end
        point_evaluators = [
            ResponsePointEvaluator(
                point_value!,
                worker,
                (
                    shape = (length(energies), 3, orbital ? 1 : 3, length(terms)),
                    prefactor = orbital ? :local_orbital_muB : :local_spectral_si_density,
                    arbitrary_k = fourier.grid === nothing,
                ),
            ) for worker in 1:workers
        ]
        function consume_point!(worker, index, lane, value)
            phase_t0 = diagnose ? time_ns() : UInt64(0)
            if route !== nothing
                _spectral_route_record!(route, index, value, energies, components, terms)
            elseif ibz_route !== nothing
                weight = Float64(numerical_sym_plan.multiplicities[index])
                _spectral_ibz_route_record!(
                    ibz_route,
                    index,
                    weight,
                    value,
                    energies,
                    components,
                    terms,
                    orbital,
                )
            elseif use_lane_blocks
                targets = batch_targets[lane]
                if pending_count[worker] == 0
                    pending_lane[worker] = lane
                end
                pending_lane[worker] == lane || error("SPECTRAL_PENDING_LANE_OWNERSHIP")
                ordinal = point_slots[index]
                for term in eachindex(terms),
                    (c, component) in enumerate(components),
                    e in eachindex(energies)

                    b = orbital ? 1 : component[2]
                    pending[worker][e, c, term, ordinal] = value[e, component[1], b, term]
                end
                pending_count[worker] += 1
                if pending_count[worker] == length(targets)
                    # Each canonical lane sees exactly its original ascending k adds.
                    for point_ordinal in eachindex(targets)
                        target = buffers[targets[point_ordinal]]
                        for term in eachindex(terms),
                            c in eachindex(components),
                            e in eachindex(energies)

                            target[1, e, c, term] += pending[worker][e, c, term, point_ordinal]
                        end
                    end
                    pending_count[worker] = 0
                end
            else
                weight = sym_ibz ? Float64(numerical_sym_plan.multiplicities[index]) : 1.0
                target=buffers[slice ? 1 : lane];
                row=slice ? index : 1
                for term in eachindex(terms),
                    (c, component) in enumerate(components),
                    e in eachindex(energies)

                    a=component[1];
                    b=orbital ? 1 : component[2]
                    target[row, e, c, term]+=weight * value[e, a, b, term]
                end
            end
            diagnose && (point_phase_seconds[4, worker] += (time_ns() - phase_t0) * 1e-9)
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
            domain = response_integration_domain(cfg)
            if sym_all_forbidden
                measure_dom, _ = _integration_normalization(domain, :domain_average)
                adaptive_result[] = ResponseIntegralResult(
                    zeros(ComplexF64, length(energies), 3, orbital ? 1 : 3, length(terms)),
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
            volume = abs(integration_cell_measure(cfg, model)) * 1e-30
            factor =
                orbital &&
                cfg.integration_bounds !== nothing &&
                integration_uses_reference_cell(cfg) ?
                abs(det(model.lattice)) / integration_cell_measure(cfg, model) :
                !orbital || cfg.integration_bounds !== nothing ? inv(volume) : 1.0
            function physical_units!(values)
                values .*= factor
                return values
            end
            evaluator = ResponseNodeEvaluator(
                point_evaluators[worker],
                domain,
                model;
                transform! = physical_units!,
            )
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
            all(iszero, pending_count) || error("SPECTRAL_PENDING_LANE_INCOMPLETE")
            if route !== nothing
                route_t0 = time_ns()
                _spectral_route_finish!(
                    route,
                    buffers,
                    points,
                    lanes,
                    energies,
                    components,
                    terms,
                    comm,
                )
                traversal["response_route_seconds"] = (time_ns()-route_t0)*1e-9
            elseif ibz_route !== nothing
                route_t0 = time_ns()
                _spectral_ibz_route_finish!(
                    ibz_route,
                    buffers,
                    eval_points,
                    lanes,
                    energies,
                    components,
                    terms,
                    comm,
                )
                traversal["response_route_seconds"] = (time_ns() - route_t0) * 1e-9
            end
            phase_t0 = diagnose ? time_ns() : UInt64(0)
            bundle_mpi_collective_call(; enabled = true, comm) do
                progress_localized_run_diagnostics!(workspaces, comm)
            end
            result=zeros(ComplexF64, size(first(buffers)))
            if adaptive
                if rank == 0
                    values = adaptive_result[].value
                    for term in eachindex(terms),
                        (c, component) in enumerate(components),
                        e in eachindex(energies)

                        b = orbital ? 1 : component[2]
                        result[1, e, c, term] = values[e, component[1], b, term]
                    end
                end
            else
                for buffer in buffers
                    reduced=bundle_mpi_reduce_sum(buffer, 0, comm)
                    rank==0 && (result .+= reduced)
                end
            end
            diagnose && (finish_phase_seconds[1] = (time_ns() - phase_t0) * 1e-9)
            outputs = _driver_root_write_outputs(rank, ranks, comm) do
                volume=abs(integration_cell_measure(cfg, model))*1e-30
                if !slice && !adaptive
                    result ./= points
                    if orbital &&
                       cfg.integration_bounds!==nothing &&
                       integration_uses_reference_cell(cfg)
                        result .*= abs(det(model.lattice))/integration_cell_measure(cfg, model)
                    elseif !orbital || cfg.integration_bounds!==nothing
                        result ./= volume
                    end
                end
                if sym_tensor_plan !== nothing
                    _apply_spectral_tensor_symmetry!(result, spec, sym_tensor_plan, components, terms)
                elseif orbital
                    # SRocc/CMocc are the independently accumulated physical terms.
                    # Their total is defined by this sum. Assemble it after the same
                    # reduction/normalization to keep cancelling totals consistent
                    # with the serialized terms, without changing either term's
                    # accumulation order or the strict result-reader tolerance.
                    @views result[:, :, :, 3] .= result[:, :, :, 1] .+ result[:, :, :, 2]
                end
                phase_t0 = diagnose ? time_ns() : UInt64(0)
                written=write_spectral_task_outputs(
                    ctx,
                    cfg,
                    spec,
                    grid,
                    result,
                    components,
                    terms,
                    volume;
                    manifest = loaded.manifest,
                    qualification,
                    executed_points = adaptive ? adaptive_result[].evaluations :
                                      sym_all_forbidden ? 0 : eval_points,
                )
                adaptive && push!(
                    written,
                    write_response_integration_diagnostics(
                        ctx.run_dir,
                        adaptive_result[],
                        cfg.integration_algorithm,
                        cfg,
                    ),
                )
                diagnose && (finish_phase_seconds[2] = (time_ns() - phase_t0) * 1e-9)
                return written
            end
            progress_task_done!(spec, outputs)
            if diagnose
                write_spectral_execution_diagnostics(
                    ctx.run_dir,
                    rank,
                    points,
                    workspaces,
                    point_phase_seconds,
                    finish_phase_seconds,
                    execution_diagnostics,
                    traversal,
                )
            end
            return FusedBundleRunResult(
                outputs,
                [string(spec.quantity)],
                NamedTuple[],
                fourier_execution_summary(cfg, fourier, workspaces),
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
        prepared=PreparedResponseTask(
            adaptive ? [(1, 1, 1)] : units,
            adaptive ? execute_adaptive! : execute_point!,
            finish!,
            cleanup!,
            point_order,
            nothing,
            execution_diagnostics,
            point_evaluators,
        )
        prepare_only && return prepared
        try
            execute_prepared_tasks!([prepared]);
            return finish!()
        finally
            cleanup!()
        end
    catch
        cleanup!()
        rethrow()
    end
end

"""Write opt-in per-rank measurements without changing responses, ownership or reduction order.

Phase times overlap: matrix assembly includes pack/FFT/extraction; compilation is a
subset of the measured invocation. Allocation fields cover complete loop/finalization,
not separately sampled scalar kernels. Reports retain every worker's native counters.
"""
function write_spectral_execution_diagnostics(
    directory,
    rank,
    points,
    workspaces,
    point_seconds,
    finish_seconds,
    execution,
    traversal,
)
    workers = Dict{String, Any}[]
    for (index, workspace) in enumerate(workspaces)
        timing = fourier_timing_stats(workspace)
        mixed = timing.mixed
        row = Dict{String, Any}(
            "worker" => index,
            "matrix_wall_seconds" => point_seconds[1, index],
            "geometry_wall_seconds" => point_seconds[2, index],
            "mu_scan_wall_seconds" => point_seconds[3, index],
            "accumulation_wall_seconds" => point_seconds[4, index],
            "direct_calls" => timing.direct_calls,
            "direct_seconds" => timing.direct_seconds,
            "full_R_phase_calls" => timing.phase_calls,
            "full_R_phase_entries" => timing.phase_entries,
            "full_R_phase_seconds" => timing.phase_seconds,
        )
        if mixed !== nothing
            for key in propertynames(mixed)
                value = getproperty(mixed, key)
                value isa Real && (row["mixed_" * string(key)] = value)
            end
        end
        push!(workers, row)
    end
    shared = [
        Dict(
            "scope" => "aggregate_of_all_workers_in_same_shared_invocation",
            "coexecuted_tasks" => execution.coexecuted_tasks,
            "generations" => execution.generations,
            "diagonalizations" => execution.diagonalizations,
            "fourier_evaluations" => execution.fourier_evaluations,
            "fourier_hits" => execution.fourier_hits,
            "spectrum_hits" => execution.spectrum_hits,
            "matrix_seconds" => execution.matrix_seconds,
            "eigensystem_seconds" => execution.eigensystem_seconds,
        ),
    ]
    record = Dict{String, Any}(
        "schema" => "wanniernlqg.spectral-execution-diagnostic/1",
        "rank" => rank,
        "total_grid_points" => points,
        "workers" => workers,
        "traversal" => traversal,
        "shared_interpolation" => shared,
        "point_loop" => Dict(
            "wall_seconds" => execution.wall_seconds,
            "allocated_bytes" => execution.allocated_bytes,
            "gc_seconds" => execution.gc_seconds,
            "compile_seconds" => execution.compile_seconds,
            "recompile_seconds" => execution.recompile_seconds,
        ),
        "finish" => Dict("scope" => "separate_reduction_and_native_write_wall_only"),
        "reduction_wall_seconds" => finish_seconds[1],
        "native_write_wall_seconds" => finish_seconds[2],
        "scope" => "instrumented_diagnosis_not_uninstrumented_performance; nested_phases_not_additive",
    )
    return write_task_input_file(joinpath(directory, "performance_rank_$(rank).toml"), record)
end
