# Spin Hall conductivity (DC & AC) BZMesh and KSlice execution driver.
#
# Reuses shared sampling grids, Mixed/Direct Fourier execution planning,
# deterministic lane reduction, MPI synchronization, and magnetic point-group
# IBZ reduction with separate projection of i-type (T-even) and c-type (T-odd)
# channels before recombination.

# Bind the scan and concrete evaluator once, before allocating point consumers.
function _spin_hall_scan(quantity::QuantityID, cfg::EffectiveTaskConfig)
    if quantity == QUANTITY_SPIN_HALL_CONDUCTIVITY
        return cfg.fermi_energies,
        Responses.SpinHall.dc_spin_hall_conductivity_kpoint!,
        NamedTuple()
    elseif quantity == QUANTITY_AC_SPIN_HALL_CONDUCTIVITY
        return cfg.photon_energies,
        Responses.SpinHall.ac_spin_hall_conductivity_kpoint!,
        (; fermi_energy = cfg.fermi_energy)
    end
    throw(ArgumentError("Expected a spin Hall task definition"))
end

# Reconstruct full 3*d^2 spin Hall tensor by projecting i-type (T-even) and c-type (T-odd) channels independently.
function _reconstruct_spin_hall_symmetry_result!(
    result::Matrix{ComplexF64},
    raw_result::Array{ComplexF64, 3},
    components::Vector{NTuple{3, Int}},
    eval_components::Vector{NTuple{3, Int}},
    spatial_dimension::Int,
    tensor_plan::ResponseTensorSymmetryPlan,
)
    Base.require_one_based_indexing(result, raw_result)
    full_tuples = response_component_tuples(tensor_plan.quantity, spatial_dimension)
    ncomp = length(full_tuples)
    full_tuples == components || throw(
        DimensionMismatch(
            "spin Hall symmetry components disagree with canonical component order for spatial_dimension=$(spatial_dimension)",
        ),
    )
    size(tensor_plan.projector) == (ncomp, ncomp) || throw(
        DimensionMismatch(
            "spin Hall symmetry projector size $(size(tensor_plan.projector)) != ($(ncomp), $(ncomp))",
        ),
    )
    full_idx = Dict(comp => idx for (idx, comp) in enumerate(full_tuples))
    i_forb = _response_symmetry_forbidden_mask(tensor_plan.projector)
    c_forb = _response_symmetry_forbidden_mask(tensor_plan.imaginary_projector)
    both_forb = i_forb .& c_forb
    v_i = zeros(ComplexF64, ncomp)
    v_c = zeros(ComplexF64, ncomp)
    p_i = zeros(ComplexF64, ncomp)
    p_c = zeros(ComplexF64, ncomp)
    fill!(result, 0.0 + 0.0im)
    for e_idx in axes(raw_result, 1)
        fill!(v_i, 0.0 + 0.0im)
        fill!(v_c, 0.0 + 0.0im)
        for (ec_idx, comp) in enumerate(eval_components)
            fi = full_idx[comp]
            v_i[fi] = raw_result[e_idx, ec_idx, 1]
            v_c[fi] = raw_result[e_idx, ec_idx, 2]
        end
        _project_response_vector!(p_i, v_i, tensor_plan.basis, i_forb)
        _project_response_vector!(p_c, v_c, tensor_plan.imaginary_basis, c_forb)
        for c_idx in 1:ncomp
            result[e_idx, c_idx] = both_forb[c_idx] ? (0.0 + 0.0im) : (p_i[c_idx] + p_c[c_idx])
        end
    end
    return result
end

# Compute SI cell measure and metadata for 3D bulk, 2D sheet (sigma^2D = L_z * sigma^3D), or 1D line integration.
function _spin_hall_cell_normalization(lattice::AbstractMatrix{<:Real}, spatial_dimension::Int)
    vol_ang3 = abs(det(lattice))
    isfinite(vol_ang3) && vol_ang3 > 0.0 ||
        throw(ArgumentError("spin Hall integration requires a nonsingular unit cell"))
    area_ang2 = norm(cross(vec(lattice[1, :]), vec(lattice[2, :])))
    len_ang = norm(vec(lattice[1, :]))
    thickness_ang = area_ang2 > 0.0 ? vol_ang3 / area_ang2 : 0.0
    if spatial_dimension == 3
        return (
            inv_measure_si = inv(vol_ang3 * 1.0e-30),
            units = "(hbar/2e) S/m",
            cell_volume_angstrom3 = vol_ang3,
            in_plane_area_angstrom2 = area_ang2,
            effective_thickness_angstrom = thickness_ang,
            measure_definition = "3D bulk conductivity normalized by unit-cell volume Omega",
        )
    elseif spatial_dimension == 2
        isfinite(area_ang2) && area_ang2 > 0.0 || throw(
            ArgumentError("2D spin Hall sheet integration requires nonzero in-plane cell area"),
        )
        return (
            inv_measure_si = inv(area_ang2 * 1.0e-20),
            units = "(hbar/2e) S",
            cell_volume_angstrom3 = vol_ang3,
            in_plane_area_angstrom2 = area_ang2,
            effective_thickness_angstrom = thickness_ang,
            measure_definition = "2D sheet conductivity sigma_2D = L_z * sigma_3D normalized by in-plane area A_2D",
        )
    elseif spatial_dimension == 1
        isfinite(len_ang) && len_ang > 0.0 || throw(
            ArgumentError("1D spin Hall integration requires nonzero first lattice vector length"),
        )
        return (
            inv_measure_si = inv(len_ang * 1.0e-10),
            units = "(hbar/2e) S*m",
            cell_volume_angstrom3 = vol_ang3,
            in_plane_area_angstrom2 = area_ang2,
            effective_thickness_angstrom = thickness_ang,
            measure_definition = "1D line conductivity sigma_1D = A_perp * sigma_3D normalized by cell length L_1",
        )
    end
    throw(ArgumentError("spatial_dimension must be 1, 2, or 3; got $(spatial_dimension)"))
end

# Write spin Hall conductivity result table and provenance metadata on MPI root.
function _write_spin_hall_task_outputs(
    ctx::RunContext,
    cfg::EffectiveTaskConfig,
    spec::NormalizedTaskSpec,
    definition::TaskDefinition,
    settings::SpinHallSettings,
    grid,
    values::Matrix{ComplexF64},
    components::Vector{NTuple{3, Int}},
    norm_info;
    manifest = nothing,
    qualification = not_evaluated_response_qualification(),
    executed_points::Int = length(grid),
)
    slice = definition.calculation == CALCULATION_KSLICE
    dc = definition.quantity == QUANTITY_SPIN_HALL_CONDUCTIVITY
    energy_axis = dc ? cfg.fermi_energies : cfg.photon_energies
    digits = resolved_response_output_digits(cfg, 17)
    producer_version = string(Base.pkgversion(_PRODUCER_PACKAGE[]))
    input_identity = manifest === nothing ? ctx.model_identity : manifest.path
    native_sv_kind =
        cfg.native_model_input === nothing ? :none :
        native_spin_velocity_source_kind(cfg.native_model_input)
    input_source_kind =
        manifest !== nothing ? "packed_hdf5_operator_bundle" :
        cfg.native_model_input !== nothing ?
        (
            native_sv_kind == :explicit_independent_six_operator ? "native_explicit_six_operator" :
            native_sv_kind == :explicit_independent_analytic ? "native_explicit_analytic" :
            native_sv_kind == :point_orbital_closed_derived ? "native_point_orbital_derived" :
            "native_model_input"
        ) : "legacy_text_tb"
    operator_model_schema =
        manifest !== nothing ? String(manifest.schema_version) :
        settings.input_semantics == :defined_finite_model ? "NOT_APPLICABLE_DEFINED_FINITE_MODEL" :
        native_sv_kind == :explicit_independent_six_operator ?
        "NATIVE_EXPLICIT_SIX_OPERATOR_SPIN_VELOCITY" :
        native_sv_kind == :explicit_independent_analytic ?
        "NATIVE_EXPLICIT_ANALYTIC_SPIN_VELOCITY" :
        native_sv_kind == :point_orbital_closed_derived ?
        "NATIVE_POINT_ORBITAL_DERIVED_SPIN_VELOCITY" : "NATIVE_IN_MEMORY_COMPLETE_SPIN_VELOCITY"
    operator_inventory_str =
        manifest !== nothing ? join(real_space_operator_name.(manifest.inventory), ",") :
        settings.input_semantics == :defined_finite_model ? "hamiltonian,position,spin" :
        "hamiltonian,position,spin,spin_times_hamiltonian,spin_times_position,spin_times_hamiltonian_position"
    units = slice ? "(hbar/2e) S*m^2" : norm_info.units
    coordinates = if slice
        coords = zeros(Float64, length(grid), 3)
        pt = zeros(Float64, 3)
        @inbounds for idx in 1:length(grid)
            kslice_kpoint!(pt, grid, idx)
            coords[idx, 1] = pt[1]
            coords[idx, 2] = pt[2]
            coords[idx, 3] = pt[3]
        end
        coords
    else
        reshape(copy(energy_axis), :, 1)
    end
    coord_labels = slice ? ["kx", "ky", "kz"] : dc ? ["mu_eV"] : ["energy_eV"]
    headers = Pair{String, String}[
        "quantity" => string(spec.quantity),
        "method" => string(spec.method),
        "scope" => slice ? "k_slice" : "bz_integral",
        "spatial_dimension" => string(cfg.spatial_dimension),
        "input_semantics" => string(settings.input_semantics),
        "broadening_ev" => string(settings.broadening_ev),
        "temperature_K" => string(cfg.temperature),
        "gap_tolerance_ev" => string(cfg.spectral_gap_tolerance),
        "denominator_regularization_ev" => settings.input_semantics == :complete_spin_velocity ?
                                           string(cfg.denominator_regularization) :
                                           "NOT_APPLICABLE",
        "unit_conversion" => "1 (hbar/e)(Ohm*cm)^-1 = 200 (hbar/2e) S/m",
        "pauli_vertex_convention" => "J_sigma^{alpha,gamma} = (1/2){v_alpha, sigma^gamma}; hbar/2 and q_e=-e applied once in SHC SI prefactor",
        "measure_definition" => slice ? "unweighted k-point integrand in (hbar/2e) S*m^2" :
                                norm_info.measure_definition,
        "tensor_order" => "sigma[alpha,beta;gamma] (alpha,beta in 1..spatial_dimension, gamma in 1..3)",
        "producer_package_version" => producer_version,
        "model_identity" => ctx.model_identity,
        "input_identity" => input_identity,
        "input_source_kind" => input_source_kind,
        "manifest_present" => string(manifest !== nothing),
        "operator_inventory" => operator_inventory_str,
        "operator_model_schema" => operator_model_schema,
        "qualification_status" => qualification.qualification_status,
        "response_output_digits" => string(digits),
    ]
    if dc
        push!(headers, "fermi_energies_count" => string(length(cfg.fermi_energies)))
        slice && push!(headers, "mu_eV" => string(only(cfg.fermi_energies)))
    else
        push!(headers, "fermi_energy_ev" => string(cfg.fermi_energy))
        push!(headers, "photon_energies_count" => string(length(cfg.photon_energies)))
        slice && push!(headers, "energy_eV" => string(only(cfg.photon_energies)))
    end
    if slice
        comp = only(components)
        push!(headers, "kpoints_count" => string(length(grid)))
        push!(headers, "component_indices" => join(comp, ","))
    end
    filename = string(spec.quantity, slice ? "_kslice.dat" : ".dat")
    table_path = write_spin_hall_result_table(
        joinpath(ctx.run_dir, filename),
        coordinates,
        coord_labels,
        values,
        components;
        units,
        headers,
        digits,
    )
    scan_metadata =
        dc ? (; fermi_energies_ev = cfg.fermi_energies) :
        (; fermi_energy_ev = cfg.fermi_energy, photon_energies_ev = cfg.photon_energies)
    meta_entries = (;
        schema = SPIN_HALL_RESULT_SCHEMA_VERSION,
        quantity = string(spec.quantity),
        method = string(spec.method),
        scope = slice ? "k_slice" : "bz_integral",
        spatial_dimension = cfg.spatial_dimension,
        units = units,
        unit_conversion = "1 (hbar/e)(Ohm*cm)^-1 = 200 (hbar/2e) S/m",
        pauli_vertex_convention = "J_sigma^{alpha,gamma} = (1/2){v_alpha, sigma^gamma}; hbar/2 and q_e=-e applied once in SHC SI prefactor",
        formula_identity = "kubo-interband-spin-hall-dual-ic/1.0",
        input_semantics = string(settings.input_semantics),
        broadening_ev = settings.broadening_ev,
        temperature_K = cfg.temperature,
        scan_metadata...,
        gap_tolerance_ev = cfg.spectral_gap_tolerance,
        denominator_regularization_ev = settings.input_semantics == :complete_spin_velocity ?
                                        cfg.denominator_regularization : "NOT_APPLICABLE",
        cell_volume_angstrom3 = norm_info.cell_volume_angstrom3,
        in_plane_area_angstrom2 = norm_info.in_plane_area_angstrom2,
        effective_thickness_angstrom = norm_info.effective_thickness_angstrom,
        measure_definition = slice ? "unweighted k-point integrand in (hbar/2e) S*m^2" :
                             norm_info.measure_definition,
        evaluated_kpoints = executed_points,
        producer_package_version = producer_version,
        model_identity = ctx.model_identity,
        input_identity = input_identity,
        input_source_kind = input_source_kind,
        manifest_present = manifest !== nothing,
        operator_inventory = operator_inventory_str,
        operator_model_schema = operator_model_schema,
        execution_eligible = qualification.execution_eligible,
        qualification_status = qualification.qualification_status,
        production_eligible = qualification.production_eligible,
        quality_review_recommended = qualification.quality_review_recommended,
        qualification_reasons = qualification.reasons,
        verified_contracts = qualification.verified_contracts,
        unverified_contracts = qualification.unverified_contracts,
        conflicting_contracts = qualification.conflicting_contracts,
        response_output_digits = digits,
    )
    meta_path = write_spectral_response_metadata(
        joinpath(ctx.run_dir, dc ? "spin_hall_metadata.txt" : "ac_spin_hall_metadata.txt"),
        meta_entries,
    )
    return String[table_path, meta_path]
end

"""
Prepare and execute DC or AC spin Hall conductivity on `BZMesh` or `KSlice`.

Supports complete `sHu`/`sIu` spin-velocity operators (`:complete_spin_velocity`) and
explicit closed finite-subspace models (`:defined_finite_model`), Mixed and Direct
Fourier backends, deterministic thread/MPI lane reduction, and magnetic point-group
IBZ reduction with independent `i-type` / `c-type` channel projection.
"""
function prepare_spin_hall(
    cfg::EffectiveTaskConfig,
    ctx::RunContext,
    specs::Vector{NormalizedTaskSpec},
    definition::TaskDefinition;
    prepare_only::Bool = false,
    block_local_order::Bool = false,
    progress_owner::Bool = true,
    shared_sources = nothing,
    mixed_memory_limit_bytes::Int = mixed_fourier_memory_limit(),
)
    energy_axis, evaluate!, occupation = _spin_hall_scan(definition.quantity, cfg)
    return _prepare_spin_hall_scan(
        cfg,
        ctx,
        specs,
        definition,
        energy_axis,
        evaluate!,
        occupation;
        prepare_only,
        block_local_order,
        progress_owner,
        shared_sources,
        mixed_memory_limit_bytes,
    )
end

# Specialize the worker closure on the selected point kernel and its occupation arguments.
function _prepare_spin_hall_scan(
    cfg,
    ctx,
    specs,
    definition,
    energy_axis,
    evaluate!::F,
    occupation;
    prepare_only,
    block_local_order,
    progress_owner,
    shared_sources,
    mixed_memory_limit_bytes,
) where {F}
    spec = only(specs)
    settings = something(cfg.spin_hall)
    slice = definition.calculation == CALCULATION_KSLICE
    finite_model = settings.input_semantics == :defined_finite_model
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
        model isa Union{TightBindingModel, AnalyticKModel} ||
            throw(ArgumentError("NONORTHOGONAL_SPIN_HALL_UNSUPPORTED"))
        if finite_model
            loaded.spin !== nothing ||
                loaded.spin_velocity !== nothing ||
                throw(
                    ArgumentError(
                        "SPIN_HALL_SPIN_OPERATOR_REQUIRED: defined_finite_model spin_hall_conductivity requires spin operator input",
                    ),
                )
        else
            loaded.spin_velocity !== nothing || throw(
                ArgumentError(
                    "SPIN_HALL_SPIN_VELOCITY_REQUIRED: complete_spin_velocity spin_hall_conductivity requires complete S/SH/Sr/SHr spin-velocity operators",
                ),
            )
        end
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
        sym_ibz = numerical_sym_plan !== nothing
        split_tr = sym_tensor_plan !== nothing
        nch = split_tr ? 2 : 1
        d = cfg.spatial_dimension
        components =
            slice ? NTuple{3, Int}[Tuple(Int.(cfg.tensor_indices))] :
            response_component_tuples(spec.quantity, d)::Vector{NTuple{3, Int}}
        eval_components = if sym_tensor_plan !== nothing
            full_idx = Dict(comp => idx for (idx, comp) in enumerate(components))
            allowed_set = Set(sym_tensor_plan.raw_component_indices)
            NTuple{3, Int}[comp for comp in components if full_idx[comp] in allowed_set]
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
        tensor_indices_arg = slice ? collect(Int, cfg.tensor_indices) : nothing
        plan = bundle_matrix_element_plan(specs, cfg, tensor_indices_arg)
        spin_source =
            finite_model ?
            (
                loaded.spin !== nothing ? loaded.spin :
                loaded.spin_velocity isa SpinVelocityRealSpaceData ? loaded.spin_velocity.spin :
                loaded.spin_velocity
            ) : nothing
        spin_vel_source = finite_model ? nothing : loaded.spin_velocity
        matrix_sources = MatrixElementSources(; spin = spin_source, spin_velocity = spin_vel_source)
        workspaces = [MatrixElementWorkspace(model, plan, matrix_sources) for _ in 1:workers]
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
        if fourier.grid !== nothing
            prepare_mixed_worker_buffers!(
                workspaces,
                model,
                fourier.grid;
                memory_limit_bytes = fourier.memory_limit_bytes,
            )
        end
        nE = length(energy_axis)
        velocity_axes = if slice
            a, b, _ = only(components)
            finite_model ? sort!(unique([a, b])) : Int[b]
        else
            collect(1:d)
        end
        spin_velocity_pairs = sort!(unique(Tuple{Int, Int}[(c[1], c[3]) for c in eval_components]))
        shc_workspaces = [
            Responses.SpinHall.make_spin_hall_worker_workspace(
                model.num_orbitals,
                d,
                nE;
                finite_model,
            ) for _ in 1:workers
        ]
        lanes = slice ? 1 : _deterministic_integral_lane_count(eval_points)
        rows = slice ? points : nE
        buffers =
            [zeros(ComplexF64, rows, length(eval_components), nch) for _ in 1:(slice ? 1 : lanes)]
        scratch = [zeros(ComplexF64, nE, length(eval_components), nch) for _ in 1:workers]
        kpoints = [zeros(Float64, 3) for _ in 1:workers]
        norm_info = _spin_hall_cell_normalization(model.lattice, d)
        progress_system_summary!(model)
        progress_task_start!(spec)
        progress_fourier_backend!(fourier_execution_summary(cfg, fourier, workspaces))

        function point_value!(worker, point)
            workspace = workspaces[worker]
            data = compute_kpoint!(workspace, model, point)
            values = scratch[worker]
            evaluate!(
                values,
                shc_workspaces[worker],
                data,
                eval_components,
                energy_axis;
                occupation...,
                temperature = cfg.temperature,
                broadening_ev = settings.broadening_ev,
                gap_tolerance = cfg.spectral_gap_tolerance,
                finite_model,
                split_time_reversal = split_tr,
                velocity_axes,
                spin_velocity_pairs,
            )
            all(isfinite, values) ||
                error("Nonfinite spin Hall conductivity at fractional k $(Tuple(point))")
            return values
        end
        function consume_point!(worker, index, lane, values)
            if slice
                @views buffers[1][index, :, :] .= values[1, :, :]
            elseif sym_ibz
                weight = Float64(numerical_sym_plan.multiplicities[index])
                buffers[lane] .+= weight .* values
            else
                buffers[lane] .+= values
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
        point_evaluators = [
            ResponsePointEvaluator(
                point_value!,
                worker,
                (
                    shape = size(scratch[worker]),
                    prefactor = :raw_shc_integrand,
                    arbitrary_k = fourier.grid === nothing,
                ),
            ) for worker in 1:workers
        ]
        execute_point! = ResponseGridConsumer(
            point_evaluators,
            grid,
            kpoints,
            locate_point!,
            response_grid_request(workspaces, fourier.grid, grid, slice),
            consume_point!,
        )
        function finish!()
            raw_global = if sym_all_forbidden
                zeros(ComplexF64, rows, length(eval_components), nch)
            elseif slice
                bundle_mpi_reduce_sum(buffers[1], 0, comm)
            else
                accum = zeros(ComplexF64, nE, length(eval_components), nch)
                for buffer in buffers
                    reduced = bundle_mpi_reduce_sum(buffer, 0, comm)
                    rank == 0 && (accum .+= reduced)
                end
                accum
            end
            outputs = _driver_root_write_outputs(rank, ranks, comm) do
                final_values = zeros(ComplexF64, rows, length(components))
                if slice
                    @views final_values .= raw_global[:, :, 1]
                else
                    scale = norm_info.inv_measure_si / Float64(points)
                    if sym_tensor_plan !== nothing
                        if !sym_all_forbidden
                            _reconstruct_spin_hall_symmetry_result!(
                                final_values,
                                raw_global,
                                components,
                                eval_components,
                                d,
                                sym_tensor_plan,
                            )
                            final_values .*= scale
                        end
                    else
                        @views final_values .= raw_global[:, :, 1] .* scale
                    end
                end
                return _write_spin_hall_task_outputs(
                    ctx,
                    cfg,
                    spec,
                    definition,
                    settings,
                    grid,
                    final_values,
                    components,
                    norm_info;
                    manifest = loaded.manifest,
                    qualification,
                    executed_points = sym_all_forbidden ? 0 : eval_points,
                )
            end
            progress_task_done!(spec, outputs)
            families = bundle_matrix_families(specs, cfg)
            family_counts = NamedTuple[(
                family = only(families),
                active = sym_all_forbidden ? 0 : eval_points,
                skipped = sym_all_forbidden ? eval_points : 0,
            ),]
            fourier_summary = fourier_execution_summary(cfg, fourier, workspaces)
            sym_summary =
                response_symmetry_plan === nothing ? NamedTuple() :
                response_symmetry_metadata(
                    response_symmetry_plan;
                    calculated_components = calculated_response_components,
                )
            return FusedBundleRunResult(
                outputs,
                families,
                family_counts,
                fourier_summary,
                sym_summary,
                NamedTuple(),
                runtime_replica_summary(loaded.replica_summary),
                qualification,
                runtime_model_geometry(model),
            )
        end
        units = if sym_all_forbidden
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
        prepared = PreparedResponseTask(units, execute_point!, finish!, cleanup!; point_evaluators)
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
