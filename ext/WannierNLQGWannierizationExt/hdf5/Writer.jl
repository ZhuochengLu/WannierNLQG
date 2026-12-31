# Store initialization spectra as bounded matrices plus explicit valid lengths.
function _write_initialization_report(parent, report, num_wannier::Int)
    group = HDF5.create_group(parent, "initialization")
    attributes = HDF5.attributes(group)
    if report === nothing
        attributes["algorithm"] = "UNKNOWN"
        attributes["algorithm_version"] = "NOT_RECORDED"
        attributes["status"] = "NOT_RECORDED"
        attributes["kpoint_count"] = 0
        return nothing
    end
    evidence = something(report)
    attributes["algorithm"] = String(evidence.algorithm)
    attributes["algorithm_version"] = evidence.algorithm_version
    attributes["status"] = String(evidence.status)
    attributes["kpoint_count"] = length(evidence.kpoints)
    num_kpoints = length(evidence.kpoints)
    group["kpoint"] = Int[diagnostic.kpoint for diagnostic in evidence.kpoints]
    spectrum_fields = (
        :full_amn_singular_values,
        :outer_amn_singular_values,
        :frozen_amn_singular_values,
        :projected_free_singular_values,
        :alignment_singular_values,
    )
    spectra = fill(NaN, num_wannier, length(spectrum_fields), num_kpoints)
    lengths = zeros(Int, length(spectrum_fields), num_kpoints)
    for (kpoint_index, diagnostic) in enumerate(evidence.kpoints)
        for (field_index, field) in enumerate(spectrum_fields)
            values = getproperty(diagnostic, field)
            length(values) <= num_wannier ||
                throw(DimensionMismatch("initialization spectrum exceeds num_wannier"))
            lengths[field_index, kpoint_index] = length(values)
            isempty(values) || (spectra[1:length(values), field_index, kpoint_index] .= values)
        end
    end
    group["singular_values"] = spectra
    group["singular_value_lengths"] = lengths
    HDF5.attributes(group["singular_values"])["axis_order"] = "value,field,kpoint"
    HDF5.attributes(group["singular_values"])["field_order"] = join(String.(spectrum_fields), ",")
    group["ranks_and_completions"] = reduce(
        hcat,
        [
            Int[
                diagnostic.full_amn_rank,
                diagnostic.outer_amn_rank,
                diagnostic.frozen_amn_rank,
                diagnostic.projected_free_rank,
                diagnostic.target_completion_count,
                diagnostic.band_completion_count,
            ] for diagnostic in evidence.kpoints
        ],
    )
    HDF5.attributes(group["ranks_and_completions"])["field_order"] =
        "full_amn_rank,outer_amn_rank,frozen_amn_rank,projected_free_rank," *
        "target_completion_count,band_completion_count"
    group["rank_thresholds"] = reduce(
        hcat,
        [
            Float64[
                diagnostic.full_amn_rank_threshold,
                diagnostic.outer_amn_rank_threshold,
                diagnostic.frozen_amn_rank_threshold,
                diagnostic.projected_free_rank_threshold,
            ] for diagnostic in evidence.kpoints
        ],
    )
    HDF5.attributes(group["rank_thresholds"])["field_order"] = "full_amn,outer_amn,frozen_amn,projected_free"
    group["residuals"] = reduce(
        hcat,
        [
            Float64[
                diagnostic.alignment_condition,
                diagnostic.isometry_before,
                diagnostic.isometry_after,
                diagnostic.frozen_residual_before,
                diagnostic.frozen_residual_after,
            ] for diagnostic in evidence.kpoints
        ],
    )
    HDF5.attributes(group["residuals"])["field_order"] =
        "alignment_condition,isometry_before,isometry_after," *
        "frozen_residual_before,frozen_residual_after"
    return nothing
end

# Reconstruct the typed initialization report from fixed-size diagnostic arrays.
function _read_initialization_report(parent)
    haskey(parent, "initialization") || return nothing
    group = parent["initialization"]
    count = Int(required_attribute(group, "kpoint_count"))
    count == 0 && return nothing
    spectrum_values = Array{Float64, 3}(read(group["singular_values"]))
    lengths = Matrix{Int}(read(group["singular_value_lengths"]))
    kpoints = Int.(read(group["kpoint"]))
    ranks = Matrix{Int}(read(group["ranks_and_completions"]))
    thresholds = Matrix{Float64}(read(group["rank_thresholds"]))
    residuals = Matrix{Float64}(read(group["residuals"]))
    diagnostics = WannierInitializationKPointDiagnostic[]
    for index in 1:count
        fields = [
            Vector{Float64}(@view spectrum_values[1:lengths[field, index], field, index]) for
            field in 1:5
        ]
        push!(
            diagnostics,
            WannierInitializationKPointDiagnostic(
                kpoints[index],
                fields[1],
                fields[2],
                fields[3],
                fields[4],
                fields[5],
                ranks[1, index],
                ranks[2, index],
                ranks[3, index],
                ranks[4, index],
                ranks[5, index],
                ranks[6, index],
                thresholds[1, index],
                thresholds[2, index],
                thresholds[3, index],
                thresholds[4, index],
                residuals[1, index],
                residuals[2, index],
                residuals[3, index],
                residuals[4, index],
                residuals[5, index],
            ),
        )
    end
    return WannierInitializationReport(
        Symbol(String(required_attribute(group, "algorithm"))),
        String(required_attribute(group, "algorithm_version")),
        Symbol(String(required_attribute(group, "status"))),
        diagnostics,
    )
end

# Validate optional fixed-subspace arrays retained for post-hoc projector drift checks.
function _validate_terminal_fixed_subspace(result::WannierizationResult)
    result.restart_state === nothing && return nothing
    state = something(result.restart_state)
    present = (state.fixed_subspace_projectors !== nothing, state.fixed_subspace_frames !== nothing)
    all(present) ||
        !any(present) ||
        throw(ArgumentError("checkpoint fixed-subspace S/P state is incomplete"))
    if all(present)
        projectors = something(state.fixed_subspace_projectors)
        subspaces = something(state.fixed_subspace_frames)
        size(projectors, 3) == size(state.frames, 3) == size(subspaces, 3) ||
            throw(DimensionMismatch("checkpoint fixed-subspace mesh dimensions disagree"))
        all(isfinite, projectors) && all(isfinite, subspaces) ||
            throw(ArgumentError("checkpoint fixed-subspace state contains NaN or Inf"))
        for kpoint in axes(projectors, 3)
            frame = @view subspaces[:, :, kpoint]
            projector = @view projectors[:, :, kpoint]
            if maximum(abs, projector - frame * frame'; init = 0.0) > 1.0e-6 ||
               maximum(abs, frame' * frame - I; init = 0.0) > 1.0e-6
                throw(ArgumentError("checkpoint fixed-subspace projector gate failed"))
            end
        end
    end
    return nothing
end

"""Atomically persist one terminal Wannierization snapshot in schema 3.0 HDF5 format."""
function write_wannierization_checkpoint_hdf5(
    filename::AbstractString,
    result::WannierizationResult;
    publish_receipt = write_scientific_file_publication,
    reference_root = nothing,
)
    HDF5.enable_complex_support()
    publication_identity = scientific_data_generation(ScientificDataOwner())
    wire_version = WANNIERIZATION_CHECKPOINT_SCHEMA_VERSION
    result = _checkpoint_persisted_result(result; publication_identity, wire_version)
    validate_persisted_authority_key(
        get(result.input_summary, "authoritative_hamiltonian", "native_dft"),
    )
    get(result.input_summary, "qualification_scope", "full_parent") == "target_subspace" &&
        _validate_persisted_target_subspace_contract(result.input_summary)
    _validate_terminal_fixed_subspace(result)
    output_path = abspath(filename)
    endswith(output_path, ".sawf.h5") && throw(
        ArgumentError(
            "new checkpoint output rejects the legacy .sawf.h5 suffix; " * "use .wannierization.h5",
        ),
    )
    published = atomic_hdf5_write(output_path) do temporary
        HDF5.h5open(temporary, "w"; libver_bounds = (v"1.8", :latest)) do handle
            attributes = HDF5.attributes(handle)
            converged = result.status in (COMPLETED, COMPLETED_WITH_WARNINGS)
            iterations_completed = isempty(result.history) ? 0 : last(result.history).iteration
            convergence_metric =
                isempty(result.history) ? Inf : last(result.history).spread_standard_deviation
            convergence_tolerance =
                parse(Float64, get(result.input_summary, "convergence_tolerance", "Inf"))
            production_eligible = _wannierization_scoped_production_eligible(result)
            attributes["schema"] = WANNIERIZATION_CHECKPOINT_SCHEMA
            attributes["schema_version"] = wire_version
            attributes["content_authentication"] = "NOT_PERFORMED"
            attributes["status"] = string(result.status)
            attributes["checkpoint_phase"] = "terminal"
            attributes["converged"] = converged
            attributes["production_eligible"] = production_eligible
            attributes["scoped_production_eligible"] = production_eligible
            attributes["global_production_eligible"] = false
            attributes["quality_review_recommended"] = !production_eligible
            attributes["stopping_reason"] = _checkpoint_stopping_reason(result)
            attributes["iterations_completed"] = iterations_completed
            attributes["convergence_metric_name"] = "center_spread_window_std_max"
            attributes["convergence_metric"] = convergence_metric
            attributes["convergence_tolerance"] = convergence_tolerance
            attributes["publication_identity"] = publication_identity
            attributes["algorithm_profile"] =
                get(result.input_summary, "algorithm_profile", "auto")
            attributes["effective_algorithm_profile"] = get(
                result.input_summary,
                "effective_algorithm_profile",
                "fast_wannier_engine_v1",
            )
            attributes["z_u_stage_semantics"] = get(
                result.input_summary,
                "z_u_stage_semantics",
                "disentanglement_localization_decoupled_v1",
            )
            attributes["sewing_backend"] =
                get(result.input_summary, "sewing_backend", "coefficient_mapping")
            attributes["sewing_metric"] =
                get(result.input_summary, "sewing_metric", "pseudo_coefficient_linear_map")
            attributes["authoritative_hamiltonian"] =
                get(result.input_summary, "authoritative_hamiltonian", "native_dft")
            attributes["authoritative_hamiltonian_sha256"] = get(
                result.input_summary,
                "authoritative_hamiltonian_sha256",
                "LEGACY_NATIVE_DFT",
            )
            attributes["native_fidelity_status"] =
                get(result.input_summary, "native_fidelity_status", "NOT_RECORDED")
            attributes["symmetrized_hamiltonian_status"] =
                get(result.input_summary, "symmetrized_hamiltonian_status", "NOT_APPLICABLE")
            for (key, default_value) in (
                ("energy_shift_qualification", "legacy_energy_shift_hard_gate"),
                ("maximum_energy_shift_audit_reference_ev", "NOT_APPLICABLE"),
                ("rms_energy_shift_audit_reference_ev", "NOT_APPLICABLE"),
                ("target_energy_shift_audit_status", "NOT_APPLICABLE"),
                ("symmetrized_parent_energy_shift_audit_status", "NOT_APPLICABLE"),
                ("residual_gate_phase", "legacy_pre_symmetrization"),
                ("raw_preflight_diagnostic_status", "NOT_APPLICABLE"),
                ("native_difference_qualification", "legacy_hard_gate"),
                ("native_difference_audit_status", "NOT_APPLICABLE"),
                ("qualification_scope", "full_parent"),
                ("target_authority", "NOT_APPLICABLE"),
                ("parent_audit_policy", "legacy_hard_gate"),
                ("disentanglement_outer_mask_definition", "NOT_SEALED"),
                ("disentanglement_frozen_mask_definition", "NOT_SEALED"),
                ("target_subspace_contract_definition", "NOT_RECORDED"),
                ("target_leakage_semantics", "LEGACY_AMPLITUDE_LEAKAGE_CONTRACT"),
                ("target_leakage_formula_definition", "NOT_RECORDED"),
                ("target_leakage_threshold", "NOT_RECORDED"),
                ("target_anchor", "NOT_APPLICABLE"),
                ("target_complement_completion", "NOT_APPLICABLE"),
                ("target_complement_max_element_ev", "NOT_APPLICABLE"),
                ("auxiliary_parent_qualification", "legacy_hard_gate"),
                ("symmetrized_target_subspace_status", "NOT_APPLICABLE"),
                ("auxiliary_parent_audit_status", "NOT_APPLICABLE"),
                ("target_scope_production_eligible", "false"),
            )
                attributes[key] = get(result.input_summary, key, default_value)
            end
            attributes["wavefunction_gauge_backend"] =
                get(result.input_summary, "wavefunction_gauge_backend", "native_eigenstate")
            attributes["wavefunction_gauge_definition"] =
                get(result.input_summary, "wavefunction_gauge_definition", "NOT_APPLICABLE")
            attributes["block_partition_policy"] =
                get(result.input_summary, "block_partition_policy", "NOT_APPLICABLE")
            attributes["block_partition_policy_definition"] =
                get(result.input_summary, "block_partition_policy_definition", "NOT_APPLICABLE")
            attributes["localization_gradient_contract"] = get(
                result.input_summary,
                "localization_gradient_contract",
                LOCALIZATION_GRADIENT_CONTRACT,
            )
            attributes["joint_update_contract"] =
                get(result.input_summary, "joint_update_contract", JOINT_UPDATE_CONTRACT)
            attributes["disentanglement_limit_policy"] = get(
                result.input_summary,
                "disentanglement_limit_policy",
                "return_max_iterations",
            )
            attributes["z_seal_class"] =
                get(result.input_summary, "z_seal_class", "NOT_RECORDED")
            attributes["constraint_operation_scope"] =
                get(result.input_summary, "constraint_operation_scope", "full")
            attributes["constraint_operation_parent_indices"] =
                get(result.input_summary, "constraint_operation_parent_indices", "NOT_RECORDED")
            attributes["representation_sha256"] =
                get(result.input_summary, "representation_sha256", "")
            attributes["restart_complete"] = false
            attributes["has_wannier_chk"] = result.wannier_chk !== nothing
            attributes["has_accepted_state"] =
                get(result.input_summary, "has_accepted_state", "false") == "true"
            attributes["legacy_terminal_semantics"] = false
            attributes["last_attempted_iteration"] =
                parse(Int, get(result.input_summary, "last_attempted_iteration", "-1"))
            attributes["last_accepted_iteration"] =
                parse(Int, get(result.input_summary, "last_accepted_iteration", "-1"))
            attributes["last_persisted_iteration"] =
                parse(Int, get(result.input_summary, "last_persisted_iteration", "-1"))
            write_tb_symmetry_qualification_group(handle, result.tb_symmetry_qualification)
            hard_gates = HDF5.create_group(handle, "hard_gate_residuals")
            for key in sort!(
                filter(key -> startswith(key, "hard_gate_"), collect(keys(result.input_summary))),
            )
                HDF5.attributes(hard_gates)[key[11:end]] = parse(Float64, result.input_summary[key])
            end
            solution = HDF5.create_group(handle, "solution")
            solution["v_matrix"] = result.v_matrix
            solution["wannier_centers_cartesian"] = result.wannier_centers_cartesian
            solution["spreads_angstrom2"] = result.spreads_angstrom2
            if result.wannier_chk !== nothing
                chk = result.wannier_chk
                geometry = HDF5.create_group(handle, "geometry")
                geometry["mp_grid"] = collect(chk.mp_grid)
                geometry["kpoints_fractional"] = chk.kpt_red
                geometry["real_lattice"] = chk.real_lattice
                geometry["reciprocal_lattice"] = chk.recip_lattice
            end
            history = HDF5.create_group(handle, "history")
            history["iteration"] = Int[entry.iteration for entry in result.history]
            history["spread_total"] = Float64[entry.spread_total for entry in result.history]
            history["spread_standard_deviation"] =
                Float64[entry.spread_standard_deviation for entry in result.history]
            history["maximum_covariance_error"] =
                Float64[entry.maximum_covariance_error for entry in result.history]
            iteration_count = length(result.history)
            directional = fill(NaN, 3, iteration_count)
            diagnostic_values = fill(NaN, 24, iteration_count)
            frame_distance_iterations = Int[]
            frame_distances = Float64[]
            diagnostic_integers = zeros(Int, 10, iteration_count)
            diagnostic_flags = zeros(UInt8, 3, iteration_count)
            anderson_reasons = fill("NOT_RECORDED", iteration_count)
            cg_restart_reasons = fill("NOT_RECORDED", iteration_count)
            joint_acceptance_reasons = fill("NOT_RECORDED", iteration_count)
            for (index, entry) in enumerate(result.history)
                entry.diagnostics === nothing && continue
                values = something(entry.diagnostics)
                values.omega_directional === nothing ||
                    (directional[:, index] .= collect(something(values.omega_directional)))
                if hasproperty(values, :u_residual)
                    push!(frame_distance_iterations, index)
                    push!(frame_distances, values.u_residual)
                end
                diagnostic_values[:, index] .= (
                    values.omega_total,
                    values.projector_residual,
                    values.z_residual,
                    values.wcc_step_maximum,
                    values.spread_step_maximum,
                    values.little_group_residual,
                    values.z_boundary_gap,
                    values.z_mix_ratio,
                    values.u_mix_ratio,
                    values.projected_gradient_rms,
                    values.accepted_u_step_scale,
                    values.localization_directional_derivative,
                    values.fixed_projector_drift,
                    values.localization_base_objective,
                    values.localization_required_change,
                    values.localization_actual_change,
                    values.minimum_diagonal_phase_margin,
                    values.cg_beta,
                    values.cg_descent_cosine,
                    values.maximum_kstar_gradient_rms,
                    values.omega_i,
                    values.delta_omega_i,
                    values.joint_transport_minimum_singular_value,
                    values.joint_transport_maximum_condition,
                )
                diagnostic_integers[:, index] .= (
                    values.u_inner_sweeps,
                    values.rejected_steps,
                    values.localization_backtracking_steps,
                    1,
                    values.minimum_phase_kpoint,
                    values.minimum_phase_neighbor,
                    values.minimum_phase_wannier,
                    values.maximum_kstar_gradient_index,
                    values.z_stability_count,
                    values.joint_z_backtracking_steps,
                )
                diagnostic_flags[:, index] .= UInt8.((
                    values.anderson_used,
                    values.anderson_fallback,
                    values.cg_restarted,
                ))
                anderson_reasons[index] = String(values.anderson_reason)
                cg_restart_reasons[index] = String(values.cg_restart_reason)
                joint_acceptance_reasons[index] = String(values.joint_acceptance_reason)
            end
            history["omega_directional"] = directional
            history["iteration_diagnostic_values"] = diagnostic_values
            if !isempty(frame_distance_iterations)
                history["frame_distance_iterations"] = frame_distance_iterations
                history["frame_distances"] = frame_distances
            end
            history["iteration_diagnostic_integers"] = diagnostic_integers
            history["iteration_diagnostic_flags"] = diagnostic_flags
            history["anderson_reason"] = anderson_reasons
            history["cg_restart_reason"] = cg_restart_reasons
            history["joint_acceptance_reason"] = joint_acceptance_reasons
            diagnostics = HDF5.create_group(handle, "diagnostics")
            attributes["diagnostic_count"] = length(result.diagnostics)
            for (index, diagnostic) in enumerate(result.diagnostics)
                group = HDF5.create_group(diagnostics, lpad(string(index), 6, '0'))
                group_attributes = HDF5.attributes(group)
                group_attributes["code"] = String(diagnostic.code)
                group_attributes["severity"] = String(diagnostic.severity)
                group_attributes["message"] = diagnostic.message
                write_string_dictionary(group, diagnostic.context)
            end
            summary = HDF5.create_group(handle, "input_summary")
            checkpoint_summary = Dict{String, String}(result.input_summary)
            checkpoint_summary["checkpoint_schema_version"] = wire_version
            get!(
                checkpoint_summary,
                "z_u_stage_semantics",
                "disentanglement_localization_decoupled_v1",
            )
            for key in WANNIERIZATION_ELIGIBILITY_SUMMARY_KEYS
                attributes[key] = checkpoint_summary[key]
            end
            write_string_dictionary(summary, checkpoint_summary)
            _write_initialization_report(
                handle,
                result.initialization_report,
                size(result.v_matrix, 2),
            )
            environment = HDF5.create_group(handle, "environment")
            write_generation_environment(environment)
            if result.restart_state !== nothing
                state = result.restart_state
                if state.stencil !== nothing
                    stencil = something(state.stencil)
                    stencil_group = HDF5.create_group(handle, "finite_difference_stencil")
                    stencil_attributes = HDF5.attributes(stencil_group)
                    stencil_attributes["spread_metric"] = "full_3d"
                    stencil_attributes["completeness_residual"] = stencil.completeness_residual
                    stencil_group["vectors_cartesian"] = stencil.vectors_cartesian
                    stencil_group["shell_ids"] = stencil.shell_ids
                    stencil_group["weights"] = stencil.weights
                    stencil_group["target_moment"] = stencil.target_moment
                end
                restart_group = HDF5.create_group(handle, "restart_state")
                restart_attributes = HDF5.attributes(restart_group)
                restart_attributes["iteration"] = state.iteration
                restart_attributes["elapsed_seconds"] = state.elapsed_seconds
                restart_group["frames"] = state.frames
                restart_group["has_fixed_subspace"] =
                    state.fixed_subspace_projectors !== nothing &&
                    state.fixed_subspace_frames !== nothing
                state.fixed_subspace_projectors === nothing || (
                    restart_group["fixed_subspace_projectors"] =
                        state.fixed_subspace_projectors
                )
                state.fixed_subspace_frames === nothing ||
                    (restart_group["fixed_subspace_frames"] = state.fixed_subspace_frames)
                restart_group["centers_cartesian"] = state.centers_cartesian
                restart_group["spreads_angstrom2"] = state.spreads_angstrom2
                restart_group["convergence_values"] = state.convergence_values
                restart_group["included_bands"] = Matrix{UInt8}(state.included_bands)
                optimizer = HDF5.create_group(restart_group, "optimizer")
                optimizer_attributes = HDF5.attributes(optimizer)
                optimizer_attributes["phase"] = String(state.optimizer_state.phase)
                optimizer_attributes["z_steps"] = state.optimizer_state.z_steps
                optimizer_attributes["u_steps"] = state.optimizer_state.u_steps
                optimizer["disentanglement_objective_history"] =
                    state.optimizer_state.disentanglement_objective_history
                optimizer["localization_objective_history"] =
                    state.optimizer_state.localization_objective_history
            end
            HDF5.flush(handle)
        end
    end
    published_state = scientific_file_state(published)
    publish_receipt(
        published;
        artifact_schema = WANNIERIZATION_CHECKPOINT_SCHEMA,
        artifact_version = wire_version,
        publication_identity,
    )
    isequal(scientific_file_state(published), published_state) ||
        throw(ArgumentError("CHECKPOINT_PAYLOAD_CHANGED_DURING_PUBLICATION"))
    with_scientific_file_publication(
        published;
        artifact_schema = WANNIERIZATION_CHECKPOINT_SCHEMA,
        artifact_version = wire_version,
    ) do _, actual_identity
        actual_identity == publication_identity ||
            throw(ArgumentError("CHECKPOINT_PUBLICATION_DECLARATION_MISMATCH"))
        nothing
    end
    return published
end
