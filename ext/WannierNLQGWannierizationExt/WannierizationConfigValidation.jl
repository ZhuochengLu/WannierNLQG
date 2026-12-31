"""Return the native input group without exposing flat SAW properties."""
_wannierization_input_config(config::WannierizationConfig) = config.input
# Preserve the already-flat preparation config through the same narrow adapter.
_wannierization_input_config(config::BandRepresentationPreparationConfig) = config

# Enforce the independent sewing-metric and wavefunction-gauge identities.
function _validate_wavefunction_gauge_contract(config)
    backend = _wannierization_input_config(config).wavefunction_gauge_backend
    artifact = _wannierization_input_config(config).wavefunction_gauge_hdf5
    authority = _wannierization_input_config(config).authoritative_hamiltonian
    authority isa NativeDFTHamiltonian ||
        throw(ArgumentError("unsupported authoritative Hamiltonian $(typeof(authority))"))
    if backend isa NativeEigenstateGauge
        artifact === nothing || throw(
            ArgumentError(
                "WAVEFUNCTION_GAUGE_BACKEND_MISMATCH: native_eigenstate cannot consume a " *
                "star-covariant gauge artifact",
            ),
        )
        return nothing
    end
    throw(ArgumentError("unsupported wavefunction gauge backend $(typeof(backend))"))
end

# Keep the physical constraint mode independent of the sewing metric. PAW
# augmentation data may seed an ordinary no-symmetry calculation without
# activating any SAWF constraint.
function _validate_wannierization_mode_contract(config)
    _wannierization_input_config(config).wannierization_mode in
    (:auto, :ordinary, :symmetry_adapted) ||
        throw(ArgumentError("wannierization_mode must be :auto, :ordinary, or :symmetry_adapted"))
    return nothing
end

"""Resolve the sole public mode tag. `:auto` retains the SAWF default."""
_effective_wannierization_mode(config) =
    _wannierization_input_config(config).wannierization_mode == :auto ? :symmetry_adapted :
    _wannierization_input_config(config).wannierization_mode

"""Infer whether the representation is identity, detected, or supplied."""
function _representation_source(config)
    mode = _effective_wannierization_mode(config)
    representation_count =
        Int(_wannierization_input_config(config).band_representation !== nothing) +
        Int(_wannierization_input_config(config).band_representation_hdf5 !== nothing)
    representation_count <= 1 || throw(
        ArgumentError(
            "REPRESENTATION_SOURCE_CONFLICT: supply at most one in-memory or HDF5 representation",
        ),
    )
    if mode == :ordinary
        _wannierization_input_config(config).band_representation === nothing || throw(
            ArgumentError(
                "ORDINARY_IDENTITY_REPRESENTATION_REQUIRED: ordinary mode does not accept an " *
                "in-memory non-identity representation; omit it or provide a sealed identity HDF5 artifact",
            ),
        )
        return representation_count == 0 ? :identity : :provided
    end
    representation_count == 1 && return :provided
    _wannierization_input_config(config).source !== nothing || throw(
        ArgumentError(
            "REPRESENTATION_SOURCE_MISSING: symmetry_adapted mode requires a native source " *
            "for detection or exactly one supplied representation",
        ),
    )
    return :detected
end

"""Return whether a non-solver configuration can select the identity-group fast path."""
_configured_identity_group_fast_path(config) = false

"""Return whether the configured in-memory representation is exactly the identity group."""
function _configured_identity_group_fast_path(config::WannierizationConfig)
    representation = _wannierization_input_config(config).band_representation
    representation === nothing && return false
    if representation.schema_version == "1.0"
        all(
            key -> haskey(representation.conventions, key),
            (
                "requested_wannierization_mode",
                "effective_wannierization_mode",
                "representation_source",
                "symmetry_constraints_applied",
            ),
        ) || return false
        validate_unified_representation_mode_contract(representation)
    else
        representation.schema_version in ("1.15", "1.16", "1.17") || return false
    end
    return is_identity_group_representation(representation)
end

"""Resolve the identity-group fast path after an HDF5 representation is loaded."""
function _configured_identity_group_fast_path(config, representation::BandRepresentation)
    _effective_wannierization_mode(config) == :symmetry_adapted || return false
    if representation.schema_version == "1.0"
        all(
            key -> haskey(representation.conventions, key),
            (
                "requested_wannierization_mode",
                "effective_wannierization_mode",
                "representation_source",
                "symmetry_constraints_applied",
            ),
        ) || return false
        validate_unified_representation_mode_contract(representation)
    else
        representation.schema_version in ("1.15", "1.16", "1.17") || return false
    end
    return is_identity_group_representation(representation)
end

"""Return whether the selected Wannierization mode enforces nontrivial symmetry constraints."""
function _symmetry_constraints_applied(config)
    _effective_wannierization_mode(config) == :symmetry_adapted || return false
    return !_configured_identity_group_fast_path(config)
end

"""Resolve symmetry application against the authoritative loaded representation."""
function _symmetry_constraints_applied(config, representation::BandRepresentation)
    _effective_wannierization_mode(config) == :symmetry_adapted || return false
    return !_configured_identity_group_fast_path(config, representation)
end

"""Resolve the active Z/U algorithms without coupling provenance to constraints."""
function _effective_wannierization_algorithms(config::WannierizationConfig)
    if _effective_wannierization_mode(config) == :ordinary
        return (
            disentanglement = :smv_fletcher_reeves_two_stage,
            localization = :smv_fletcher_reeves_two_stage,
            profile = :smv_fletcher_reeves_two_stage,
            default_selection_reason = "UNCONDITIONAL_ORDINARY_DEFAULT",
        )
    end
    if _configured_identity_group_fast_path(config)
        return (
            disentanglement = :smv_fletcher_reeves_two_stage,
            localization = :smv_fletcher_reeves_two_stage,
            profile = :symmetry_projected_smv_fletcher_reeves_two_stage,
            default_selection_reason = "IDENTITY_GROUP_EXACT_ORDINARY_FAST_PATH",
        )
    end
    return (
        disentanglement = :symmetry_projected_smv_fletcher_reeves_two_stage,
        localization = :symmetry_projected_smv_fletcher_reeves_two_stage,
        profile = :symmetry_projected_smv_fletcher_reeves_two_stage,
        default_selection_reason = "UNCONDITIONAL_SYMMETRY_PROJECTED_DEFAULT",
    )
end

"""Resolve Z/U algorithms after a supplied representation has been loaded."""
function _effective_wannierization_algorithms(
    config::WannierizationConfig,
    representation::BandRepresentation,
)
    if _configured_identity_group_fast_path(config, representation)
        return (
            disentanglement = :smv_fletcher_reeves_two_stage,
            localization = :smv_fletcher_reeves_two_stage,
            profile = :symmetry_projected_smv_fletcher_reeves_two_stage,
            default_selection_reason = "IDENTITY_GROUP_EXACT_ORDINARY_FAST_PATH",
        )
    end
    return _effective_wannierization_algorithms(config)
end

# Validate preparation contracts before native wavefunction I/O.
function _validate_band_representation_preparation_config(
    config::BandRepresentationPreparationConfig,
)
    validate_ordinary_construction_policy(config.construction_policy)
    _validate_wannierization_mode_contract(config)
    representation_source = _representation_source(config)
    if config.sewing_backend isa AugmentationAwareSewing
        if representation_source == :detected
            source = something(config.source)
            source isa Union{QuantumEspressoWavefunctionSource, VASPWavefunctionSource} || throw(
                ArgumentError("augmentation-aware sewing requires a QE or VASP native source"),
            )
            source.representation_cutoff_ev === nothing || throw(
                ArgumentError(
                    "PAW_SEWING_FULL_CUTOFF_REQUIRED: representation_cutoff_ev must be nothing",
                ),
            )
            if source isa VASPWavefunctionSource
                source.potcar_file !== nothing || throw(
                    ArgumentError(
                        "VASP_PAW_DATA_REQUIRED: augmentation-aware sewing requires POTCAR",
                    ),
                )
            end
        end
    end
    config.outer_min_ev <= config.outer_max_ev ||
        throw(ArgumentError("outer_min_ev must not exceed outer_max_ev"))
    # Interval overhang is valid when it selects no state outside the outer mask.
    # Check containment after complete degeneracy blocks have been materialized.
    !isnan(config.frozen_min_ev) && !isnan(config.frozen_max_ev) ||
        throw(ArgumentError("frozen window bounds must not be NaN"))
    config.num_wannier >= 0 || throw(ArgumentError("num_wannier must be nonnegative"))
    all(state -> state[1] > 0 && state[2] > 0, config.frozen_states) ||
        throw(ArgumentError("frozen_states entries must contain positive one-based indices"))
    config.symmetry_tolerance > 0.0 && isfinite(config.symmetry_tolerance) ||
        throw(ArgumentError("symmetry_tolerance must be positive and finite"))
    config.degeneracy_tolerance_ev > 0.0 && isfinite(config.degeneracy_tolerance_ev) ||
        throw(ArgumentError("degeneracy_tolerance_ev must be positive and finite"))
    config.representation_tolerance > 0.0 && isfinite(config.representation_tolerance) ||
        throw(ArgumentError("representation_tolerance must be positive and finite"))
    config.target_center_matching_tolerance > 0.0 &&
    isfinite(config.target_center_matching_tolerance) ||
        throw(ArgumentError("target_center_matching_tolerance must be positive and finite"))
    config.compatibility_policy in (:strict, :warn, :off) ||
        throw(ArgumentError("compatibility_policy must be :strict, :warn, or :off"))
    _validate_wavefunction_gauge_contract(config)
    return nothing
end

# Return whether projectability-disentangled Wannierization (PDWF) is configured.
function _pdwf_enabled(config::WannierizationConfig)
    return config.input.dis_proj_auto ||
           config.input.dis_proj_min !== nothing ||
           config.input.dis_proj_max !== nothing ||
           config.solver.initialization_backend isa ProjectabilityDisentanglementInitialization
end

# Validate PDWF threshold bounds, mutual exclusivity, and external/native AMN availability.
function _validate_pdwf_config(config::WannierizationConfig)
    _pdwf_enabled(config) || return nothing
    input = config.input
    if input.dis_proj_auto && (input.dis_proj_min !== nothing || input.dis_proj_max !== nothing)
        throw(
            ArgumentError(
                "PDWF_THRESHOLD_CONFLICT: dis_proj_auto = true is mutually exclusive with manual dis_proj_min / dis_proj_max",
            ),
        )
    end
    if !input.dis_proj_auto && input.dis_proj_min === nothing && input.dis_proj_max === nothing
        throw(
            ArgumentError(
                "PDWF_THRESHOLDS_REQUIRED: ProjectabilityDisentanglementInitialization requires dis_proj_auto = true or explicit dis_proj_min / dis_proj_max",
            ),
        )
    end
    if input.dis_proj_min !== nothing
        pmin = Float64(input.dis_proj_min)
        isfinite(pmin) && 0.0 <= pmin <= 1.0 || throw(
            ArgumentError(
                "PDWF_THRESHOLD_INVALID: dis_proj_min must be finite and lie in [0.0, 1.0], got $(pmin)",
            ),
        )
    end
    if input.dis_proj_max !== nothing
        pmax = Float64(input.dis_proj_max)
        isfinite(pmax) && 0.0 <= pmax <= 1.0 || throw(
            ArgumentError(
                "PDWF_THRESHOLD_INVALID: dis_proj_max must be finite and lie in [0.0, 1.0], got $(pmax)",
            ),
        )
    end
    if input.dis_proj_min !== nothing &&
       input.dis_proj_max !== nothing &&
       Float64(input.dis_proj_min) > Float64(input.dis_proj_max)
        throw(
            ArgumentError(
                "PDWF_THRESHOLD_INVALID: dis_proj_min ($(input.dis_proj_min)) must not exceed dis_proj_max ($(input.dis_proj_max))",
            ),
        )
    end
    if config.solver.initialization_backend isa PAWSCDMInitialization
        throw(
            ArgumentError(
                "PDWF_BACKEND_CONFLICT: projectability disentanglement cannot be combined with PAWSCDMInitialization",
            ),
        )
    end
    config.solver.initialization == :amn || throw(
        ArgumentError(
            "PROJECTABILITY_INPUT_PRECONDITION: projectability disentanglement requires initialization = :amn",
        ),
    )
    has_amn_source =
        input.amn_file !== nothing ||
        input.matrix_elements isa
        Union{ExternalOverlapProjectionMatrices, NativeQEPAWMatrices, NativeVASPPAWMatrices} ||
        input.source isa Union{QuantumEspressoWavefunctionSource, VASPWavefunctionSource}
    has_amn_source || throw(
        ArgumentError(
            "PROJECTABILITY_INPUT_PRECONDITION: projectability disentanglement requires external AMN or a native plane-wave PAW source",
        ),
    )
    return nothing
end

# Validate all scalar configuration contracts before any expensive I/O.
function _validate_wannierization_config(config::WannierizationConfig)
    validate_wannierization_geometry_source(config.input)
    validate_ordinary_construction_policy(config.input.construction_policy)
    _validate_wannierization_mode_contract(config)
    representation_source = _representation_source(config)
    if config.input.sewing_backend isa AugmentationAwareSewing
        if representation_source == :detected
            source = something(config.input.source)
            source isa Union{QuantumEspressoWavefunctionSource, VASPWavefunctionSource} || throw(
                ArgumentError("augmentation-aware sewing requires a QE or VASP native source"),
            )
            source.representation_cutoff_ev === nothing || throw(
                ArgumentError(
                    "PAW_SEWING_FULL_CUTOFF_REQUIRED: representation_cutoff_ev must be nothing",
                ),
            )
            if source isa VASPWavefunctionSource
                source.potcar_file !== nothing || throw(
                    ArgumentError(
                        "VASP_PAW_DATA_REQUIRED: augmentation-aware sewing requires POTCAR",
                    ),
                )
            end
        end
    end
    config.input.outer_min_ev <= config.input.outer_max_ev ||
        throw(ArgumentError("outer_min_ev must not exceed outer_max_ev"))
    # Interval overhang is valid when it selects no state outside the outer mask.
    # Check containment after complete degeneracy blocks have been materialized.
    !isnan(config.input.frozen_min_ev) && !isnan(config.input.frozen_max_ev) ||
        throw(ArgumentError("frozen window bounds must not be NaN"))
    config.solver.initialization in (:amn, :random, :restart) ||
        throw(ArgumentError("initialization must be :amn, :random, or :restart"))
    if config.input.matrix_elements isa ExternalOverlapProjectionMatrices
        external = config.input.matrix_elements::ExternalOverlapProjectionMatrices
        config.input.mmn_file == external.mmn_file ||
            throw(ArgumentError("matrix_elements MMN path disagrees with legacy mmn_file"))
        config.input.amn_file === nothing ||
            config.input.amn_file == external.amn_file ||
            throw(ArgumentError("matrix_elements AMN path disagrees with legacy amn_file"))
    elseif config.input.matrix_elements isa NativeVASPPAWMatrices
        config.input.source isa VASPWavefunctionSource || throw(
            ArgumentError("VASP_PAW_DATA_REQUIRED: NativeVASPPAWMatrices requires a VASP source"),
        )
        vasp_source = config.input.source::VASPWavefunctionSource
        vasp_source.potcar_file !== nothing ||
            throw(ArgumentError("VASP_PAW_DATA_REQUIRED: native VASP PAW matrices require POTCAR"))
        vasp_source.outcar_file !== nothing || throw(
            ArgumentError(
                "VASP_PAW_OUTCAR_REQUIRED: native VASP PAW AMN requires the same-run OUTCAR",
            ),
        )
        vasp_source.representation_cutoff_ev === nothing || throw(
            ArgumentError(
                "VASP_PAW_RAW_COEFFICIENTS_REQUIRED: native PAW matrices require full cutoff",
            ),
        )
    elseif config.input.matrix_elements isa NativeQEPAWMatrices
        config.input.source isa QuantumEspressoWavefunctionSource || throw(
            ArgumentError(
                "QE_AUGMENTATION_METRIC_REQUIRED: NativeQEPAWMatrices requires a QE source",
            ),
        )
        qe_source = config.input.source::QuantumEspressoWavefunctionSource
        qe_source.representation_cutoff_ev === nothing || throw(
            ArgumentError(
                "QE_PAW_RAW_COEFFICIENTS_REQUIRED: native QE matrices require the full wavefunction cutoff",
            ),
        )
        qe_source.band_range === nothing || throw(
            ArgumentError(
                "QE_NNKP_BAND_AUTHORITY_REQUIRED: excluded bands must come only from the NNKP file",
            ),
        )
    end
    if config.solver.initialization == :amn &&
       config.input.source isa VASPWavefunctionSource &&
       config.input.matrix_elements === nothing &&
       config.input.amn_file === nothing
        throw(
            ArgumentError(
                "VASP_PAW_AMN_REQUIRED: VASP initialization requires external or native PAW AMN",
            ),
        )
    end
    config.solver.parallel in (:serial, :threads, :mpi) ||
        throw(ArgumentError("parallel must be :serial, :threads, or :mpi"))
    config.input.compatibility_policy in (:strict, :warn, :off) ||
        throw(ArgumentError("compatibility_policy must be :strict, :warn, or :off"))
    0.0 <= config.solver.z_mix_ratio <= 1.0 || throw(ArgumentError("z_mix_ratio must be in [0, 1]"))
    0.0 <= config.solver.u_mix_ratio <= 1.0 || throw(ArgumentError("u_mix_ratio must be in [0, 1]"))
    (
        Base.Checked.checked_add(
            config.solver.stage_controls.dis_num_iter,
            config.solver.stage_controls.num_iter,
        ) > 0 || (
            config.solver.stage_controls !== nothing &&
            Base.Checked.checked_add(
                config.solver.stage_controls.dis_num_iter,
                config.solver.stage_controls.num_iter,
            ) == 0
        )
    ) || throw(ArgumentError("max_iterations must be positive"))
    max(2, config.solver.stage_controls.conv_window) > 0 ||
        throw(ArgumentError("convergence_window must be positive"))
    config.solver.little_group_max_iterations > 0 ||
        throw(ArgumentError("little_group_max_iterations must be positive"))
    config.solver.stage_controls.conv_tol >= 0.0 &&
    isfinite(config.solver.stage_controls.conv_tol) ||
        throw(ArgumentError("conv_tol must be nonnegative and finite"))
    config.solver.little_group_tolerance > 0.0 && isfinite(config.solver.little_group_tolerance) ||
        throw(ArgumentError("little_group_tolerance must be positive and finite"))
    config.input.degeneracy_tolerance_ev > 0.0 && isfinite(config.input.degeneracy_tolerance_ev) ||
        throw(ArgumentError("degeneracy_tolerance_ev must be positive and finite"))
    config.input.representation_tolerance > 0.0 &&
    isfinite(config.input.representation_tolerance) ||
        throw(ArgumentError("representation_tolerance must be positive and finite"))
    config.input.symmetry_tolerance > 0.0 && isfinite(config.input.symmetry_tolerance) ||
        throw(ArgumentError("symmetry_tolerance must be positive and finite"))
    config.input.empirical_covariance_budget === nothing ||
        (
            isfinite(something(config.input.empirical_covariance_budget)) &&
            something(config.input.empirical_covariance_budget) > 0.0
        ) ||
        throw(ArgumentError("empirical_covariance_budget must be positive and finite"))
    config.input.target_center_matching_tolerance > 0.0 &&
    isfinite(config.input.target_center_matching_tolerance) ||
        throw(ArgumentError("target_center_matching_tolerance must be positive and finite"))
    config.runtime.num_print_cycles >= 0 ||
        throw(ArgumentError("progress_interval must be nonnegative"))
    config.checkpoint.recovery in (:continue, :export) ||
        throw(ArgumentError("checkpoint.recovery must be continue or export"))
    config.checkpoint.storage in (:embedded, :referenced) ||
        throw(ArgumentError("checkpoint.storage must be embedded or referenced"))
    (config.checkpoint.storage == :referenced) == (config.checkpoint.reference_root !== nothing) ||
        throw(ArgumentError("checkpoint.reference_root is required only for referenced storage"))
    if config.checkpoint.reference_root !== nothing
        IO.scientific_reference_root(config.checkpoint.reference_root)
    end
    if config.checkpoint.recovery == :export
        config.solver.initialization == :restart &&
        config.checkpoint.restart_hdf5 !== nothing &&
        config.checkpoint.checkpoint_hdf5 !== nothing &&
        config.solver.stage_controls !== nothing &&
        config.solver.stage_controls.dis_num_iter == 0 &&
        config.solver.stage_controls.num_iter == 0 ||
            throw(ArgumentError("export recovery requires restart and both stage limits zero"))
    end
    config.checkpoint.num_dump_cycles >= 0 ||
        throw(ArgumentError("checkpoint_interval must be nonnegative"))
    config.checkpoint.num_dump_cycles == 0 || throw(
        ArgumentError(
            "WANNIERIZATION_PERIODIC_DUMP_UNSUPPORTED: periodic checkpoint dumping " *
            "(num_dump_cycles > 0) is unsupported in the promoted WannierNLQGWannier engine; " *
            "set num_dump_cycles = 0 for terminal-only checkpoint output.",
        ),
    )
    config.runtime.iteration_observer === nothing || throw(
        ArgumentError(
            "WANNIERIZATION_ITERATION_OBSERVER_UNSUPPORTED: iteration_observer callbacks " *
            "are unsupported in the promoted WannierNLQGWannier engine; set " *
            "iteration_observer = nothing.",
        ),
    )
    allowed_formats = (:packed_hdf5, :model_tb)
    all(format -> format in allowed_formats, config.output.tb_output_formats) ||
        throw(ArgumentError("tb_output_formats accepts only :packed_hdf5 and :model_tb"))
    length(unique(config.output.tb_output_formats)) == length(config.output.tb_output_formats) ||
        throw(ArgumentError("tb_output_formats must not contain duplicates"))
    config.output.final_tb_symmetry_report_enabled === nothing ||
        config.output.final_tb_symmetry_report_enabled isa Bool ||
        throw(ArgumentError("final_tb_symmetry_report_enabled must be nothing or Bool"))
    # Resolve the mutually exclusive fixed-profile and task-derived operator
    # selection once.  Every downstream requirement is derived from this
    # resolved source closure so that unrequested operator sources never become
    # a configuration hard gate.
    operator_selection = resolve_operator_selection(
        config.output.profile,
        config.output.operator_tasks;
        content_authentication = false,
    )
    resolved_operator_sources = resolved_source_inventory(operator_selection)
    isfinite(config.output.operator_closure_tolerance) &&
    config.output.operator_closure_tolerance > 0.0 || throw(
        ArgumentError(
            "operator_closure_tolerance diagnostic reference must be positive and finite",
        ),
    )
    isfinite(config.output.spin_family_covariance_tolerance) &&
    config.output.spin_family_covariance_tolerance > 0.0 ||
        throw(ArgumentError("spin_family_covariance_tolerance must be positive and finite"))
    isfinite(config.output.spin_family_idempotence_tolerance) &&
    config.output.spin_family_idempotence_tolerance > 0.0 ||
        throw(ArgumentError("spin_family_idempotence_tolerance must be positive and finite"))
    if :spn in resolved_operator_sources
        config.output.spn_file === nothing &&
            throw(ArgumentError("SPN_FILE_REQUIRED: selected output profile requires spn_file"))
        config.output.spn_provenance_file === nothing && throw(
            ArgumentError(
                "SPN_PROVENANCE_REQUIRED: selected output profile requires spn_provenance_file",
            ),
        )
        isempty(strip(something(config.output.spn_provenance_file))) &&
            throw(ArgumentError("SPN_PROVENANCE_REQUIRED: spn_provenance_file must not be empty"))
    end
    for (label, value, source) in (
        ("uiu_file", config.output.uiu_file, :uiu),
        ("uhu_file", config.output.uhu_file, :uhu),
        ("siu_file", config.output.siu_file, :siu),
        ("shu_file", config.output.shu_file, :shu),
        ("uiu_provenance_json", config.output.uiu_provenance_json, :uiu),
        ("uhu_provenance_json", config.output.uhu_provenance_json, :uhu),
        ("siu_provenance_json", config.output.siu_provenance_json, :siu),
        ("shu_provenance_json", config.output.shu_provenance_json, :shu),
    )
        source in resolved_operator_sources || continue
        value === nothing || continue
        operator_selection_mode(operator_selection) === :profile &&
            resolved_operator_profile(operator_selection) === :full &&
            throw(ArgumentError("FULL_OPERATOR_INPUT_REQUIRED: profile=:full requires $(label)"))
        throw(ArgumentError("OPERATOR_SOURCE_INPUT_REQUIRED: operator_tasks require $(label)"))
    end
    acceleration = config.solver.acceleration
    acceleration.schedule == :nested && throw(
        ArgumentError(
            "UNSUPPORTED_LEGACY_SCHEDULE: schedule=:nested was removed; use schedule=:two_stage",
        ),
    )
    acceleration.schedule == :two_stage ||
        throw(ArgumentError("acceleration schedule must be :two_stage"))
    acceleration.u_optimizer in (:fletcher_reeves, :lbfgs) || throw(
        ArgumentError(
            "u_optimizer must be :fletcher_reeves or :lbfgs, got :$(acceleration.u_optimizer)",
        ),
    )
    acceleration.lbfgs_memory >= 1 || throw(ArgumentError("lbfgs_memory must be at least 1"))
    effective_algorithms = _effective_wannierization_algorithms(config)
    effective_algorithms.localization == :smv_fletcher_reeves_two_stage &&
        _symmetry_constraints_applied(config) &&
        throw(
            ArgumentError(
                "RECURSIVE_LOCALIZATION_MODE_MISMATCH: :smv_fletcher_reeves_two_stage is valid only for ordinary",
            ),
        )
    effective_algorithms.disentanglement == :smv_fletcher_reeves_two_stage &&
        acceleration.schedule != :two_stage &&
        throw(
            ArgumentError(
                "RECURSIVE_LOCALIZATION_SCHEDULE_MISMATCH: exact Wannier disentanglement requires schedule=:two_stage",
            ),
        )
    effective_algorithms.disentanglement == :symmetry_projected_smv_fletcher_reeves_two_stage &&
        acceleration.schedule != :two_stage &&
        throw(
            ArgumentError(
                "SYMMETRY_PROJECTED_SMV_FR_SCHEDULE_MISMATCH: the projected profile requires schedule=:two_stage",
            ),
        )
    (
        acceleration.localization_max_steps > 0 ||
        (config.solver.stage_controls !== nothing && acceleration.localization_max_steps == 0)
    ) || throw(ArgumentError("localization_max_steps must be positive"))
    (
        acceleration.disentanglement_max_steps > 0 ||
        (config.solver.stage_controls !== nothing && acceleration.disentanglement_max_steps == 0)
    ) || throw(ArgumentError("disentanglement_max_steps must be positive"))
    acceleration.disentanglement_objective_tolerance >= 0.0 &&
    isfinite(acceleration.disentanglement_objective_tolerance) ||
        throw(ArgumentError("disentanglement_objective_tolerance must be nonnegative and finite"))
    acceleration.z_stability_window > 0 ||
        throw(ArgumentError("z_stability_window must be positive"))
    acceleration.disentanglement_limit_policy in (:standard_continue, :strict_hold) || throw(
        ArgumentError("disentanglement_limit_policy must be :standard_continue or :strict_hold"),
    )
    acceleration.constraint_operation_scope in (:full, :unitary, :identity) ||
        throw(ArgumentError("constraint_operation_scope must be :full, :unitary, or :identity"))
    _effective_wannierization_mode(config) == :ordinary &&
        acceleration.constraint_operation_scope != :full &&
        throw(
            ArgumentError(
                "constraint_operation_scope=:unitary/:identity requires a supplied or detected representation",
            ),
        )
    thresholds = config.solver.numerical_thresholds
    for (name, value) in (
        (:hermitian_residual_rtol, thresholds.hermitian_residual_rtol),
        (:subspace_cluster_atol, thresholds.subspace_cluster_atol),
        (:subspace_cluster_rtol, thresholds.subspace_cluster_rtol),
        (:frame_transport_atol, thresholds.frame_transport_atol),
        (:frame_transport_rtol, thresholds.frame_transport_rtol),
        (:projectability_minimum_singular_value, thresholds.projectability_minimum_singular_value),
    )
        value > 0.0 && isfinite(value) ||
            throw(ArgumentError("$(name) must be positive and finite"))
    end
    thresholds.maximum_transport_condition >= 1.0 &&
    isfinite(thresholds.maximum_transport_condition) ||
        throw(ArgumentError("maximum_transport_condition must be finite and at least one"))
    config.solver.multi_start.starts > 0 ||
        throw(ArgumentError("multi-start count must be positive"))
    1 <= config.solver.multi_start.start_index <= config.solver.multi_start.starts ||
        throw(ArgumentError("multi-start index must lie in 1:starts"))
    config.solver.initialization_backend isa Union{
        AMNExactFrozenInitialization,
        PAWSCDMInitialization,
        ProjectabilityDisentanglementInitialization,
    } || throw(ArgumentError("unsupported initialization backend"))
    if config.solver.initialization_backend isa PAWSCDMInitialization
        config.solver.paw_scdm_input_hdf5 === nothing && throw(
            ArgumentError(
                "SCDM_INPUT_PRECONDITION: PAWSCDMInitialization requires paw_scdm_input_hdf5",
            ),
        )
        isempty(strip(something(config.solver.paw_scdm_input_hdf5))) &&
            throw(ArgumentError("SCDM_INPUT_PRECONDITION: paw_scdm_input_hdf5 must not be empty"))
    elseif config.solver.paw_scdm_input_hdf5 !== nothing
        throw(
            ArgumentError(
                "SCDM_INPUT_PRECONDITION: paw_scdm_input_hdf5 is valid only with PAWSCDMInitialization",
            ),
        )
    end
    _validate_pdwf_config(config)
    config.solver.initialization == :amn &&
        !(config.solver.initialization_backend isa PAWSCDMInitialization) &&
        config.input.amn_file === nothing &&
        config.input.source === nothing &&
        !(
            config.input.matrix_elements isa
            Union{ExternalOverlapProjectionMatrices, NativeQEPAWMatrices, NativeVASPPAWMatrices}
        ) &&
        throw(
            ArgumentError("initialization=:amn requires amn_file or a native wavefunction source"),
        )
    config.solver.initialization == :restart &&
        config.checkpoint.restart_hdf5 === nothing &&
        throw(ArgumentError("initialization=:restart requires restart_hdf5"))
    _validate_wavefunction_gauge_contract(config)
    return nothing
end

"""Reject retired or unimplemented execution modes before any I/O or solver work."""
function _reject_unsupported_wannierization_execution_modes(config::WannierizationConfig)
    if config.solver.parallel == :mpi
        throw(
            ArgumentError(
                "WANNIERIZATION_MPI_UNSUPPORTED: promoted WannierNLQGWannier engine is " *
                "MPI-free single-node; use parallel = :serial or :threads (MPI remains " *
                "supported for WannierNLQGResponses).",
            ),
        )
    end
    if config.solver.initialization == :restart || config.checkpoint.restart_hdf5 !== nothing
        throw(
            ArgumentError(
                "WANNIERIZATION_RESTART_RETIRED: mid-iteration checkpoint continuation " *
                "is retired in the promoted WannierNLQGWannier engine; terminal HDF5 " *
                "checkpoints are written for inspection and TB export only.",
            ),
        )
    end
    if config.checkpoint.num_dump_cycles < 0
        throw(ArgumentError("checkpoint_interval must be nonnegative"))
    end
    if config.checkpoint.num_dump_cycles > 0
        throw(
            ArgumentError(
                "WANNIERIZATION_PERIODIC_DUMP_UNSUPPORTED: periodic checkpoint dumping " *
                "(num_dump_cycles > 0) is unsupported in the promoted WannierNLQGWannier engine; " *
                "set num_dump_cycles = 0 for terminal-only checkpoint output.",
            ),
        )
    end
    if config.runtime.iteration_observer !== nothing
        throw(
            ArgumentError(
                "WANNIERIZATION_ITERATION_OBSERVER_UNSUPPORTED: iteration_observer callbacks " *
                "are unsupported in the promoted WannierNLQGWannier engine; set " *
                "iteration_observer = nothing.",
            ),
        )
    end
    return nothing
end

# Return the requested target dimension and cross-check a supplied projection basis.
function _configured_num_wannier(
    config::Union{WannierizationConfig, BandRepresentationPreparationConfig},
)
    basis_dimension =
        _wannierization_input_config(config).projection_basis === nothing ? 0 :
        _wannierization_input_config(config).projection_basis.num_wannier
    dimension =
        _wannierization_input_config(config).num_wannier == 0 ? basis_dimension :
        _wannierization_input_config(config).num_wannier
    dimension > 0 || throw(ArgumentError("num_wannier or projection_basis is required"))
    basis_dimension == 0 ||
        basis_dimension == dimension ||
        throw(ArgumentError("num_wannier disagrees with projection_basis"))
    return dimension
end
