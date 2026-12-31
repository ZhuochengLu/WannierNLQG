module CITestPlan

export FAST_TEST_FILES,
    FAST_READINESS_SHARD,
    FAST_SHARD_COUPLED_GROUPS,
    CI_CONTRACT_TEST_FILES,
    CI_REQUIRED_JOB_NAMES,
    FULL_ONLY_TEST_FILES,
    FULL_TEST_SHARDS,
    FULL_VISUALIZATION_SHARD,
    FULL_NUMERICAL_SCRIPTS_SHARD,
    MPI_GATE_NAMES,
    MPI_TEST_FILES,
    TEST_MODES,
    TestSelection,
    fast_shard_files,
    fast_shard_names,
    full_shard_files,
    full_shard_auxiliary_files,
    full_shard_names,
    resolve_test_selection,
    validate_ci_test_plan

const TEST_MODES = ("fast", "full-shard", "mpi-only")

const FAST_READINESS_SHARD = "readiness"

const CI_CONTRACT_TEST_FILES =
    ("ci_execution_contract_unit.jl", "scientific_repair_ci_contract_unit.jl")

const CI_REQUIRED_JOB_NAMES = (
    "fast (ubuntu-latest, Julia 1.10)",
    "fast (ubuntu-latest, Julia 1.13.0)",
    "fast (macos-latest, Julia 1.10)",
    "fast (macos-latest, Julia 1.13.0)",
    "full-shard (interfaces-and-symmetry)",
    "full-shard (wannier-core)",
    "full-shard (scientific-contracts)",
    "full-shard (thread-determinism)",
    "mpi-only",
    "ci-required",
)

# Focused regression files retained in ordinary Fast.
const SCIENTIFIC_REPAIR_FAST_TEST_FILES = (
    "intrinsic_hall_real_occupation_unit.jl",
    "response_consumers_unit.jl",
    "response_local_density_unit.jl",
    "response_adaptive_consumers_unit.jl",
    "third_order_normalization_input_unit.jl",
    "native_low_dimensional_unit.jl",
    "native_low_dimensional_third_order_unit.jl",
    "native_low_dimensional_capabilities_unit.jl",
    "geometry_options_unit.jl",
    "response_band_selection_unit.jl",
    "jerk_band_selection_unit.jl",
    "parameter_contract_adjustments_unit.jl",
    "parameter_input_boundary_unit.jl",
    "parameter_clear_interface_unit.jl",
    "parameter_compatibility_closure_unit.jl",
    "state_group_response_unit.jl",
    "spin_velocity_degenerate_block_unit.jl",
    "wilson_response_groups_unit.jl",
    "cell_image_causal_shg_unit.jl",
)

# Core unit test inventory for Fast mode; heavy EPC and multi-subprocess PAW/Wannier
# operator-generation suites live in balanced Full shards below without losing assertions.
const FAST_TEST_FILES = (
    "eskernel_unit.jl",
    "hdf5_attribute_backend_unit.jl",
    "response_integration_unit.jl",
    "ordinary_calculation_policy_unit.jl",
    "nonorthogonal_localized_unit.jl",
    "nonorthogonal_io_runtime_unit.jl",
    "nonorthogonal_spin_convention_unit.jl",
    "nonorthogonal_spin_charge_unit.jl",
    "abacus_nao_localized_unit.jl",
    "pdwf_disentanglement_unit.jl",
    "native_model_inputs_unit.jl",
    "preparation_storage_unit.jl",
    "second_harmonic_unit.jl",
    "linear_orbital_response_unit.jl",
    "subspace_geometry_completion_unit.jl",
    "linear_orbital_runtime_unit.jl",
    "orthogonal_geometry_analytic_unit.jl",
    "berry_geometry_backend_runtime_unit.jl",
    "berry_multipole_dc_unit.jl",
    "berry_multipole_runtime_unit.jl",
    "berry_geometry_fourier_unit.jl",
    "berry_multipole_periodic_unit.jl",
    "berry_multipole_dirac_unit.jl",
    "berry_geometry_multiband_unit.jl",
    "task_configuration_unit.jl",
    "task_input_unit.jl",
    "task_input_energy_axes_unit.jl",
    "task_input_overrides_unit.jl",
    "scientific_publication_unit.jl",
    "automatic_band_path_unit.jl",
    "jc_zero_energy_unit.jl",
    "numerics_unit.jl",
    "third_order_unit.jl",
    "third_order_runtime_unit.jl",
    "release_smoke_unit.jl",
    "mpi_runtime_environment_unit.jl",
    "synthetic_runtime_fixture_unit.jl",
    "shared_interpolation_unit.jl",
    "shared_input_contract_unit.jl",
    "prepared_cleanup_unit.jl",
    "documented_examples_unit.jl",
    "architecture_unit.jl",
    "architecture_contracts_unit.jl",
    "api_snapshot_unit.jl",
    "packed_construction_evidence_unit.jl",
    "target_subspace_persistence_unit.jl",
    "band_public_schema_unit.jl",
    "storage_schema_compatibility_unit.jl",
    "band_structure_unit.jl",
    "tb_detection_compatibility_boundary_unit.jl",
    "symmetrization_unit.jl",
    "wannierization_config_architecture_unit.jl",
    "representation_compatibility_unit.jl",
    "projection_representation_models_unit.jl",
    "projection_representation_group_algebra_unit.jl",
    "projection_representation_corepresentation_unit.jl",
    "projection_representation_intertwiner_unit.jl",
    "projection_character_reduction_unit.jl",
    "projection_representation_search_unit.jl",
    "projection_representation_materialization_unit.jl",
    "wannier_operator_file_protocol_unit.jl",
    "independent_schema_versions_unit.jl",
    "magnetic_wannierization_unit.jl",
    "gauge_aware_symmetrization_unit.jl",
    "wannier_center_replica_policy_unit.jl",
    "packed_spin_fourier_unit.jl",
    "task_registry_unit.jl",
    "berry_external_hct_unit.jl",
    "injection_spin_current_unit.jl",
    "shift_spin_current_unit.jl",
    "spin_hall_conductivity_unit.jl",
    "zeeman_interband_unit.jl",
    "mixed_fourier_unit.jl",
    "mixed_position_component_pack_unit.jl",
    "wannier_center_convention_unit.jl",
    "projector_covariant_full_unit.jl",
    "projector_registered_paths_unit.jl",
    "result_writer_precision_unit.jl",
    "fourier_execution_plan_unit.jl",
    "source_gauge_pruning_unit.jl",
    "transition_optimization_unit.jl",
    "evidence_hashing_unit.jl",
    "license_metadata_unit.jl",
    "release_whitelist_unit.jl",
    "response_symmetry_catalog_unit.jl",
    "source_documentation_audit_unit.jl",
    "optical_momentum_overlap_unit.jl",
    "precompile_contract_guards_unit.jl",
    SCIENTIFIC_REPAIR_FAST_TEST_FILES...,
)

# Ordered groups in FAST_TEST_FILES that share module/fixture definitions across files
# and must stay co-located in order when sharding Fast concurrently.
const FAST_SHARD_COUPLED_GROUPS = (
    (
        "orthogonal_geometry_analytic_unit.jl",
        "berry_geometry_backend_runtime_unit.jl",
        "berry_multipole_dc_unit.jl",
        "berry_multipole_runtime_unit.jl",
        "berry_geometry_fourier_unit.jl",
        "berry_multipole_periodic_unit.jl",
        "berry_multipole_dirac_unit.jl",
        "berry_geometry_multiband_unit.jl",
    ),
    (
        "nonorthogonal_localized_unit.jl",
        "nonorthogonal_io_runtime_unit.jl",
        "nonorthogonal_spin_convention_unit.jl",
        "nonorthogonal_spin_charge_unit.jl",
    ),
    ("wannier_center_convention_unit.jl", "projector_covariant_full_unit.jl"),
)

# Relative scheduling weights (seconds on baseline M-series profile) used only for
# deterministic LPT bin-packing of concurrent Fast shards; default weight is 1.0.
const FAST_SHARD_WEIGHTS = Dict{String, Float64}(
    "response_band_selection_unit.jl" => 58.0,
    "symmetrization_unit.jl" => 51.0,
    "geometry_options_unit.jl" => 46.0,
    "task_input_unit.jl" => 43.1,
    "native_low_dimensional_capabilities_unit.jl" => 38.2,
    "nonorthogonal_localized_unit.jl" => 33.4,
    "nonorthogonal_io_runtime_unit.jl" => 26.8,
    "response_adaptive_consumers_unit.jl" => 22.0,
    "native_low_dimensional_unit.jl" => 20.4,
    "berry_multipole_runtime_unit.jl" => 19.4,
    "berry_geometry_backend_runtime_unit.jl" => 17.4,
    "native_low_dimensional_third_order_unit.jl" => 15.8,
    "response_consumers_unit.jl" => 15.5,
    "projector_registered_paths_unit.jl" => 15.5,
    "state_group_response_unit.jl" => 15.4,
    "shared_input_contract_unit.jl" => 14.9,
    "prepared_cleanup_unit.jl" => 14.1,
    "shared_interpolation_unit.jl" => 13.8,
    "native_model_inputs_unit.jl" => 13.2,
    "jerk_band_selection_unit.jl" => 13.0,
    "response_integration_unit.jl" => 13.0,
    "wannier_center_convention_unit.jl" => 12.4,
    "orthogonal_geometry_analytic_unit.jl" => 12.0,
    "third_order_unit.jl" => 12.0,
    "band_public_schema_unit.jl" => 11.1,
    "representation_compatibility_unit.jl" => 11.0,
    "band_structure_unit.jl" => 10.4,
    "berry_geometry_fourier_unit.jl" => 9.0,
    "berry_multipole_dc_unit.jl" => 8.0,
    "berry_multipole_periodic_unit.jl" => 8.0,
    "berry_multipole_dirac_unit.jl" => 7.5,
    "nonorthogonal_spin_charge_unit.jl" => 8.0,
    "nonorthogonal_spin_convention_unit.jl" => 7.5,
    "projector_covariant_full_unit.jl" => 8.0,
    "parameter_contract_adjustments_unit.jl" => 8.5,
    "parameter_compatibility_closure_unit.jl" => 8.0,
    "linear_orbital_runtime_unit.jl" => 7.5,
    "third_order_runtime_unit.jl" => 7.5,
    "second_harmonic_unit.jl" => 7.0,
    "cell_image_causal_shg_unit.jl" => 7.0,
    "intrinsic_hall_real_occupation_unit.jl" => 6.5,
    "response_local_density_unit.jl" => 6.5,
)

# Authoritative Full-only inventory partitioned cleanly across FULL_TEST_SHARDS below.
const FULL_ONLY_TEST_FILES = (
    "ordinary_io_call_boundary_unit.jl",
    "operator_bundle_runtime_unit.jl",
    "band_public_downstream_unit.jl",
    "vasp_paw_matrix_elements_unit.jl",
    "qe_paw_matrix_elements_unit.jl",
    "wannier_uiu_generation_unit.jl",
    "wannier_hamiltonian_operator_generation_unit.jl",
    "spectral_block_route_unit.jl",
    "workflow_task_input_unit.jl",
    "per_task_execution_unit.jl",
    "paired_photon_momentum_unit.jl",
    "mdrs_runtime_unit.jl",
    "finite_domain_runtime_unit.jl",
    "native_model_symmetry_unit.jl",
    "native_model_symmetry_admission_unit.jl",
    "native_model_symmetry_format1_unit.jl",
    "native_model_symmetry_hotpath_unit.jl",
    "native_model_symmetry_regressions_unit.jl",
    "native_model_responses_unit.jl",
    "native_model_region_unit.jl",
    "parallelogram_region_unit.jl",
    "parallelepiped_region_unit.jl",
    "fermi_vector_contract_unit.jl",
    "linear_orbital_parallel_unit.jl",
    "third_order_parallel_unit.jl",
    "per_task_symmetry_unit.jl",
    "per_task_parallel_unit.jl",
    "documented_examples_full_unit.jl",
    "symmetrization_extension_lifecycle_unit.jl",
    "response_symmetry_group_reporting_unit.jl",
    "response_symmetry_unit.jl",
    "test_diamond_decoupling.jl",
    "test_fast_wannier_engine.jl",
    "wannierization_unit.jl",
    "wannierization_construction_solver_unit.jl",
    "storage_schema_fresh_process_unit.jl",
    "paw_scdm_initialization_unit.jl",
    "wannier_gauge_chain_unit.jl",
    "projection_representation_persistence_unit.jl",
    "qe_paw_coefficient_sewing_unit.jl",
    "augmentation_aware_sewing_unit.jl",
    "diagnostic_augmentation_sewing_unit.jl",
    "diagnostic_symmetry_construction_unit.jl",
    "vasp_paw_spn_unit.jl",
    "wannierization_standard_export_unit.jl",
    "wannier_operator_profiles_unit.jl",
    "operator_task_selection_unit.jl",
    "tb_symmetry_qualification_unit.jl",
    "tb_status_contract_unit.jl",
    "ordinary_posthoc_tb_qualification_unit.jl",
    "photon_drag_blas_unit.jl",
    "frequency_contraction_prototype_unit.jl",
    "response_exact_optimization_unit.jl",
    "generalized_derivative_gemm_unit.jl",
    "wannierization_fresh_process_unit.jl",
    "vasp_paw_thread_determinism_unit.jl",
    "qe_paw_coefficient_sewing_thread_determinism_unit.jl",
    "qe_paw_matrix_elements_thread_determinism_unit.jl",
    "wannier_hamiltonian_operator_thread_determinism_unit.jl",
    "augmentation_aware_sewing_thread_determinism_unit.jl",
)

const FULL_TEST_SHARDS = (
    (
        "interfaces-and-symmetry",
        (
            # Each lifecycle case already owns a fresh isolated Julia process.
            # Run these before the parent retains compiled public-example state.
            "test_diamond_decoupling.jl",
            "symmetrization_extension_lifecycle_unit.jl",
            "linear_orbital_parallel_unit.jl",
            "third_order_parallel_unit.jl",
            "per_task_symmetry_unit.jl",
            "per_task_parallel_unit.jl",
            "documented_examples_full_unit.jl",
            "response_symmetry_group_reporting_unit.jl",
            "response_symmetry_unit.jl",
            "workflow_task_input_unit.jl",
            "per_task_execution_unit.jl",
            "paired_photon_momentum_unit.jl",
            "mdrs_runtime_unit.jl",
        ),
    ),
    (
        "wannier-core",
        (
            "test_fast_wannier_engine.jl",
            "wannierization_unit.jl",
            "wannierization_construction_solver_unit.jl",
            "ordinary_io_call_boundary_unit.jl",
            "band_public_downstream_unit.jl",
            "vasp_paw_matrix_elements_unit.jl",
            "qe_paw_matrix_elements_unit.jl",
            "wannier_uiu_generation_unit.jl",
            "wannier_hamiltonian_operator_generation_unit.jl",
            "spectral_block_route_unit.jl",
            "native_model_symmetry_format1_unit.jl",
            "native_model_symmetry_hotpath_unit.jl",
        ),
    ),
    (
        "scientific-contracts",
        (
            "finite_domain_runtime_unit.jl",
            "native_model_symmetry_unit.jl",
            "native_model_symmetry_admission_unit.jl",
            "native_model_responses_unit.jl",
            "native_model_region_unit.jl",
            "parallelogram_region_unit.jl",
            "parallelepiped_region_unit.jl",
            "fermi_vector_contract_unit.jl",
            "storage_schema_fresh_process_unit.jl",
            "paw_scdm_initialization_unit.jl",
            "wannier_gauge_chain_unit.jl",
            "projection_representation_persistence_unit.jl",
            "qe_paw_coefficient_sewing_unit.jl",
            "augmentation_aware_sewing_unit.jl",
            "diagnostic_augmentation_sewing_unit.jl",
            "diagnostic_symmetry_construction_unit.jl",
            "vasp_paw_spn_unit.jl",
            "wannierization_standard_export_unit.jl",
            "wannier_operator_profiles_unit.jl",
            "operator_task_selection_unit.jl",
            "tb_symmetry_qualification_unit.jl",
            "tb_status_contract_unit.jl",
            "ordinary_posthoc_tb_qualification_unit.jl",
            "photon_drag_blas_unit.jl",
            "frequency_contraction_prototype_unit.jl",
            "response_exact_optimization_unit.jl",
            "generalized_derivative_gemm_unit.jl",
        ),
    ),
    (
        "thread-determinism",
        (
            "native_model_symmetry_regressions_unit.jl",
            "operator_bundle_runtime_unit.jl",
            "wannierization_fresh_process_unit.jl",
            "vasp_paw_thread_determinism_unit.jl",
            "qe_paw_coefficient_sewing_thread_determinism_unit.jl",
            "qe_paw_matrix_elements_thread_determinism_unit.jl",
            "wannier_hamiltonian_operator_thread_determinism_unit.jl",
            "augmentation_aware_sewing_thread_determinism_unit.jl",
        ),
    ),
)

const FULL_VISUALIZATION_SHARD = "scientific-contracts"
const FULL_NUMERICAL_SCRIPTS_SHARD = "scientific-contracts"

# These two drivers preserve Full-only test sections that are mode-scoped inside
# Fast files. Their mode branches do not execute the ordinary Fast sections.
const FULL_AUXILIARY_TESTS = ((
    "scientific-contracts",
    ("band_structure_unit.jl", "mpi_runtime_compiled_modules_full_unit.jl"),
),)

const MPI_GATE_NAMES =
    ("two-rank MPI smoke", "response symmetry MPI size 1", "response symmetry MPI size 2")

const MPI_TEST_FILES = (
    "linear_orbital_parallel_unit.jl",
    "third_order_parallel_unit.jl",
    "mdrs_runtime_mpi_unit.jl",
    "per_task_parallel_unit.jl",
    "band_structure_unit.jl",
    "nonorthogonal_adaptive_mpi_unit.jl",
    "parallelogram_region_mpi_unit.jl",
    "parallelepiped_region_mpi_unit.jl",
)

# Unit files that are executed exclusively via `include(...)` from declared parent test drivers.
const INCLUDED_SUB_UNIT_TEST_FILES = (
    "active_photon_drag_insertions_unit.jl",
    "active_velocity_zero_scan_unit.jl",
    "frozen_gram_neighbor_order_unit.jl",
    "native_model_definition_unit.jl",
    "nonorthogonal_optical_cutoff_unit.jl",
    "panel_gemm_comparison_unit.jl",
    "phased_photon_overlaps_unit.jl",
    "shifted_link_columns_unit.jl",
    "source_gradient_zero_scan_unit.jl",
    "vertex_column_panels_unit.jl",
    "visualization_metadata_unit.jl",
    "working_zero_rotation_unit.jl",
)

# Explicit minimal allowlist of standalone fixture/probe/performance *_unit.jl files
# invoked on-demand rather than by the default Fast/Full/MPI CI suites.
const STANDALONE_PROBE_UNIT_TEST_FILES = (
    "current_fixture_contract_unit.jl",
    "example_fixture_admission_unit.jl",
    "packed_publication_unit.jl",
    "progress_output_fixture_admission_unit.jl",
    "runtime_input_source_unit.jl",
)

struct TestSelection
    mode::String
    shard::Union{Nothing, String}
end

function _choice(env, name::AbstractString, default::AbstractString, allowed)
    value = strip(get(env, name, default))
    value in allowed ||
        error("Invalid $(name)=$(repr(value)); expected one of $(join(repr.(allowed), ", ")).")
    return value
end

function _parse_fast_shard_spec(spec::AbstractString)
    stripped = strip(spec)
    stripped == FAST_READINESS_SHARD && return (:readiness, 0, 0)
    matched = match(r"^([1-9][0-9]*)/([1-9][0-9]*)$", stripped)
    matched === nothing && error(
        "Invalid WANNIERNLQG_FAST_SHARD=$(repr(spec)); expected $(repr(FAST_READINESS_SHARD)) or \"<index>/<count>\".",
    )
    index = parse(Int, matched.captures[1])
    count = parse(Int, matched.captures[2])
    1 <= index <= count || error(
        "Invalid WANNIERNLQG_FAST_SHARD=$(repr(spec)); shard index must satisfy 1 <= index <= count.",
    )
    return (:scientific, index, count)
end

function fast_shard_names(worker_count::Int)
    worker_count >= 2 ||
        error("fast_shard_names requires at least 2 workers (readiness + scientific).")
    scientific_count = worker_count - 1
    return (
        FAST_READINESS_SHARD,
        ntuple(index -> "$(index)/$(scientific_count)", scientific_count)...,
    )
end

function fast_shard_files(spec::AbstractString)
    kind, index, count = _parse_fast_shard_spec(spec)
    kind == :readiness && return ()
    count == 1 && return FAST_TEST_FILES
    grouped = Set{String}()
    units = Tuple{String, Vector{String}, Float64}[]
    for group in FAST_SHARD_COUPLED_GROUPS
        for file in group
            push!(grouped, file)
        end
        weight = sum(get(FAST_SHARD_WEIGHTS, file, 1.0) for file in group)
        push!(units, (first(group), collect(group), weight))
    end
    for file in FAST_TEST_FILES
        file in grouped && continue
        push!(units, (file, [file], get(FAST_SHARD_WEIGHTS, file, 1.0)))
    end
    sort!(units; by = item -> (-item[3], item[1]))
    bins = [String[] for _ in 1:count]
    loads = zeros(Float64, count)
    for (_, files, weight) in units
        target = argmin(loads)
        append!(bins[target], files)
        loads[target] += weight
    end
    return Tuple(bins[index])
end

function resolve_test_selection(env = ENV)
    for retired in ("WANNIERNLQG_TEST_LEVEL", "WANNIERNLQG_TEST_MPI")
        haskey(env, retired) &&
            error("$(retired) is retired; use WANNIERNLQG_TEST_MODE and WANNIERNLQG_TEST_SHARD.")
    end

    mode = _choice(env, "WANNIERNLQG_TEST_MODE", "fast", TEST_MODES)
    has_shard = haskey(env, "WANNIERNLQG_TEST_SHARD")
    has_fast_shard = haskey(env, "WANNIERNLQG_FAST_SHARD")
    if mode == "full-shard"
        has_fast_shard && error("WANNIERNLQG_FAST_SHARD is valid only in fast mode.")
        has_shard || error("WANNIERNLQG_TEST_MODE=full-shard requires WANNIERNLQG_TEST_SHARD.")
        shard = _choice(env, "WANNIERNLQG_TEST_SHARD", "", full_shard_names())
        return TestSelection(mode, shard)
    end
    has_shard && error("WANNIERNLQG_TEST_SHARD is valid only in full-shard mode.")
    if mode == "fast" && has_fast_shard
        fast_shard = strip(env["WANNIERNLQG_FAST_SHARD"])
        _parse_fast_shard_spec(fast_shard)
        return TestSelection(mode, String(fast_shard))
    end
    has_fast_shard && error("WANNIERNLQG_FAST_SHARD is valid only in fast mode.")
    return TestSelection(mode, nothing)
end

full_shard_names() = Tuple(first(entry) for entry in FULL_TEST_SHARDS)

function full_shard_files(name::AbstractString)
    for (shard, files) in FULL_TEST_SHARDS
        shard == name && return files
    end
    error("Unknown Full shard $(repr(name)); expected one of $(join(full_shard_names(), ", ")).")
end

function full_shard_auxiliary_files(name::AbstractString)
    for (shard, files) in FULL_AUXILIARY_TESTS
        shard == name && return files
    end
    name in full_shard_names() || error(
        "Unknown Full shard $(repr(name)); expected one of $(join(full_shard_names(), ", ")).",
    )
    return ()
end

function validate_ci_test_plan()
    length(unique(FAST_TEST_FILES)) == length(FAST_TEST_FILES) ||
        error("Fast test inventory contains duplicates.")
    length(unique(CI_CONTRACT_TEST_FILES)) == length(CI_CONTRACT_TEST_FILES) ||
        error("CI contract test inventory contains duplicates.")
    length(unique(FULL_ONLY_TEST_FILES)) == length(FULL_ONLY_TEST_FILES) ||
        error("Full-only test inventory contains duplicates.")
    length(unique(MPI_TEST_FILES)) == length(MPI_TEST_FILES) ||
        error("MPI test inventory contains duplicates.")
    length(unique(full_shard_names())) == length(FULL_TEST_SHARDS) ||
        error("Full shard names are not unique.")

    fast_set = Set(FAST_TEST_FILES)
    ci_set = Set(CI_CONTRACT_TEST_FILES)
    full_set = Set(FULL_ONLY_TEST_FILES)
    isempty(intersect(fast_set, ci_set)) ||
        error("CI contract tests overlap the Fast scientific inventory.")
    isempty(intersect(fast_set, full_set)) ||
        error("Fast and Full-only test inventories must be disjoint.")
    isempty(intersect(full_set, ci_set)) ||
        error("CI contract tests overlap the Full-only inventory.")

    flattened = reduce(vcat, [collect(files) for (_, files) in FULL_TEST_SHARDS])
    length(flattened) == length(unique(flattened)) || error("Full shard intersection is not empty.")
    Set(flattened) == full_set ||
        error("Full shard union differs from the declared Full-only inventory.")

    coupled_seen = Set{String}()
    for group in FAST_SHARD_COUPLED_GROUPS
        isempty(group) && error("Empty coupled Fast shard group is not allowed.")
        for file in group
            file in fast_set || error("Coupled Fast shard group references non-Fast file: $(file)")
            file in coupled_seen && error("Coupled Fast shard groups overlap on file: $(file)")
            push!(coupled_seen, file)
        end
    end
    for shard_count in (2, 3, 4, 5, 6)
        packed = reduce(
            vcat,
            [collect(fast_shard_files("$(idx)/$(shard_count)")) for idx in 1:shard_count],
        )
        length(packed) == length(unique(packed)) ||
            error("Fast shard partition $(shard_count) contains duplicates.")
        Set(packed) == fast_set ||
            error("Fast shard partition $(shard_count) does not match FAST_TEST_FILES.")
    end

    all_declared = union(
        fast_set,
        ci_set,
        full_set,
        Set(MPI_TEST_FILES),
        reduce(union, (Set(files) for (_, files) in FULL_AUXILIARY_TESTS); init = Set{String}()),
    )
    for file in all_declared
        isfile(joinpath(@__DIR__, file)) ||
            error("Declared test file is missing from test/: $(file)")
    end
    disk_unit_files = filter(name -> endswith(name, "_unit.jl"), readdir(@__DIR__))
    _validate_disk_unit_test_inventory(disk_unit_files, all_declared)

    FULL_VISUALIZATION_SHARD in full_shard_names() ||
        error("Visualization suite is not assigned to a Full shard.")
    FULL_NUMERICAL_SCRIPTS_SHARD in full_shard_names() ||
        error("Full readiness/numerical scripts are not assigned to a Full shard.")
    Set(full_shard_auxiliary_files("scientific-contracts")) ==
    Set(("band_structure_unit.jl", "mpi_runtime_compiled_modules_full_unit.jl")) ||
        error("Mode-scoped Full tests are not assigned exactly once.")
    validate_scientific_repair_fast_coverage()
    return true
end

"""Reject unregistered `test/*_unit.jl` orphan files and stale or overlapping allowlist entries."""
function _validate_disk_unit_test_inventory(
    disk_unit_files::AbstractVector{<:AbstractString},
    declared_top_level::AbstractSet{String},
)
    length(unique(INCLUDED_SUB_UNIT_TEST_FILES)) == length(INCLUDED_SUB_UNIT_TEST_FILES) ||
        error("INCLUDED_SUB_UNIT_TEST_FILES contains duplicates.")
    length(unique(STANDALONE_PROBE_UNIT_TEST_FILES)) == length(STANDALONE_PROBE_UNIT_TEST_FILES) ||
        error("STANDALONE_PROBE_UNIT_TEST_FILES contains duplicates.")
    included_set = Set(INCLUDED_SUB_UNIT_TEST_FILES)
    probe_set = Set(STANDALONE_PROBE_UNIT_TEST_FILES)
    isempty(intersect(included_set, probe_set)) ||
        error("INCLUDED_SUB_UNIT_TEST_FILES and STANDALONE_PROBE_UNIT_TEST_FILES overlap.")
    isempty(intersect(declared_top_level, included_set)) ||
        error("Included sub-unit files overlap top-level declared CITestPlan lists.")
    isempty(intersect(declared_top_level, probe_set)) ||
        error("Standalone probe files overlap top-level declared CITestPlan lists.")
    disk_set = Set(String.(disk_unit_files))
    for file in union(included_set, probe_set)
        file in disk_set ||
            error("Allowlisted non-top-level unit file is missing from test/: $(file)")
    end
    known = union(declared_top_level, included_set, probe_set)
    orphans = sort(collect(setdiff(disk_set, known)))
    isempty(orphans) || error(
        "Unregistered test/*_unit.jl file(s) not declared in CITestPlan: $(join(orphans, ", "))",
    )
    return true
end

"""Require each focused scientific repair regression to be in the ordinary Fast inventory once."""
function validate_scientific_repair_fast_coverage(files = FAST_TEST_FILES)
    for name in SCIENTIFIC_REPAIR_FAST_TEST_FILES
        count(==(name), files) == 1 ||
            error("Scientific repair regression missing or duplicated: $(name)")
    end
    return true
end

end
