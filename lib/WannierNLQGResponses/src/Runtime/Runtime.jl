module Runtime

using Dates
using LinearAlgebra
using Printf
using SHA
import ..Core.ESKernel: WorkspacePlanning
using ..Core
import ..Core: native_physical_dimension, complete_native_reference_lattice
using ..IO
import ..IO: WannierNNKPProjection
import ..IO: _read_task_input_fourier_record, read_wannier_tb_lattice
import ..IO: spectral_response_source_digest
import ..IO: _read_wannier_tb_centers
import ..IO: _load_operator_bundle_extension!, _response_symmetry_json_read
import ..IO: _probe_openmx_localized_header, _probe_abacus_localized_metadata
import ..IO: write_photon_momentum_path_record
using ..MatrixElements
using ..Responses
import ..WannierProjection
import ..WannierProjection: read_wannier_win
import ..SymmetryFoundation
import ..Responses: HarmonicFrequencyPolicy, _compute_conventional_shift_current_selected_kernel!
import ..SymmetryFoundation: activate_symmetry_foundation_backend!
using ..SymmetryFoundation:
    response_symmetry_group_report, CrystalStructure, high_symmetry_band_path, read_poscar_structure
import ..MatrixElements:
    MatrixElementDirectionRequirements,
    ScientificDomainDegeneracyError,
    matrix_element_axis_required,
    matrix_element_pair_required,
    require_matrix_element_axes,
    require_matrix_element_pairs

# The standalone response package owns these ports; the compatibility facade binds them.
const _PRODUCER_PACKAGE = Ref{Module}(parentmodule(@__MODULE__))
const _WORKFLOW_INPUT_RESOLVER = Ref{Any}(nothing)
const _WORKFLOW_TEMPLATE_WRITER = Ref{Any}(nothing)

"""Select the package whose identity is recorded by response output."""
_set_producer_package!(mod::Module) = (_PRODUCER_PACKAGE[] = mod; nothing)

"""Register the top-level workflow parser and template writer without a branch dependency."""
function _set_workflow_input_handlers!(resolver, template_writer)
    _WORKFLOW_INPUT_RESOLVER[] = resolver
    _WORKFLOW_TEMPLATE_WRITER[] = template_writer
    return nothing
end

include("Environment.jl")
include("QualificationTypes.jl")
include("ThirdOrderConfiguration.jl")
include("BerryMultipoleConfiguration.jl")
include("SpinHallConfiguration.jl")
include("IntegrationAlgorithms.jl")
include("Planning/PhotonMomentumPath.jl")
include("Config.jl")
include("Planning/TaskRegistry.jl")
include("Validation.jl")
include("TaskConfiguration.jl")
include("BerryMultipoleTaskConfiguration.jl")
include("SpinHallTaskConfiguration.jl")
include("MPI.jl")
include("Progress.jl")
include("ResponseSymmetryRuntime.jl")
include("ResultFilenames.jl")
include("Paths.jl")
include("SpinSetup.jl")
include("ResponseSetup.jl")
include("ReplicaPreparation.jl")
include("BundleKLoop.jl")
include("OperatorBundleSetup.jl")
include("ResponseQualification.jl")
include("Execution/KPathDriver.jl")
include("Execution/BandStructureKernel.jl")
include("BandStructure.jl")
include("Dispatch.jl")
include("NativeModelRuntime.jl")
include("NativeResponseSymmetryRuntime.jl")
include("BandTaskInput.jl")
include("TaskInput.jl")
export TaskInputResolution,
    read_task_input,
    resolve_task_input,
    explain_task_input,
    write_task_input_template,
    init_template,
    list_tasks,
    write_task_input_resolution,
    run_task_input
export PointOrbitalSymmetryOperation, write_native_response_symmetry

export ACTIVE_PROGRESS,
    BUNDLE_HAS_MPI,
    BUNDLE_MPI_CONTEXT,
    BundleFamilyCounter,
    CONVENTIONAL_GEOMETRY_HAS_MPI,
    CONVENTIONAL_GEOMETRY_MPI_CONTEXT,
    CONVENTIONAL_SC_HAS_MPI,
    CONVENTIONAL_SC_MPI_CONTEXT,
    FOURIER_CAPABILITY_LABELS,
    FOURIER_MEMORY_SAFETY_FACTOR,
    FourierExecutionPlan,
    FourierOffsetSignature,
    FusedBundleRunResult,
    GEOMETRIC_LOOP_HAS_MPI,
    GEOMETRIC_LOOP_MPI_CONTEXT,
    INJECTION_CURRENT_HAS_MPI,
    INJECTION_CURRENT_MPI_CONTEXT,
    IntegralTaskAccumulator,
    KSliceTaskAccumulator,
    LEGACY_FOURIER_CONFIGURATION_ENV,
    MPIExecutionContext,
    MPI_BUNDLE_ACTIVE,
    MPI_RANK_ENV_KEYS,
    MPI_SIZE_ENV_KEYS,
    NormalizedRunControls,
    PROJECTOR_HAS_MPI,
    PROJECTOR_MPI_CONTEXT,
    PhotonDragTransitionScreenWorkspace,
    ProgressContext,
    ResponseComponentPlan,
    ResponseQualificationResult,
    ResponseSymmetryExecutionPlan,
    ResponseTensorSymmetryPlan,
    RunContext,
    RunResult,
    SeedInputPaths,
    EffectiveTaskConfig,
    NormalizedTaskSpec,
    TaskConfig,
    TaskSpec,
    Numerics,
    JerkParameters,
    THGParameters,
    TensorComponents,
    ModelInput,
    RealSpaceTBInput,
    AnalyticKInput,
    BZMesh,
    KRegion,
    KSlice,
    KPath,
    automatic_kpath,
    AbstractIntegrationAlgorithm,
    UniformIntegration,
    HAdaptiveCubature,
    IntegrationDomain,
    IntegrationDomain2D,
    ResponseIntegralResult,
    integrate_response,
    ExecutionOptions,
    OutputOptions,
    OpticalParameters,
    SeparateRelaxation,
    IntrinsicHallParameters,
    BerryMultipoleParameters,
    SpinHallParameters,
    ACSpinHallParameters,
    LinearTransportParameters,
    LinearOpticalResponseParameters,
    OrbitalMagnetizationParameters,
    SHGParameters,
    FiniteQOpticalParameters,
    GeometryParameters,
    BandParameters,
    BandSelection,
    TensorComponent,
    FullTensor,
    KSliceSelection,
    compile_task_config,
    compile_task_configs,
    task_parameter_summary,
    TransitionScreenWorkspace,
    bundle_debug_log,
    bundle_matrix_element_plan,
    bundle_matrix_families,
    bundle_mpi_barrier,
    bundle_mpi_comm_rank,
    bundle_mpi_comm_size,
    bundle_mpi_comm_world,
    bundle_mpi_finalize,
    bundle_mpi_initialize,
    bundle_mpi_reduce_sum,
    canonical_calculation_name,
    canonical_method_name,
    canonical_quantity_name,
    checksum_file,
    conventional_debug_log,
    conventional_geometry_debug_log,
    conventional_geometry_mpi_comm_rank,
    conventional_geometry_mpi_comm_size,
    conventional_geometry_mpi_comm_world,
    conventional_geometry_mpi_finalize,
    conventional_geometry_mpi_initialize,
    conventional_geometry_mpi_reduce_sum,
    conventional_sc_mpi_comm_rank,
    conventional_sc_mpi_comm_size,
    conventional_sc_mpi_comm_world,
    conventional_sc_mpi_finalize,
    conventional_sc_mpi_initialize,
    conventional_sc_mpi_reduce_sum,
    default_case_root,
    default_model_file,
    default_output_root,
    default_system_name,
    env_float,
    env_int,
    env_value,
    expected_cidx_rank,
    format_seconds,
    build_fourier_execution_plan,
    fourier_execution_summary,
    fourier_is_central_offset,
    fourier_offset_memory_estimate,
    fourier_offset_string,
    fourier_push_axis_offsets!,
    fourier_push_second_offsets!,
    fourier_rank_load,
    fourier_reduced_offset_plan,
    fourier_task_offset_graph,
    fourier_task_offset_signatures,
    fourier_task_signature,
    fourier_timing_enabled,
    fourier_union_capabilities,
    fourier_union_offset_summary,
    geometric_loop_debug_log,
    geometric_loop_mpi_comm_rank,
    geometric_loop_mpi_comm_size,
    geometric_loop_mpi_comm_world,
    geometric_loop_mpi_finalize,
    geometric_loop_mpi_initialize,
    geometric_loop_mpi_reduce_sum,
    infer_single_supported_method,
    injection_current_debug_log,
    injection_current_mpi_comm_rank,
    injection_current_mpi_comm_size,
    injection_current_mpi_comm_world,
    injection_current_mpi_finalize,
    injection_current_mpi_initialize,
    injection_current_mpi_reduce_sum,
    is_band_resolved_real_kslice_quantity,
    is_interband_quantum_geometry_quantity,
    is_mixed_rank_integral_current_bundle,
    is_orbital_interband_quantum_geometry_quantity,
    is_rank2_real_only_kslice_quantity,
    is_rank3_target_group_real_kslice_quantity,
    is_rank4_target_group_real_kslice_quantity,
    is_real_only_kslice_quantity,
    is_target_group_real_kslice_quantity,
    is_zeeman_interband_quantum_geometry_quantity,
    load_mpi_or_error,
    load_spin_real_space,
    load_spin_velocity_real_space,
    make_mpi_context,
    make_photon_drag_transition_screen_workspace,
    make_response_component_plan,
    make_transition_screen_workspace,
    maybe_load_spin_from_config,
    maybe_load_spin_velocity_from_context,
    metadata_display_path,
    metadata_numerics_entries,
    metadata_photon_energy_values,
    metadata_section,
    metadata_value,
    method_list_text,
    mpi_benchmark_finalize!,
    mpi_bundle_finish!,
    mpi_bundle_start!,
    mpi_context_comm_rank,
    mpi_context_comm_size,
    mpi_context_comm_world,
    mpi_context_debug_log,
    mpi_context_finalize!,
    mpi_context_force_finalize!,
    mpi_context_initialize!,
    mpi_context_log_rank,
    mpi_context_reduce_sum,
    mpi_env_truthy,
    mpi_is_root_process,
    mpi_launcher_requested,
    mpi_log_all_ranks,
    mpi_process_rank,
    mpi_process_size,
    mpi_ranked_debug_log,
    nonzero_photon_momentum,
    normalize_calculation,
    normalize_method,
    normalize_quantity,
    normalize_requested_task_tuple,
    normalize_task_specs,
    normalized_fourier_backend,
    parse_bool_env,
    prepare_run_context,
    progress_append_text!,
    progress_bar,
    progress_clear!,
    progress_compact_seconds,
    progress_debug_event,
    progress_display_path,
    progress_elapsed,
    progress_emit_lines!,
    progress_emit_text!,
    progress_float_capture,
    progress_format_number,
    progress_fourier_backend!,
    progress_hms,
    progress_int_capture,
    progress_json_escape,
    progress_json_value,
    progress_k_mesh_label,
    progress_kloop_end_text,
    progress_kloop_start_text,
    progress_kloop_text,
    progress_kv_line,
    progress_lattice_line,
    progress_message_body,
    progress_notice!,
    progress_numerics_lines,
    progress_output_names,
    progress_photon_energy_summary,
    progress_reciprocal_lattice,
    progress_record_debug_message!,
    progress_response_symmetry!,
    progress_run_control_lines,
    progress_run_done!,
    progress_run_failed!,
    progress_short_text,
    progress_should_record_text,
    progress_spec_family_label,
    progress_stage_from_message,
    progress_stage_key,
    progress_start!,
    progress_store_stage_seconds!,
    progress_string_capture,
    progress_system_lines,
    progress_system_summary!,
    progress_task_done!,
    progress_task_start!,
    progress_task_table_lines,
    progress_text_line,
    progress_timestamp,
    progress_timing_lines,
    progress_total_k,
    progress_verbosity_symbol,
    progress_write_header!,
    progress_write_jsonl_event!,
    prepare_response_symmetry_execution_plan,
    response_symmetry_kmesh_orbits,
    validate_response_integrand_covariance,
    validate_response_full_grid_consistency,
    projector_debug_log,
    projector_mpi_comm_rank,
    projector_mpi_comm_size,
    projector_mpi_comm_world,
    projector_mpi_finalize,
    projector_mpi_initialize,
    projector_mpi_reduce_sum,
    resolve_case_root,
    resolve_path,
    result_filename,
    result_method_suffix,
    result_observable_suffix,
    result_output_path,
    run,
    run_task_bundle_fused!,
    runtime_notice,
    select_task,
    supported_methods,
    task_label,
    tensor_axis_limits,
    unified_root,
    validate_config,
    validate_config_cartesian_indices,
    validate_fourier_configuration,
    validate_fourier_factor,
    validate_k_mesh_for_calculation,
    write_fourier_timing,
    write_metadata

end
