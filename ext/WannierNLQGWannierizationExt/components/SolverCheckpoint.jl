module SolverCheckpoint

import HDF5
import LinearAlgebra: I, norm, rank
import MPI
import WannierNLQG.Core:
    ScientificDataOwner, scientific_data_generation, validate_ordinary_construction_policy
import WannierNLQG.IO:
    WannierCHK,
    WannierMMN,
    read_hdf5_attribute_value,
    scientific_definition_stream,
    scientific_file_state,
    scientific_input_definition_bytes,
    scientific_input_reference_reader,
    with_scientific_file_publication,
    with_scientific_source,
    write_scientific_file_publication
import WannierNLQG.SymmetryFoundation: BandRepresentation, WannierSymmetryPlan
import WannierNLQG.Wannierization:
    COMPLETED,
    COMPLETED_WITH_WARNINGS,
    INVALID_INPUT,
    IN_PROGRESS_CHECKPOINT,
    IO_FAILURE,
    LOCALIZATION_FAILED,
    MAX_ITERATIONS,
    REPRESENTATION_INCOMPATIBLE,
    REPRESENTATION_VALIDATION_UNDETERMINED,
    RepresentationCompatibilityReport,
    SINGULAR_LOCALIZATION,
    WANNIERIZATION_ELIGIBILITY_SUMMARY_KEYS,
    WannierInitializationKPointDiagnostic,
    WannierInitializationReport,
    WannierizationArtifacts,
    WannierizationConfig,
    WannierizationDiagnostic,
    WannierizationFiniteDifferenceStencil,
    WannierizationIteration,
    WannierizationIterationDiagnostics,
    WannierizationOptimizerState,
    WannierizationRestartState,
    WannierizationResult,
    WannierizationStatus,
    not_evaluated_wannierization_eligibility,
    wannierization_eligibility_summary
import ..WannierizationInternalSupport:
    atomic_hdf5_write,
    read_string_dictionary,
    read_tb_symmetry_qualification_group,
    required_attribute,
    validate_persisted_authority_key,
    write_generation_environment,
    write_string_dictionary,
    write_tb_symmetry_qualification_group
import ..PAWMatrixElements:
    TARGET_LEAKAGE_WEIGHT_FORMULA_DEFINITION, TARGET_LEAKAGE_WEIGHT_SEMANTICS

include("../hdf5/TerminalSnapshotHelpers.jl")
include("../hdf5/Writer.jl")
include("../hdf5/Reader.jl")

# Stable, non-private names form the only cross-component terminal snapshot surface.
const checkpoint_stopping_reason = _checkpoint_stopping_reason
const finite_difference_weights = _finite_difference_weights
const projector_covariance_tolerance = _projector_covariance_tolerance
const validate_persisted_target_subspace_contract = _validate_persisted_target_subspace_contract
const wannierization_production_eligible = _wannierization_production_eligible
const wannierization_scoped_production_eligible = _wannierization_scoped_production_eligible
const wannierization_result_is_finite = _wannierization_result_is_finite

const SOLVER_CHECKPOINT_INTEGRATION_API = (
    :checkpoint_stopping_reason,
    :write_checkpoint_definition,
    :checkpoint_definition_stream,
    :agree_terminal_checkpoint_definition,
    :agree_scientific_definition_stream,
    :finite_difference_weights,
    :projector_covariance_tolerance,
    :validate_persisted_target_subspace_contract,
    :wannierization_production_eligible,
    :wannierization_scoped_production_eligible,
    :wannierization_result_is_finite,
    :evaluate_full_3d_wannier_spreads,
    :read_wannierization_checkpoint_hdf5,
    :adopt_wannierization_checkpoint_hdf5,
    :read_checkpoint_publication,
    :write_wannierization_checkpoint_hdf5,
)

const SOLVER_CHECKPOINT_TEST_API = (:_finite_difference_weights, :_projector_covariance_tolerance)

for name in SOLVER_CHECKPOINT_INTEGRATION_API
    @eval export $name
end

end
