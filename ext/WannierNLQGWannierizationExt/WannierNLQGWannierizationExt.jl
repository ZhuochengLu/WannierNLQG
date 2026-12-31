module WannierNLQGWannierizationExt

include("components/WannierizationInternalSupport.jl")

include("components/RepresentationPreparation.jl")
include("components/ProjectionSearch.jl")
include("components/PAWMatrixElements.jl")
include("components/SolverCheckpoint.jl")
include("components/FastWannierEngine.jl")
include("components/OperatorExport.jl")
include("components/WorkflowOrchestration.jl")

const ENTRYPOINT_OWNERS = Dict{Symbol, Module}(
    :native_qe_wannier_metadata => RepresentationPreparation,
    :native_vasp_wannier_metadata => RepresentationPreparation,
    :construct_wannier_functions => WorkflowOrchestration,
    :construct_wannier_functions_fast => FastWannierEngine,
    :construct_wannier_functions_with_native_inputs => WorkflowOrchestration,
    :prepare_band_representation => WorkflowOrchestration,
    :prepare_wannier_operator_target_contract => WorkflowOrchestration,
    :prepare_paw_scdm_input_artifact => PAWMatrixElements,
    :read_paw_scdm_input_artifact => PAWMatrixElements,
    :generate_wannier_amn => RepresentationPreparation,
    :generate_vasp_paw_matrix_elements => PAWMatrixElements,
    :generate_vasp_paw_spn => PAWMatrixElements,
    :generate_qe_paw_spn => PAWMatrixElements,
    :read_vasp_paw_spn_provenance => PAWMatrixElements,
    :read_qe_paw_spn_provenance => PAWMatrixElements,
    :generate_qe_paw_matrix_elements => PAWMatrixElements,
    :generate_wannier_uiu => PAWMatrixElements,
    :prepare_full_uiu_derivative_operator_bundle => OperatorExport,
    :generate_wannier_uhu => OperatorExport,
    :generate_wannier_shu => OperatorExport,
    :generate_wannier_siu => OperatorExport,
    :read_wannierization_checkpoint_hdf5 => SolverCheckpoint,
    :adopt_wannierization_checkpoint_hdf5 => SolverCheckpoint,
    :write_wannierization_checkpoint_hdf5 => SolverCheckpoint,
    :evaluate_full_3d_wannier_spreads => SolverCheckpoint,
    :build_wannier_tight_binding_model => OperatorExport,
    :AuthoritativeBandHamiltonian => OperatorExport,
    :authoritative_band_hamiltonian => OperatorExport,
    :qualify_exported_wannierization_tb => OperatorExport,
    :diagnose_wannier_gauge_chain => OperatorExport,
    :search_projection_representations => ProjectionSearch,
    :read_projection_representation_search_hdf5 => ProjectionSearch,
    :write_projection_representation_search_hdf5 => ProjectionSearch,
    :materialize_projection_basis => ProjectionSearch,
    :materialize_symmetry_adapted_wannierization_config => ProjectionSearch,
    :sha256_file => WannierizationInternalSupport,
    :validate_band_representation_compatibility => RepresentationPreparation,
)

const TEST_ENTRYPOINT_OWNERS = Dict{Symbol, Module}(
    :_publish_native_input_views => WorkflowOrchestration,
    :_adopt_native_input_views => WorkflowOrchestration,
    :_native_input_reuse_phase => WorkflowOrchestration,
    :_validate_native_input_view_lifetimes => WorkflowOrchestration,
    :_complete_window_indices => WannierizationInternalSupport,
    :_hungarian_maximum_assignment => WannierizationInternalSupport,
    :_target_representation => WannierizationInternalSupport,
    :_block_alignment_unitary => RepresentationPreparation,
    :_build_representation_product_table => RepresentationPreparation,
    :_classify_wannier_gauge_chain_cause => RepresentationPreparation,
    :_common_degeneracy_blocks => RepresentationPreparation,
    :_compare_wannier_projectors => RepresentationPreparation,
    :_effective_wannierization_algorithms => RepresentationPreparation,
    :_effective_wannierization_mode => RepresentationPreparation,
    :_gauge_transform_sewing => RepresentationPreparation,
    :_group_law_combination_index => RepresentationPreparation,
    :_match_symmetry_operations => RepresentationPreparation,
    :_paired_matrix_residual_metrics => RepresentationPreparation,
    :_representation_static_definition => RepresentationPreparation,
    :_stable_subspace_alignment => RepresentationPreparation,
    :_symmetry_constraints_applied => RepresentationPreparation,
    :_validate_band_representation_preparation_config => RepresentationPreparation,
    :_validate_target_operation_inventory => RepresentationPreparation,
    :_validate_wannierization_config => RepresentationPreparation,
    :_wannier_gauge_link_diagnostics => RepresentationPreparation,
    :_finite_difference_weights => SolverCheckpoint,
    :_projector_covariance_tolerance => SolverCheckpoint,
    :_solve_wannierization_config => FastWannierEngine,
)

isempty(intersect(keys(ENTRYPOINT_OWNERS), keys(TEST_ENTRYPOINT_OWNERS))) ||
    error("Wannierization public and test bridge ownership maps overlap")
const BRIDGE_ENTRYPOINT_OWNERS = merge(ENTRYPOINT_OWNERS, TEST_ENTRYPOINT_OWNERS)

for (name, owner) in ENTRYPOINT_OWNERS
    @eval const $name = getfield($owner, $(QuoteNode(name)))
end

"""Resolve one expert entrypoint to its unique owning component."""
resolve_wannierization_entrypoint(name::Symbol) = getfield(
    get(BRIDGE_ENTRYPOINT_OWNERS, name) do
        throw(ArgumentError("Wannierization entrypoint $(name) has no component owner"))
    end,
    name,
)

export construct_wannier_functions
export construct_wannier_functions_with_native_inputs
export prepare_band_representation
export prepare_paw_scdm_input_artifact, read_paw_scdm_input_artifact
export generate_wannier_amn
export generate_vasp_paw_matrix_elements
export generate_vasp_paw_spn
export generate_qe_paw_spn
export read_vasp_paw_spn_provenance
export read_qe_paw_spn_provenance
export generate_qe_paw_matrix_elements
export generate_wannier_uiu, prepare_full_uiu_derivative_operator_bundle
export generate_wannier_uhu, generate_wannier_shu, generate_wannier_siu
export read_wannierization_checkpoint_hdf5, write_wannierization_checkpoint_hdf5
export adopt_wannierization_checkpoint_hdf5
export build_wannier_tight_binding_model
export AuthoritativeBandHamiltonian, authoritative_band_hamiltonian
export qualify_exported_wannierization_tb
export diagnose_wannier_gauge_chain
export search_projection_representations
export read_projection_representation_search_hdf5
export write_projection_representation_search_hdf5
export materialize_projection_basis
export materialize_symmetry_adapted_wannierization_config

# Captured first-use declarations are specific to the frozen Julia trace.
include("RepresentativePersistenceReaders.jl")
include("RepresentativeQEPAWWorkload.jl")
include("RepresentativeQENativeOperatorWorkload.jl")
include("RepresentativeVASPPAWWorkload.jl")
if WannierNLQG.FIRST_USE_WORKLOAD_ENABLED
    include("RepresentativeCheckpointTBWorkload.jl")
end
include("WannierizationExtFirstUsePrecompile.jl")

end
