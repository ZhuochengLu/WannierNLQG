# Share terminal-state identity with the standalone Wannier engine.
using WannierNLQGBase.WannierContracts:
    WannierizationStatus,
    IN_PROGRESS_CHECKPOINT,
    COMPLETED,
    COMPLETED_WITH_WARNINGS,
    MAX_ITERATIONS,
    REPRESENTATION_INCOMPATIBLE,
    REPRESENTATION_VALIDATION_UNDETERMINED,
    SINGULAR_LOCALIZATION,
    INVALID_INPUT,
    IO_FAILURE,
    LOCALIZATION_FAILED

"""Whether the validation rule itself is usable for the supplied evidence."""
@enum RepresentationGateDefinitionStatus::UInt8 begin
    GATE_NOT_EVALUATED
    GATE_VALID
    GATE_DEFINITION_INVALID
end

"""Scientific assessment after separating gate validity from representation quality."""
@enum RepresentationAssessmentStatus::UInt8 begin
    REPRESENTATION_UNDETERMINED
    REPRESENTATION_COMPATIBLE
    REPRESENTATION_INCOMPATIBLE_ASSESSMENT
end

"""Expert marker for a native Bloch-band sewing construction backend."""
abstract type AbstractBandSewingBackend end

"""Preserve the legacy plane-wave coefficient-map/right-inverse sewing route."""
struct CoefficientMappingSewing <: AbstractBandSewingBackend end

"""
Fail-closed numerical thresholds for augmentation-aware PAW/USPP sewing.

The target-leakage gate is a dimensionless PAW-S probability weight.  State,
reconstruction, and the two directed target/complement weights share the
single `target_leakage_weight` limit.  Other residuals retain their declared
amplitude semantics.  Operation group-law and cocycle gates default to `2e-5`.
"""
struct PAWSewingThresholds
    generalized_norm::Float64
    reconstruction::Float64
    state_leakage_amplitude::Float64
    target_leakage_weight::Float64
    nondegenerate_block_leakage::Float64
    raw_unitarity::Float64
    normalized_polar_correction::Float64
    group_law::Float64
    cocycle::Float64

    function PAWSewingThresholds(;
        generalized_norm::Real = 5.0e-6,
        reconstruction::Real = 5.0e-6,
        state_leakage_amplitude::Real = 5.0e-6,
        target_leakage_weight::Real = 5.0e-6,
        nondegenerate_block_leakage::Real = 5.0e-6,
        raw_unitarity::Real = 5.0e-6,
        normalized_polar_correction::Real = 5.0e-6,
        group_law::Real = 2.0e-5,
        cocycle::Real = 2.0e-5,
    )
        values = Float64[
            generalized_norm,
            reconstruction,
            state_leakage_amplitude,
            target_leakage_weight,
            nondegenerate_block_leakage,
            raw_unitarity,
            normalized_polar_correction,
            group_law,
            cocycle,
        ]
        all(value -> isfinite(value) && value > 0.0, values) ||
            throw(ArgumentError("PAW sewing thresholds must be positive and finite"))
        return new(values...)
    end
end

"""Use the native PAW/USPP `C†C + P†Q₀P` sewing matrix element."""
struct AugmentationAwareSewing <: AbstractBandSewingBackend
    thresholds::PAWSewingThresholds

    function AugmentationAwareSewing(; thresholds::PAWSewingThresholds = PAWSewingThresholds())
        return new(thresholds)
    end
end

"""Return the stable persisted identity of an expert sewing backend."""
_band_sewing_backend_key(::CoefficientMappingSewing) = "coefficient_mapping"
"""Return the persisted identity of the strict PAW q=0 sewing backend."""
_band_sewing_backend_key(::AugmentationAwareSewing) = "augmentation_aware_paw_q0"

"""Expert marker for the native-Bloch wavefunction gauge supplied to band sewing."""
abstract type AbstractWavefunctionGaugeBackend end

"""Keep the independently diagonalized native eigenstate gauge unchanged."""
struct NativeEigenstateGauge <: AbstractWavefunctionGaugeBackend end

"""Select the Hamiltonian whose eigenpairs and symmetry gates are authoritative downstream."""
abstract type AbstractAuthoritativeHamiltonian end

"""Keep the original independently diagonalized DFT Hamiltonian authoritative."""
struct NativeDFTHamiltonian <: AbstractAuthoritativeHamiltonian end

"""Return the stable persisted identity of the authoritative Hamiltonian."""
authoritative_hamiltonian_key(::NativeDFTHamiltonian) =
    SymmetryFoundation.validate_authoritative_hamiltonian_key("native_dft")

"""Return whether an authority uses a Reynolds-projected Hamiltonian."""
_is_symmetrized_authority(::AbstractAuthoritativeHamiltonian) = false

"""
Numerical gates and retained identity fields for a star-covariant PAW preparation.

`final_s_reconstruction` is a historical identity field, not a live gate. Its
stored value and representation remain unchanged for strict artifact/restart
compatibility; adjusting it does not tune the current numerical algorithm.

The target-leakage gate is a dimensionless PAW-S probability weight shared by
the state, reconstruction, and two directed target/complement quantities.
Other dimensionless gates retain their declared amplitude or matrix-residual
semantics. Hamiltonian and energy gates are in eV.
"""
struct PAWGaugeThresholds
    paw_s_norm::Float64
    wfc_rotation_reconstruction::Float64
    final_s_reconstruction::Float64
    state_leakage_amplitude::Float64
    target_leakage_weight::Float64
    nondegenerate_block_leakage::Float64
    raw_unitarity::Float64
    normalized_polar_correction::Float64
    group_law::Float64
    cocycle::Float64
    path_independence::Float64
    hamiltonian_covariance_ev::Float64
    projected_eigen_residual_ev::Float64
    maximum_energy_shift_ev::Float64
    rms_energy_shift_ev::Float64
    block_merge_max_gap_ev::Float64

    function PAWGaugeThresholds(;
        paw_s_norm::Real = 5.0e-6,
        wfc_rotation_reconstruction::Real = 5.0e-6,
        final_s_reconstruction::Real = 5.0e-6,
        state_leakage_amplitude::Real = 5.0e-6,
        target_leakage_weight::Real = 5.0e-6,
        nondegenerate_block_leakage::Real = 5.0e-6,
        raw_unitarity::Real = 5.0e-6,
        normalized_polar_correction::Real = 5.0e-6,
        group_law::Real = 2.0e-5,
        cocycle::Real = 2.0e-5,
        path_independence::Real = 2.0e-5,
        hamiltonian_covariance_ev::Real = 1.0e-7,
        projected_eigen_residual_ev::Real = 5.0e-6,
        maximum_energy_shift_ev::Real = 1.0e-6,
        rms_energy_shift_ev::Real = 3.0e-7,
        block_merge_max_gap_ev::Real = 2.0e-2,
    )
        values = Float64[
            paw_s_norm,
            wfc_rotation_reconstruction,
            final_s_reconstruction,
            state_leakage_amplitude,
            target_leakage_weight,
            nondegenerate_block_leakage,
            raw_unitarity,
            normalized_polar_correction,
            group_law,
            cocycle,
            path_independence,
            hamiltonian_covariance_ev,
            projected_eigen_residual_ev,
            maximum_energy_shift_ev,
            rms_energy_shift_ev,
            block_merge_max_gap_ev,
        ]
        all(value -> isfinite(value) && value > 0.0, values) ||
            throw(ArgumentError("PAW gauge thresholds must be positive and finite"))
        return new(values...)
    end
end

"""
Persisted qualification contract for an outer-window-authoritative target subspace.

The complete parent remains available for completion and audit, but its physical
residuals do not override the scoped qualification. `qualification_scope` owns
the ragged outer/frozen masks and their complete actual-value definitions.
"""
struct TargetSubspaceQualificationContract
    qualification_scope::SymmetryFoundation.BandRepresentationQualificationScope
    outer_min_ev::Float64
    outer_max_ev::Float64
    frozen_min_ev::Float64
    frozen_max_ev::Float64
    num_wannier::Int
    authority::Symbol
    parent_audit_policy::Symbol
    scoped_paw_thresholds::PAWGaugeThresholds
    target_anchor_maximum_drift_ev::Float64
    target_complement_maximum_element_ev::Float64
    contract_definition::String

    function TargetSubspaceQualificationContract(
        qualification_scope::SymmetryFoundation.BandRepresentationQualificationScope;
        outer_min_ev::Real,
        outer_max_ev::Real,
        frozen_min_ev::Real,
        frozen_max_ev::Real,
        num_wannier::Integer,
        authority::Symbol = :outer_window,
        parent_audit_policy::Symbol = :audit_only,
        scoped_paw_thresholds::PAWGaugeThresholds = PAWGaugeThresholds(
            hamiltonian_covariance_ev = 1.0e-7,
            projected_eigen_residual_ev = 5.0e-6,
        ),
        target_anchor_maximum_drift_ev::Real = 0.0,
        target_complement_maximum_element_ev::Real = 5.0e-6,
    )
        bounds = Float64[outer_min_ev, outer_max_ev, frozen_min_ev, frozen_max_ev]
        all(isfinite, bounds) ||
            throw(ArgumentError("target-subspace energy bounds must be finite"))
        bounds[1] < bounds[2] ||
            throw(ArgumentError("target-subspace outer_min_ev must be smaller than outer_max_ev"))
        bounds[1] <= bounds[3] <= bounds[4] <= bounds[2] ||
            throw(ArgumentError("target-subspace frozen window must be contained in outer window"))
        nwann = Int(num_wannier)
        nwann > 0 || throw(ArgumentError("target-subspace num_wannier must be positive"))
        outer_mask = qualification_scope.outer_mask
        frozen_mask = qualification_scope.frozen_mask
        !isempty(outer_mask) && size(outer_mask, 1) > 0 && size(outer_mask, 2) > 0 ||
            throw(ArgumentError("target-subspace qualification masks must be nonempty"))
        all(vec(sum(outer_mask; dims = 1)) .>= nwann) || throw(
            ArgumentError(
                "target-subspace outer rank must be at least num_wannier at every k point",
            ),
        )
        all((.!frozen_mask) .| outer_mask) ||
            throw(ArgumentError("target-subspace frozen mask must be contained in outer mask"))
        SymmetryFoundation.qualification_mask_definition(outer_mask) ==
        qualification_scope.outer_mask_definition ||
            throw(ArgumentError("target-subspace outer mask actual-definition mismatch"))
        SymmetryFoundation.qualification_mask_definition(frozen_mask) ==
        qualification_scope.frozen_mask_definition ||
            throw(ArgumentError("target-subspace frozen mask actual-definition mismatch"))
        authority == :outer_window ||
            throw(ArgumentError("target-subspace authority must be :outer_window"))
        parent_audit_policy == :audit_only ||
            throw(ArgumentError("target-subspace parent_audit_policy must be :audit_only"))
        anchor_threshold = Float64(target_anchor_maximum_drift_ev)
        isfinite(anchor_threshold) && anchor_threshold >= 0.0 ||
            throw(ArgumentError("target_anchor_maximum_drift_ev must be finite and nonnegative"))
        complement_threshold = Float64(target_complement_maximum_element_ev)
        isfinite(complement_threshold) && complement_threshold > 0.0 ||
            throw(ArgumentError("target_complement_maximum_element_ev must be positive and finite"))
        contract_definition = _target_subspace_qualification_contract_definition(
            qualification_scope,
            bounds,
            nwann,
            authority,
            parent_audit_policy,
            scoped_paw_thresholds,
            anchor_threshold,
            complement_threshold,
        )
        return new(
            qualification_scope,
            bounds...,
            nwann,
            authority,
            parent_audit_policy,
            scoped_paw_thresholds,
            anchor_threshold,
            complement_threshold,
            contract_definition,
        )
    end
end

# Retain every actual target-contract value, without a digest.
function _target_subspace_qualification_contract_definition(
    qualification_scope,
    bounds,
    num_wannier,
    authority,
    parent_audit_policy,
    scoped_paw_thresholds,
    target_anchor_maximum_drift_ev,
    target_complement_maximum_element_ev,
)
    values = (
        schema = "WannierNLQG.target_subspace_qualification_contract/3.0",
        semantics = "physical_paw_s_leakage_weight_v1",
        formulas = "W_state=max_i(R' S R)_ii;W_reconstruction=lambda_max(R' S R);" *
                   "W_T_to_C=opnorm(B_CT,2)^2;W_C_to_T=opnorm(B_TC,2)^2;" *
                   "rows=target;columns=source",
        outer_mask = qualification_scope.outer_mask,
        frozen_mask = qualification_scope.frozen_mask,
        bounds = bounds,
        num_wannier = num_wannier,
        authority = authority,
        parent_audit_policy = parent_audit_policy,
        thresholds = NamedTuple{fieldnames(PAWGaugeThresholds)}(
            Tuple(getfield(scoped_paw_thresholds, n) for n in fieldnames(PAWGaugeThresholds)),
        ),
        anchor = target_anchor_maximum_drift_ev,
        complement = target_complement_maximum_element_ev,
    )
    buffer = IOBuffer()
    IO.write_native_definition_value(buffer, values)
    return bytes2hex(take!(buffer))
end

"""Return the stable persisted identity of one wavefunction-gauge backend."""
_wavefunction_gauge_backend_key(::NativeEigenstateGauge) = "native_eigenstate"

"""Bounded execution and private restart storage for native-wavefunction preparation."""
Base.@kwdef struct WavefunctionPreparationExecutionConfig
    mode::Symbol = :streaming_serial
    max_workers::Int = 1
    memory_budget_bytes::Int = 24 * 1024^3
    checkpoint_directory::Union{Nothing, String} = nothing
    resume::Bool = true
end

"""Owned geometry for WIN-free workflows; lattice rows are Angstrom, k points are rows.

Point and atom order are preserved. This object does not infer missing wavefunctions
or assert that an irreducible point list is a full physical mesh.
"""
struct WannierizationGeometry
    structure::SymmetryFoundation.CrystalStructure
    mp_grid::NTuple{3, Int}
    kpoints_fractional::Matrix{Float64}
    function WannierizationGeometry(
        structure::SymmetryFoundation.CrystalStructure,
        mp_grid,
        kpoints_fractional,
    )
        length(mp_grid) == 3 || throw(ArgumentError("mesh must have three dimensions"))
        dims = Tuple(Int.(mp_grid))
        all(>(0), dims) || throw(ArgumentError("mesh dimensions must be positive"))
        points = Matrix{Float64}(kpoints_fractional)
        size(points, 2) == 3 || throw(ArgumentError("k points must have three columns"))
        prod(BigInt.(dims)) == size(points, 1) ||
            throw(ArgumentError("full k-point count disagrees with mesh"))
        all(isfinite, points) || throw(ArgumentError("nonfinite k points"))
        mesh = SymmetryFoundation.DiagonalKMesh(dims, Tuple(points[1, :]))
        SymmetryFoundation.classify_diagonal_mesh_points(mesh, permutedims(points))
        owned = SymmetryFoundation.CrystalStructure(
            copy(structure.lattice),
            copy(structure.species),
            copy(structure.positions_fractional);
            magnetic_moments_cartesian = structure.magnetic_moments_cartesian === nothing ?
                                         nothing : copy(structure.magnetic_moments_cartesian),
        )
        new(owned, dims, copy(points))
    end
end

# Require exactly one geometry source and an explicit basis for normalized geometry.
function validate_wannierization_geometry_source(input)
    (input.geometry === nothing) != (input.win_file === nothing) ||
        throw(ArgumentError("provide exactly one normalized geometry or explicit legacy WIN"))
    input.geometry === nothing ||
        input.projection_basis !== nothing ||
        throw(ArgumentError("normalized geometry requires an explicit projection basis"))
    return nothing
end

# Explicit values, not object addresses or caller paths, bind new restart provenance.
function wannierization_geometry_definition(geometry::WannierizationGeometry)
    structure = geometry.structure
    values = (
        "wannierization-geometry/1",
        structure.lattice,
        structure.species,
        structure.positions_fractional,
        structure.magnetic_moments_cartesian,
        geometry.mp_grid,
        geometry.kpoints_fractional,
    )
    buffer = IOBuffer()
    IO.write_native_definition_value(buffer, values)
    return bytes2hex(take!(buffer))
end

"""Read-only configuration for preparing a qualified band representation."""
Base.@kwdef struct BandRepresentationPreparationConfig
    construction_policy::Symbol = :standard
    # Select representation source, qualification windows, and compatibility policy.
    wannierization_mode::Symbol = :auto
    source::Union{Nothing, SymmetryFoundation.AbstractWavefunctionSource} = nothing
    sewing_backend::AbstractBandSewingBackend = CoefficientMappingSewing()
    wavefunction_gauge_backend::AbstractWavefunctionGaugeBackend = NativeEigenstateGauge()
    authoritative_hamiltonian::AbstractAuthoritativeHamiltonian = NativeDFTHamiltonian()
    wavefunction_gauge_hdf5::Union{Nothing, String} = nothing
    win_file::Union{Nothing, String} = nothing
    eig_file::String
    projection_basis::Union{Nothing, WannierProjection.WannierProjectionBasis} = nothing
    band_representation::Union{Nothing, SymmetryFoundation.BandRepresentation} = nothing
    band_representation_hdf5::Union{Nothing, String} = nothing
    output_hdf5::Union{Nothing, String} = nothing
    outer_min_ev::Float64 = -Inf
    outer_max_ev::Float64 = Inf
    frozen_min_ev::Float64 = Inf
    frozen_max_ev::Float64 = -Inf
    frozen_states::Vector{Tuple{Int, Int}} = Tuple{Int, Int}[]
    num_wannier::Int = 0
    symmetry_tolerance::Float64 = 1.0e-5
    degeneracy_tolerance_ev::Float64 = 0.01
    representation_tolerance::Float64 = 1.0e-8
    target_center_matching_tolerance::Float64 = 1.0e-8
    compatibility_policy::Symbol = :warn
    geometry::Union{Nothing, WannierizationGeometry} = nothing
    operation_indices::Union{Nothing, Vector{Int}} = nothing
end

# Preserve the older 25-argument preparation constructor by supplying the new optional field.
BandRepresentationPreparationConfig(args::Vararg{Any, 25}) =
    BandRepresentationPreparationConfig(args..., nothing)

# Preserve the old explicit positional preparation configuration.
BandRepresentationPreparationConfig(args::Vararg{Any, 24}) =
    BandRepresentationPreparationConfig(args..., nothing)

"""Complete three-dimensional MMN finite-difference stencil used by SAWF."""
struct WannierizationFiniteDifferenceStencil
    vectors_cartesian::Matrix{Float64}
    shell_ids::Vector{Int}
    weights::Vector{Float64}
    target_moment::Matrix{Float64}
    completeness_residual::Float64

    function WannierizationFiniteDifferenceStencil(
        vectors_cartesian,
        shell_ids,
        weights,
        target_moment,
        completeness_residual,
    )
        vectors = Matrix{Float64}(vectors_cartesian)
        shells = Int.(shell_ids)
        weight_values = Float64.(weights)
        target = Matrix{Float64}(target_moment)
        size(vectors, 2) == 3 ||
            throw(ArgumentError("stencil vectors must have size (num_neighbors, 3)"))
        length(shells) == size(vectors, 1) == length(weight_values) ||
            throw(ArgumentError("stencil vector, shell, and weight counts disagree"))
        size(target) == (3, 3) || throw(ArgumentError("stencil target must have size (3, 3)"))
        residual = Float64(completeness_residual)
        all(isfinite, vectors) &&
        all(isfinite, weight_values) &&
        all(isfinite, target) &&
        isfinite(residual) || throw(ArgumentError("stencil contains non-finite values"))
        return new(vectors, shells, weight_values, target, residual)
    end
end

"""Gauge-invariant local MMN-link diagnostics for one selected subspace."""
struct WannierGaugeLinkDiagnostics
    minimum_singular_values::Matrix{Float64}
    invariant_defects::Matrix{Float64}
    omega_i_contributions::Matrix{Float64}
    minimum_singular_value::Float64
    maximum_invariant_defect::Float64
    top_one_percent_concentration::Float64
    omega_i::Float64
    worst_source_kpoint::Int
    worst_neighbor::Int
    worst_target_kpoint::Int
end

"""Gauge-invariant projector comparison between two full-BZ frame fields."""
struct WannierProjectorComparison
    projector_frobenius::Vector{Float64}
    projector_spectral::Vector{Float64}
    maximum_principal_angle_rad::Vector{Float64}
    minimum_cross_singular_value::Vector{Float64}
    band_weight_difference::Matrix{Float64}
    frozen_projector_frobenius::Vector{Float64}
    free_projector_frobenius::Vector{Float64}
end

"""
Expert-only, read-only gauge-chain diagnostic configuration.

The routine verifies checkpoint, EIG, MMN, representation, and optional reference checkpoint
CHK identity before comparing projectors, links, direct Hamiltonians, replica
policies, and finite-mesh Fourier reconstruction. It never changes a solver
state or grants production qualification.
"""
Base.@kwdef struct WannierGaugeChainDiagnosticConfig
    wannierization_checkpoint_hdf5::String
    eig_file::String
    mmn_file::String
    band_representation_hdf5::String
    output_json::String
    output_hdf5::String
    reference_chk_file::Union{Nothing, String} = nothing
    mp_grid_tb_file::Union{Nothing, String} = nothing
    minimum_distance_tb_file::Union{Nothing, String} = nothing
    frozen_min_ev::Float64 = Inf
    frozen_max_ev::Float64 = -Inf
    tail_radius_angstrom::Float64 = 14.4
    roundtrip_tolerance::Float64 = 1.0e-10
end

"""Versioned artifact paths and scalar status from a gauge-chain diagnosis."""
struct WannierGaugeChainDiagnosticResult
    status::Symbol
    output_json::String
    output_hdf5::String
    summary::Dict{String, String}
    diagnostics::Vector{String}
end

"""Independent numerical thresholds for spectra, subspace gauges, and projectability."""
Base.@kwdef struct WannierizationNumericalThresholds
    hermitian_residual_rtol::Float64 = 1.0e-12
    subspace_cluster_atol::Float64 = 1.0e-12
    subspace_cluster_rtol::Float64 = 1.0e-8
    frame_transport_atol::Float64 = 1.0e-14
    frame_transport_rtol::Float64 = 1.0e-12
    projectability_minimum_singular_value::Float64 = 1.0e-8
    maximum_transport_condition::Float64 = 1.0e10
end

const SMV_FLETCHER_REEVES_TWO_STAGE_ALGORITHM_CONTRACT_VERSION = "ordinary-smv-fletcher-reeves-two-stage-default-v4"

"""Expert initialization policy for the selected Bloch subspace."""
abstract type AbstractWannierInitializationBackend end

"""Use the frozen-window-completed AMN row space without changing its projector."""
struct AMNExactFrozenInitialization <: AbstractWannierInitializationBackend end

"""Use a PAW-S SCDM initializer when native wavefunctions and PAW provenance are complete."""
struct PAWSCDMInitialization <: AbstractWannierInitializationBackend end

"""
Self-contained PAW-S SCDM seed with complete source references consumed by the Z-only stage.

`frames` and `projectors` use the current band basis.  The selected real-space
coordinates are chosen from PAW-S-whitened completed wavefunctions; the
physical metric, native WFC, cutoff, k-map, spinor, atom/projector plan, Q, and
authority identities remain bound through `source_identity` and
complete source-reference datasets; no content authentication is claimed.  MMN/AMN data are never used to reconstruct this payload.
"""
struct PAWSCDMInputArtifact
    schema_version::String
    frames::Array{ComplexF64, 3}
    projectors::Array{ComplexF64, 3}
    selected_grid_indices::Matrix{Int}
    sampling_grid::NTuple{3, Int}
    singular_values::Matrix{Float64}
    ranks::Vector{Int}
    conditions::Vector{Float64}
    generalized_norm_residuals::Vector{Float64}
    paw_s_orthogonality_residuals::Vector{Float64}
    euclidean_orthogonality_residuals::Vector{Float64}
    kpoints_fractional::Matrix{Float64}
    mp_grid::NTuple{3, Int}
    spinor::Bool
    source_gauge_reference::IO.ScientificInputDefinition
    strict_representation_reference::IO.ScientificInputDefinition
    authoritative_hamiltonian::String
    authoritative_hamiltonian_definition::String
    gauge_frame_definition::String
    source_identity::Dict{String, String}
    content_authentication::String
end

"""
Use projectability-disentangled Wannierization (PDWF) from raw pre-Lowdin
projection matrices (Qiao, Pizzi, & Marzari, npj Comput. Mater. 9, 208 (2023)).
Requires `dis_proj_auto = true` or explicit `dis_proj_min` / `dis_proj_max` on
`WannierizationInputConfig`.
"""
struct ProjectabilityDisentanglementInitialization <: AbstractWannierInitializationBackend end

"""Expert-only deterministic multi-start controls; disabled by default."""
struct WannierizationMultiStartConfig
    enabled::Bool
    starts::Int
    start_index::Int

    function WannierizationMultiStartConfig(;
        enabled::Bool = false,
        starts::Integer = 4,
        start_index::Integer = 1,
    )
        starts > 0 || throw(ArgumentError("multi-start count must be positive"))
        1 <= start_index <= starts || throw(ArgumentError("multi-start index must lie in 1:starts"))
        return new(enabled, Int(starts), Int(start_index))
    end
end

# Store the active stage schedule and solver controls consumed by the fast engine.
struct WannierizationAccelerationConfig
    schedule::Symbol
    localization_max_steps::Int
    disentanglement_max_steps::Int
    disentanglement_objective_tolerance::Float64
    z_stability_window::Int
    disentanglement_limit_policy::Symbol
    constraint_operation_scope::Symbol
    u_optimizer::Symbol
    lbfgs_memory::Int
end

const _WANNIERIZATION_ACCELERATION_DEFAULTS = (
    schedule = :two_stage,
    localization_max_steps = 500,
    disentanglement_max_steps = 250,
    disentanglement_objective_tolerance = 1.0e-10,
    z_stability_window = 3,
    disentanglement_limit_policy = :standard_continue,
    constraint_operation_scope = :full,
    u_optimizer = :fletcher_reeves,
    lbfgs_memory = 15,
)

"""
Normalize and validate public solver controls while rejecting removed legacy keys.
"""
function WannierizationAccelerationConfig(; kwargs...)
    supplied = Dict{Symbol, Any}(kwargs)
    get(supplied, :schedule, :two_stage) == :two_stage ||
        throw(ArgumentError("REMOVED_SOLVER_SCHEDULE: only :two_stage is supported"))
    if get(supplied, :schedule, nothing) == :nested ||
       any(startswith(String(key), "nested_") for key in keys(supplied))
        throw(
            ArgumentError(
                "UNSUPPORTED_LEGACY_SCHEDULE: :nested and nested_* controls were removed; use schedule=:two_stage",
            ),
        )
    end
    legacy_gradient = filter(key -> startswith(String(key), "gradient_"), collect(keys(supplied)))
    isempty(legacy_gradient) || throw(
        ArgumentError(
            "UNSUPPORTED_LEGACY_SOLVER_KEYWORD: $(join(sort!(String.(legacy_gradient)), ',')); " *
            "use the canonical u_* localization controls",
        ),
    )
    allowed = Set(fieldnames(WannierizationAccelerationConfig))
    unknown = sort!(String.(filter(key -> !(key in allowed), collect(keys(supplied)))))
    isempty(unknown) || throw(
        ArgumentError("unknown WannierizationAccelerationConfig keyword(s): $(join(unknown, ','))"),
    )
    values = merge(_WANNIERIZATION_ACCELERATION_DEFAULTS, (; kwargs...))
    u_opt = Symbol(values.u_optimizer)
    u_opt in (:fletcher_reeves, :lbfgs) ||
        throw(ArgumentError("u_optimizer must be :fletcher_reeves or :lbfgs, got :$(u_opt)"))
    lbfgs_mem = Int(values.lbfgs_memory)
    lbfgs_mem >= 1 || throw(ArgumentError("lbfgs_memory must be at least 1"))
    return WannierizationAccelerationConfig(
        Symbol(values.schedule),
        Int(values.localization_max_steps),
        Int(values.disentanglement_max_steps),
        Float64(values.disentanglement_objective_tolerance),
        Int(values.z_stability_window),
        Symbol(values.disentanglement_limit_policy),
        Symbol(values.constraint_operation_scope),
        u_opt,
        lbfgs_mem,
    )
end

@doc """
Numerical protection and execution controls for the fixed ordinary or symmetry-constrained
SMV–Fletcher–Reeves algorithms. Algorithm choice follows the actual constraint mode;
there is no public free optimizer selector. Frozen bands constrain the Z subspace,
while the U tangent retains the accepted fixed-Z invariant.
""" WannierizationAccelerationConfig
