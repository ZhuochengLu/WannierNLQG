"""
    construct_wannier_functions_fast(; win_file, eig_file, mmn_file, amn_file, output_dir, ...)

Run the opt-in ordinary or magnetic SAWF localization engine. Return accepted
Bloch frames, Cartesian centers and spreads, real-space operators and phase timings.
Optional dis_win_min/max, dis_froz_min/max and dis_mix_ratio override WIN windows
and Z-field damping; omitted frozen bounds define an empty window in WIN input.
Ordinary mode requires num_bands >= num_wann. Magnetic SAWF is selected by
site_symmetry or any symmetry keyword and requires band_representation plus
symmetry_plan or projection_basis, with star-constant closed outer/frozen windows.
The projection basis supplies initial Cartesian centers and builds an omitted symmetry_plan.
symmetry_tolerance = 1e-8 validates representations; covariance_tolerance = 1e-9
certifies frame covariance. Results include max_frame_covariance_error;
qualification checkpoints are accepted terminal states and are not restart eligible.
"""
function construct_wannier_functions_fast(;
    win_file::AbstractString,
    eig_file::AbstractString,
    mmn_file::AbstractString,
    amn_file::AbstractString,
    output_dir::AbstractString,
    case_name::AbstractString = "case",
    purpose::Symbol = :performance,
    band_representation::Union{Nothing, SymmetryFoundation.BandRepresentation} = nothing,
    symmetry_plan::Union{Nothing, SymmetryFoundation.WannierSymmetryPlan} = nothing,
    projection_basis::Union{Nothing, WannierProjection.WannierProjectionBasis} = nothing,
    num_iter::Union{Nothing, Integer} = nothing,
    conv_tol::Union{Nothing, Real} = nothing,
    conv_window::Union{Nothing, Integer} = nothing,
    dis_num_iter::Union{Nothing, Integer} = nothing,
    dis_conv_tol::Union{Nothing, Real} = nothing,
    dis_conv_window::Union{Nothing, Integer} = nothing,
    dis_win_min::Union{Nothing, Real} = nothing,
    dis_win_max::Union{Nothing, Real} = nothing,
    dis_froz_min::Union{Nothing, Real} = nothing,
    dis_froz_max::Union{Nothing, Real} = nothing,
    dis_proj_min::Union{Nothing, Real} = nothing,
    dis_proj_max::Union{Nothing, Real} = nothing,
    dis_proj_auto::Bool = false,
    dis_mix_ratio::Union{Nothing, Real} = nothing,
    u_optimizer::Symbol = :fletcher_reeves,
    lbfgs_memory::Integer = 15,
    symmetry_tolerance::Real = 1.0e-8,
    covariance_tolerance::Real = 1.0e-9,
    clean_window_sewing::Bool = false,
    window_sewing_clean_tolerance::Real = 1.0e-4,
    wigner_seitz_tolerance::Real = 1.0e-5,
    wigner_seitz_search_size::Integer = 3,
    write_model_h5::Bool = true,
    write_summary_json::Bool = true,
)
    if purpose === :performance
        package =
            Base.PkgId(Base.UUID("e78e89e8-ec00-4a3f-bcfc-afabea16bd96"), "WannierNLQGWannier")
        loaded = get(Base.loaded_modules, package, nothing)
        engine = loaded === nothing ? Base.require(package) : loaded
        if loaded === nothing
            implementation =
                Base.invokelatest(getproperty, engine, :construct_wannier_functions_fast)
            return Base.invokelatest(
                implementation;
                win_file,
                eig_file,
                mmn_file,
                amn_file,
                output_dir,
                case_name,
                purpose,
                band_representation,
                symmetry_plan,
                projection_basis,
                num_iter,
                conv_tol,
                conv_window,
                dis_num_iter,
                dis_conv_tol,
                dis_conv_window,
                dis_win_min,
                dis_win_max,
                dis_froz_min,
                dis_froz_max,
                dis_proj_min,
                dis_proj_max,
                dis_proj_auto,
                dis_mix_ratio,
                u_optimizer,
                lbfgs_memory,
                symmetry_tolerance,
                covariance_tolerance,
                clean_window_sewing,
                window_sewing_clean_tolerance,
                wigner_seitz_tolerance,
                wigner_seitz_search_size,
                write_model_h5,
                write_summary_json,
            )
        end
        return engine.construct_wannier_functions_fast(;
            win_file,
            eig_file,
            mmn_file,
            amn_file,
            output_dir,
            case_name,
            purpose,
            band_representation,
            symmetry_plan,
            projection_basis,
            num_iter,
            conv_tol,
            conv_window,
            dis_num_iter,
            dis_conv_tol,
            dis_conv_window,
            dis_win_min,
            dis_win_max,
            dis_froz_min,
            dis_froz_max,
            dis_proj_min,
            dis_proj_max,
            dis_proj_auto,
            dis_mix_ratio,
            u_optimizer,
            lbfgs_memory,
            symmetry_tolerance,
            covariance_tolerance,
            clean_window_sewing,
            window_sewing_clean_tolerance,
            wigner_seitz_tolerance,
            wigner_seitz_search_size,
            write_model_h5,
            write_summary_json,
        )
    end
    return _call_wannierization_extension(
        :construct_wannier_functions_fast;
        win_file,
        eig_file,
        mmn_file,
        amn_file,
        output_dir,
        case_name,
        purpose,
        band_representation,
        symmetry_plan,
        projection_basis,
        num_iter,
        conv_tol,
        conv_window,
        dis_num_iter,
        dis_conv_tol,
        dis_conv_window,
        dis_win_min,
        dis_win_max,
        dis_froz_min,
        dis_froz_max,
        dis_proj_min,
        dis_proj_max,
        dis_proj_auto,
        dis_mix_ratio,
        u_optimizer,
        lbfgs_memory,
        symmetry_tolerance,
        covariance_tolerance,
        clean_window_sewing,
        window_sewing_clean_tolerance,
        wigner_seitz_tolerance,
        wigner_seitz_search_size,
        write_model_h5,
        write_summary_json,
    )
end

"""
    construct_wannier_functions(config)

Build or read the native band representation, run the configured ordinary or
symmetry-adapted solver, and atomically persist requested HDF5/TB artifacts. The requested
checkpoint path is stable across terminal statuses; convergence and production
eligibility remain explicit file metadata.
"""
function construct_wannier_functions(
    config::WannierizationConfig;
    run_record = nothing,
    clean_window_sewing::Bool = false,
    window_sewing_clean_tolerance::Real = 1.0e-4,
)
    # Symmetry-adapted solve needs this backend. Activate it before crossing the
    # existing latest-world call boundary, avoiding invalidation inside the solver.
    if config.input.wannierization_mode === :symmetry_adapted
        Base.require(Base.PkgId(Base.UUID("f761d5c5-86db-4880-b97f-9680a7cccfb5"), "Spglib"))
    end
    return _call_wannierization_extension(
        :construct_wannier_functions,
        config;
        run_record,
        clean_window_sewing,
        window_sewing_clean_tolerance,
    )
end

"""
    construct_wannier_functions_with_native_inputs(config, reference)

Start a new ordinary optimizer trajectory from a complete, source-validated native
matrix input record. This is not a solver restart. The original native provider,
PAW data, source definitions and initialization policy remain in force.
"""
function construct_wannier_functions_with_native_inputs(
    config::WannierizationConfig,
    reference;
    run_record = nothing,
    clean_window_sewing::Bool = false,
    window_sewing_clean_tolerance::Real = 1.0e-4,
)
    return _call_wannierization_extension(
        :construct_wannier_functions_with_native_inputs,
        config,
        reference;
        run_record,
        clean_window_sewing,
        window_sewing_clean_tolerance,
    )
end

"""
    diagnose_wannier_gauge_chain(config)

Run the expert-only, read-only Z/U/Fourier diagnostic on a sealed checkpoint.
The routine verifies all input identities before emitting versioned JSON/HDF5
evidence. Its output is diagnostic and cannot promote a solver or TB result.
"""
function diagnose_wannier_gauge_chain(
    config::WannierGaugeChainDiagnosticConfig;
    reference_root = nothing,
)
    for (name, value) in (
        ("wannierization_checkpoint_hdf5", config.wannierization_checkpoint_hdf5),
        ("eig_file", config.eig_file),
        ("mmn_file", config.mmn_file),
        ("band_representation_hdf5", config.band_representation_hdf5),
        ("output_json", config.output_json),
        ("output_hdf5", config.output_hdf5),
    )
        isempty(strip(value)) && throw(ArgumentError("$(name) must not be empty"))
    end
    if config.frozen_min_ev <= config.frozen_max_ev
        isfinite(config.frozen_min_ev) && isfinite(config.frozen_max_ev) ||
            throw(ArgumentError("nonempty frozen window bounds must be finite"))
    end
    config.tail_radius_angstrom >= 0.0 && isfinite(config.tail_radius_angstrom) ||
        throw(ArgumentError("tail_radius_angstrom must be finite and nonnegative"))
    config.roundtrip_tolerance > 0.0 && isfinite(config.roundtrip_tolerance) ||
        throw(ArgumentError("roundtrip_tolerance must be positive and finite"))
    return _call_wannierization_extension(:diagnose_wannier_gauge_chain, config; reference_root)
end

"""
    search_projection_representations(config)

Search explicit projection candidates against the frozen/outer representation
bounds in `config`. The operation is read-only with respect to band data and
never enters AMN generation, SAWF optimization, TB construction, or response
evaluation.
"""
function search_projection_representations(config::ProjectionRepresentationSearchConfig)
    return _call_wannierization_extension(:search_projection_representations, config)
end

"""Atomically persist one projection-representation search result as schema-2.1 HDF5."""
function write_projection_representation_search_hdf5(
    filename::AbstractString,
    result::ProjectionRepresentationSearchResult,
)
    isempty(strip(filename)) && throw(ArgumentError("filename must not be empty"))
    return _call_wannierization_extension(
        :write_projection_representation_search_hdf5,
        filename,
        result,
    )
end

"""Read and verify one schema-2.1 projection-representation search artifact."""
function read_projection_representation_search_hdf5(filename::AbstractString)
    isempty(strip(filename)) && throw(ArgumentError("filename must not be empty"))
    return _call_wannierization_extension(:read_projection_representation_search_hdf5, filename)
end

"""Materialize one complete validated solution as a canonically numbered projection basis."""
function materialize_projection_basis(
    result::ProjectionRepresentationSearchResult;
    solution_index::Integer = 1,
)
    return _call_wannierization_extension(
        :materialize_projection_basis,
        result;
        solution_index = Int(solution_index),
    )
end

"""Replace only `projection_basis` in a compatible immutable SAWF configuration."""
function materialize_symmetry_adapted_wannierization_config(
    template::WannierizationConfig,
    result::ProjectionRepresentationSearchResult;
    solution_index::Integer = 1,
)
    return _call_wannierization_extension(
        :materialize_symmetry_adapted_wannierization_config,
        template,
        result;
        solution_index = Int(solution_index),
    )
end

"""
    prepare_band_representation(config)

Read a native plane-wave source (or a supplied representation), construct the
selected expert sewing backend, evaluate scoped raw diagnostics, and optionally
persist the schema-1.5 artifact. `CoefficientMappingSewing()` preserves the
legacy coefficient-map route. `AugmentationAwareSewing()` requires full-cutoff,
unnormalized native coefficients and a complete QE/VASP projector/Q₀ backend;
it fails closed rather than substituting a pseudo-only overlap. This routine
does not read MMN or AMN data and never enters the SAWF solver.
"""
function prepare_band_representation(config::BandRepresentationPreparationConfig)
    # Activate the required symmetry backend before the latest-world dispatch,
    # matching the symmetry-adapted solver's existing loading order.
    if config.wannierization_mode === :symmetry_adapted
        Base.require(Base.PkgId(Base.UUID("f761d5c5-86db-4880-b97f-9680a7cccfb5"), "Spglib"))
    end
    return _call_wannierization_extension(:prepare_band_representation, config)
end

"""
    prepare_paw_scdm_input_artifact(gauge_hdf5, representation_hdf5, output_hdf5; num_wannier)

Read a qualified augmentation-aware gauge capsule and strict representation,
verify their complete WFC/projector/Q/cutoff/k-map/spinor/authority identity,
and atomically write a PAW-S SCDM seed.  The operation is read-only with
respect to the DFT and gauge inputs and never reconstructs PAW data from
MMN/AMN files.
"""
function prepare_paw_scdm_input_artifact(
    gauge_hdf5::AbstractString,
    representation_hdf5::AbstractString,
    output_hdf5::AbstractString;
    num_wannier::Integer,
    construction_policy::Symbol = :standard,
    execution::WavefunctionPreparationExecutionConfig = WavefunctionPreparationExecutionConfig(),
)
    num_wannier > 0 || throw(ArgumentError("num_wannier must be positive"))
    for (name, value) in (
        ("gauge_hdf5", gauge_hdf5),
        ("representation_hdf5", representation_hdf5),
        ("output_hdf5", output_hdf5),
    )
        isempty(strip(value)) && throw(ArgumentError("$(name) must not be empty"))
    end
    return _call_wannierization_extension(
        :prepare_paw_scdm_input_artifact,
        gauge_hdf5,
        representation_hdf5,
        output_hdf5;
        num_wannier = Int(num_wannier),
        construction_policy,
        execution,
    )
end

"""Read and fully verify one persisted PAW-S SCDM input artifact."""
function read_paw_scdm_input_artifact(filename::AbstractString)
    isempty(strip(filename)) && throw(ArgumentError("filename must not be empty"))
    return _call_wannierization_extension(:read_paw_scdm_input_artifact, filename)
end

"""
    generate_wannier_amn(source, basis; amn_file=nothing, provenance_hdf5=nothing)

Generate physical native plane-wave projections in the public `WannierAMN`
model. QE PAW/USPP sources require an augmentation-aware beta/Q backend and
fail with `QE_AUGMENTATION_METRIC_REQUIRED` while that backend is unavailable;
external AMN data must instead enter through the typed matrix-
element source. If `amn_file` is supplied, the formatted file is atomically
published with a versioned provenance companion. The DFT source remains read-only.
"""
function generate_wannier_amn(
    source::SymmetryFoundation.AbstractWavefunctionSource,
    basis::WannierProjection.WannierProjectionBasis;
    amn_file::Union{Nothing, AbstractString} = nothing,
    provenance_hdf5::Union{Nothing, AbstractString} = nothing,
)
    return _call_wannierization_extension(
        :generate_wannier_amn,
        source,
        basis;
        amn_file,
        provenance_hdf5,
    )
end

"""
    generate_vasp_paw_matrix_elements(source, basis, topology_mmn_file; ...)

Generate operator-specific PAW-complete MMN and AMN matrices from raw VASP
WAVECAR coefficients and POTCAR data. The topology MMN contributes only
neighbor indices and reciprocal shifts. Optional oracle files are read only
after generation for fail-closed numerical qualification.
"""
function generate_vasp_paw_matrix_elements(
    source::SymmetryFoundation.VASPWavefunctionSource,
    basis::WannierProjection.WannierProjectionBasis,
    topology_mmn_file::Union{AbstractString, WannierNNKP};
    output_mmn_file::AbstractString,
    output_amn_file::AbstractString,
    provenance_hdf5::AbstractString,
    oracle_mmn_file::Union{Nothing, AbstractString} = nothing,
    oracle_amn_file::Union{Nothing, AbstractString} = nothing,
    thresholds::VASPPAWParityThresholds = VASPPAWParityThresholds(),
    require_oracle::Bool = true,
)
    return _call_wannierization_extension(
        :generate_vasp_paw_matrix_elements,
        source,
        basis,
        topology_mmn_file;
        output_mmn_file,
        output_amn_file,
        provenance_hdf5,
        oracle_mmn_file,
        oracle_amn_file,
        thresholds,
        require_oracle,
    )
end

"""
    generate_vasp_paw_spn(source; output_spn_file, provenance_hdf5, spin_channel, ...)

Generate a Wannier SPN file from the same full-cutoff, unnormalized VASP
WAVECAR and POTCAR projector/Q₀ data used by the augmentation-aware matrix
backend. The output contains dimensionless Cartesian Pauli matrices in the
selected native band gauge. Optional oracle SPN data is validation-only.
"""
function generate_vasp_paw_spn(
    source::SymmetryFoundation.VASPWavefunctionSource;
    output_spn_file::AbstractString,
    provenance_hdf5::AbstractString,
    spin_channel::Integer,
    oracle_spn_file::Union{Nothing, AbstractString} = nothing,
    thresholds::VASPPAWSPNThresholds = VASPPAWSPNThresholds(),
    require_oracle::Bool = false,
    formatted::Bool = false,
    execution = nothing,
    target_contract = nothing,
)
    isempty(strip(output_spn_file)) && throw(ArgumentError("output_spn_file must not be empty"))
    isempty(strip(provenance_hdf5)) && throw(ArgumentError("provenance_hdf5 must not be empty"))
    return _call_wannierization_extension(
        :generate_vasp_paw_spn,
        source;
        output_spn_file,
        provenance_hdf5,
        spin_channel,
        oracle_spn_file,
        thresholds,
        require_oracle,
        formatted,
        execution,
        target_contract,
    )
end

"""
    read_vasp_paw_spn_provenance(path; verify_spn=true)

Read a schema-1.0 VASP PAW-SPN provenance artifact, recompute its logical
payload digest, and optionally verify the referenced SPN file byte digest.
"""
function read_vasp_paw_spn_provenance(path::AbstractString; verify_spn::Bool = true)
    isempty(strip(path)) && throw(ArgumentError("path must not be empty"))
    return _call_wannierization_extension(:read_vasp_paw_spn_provenance, path; verify_spn)
end

"""
    generate_qe_paw_spn(source, topology_file; output_spn_file, ...)

Generate dimensionless Cartesian Pauli matrices from the native QE
full-cutoff spinor coefficients plus PAW/USPP q=0 augmentation.  An optional
An independent SPN file is an oracle only.
"""
function generate_qe_paw_spn(
    source::SymmetryFoundation.QuantumEspressoWavefunctionSource,
    topology_file::AbstractString;
    output_spn_file::AbstractString,
    provenance_json::AbstractString = output_spn_file * ".provenance.json",
    oracle_spn_file::Union{Nothing, AbstractString} = nothing,
    thresholds::VASPPAWSPNThresholds = VASPPAWSPNThresholds(),
    require_oracle::Bool = false,
    formatted::Bool = false,
    overwrite::Bool = false,
    max_cached_wavefunction_kpoints::Int = 8,
    execution::WavefunctionPreparationExecutionConfig = WavefunctionPreparationExecutionConfig(),
    target_contract = nothing,
)
    isempty(strip(topology_file)) && throw(ArgumentError("topology_file must not be empty"))
    isempty(strip(output_spn_file)) && throw(ArgumentError("output_spn_file must not be empty"))
    isempty(strip(provenance_json)) && throw(ArgumentError("provenance_json must not be empty"))
    return _call_wannierization_extension(
        :generate_qe_paw_spn,
        source,
        topology_file;
        output_spn_file,
        provenance_json,
        oracle_spn_file,
        thresholds,
        require_oracle,
        formatted,
        overwrite,
        max_cached_wavefunction_kpoints,
        execution,
        target_contract,
    )
end

"""
    generate_qe_paw_matrix_elements(source, nnkp_file; artifact_dir, ...)

Generate deterministic native QE PAW/USPP-aware MMN and AMN files. NNKP owns
the full topology, excluded-band, and projection contract. Oracle inputs are
validation-only; a missing or failed required oracle leaves diagnostic files
but never exposes a physical-overlap result to SAWF.
"""
function generate_qe_paw_matrix_elements(
    source::SymmetryFoundation.QuantumEspressoWavefunctionSource,
    nnkp_input::Union{AbstractString, WannierNNKP};
    artifact_dir::AbstractString,
    oracle_mmn_file::Union{Nothing, AbstractString} = nothing,
    oracle_amn_file::Union{Nothing, AbstractString} = nothing,
    require_oracle::Bool = true,
    thresholds::QEPAWParityThresholds = QEPAWParityThresholds(),
)
    return _call_wannierization_extension(
        :generate_qe_paw_matrix_elements,
        source,
        nnkp_input;
        artifact_dir,
        oracle_mmn_file,
        oracle_amn_file,
        require_oracle,
        thresholds,
    )
end

"""
    generate_wannier_uiu(config::WannierUIUGenerationConfig)

Generate Wannier neighbor-neighbor direct overlaps from a native VASP or QE
wavefunction source using the complete PAW/USPP metric. The final uIu and its
JSON provenance are published atomically only after same-source MMN, generalized
normalization, diagonal-identity, exchange-Hermiticity, and readback gates pass.
"""
function generate_wannier_uiu(config::WannierUIUGenerationConfig)
    isempty(strip(config.topology_file)) && throw(ArgumentError("topology_file must not be empty"))
    isempty(strip(config.output_file)) && throw(ArgumentError("output_file must not be empty"))
    return _call_wannierization_extension(:generate_wannier_uiu, config)
end

"""Generate a finite-band Galerkin `.uHu` using the declared Hamiltonian authority."""
function generate_wannier_uhu(config::WannierHamiltonianOperatorGenerationConfig)
    return _call_wannierization_extension(:generate_wannier_uhu, config)
end

"""Generate a finite-band Galerkin `.sHu` after the physical-metric closure gate."""
function generate_wannier_shu(config::WannierHamiltonianOperatorGenerationConfig)
    return _call_wannierization_extension(:generate_wannier_shu, config)
end

"""Generate a finite-band Galerkin `.sIu` after the physical-metric closure gate."""
function generate_wannier_siu(config::WannierHamiltonianOperatorGenerationConfig)
    return _call_wannierization_extension(:generate_wannier_siu, config)
end

"""
    prepare_wannier_operator_target_contract(config)

Resolve the target workflow's raw operator-oracle MMN and solver MMN as
separate roles, then seal their digests together with the target band frame and
Hamiltonian authority. Pass the returned contract unchanged to uIu/uHu/sIu/sHu
generation configs before starting the full-profile workflow.
"""
function prepare_wannier_operator_target_contract(config::WannierizationConfig)
    return _call_wannierization_extension(:prepare_wannier_operator_target_contract, config)
end

"""
    prepare_full_uiu_derivative_operator_bundle(config::FullUIUDerivativeOperatorBundleConfig)

Build an unsymmetrized schema-6 derivative-profile bundle from one sealed
TB/CHK/EIG/MMN/uIu gauge chain. A qualified uIu provenance companion is
mandatory; the historical MMN-product tensor is never substituted.
"""
function prepare_full_uiu_derivative_operator_bundle(config::FullUIUDerivativeOperatorBundleConfig)
    return _call_wannierization_extension(:prepare_full_uiu_derivative_operator_bundle, config)
end

"""Read a current-format Wannierization checkpoint; historical wires require explicit migration."""
function read_wannierization_checkpoint_hdf5(
    filename::AbstractString;
    expected_publication = nothing,
    receipt_path = nothing,
    reference_root = nothing,
)
    return _call_wannierization_extension(
        :read_wannierization_checkpoint_hdf5,
        filename;
        expected_publication,
        receipt_path,
        reference_root,
    )
end

"""Explicitly adopt a relocated current-format checkpoint after complete validation."""
function adopt_wannierization_checkpoint_hdf5(
    filename::AbstractString;
    receipt_path = nothing,
    reference_root = nothing,
)
    return _call_wannierization_extension(
        :adopt_wannierization_checkpoint_hdf5,
        filename;
        receipt_path,
        reference_root,
    )
end

"""Atomically write one Wannierization result to the exact requested checkpoint path."""
function write_wannierization_checkpoint_hdf5(
    filename::AbstractString,
    result::WannierizationResult;
    reference_root = nothing,
)
    return _call_wannierization_extension(
        :write_wannierization_checkpoint_hdf5,
        filename,
        result;
        reference_root,
    )
end

"""
Build the Hamiltonian/position tight-binding boundary product from a completed
Wannierization result and explicit EIG/MMN inputs. The solver itself never implicitly
constructs or symmetrizes a real-space model.
"""
function build_wannier_tight_binding_model(
    result::WannierizationResult,
    eig::WannierEIG,
    mmn::WannierMMN;
    keywords...,
)
    return _call_wannierization_extension(
        :build_wannier_tight_binding_model,
        result,
        eig,
        mmn;
        keywords...,
    )
end

"""
    qualify_exported_wannierization_tb(packed_hdf5, representation, plan; ...)

Qualify the final independently read-back Hamiltonian/position TB against one
predeclared symmetry representation and Wannier plan. The returned payload is
fail-closed and does not alter Wannierization convergence, representation, band, or
physics qualification.
"""
function qualify_exported_wannierization_tb(arguments...; keywords...)
    return _call_wannierization_extension(
        :qualify_exported_wannierization_tb,
        arguments...;
        keywords...,
    )
end

"""Evaluate the full three-dimensional spread through the activated extension."""
function evaluate_full_3d_wannier_spreads(arguments...; keywords...)
    return _call_wannierization_extension(
        :evaluate_full_3d_wannier_spreads,
        arguments...;
        keywords...,
    )
end

"""Validate a band representation through the activated extension."""
function validate_band_representation_compatibility(arguments...; keywords...)
    return _call_wannierization_extension(
        :validate_band_representation_compatibility,
        arguments...;
        keywords...,
    )
end

# Static private expert-test and script bridges. Implementations and numerical state
# remain exclusively in WannierNLQGWannierizationExt; only reachable callers are retained.

"""Forward `_block_alignment_unitary` to the active Wannierization extension."""
function _block_alignment_unitary(arguments...; keywords...)
    return _call_wannierization_extension(:_block_alignment_unitary, arguments...; keywords...)
end

"""Forward `_build_representation_product_table` to the active Wannierization extension."""
function _build_representation_product_table(arguments...; keywords...)
    return _call_wannierization_extension(
        :_build_representation_product_table,
        arguments...;
        keywords...,
    )
end

"""Forward `_classify_wannier_gauge_chain_cause` to the active Wannierization extension."""
function _classify_wannier_gauge_chain_cause(arguments...; keywords...)
    return _call_wannierization_extension(
        :_classify_wannier_gauge_chain_cause,
        arguments...;
        keywords...,
    )
end

"""Forward `_common_degeneracy_blocks` to the active Wannierization extension."""
function _common_degeneracy_blocks(arguments...; keywords...)
    return _call_wannierization_extension(:_common_degeneracy_blocks, arguments...; keywords...)
end

"""Forward `_compare_wannier_projectors` to the active Wannierization extension."""
function _compare_wannier_projectors(arguments...; keywords...)
    return _call_wannierization_extension(:_compare_wannier_projectors, arguments...; keywords...)
end

"""Forward `_complete_window_indices` to the active Wannierization extension."""
function _complete_window_indices(arguments...; keywords...)
    return _call_wannierization_extension(:_complete_window_indices, arguments...; keywords...)
end

"""Forward `_effective_wannierization_algorithms` to the active Wannierization extension."""
function _effective_wannierization_algorithms(arguments...; keywords...)
    return _call_wannierization_extension(
        :_effective_wannierization_algorithms,
        arguments...;
        keywords...,
    )
end

"""Forward `_effective_wannierization_mode` to the active Wannierization extension."""
function _effective_wannierization_mode(arguments...; keywords...)
    return _call_wannierization_extension(
        :_effective_wannierization_mode,
        arguments...;
        keywords...,
    )
end

"""Forward `_finite_difference_weights` to the active Wannierization extension."""
function _finite_difference_weights(arguments...; keywords...)
    return _call_wannierization_extension(:_finite_difference_weights, arguments...; keywords...)
end

"""Forward `_gauge_transform_sewing` to the active Wannierization extension."""
function _gauge_transform_sewing(arguments...; keywords...)
    return _call_wannierization_extension(:_gauge_transform_sewing, arguments...; keywords...)
end

"""Forward `_group_law_combination_index` to the active Wannierization extension."""
function _group_law_combination_index(arguments...; keywords...)
    return _call_wannierization_extension(:_group_law_combination_index, arguments...; keywords...)
end

"""Forward `_hungarian_maximum_assignment` to the active Wannierization extension."""
function _hungarian_maximum_assignment(arguments...; keywords...)
    return _call_wannierization_extension(:_hungarian_maximum_assignment, arguments...; keywords...)
end

"""Forward `_match_symmetry_operations` to the active Wannierization extension."""
function _match_symmetry_operations(arguments...; keywords...)
    return _call_wannierization_extension(:_match_symmetry_operations, arguments...; keywords...)
end

"""Forward `_paired_matrix_residual_metrics` to the active Wannierization extension."""
function _paired_matrix_residual_metrics(arguments...; keywords...)
    return _call_wannierization_extension(
        :_paired_matrix_residual_metrics,
        arguments...;
        keywords...,
    )
end

"""Forward `_projector_covariance_tolerance` to the active Wannierization extension."""
function _projector_covariance_tolerance(arguments...; keywords...)
    return _call_wannierization_extension(
        :_projector_covariance_tolerance,
        arguments...;
        keywords...,
    )
end

"""Forward `_representation_static_definition` to the active Wannierization extension."""
function _representation_static_definition(arguments...; keywords...)
    return _call_wannierization_extension(
        :_representation_static_definition,
        arguments...;
        keywords...,
    )
end

"""Forward `_sha256_file` to the active Wannierization extension."""
function _sha256_file(arguments...; keywords...)
    return _call_wannierization_extension(:sha256_file, arguments...; keywords...)
end

"""Forward `_solve_wannierization_config` to the promoted WannierNLQGWannier engine."""
function _solve_wannierization_config(arguments...; keywords...)
    return _call_wannierization_extension(:_solve_wannierization_config, arguments...; keywords...)
end

"""Forward `_stable_subspace_alignment` to the active Wannierization extension."""
function _stable_subspace_alignment(arguments...; keywords...)
    return _call_wannierization_extension(:_stable_subspace_alignment, arguments...; keywords...)
end

"""Forward `_symmetry_constraints_applied` to the active Wannierization extension."""
function _symmetry_constraints_applied(arguments...; keywords...)
    return _call_wannierization_extension(:_symmetry_constraints_applied, arguments...; keywords...)
end

"""Forward `_target_representation` to the active Wannierization extension."""
function _target_representation(arguments...; keywords...)
    return _call_wannierization_extension(:_target_representation, arguments...; keywords...)
end

"""Forward `_validate_band_representation_preparation_config` to the active Wannierization extension."""
function _validate_band_representation_preparation_config(arguments...; keywords...)
    return _call_wannierization_extension(
        :_validate_band_representation_preparation_config,
        arguments...;
        keywords...,
    )
end

"""Forward `_validate_target_operation_inventory` to the active Wannierization extension."""
function _validate_target_operation_inventory(arguments...; keywords...)
    return _call_wannierization_extension(
        :_validate_target_operation_inventory,
        arguments...;
        keywords...,
    )
end

"""Forward `_validate_wannierization_config` to the active Wannierization extension."""
function _validate_wannierization_config(arguments...; keywords...)
    return _call_wannierization_extension(
        :_validate_wannierization_config,
        arguments...;
        keywords...,
    )
end

"""Forward `_wannier_gauge_link_diagnostics` to the active Wannierization extension."""
function _wannier_gauge_link_diagnostics(arguments...; keywords...)
    return _call_wannierization_extension(
        :_wannier_gauge_link_diagnostics,
        arguments...;
        keywords...,
    )
end

"""Forward shared native publication through the internal test bridge."""
function _publish_native_input_views(arguments...; keywords...)
    return _call_wannierization_extension(:_publish_native_input_views, arguments...; keywords...)
end

"""Forward shared native adoption through the internal test bridge."""
function _adopt_native_input_views(arguments...; keywords...)
    return _call_wannierization_extension(:_adopt_native_input_views, arguments...; keywords...)
end

"""Forward the collective preparation phase through the internal test bridge."""
function _native_input_reuse_phase(arguments...; keywords...)
    return _call_wannierization_extension(:_native_input_reuse_phase, arguments...; keywords...)
end

"""Forward the shared backing lifetime check through the internal test bridge."""
function _validate_native_input_view_lifetimes(arguments...; keywords...)
    return _call_wannierization_extension(
        :_validate_native_input_view_lifetimes,
        arguments...;
        keywords...,
    )
end

"""Validate cold text-workflow options through the existing constructor validator; no solve or MPI initialization."""
function validate_text_input_config(config::WannierizationConfig)
    return _validate_wannierization_config(config)
end

"""Read actual QE point headers and physical-reader structure without coefficient decoding."""
function native_qe_wannier_metadata(source::SymmetryFoundation.QuantumEspressoWavefunctionSource)
    return _call_wannierization_extension(:native_qe_wannier_metadata, source)
end

"""Read source-bound VASP point/structure metadata without generating PAW matrices."""
function native_vasp_wannier_metadata(source::SymmetryFoundation.VASPWavefunctionSource)
    return _call_wannierization_extension(:native_vasp_wannier_metadata, source)
end

"""Copy grouped input leaves for the typed task frontend using the existing constructor.

Unchanged leaves, constructor validation, and reference ownership are retained.
This qualified integration port is not exported.
"""
function replace_wannierization_input(input::WannierizationInputConfig, replacements::NamedTuple)
    return _replace_wannierization_group(input, replacements)
end

"""Copy declared configuration groups for application-owned transient output paths.

Delegate to the original replacement implementation; numerical controls and all
constructor checks remain unchanged. This qualified port is not exported.
"""
function reconfigure_wannierization(config::WannierizationConfig; keywords...)
    return _replace_wannierization_config(config; keywords...)
end
