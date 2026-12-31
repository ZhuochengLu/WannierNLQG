# All normal geometry consumers use the explicit object; only legacy inputs read WIN.
function _configured_projection_basis(input)
    Wannierization.validate_wannierization_geometry_source(input)
    return input.projection_basis === nothing ?
           build_wannier_projection_basis(something(input.win_file)) : input.projection_basis
end

# Capture normalized geometry values or the observed explicit WIN bytes as the actual input definition.
function _geometry_input_definition(input)
    Wannierization.validate_wannierization_geometry_source(input)
    if input.geometry !== nothing
        return Wannierization.wannierization_geometry_definition(input.geometry)
    end
    # The legacy WIN bytes are the actual definition, not a fingerprint. Preserve
    # the source observation while capturing the small explicit input document.
    observed = IO.with_scientific_source(something(input.win_file)) do path
        bytes2hex(read(path))
    end
    return "legacy-win-bytes/1:" * observed.value
end

"""Select coefficient-normalized legacy input or strict raw full-cutoff input."""
_read_band_sewing_source(source::AbstractWavefunctionSource, ::CoefficientMappingSewing) =
    read_native_source(source; purpose = :band_representation)
"""Read one augmentation-aware backend from raw full-cutoff native data."""
_read_band_sewing_source(source::AbstractWavefunctionSource, ::AugmentationAwareSewing) =
    read_augmentation_aware_native_source(source)

# Select either the unchanged native eigenstates or a sealed star-covariant payload.
function _read_wavefunction_gauge_source(
    source::AbstractWavefunctionSource,
    sewing_backend::AbstractBandSewingBackend,
    ::NativeEigenstateGauge,
    authority::AbstractAuthoritativeHamiltonian,
    gauge_hdf5;
    construction_policy::Symbol = :standard,
)
    validate_ordinary_construction_policy(construction_policy)
    gauge_hdf5 === nothing || throw(ArgumentError("WAVEFUNCTION_GAUGE_BACKEND_MISMATCH"))
    return (
        native = _read_band_sewing_source(source, sewing_backend),
        strict_metric = nothing,
        artifact_sha256 = nothing,
        gauge_reference = nothing,
        block_partition_metadata = star_authoritative_hamiltonian_metadata(authority),
    )
end

# Prevent a supplied representation, Z/U state, or checkpoint from changing backend identity.
function _validate_sewing_backend_identity(
    backend::AbstractBandSewingBackend,
    representation::BandRepresentation,
)
    expected = band_sewing_backend_key(backend)
    recorded = get(representation.conventions, "sewing_backend", "coefficient_mapping")
    recorded == expected || throw(
        ArgumentError(
            "SEWING_BACKEND_MISMATCH: requested $(expected), representation records $(recorded)",
        ),
    )
    backend isa AugmentationAwareSewing &&
        !(
            representation.schema_version in (
                "1.0",
                "1.5",
                "1.6",
                "1.7",
                "1.8",
                "1.9",
                "1.10",
                "1.11",
                "1.12",
                "1.13",
                "1.14",
                "1.15",
                "1.16",
                "1.17",
            )
        ) &&
        throw(
            ArgumentError(
                "SEWING_BACKEND_MISMATCH: legacy schema $(representation.schema_version) cannot be relabeled as augmentation-aware",
            ),
        )
    return nothing
end

# Prevent old or cross-artifact representation/Z/U reuse under a new gauge label.
function _validate_wavefunction_gauge_identity(
    backend::AbstractWavefunctionGaugeBackend,
    gauge_hdf5,
    representation::BandRepresentation,
)
    expected = wavefunction_gauge_backend_key(backend)
    recorded = get(representation.conventions, "wavefunction_gauge_backend", "native_eigenstate")
    recorded == expected || throw(
        ArgumentError(
            "WAVEFUNCTION_GAUGE_BACKEND_MISMATCH: requested $(expected), " *
            "representation records $(recorded)",
        ),
    )
    return nothing
end

# Prevent native/symmetrized representations and downstream states from crossing authority.
function _validate_authoritative_hamiltonian_identity(
    authority::AbstractAuthoritativeHamiltonian,
    representation::BandRepresentation,
)
    expected = authoritative_hamiltonian_key(authority)
    recorded = get(representation.conventions, "authoritative_hamiltonian", "native_dft")
    recorded == expected || throw(
        ArgumentError(
            "HAMILTONIAN_REFERENCE_MISMATCH: requested $(expected), representation records $(recorded)",
        ),
    )
    return nothing
end

# Bind the gauge backend and artifact identity while preserving every representation array.
function _representation_with_wavefunction_gauge(
    representation::BandRepresentation,
    backend::AbstractWavefunctionGaugeBackend,
    authority::AbstractAuthoritativeHamiltonian,
    artifact_sha256,
    block_partition_metadata::AbstractDict = Dict{String, String}();
    gauge_reference = nothing,
)
    references=copy(representation.input_definitions)
    if gauge_reference !== nothing
        references["wavefunction_gauge"]=gauge_reference
    end
    conventions = Dict{String, String}(representation.conventions)
    conventions["wavefunction_gauge_backend"] = wavefunction_gauge_backend_key(backend)
    conventions["wavefunction_gauge_definition"] =
        artifact_sha256 === nothing ? "NOT_APPLICABLE" : String(artifact_sha256)
    conventions["authoritative_hamiltonian"] = authoritative_hamiltonian_key(authority)
    conventions["authoritative_hamiltonian_sha256"] =
        star_authoritative_hamiltonian_definition(authority)
    conventions["global_production_eligible"] = "false"
    merge!(
        conventions,
        Dict(string(key) => string(value) for (key, value) in block_partition_metadata),
    )
    return BandRepresentation(
        "1.9",
        representation.source_code,
        representation.spinor,
        representation.real_lattice,
        representation.reciprocal_lattice,
        representation.mp_grid,
        representation.kpoints_fractional,
        representation.energies_ev,
        representation.operations,
        representation.kpoint_map,
        representation.reciprocal_shifts,
        representation.sewing_matrices,
        representation.band_block_labels,
        representation.irreducible_indices,
        representation.full_to_irreducible,
        representation.full_to_operation;
        conventions,
        input_sha256 = representation.input_sha256,
        input_definitions = references,
        copy_arrays = false,
    )
end

# Final-TB covariance is a formal qualification gate. It deliberately does not
# inherit the finite-cutoff empirical budget used by dynamic projector checks.
_final_tb_hamiltonian_covariance_threshold(config::WannierizationConfig) =
    config.input.representation_tolerance

# A geometry-only qualification context, built after ordinary export. No band
# sewing data are asserted: the zero-band carrier supplies only the full crystal
# k action to the existing final-TB spectral check. It never enters the solver.
function _ordinary_posthoc_qualification_context(config, mesh_representation)
    basis = _configured_projection_basis(config.input)
    structure =
        config.input.geometry === nothing ?
        WannierProjection.crystal_structure(
            WannierProjection.read_wannier_win(something(config.input.win_file)),
        ) : config.input.geometry.structure
    inventory = detect_magnetic_symmetry_inventory(
        structure;
        include_time_reversal = config.input.source === nothing ? true :
                                config.input.source.include_time_reversal,
        symmetry_tolerance = config.input.symmetry_tolerance,
    )
    operations = inventory.operations
    plan = build_wannier_symmetry_plan(
        basis,
        operations;
        tolerance = config.input.target_center_matching_tolerance,
        construction_policy = :standard,
    )
    mesh_representation === nothing && throw(ArgumentError("ORDINARY_POSTHOC_WIN_MESH_UNAVAILABLE"))
    mesh = mesh_representation
    maximum(abs, structure.lattice - mesh.real_lattice) <= config.input.symmetry_tolerance ||
        throw(ArgumentError("ORDINARY_POSTHOC_WIN_LATTICE_MISMATCH"))
    basis.num_wannier ==
    (config.input.num_wannier == 0 ? basis.num_wannier : config.input.num_wannier) ||
        throw(ArgumentError("ORDINARY_POSTHOC_PROJECTION_DIMENSION_MISMATCH"))
    mapping, shifts = SymmetryFoundation.build_canonical_kpoint_action(
        operations,
        mesh.kpoints_fractional;
        tolerance = config.input.symmetry_tolerance,
    )
    ibz, full_ibz, full_operation = SymmetryFoundation.canonical_irreducible_star_plan(mapping)
    nk = size(mesh.kpoints_fractional, 1)
    representation = BandRepresentation(
        "1.0",
        :ordinary_posthoc_geometry,
        basis.spinor,
        mesh.real_lattice,
        mesh.reciprocal_lattice,
        mesh.mp_grid,
        mesh.kpoints_fractional,
        zeros(Float64, 0, nk),
        operations,
        mapping,
        shifts,
        zeros(ComplexF64, 0, 0, length(operations), nk),
        zeros(Int, 0, nk),
        ibz,
        full_ibz,
        full_operation;
        conventions = Dict(
            "authoritative_hamiltonian" =>
                authoritative_hamiltonian_key(config.input.authoritative_hamiltonian),
            "authoritative_hamiltonian_sha256" => star_authoritative_hamiltonian_definition(
                config.input.authoritative_hamiltonian,
            ),
            "sewing_role" => "NOT_EVALUATED_GEOMETRY_ONLY_POSTHOC",
            "symmetry_constraints_applied" => "false",
        ),
    )
    return (; representation, plan)
end

# Validate a discovered AMN provenance companion against the selected basis.
function _validate_amn_projection_contract(
    amn_filename::AbstractString,
    basis::WannierProjectionBasis,
)
    root, _ = splitext(abspath(amn_filename))
    provenance = root * ".amn-provenance.h5"
    isfile(provenance) || return nothing
    expected_contract =
        WannierProjection.projection_radial_transform_contract(basis.radial_transform)
    HDF5.h5open(provenance, "r") do handle
        attributes = HDF5.attributes(handle)
        String(read(attributes["schema"])) == "WannierNLQG.amn_provenance" ||
            throw(ArgumentError("AMN provenance has an unsupported schema"))
        Int(read(attributes["num_wannier"])) == basis.num_wannier &&
        Bool(read(attributes["spinor"])) == basis.spinor ||
            throw(ArgumentError("AMN provenance projection basis dimensions differ"))
        haskey(handle, "projection_expansion") ||
            throw(ArgumentError("AMN provenance requires complete projection data"))
        expansion = handle["projection_expansion"]
        length(keys(expansion)) == length(basis.blocks) ||
            throw(ArgumentError("AMN provenance projection block count differs"))
        for (index, block) in enumerate(basis.blocks)
            key = lpad(string(index), 6, '0')
            haskey(expansion, key) || throw(ArgumentError("AMN projection block missing"))
            group = expansion[key]
            values = HDF5.attributes(group)
            String(read(values["selector"])) == block.selector &&
            String(read(values["orbital_set"])) == block.orbital_set &&
            isequal(read(group["positions_fractional"]), block.positions_fractional) &&
            isequal(read(group["indices"]), block.indices) &&
            isequal(read(group["local_bases"]), block.local_bases) || throw(
                ArgumentError(
                    "AMN provenance projection basis does not match the configured basis",
                ),
            )
        end
        haskey(handle, "radial_transform") ||
            throw(ArgumentError("AMN provenance omits the radial transform contract"))
        radial_attributes = HDF5.attributes(handle["radial_transform"])
        for (key, value) in pairs(expected_contract)
            expected = value isa Symbol ? String(value) : value
            haskey(radial_attributes, String(key)) &&
            isequal(read(radial_attributes[String(key)]), expected) ||
                throw(ArgumentError("AMN provenance radial transform differs: $(key)"))
        end
    end
    return provenance
end

# Reconstruct an immutable config with the resolved projection basis and dimension.
function _config_with_projection_basis(config::WannierizationConfig, basis::WannierProjectionBasis)
    dimension = config.input.num_wannier == 0 ? basis.num_wannier : config.input.num_wannier
    return replace_wannierization_config(
        config;
        input = (projection_basis = basis, num_wannier = dimension),
    )
end

# Copy an immutable solver config with the resolved effective compatibility policy.
function _config_with_compatibility_policy(config::WannierizationConfig, policy::Symbol)
    return replace_wannierization_config(config; input = (compatibility_policy = policy,))
end

# Derive the native-VASP matrix-element authority from the exact solver windows.
function _native_vasp_paw_qualification_contract(config::WannierizationConfig)
    generated = Wannierization.uses_generated_native_eigenvalues(config.input)
    metadata_source =
        generated ? Wannierization.native_vasp_wannier_metadata(config.input.source) : nothing
    eig =
        generated ?
        IO.WannierEIG(
            size(metadata_source.energies_ev, 1),
            size(metadata_source.energies_ev, 2),
            metadata_source.energies_ev,
        ) : IO.read_wannier_eig(config.input.eig_file)
    band_block_labels = canonical_band_block_labels(eig.data, config.input.degeneracy_tolerance_ev)
    outer_masks, frozen_masks = window_masks_from_energies(config, eig.data, band_block_labels)
    scope = BandRepresentationQualificationScope(
        BitMatrix(hcat(outer_masks...)),
        BitMatrix(hcat(frozen_masks...));
        content_authentication = false,
    )
    metadata = Dict(
        "target_authority" => "outer_window",
        "parent_audit_policy" => "audit_only",
        "target_leakage_semantics" => TARGET_LEAKAGE_WEIGHT_SEMANTICS,
        "target_leakage_formula_definition" => TARGET_LEAKAGE_WEIGHT_FORMULA_DEFINITION,
        "target_leakage_threshold" => repr(5.0e-6),
        "outer_min_ev" => string(config.input.outer_min_ev),
        "outer_max_ev" => string(config.input.outer_max_ev),
        "frozen_min_ev" => string(config.input.frozen_min_ev),
        "frozen_max_ev" => string(config.input.frozen_max_ev),
        "degeneracy_tolerance_ev" => string(config.input.degeneracy_tolerance_ev),
        "window_closure" => "complete_degeneracy_blocks",
    )
    metadata["content_authentication"] = "NOT_PERFORMED"
    metadata["geometry_input_definition"] = _geometry_input_definition(config.input)
    # EIG values and source scientific arrays are carried by the actual preparation
    # objects; no digest-only source certificate is generated for this workflow.
    input_sha256 = Dict{String, String}()
    return (; scope, metadata, input_sha256)
end

# Derive native PAW PDWF qualification contract directly from finalized raw-AMN PDWF masks
# (with band_block_labels auto-expansion disabled) so PAW qualification, provenance HDF5,
# representation, solver, and checkpoint all bind to one identical finalized mask set.
function _native_vasp_pdwf_qualification_contract(
    config::WannierizationConfig,
    eig::IO.WannierEIG,
    raw_amn,
)
    pdwf = resolve_pdwf_config_windows(config, eig, raw_amn)
    scope = BandRepresentationQualificationScope(
        BitMatrix(hcat(pdwf.outer_masks...)),
        BitMatrix(hcat(pdwf.frozen_masks...));
        content_authentication = false,
    )
    metadata = Dict(
        "target_authority" => "outer_window",
        "parent_audit_policy" => "audit_only",
        "target_leakage_semantics" => TARGET_LEAKAGE_WEIGHT_SEMANTICS,
        "target_leakage_formula_definition" => TARGET_LEAKAGE_WEIGHT_FORMULA_DEFINITION,
        "target_leakage_threshold" => repr(5.0e-6),
        "outer_min_ev" => string(config.input.outer_min_ev),
        "outer_max_ev" => string(config.input.outer_max_ev),
        "frozen_min_ev" => string(config.input.frozen_min_ev),
        "frozen_max_ev" => string(config.input.frozen_max_ev),
        "degeneracy_tolerance_ev" => string(config.input.degeneracy_tolerance_ev),
        "window_closure" => "projectability_disentanglement_no_block_expansion",
        "pdwf_threshold_mode" => String(pdwf.resolution.mode),
        "pdwf_dis_proj_min" =>
            pdwf.resolution.dis_proj_min === nothing ? "NONE" : repr(pdwf.resolution.dis_proj_min),
        "pdwf_dis_proj_max" =>
            pdwf.resolution.dis_proj_max === nothing ? "NONE" : repr(pdwf.resolution.dis_proj_max),
        "content_authentication" => "NOT_PERFORMED",
        "geometry_input_definition" => _geometry_input_definition(config.input),
    )
    return scope, metadata
end

# Compare an external file-topology EIG with native wavefunction eigenvalues before PDWF window selection.
function _validate_file_topology_qe_eig(
    eig::IO.WannierEIG,
    native_energies::AbstractMatrix{<:Real};
    tolerance_ev::Float64 = 1.0e-5,
)
    size(eig.data) == size(native_energies) || throw(
        ArgumentError(
            "NATIVE_QE_EIG_DIMENSION_MISMATCH: supplied EIG $(size(eig.data)) disagrees with native eigenvalues $(size(native_energies))",
        ),
    )
    for kpoint in axes(eig.data, 2), band in axes(eig.data, 1)
        raw_ev = Float64(native_energies[band, kpoint])
        ext_ev = Float64(eig.data[band, kpoint])
        isfinite(raw_ev) && isfinite(ext_ev) && abs(raw_ev - ext_ev) <= tolerance_ev || throw(
            ArgumentError(
                "NATIVE_QE_EIG_SOURCE_MISMATCH: supplied EIG disagrees with native eigenvalues at kpoint=$(kpoint) band=$(band) (supplied=$(ext_ev), native=$(raw_ev))",
            ),
        )
    end
    return nothing
end

# Extract ordered native eigenvalues (eV) from a loaded wavefunction source.
function _native_source_energies_matrix(native)
    nk = length(native.kpoints)
    nk > 0 || throw(
        ArgumentError(
            "NATIVE_QE_EIG_DIMENSION_MISMATCH: native wavefunction source has no k-points",
        ),
    )
    nb = length(SymmetryFoundation.native_point_metadata(native, 1).energies_ev)
    energies = Matrix{Float64}(undef, nb, nk)
    for kpoint in 1:nk
        ev = SymmetryFoundation.native_point_metadata(native, kpoint).energies_ev
        length(ev) == nb || throw(
            ArgumentError(
                "NATIVE_QE_EIG_DIMENSION_MISMATCH: inconsistent band count at kpoint=$(kpoint)",
            ),
        )
        energies[:, kpoint] .= Float64.(ev)
    end
    return energies
end

# Fail-stop only on the authoritative target result; parent audit text is inert.
function _require_native_vasp_paw_qualification(
    result::VASPPAWMatrixElementResult,
    thresholds::VASPPAWParityThresholds;
    construction_policy::Symbol = :standard,
)
    validate_ordinary_construction_policy(construction_policy)
    all(isfinite, result.mmn.data) && all(isfinite, result.solver_amn.data) ||
        throw(ArgumentError("VASP_PAW_NONFINITE_MATRICES: no finite matrices are available"))
    for value in (result.radial_q_max_absolute, result.generalized_norm_max_absolute)
        value === nothing ||
            isfinite(value) ||
            throw(ArgumentError("VASP_PAW_NONFINITE_RESIDUAL: native comparison is not finite"))
    end
    for parity in (result.mmn_parity, result.amn_parity)
        parity === nothing && continue
        parity.finite &&
        all(isfinite, (parity.max_absolute, parity.root_mean_square, parity.relative_l2)) ||
            throw(ArgumentError("VASP_PAW_NONFINITE_PARITY: reference comparison is invalid"))
    end
    result.passed && return nothing
    engineering_failure = findfirst(
        diagnostic ->
            startswith(diagnostic, "VASP_PAW_DATA_REQUIRED") ||
            startswith(diagnostic, "VASP_PAW_RAW_COEFFICIENTS_REQUIRED"),
        result.diagnostics,
    )
    engineering_failure === nothing || throw(
        ArgumentError(
            "VASP_PAW_TARGET_SCOPE_QUALIFICATION_FAILED: " *
            result.diagnostics[something(engineering_failure)] *
            "; " *
            join(result.diagnostics, "; "),
        ),
    )
    return nothing
end

# Preserve each native PAW quality result independently of standard admission.
function _native_vasp_paw_gate_diagnostics(result::VASPPAWMatrixElementResult, thresholds)
    measurements = Pair{String, Union{Nothing, Float64}}[
        "radial_q_max_absolute" => result.radial_q_max_absolute,
        "generalized_norm_max_absolute" => result.generalized_norm_max_absolute,
        "amn_max_principal_angle_rad" => (result.amn_parity === nothing ? nothing :
                                          result.amn_max_principal_angle_rad),
        "amn_projector_max_absolute" => (result.amn_parity === nothing ? nothing :
                                         result.amn_projector_max_absolute),
    ]
    for (prefix, parity) in (("mmn", result.mmn_parity), ("amn", result.amn_parity))
        for (suffix, field) in (
            ("max_absolute", :max_absolute),
            ("rms", :root_mean_square),
            ("relative_l2", :relative_l2),
        )
            push!(
                measurements,
                prefix * "_" * suffix =>
                    (parity === nothing ? nothing : getproperty(parity, field)),
            )
        end
    end
    return WannierizationDiagnostic[
        WannierizationDiagnostic(
            :NATIVE_PAW_QUALITY_CHECK,
            value !== nothing && value <= getproperty(thresholds, Symbol(metric)) ? :info :
            :warning,
            "Native PAW quality measurement retained; quality review is recommended.";
            context = Dict(
                "stage" => "matrix_preparation",
                "metric" => metric,
                "value" => value === nothing ? "NOT_AVAILABLE" : string(value),
                "threshold" => string(getproperty(thresholds, Symbol(metric))),
                "gate_result" =>
                    value === nothing ? "NOT_AVAILABLE" :
                    (value <= getproperty(thresholds, Symbol(metric)) ? "PASS" : "FAIL"),
                "action" => "CONTINUE_STANDARD",
                "construction_policy" => "standard",
            ),
        ) for (metric, value) in measurements
    ]
end

# Keep native QE quality residuals separate from data, rank, and propagation identity failures.
function _require_native_qe_paw_qualification(
    result::Wannierization.QEPAWMatrixElementResult;
    construction_policy::Symbol = :standard,
    propagation_identity::Bool = false,
)
    validate_ordinary_construction_policy(construction_policy)
    all(isfinite, result.mmn.data) && all(isfinite, result.amn.data) ||
        throw(ArgumentError("QE_PAW_NONFINITE_MATRICES: no finite matrices are available"))
    isfinite(result.generalized_norm_max_absolute) ||
        throw(ArgumentError("QE_PAW_NONFINITE_METRIC: norm residual is nonfinite"))
    for kpoint in axes(result.amn.data, 3)
        singular = svdvals(Matrix(@view result.amn.data[:, :, kpoint]))
        length(singular) >= result.amn.num_wannier &&
        count(value -> value > 1.0e-12 * maximum(singular), singular) >= result.amn.num_wannier ||
            throw(ArgumentError("QE_PAW_AMN_RANK_DEFICIENT: target subspace is unavailable"))
    end
    for parity in (result.mmn_parity, result.amn_parity)
        parity === nothing && continue
        parity.finite &&
        all(isfinite, (parity.max_absolute, parity.root_mean_square, parity.relative_l2)) ||
            throw(ArgumentError("QE_PAW_NONFINITE_PARITY: reference comparison is invalid"))
    end
    result.passed && return nothing
    quality_codes =
        propagation_identity ? ("QE_GENERALIZED_NORM_FAILED",) :
        ("QE_GENERALIZED_NORM_FAILED", "QE_PAW_MMN_PARITY_FAILED", "QE_PAW_AMN_PARITY_FAILED")
    hard_failures = filter(result.diagnostics) do diagnostic
        (
            startswith(diagnostic, "QE_") ||
            startswith(diagnostic, "PAW_PROPAGATION_IMPLEMENTATION_HOLD")
        ) && !(diagnostic in quality_codes)
    end
    isempty(hard_failures) || throw(ArgumentError(join(hard_failures, "; ")))
    if result.amn_parity !== nothing
        all(isfinite, (result.amn_max_principal_angle_rad, result.amn_projector_max_absolute)) ||
            throw(ArgumentError("QE_PAW_INVALID_REFERENCE_SUBSPACE: comparison is not finite"))
        for diagnostic in result.diagnostics
            startswith(diagnostic, "amn_minimum_rank=") || continue
            parsed = tryparse(Int, split(diagnostic, '='; limit = 2)[2])
            parsed !== nothing && parsed >= result.amn.num_wannier || throw(
                ArgumentError("QE_PAW_REFERENCE_RANK_DEFICIENT: reference target rank differs"),
            )
        end
    end
    any(diagnostic -> diagnostic in quality_codes, result.diagnostics) && return nothing
    prefix =
        propagation_identity ?
        "PAW_PROPAGATION_IMPLEMENTATION_HOLD: completed QE MMN/AMN are standard; " :
        "QE_AUGMENTATION_METRIC_REQUIRED: native QE MMN/AMN are standard; "
    throw(ArgumentError(prefix * join(result.diagnostics, "; ")))
end

# Persist the original QE quality measurements without assigning implementation failures new status.
function _native_qe_paw_gate_diagnostics(
    result::Wannierization.QEPAWMatrixElementResult,
    thresholds,
)
    measurements = Pair{String, Union{Nothing, Float64}}[
        "generalized_norm_max_absolute" => result.generalized_norm_max_absolute,
        "amn_max_principal_angle_rad" => (result.amn_parity === nothing ? nothing :
                                          result.amn_max_principal_angle_rad),
        "amn_projector_max_absolute" => (result.amn_parity === nothing ? nothing :
                                         result.amn_projector_max_absolute),
    ]
    for (prefix, parity) in (("mmn", result.mmn_parity), ("amn", result.amn_parity))
        for (suffix, field) in (
            ("max_absolute", :max_absolute),
            ("rms", :root_mean_square),
            ("relative_l2", :relative_l2),
        )
            push!(
                measurements,
                prefix * "_" * suffix =>
                    (parity === nothing ? nothing : getproperty(parity, field)),
            )
        end
    end
    return WannierizationDiagnostic[
        WannierizationDiagnostic(
            :NATIVE_QE_PAW_QUALITY_CHECK,
            value !== nothing && value <= getproperty(thresholds, Symbol(metric)) ? :info :
            :warning,
            "Native QE PAW quality measurement retained; quality review is recommended.";
            context = Dict(
                "stage" => "matrix_preparation",
                "metric" => metric,
                "value" => value === nothing ? "NOT_AVAILABLE" : string(value),
                "threshold" => string(getproperty(thresholds, Symbol(metric))),
                "gate_result" =>
                    value === nothing ? "NOT_AVAILABLE" :
                    (value <= getproperty(thresholds, Symbol(metric)) ? "PASS" : "FAIL"),
                "action" => "CONTINUE_STANDARD",
                "construction_policy" => "standard",
            ),
        ) for (metric, value) in measurements
    ]
end

# Expand domain records into actual values without display abbreviations or addresses.
function _native_acceptance_value(value)
    value isa Union{Number, AbstractString, Symbol, Nothing, Bool} && return value
    value isa AbstractArray && return map(_native_acceptance_value, value)
    value isa Union{Tuple, NamedTuple} && return map(_native_acceptance_value, value)
    value isa AbstractDict && return Dict(k => _native_acceptance_value(v) for (k, v) in value)
    value isa Function && throw(ArgumentError("NATIVE_ACCEPTANCE_CALLABLE_INPUT_UNSUPPORTED"))
    isstructtype(typeof(value)) || throw(ArgumentError("NATIVE_ACCEPTANCE_INPUT_UNSUPPORTED"))
    return (
        type = string(typeof(value)),
        fields = [
            (name, _native_acceptance_value(getfield(value, name))) for
            name in fieldnames(typeof(value))
        ],
    )
end

"""Stream complete source bytes with framing and unchanged-source observations."""
function _write_native_acceptance_inputs(stream, config, basis, files)
    is_pdwf = pdwf_enabled(config)
    omitted_fields =
        is_pdwf ? (:preparation_execution,) :
        (:preparation_execution, :dis_proj_min, :dis_proj_max, :dis_proj_auto)
    fields = [
        (name, getfield(config.input, name)) for
        name in fieldnames(typeof(config.input)) if !(name in omitted_fields)
    ]
    schema_tag =
        is_pdwf ? "wanniernlqg.native-acceptance-input/2+pdwf-scope/1" :
        "wanniernlqg.native-acceptance-input/2"
    IO.write_native_definition_value(
        stream,
        (
            schema_tag,
            _native_acceptance_value(fields),
            WannierProjection.projection_basis_input_values(basis),
        ),
    )
    _write_native_acceptance_files(stream, files)
    return nothing
end

# Serialize sorted unique artifact paths, sizes and observed file bytes into the native input definition.
function _write_native_acceptance_files(stream, files)
    paths = sort!(unique(realpath.(files)))
    IO.write_native_definition_value(stream, length(paths))
    scratch = Vector{UInt8}(undef, 65536)
    for path in paths
        IO.with_scientific_source(path) do filename
            IO.write_native_definition_value(stream, (path, filesize(filename)))
            open(filename, "r") do input
                while !eof(input)
                    count = readbytes!(input, scratch, length(scratch))
                    write(stream, @view scratch[1:count])
                end
            end
        end
    end
    return nothing
end

# Collect the resolved MMN, optional AMN/gauge files and existing PAW artifacts needed by native restore.
function _native_resolved_artifacts(resolved)
    artifacts = String[resolved.mmn_file]
    for name in (:amn_file, :raw_amn_file, :gauge_provenance_file)
        value = getproperty(resolved, name)
        value === nothing || push!(artifacts, String(value))
    end
    if resolved.paw_result !== nothing
        append!(artifacts, filter(isfile, collect(values(resolved.paw_result.artifacts))))
    end
    return sort!(unique(realpath.(artifacts)))
end

# Reject nonfinite accepted MMN or AMN values before they enter the restored solver state.
function _validate_native_resolved_values(resolved)
    all(isfinite, resolved.mmn.data) || throw(ArgumentError("ACCEPTED_MATRIX_NONFINITE"))
    resolved.amn === nothing ||
        all(isfinite, resolved.amn) ||
        throw(ArgumentError("ACCEPTED_MATRIX_NONFINITE"))
    hasproperty(resolved, :raw_amn) &&
        resolved.raw_amn !== nothing &&
        !all(isfinite, resolved.raw_amn) &&
        throw(ArgumentError("ACCEPTED_MATRIX_NONFINITE"))
    return nothing
end

# Read fixed-width HDF5 string attributes safely even above 1 MB.
function _read_acceptance_hdf5_string_attr(attributes, key::AbstractString)
    attribute = attributes[key]
    datatype = HDF5.datatype(attribute)
    try
        width = HDF5.API.h5t_get_size(datatype.id)
        if width > 1_000_000
            size(attribute) == () &&
            HDF5.API.h5t_get_class(datatype.id) == HDF5.API.H5T_STRING &&
            !HDF5.API.h5t_is_variable_str(datatype.id) || throw(
                ArgumentError("ACCEPTED_MATRIX_PDWF_QUALIFICATION_MISMATCH: invalid attribute"),
            )
            bytes = Vector{UInt8}(undef, Int(width))
            GC.@preserve bytes HDF5.API.h5a_read(attribute.id, datatype.id, pointer(bytes))
            while !isempty(bytes) && bytes[end] == 0x00
                pop!(bytes)
            end
            return String(bytes)
        end
        return String(read(attribute))
    finally
        close(datatype)
        close(attribute)
    end
end

# Verify that a restored PDWF native PAW artifact was qualified with the finalized PDWF dual masks.
function _validate_restored_pdwf_paw_qualification(resolved, config::WannierizationConfig)
    pdwf_enabled(config) || return nothing
    paw_result = resolved.paw_result
    paw_result === nothing && return nothing
    eig = if Wannierization.uses_generated_native_eigenvalues(config.input)
        expected = Wannierization.generated_native_eigenvalue_path(config.input)
        haskey(paw_result.artifacts, "eig") && abspath(paw_result.artifacts["eig"]) == expected || throw(
            ArgumentError(
                "ACCEPTED_MATRIX_PDWF_QUALIFICATION_MISMATCH: missing owned generated EIG artifact",
            ),
        )
        IO.read_wannier_eig(expected)
    else
        IO.read_wannier_eig(config.input.eig_file)
    end
    raw_amn =
        hasproperty(resolved, :raw_amn) && resolved.raw_amn !== nothing ? resolved.raw_amn :
        resolved.amn
    raw_amn !== nothing || throw(
        ArgumentError(
            "ACCEPTED_MATRIX_PDWF_QUALIFICATION_MISMATCH: restored matrix reference lacks raw AMN",
        ),
    )
    pdwf = resolve_pdwf_config_windows(config, eig, raw_amn)
    expected_outer = BitMatrix(hcat(pdwf.outer_masks...))
    expected_frozen = BitMatrix(hcat(pdwf.frozen_masks...))
    expected_outer_def = SymmetryFoundation.qualification_mask_definition(expected_outer)
    expected_frozen_def = SymmetryFoundation.qualification_mask_definition(expected_frozen)
    haskey(paw_result.artifacts, "provenance_hdf5") &&
    isfile(paw_result.artifacts["provenance_hdf5"]) || throw(
        ArgumentError(
            "ACCEPTED_MATRIX_PDWF_QUALIFICATION_MISMATCH: restored PAW provenance HDF5 is missing",
        ),
    )
    HDF5.h5open(paw_result.artifacts["provenance_hdf5"], "r") do handle
        haskey(handle, "qualification_scope") || throw(
            ArgumentError(
                "ACCEPTED_MATRIX_PDWF_QUALIFICATION_MISMATCH: restored PAW provenance lacks qualification_scope",
            ),
        )
        top_attrs = HDF5.attributes(handle)
        authority = if haskey(top_attrs, "target_authority")
            _read_acceptance_hdf5_string_attr(top_attrs, "target_authority")
        elseif haskey(top_attrs, "qualification_authority")
            _read_acceptance_hdf5_string_attr(top_attrs, "qualification_authority")
        else
            ""
        end
        parent_policy =
            haskey(top_attrs, "parent_audit_policy") ?
            _read_acceptance_hdf5_string_attr(top_attrs, "parent_audit_policy") : ""
        authority == "outer_window" && parent_policy == "audit_only" || throw(
            ArgumentError(
                "ACCEPTED_MATRIX_PDWF_QUALIFICATION_MISMATCH: restored PAW provenance has incompatible target_authority=$(authority) or parent_audit_policy=$(parent_policy)",
            ),
        )
        scope_group = handle["qualification_scope"]
        scope_attrs = HDF5.attributes(scope_group)
        haskey(scope_attrs, "outer_mask_definition") &&
        haskey(scope_attrs, "frozen_mask_definition") &&
        haskey(scope_group, "outer_mask") &&
        haskey(scope_group, "frozen_mask") || throw(
            ArgumentError(
                "ACCEPTED_MATRIX_PDWF_QUALIFICATION_MISMATCH: restored qualification_scope is incomplete",
            ),
        )
        saved_outer_def = _read_acceptance_hdf5_string_attr(scope_attrs, "outer_mask_definition")
        saved_frozen_def = _read_acceptance_hdf5_string_attr(scope_attrs, "frozen_mask_definition")
        saved_outer = BitMatrix(read(scope_group["outer_mask"]) .!= 0)
        saved_frozen = BitMatrix(read(scope_group["frozen_mask"]) .!= 0)
        saved_outer_def == expected_outer_def &&
        saved_frozen_def == expected_frozen_def &&
        saved_outer == expected_outer &&
        saved_frozen == expected_frozen || throw(
            ArgumentError(
                "ACCEPTED_MATRIX_PDWF_QUALIFICATION_MISMATCH: restored PAW qualification masks disagree with finalized PDWF masks",
            ),
        )
        if haskey(scope_attrs, "window_closure")
            closure_mode = _read_acceptance_hdf5_string_attr(scope_attrs, "window_closure")
            closure_mode == "projectability_disentanglement_no_block_expansion" || throw(
                ArgumentError(
                    "ACCEPTED_MATRIX_PDWF_QUALIFICATION_MISMATCH: restored PAW provenance recorded incompatible window_closure=$(closure_mode)",
                ),
            )
        end
    end
    return nothing
end

"""Restore only complete actual input and artifact definitions, without content authentication."""
function _restore_accepted_matrix_reference(reference, config, basis, files)
    get(reference, "schema", "") == "native-matrix-acceptance-v2" || throw(
        ArgumentError(
            "ACCEPTED_MATRIX_REFERENCE_ACTUAL_INPUTS_REQUIRED: explicit source-backed migration is required",
        ),
    )
    get(reference, "content_authentication", "") == "NOT_PERFORMED" ||
        throw(ArgumentError("ACCEPTED_MATRIX_REFERENCE_SCHEMA_MISMATCH"))
    saved = IO.read_preparation_checkpoint(String(reference["path"]), "native-matrix-acceptance/2")
    saved === nothing && throw(ArgumentError("ACCEPTED_MATRIX_REFERENCE_UNREADABLE"))
    keys(saved) == (:resolved, :inputs, :artifacts, :artifact_definitions) ||
        throw(ArgumentError("ACCEPTED_MATRIX_REFERENCE_SCHEMA_MISMATCH"))
    IO.validate_scientific_input_definition_bytes(
        saved.inputs;
        mismatch_error = "ACCEPTED_MATRIX_REFERENCE_INPUT_MISMATCH",
    ) do stream
        _write_native_acceptance_inputs(stream, config, basis, files)
    end
    saved.artifacts == _native_resolved_artifacts(saved.resolved) ||
        throw(ArgumentError("ACCEPTED_MATRIX_ARTIFACT_INVENTORY_MISMATCH"))
    IO.validate_scientific_input_definition_bytes(
        saved.artifact_definitions;
        mismatch_error = "ACCEPTED_MATRIX_ARTIFACT_DRIFT",
    ) do stream
        _write_native_acceptance_files(stream, saved.artifacts)
    end
    _validate_native_resolved_values(saved.resolved)
    _validate_restored_pdwf_paw_qualification(saved.resolved, config)
    return merge(saved.resolved, (accepted_matrix_reference = copy(reference),))
end

"""Publish a fresh owned acceptance record; never reuse a digest-only implementation cache."""
function _capture_native_matrix_acceptance(builder, config, basis, files, artifact_dir)
    root = joinpath(artifact_dir, "accepted-matrix-resolution-v2")
    mkpath(root)
    directory = mktempdir(root; cleanup = false)
    inputs = IO.scientific_input_definition_bytes(; directory) do stream
        _write_native_acceptance_inputs(stream, config, basis, files)
    end
    resolved = builder()
    _validate_native_resolved_values(resolved)
    # Generation must not modify the declared scientific source inputs.
    IO.validate_scientific_input_definition_bytes(
        inputs;
        mismatch_error = "NATIVE_INPUT_CHANGED_DURING_GENERATION",
    ) do stream
        _write_native_acceptance_inputs(stream, config, basis, files)
    end
    artifacts = _native_resolved_artifacts(resolved)
    artifact_definitions = IO.scientific_input_definition_bytes(; directory) do stream
        _write_native_acceptance_files(stream, artifacts)
    end
    path = joinpath(directory, "accepted.bin")
    IO.write_preparation_checkpoint(
        path,
        "native-matrix-acceptance/2",
        (; resolved, inputs, artifacts, artifact_definitions),
    )
    reference = Dict(
        "schema" => "native-matrix-acceptance-v2",
        "content_authentication" => "NOT_PERFORMED",
        "path" => abspath(path),
    )
    return merge(resolved, (accepted_matrix_reference = reference,))
end

"""Enumerate the same complete native sources for generation and explicit input reuse."""
function _native_matrix_source_files(config::WannierizationConfig)
    configured = config.input.matrix_elements
    files = collect(values(native_preparation_source_files(config.input.source)))
    if config.input.source isa VASPWavefunctionSource
        outcar = config.input.source.outcar_file
        outcar === nothing || push!(files, something(outcar))
    end
    for name in fieldnames(typeof(configured))
        name == :artifact_dir && continue
        value = getfield(configured, name)
        value isa AbstractString && isfile(value) && push!(files, String(value))
    end
    for value in (
        Wannierization.uses_generated_native_eigenvalues(config.input) ? nothing :
        config.input.eig_file,
        config.input.win_file,
        config.input.band_representation_hdf5,
        config.input.wavefunction_gauge_hdf5,
    )
        value === nothing || (isfile(value) && push!(files, String(value)))
    end
    return files
end

"""Reuse native matrices at the main solver and target entries before invoking a generator."""
function _resolve_wannier_matrix_elements(
    config::WannierizationConfig,
    basis::WannierProjectionBasis;
    generator = _generate_or_read_wannier_matrix_elements,
    accepted_result = nothing,
    implementation_catalog = preparation_implementation_paths,
)
    configured = config.input.matrix_elements
    owned_native = Wannierization.uses_generated_native_eigenvalues(config.input)
    is_native = configured isa Union{NativeQEPAWMatrices, NativeVASPPAWMatrices}
    if is_native && accepted_result !== nothing
        haskey(accepted_result.input_summary, "native_matrix_acceptance_json") ||
            throw(ArgumentError("NATIVE_RESTART_ACTUAL_INPUTS_REQUIRED"))
        accepted_result.status in
        (COMPLETED, COMPLETED_WITH_WARNINGS, Wannierization.MAX_ITERATIONS) ||
            throw(ArgumentError("ACCEPTED_OPERATOR_CHECKPOINT_NOT_TERMINAL"))
    elseif !is_native || (
        !owned_native && (
            config.input.preparation_execution.mode == :dense_reference ||
            !config.input.preparation_execution.resume
        )
    )
        return generator(config, basis)
    end
    files = _native_matrix_source_files(config)
    if accepted_result !== nothing &&
       haskey(accepted_result.input_summary, "native_matrix_acceptance_json")
        reference = JSON3.read(
            accepted_result.input_summary["native_matrix_acceptance_json"],
            Dict{String, String},
        )
        return _restore_accepted_matrix_reference(reference, config, basis, files)
    end
    return _capture_native_matrix_acceptance(config, basis, files, configured.artifact_dir) do
        generator(config, basis)
    end
end

# Resolve old MMN/AMN fields or one typed matrix-element source before solver entry.
function _generate_or_read_wannier_matrix_elements(
    config::WannierizationConfig,
    basis::WannierProjectionBasis,
)
    configured = config.input.matrix_elements
    if configured === nothing && config.input.amn_file !== nothing
        configured = ExternalOverlapProjectionMatrices(
            config.input.mmn_file,
            something(config.input.amn_file),
        )
    end
    if configured === nothing
        config.solver.initialization == :amn &&
            config.input.source isa VASPWavefunctionSource &&
            throw(
                ArgumentError(
                    "VASP_PAW_AMN_REQUIRED: VASP initialization cannot fall back to pseudo AMN",
                ),
            )
        return (
            mmn = IO.read_wannier_mmn(config.input.mmn_file),
            amn = nothing,
            raw_amn = nothing,
            mmn_file = config.input.mmn_file,
            amn_file = nothing,
            raw_amn_file = nothing,
            source_kind = "legacy_mmn_only",
            paw_result = nothing,
            gauge_provenance_file = nothing,
        )
    elseif configured isa ExternalOverlapProjectionMatrices
        external = configured::ExternalOverlapProjectionMatrices
        _validate_amn_projection_contract(external.amn_file, basis)
        amn_data = read_wannier_amn(external.amn_file)
        return (
            mmn = IO.read_wannier_mmn(external.mmn_file),
            amn = amn_data,
            raw_amn = amn_data,
            mmn_file = external.mmn_file,
            amn_file = external.amn_file,
            raw_amn_file = nothing,
            source_kind = "external_overlap_projection",
            paw_result = nothing,
            gauge_provenance_file = nothing,
        )
    end

    if configured isa NativeQEPAWMatrices
        native_source = configured::NativeQEPAWMatrices
        config.input.source isa QuantumEspressoWavefunctionSource || throw(
            ArgumentError(
                "QE_AUGMENTATION_METRIC_REQUIRED: native QE matrices require a QE source",
            ),
        )
        if native_source.topology !== nothing
            Wannierization.generated_native_eigenvalue_path(config.input)
            geometry = something(config.input.geometry)
            current = Wannierization.native_qe_wannier_metadata(config.input.source)
            actual = current.structure
            frozen = geometry.structure
            frozen.species == actual.species &&
            isapprox(frozen.lattice, actual.lattice; atol = 1e-10, rtol = 0) &&
            isapprox(
                frozen.positions_fractional,
                actual.positions_fractional;
                atol = 1e-10,
                rtol = 0,
            ) &&
            isequal(frozen.magnetic_moments_cartesian, actual.magnetic_moments_cartesian) &&
            size(geometry.kpoints_fractional) == size(current.kpoints_fractional) &&
            isapprox(
                geometry.kpoints_fractional,
                current.kpoints_fractional;
                atol = 1e-10,
                rtol = 0,
            ) || throw(ArgumentError("NATIVE_GEOMETRY_SOURCE_DRIFT"))
        end
        mkpath(native_source.artifact_dir)
        is_pdwf_qe = pdwf_enabled(config)
        pdwf_amn_path =
            is_pdwf_qe ? joinpath(native_source.artifact_dir, "native_qe_paw.pdwf.amn") : nothing
        qe_generated_eig = Wannierization.uses_generated_native_eigenvalues(config.input)
        qe_supplied_eig =
            is_pdwf_qe && !qe_generated_eig ? IO.read_wannier_eig(config.input.eig_file) : nothing
        qe_pdwf_scope_builder = if is_pdwf_qe
            (raw_pdwf_amn, native_energies) -> begin
                eig_for_scope = if qe_generated_eig
                    IO.WannierEIG(
                        size(native_energies, 1),
                        size(native_energies, 2),
                        Matrix{Float64}(native_energies),
                    )
                else
                    _validate_file_topology_qe_eig(something(qe_supplied_eig), native_energies)
                    something(qe_supplied_eig)
                end
                pdwf = resolve_pdwf_config_windows(config, eig_for_scope, raw_pdwf_amn)
                BandRepresentationQualificationScope(
                    BitMatrix(hcat(pdwf.outer_masks...)),
                    BitMatrix(hcat(pdwf.frozen_masks...));
                    content_authentication = false,
                )
            end
        else
            nothing
        end
        result = generate_qe_paw_matrix_elements(
            config.input.source::QuantumEspressoWavefunctionSource,
            native_source.topology === nothing ? something(native_source.nnkp_file) :
            native_source.topology;
            artifact_dir = native_source.artifact_dir,
            oracle_mmn_file = native_source.oracle_mmn_file,
            oracle_amn_file = native_source.oracle_amn_file,
            thresholds = native_source.thresholds,
            require_oracle = native_source.require_oracle,
            pdwf_amn_path = pdwf_amn_path,
            pdwf_scope_builder = qe_pdwf_scope_builder,
        )
        _require_native_qe_paw_qualification(
            result;
            construction_policy = config.input.construction_policy,
        )
        raw_amn_data = pdwf_amn_path === nothing ? result.amn.data : read_wannier_amn(pdwf_amn_path)
        return (
            mmn = result.mmn,
            amn = result.amn.data,
            raw_amn = raw_amn_data,
            mmn_file = result.artifacts["mmn"],
            amn_file = result.artifacts["amn"],
            raw_amn_file = pdwf_amn_path === nothing ? result.artifacts["amn"] : pdwf_amn_path,
            source_kind = "native_qe_paw",
            paw_result = result,
            gauge_provenance_file = nothing,
        )
    end

    native_source = configured::NativeVASPPAWMatrices
    config.input.source isa VASPWavefunctionSource ||
        throw(ArgumentError("VASP_PAW_DATA_REQUIRED: native PAW matrices require a VASP source"))
    mkpath(native_source.artifact_dir)
    mmn_file = joinpath(native_source.artifact_dir, "native_paw.mmn")
    raw_amn_file = joinpath(native_source.artifact_dir, "native_paw.amn")
    amn_file = joinpath(native_source.artifact_dir, "native_paw.wannierization.amn")
    provenance_file = joinpath(native_source.artifact_dir, "native_paw.provenance.h5")
    is_pdwf_vasp = pdwf_enabled(config)
    vasp_qualification_scope = nothing
    vasp_qualification_metadata = Dict{String, String}()
    vasp_qualification_input_definitions = Dict{String, String}()
    vasp_pdwf_scope_builder = nothing
    if is_pdwf_vasp
        vasp_generated_eig = Wannierization.uses_generated_native_eigenvalues(config.input)
        vasp_eig = if vasp_generated_eig
            meta_v = Wannierization.native_vasp_wannier_metadata(config.input.source)
            IO.WannierEIG(
                size(meta_v.energies_ev, 1),
                size(meta_v.energies_ev, 2),
                meta_v.energies_ev,
            )
        else
            loaded_v_eig = IO.read_wannier_eig(config.input.eig_file)
            _validate_file_topology_vasp_eig_against_source(config, loaded_v_eig)
            loaded_v_eig
        end
        vasp_pdwf_scope_builder =
            raw_amn -> _native_vasp_pdwf_qualification_contract(config, vasp_eig, raw_amn)
    else
        qualification = _native_vasp_paw_qualification_contract(config)
        vasp_qualification_scope = qualification.scope
        vasp_qualification_metadata = qualification.metadata
        vasp_qualification_input_definitions = qualification.input_sha256
    end
    result = generate_vasp_paw_matrix_elements_impl(
        config.input.source::VASPWavefunctionSource,
        basis,
        native_source.topology === nothing ? something(native_source.topology_mmn_file) :
        native_source.topology;
        output_mmn_file = mmn_file,
        output_amn_file = raw_amn_file,
        output_solver_amn_file = amn_file,
        provenance_hdf5 = provenance_file,
        oracle_mmn_file = native_source.oracle_mmn_file,
        oracle_amn_file = native_source.oracle_amn_file,
        thresholds = native_source.thresholds,
        require_oracle = native_source.require_oracle,
        qualification_scope = vasp_qualification_scope,
        qualification_metadata = vasp_qualification_metadata,
        qualification_input_definitions = vasp_qualification_input_definitions,
        pdwf_scope_builder = vasp_pdwf_scope_builder,
    )
    _require_native_vasp_paw_qualification(
        result,
        native_source.thresholds;
        construction_policy = config.input.construction_policy,
    )
    return (
        mmn = result.mmn,
        amn = result.solver_amn.data,
        raw_amn = result.amn.data,
        mmn_file = mmn_file,
        amn_file = amn_file,
        raw_amn_file,
        source_kind = "native_vasp_paw",
        paw_result = result,
        gauge_provenance_file = nothing,
    )
end

"""Select the MMN that authoritatively certifies full-profile source operators."""
function _operator_oracle_mmn_file(resolved_matrices)
    paw_result = resolved_matrices.paw_result
    if paw_result !== nothing && haskey(paw_result.artifacts, "mmn")
        return String(paw_result.artifacts["mmn"])
    end
    return String(resolved_matrices.mmn_file)
end

"""Prepare the shared operator target before any uIu/uHu/sIu/sHu generation."""
function prepare_wannier_operator_target_contract(original_config::WannierizationConfig)
    validate_wannierization_config(original_config)
    # A qualified-source delivery contract is needed whenever the resolved selection
    # binds `:operator_target_contract`, not only for the historical `:full` profile.
    operator_output_requires_target_contract(original_config) ||
        throw(ArgumentError("OPERATOR_TARGET_CONTRACT_REQUIRES_QUALIFIED_SOURCE_SELECTION"))
    generated_eig = Wannierization.uses_generated_native_eigenvalues(original_config.input)
    eig = generated_eig ? nothing : IO.read_wannier_eig(original_config.input.eig_file)
    basis = _configured_projection_basis(original_config.input)
    config = _config_with_projection_basis(original_config, basis)
    resolved_matrices = _resolve_wannier_matrix_elements(config, basis)
    if generated_eig
        expected = Wannierization.generated_native_eigenvalue_path(config.input)
        resolved_matrices.paw_result !== nothing &&
        abspath(resolved_matrices.paw_result.artifacts["eig"]) == expected ||
            throw(ArgumentError("owned native generated EIG artifact binding mismatch"))
        eig = IO.read_wannier_eig(expected)
    end
    precomputed_window_masks = nothing
    if pdwf_enabled(config)
        raw_amn =
            hasproperty(resolved_matrices, :raw_amn) && resolved_matrices.raw_amn !== nothing ?
            resolved_matrices.raw_amn : resolved_matrices.amn
        if raw_amn === nothing
            native_for_pdwf =
                read_native_source(something(config.input.source); purpose = :physical_overlap)
            if !generated_eig && config.input.source isa QuantumEspressoWavefunctionSource
                _validate_file_topology_qe_eig(eig, _native_source_energies_matrix(native_for_pdwf))
            end
            raw_amn = generate_amn(native_for_pdwf, basis; normalize_trials = true)
        end
        pdwf_resolved = resolve_pdwf_config_windows(config, eig, raw_amn)
        precomputed_window_masks = (pdwf_resolved.outer_masks, pdwf_resolved.frozen_masks)
    end
    return wannier_operator_target_contract(
        config,
        eig,
        resolved_matrices.mmn,
        _operator_oracle_mmn_file(resolved_matrices),
        resolved_matrices.mmn_file;
        precomputed_window_masks,
    )
end

# Copy actual representation values with an explicit non-authenticated input definition.
function _representation_with_input_definition(
    representation::BandRepresentation,
    geometry_definition::String,
)
    return BandRepresentation(
        representation.schema_version,
        representation.source_code,
        representation.spinor,
        representation.real_lattice,
        representation.reciprocal_lattice,
        representation.mp_grid,
        representation.kpoints_fractional,
        representation.energies_ev,
        representation.operations,
        representation.kpoint_map,
        representation.reciprocal_shifts,
        representation.sewing_matrices,
        representation.band_block_labels,
        representation.irreducible_indices,
        representation.full_to_irreducible,
        representation.full_to_operation;
        conventions = merge(
            representation.conventions,
            Dict(
                "content_authentication" => "NOT_PERFORMED",
                "geometry_input_definition" => geometry_definition,
            ),
        ),
        input_sha256 = Dict{String, String}(),
        input_definitions = representation.input_definitions,
        copy_arrays = false,
    )
end

# Seal the unified mode contract into every newly prepared representation.
_requested_wannierization_mode(config::WannierizationConfig) = config.input.wannierization_mode
# Read the preparation-specific mode without routing through the SAWF groups.
_requested_wannierization_mode(config::BandRepresentationPreparationConfig) =
    config.wannierization_mode

# Persist the requested and effective modes in the prepared representation.
function _representation_with_mode_contract(
    representation::BandRepresentation,
    config::Union{WannierizationConfig, BandRepresentationPreparationConfig};
    preserve_public_origin_absence::Bool = false,
    copy_arrays::Bool = true,
)
    conventions = Dict{String, String}(representation.conventions)
    if !preserve_public_origin_absence
        conventions["pre_unified_schema_version"] =
            representation.schema_version == "1.0" ?
            get(conventions, "pre_unified_schema_version", representation.schema_version) :
            representation.schema_version
    end
    conventions["requested_wannierization_mode"] = String(_requested_wannierization_mode(config))
    conventions["effective_wannierization_mode"] = String(effective_wannierization_mode(config))
    conventions["representation_source"] = String(representation_source(config))
    conventions["symmetry_constraints_applied"] =
        string(symmetry_constraints_applied(config, representation))
    delete!(conventions, "symmetry_mode")
    return BandRepresentation(
        "1.16",
        representation.source_code,
        representation.spinor,
        representation.real_lattice,
        representation.reciprocal_lattice,
        representation.mp_grid,
        representation.kpoints_fractional,
        representation.energies_ev,
        representation.operations,
        representation.kpoint_map,
        representation.reciprocal_shifts,
        representation.sewing_matrices,
        representation.band_block_labels,
        representation.irreducible_indices,
        representation.full_to_irreducible,
        representation.full_to_operation;
        conventions,
        input_sha256 = representation.input_sha256,
        input_definitions = representation.input_definitions,
        copy_arrays,
    )
end

# Bind one finite-window symmetry-adapted representation to the authoritative
# ragged target scope shared by Native and Symmetrized DFT Hamiltonian routes.
function _validate_existing_target_subspace_contract(
    representation::BandRepresentation,
    qualification_scope::BandRepresentationQualificationScope,
    contract::TargetSubspaceQualificationContract,
)
    conventions = representation.conventions
    get(conventions, "qualification_scope", "") == "target_subspace" || return nothing
    for (key, expected) in (
        ("outer_mask_definition", qualification_scope.outer_mask_definition),
        ("frozen_mask_definition", qualification_scope.frozen_mask_definition),
        ("target_subspace_contract_definition", contract.contract_definition),
        ("target_leakage_semantics", TARGET_LEAKAGE_WEIGHT_SEMANTICS),
        ("target_leakage_formula_definition", TARGET_LEAKAGE_WEIGHT_FORMULA_DEFINITION),
        ("target_leakage_threshold", repr(contract.scoped_paw_thresholds.target_leakage_weight)),
    )
        get(conventions, key, "MISSING") == expected || throw(
            ArgumentError(
                "TARGET_SUBSPACE_CONTRACT_MISMATCH: existing $(key) differs from current solver window",
            ),
        )
    end

    return nothing
end

"""Bind a symmetry-adapted representation to its authoritative target-subspace contract."""
_workflow_input_config(config::WannierizationConfig) = config.input
# Preserve the independent preparation config API behind the same narrow input view.
_workflow_input_config(config::BandRepresentationPreparationConfig) = config

# Bind a representation to the target-subspace contract owned by its input view.
function _representation_with_target_subspace_contract(
    representation::BandRepresentation,
    config::Union{WannierizationConfig, BandRepresentationPreparationConfig},
    qualification_scope::BandRepresentationQualificationScope,
)
    input = _workflow_input_config(config)
    effective_wannierization_mode(config) == :symmetry_adapted || return representation
    bounds = (input.outer_min_ev, input.outer_max_ev, input.frozen_min_ev, input.frozen_max_ev)
    if !all(isfinite, bounds)
        get(representation.conventions, "qualification_scope", "full_parent") ==
        "target_subspace" && throw(
            ArgumentError(
                "TARGET_SUBSPACE_WINDOWS_REQUIRED: target authority requires finite outer and frozen windows",
            ),
        )
        return representation
    end
    contract = TargetSubspaceQualificationContract(
        qualification_scope;
        outer_min_ev = input.outer_min_ev,
        outer_max_ev = input.outer_max_ev,
        frozen_min_ev = input.frozen_min_ev,
        frozen_max_ev = input.frozen_max_ev,
        num_wannier = configured_num_wannier(config),
        scoped_paw_thresholds = PAWGaugeThresholds(),
        target_complement_maximum_element_ev = 5.0e-6,
    )
    _validate_existing_target_subspace_contract(representation, qualification_scope, contract)
    conventions = Dict{String, String}(representation.conventions)
    conventions["authoritative_hamiltonian"] =
        authoritative_hamiltonian_key(input.authoritative_hamiltonian)
    conventions["authoritative_hamiltonian_sha256"] =
        star_authoritative_hamiltonian_definition(input.authoritative_hamiltonian)
    conventions["qualification_scope"] = "target_subspace"
    conventions["target_authority"] = "outer_window"
    conventions["parent_audit_policy"] = "audit_only"
    conventions["outer_mask_definition"] = qualification_scope.outer_mask_definition
    conventions["frozen_mask_definition"] = qualification_scope.frozen_mask_definition
    conventions["target_subspace_contract_definition"] = contract.contract_definition
    conventions["target_leakage_semantics"] = TARGET_LEAKAGE_WEIGHT_SEMANTICS
    conventions["target_leakage_formula_definition"] = TARGET_LEAKAGE_WEIGHT_FORMULA_DEFINITION
    conventions["target_leakage_threshold"] =
        repr(contract.scoped_paw_thresholds.target_leakage_weight)
    conventions["target_scope_production_eligible"] =
        get(conventions, "target_scope_production_eligible", "false")
    conventions["scoped_production_eligible"] =
        get(conventions, "scoped_production_eligible", "false")
    input_sha256 = Dict{String, String}()
    conventions["content_authentication"] = "NOT_PERFORMED"
    return BandRepresentation(
        "1.17",
        representation.source_code,
        representation.spinor,
        representation.real_lattice,
        representation.reciprocal_lattice,
        representation.mp_grid,
        representation.kpoints_fractional,
        representation.energies_ev,
        representation.operations,
        representation.kpoint_map,
        representation.reciprocal_shifts,
        representation.sewing_matrices,
        representation.band_block_labels,
        representation.irreducible_indices,
        representation.full_to_irreducible,
        representation.full_to_operation;
        conventions,
        input_sha256,
        input_definitions = representation.input_definitions,
        copy_arrays = false,
    )
end

"""Seal a completed preparation's wire identity without changing its arrays or qualification.

The caller has already computed mode, authority, target scope, diagnostics, and compatibility.
Internal construction tags remain separate; even diagnostic outcomes require the full public
field contract before they can be returned or persisted.
"""
function _completed_public_band_representation(representation::BandRepresentation)
    representation.schema_version in ("1.16", "1.17") || throw(
        ArgumentError(
            "BAND_REPRESENTATION_PREPARATION_INCOMPLETE: completed mode contract required",
        ),
    )
    completed = BandRepresentation(
        "1.0",
        representation.source_code,
        representation.spinor,
        representation.real_lattice,
        representation.reciprocal_lattice,
        representation.mp_grid,
        representation.kpoints_fractional,
        representation.energies_ev,
        representation.operations,
        representation.kpoint_map,
        representation.reciprocal_shifts,
        representation.sewing_matrices,
        representation.band_block_labels,
        representation.irreducible_indices,
        representation.full_to_irreducible,
        representation.full_to_operation;
        conventions = representation.conventions,
        input_sha256 = representation.input_sha256,
        input_definitions = representation.input_definitions,
        copy_arrays = false,
    )
    SymmetryFoundation.validate_public_band_representation_contract(completed)
    return completed
end

# Check permutation coverage of every full-mesh group action.
function _validate_kpoint_action(representation::BandRepresentation)
    expected = collect(1:size(representation.kpoint_map, 2))
    for operation in axes(representation.kpoint_map, 1)
        sort(@view(representation.kpoint_map[operation, :])) == expected ||
            throw(ArgumentError("operation $(operation) is not a permutation of the k mesh"))
    end
    return nothing
end

# Attach the durable terminal boundary to a result without changing solver arrays.
function _result_for_terminal_persistence(result::WannierizationResult)
    summary = Dict{String, String}(result.input_summary)
    accepted = result.restart_state === nothing ? -1 : result.restart_state.iteration
    attempted = parse(Int, get(summary, "last_attempted_iteration", string(accepted)))
    summary["solver_status"] = get(summary, "solver_status", string(result.status))
    summary["stopping_reason"] = get(summary, "stopping_reason", checkpoint_stopping_reason(result))
    summary["last_attempted_iteration"] = string(attempted)
    summary["last_accepted_iteration"] = string(accepted)
    summary["last_persisted_iteration"] = string(accepted)
    summary["has_accepted_state"] = string(accepted >= 0)
    summary["legacy_terminal_semantics"] = get(summary, "legacy_terminal_semantics", "false")
    summary["convergence_metric_name"] =
        get(summary, "convergence_metric_name", "center_spread_window_std_max")
    summary["convergence_metric"] = get(
        summary,
        "convergence_metric",
        isempty(result.history) ? "Inf" : string(last(result.history).spread_standard_deviation),
    )
    return updated_wannierization_result(result; input_summary = summary)
end

# A downstream model may use only a finite, invariant-valid accepted boundary.
function _has_accepted_wannierization_state(
    result::WannierizationResult,
    config::WannierizationConfig,
)
    return accepted_state_tb_export_gate(result, config).allowed
end

# The primary terminal failure reason for a result that failed before or outside
# the export gate.  A hard input/IO failure already carries its own true reason;
# a secondary structural export gate must not relabel it.
function _primary_terminal_failure_reason(result::WannierizationResult)
    result.status in (IO_FAILURE, INVALID_INPUT) || return nothing
    codes = String[
        string(diagnostic.code) for
        diagnostic in result.diagnostics if diagnostic.severity == :error
    ]
    return isempty(codes) ? string(result.status) : first(codes)
end

# Derive the single typed eligibility block from the authoritative gates.  This
# is the only place that assigns execution/export/production eligibility, so the
# persisted qualification can no longer disagree with itself.
function _wannierization_eligibility(result::WannierizationResult, config::WannierizationConfig)
    export_gate = accepted_state_tb_export_gate(result, config)
    execution_eligible = export_gate.allowed
    export_eligible = export_gate.allowed
    strictly_converged_z_seal = get(result.input_summary, "z_seal_class", "") == "CONVERGED"
    # Ordinary readiness is derived from the accepted/export gates. Material
    # production qualification remains independent evidence.
    production_eligible = false
    reasons = String[]
    verified_contracts = String[]
    unverified_contracts = String[]
    conflicting_contracts = String[]
    if execution_eligible
        push!(verified_contracts, "ACCEPTED_STATE_STRUCTURAL_GATE")
    else
        push!(unverified_contracts, "ACCEPTED_STATE_STRUCTURAL_GATE")
        push!(reasons, "NO_ACCEPTED_STATE")
    end
    if export_eligible
        push!(verified_contracts, "ACCEPTED_STATE_TB_EXPORT_GATE")
    else
        push!(unverified_contracts, "ACCEPTED_STATE_TB_EXPORT_GATE")
        push!(reasons, String(export_gate.reason))
    end
    if strictly_converged_z_seal
        push!(verified_contracts, "Z_STABILITY_CONVERGED")
    else
        push!(unverified_contracts, "Z_STABILITY_CONVERGED")
    end
    if production_eligible
        if execution_eligible
            push!(verified_contracts, "SCOPED_PRODUCTION_CONTRACT")
        else
            # The scoped production contract cannot hold without an accepted
            # boundary; record the contradiction and demote instead of asserting.
            push!(conflicting_contracts, "SCOPED_PRODUCTION_CONTRACT")
            push!(reasons, "PRODUCTION_WITHOUT_ACCEPTED_STATE")
            production_eligible = false
        end
    else
        push!(unverified_contracts, "SCOPED_PRODUCTION_CONTRACT")
    end
    qualification_status =
        (execution_eligible || export_eligible) ? "COMPUTATION_READY" : "NOT_EVALUATED"
    quality_review =
        get(result.input_summary, "construction_quality_failed", "false") == "true" ||
        !(result.status in (COMPLETED, COMPLETED_WITH_WARNINGS))
    return WannierizationEligibility(
        execution_eligible,
        export_eligible,
        production_eligible,
        qualification_status,
        quality_review,
        strictly_converged_z_seal,
        reasons,
        verified_contracts,
        unverified_contracts,
        conflicting_contracts,
    )
end

# Persist the derived eligibility block into the summary immediately before a
# checkpoint write so every persisted boundary carries a self-consistent block.
function _with_wannierization_eligibility(
    result::WannierizationResult,
    config::WannierizationConfig,
)
    summary = Dict{String, String}(result.input_summary)
    merge!(summary, wannierization_eligibility_summary(_wannierization_eligibility(result, config)))
    return updated_wannierization_result(result; input_summary = summary)
end

# Construct one typed early failure from an exception and input paths.
function _workflow_failure(
    status::WannierizationStatus,
    code::Symbol,
    exception,
    config::WannierizationConfig,
    backtrace = nothing,
    ;
    stage = "NOT_RECORDED",
    substage_id = "NOT_RECORDED",
    current_iteration = "NOT_RECORDED",
    last_successful_operation = "NOT_RECORDED",
)
    summary = Dict(
        "win_file" =>
            config.input.win_file === nothing ? "NOT_USED" : abspath(config.input.win_file),
        "eig_file" => abspath(config.input.eig_file),
        "mmn_file" => abspath(config.input.mmn_file),
        "initialization" => String(config.solver.initialization),
        "requested_wannierization_mode" => String(config.input.wannierization_mode),
        "effective_wannierization_mode" => String(effective_wannierization_mode(config)),
        "representation_source" => try
            String(representation_source(config))
        catch
            "UNRESOLVED"
        end,
        "symmetry_constraints_applied" => string(symmetry_constraints_applied(config)),
        # Locate the failure for the operator without inventing history: the
        # workflow stamps these before each phase and the solver observer
        # advances the iteration/substage as accepted steps are produced.
        "stage" => String(stage),
        "substage_id" => String(substage_id),
        "current_iteration" => String(current_iteration),
        "last_successful_operation" => String(last_successful_operation),
    )
    context = Dict{String, String}(
        "stage" => String(stage),
        "substage_id" => String(substage_id),
        "current_iteration" => String(current_iteration),
        "last_successful_operation" => String(last_successful_operation),
    )
    if backtrace !== nothing
        context["stacktrace"] = sprint(showerror, exception, backtrace)
    end
    return WannierizationResult(
        status,
        zeros(ComplexF64, 0, 0, 0),
        zeros(Float64, 0, 3),
        Float64[],
        WannierizationIteration[],
        [WannierizationDiagnostic(
            code,
            :error,
            sprint(showerror, exception);
            # `show_backtrace` alone can render an empty payload for a
            # StackOverflowError.  Preserve the exception-aware rendering
            # so terminal receipts retain the callable frames needed to
            # diagnose a failed construction.
            context = context,
        )],
        summary,
        nothing,
        nothing,
    )
end

# Materialize the exact solver windows once for the static compatibility preflight.
function _compatibility_window_masks(
    config::Union{WannierizationConfig, BandRepresentationPreparationConfig},
    representation::BandRepresentation,
)
    return window_masks_from_energies(
        config,
        representation.energies_ev,
        representation.band_block_labels,
    )
end

# Return max_ij |gram[i, j] - delta_ij| without allocating an identity matrix, propagating NaN.
function _workflow_max_abs_diff_identity(gram::AbstractMatrix{ComplexF64})
    n = size(gram, 1)
    maximum_value = 0.0
    @inbounds for j in 1:n, i in 1:n
        value = abs(gram[i, j] - (i == j ? one(ComplexF64) : zero(ComplexF64)))
        isnan(value) && return NaN
        value > maximum_value && (maximum_value = value)
    end
    return maximum_value
end

# Analyze the mapped sewing matrices after construction without changing them.
function _mapped_representation_raw_diagnostics(
    representation::BandRepresentation,
    outer_masks::Vector{BitVector},
    frozen_masks::Vector{BitVector},
)
    all(isfinite, representation.sewing_matrices) || throw(
        ArgumentError("NONFINITE_SEWING_MATRIX: band representation contains non-finite values"),
    )
    num_bands, num_kpoints = size(representation.energies_ev)
    length(outer_masks) == num_kpoints == length(frozen_masks) ||
        throw(ArgumentError("qualification-mask k-point count is inconsistent"))
    num_ops = length(representation.operations)
    full_indices = collect(1:num_bands)
    outer_indices = [findall(outer_masks[k]) for k in 1:num_kpoints]
    frozen_indices = [findall(frozen_masks[k]) for k in 1:num_kpoints]
    outside_indices = [findall(!, outer_masks[k]) for k in 1:num_kpoints]
    sewing_matrices = representation.sewing_matrices
    kpoint_map = representation.kpoint_map

    block_buf = Matrix{ComplexF64}(undef, num_bands, num_bands)
    svd_buf = Matrix{ComplexF64}(undef, num_bands, num_bands)
    gram_buf = Matrix{ComplexF64}(undef, num_bands, num_bands)

    diagnostics = RepresentationRawDiagnostic[]
    sizehint!(diagnostics, 4 * num_kpoints * num_ops)
    scopes = (:full, :outer, :frozen, :outside)
    for source_kpoint in 1:num_kpoints, operation_index in 1:num_ops
        target_kpoint = kpoint_map[operation_index, source_kpoint]
        antiunitary = representation.operations[operation_index].antiunitary
        scope_pairs = (
            (full_indices, full_indices),
            (outer_indices[source_kpoint], outer_indices[target_kpoint]),
            (frozen_indices[source_kpoint], frozen_indices[target_kpoint]),
            (outside_indices[source_kpoint], outside_indices[target_kpoint]),
        )
        cached_indices = Vector{Tuple{Vector{Int}, Vector{Int}}}()
        cached_metrics =
            Vector{Tuple{Int, Int, Float64, Float64, Float64, Float64, Float64, Float64, Symbol}}()
        for (scope_pos, scope) in enumerate(scopes)
            source_indices, target_indices = scope_pairs[scope_pos]
            n_src = length(source_indices)
            n_tgt = length(target_indices)
            required_rank = min(n_src, n_tgt)
            if n_src == 0 || n_tgt == 0
                push!(
                    diagnostics,
                    RepresentationRawDiagnostic(
                        scope,
                        operation_index,
                        source_kpoint,
                        target_kpoint,
                        antiunitary,
                        n_src,
                        n_tgt,
                        required_rank,
                        0,
                        0.0,
                        0.0,
                        0.0,
                        Inf,
                        0.0,
                        0.0,
                        :EMPTY_SCOPE,
                    ),
                )
                continue
            end
            reused_idx = 0
            for idx in eachindex(cached_indices)
                prev_src, prev_tgt = cached_indices[idx]
                if prev_src == source_indices && prev_tgt == target_indices
                    reused_idx = idx
                    break
                end
            end
            if reused_idx != 0
                (
                    required_rank_c,
                    numerical_rank_c,
                    rank_threshold_c,
                    min_s_c,
                    max_s_c,
                    cond_c,
                    left_u_c,
                    right_u_c,
                    status_c,
                ) = cached_metrics[reused_idx]
                push!(
                    diagnostics,
                    RepresentationRawDiagnostic(
                        scope,
                        operation_index,
                        source_kpoint,
                        target_kpoint,
                        antiunitary,
                        n_src,
                        n_tgt,
                        required_rank_c,
                        numerical_rank_c,
                        rank_threshold_c,
                        min_s_c,
                        max_s_c,
                        cond_c,
                        left_u_c,
                        right_u_c,
                        status_c,
                    ),
                )
                continue
            end
            block = if n_src == num_bands && n_tgt == num_bands
                @view sewing_matrices[:, :, operation_index, source_kpoint]
            else
                bview = @view block_buf[1:n_tgt, 1:n_src]
                @inbounds for j in 1:n_src
                    sj = source_indices[j]
                    for i in 1:n_tgt
                        bview[i, j] = sewing_matrices[
                            target_indices[i],
                            sj,
                            operation_index,
                            source_kpoint,
                        ]
                    end
                end
                bview
            end
            all(isfinite, block) ||
                throw(ArgumentError("NONFINITE_SEWING_BLOCK: required sewing data must be finite"))
            svd_work = @view svd_buf[1:n_tgt, 1:n_src]
            copyto!(svd_work, block)
            singular_values = svdvals!(svd_work)
            all(isfinite, singular_values) ||
                throw(ArgumentError("NONFINITE_SEWING_SPECTRUM: singular values must be finite"))
            maximum_singular = isempty(singular_values) ? 0.0 : maximum(singular_values)
            minimum_singular = isempty(singular_values) ? 0.0 : minimum(singular_values)
            rank_threshold = max(n_tgt, n_src) * eps(Float64) * max(maximum_singular, 1.0)
            numerical_rank = count(>(rank_threshold), singular_values)
            cond_est = minimum_singular > 0.0 ? maximum_singular / minimum_singular : Inf
            left_gram = @view gram_buf[1:n_tgt, 1:n_tgt]
            mul!(left_gram, block, block')
            left_unitarity = _workflow_max_abs_diff_identity(left_gram)
            right_gram = @view gram_buf[1:n_src, 1:n_src]
            mul!(right_gram, block', block)
            right_unitarity = _workflow_max_abs_diff_identity(right_gram)
            block_status = n_src == n_tgt ? :REPORT_ONLY : :DIMENSION_MISMATCH
            push!(cached_indices, (source_indices, target_indices))
            push!(
                cached_metrics,
                (
                    required_rank,
                    numerical_rank,
                    rank_threshold,
                    minimum_singular,
                    maximum_singular,
                    cond_est,
                    left_unitarity,
                    right_unitarity,
                    block_status,
                ),
            )
            push!(
                diagnostics,
                RepresentationRawDiagnostic(
                    scope,
                    operation_index,
                    source_kpoint,
                    target_kpoint,
                    antiunitary,
                    n_src,
                    n_tgt,
                    required_rank,
                    numerical_rank,
                    rank_threshold,
                    minimum_singular,
                    maximum_singular,
                    cond_est,
                    left_unitarity,
                    right_unitarity,
                    block_status,
                ),
            )
        end
    end
    return diagnostics
end

# Convert canonical pre-polar construction records into the public typed contract.
function _construction_raw_diagnostics(construction_diagnostics, representation::BandRepresentation)
    scoped = filter(diagnostic -> haskey(diagnostic, "scope"), construction_diagnostics)
    expected = size(representation.energies_ev, 2) * length(representation.operations) * 4
    length(scoped) == expected || throw(
        ArgumentError(
            "canonical pre-polar raw diagnostic count $(length(scoped)) disagrees with $(expected)",
        ),
    )
    return RepresentationRawDiagnostic[
        RepresentationRawDiagnostic(
            Symbol(diagnostic["scope"]),
            diagnostic["operation"],
            diagnostic["source_kpoint"],
            diagnostic["target_kpoint"],
            representation.operations[diagnostic["operation"]].antiunitary,
            diagnostic["source_band_count"],
            diagnostic["target_band_count"],
            diagnostic["required_rank"],
            diagnostic["numerical_rank"],
            diagnostic["rank_threshold"],
            diagnostic["sigma_min"],
            diagnostic["sigma_max"],
            diagnostic["condition_estimate"],
            diagnostic["left_unitarity_residual"],
            diagnostic["right_unitarity_residual"],
            Symbol(diagnostic["status"]),
        ) for diagnostic in scoped
    ]
end

# Materialize explicit EMPTY_SCOPE diagnostics after removing a frozen window.
function _empty_frozen_raw_diagnostics(representation::BandRepresentation)
    return RepresentationRawDiagnostic[
        RepresentationRawDiagnostic(
            :frozen,
            operation_index,
            source_kpoint,
            representation.kpoint_map[operation_index, source_kpoint],
            representation.operations[operation_index].antiunitary,
            0,
            0,
            0,
            0,
            0.0,
            0.0,
            0.0,
            Inf,
            0.0,
            0.0,
            :EMPTY_SCOPE,
        ) for source_kpoint in axes(representation.energies_ev, 2) for
        operation_index in eachindex(representation.operations)
    ]
end

# A pre-1.16 artifact may be requalified without rereading plane waves only
# when the outer mask is unchanged. The 24-way campaign uses this to remove an
# existing frozen window; arbitrary new frozen masks require a detected rebuild.
function _requalified_stored_raw_diagnostics(
    stored_metadata,
    qualification_scope::BandRepresentationQualificationScope,
    representation::BandRepresentation,
)
    stored_scope = stored_metadata.qualification_scope
    stored_scope.diagnostic_status == :UNAVAILABLE_LEGACY_SCHEMA &&
        return stored_metadata.raw_diagnostics
    stored_scope.outer_mask_definition == qualification_scope.outer_mask_definition || throw(
        ArgumentError(
            "RAW_DIAGNOSTIC_REQUALIFICATION_REQUIRES_DETECTED_SOURCE: outer mask changed",
        ),
    )
    stored_scope.frozen_mask_definition == qualification_scope.frozen_mask_definition &&
        return stored_metadata.raw_diagnostics
    any(qualification_scope.frozen_mask) && throw(
        ArgumentError(
            "RAW_DIAGNOSTIC_REQUALIFICATION_REQUIRES_DETECTED_SOURCE: a new frozen mask cannot be reconstructed from polar sewing",
        ),
    )
    retained = filter(diagnostic -> diagnostic.scope != :frozen, stored_metadata.raw_diagnostics)
    return vcat(retained, _empty_frozen_raw_diagnostics(representation))
end

# Preserve first occurrence while retaining distinct operations, measurements, and failure contexts.
function _unique_construction_diagnostics(diagnostics)
    retained = WannierizationDiagnostic[]
    seen = Set{Tuple{Symbol, Symbol, String, Tuple}}()
    for diagnostic in diagnostics
        key = (
            diagnostic.code,
            diagnostic.severity,
            diagnostic.message,
            Tuple(sort!(collect(diagnostic.context); by = first)),
        )
        key in seen && continue
        push!(seen, key)
        push!(retained, diagnostic)
    end
    return retained
end

# Preserve measured center-mapping quality independently of construction admission.
function _center_mapping_diagnostics(records)
    return [
        WannierizationDiagnostic(
            Symbol(record.code),
            :warning,
            "A projection-plan quality check exceeded its reporting tolerance.";
            context = merge(
                Dict(
                    string(key) => string(value) for (key, value) in pairs(record) if key != :code
                ),
                Dict("gate_result" => String(record.result)),
            ),
        ) for record in records if record.result == "FAIL"
    ]
end

# Resolve admission independently of magnetic representation quality assessment.
function _effective_compatibility_policy(
    requested::Symbol,
    representation::BandRepresentation,
    inventory;
    public_origin_fallback_validated::Bool = false,
    construction_policy::Symbol = :standard,
)
    validate_ordinary_construction_policy(construction_policy)
    return requested
end

# Copy a preparation config with its resolved projection basis and dimension.
function _preparation_with_projection_basis(
    config::BandRepresentationPreparationConfig,
    basis::WannierProjectionBasis,
)
    names = fieldnames(BandRepresentationPreparationConfig)
    values = NamedTuple{names}(Tuple(getfield(config, name) for name in names))
    dimension = config.num_wannier == 0 ? basis.num_wannier : config.num_wannier
    return BandRepresentationPreparationConfig(;
        merge(values, (projection_basis = basis, num_wannier = dimension))...,
    )
end

"""Prepare and optionally persist one complete public schema-1.0 band representation."""
function prepare_band_representation(original_config::BandRepresentationPreparationConfig)
    return _prepare_band_representation(
        original_config;
        compute_raw_diagnostics = true,
        isolate_supplied_arrays = true,
    )
end

# Shared internal preparation engine allowing workflow calls to reuse preloaded EIG/arrays and omit unconsumed raw diagnostics.
function _prepare_band_representation(
    original_config::BandRepresentationPreparationConfig;
    compute_raw_diagnostics::Bool = true,
    isolate_supplied_arrays::Bool = true,
    preloaded_eig::Union{Nothing, IO.WannierEIG} = nothing,
    precomputed_window_masks = nothing,
    pdwf_closure_required::Bool = false,
)
    validate_ordinary_construction_policy(original_config.construction_policy)
    basis = _configured_projection_basis(original_config)
    config = _preparation_with_projection_basis(original_config, basis)
    eig = preloaded_eig === nothing ? IO.read_wannier_eig(config.eig_file) : preloaded_eig
    num_wannier = configured_num_wannier(config)
    inventory = nothing
    stored_metadata = nothing
    detected_raw_diagnostics = nothing
    representation_source_kind = representation_source(config)
    ordinary = effective_wannierization_mode(config) == :ordinary
    config.operation_indices === nothing ||
        (!ordinary && representation_source_kind == :detected) ||
        throw(ArgumentError("operation selection requires a detected native SAWF representation"))
    representation = if ordinary
        if config.band_representation_hdf5 === nothing
            identity_band_representation(config, basis, eig)
        else
            supplied = read_band_representation_hdf5(
                something(config.band_representation_hdf5);
                content_authentication = false,
            )
            supplied.schema_version == "1.0" || throw(
                ArgumentError(
                    "ORDINARY_IDENTITY_REPRESENTATION_REGENERATION_REQUIRED: legacy identity " *
                    "representations do not carry the unified mode contract",
                ),
            )
            stored_metadata = read_band_representation_preparation_hdf5(
                something(config.band_representation_hdf5),
                supplied;
                content_authentication = false,
            )
            inventory = stored_metadata.inventory
            validate_no_symmetry_identity_representation(supplied, config.representation_tolerance)
            supplied
        end
    elseif representation_source_kind == :provided
        if config.band_representation !== nothing
            config.band_representation
        else
            supplied = read_band_representation_hdf5(
                something(config.band_representation_hdf5);
                content_authentication = false,
            )
            stored_metadata = read_band_representation_preparation_hdf5(
                something(config.band_representation_hdf5),
                supplied;
                content_authentication = false,
            )
            inventory = stored_metadata.inventory
            supplied
        end
    else
        gauge_source = _read_wavefunction_gauge_source(
            something(config.source),
            config.sewing_backend,
            config.wavefunction_gauge_backend,
            config.authoritative_hamiltonian,
            config.wavefunction_gauge_hdf5;
            construction_policy = config.construction_policy,
        )
        native = gauge_source.native
        inventory = detect_magnetic_symmetry_inventory(
            native.structure;
            include_time_reversal = config.source.include_time_reversal,
            symmetry_tolerance = config.symmetry_tolerance,
        )
        selection = select_detected_operations(inventory, config.operation_indices)
        diagnostic_outer_masks, diagnostic_frozen_masks =
            if precomputed_window_masks !== nothing
                precomputed_window_masks
            else
                labels = canonical_band_block_labels(eig.data, config.degeneracy_tolerance_ev)
                window_masks_from_energies(config, eig.data, labels)
            end
        built = build_band_representation(
            native,
            eig.data,
            selection.operations,
            config.degeneracy_tolerance_ev;
            symmetry_inventory = selection.inventory,
            diagnostic_outer_masks,
            diagnostic_frozen_masks,
            source = config.source,
            sewing_backend = config.sewing_backend,
            strict_metric = gauge_source.strict_metric,
            construction_policy = config.construction_policy,
            return_diagnostics = true,
        )
        merge!(built.representation.conventions, selection.conventions)
        inventory = selection.inventory
        detected_raw_diagnostics =
            _construction_raw_diagnostics(built.construction_diagnostics, built.representation)
        _representation_with_wavefunction_gauge(
            built.representation,
            config.wavefunction_gauge_backend,
            config.authoritative_hamiltonian,
            gauge_source.artifact_sha256,
            gauge_source.block_partition_metadata;
            gauge_reference = gauge_source.gauge_reference,
        )
    end
    # Remember a validated public input before the binders can complete a legacy object.
    public_input_complete =
        representation.schema_version == "1.0" && all(
            key -> haskey(representation.conventions, key),
            (
                "requested_wannierization_mode",
                "effective_wannierization_mode",
                "representation_source",
                "symmetry_constraints_applied",
            ),
        )
    if public_input_complete
        SymmetryFoundation.validate_public_band_representation_contract(representation)
    end
    public_origin_fallback_validated =
        public_input_complete && !haskey(representation.conventions, "pre_unified_schema_version")
    representation = _representation_with_mode_contract(
        representation,
        config;
        preserve_public_origin_absence = public_origin_fallback_validated,
        copy_arrays = isolate_supplied_arrays && config.band_representation !== nothing,
    )
    _validate_sewing_backend_identity(config.sewing_backend, representation)
    _validate_wavefunction_gauge_identity(
        config.wavefunction_gauge_backend,
        config.wavefunction_gauge_hdf5,
        representation,
    )
    _validate_authoritative_hamiltonian_identity(config.authoritative_hamiltonian, representation)
    _validate_kpoint_action(representation)
    size(representation.energies_ev) == size(eig.data) ||
        throw(ArgumentError("band representation and EIG dimensions disagree"))
    representation =
        _representation_with_input_definition(representation, _geometry_input_definition(config))
    mapping_diagnostics = NamedTuple[]
    plan =
        ordinary ? identity_wannier_plan(num_wannier, only(representation.operations)) :
        build_wannier_symmetry_plan(
            basis,
            representation.operations;
            tolerance = config.target_center_matching_tolerance,
            construction_policy = config.construction_policy,
            mapping_diagnostics,
        )
    begin
        representation.conventions["construction_policy"] = "standard"
        representation.conventions["construction_mapping_diagnostics"] = JSON3.write([
            Dict(
                string(key) =>
                    value isa AbstractFloat && !isfinite(value) ? string(value) : value for
                (key, value) in pairs(record)
            ) for record in mapping_diagnostics
        ])
    end
    outer_masks, frozen_masks =
        precomputed_window_masks !== nothing ? precomputed_window_masks :
        _compatibility_window_masks(config, representation)
    qualification_scope = BandRepresentationQualificationScope(
        BitMatrix(hcat(outer_masks...)),
        BitMatrix(hcat(frozen_masks...));
        content_authentication = false,
    )
    representation =
        _representation_with_target_subspace_contract(representation, config, qualification_scope)
    raw_diagnostics = if detected_raw_diagnostics !== nothing
        detected_raw_diagnostics
    elseif stored_metadata !== nothing
        _requalified_stored_raw_diagnostics(stored_metadata, qualification_scope, representation)
    elseif compute_raw_diagnostics || config.output_hdf5 !== nothing
        _mapped_representation_raw_diagnostics(representation, outer_masks, frozen_masks)
    else
        all(isfinite, representation.sewing_matrices) || throw(
            ArgumentError(
                "NONFINITE_SEWING_MATRIX: band representation contains non-finite values",
            ),
        )
        RepresentationRawDiagnostic[]
    end
    compatibility_report =
        ordinary ?
        no_symmetry_compatibility_contract(representation, config.representation_tolerance) :
        validate_band_representation_compatibility(
            representation,
            plan;
            outer_mask = outer_masks,
            frozen_mask = frozen_masks,
            tolerance = config.representation_tolerance,
        )
    effective_policy = _effective_compatibility_policy(
        config.compatibility_policy,
        representation,
        inventory;
        public_origin_fallback_validated,
        construction_policy = config.construction_policy,
    )
    tolerance_status = representation_source_kind == :detected ? :APPLIED : :NOT_APPLICABLE
    diagnostics = WannierizationDiagnostic[compatibility_report.diagnostics...]
    if haskey(representation.conventions, "paw_sewing_gate_records_json")
        records = JSON3.read(representation.conventions["paw_sewing_gate_records_json"])
        records isa AbstractVector || throw(ArgumentError("PAW_SEWING_DIAGNOSTICS_INVALID"))
        for record in records
            push!(
                diagnostics,
                WannierizationDiagnostic(
                    Symbol(record["code"]),
                    Symbol(record["severity"]),
                    String(record["message"]);
                    context = Dict(
                        String(key) => string(value) for (key, value) in pairs(record["context"])
                    ),
                ),
            )
        end
    end
    append!(diagnostics, _center_mapping_diagnostics(mapping_diagnostics))
    gauge_metrics = get(representation.conventions, "construction_gauge_metrics_json", "")
    if !isempty(gauge_metrics)
        metrics = JSON3.read(gauge_metrics, Dict{String, Float64})
        for key in sort!(collect(keys(metrics)))
            startswith(key, "construction_") && endswith(key, "_failed") || continue
            metrics[key] > 0.0 || continue
            prefix = key[1:(end - length("_failed"))]
            push!(
                diagnostics,
                WannierizationDiagnostic(
                    :GAUGE_QUALITY_STANDARD_CONTINUE,
                    :warning,
                    "A retained wavefunction preparation quality check failed.";
                    context = Dict(
                        "stage" => "prepare_wavefunctions",
                        "metric" => prefix,
                        "gate_result" => "FAIL",
                        "value" => string(get(metrics, prefix * "_value", NaN)),
                        "threshold" => string(get(metrics, prefix * "_threshold", NaN)),
                        "action" => "CONTINUE_STANDARD",
                    ),
                ),
            )
        end
    end
    structural_compatibility_failure = any(
        d -> d.severity == :error && !construction_compatibility_quality_failure(d),
        compatibility_report.diagnostics,
    )
    if !compatibility_report.passed &&
       effective_policy != :strict &&
       !structural_compatibility_failure &&
       !pdwf_closure_required
        push!(
            diagnostics,
            WannierizationDiagnostic(
                :REPRESENTATION_QUALITY_STANDARD_CONTINUE,
                :warning,
                "Representation quality failed; retain the available constraints for standard construction.";
                context = Dict(
                    "stage" => "prepare_representation",
                    "gate_result" => "FAIL",
                    "action" => "CONTINUE_STANDARD",
                ),
            ),
        )
    end
    if effective_policy != config.compatibility_policy
        push!(
            diagnostics,
            WannierizationDiagnostic(
                :COMPATIBILITY_POLICY_ESCALATED,
                :warning,
                "Construction policy resolved the compatibility admission decision.";
                context = Dict(
                    "requested" => String(config.compatibility_policy),
                    "effective" => String(effective_policy),
                ),
            ),
        )
    end
    status =
        compatibility_report.passed ?
        (isempty(filter(d -> d.severity == :warning, diagnostics)) ? :PASS : :PASS_WITH_WARNINGS) :
        (structural_compatibility_failure || effective_policy == :strict || pdwf_closure_required) ?
        :FAILED : :PASS_WITH_WARNINGS
    representation = _completed_public_band_representation(representation)
    output_hdf5 = if config.output_hdf5 === nothing
        nothing
    else
        write_band_representation_hdf5(
            something(config.output_hdf5),
            representation,
            compatibility_report;
            inventory,
            raw_diagnostics,
            qualification_scope,
            requested_policy = config.compatibility_policy,
            effective_policy,
            symmetry_tolerance_status = tolerance_status,
            content_authentication = false,
        )
    end
    return BandRepresentationPreparationResult(
        status,
        representation,
        inventory,
        raw_diagnostics,
        qualification_scope,
        compatibility_report,
        config.compatibility_policy,
        effective_policy,
        tolerance_status,
        output_hdf5,
        "NOT_PERFORMED",
        diagnostics,
    )
end

"""Execute a local preparation phase and report phase-tagged errors."""
function _native_input_reuse_phase(f::F, mpi_execution::Bool, phase::String) where {F}
    mpi_execution && throw(
        ArgumentError(
            "WANNIERIZATION_MPI_UNSUPPORTED: promoted WannierNLQGWannier engine is " *
            "MPI-free single-node; use parallel = :serial or :threads",
        ),
    )
    println(stderr, "WN_PHASE begin ", phase, " rank=0")
    flush(stderr)
    value = nothing
    packet = try
        value = f()
        (; ok = true, error = "")
    catch exception
        (; ok = false, error = sprint(showerror, exception))
    end
    packet.ok ||
        throw(ArgumentError("NATIVE_INPUT_REUSE_PREPARATION_FAILED phase=$phase: $(packet.error)"))
    println(stderr, "WN_PHASE end ", phase, " rank=0")
    flush(stderr)
    return value
end

"""Keep dense preparation in memory and install disk storage only for streaming modes."""
function _with_native_input_preparation_storage(f::F, execution, context) where {F}
    execution.mode == :dense_reference && return f()
    return IO.with_preparation_storage_context(f, context)
end

"""Replace only large native MMN arrays by immutable same-host workspace views.

Raw and solver MMN roles are retained separately. Identity-based publication and
path-based adoption preserve any original array alias without assuming the two
roles were equal. All PAW diagnostics, AMN values and provenance remain present.
"""
function _publish_native_input_views(resolved, directory)
    publications = IdDict{Any, Any}()
    pack_mmn = function (mmn)
        descriptor = get!(publications, mmn.data) do
            IO.publish_preparation_shared_array(directory, mmn.data)
        end
        (;
            descriptor,
            num_bands = mmn.num_bands,
            num_kpts = mmn.num_kpts,
            num_neighbors = mmn.num_neighbors,
            neighbors = mmn.neighbors,
            reciprocal_shifts = mmn.reciprocal_shifts,
        )
    end
    paw = resolved.paw_result
    packed_paw =
        paw === nothing ? nothing :
        (;
            constructor = typeof(paw),
            fields = map(fieldnames(typeof(paw))) do name
                value = getfield(paw, name)
                value isa IO.WannierMMN ? pack_mmn(value) : value
            end,
        )
    return merge(resolved, (; mmn = pack_mmn(resolved.mmn), paw_result = packed_paw))
end

"""Adopt shared MMN views, checking file extent, finite values and lifetime."""
function _adopt_native_input_views(packed; finite_partition = nothing)
    views = Dict{String, Array{ComplexF64, 4}}()
    unpack_mmn = function (record)
        data = get!(views, record.descriptor.path) do
            IO.read_preparation_shared_array(record.descriptor; finite_partition)
        end
        IO.WannierMMN(
            record.num_bands,
            record.num_kpts,
            record.num_neighbors,
            data,
            record.neighbors,
            record.reciprocal_shifts,
        )
    end
    paw = packed.paw_result
    unpacked_paw = if paw === nothing
        nothing
    else
        fields = map(paw.fields) do value
            value isa NamedTuple && haskey(value, :descriptor) ? unpack_mmn(value) : value
        end
        paw.constructor(fields...)
    end
    return merge(packed, (; mmn = unpack_mmn(packed.mmn), paw_result = unpacked_paw))
end

"""Keep shared views under their original observations through the complete solve."""
function _validate_native_input_view_lifetimes(packed)
    records = Any[packed.mmn]
    packed.paw_result === nothing || append!(
        records,
        filter(
            value -> value isa NamedTuple && haskey(value, :descriptor),
            collect(packed.paw_result.fields),
        ),
    )
    for record in records
        IO.validate_scientific_source_state(
            record.descriptor.state;
            declared_path = record.descriptor.path,
        )
    end
    return nothing
end

# Reject retired MPI/restart and unimplemented dump/observer controls before workflow entry.
function _reject_retired_wannierization_execution_modes(config::WannierizationConfig)
    return reject_unsupported_wannierization_execution_modes(config)
end

"""Start a new trajectory from validated native inputs, never from old optimizer state.

Validates the complete source/artifact definitions before the promoted Wannier engine
starts. Never invokes a native generator, changes the provider to external matrices, or
writes into the immutable acceptance directory.
"""
function construct_wannier_functions_with_native_inputs(
    original_config::WannierizationConfig,
    reference;
    run_record = nothing,
    clean_window_sewing::Bool = false,
    window_sewing_clean_tolerance::Real = 1.0e-4,
)
    _reject_retired_wannierization_execution_modes(original_config)
    prepared_storage = _native_input_reuse_phase(false, "workspace") do
        effective_wannierization_mode(original_config) == :ordinary ||
            throw(ArgumentError("NATIVE_INPUT_REUSE_ORDINARY_REQUIRED"))
        execution = original_config.input.preparation_execution
        execution.mode in (:dense_reference, :streaming_serial, :streaming_threads) ||
            throw(ArgumentError("invalid preparation execution mode"))
        1 <= execution.max_workers <= 4 ||
            throw(ArgumentError("preparation workers must be between 1 and 4"))
        base = something(execution.checkpoint_directory, tempdir())
        mkpath(base)
        directory = mktempdir(base; prefix = "native-input-reuse-", cleanup = false)
        (; directory, context = IO.prepare_preparation_storage_context(directory))
    end
    execution = original_config.input.preparation_execution
    return with_spn_provenance_reuse() do
        task_local_storage(:wannier_preparation_execution, execution) do
            _with_native_input_preparation_storage(execution, prepared_storage.context) do
                prepared = _native_input_reuse_phase(false, "native_inputs") do
                    validate_wannierization_config(original_config)
                    original_config.checkpoint.recovery == :continue ||
                        throw(ArgumentError("NATIVE_INPUT_REUSE_EXPORT_RECOVERY_UNSUPPORTED"))
                    operator_paths =
                        Wannierization.validate_native_operator_artifact_paths(original_config)
                    if !isempty(operator_paths)
                        directory = joinpath(
                            dirname(abspath(original_config.output.model_file)),
                            "native-operators",
                        )
                        any(path -> dirname(path) != directory, values(operator_paths)) &&
                            throw(
                                ArgumentError(
                                    "NATIVE_INPUT_REUSE_RAW_OPERATOR_OUTPUT_NOT_ISOLATED",
                                ),
                            )
                    end
                    original_config.output.band_representation_output_hdf5 === nothing || throw(
                        ArgumentError(
                            "NATIVE_INPUT_REUSE_REPRESENTATION_OUTPUT_REQUIRES_SINGLE_OWNER",
                        ),
                    )
                    provider = original_config.input.matrix_elements
                    provider isa Union{NativeQEPAWMatrices, NativeVASPPAWMatrices} ||
                        throw(ArgumentError("NATIVE_INPUT_REUSE_NATIVE_PROVIDER_REQUIRED"))
                    reference isa AbstractDict &&
                    Set(keys(reference)) == Set(("path", "schema", "content_authentication")) &&
                    all(value -> value isa AbstractString, values(reference)) ||
                        throw(ArgumentError("NATIVE_INPUT_REUSE_REFERENCE_INVALID"))
                    record =
                        Dict{String, String}(String(k) => String(v) for (k, v) in reference)
                    path = record["path"]
                    isabspath(path) && isfile(path) && !islink(path) && path == realpath(path) ||
                        throw(ArgumentError("NATIVE_INPUT_REUSE_CANONICAL_FILE_REQUIRED"))
                    state = IO.scientific_file_state(path)
                    generated_eig =
                        Wannierization.uses_generated_native_eigenvalues(original_config.input)
                    eig =
                        generated_eig ? nothing :
                        IO.read_wannier_eig(original_config.input.eig_file)
                    basis = _configured_projection_basis(original_config.input)
                    config = _config_with_projection_basis(original_config, basis)
                    (; config, basis, eig, record, state, generated_eig)
                end
                matrices = _native_input_reuse_phase(false, "shared_native_publication") do
                    _restore_accepted_matrix_reference(
                        prepared.record,
                        prepared.config,
                        prepared.basis,
                        _native_matrix_source_files(prepared.config),
                    )
                end
                prepared = _native_input_reuse_phase(false, "shared_native_adoption") do
                    config, basis, eig = prepared.config, prepared.basis, prepared.eig
                    record, state = prepared.record, prepared.state
                    if prepared.generated_eig
                        expected = Wannierization.generated_native_eigenvalue_path(config.input)
                        result = matrices.paw_result
                        result !== nothing && abspath(result.artifacts["eig"]) == expected ||
                            throw(
                                ArgumentError(
                                    "owned native generated EIG artifact binding mismatch",
                                ),
                            )
                        eig = IO.read_wannier_eig(expected)
                    end
                    IO.validate_scientific_source_state(state; declared_path = record["path"])
                    (; config, basis, eig, resolved_matrices = matrices, record, state)
                end
                _native_input_reuse_phase(false, "accepted_input_lifetime") do
                    IO.validate_scientific_source_state(
                        prepared.state;
                        declared_path = prepared.record["path"],
                    )
                end
                return task_local_storage(:wannier_native_input_shared_fresh_definition, false) do
                    _construct_wannierization_workflow(
                        original_config;
                        run_record,
                        native_reuse_preparation = prepared,
                        clean_window_sewing,
                        window_sewing_clean_tolerance,
                    )
                end
            end
        end
    end
end

"""
Construct ordinary or symmetry-adapted Wannier functions from native Julia DFT adapters.

The workflow keeps DFT input read-only, materializes only versioned HDF5
artifacts, runs the static operation/band/window/target compatibility preflight
before the numerical solver, and uses independent Z/U mixing.
"""
function construct_wannier_functions(
    original_config::WannierizationConfig;
    run_record = nothing,
    clean_window_sewing::Bool = false,
    window_sewing_clean_tolerance::Real = 1.0e-4,
)
    _reject_retired_wannierization_execution_modes(original_config)
    return with_spn_provenance_reuse() do
        _construct_wannierization_with_preparation(
            original_config;
            run_record,
            clean_window_sewing,
            window_sewing_clean_tolerance,
        )
    end
end

"""Select preparation storage without changing the solver or export arithmetic."""
function _construct_wannierization_with_preparation(
    original_config::WannierizationConfig;
    run_record = nothing,
    clean_window_sewing::Bool = false,
    window_sewing_clean_tolerance::Real = 1.0e-4,
)
    if effective_wannierization_mode(original_config) == :ordinary
        execution = original_config.input.preparation_execution
        execution.mode in (:dense_reference, :streaming_serial, :streaming_threads) ||
            throw(ArgumentError("invalid preparation execution mode"))
        1 <= execution.max_workers <= 4 ||
            throw(ArgumentError("preparation workers must be between 1 and 4"))
        return task_local_storage(:wannier_preparation_execution, execution) do
            if execution.mode == :dense_reference
                return _construct_wannierization_workflow(
                    original_config;
                    run_record,
                    clean_window_sewing,
                    window_sewing_clean_tolerance,
                )
            end
            directory = execution.checkpoint_directory
            if directory === nothing
                return mktempdir() do workspace
                    IO.with_preparation_storage(
                        () -> _construct_wannierization_workflow(
                            original_config;
                            run_record,
                            clean_window_sewing,
                            window_sewing_clean_tolerance,
                        ),
                        workspace,
                    )
                end
            end
            IO.with_preparation_storage(
                () -> _construct_wannierization_workflow(
                    original_config;
                    run_record,
                    clean_window_sewing,
                    window_sewing_clean_tolerance,
                ),
                joinpath(directory, "workspace"),
            )
        end
    end
    return _construct_wannierization_workflow(
        original_config;
        run_record,
        clean_window_sewing,
        window_sewing_clean_tolerance,
    )
end

# Construct the qualified workflow and adopt a terminal result only through its state checks.
function _construct_wannierization_workflow(
    original_config::WannierizationConfig;
    run_record = nothing,
    native_reuse_preparation = nothing,
    clean_window_sewing::Bool = false,
    window_sewing_clean_tolerance::Real = 1.0e-4,
)
    try
        configured_paths = wannierization_output_paths(original_config)
        if configured_paths !== nothing
            for path in (configured_paths.packed, configured_paths.report, configured_paths.log)
                ispath(path) && throw(ArgumentError("refusing to overwrite model output: $path"))
            end
        end
        paths = configured_paths
        log_io = nothing
        eig_for_tb = nothing
        mmn_for_tb = nothing
        gauge_links_for_tb = nothing
        representation_for_tb = nothing
        plan_for_tb = nothing
        operator_target_contract_for_tb = nothing
        resolved_profile_sources_for_export = Ref{Union{Nothing, Dict{String, String}}}(nothing)
        operator_profile_snapshot_reference_for_tb = Ref{Any}(nothing)
        failure_stage = Ref("NOT_RECORDED")
        failure_substage_id = Ref("NOT_RECORDED")
        failure_iteration = Ref("NOT_RECORDED")
        failure_last_operation = Ref("NOT_RECORDED")
        timed = @timed try
            failure_stage[] = "config_validation"
            failure_substage_id[] = "validate_wannierization_config"
            if native_reuse_preparation === nothing
                validate_wannierization_config(original_config)
                failure_last_operation[] = "config_validated"
                failure_stage[] = "input_read"
                failure_substage_id[] = "read_wannier_eig"
                generated_eig =
                    Wannierization.uses_generated_native_eigenvalues(original_config.input)
                eig =
                    generated_eig ? nothing : IO.read_wannier_eig(original_config.input.eig_file)
                basis = _configured_projection_basis(original_config.input)
                config = _config_with_projection_basis(original_config, basis)
                resolved_matrices = _resolve_wannier_matrix_elements(config, basis)
                if generated_eig
                    expected = Wannierization.generated_native_eigenvalue_path(config.input)
                    result = resolved_matrices.paw_result
                    result !== nothing && abspath(result.artifacts["eig"]) == expected || throw(
                        ArgumentError("owned native generated EIG artifact binding mismatch"),
                    )
                    eig = IO.read_wannier_eig(expected)
                end
            else
                config = native_reuse_preparation.config
                basis = native_reuse_preparation.basis
                eig = native_reuse_preparation.eig
                resolved_matrices = native_reuse_preparation.resolved_matrices
            end
            eig_for_tb = eig
            failure_last_operation[] = "matrix_elements_resolved"
            failure_stage[] = "representation_preparation"
            failure_substage_id[] = "prepare_band_representation"
            local operator_oracle_mmn_file, mmn, num_wannier, preparation
            local parent_representation, operator_target_contract, operator_profile_preflight
            local operator_profile_checkpoint_summary, auxiliary_sources, profile_files
            local scope, scoped, representation, plan, outer_masks, frozen_masks
            local compatibility_report, requested_policy
            is_pdwf = pdwf_enabled(config)
            precomputed_pdwf_amn = nothing
            raw_amn_for_pdwf = nothing
            pdwf_resolved = nothing
            pdwf_window_masks = nothing
            pdwf_sawf_early_failure = nothing
            native_preflight_error = nothing
            try
                if is_pdwf
                    # Ensure file-topology external EIG matches the native wavefunctions
                    # even when resolved_matrices was restored from an accepted matrix reference
                    # or when no extra native operators are requested.
                    if !Wannierization.uses_generated_native_eigenvalues(config.input)
                        if config.input.matrix_elements isa NativeVASPPAWMatrices
                            _validate_file_topology_vasp_eig(config, resolved_matrices)
                        elseif config.input.matrix_elements isa NativeQEPAWMatrices &&
                               resolved_matrices.paw_result !== nothing &&
                               haskey(resolved_matrices.paw_result.artifacts, "eig")
                            native_qe_eig = IO.read_wannier_eig(
                                resolved_matrices.paw_result.artifacts["eig"],
                            )
                            _validate_file_topology_qe_eig(eig, native_qe_eig.data)
                        end
                    end
                    raw_amn_for_pdwf =
                        hasproperty(resolved_matrices, :raw_amn) &&
                        resolved_matrices.raw_amn !== nothing ? resolved_matrices.raw_amn :
                        resolved_matrices.amn
                    if raw_amn_for_pdwf === nothing
                        native_for_pdwf = read_native_source(
                            something(config.input.source);
                            purpose = :physical_overlap,
                        )
                        if !Wannierization.uses_generated_native_eigenvalues(config.input) &&
                           config.input.source isa QuantumEspressoWavefunctionSource
                            _validate_file_topology_qe_eig(
                                eig,
                                _native_source_energies_matrix(native_for_pdwf),
                            )
                        end
                        precomputed_pdwf_amn =
                            generate_amn(native_for_pdwf, basis; normalize_trials = true)
                        raw_amn_for_pdwf = precomputed_pdwf_amn
                    end
                    pdwf_resolved = resolve_pdwf_config_windows(config, eig, raw_amn_for_pdwf)
                    pdwf_window_masks = (pdwf_resolved.outer_masks, pdwf_resolved.frozen_masks)
                end
                operator_oracle_mmn_file = _operator_oracle_mmn_file(resolved_matrices)
                mmn = resolved_matrices.mmn
                mmn_for_tb = mmn
                num_wannier = configured_num_wannier(config)
                println(stderr, "WN_PHASE begin band_representation rank=0")
                flush(stderr)
                preparation = _prepare_band_representation(
                    BandRepresentationPreparationConfig(
                        construction_policy = config.input.construction_policy,
                        wannierization_mode = config.input.wannierization_mode,
                        source = config.input.source,
                        sewing_backend = config.input.sewing_backend,
                        wavefunction_gauge_backend = config.input.wavefunction_gauge_backend,
                        wavefunction_gauge_hdf5 = config.input.wavefunction_gauge_hdf5,
                        authoritative_hamiltonian = config.input.authoritative_hamiltonian,
                        win_file = config.input.win_file,
                        geometry = config.input.geometry,
                        operation_indices = config.input.operation_indices,
                        eig_file = config.input.eig_file,
                        projection_basis = basis,
                        band_representation = config.input.band_representation,
                        band_representation_hdf5 = config.input.band_representation_hdf5,
                        output_hdf5 = config.output.band_representation_output_hdf5,
                        outer_min_ev = config.input.outer_min_ev,
                        outer_max_ev = config.input.outer_max_ev,
                        frozen_min_ev = config.input.frozen_min_ev,
                        frozen_max_ev = config.input.frozen_max_ev,
                        frozen_states = config.input.frozen_states,
                        num_wannier = num_wannier,
                        symmetry_tolerance = config.input.symmetry_tolerance,
                        degeneracy_tolerance_ev = config.input.degeneracy_tolerance_ev,
                        representation_tolerance = config.input.representation_tolerance,
                        target_center_matching_tolerance = config.input.target_center_matching_tolerance,
                        compatibility_policy = config.input.compatibility_policy,
                    );
                    compute_raw_diagnostics = config.output.band_representation_output_hdf5 !==
                                              nothing,
                    isolate_supplied_arrays = false,
                    preloaded_eig = eig,
                    precomputed_window_masks = pdwf_window_masks,
                    pdwf_closure_required = is_pdwf &&
                                            effective_wannierization_mode(config) ==
                                            :symmetry_adapted,
                )
                println(stderr, "WN_PHASE end band_representation rank=0")
                flush(stderr)
                parent_representation = preparation.representation
                if is_pdwf &&
                   effective_wannierization_mode(config) == :symmetry_adapted &&
                   preparation.compatibility_report.passed !== true
                    # Fail-fast before operator target contract, operator generation, or
                    # non-:full subgroup constraint scoping can bypass parent-group closure.
                    res_meta = pdwf_resolved.resolution
                    outer_bm = BitMatrix(hcat(pdwf_resolved.outer_masks...))
                    frozen_bm = BitMatrix(hcat(pdwf_resolved.frozen_masks...))
                    failed_summary = Dict{String, String}(
                        "engine" => "fast_wannier_engine_v1",
                        "requested_wannierization_mode" =>
                            String(config.input.wannierization_mode),
                        "effective_wannierization_mode" => "symmetry_adapted",
                        "compatibility_policy_requested" =>
                            String(config.input.compatibility_policy),
                        "compatibility_policy_effective" =>
                            String(preparation.effective_compatibility_policy),
                        "pdwf_enabled" => "true",
                        "pdwf_threshold_mode" => String(res_meta.mode),
                        "pdwf_dis_proj_min" =>
                            res_meta.dis_proj_min === nothing ? "NONE" :
                            repr(res_meta.dis_proj_min),
                        "pdwf_dis_proj_max" =>
                            res_meta.dis_proj_max === nothing ? "NONE" :
                            repr(res_meta.dis_proj_max),
                        "pdwf_otsu_num_bins" => string(res_meta.otsu_num_bins),
                        "pdwf_otsu_occupied_bins" => string(res_meta.otsu_occupied_bins),
                        "pdwf_otsu_class_mode" => String(res_meta.otsu_class_mode),
                        "pdwf_otsu_between_class_variance" =>
                            isfinite(res_meta.otsu_between_class_variance) ?
                            repr(res_meta.otsu_between_class_variance) : "NOT_APPLICABLE",
                        "pdwf_band_block_label_expansion_disabled" => "true",
                        "pdwf_diagnostics_json" => pdwf_resolved.diagnostics_json,
                        "disentanglement_outer_mask_definition" =>
                            SymmetryFoundation.qualification_mask_definition(outer_bm),
                        "disentanglement_frozen_mask_definition" =>
                            SymmetryFoundation.qualification_mask_definition(frozen_bm),
                        "pdwf_sawf_closure_status" => "FAILED",
                        "compatibility_admission" => "REJECTED_PDWF_SAWF_CLOSURE",
                        "failure_class" => "REPRESENTATION_A",
                    )
                    failed_diags = WannierizationDiagnostic[
                        preparation.compatibility_report.diagnostics...,
                        WannierizationDiagnostic(
                            :PDWF_SAWF_CLOSURE_FAILED,
                            :error,
                            "PDWF outer/frozen masks failed parent-group SAWF representation closure validation (report.passed === false); band_block_labels auto-expansion is disabled for PDWF masks.";
                            context = Dict(
                                "wannierization_mode" =>
                                    String(config.input.wannierization_mode),
                                "effective_wannierization_mode" => "symmetry_adapted",
                                "compatibility_policy" =>
                                    String(config.input.compatibility_policy),
                                "constraint_operation_scope" => String(
                                    config.solver.acceleration.constraint_operation_scope,
                                ),
                            ),
                        ),
                    ]
                    pdwf_sawf_early_failure = WannierizationResult(
                        REPRESENTATION_INCOMPATIBLE,
                        zeros(ComplexF64, 0, 0, 0),
                        zeros(Float64, 0, 3),
                        Float64[],
                        WannierizationIteration[],
                        failed_diags,
                        failed_summary,
                        nothing,
                        nothing,
                        nothing,
                        WannierizationArtifacts(),
                        nothing,
                    )
                end
                if pdwf_sawf_early_failure === nothing
                    println(stderr, "WN_PHASE begin operator_target rank=0")
                    flush(stderr)
                    operator_target_contract =
                        if operator_output_requires_target_contract(config)
                            wannier_operator_target_contract(
                                config,
                                eig,
                                mmn,
                                operator_oracle_mmn_file,
                                resolved_matrices.mmn_file;
                                precomputed_window_masks = pdwf_window_masks,
                            )
                        else
                            nothing
                        end
                    println(stderr, "WN_PHASE end operator_target rank=0")
                    flush(stderr)
                    operator_target_contract_for_tb = operator_target_contract
                end
            catch exception
                native_reuse_preparation === nothing && rethrow()
                native_preflight_error = sprint(showerror, exception)
            end
            if native_reuse_preparation !== nothing
                _native_input_reuse_phase(false, "representation_before_operators") do
                    native_preflight_error === nothing ||
                        throw(ArgumentError(native_preflight_error))
                end
            end
            if pdwf_sawf_early_failure !== nothing
                pdwf_sawf_early_failure
            else
                failure_stage[] = "native_operator_generation"
                failure_substage_id[] = "generate_native_operator_outputs"
                adopted_operator_profile = generate_native_operator_outputs(
                    config,
                    resolved_matrices,
                    operator_target_contract;
                    accepted_result = nothing,
                    eig,
                )
                try
                    operator_profile_preflight =
                        adopted_operator_profile === nothing ?
                        preflight_wannierization_operator_profile(
                            config,
                            eig,
                            mmn,
                            operator_target_contract;
                            native_source_files = config.input.matrix_elements isa
                                                  ExternalOverlapProjectionMatrices &&
                                                  config.input.source !== nothing ?
                                                  native_preparation_source_files(
                                config.input.source,
                            ) : nothing,
                            precomputed_window_masks = pdwf_window_masks,
                        ) : adopted_operator_profile
                    operator_profile_checkpoint_summary = Dict{String, String}(
                        "operator_profile_preflight_$(key)" => value for
                        (key, value) in operator_profile_preflight
                    )
                    if hasproperty(resolved_matrices, :accepted_matrix_reference)
                        operator_profile_checkpoint_summary["native_matrix_acceptance_json"] =
                            JSON3.write(resolved_matrices.accepted_matrix_reference)
                    end
                    if native_reuse_preparation !== nothing
                        operator_profile_checkpoint_summary["native_matrix_input_origin"] = "VALIDATED_ACCEPTED_INPUT_REUSE_NEW_OPTIMIZER_TRAJECTORY"
                    end
                    auxiliary_sources = copy(parent_representation.input_definitions)
                    profile_files = operator_profile_source_files(config)
                    isempty(profile_files) || (
                        auxiliary_sources["operator_profile_sources"] =
                            IO.scientific_source_collection_definition(
                                profile_files;
                                reference_root = config.checkpoint.reference_root,
                                directory = something(config.checkpoint.reference_root, tempdir()),
                            )
                    )
                    operator_profile_snapshot_reference_for_tb[] =
                        get(auxiliary_sources, "operator_profile_sources", nothing)
                    parent_representation = BandRepresentation(
                        (
                            getfield(parent_representation, name) for
                            name in fieldnames(BandRepresentation)[1:16]
                        )...;
                        conventions = parent_representation.conventions,
                        input_sha256 = parent_representation.input_sha256,
                        input_definitions = auxiliary_sources,
                        copy_arrays = false,
                    )
                    scope = config.solver.acceleration.constraint_operation_scope
                    scoped = constraint_scoped_representation(parent_representation, scope)
                    representation = scoped.representation
                    representation_for_tb = representation
                    plan =
                        effective_wannierization_mode(config) == :ordinary ?
                        identity_wannier_plan(num_wannier, only(representation.operations)) :
                        build_wannier_symmetry_plan(
                            basis,
                            representation.operations;
                            tolerance = config.input.target_center_matching_tolerance,
                            construction_policy = config.input.construction_policy,
                        )
                    plan_for_tb = plan
                    outer_masks = [
                        BitVector(preparation.qualification_scope.outer_mask[:, kpoint]) for
                        kpoint in axes(preparation.qualification_scope.outer_mask, 2)
                    ]
                    frozen_masks = [
                        BitVector(preparation.qualification_scope.frozen_mask[:, kpoint])
                        for kpoint in axes(preparation.qualification_scope.frozen_mask, 2)
                    ]
                    compatibility_report = if scope == :full
                        preparation.compatibility_report
                    else
                        validate_band_representation_compatibility(
                            representation,
                            plan;
                            outer_mask = outer_masks,
                            frozen_mask = frozen_masks,
                            tolerance = config.input.representation_tolerance,
                        )
                    end
                    requested_policy = config.input.compatibility_policy
                    config = _config_with_compatibility_policy(
                        config,
                        preparation.effective_compatibility_policy,
                    )
                    paths === nothing || (
                        log_io = open_wannierization_log(
                            paths.log,
                            config,
                            representation;
                            compatibility = compatibility_report,
                            restart = false,
                            pdwf_resolved = pdwf_resolved,
                        )
                    )
                catch exception
                    native_reuse_preparation === nothing && rethrow()
                    native_preflight_error = sprint(showerror, exception)
                end
                if native_reuse_preparation !== nothing
                    _native_input_reuse_phase(false, "representation_operator_and_log") do
                        native_preflight_error === nothing ||
                            throw(ArgumentError(native_preflight_error))
                    end
                end
                begin
                    local scdm_only, need_native, native, amn, paw_scdm_input, upstream_diagnostics
                    native_initializer_error = nothing
                    try
                        scdm_only =
                            config.solver.initialization_backend isa
                            Wannierization.PAWSCDMInitialization &&
                            resolved_matrices.amn === nothing &&
                            config.input.source === nothing
                        need_native =
                            config.solver.initialization == :amn &&
                            !scdm_only &&
                            resolved_matrices.amn === nothing &&
                            precomputed_pdwf_amn === nothing
                        native =
                            need_native ?
                            read_native_source(
                                something(config.input.source);
                                purpose = :physical_overlap,
                            ) : nothing
                        amn = if config.solver.initialization == :amn && !scdm_only
                            if resolved_matrices.amn !== nothing
                                resolved_matrices.amn
                            elseif precomputed_pdwf_amn !== nothing
                                precomputed_pdwf_amn
                            else
                                generate_amn(native, basis)
                            end
                        else
                            nothing
                        end
                        paw_scdm_input =
                            if config.solver.initialization_backend isa
                               Wannierization.PAWSCDMInitialization
                                artifact = read_paw_scdm_input_artifact(
                                    something(config.solver.paw_scdm_input_hdf5),
                                )
                                ordinary = effective_wannierization_mode(config) == :ordinary
                                artifact.content_authentication == "NOT_PERFORMED" || throw(
                                    ArgumentError(
                                        "SCDM_INPUT_PRECONDITION: unsupported authentication contract",
                                    ),
                                )
                                if !ordinary
                                    config.input.wavefunction_gauge_hdf5 === nothing && throw(
                                        ArgumentError(
                                            "SCDM_INPUT_PRECONDITION: strict gauge HDF5 is required",
                                        ),
                                    )
                                    IO.validate_scientific_source_collection(
                                        Dict(
                                            "GAUGE" => abspath(
                                                something(config.input.wavefunction_gauge_hdf5),
                                            ),
                                        ),
                                        artifact.source_gauge_reference,
                                    )
                                    if config.input.band_representation_hdf5 !== nothing
                                        IO.validate_scientific_source_collection(
                                            Dict(
                                                "REPRESENTATION" => abspath(
                                                    something(
                                                        config.input.band_representation_hdf5,
                                                    ),
                                                ),
                                            ),
                                            artifact.strict_representation_reference,
                                        )
                                    elseif representation_source(config) != :detected
                                        throw(
                                            ArgumentError(
                                                "SCDM_INPUT_PRECONDITION: representation input or detected rebuild required",
                                            ),
                                        )
                                    end
                                    authority = get(
                                        representation.conventions,
                                        "authoritative_hamiltonian",
                                        "native_dft",
                                    )
                                    authority_sha256 = get(
                                        representation.conventions,
                                        "authoritative_hamiltonian_sha256",
                                        "LEGACY_NATIVE_DFT",
                                    )
                                    artifact.authoritative_hamiltonian == authority || throw(
                                        ArgumentError(
                                            "SCDM_INPUT_PRECONDITION: Hamiltonian authority differs",
                                        ),
                                    )
                                    artifact.authoritative_hamiltonian_definition ==
                                    authority_sha256 || throw(
                                        ArgumentError(
                                            "SCDM_INPUT_PRECONDITION: authority digest differs",
                                        ),
                                    )
                                end
                                artifact
                            else
                                nothing
                            end
                        upstream_diagnostics =
                            WannierizationDiagnostic[preparation.diagnostics...]
                        if resolved_matrices.paw_result isa VASPPAWMatrixElementResult &&
                           config.input.matrix_elements isa NativeVASPPAWMatrices
                            append!(
                                upstream_diagnostics,
                                _native_vasp_paw_gate_diagnostics(
                                    resolved_matrices.paw_result,
                                    config.input.matrix_elements.thresholds,
                                ),
                            )
                        end
                        if resolved_matrices.paw_result isa
                           Wannierization.QEPAWMatrixElementResult &&
                           config.input.matrix_elements isa NativeQEPAWMatrices
                            append!(
                                upstream_diagnostics,
                                _native_qe_paw_gate_diagnostics(
                                    resolved_matrices.paw_result,
                                    config.input.matrix_elements.thresholds,
                                ),
                            )
                        end
                        if resolved_matrices.paw_result !== nothing &&
                           !resolved_matrices.paw_result.passed
                            push!(
                                upstream_diagnostics,
                                WannierizationDiagnostic(
                                    :NATIVE_PAW_QUALITY_STANDARD_CONTINUE,
                                    :warning,
                                    join(resolved_matrices.paw_result.diagnostics, "; ");
                                    context = Dict(
                                        "stage" => "matrix_preparation",
                                        "gate_result" => "FAIL",
                                        "action" => "CONTINUE_STANDARD",
                                    ),
                                ),
                            )
                        end
                    catch exception
                        native_reuse_preparation === nothing && rethrow()
                        native_initializer_error = sprint(showerror, exception)
                    end
                    if native_reuse_preparation !== nothing
                        _native_input_reuse_phase(false, "initializer_and_observer") do
                            native_initializer_error === nothing ||
                                throw(ArgumentError(native_initializer_error))
                        end
                    end
                    failure_stage[] = "solver"
                    failure_substage_id[] = "solver_initialization"
                    failure_last_operation[] = "representation_prepared"
                    solved = solve_wannierization_config(
                        config,
                        representation,
                        eig,
                        mmn,
                        plan;
                        amn,
                        raw_amn = raw_amn_for_pdwf,
                        compatibility_report,
                        paw_scdm_input,
                        clean_window_sewing,
                        window_sewing_clean_tolerance,
                        pdwf_resolved,
                    )
                    failure_last_operation[] = "solver_completed"
                    summary = Dict{String, String}(solved.input_summary)
                    merge!(summary, operator_profile_checkpoint_summary)
                    for (key, value) in representation.conventions
                        startswith(key, "operation_selection_") && (summary[key] = value)
                    end
                    summary["construction_policy"] = String(config.input.construction_policy)
                    summary["quality_review_recommended"] = string(
                        get(summary, "construction_quality_failed", "false") == "true" ||
                        !(solved.status in (COMPLETED, COMPLETED_WITH_WARNINGS)),
                    )
                    summary["construction_gauge_metrics_json"] =
                        get(representation.conventions, "construction_gauge_metrics_json", "")
                    summary["compatibility_policy_requested"] = String(requested_policy)
                    summary["compatibility_policy_effective"] =
                        String(preparation.effective_compatibility_policy)
                    summary["symmetry_tolerance"] = string(config.input.symmetry_tolerance)
                    summary["symmetry_tolerance_status"] =
                        String(preparation.symmetry_tolerance_status)
                    if hasproperty(resolved_matrices, :accepted_matrix_reference)
                        summary["native_matrix_acceptance_json"] =
                            JSON3.write(resolved_matrices.accepted_matrix_reference)
                    end
                    summary["matrix_element_source"] = resolved_matrices.source_kind
                    summary["matrix_element_content_authentication"] = "NOT_PERFORMED"
                    summary["matrix_element_gauge_provenance_file"] =
                        resolved_matrices.gauge_provenance_file === nothing ? "" :
                        abspath(resolved_matrices.gauge_provenance_file)
                    if solved.restart_state !== nothing &&
                       size(solved.v_matrix) == (
                        size(representation.energies_ev, 1),
                        num_wannier,
                        size(representation.energies_ev, 2),
                    )
                        want_tb_links =
                            paths !== nothing && (
                                original_config.output.write_model_tb ||
                                !isempty(original_config.output.tb_output_formats)
                            )
                        if want_tb_links
                            gauge_links_for_tb = Array{ComplexF64, 4}(
                                undef,
                                num_wannier,
                                num_wannier,
                                mmn.num_neighbors,
                                size(representation.energies_ev, 2),
                            )
                        end
                        link_diagnostics = wannier_gauge_link_diagnostics(
                            solved.v_matrix,
                            mmn,
                            solved.restart_state.stencil.weights;
                            store_links = gauge_links_for_tb,
                        )
                        record_wannier_gauge_link_summary!(summary, link_diagnostics)
                    end
                    summary["constraint_operation_scope"] = String(scope)
                    summary["constraint_operation_parent_indices"] =
                        join(scoped.parent_operation_indices, ',')
                    if scope != :full
                        summary["symmetry_ablation_classification"] = "DIAGNOSTIC_SYMMETRY_ABLATION"
                    end
                    diagnostics = _unique_construction_diagnostics(
                        vcat(solved.diagnostics, upstream_diagnostics),
                    )
                    updated_wannierization_result(solved; input_summary = summary, diagnostics)
                end
            end
        catch exception
            backtrace = catch_backtrace()
            status = exception isa ArgumentError ? INVALID_INPUT : IO_FAILURE
            code = status == INVALID_INPUT ? :INVALID_INPUT : :IO_FAILURE
            _workflow_failure(
                status,
                code,
                exception,
                original_config,
                backtrace;
                stage = failure_stage[],
                substage_id = failure_substage_id[],
                current_iteration = failure_iteration[],
                last_successful_operation = failure_last_operation[],
            )
        end
        result = timed.value
        policy_summary = copy(result.input_summary)
        policy_summary["construction_policy"] = String(original_config.input.construction_policy)
        policy_summary["ordinary_calculation_policy_version"] = "1.0"
        quality_failed =
            get(policy_summary, "construction_quality_failed", "false") == "true" || any(
                diagnostic -> get(diagnostic.context, "gate_result", "") == "FAIL",
                result.diagnostics,
            )
        policy_summary["quality_review_recommended"] =
            string(quality_failed || !(result.status in (COMPLETED, COMPLETED_WITH_WARNINGS)))
        policy_summary["model_qualification"] = "COMPUTATION_READY"
        policy_summary["construction_quality_failed"] = string(quality_failed)
        result = updated_wannierization_result(result; input_summary = policy_summary)
        checkpoint_path = nothing
        packed_path = nothing
        exported_operators = nothing
        reference_checkpoint_path = nothing
        validated_path = nothing
        tb_export_attempted = false
        diagnostics = WannierizationDiagnostic[result.diagnostics...]
        outcome_summary = Dict{String, String}(result.input_summary)
        accepted_state_gate = accepted_state_tb_export_gate(result, original_config)
        primary_failure_reason = _primary_terminal_failure_reason(result)
        if primary_failure_reason === nothing
            outcome_summary["model_availability"] =
                result.status in (COMPLETED, COMPLETED_WITH_WARNINGS) ? "CONVERGED" :
                accepted_state_gate.classification
            outcome_summary["accepted_state_export_gate_reason"] =
                result.status in (COMPLETED, COMPLETED_WITH_WARNINGS) ? "CONVERGED_EXPORT_PATH" :
                accepted_state_gate.reason
        else
            outcome_summary["model_availability"] = "UNAVAILABLE"
            outcome_summary["accepted_state_export_gate_reason"] = primary_failure_reason
        end
        outcome_summary["tb_export_status"] = "NOT_EXPORTED"
        outcome_summary["numerical_quality"] =
            _has_accepted_wannierization_state(result, original_config) ?
            "PENDING_EXPORT_VALIDATION" : "NO_VALID_STATE"
        controlled_diagnostic =
            get(outcome_summary, "controlled_symmetrization_quality_review_recommended", "false") ==
            "true"
        if controlled_diagnostic
            outcome_summary["physics_qualification"] = "CONTROLLED_SYMMETRIZATION_HOLD"
            outcome_summary["tb_export_classification"] = "STANDARD_CONTROLLED_SYMMETRIZATION"
            outcome_summary["band_result_classification"] = "STANDARD_CONTROLLED_SYMMETRIZATION"
        end
        result = updated_wannierization_result(result; input_summary = outcome_summary)
        terminal_state = true
        if paths !== nothing && paths.checkpoint !== nothing
            try
                result = _with_wannierization_eligibility(
                    _result_for_terminal_persistence(result),
                    original_config,
                )
                checkpoint_path = write_wannierization_checkpoint_hdf5(
                    paths.checkpoint,
                    result;
                    reference_root = original_config.checkpoint.reference_root,
                )
            catch exception
                push!(
                    diagnostics,
                    WannierizationDiagnostic(:IO_FAILURE, :error, sprint(showerror, exception)),
                )
                result = updated_wannierization_result(result; status = IO_FAILURE, diagnostics)
                terminal_state = false
            end
        end
        if paths !== nothing &&
           terminal_state &&
           (
               original_config.output.write_model_tb ||
               !isempty(original_config.output.tb_output_formats)
           ) &&
           (
               result.status in (COMPLETED, COMPLETED_WITH_WARNINGS) ||
               accepted_state_tb_export_allowed(result, original_config)
           ) &&
           _has_accepted_wannierization_state(result, original_config)
            tb_export_attempted = true
            try
                packed_path, reference_checkpoint_path, export_metadata, exported_operators =
                    export_wannierization_tb(
                        result,
                        something(eig_for_tb),
                        something(mmn_for_tb),
                        original_config,
                        paths,
                        effective_wannierization_mode(original_config) == :ordinary ? nothing :
                        plan_for_tb,
                        operator_target_contract = operator_target_contract_for_tb,
                        return_operators = true,
                        resolved_profile_sources = resolved_profile_sources_for_export[],
                        operator_profile_snapshot_reference = operator_profile_snapshot_reference_for_tb[],
                        precomputed_links = gauge_links_for_tb,
                    )
                gauge_links_for_tb = nothing
                outcome_summary = Dict{String, String}(result.input_summary)
                merge!(outcome_summary, export_metadata)
                result = updated_wannierization_result(result; input_summary = outcome_summary)
            catch exception
                push!(
                    diagnostics,
                    WannierizationDiagnostic(
                        :TB_EXPORT_FAILED,
                        :error,
                        sprint(showerror, exception, catch_backtrace()),
                    ),
                )
                outcome_summary = Dict{String, String}(result.input_summary)
                outcome_summary["tb_export_status"] = "NOT_EXPORTED"
                outcome_summary["model_availability"] = "UNAVAILABLE"
                outcome_summary["accepted_state_export_gate_reason"] = "TB_EXPORT_FAILED: $(sprint(showerror, exception))"
                outcome_summary["tb_export_failure_class"] = "FATAL_INTEGRITY"
                outcome_summary["numerical_quality"] =
                    get(outcome_summary, "numerical_quality", "INVALID_ACCEPTED_STATE")
                result = updated_wannierization_result(result; input_summary = outcome_summary)
            end
        end
        hamiltonian_covariance_threshold =
            _final_tb_hamiltonian_covariance_threshold(original_config)
        qualification = if packed_path === nothing
            tb_symmetry_unavailable(
                tb_export_attempted ? "TB_EXPORT_FAILED" : "TB_NOT_AVAILABLE",
                hamiltonian_covariance_threshold;
                input_summary = result.input_summary,
            )
        elseif original_config.output.final_tb_symmetry_report_enabled !== true
            tb_symmetry_unavailable(
                "EXPLICIT_SYMMETRY_CHECK_NOT_REQUESTED",
                hamiltonian_covariance_threshold;
                input_summary = result.input_summary,
            )
        else
            try
                diagnostic_representation = representation_for_tb
                diagnostic_plan = plan_for_tb
                if effective_wannierization_mode(original_config) == :ordinary
                    diagnostic_representation = nothing
                    diagnostic_plan = nothing
                    if original_config.output.final_tb_symmetry_report_enabled === true
                        context = _ordinary_posthoc_qualification_context(
                            original_config,
                            representation_for_tb,
                        )
                        diagnostic_representation = context.representation
                        diagnostic_plan = context.plan
                    end
                end
                if diagnostic_plan !== nothing
                    summary = copy(result.input_summary)
                    summary["final_tb_checked_operation_count"] =
                        string(length(diagnostic_plan.operations))
                    result = updated_wannierization_result(result; input_summary = summary)
                end
                lo_f = Float64(something(original_config.input.frozen_min_ev, -Inf))
                hi_f = Float64(something(original_config.input.frozen_max_ev, Inf))
                ref_window =
                    !isnan(lo_f) &&
                    !isnan(hi_f) &&
                    lo_f <= hi_f &&
                    (isfinite(lo_f) || isfinite(hi_f)) ? (lo_f, hi_f) : nothing
                sawf_mode = effective_wannierization_mode(original_config) == :symmetry_adapted
                frame_iso =
                    sawf_mode ?
                    tryparse(Float64, get(result.input_summary, "hard_gate_isometry", "")) :
                    nothing
                frame_frz =
                    sawf_mode ?
                    tryparse(Float64, get(result.input_summary, "hard_gate_frozen", "")) :
                    nothing
                frame_cov =
                    sawf_mode ?
                    tryparse(Float64, get(result.input_summary, "hard_gate_covariance", "")) :
                    nothing
                # Tier-2 frame pre-gate covariance limit (hard-capped by TB_TIER2_FRAME_COVARIANCE_CAP = 1e-9);
                # this does not reflect relaxed warn-and-continue solver tolerances and does not alter Tier-1.
                frame_cov_tol =
                    sawf_mode ?
                    max(Float64(original_config.input.representation_tolerance), 1.0e-9) :
                    nothing
                qualify_exported_wannierization_tb(
                    packed_path,
                    something(exported_operators),
                    diagnostic_representation,
                    diagnostic_plan;
                    hamiltonian_covariance_threshold,
                    persist_hdf5 = false,
                    reference_energy_window_ev = ref_window,
                    frame_isometry_residual = frame_iso,
                    frame_frozen_residual = frame_frz,
                    frame_covariance_residual = frame_cov,
                    frame_covariance_tolerance = frame_cov_tol,
                )
            catch exception
                push!(
                    diagnostics,
                    WannierizationDiagnostic(
                        :TB_SYMMETRY_CHECK_FAILED,
                        :error,
                        sprint(showerror, exception),
                    ),
                )
                tb_symmetry_incomplete(
                    effective_wannierization_mode(original_config) == :ordinary ?
                    "ORDINARY_POSTHOC_CONTEXT_OR_EVALUATION_FAILED: $(sprint(showerror, exception))" :
                    "SYMMETRY_CHECK_EVALUATION_FAILED",
                    hamiltonian_covariance_threshold;
                    input_summary = result.input_summary,
                )
            end
        end
        outcome_summary = Dict{String, String}(result.input_summary)
        outcome_summary["final_tb_hamiltonian_covariance_threshold"] =
            string(hamiltonian_covariance_threshold)
        outcome_summary["final_tb_hamiltonian_covariance_threshold_contract"] = "FORMAL_REPRESENTATION_TOLERANCE"
        outcome_summary["tb_symmetry_qualification"] = qualification.overall
        outcome_summary["tb_qualification_failure_class"] =
            qualification.overall == "FAIL" ? "QUALIFICATION_FAIL" : qualification.overall
        outcome_summary["tb_symmetry_qualification_reason"] = qualification.reason
        outcome_summary["tb_symmetry_content_authentication"] = "NOT_PERFORMED"
        if get(outcome_summary, "controlled_symmetrization_quality_review_recommended", "false") ==
           "true"
            outcome_summary["physics_qualification"] = "CONTROLLED_SYMMETRIZATION_HOLD"
            outcome_summary["tb_export_classification"] = "STANDARD_CONTROLLED_SYMMETRIZATION"
            outcome_summary["band_result_classification"] = "STANDARD_CONTROLLED_SYMMETRIZATION"
        end
        result = updated_wannierization_result(
            result;
            input_summary = outcome_summary,
            tb_symmetry_qualification = qualification,
        )
        artifacts = WannierizationArtifacts(
            checkpoint_hdf5 = checkpoint_path,
            validated_checkpoint_hdf5 = validated_path,
            wannierization_log = paths === nothing ? nothing : paths.log,
            packed_hdf5 = packed_path,
            model_tb = reference_checkpoint_path,
            tb_symmetry_json = nothing,
        )
        result = updated_wannierization_result(
            result;
            diagnostics,
            checkpoint_file = checkpoint_path,
            artifacts,
        )
        if checkpoint_path !== nothing
            try
                result = _with_wannierization_eligibility(
                    _result_for_terminal_persistence(result),
                    original_config,
                )
                checkpoint_path = write_wannierization_checkpoint_hdf5(
                    paths.checkpoint,
                    result;
                    reference_root = original_config.checkpoint.reference_root,
                )
            catch exception
                diagnostics = WannierizationDiagnostic[
                    result.diagnostics...,
                    WannierizationDiagnostic(:IO_FAILURE, :error, sprint(showerror, exception)),
                ]
                result = updated_wannierization_result(result; status = IO_FAILURE, diagnostics)
            end
        end
        artifacts = WannierizationArtifacts(
            checkpoint_hdf5 = checkpoint_path,
            validated_checkpoint_hdf5 = validated_path,
            wannierization_log = paths === nothing ? nothing : paths.log,
            packed_hdf5 = packed_path,
            model_tb = reference_checkpoint_path,
            tb_symmetry_json = nothing,
        )
        result = updated_wannierization_result(result; checkpoint_file = checkpoint_path, artifacts)
        report_error = nothing
        if log_io !== nothing
            try
                write_wannierization_final(
                    log_io,
                    result,
                    original_config,
                    artifacts;
                    wall_time = timed.time,
                    allocated_bytes = timed.bytes,
                    gc_time = timed.gctime,
                    run_record,
                )
            catch exception
                report_error = sprint(showerror, exception)
            finally
                isopen(log_io) && close(log_io)
            end
        end
        report_error === nothing || error("model report write failed: $report_error")
        return result
    finally
        if @isdefined(log_io)
            log_io === nothing || !isopen(log_io) || close(log_io)
        end
    end
end
