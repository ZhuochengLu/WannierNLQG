const TB_POSITION_COVARIANCE_THRESHOLD = 1.0e-5
const TB_WCC_ORBIT_THRESHOLD_ANGSTROM = 1.0e-5
const TB_HAMILTONIAN_HERMITICITY_THRESHOLD_EV = 1.0e-10
const TB_POSITION_HERMITICITY_THRESHOLD_ANGSTROM = 1.0e-10
const TB_KSTAR_THRESHOLD_EV = 1.0e-8
const TB_HAMILTONIAN_IDEMPOTENCE_THRESHOLD_EV = 1.0e-10
const TB_POSITION_IDEMPOTENCE_THRESHOLD_ANGSTROM = 1.0e-9

# Immutable Tier-2 upstream-noise calibration constants and non-relaxable hard caps.
const TB_TIER2_KSTAR_CAP_EV = 5.0e-6
const TB_TIER2_HAMILTONIAN_COVARIANCE_CAP = 5.0e-7
const TB_TIER2_DFT_STAR_MULTIPLIER = 1.25
const TB_TIER2_PAW_COMMUTATOR_KSTAR_WEIGHT = 0.20
const TB_TIER2_HAMILTONIAN_COVARIANCE_MULTIPLIER = 1.25
const TB_TIER2_FRAME_ISOMETRY_LIMIT = 1.0e-10
const TB_TIER2_FRAME_FROZEN_LIMIT = 1.0e-10
const TB_TIER2_FRAME_COVARIANCE_CAP = 1.0e-9
const TB_TIER2_CALIBRATABLE_METRICS =
    ("hamiltonian_covariance_relative_max", "kstar_spectral_residual_ev")

const TB_SYMMETRY_REQUIRED_METRICS = (
    "hamiltonian_covariance_relative_max",
    "centerless_position_covariance_relative_max",
    "wcc_symmetry_orbit_residual_angstrom",
    "hamiltonian_hermiticity_max_ev",
    "position_hermiticity_max_angstrom",
    "kstar_spectral_residual_ev",
    "hamiltonian_projection_idempotence_max_ev",
    "centerless_position_projection_idempotence_max_angstrom",
)

# Construct one evaluated scalar against a threshold frozen before this run.
function _tb_symmetry_metric(name, value, threshold, convention)
    passed = Float64(value) <= Float64(threshold)
    return TBSymmetryMetric(
        name,
        value,
        threshold,
        passed ? "PASS" : "FAIL",
        "APPLICABLE",
        passed ? "WITHIN_PREDECLARED_THRESHOLD" : "EXCEEDS_PREDECLARED_THRESHOLD",
        convention,
    )
end

# Retain a required but unavailable scalar without manufacturing a value.
function _tb_symmetry_unavailable_metric(name, threshold, reason, convention; not_run = false)
    return TBSymmetryMetric(
        name,
        nothing,
        threshold,
        not_run ? "NOT_RUN" : "NOT_APPLICABLE",
        "NOT_APPLICABLE",
        reason,
        convention,
    )
end

# Preserve the authority/scope provenance even when no final TB exists.  These
# fields remain audit metadata only; NOT_RUN never becomes production eligible.
function _tb_symmetry_unavailable_metadata(input_summary)
    threshold = tryparse(Float64, get(input_summary, "target_leakage_threshold", "NOT_RECORDED"))
    return (
        authoritative_hamiltonian = get(input_summary, "authoritative_hamiltonian", "native_dft"),
        authoritative_hamiltonian_sha256 = get(
            input_summary,
            "authoritative_hamiltonian_sha256",
            "LEGACY_NATIVE_DFT",
        ),
        energy_shift_qualification = get(
            input_summary,
            "energy_shift_qualification",
            "legacy_energy_shift_hard_gate",
        ),
        maximum_energy_shift_audit_reference_ev = get(
            input_summary,
            "maximum_energy_shift_audit_reference_ev",
            "NOT_APPLICABLE",
        ),
        rms_energy_shift_audit_reference_ev = get(
            input_summary,
            "rms_energy_shift_audit_reference_ev",
            "NOT_APPLICABLE",
        ),
        target_energy_shift_audit_status = get(
            input_summary,
            "target_energy_shift_audit_status",
            "NOT_APPLICABLE",
        ),
        symmetrized_parent_energy_shift_audit_status = get(
            input_summary,
            "symmetrized_parent_energy_shift_audit_status",
            "NOT_APPLICABLE",
        ),
        residual_gate_phase = get(
            input_summary,
            "residual_gate_phase",
            "legacy_pre_symmetrization",
        ),
        raw_preflight_diagnostic_status = get(
            input_summary,
            "raw_preflight_diagnostic_status",
            "NOT_APPLICABLE",
        ),
        native_difference_qualification = get(
            input_summary,
            "native_difference_qualification",
            "legacy_hard_gate",
        ),
        native_difference_audit_status = get(
            input_summary,
            "native_difference_audit_status",
            "NOT_APPLICABLE",
        ),
        qualification_scope = get(input_summary, "qualification_scope", "full_parent"),
        target_anchor = get(input_summary, "target_anchor", "NOT_APPLICABLE"),
        target_complement_completion = get(
            input_summary,
            "target_complement_completion",
            "NOT_APPLICABLE",
        ),
        target_complement_max_element_ev = get(
            input_summary,
            "target_complement_max_element_ev",
            "NOT_APPLICABLE",
        ),
        auxiliary_parent_qualification = get(
            input_summary,
            "auxiliary_parent_qualification",
            "legacy_hard_gate",
        ),
        symmetrized_target_subspace_status = get(
            input_summary,
            "symmetrized_target_subspace_status",
            "NOT_APPLICABLE",
        ),
        auxiliary_parent_audit_status = get(
            input_summary,
            "auxiliary_parent_audit_status",
            "NOT_APPLICABLE",
        ),
        target_scope_production_eligible = false,
        target_leakage_semantics = get(input_summary, "target_leakage_semantics", "NOT_APPLICABLE"),
        target_leakage_formula_definition = get(
            input_summary,
            "target_leakage_formula_definition",
            "NOT_RECORDED",
        ),
        target_leakage_threshold = threshold,
        scoped_production_eligible = false,
        global_production_eligible = false,
    )
end

# Build the complete metric inventory for a run where no final TB exists.
function _tb_symmetry_unavailable(
    reason::AbstractString,
    hamiltonian_covariance_threshold;
    input_summary = Dict{String, String}(),
)
    thresholds = (
        hamiltonian_covariance_threshold,
        TB_POSITION_COVARIANCE_THRESHOLD,
        TB_WCC_ORBIT_THRESHOLD_ANGSTROM,
        TB_HAMILTONIAN_HERMITICITY_THRESHOLD_EV,
        TB_POSITION_HERMITICITY_THRESHOLD_ANGSTROM,
        TB_KSTAR_THRESHOLD_EV,
        TB_HAMILTONIAN_IDEMPOTENCE_THRESHOLD_EV,
        TB_POSITION_IDEMPOTENCE_THRESHOLD_ANGSTROM,
    )
    conventions = (
        "relative max of the normalized real-space Hamiltonian covariance residual",
        "relative max after removing delta_mn delta_R0 tau_n from normalized position",
        "minimum-image Cartesian residual of every supported Wannier-center orbit",
        "max_R norm(H(R)-H(-R)^dagger) in the normalized TB convention",
        "max_R,alpha norm(r_alpha(R)-r_alpha(-R)^dagger) after TB normalization",
        "maximum sorted-eigenvalue residual over the complete representation k-star",
        "max absolute difference P(P(H))-P(H) on union real-space support",
        "max absolute difference P(P(r_tilde))-P(r_tilde) on union support",
    )
    metrics = TBSymmetryMetric[
        _tb_symmetry_unavailable_metric(name, threshold, reason, convention; not_run = true) for
        (name, threshold, convention) in zip(TB_SYMMETRY_REQUIRED_METRICS, thresholds, conventions)
    ]
    return TBSymmetryQualification(
        "NOT_RUN",
        reason,
        metrics;
        _tb_symmetry_unavailable_metadata(input_summary)...,
    )
end

# Preserve a final TB while hard-blocking production after an evaluation failure.
function _tb_symmetry_incomplete(
    reason::AbstractString,
    hamiltonian_covariance_threshold;
    input_summary = Dict{String, String}(),
)
    unavailable = _tb_symmetry_unavailable(reason, hamiltonian_covariance_threshold; input_summary)
    metrics = TBSymmetryMetric[
        TBSymmetryMetric(
            metric.name,
            nothing,
            metric.threshold,
            "NOT_APPLICABLE",
            "NOT_APPLICABLE",
            reason,
            metric.convention,
        ) for metric in unavailable.metrics
    ]
    return TBSymmetryQualification(
        "INCOMPLETE",
        reason,
        metrics;
        _tb_symmetry_unavailable_metadata(input_summary)...,
    )
end

# Convert one qualification to the shared JSON/HDF5 logical payload.
function _tb_symmetry_payload(qualification::TBSymmetryQualification)
    metrics = Dict{String, Any}()
    for metric in qualification.metrics
        metrics[metric.name] = Dict(
            "value" => metric.value,
            "threshold" => metric.threshold,
            "status" => metric.status,
            "applicability" => metric.applicability,
            "reason" => metric.reason,
            "convention" => metric.convention,
        )
    end
    return Dict(
        "schema" => TB_SYMMETRY_QUALIFICATION_SCHEMA,
        "schema_version" => qualification.schema_version,
        "overall" => qualification.overall,
        "reason" => qualification.reason,
        "metrics" => metrics,
        "content_authentication" => "NOT_PERFORMED",
        "authoritative_hamiltonian" => qualification.authoritative_hamiltonian,
        "authoritative_hamiltonian_sha256" => qualification.authoritative_hamiltonian_sha256,
        "energy_shift_qualification" => qualification.energy_shift_qualification,
        "maximum_energy_shift_audit_reference_ev" =>
            qualification.maximum_energy_shift_audit_reference_ev,
        "rms_energy_shift_audit_reference_ev" => qualification.rms_energy_shift_audit_reference_ev,
        "target_energy_shift_audit_status" => qualification.target_energy_shift_audit_status,
        "symmetrized_parent_energy_shift_audit_status" =>
            qualification.symmetrized_parent_energy_shift_audit_status,
        "residual_gate_phase" => qualification.residual_gate_phase,
        "raw_preflight_diagnostic_status" => qualification.raw_preflight_diagnostic_status,
        "native_difference_qualification" => qualification.native_difference_qualification,
        "native_difference_audit_status" => qualification.native_difference_audit_status,
        "qualification_scope" => qualification.qualification_scope,
        "target_anchor" => qualification.target_anchor,
        "target_complement_completion" => qualification.target_complement_completion,
        "target_complement_max_element_ev" => qualification.target_complement_max_element_ev,
        "auxiliary_parent_qualification" => qualification.auxiliary_parent_qualification,
        "symmetrized_target_subspace_status" => qualification.symmetrized_target_subspace_status,
        "auxiliary_parent_audit_status" => qualification.auxiliary_parent_audit_status,
        "target_scope_production_eligible" => qualification.target_scope_production_eligible,
        "target_leakage_semantics" => qualification.target_leakage_semantics,
        "target_leakage_formula_definition" => qualification.target_leakage_formula_definition,
        "target_leakage_threshold" => qualification.target_leakage_threshold,
        "scoped_production_eligible" => qualification.scoped_production_eligible,
        "global_production_eligible" => qualification.global_production_eligible,
        "tb_symmetry_tier" => qualification.tb_symmetry_tier,
        "tier2_calibrated_overall" => qualification.tier2_calibrated_overall,
        "tier2_calibrated_reason" => qualification.tier2_calibrated_reason,
        "tier2_frame_pregate_status" => qualification.tier2_frame_pregate_status,
        "tier2_reference_window_definition" => qualification.tier2_reference_window_definition,
        "tier2_reference_band_count_range" => qualification.tier2_reference_band_count_range,
        "upstream_dft_star_floor_ev" => qualification.upstream_dft_star_floor_ev,
        "upstream_paw_commutator_floor_ev" => qualification.upstream_paw_commutator_floor_ev,
        "tier2_kstar_threshold_ev" => qualification.tier2_kstar_threshold_ev,
        "tier2_h_cov_rel_threshold" => qualification.tier2_h_cov_rel_threshold,
    )
end

# Persist the typed payload below an HDF5 root without serializer-dependent hashing.
function write_tb_symmetry_qualification_group(parent, qualification::TBSymmetryQualification)
    group = if haskey(parent, "tb_symmetry_qualification")
        parent["tb_symmetry_qualification"]
    else
        HDF5.create_group(parent, "tb_symmetry_qualification")
    end
    isempty(keys(group)) ||
        throw(ArgumentError("tb_symmetry_qualification group is already populated"))
    attributes = HDF5.attributes(group)
    isempty(keys(attributes)) ||
        throw(ArgumentError("tb_symmetry_qualification attributes are already populated"))
    attributes["schema"] = TB_SYMMETRY_QUALIFICATION_SCHEMA
    attributes["schema_version"] = qualification.schema_version
    attributes["overall"] = qualification.overall
    attributes["reason"] = qualification.reason
    attributes["content_authentication"] = "NOT_PERFORMED"
    attributes["authoritative_hamiltonian"] = qualification.authoritative_hamiltonian
    attributes["authoritative_hamiltonian_sha256"] = qualification.authoritative_hamiltonian_sha256
    attributes["energy_shift_qualification"] = qualification.energy_shift_qualification
    attributes["maximum_energy_shift_audit_reference_ev"] =
        qualification.maximum_energy_shift_audit_reference_ev
    attributes["rms_energy_shift_audit_reference_ev"] =
        qualification.rms_energy_shift_audit_reference_ev
    attributes["target_energy_shift_audit_status"] = qualification.target_energy_shift_audit_status
    attributes["symmetrized_parent_energy_shift_audit_status"] =
        qualification.symmetrized_parent_energy_shift_audit_status
    attributes["residual_gate_phase"] = qualification.residual_gate_phase
    attributes["raw_preflight_diagnostic_status"] = qualification.raw_preflight_diagnostic_status
    attributes["native_difference_qualification"] = qualification.native_difference_qualification
    attributes["native_difference_audit_status"] = qualification.native_difference_audit_status
    attributes["qualification_scope"] = qualification.qualification_scope
    attributes["target_anchor"] = qualification.target_anchor
    attributes["target_complement_completion"] = qualification.target_complement_completion
    attributes["target_complement_max_element_ev"] = qualification.target_complement_max_element_ev
    attributes["auxiliary_parent_qualification"] = qualification.auxiliary_parent_qualification
    attributes["symmetrized_target_subspace_status"] =
        qualification.symmetrized_target_subspace_status
    attributes["auxiliary_parent_audit_status"] = qualification.auxiliary_parent_audit_status
    attributes["target_scope_production_eligible"] = qualification.target_scope_production_eligible
    attributes["target_leakage_semantics"] = qualification.target_leakage_semantics
    attributes["target_leakage_formula_definition"] =
        qualification.target_leakage_formula_definition
    attributes["target_leakage_threshold"] = something(qualification.target_leakage_threshold, NaN)
    attributes["target_leakage_threshold_present"] =
        qualification.target_leakage_threshold !== nothing
    attributes["scoped_production_eligible"] = qualification.scoped_production_eligible
    attributes["global_production_eligible"] = false
    attributes["tb_symmetry_tier"] = qualification.tb_symmetry_tier
    attributes["tier2_calibrated_overall"] = qualification.tier2_calibrated_overall
    attributes["tier2_calibrated_reason"] = qualification.tier2_calibrated_reason
    attributes["tier2_frame_pregate_status"] = qualification.tier2_frame_pregate_status
    attributes["tier2_reference_window_definition"] =
        qualification.tier2_reference_window_definition
    attributes["tier2_reference_band_count_range"] = qualification.tier2_reference_band_count_range
    attributes["upstream_dft_star_floor_ev"] =
        something(qualification.upstream_dft_star_floor_ev, NaN)
    attributes["upstream_dft_star_floor_ev_present"] =
        qualification.upstream_dft_star_floor_ev !== nothing
    attributes["upstream_paw_commutator_floor_ev"] =
        something(qualification.upstream_paw_commutator_floor_ev, NaN)
    attributes["upstream_paw_commutator_floor_ev_present"] =
        qualification.upstream_paw_commutator_floor_ev !== nothing
    attributes["tier2_kstar_threshold_ev"] = something(qualification.tier2_kstar_threshold_ev, NaN)
    attributes["tier2_kstar_threshold_ev_present"] =
        qualification.tier2_kstar_threshold_ev !== nothing
    attributes["tier2_h_cov_rel_threshold"] =
        something(qualification.tier2_h_cov_rel_threshold, NaN)
    attributes["tier2_h_cov_rel_threshold_present"] =
        qualification.tier2_h_cov_rel_threshold !== nothing
    metrics = HDF5.create_group(group, "metrics")
    for metric in qualification.metrics
        item = HDF5.create_group(metrics, metric.name)
        item_attributes = HDF5.attributes(item)
        item_attributes["value"] = something(metric.value, NaN)
        item_attributes["value_present"] = metric.value !== nothing
        item_attributes["threshold"] = something(metric.threshold, NaN)
        item_attributes["threshold_present"] = metric.threshold !== nothing
        item_attributes["status"] = metric.status
        item_attributes["applicability"] = metric.applicability
        item_attributes["reason"] = metric.reason
        item_attributes["convention"] = metric.convention
    end
    return group
end

# Read current typed scientific values; this wire does not authenticate content hashes.
function read_tb_symmetry_qualification_group(
    parent;
    missing_reason = "LEGACY_SCHEMA_FIELD_ABSENT",
    explicit_legacy_migration::Bool = false,
)
    haskey(parent, "tb_symmetry_qualification") || return tb_symmetry_not_run(missing_reason)
    group = parent["tb_symmetry_qualification"]
    attributes = HDF5.attributes(group)
    required = ("schema", "schema_version", "overall", "reason")
    all(name -> haskey(attributes, name), required) || throw(
        ArgumentError(
            "TB_QUALIFICATION_EXPLICIT_MIGRATION_REQUIRED: incomplete or legacy qualification must not be relabeled not checked",
        ),
    )
    String(read(attributes["schema"])) == TB_SYMMETRY_QUALIFICATION_SCHEMA ||
        throw(ArgumentError("unsupported final TB symmetry qualification schema"))
    stored_version = String(read(attributes["schema_version"]))
    version =
        explicit_legacy_migration && stored_version == "1.7" ?
        TB_SYMMETRY_QUALIFICATION_SCHEMA_VERSION : stored_version
    version == TB_SYMMETRY_QUALIFICATION_SCHEMA_VERSION || throw(
        ArgumentError("TB_QUALIFICATION_EXPLICIT_MIGRATION_REQUIRED: legacy qualification schema"),
    )
    haskey(group, "metrics") ||
        throw(ArgumentError("final TB symmetry qualification omits metrics"))
    metrics = TBSymmetryMetric[]
    for name in sort!(String.(collect(keys(group["metrics"]))))
        item_attributes = HDF5.attributes(group["metrics/$(name)"])
        required_item = (
            "value",
            "value_present",
            "threshold",
            "threshold_present",
            "status",
            "applicability",
            "reason",
            "convention",
        )
        all(field -> haskey(item_attributes, field), required_item) ||
            throw(ArgumentError("final TB symmetry metric $(name) is incomplete"))
        value =
            Bool(read(item_attributes["value_present"])) ? Float64(read(item_attributes["value"])) :
            nothing
        threshold =
            Bool(read(item_attributes["threshold_present"])) ?
            Float64(read(item_attributes["threshold"])) : nothing
        push!(
            metrics,
            TBSymmetryMetric(
                name,
                value,
                threshold,
                String(read(item_attributes["status"])),
                String(read(item_attributes["applicability"])),
                String(read(item_attributes["reason"])),
                String(read(item_attributes["convention"])),
            ),
        )
    end
    overall = String(read(attributes["overall"]))
    reason = String(read(attributes["reason"]))
    legacy_record =
        explicit_legacy_migration && stored_version != TB_SYMMETRY_QUALIFICATION_SCHEMA_VERSION
    legacy_record && (reason *= "; LEGACY_RECORDED_RESULT_NOT_REVALIDATED")
    if stored_version == TB_SYMMETRY_QUALIFICATION_SCHEMA_VERSION
        String(required_attribute(group, "content_authentication")) == "NOT_PERFORMED" ||
            throw(ArgumentError("TB_QUALIFICATION_AUTHENTICATION_POLICY_MISMATCH"))
    end
    authority = String(required_attribute(group, "authoritative_hamiltonian"))
    validate_persisted_authority_key(authority)
    authority_sha = String(required_attribute(group, "authoritative_hamiltonian_sha256"))
    scoped = Bool(required_attribute(group, "scoped_production_eligible")) && !legacy_record
    Bool(required_attribute(group, "global_production_eligible")) == false ||
        throw(ArgumentError("TB qualification cannot assert global production eligibility"))
    energy_shift_qualification =
        version == TB_SYMMETRY_QUALIFICATION_SCHEMA_VERSION ?
        String(required_attribute(group, "energy_shift_qualification")) :
        "legacy_energy_shift_hard_gate"
    maximum_energy_shift_audit_reference_ev =
        version == TB_SYMMETRY_QUALIFICATION_SCHEMA_VERSION ?
        String(required_attribute(group, "maximum_energy_shift_audit_reference_ev")) :
        "NOT_APPLICABLE"
    rms_energy_shift_audit_reference_ev =
        version == TB_SYMMETRY_QUALIFICATION_SCHEMA_VERSION ?
        String(required_attribute(group, "rms_energy_shift_audit_reference_ev")) : "NOT_APPLICABLE"
    target_energy_shift_audit_status =
        version == TB_SYMMETRY_QUALIFICATION_SCHEMA_VERSION ?
        String(required_attribute(group, "target_energy_shift_audit_status")) : "NOT_APPLICABLE"
    symmetrized_parent_energy_shift_audit_status =
        version == TB_SYMMETRY_QUALIFICATION_SCHEMA_VERSION ?
        String(required_attribute(group, "symmetrized_parent_energy_shift_audit_status")) :
        "NOT_APPLICABLE"
    residual_gate_phase =
        version == TB_SYMMETRY_QUALIFICATION_SCHEMA_VERSION ?
        String(required_attribute(group, "residual_gate_phase")) : "legacy_pre_symmetrization"
    raw_preflight_diagnostic_status =
        version == TB_SYMMETRY_QUALIFICATION_SCHEMA_VERSION ?
        String(required_attribute(group, "raw_preflight_diagnostic_status")) : "NOT_APPLICABLE"
    native_difference_qualification =
        version == TB_SYMMETRY_QUALIFICATION_SCHEMA_VERSION ?
        String(required_attribute(group, "native_difference_qualification")) : "legacy_hard_gate"
    native_difference_audit_status =
        version == TB_SYMMETRY_QUALIFICATION_SCHEMA_VERSION ?
        String(required_attribute(group, "native_difference_audit_status")) : "NOT_APPLICABLE"
    qualification_scope =
        version == TB_SYMMETRY_QUALIFICATION_SCHEMA_VERSION ?
        String(required_attribute(group, "qualification_scope")) : "full_parent"
    target_anchor =
        version == TB_SYMMETRY_QUALIFICATION_SCHEMA_VERSION ?
        String(required_attribute(group, "target_anchor")) : "NOT_APPLICABLE"
    target_complement_completion =
        version == TB_SYMMETRY_QUALIFICATION_SCHEMA_VERSION ?
        String(required_attribute(group, "target_complement_completion")) : "NOT_APPLICABLE"
    target_complement_max_element_ev =
        version == TB_SYMMETRY_QUALIFICATION_SCHEMA_VERSION ?
        String(required_attribute(group, "target_complement_max_element_ev")) : "NOT_APPLICABLE"
    auxiliary_parent_qualification =
        version == TB_SYMMETRY_QUALIFICATION_SCHEMA_VERSION ?
        String(required_attribute(group, "auxiliary_parent_qualification")) : "legacy_hard_gate"
    symmetrized_target_subspace_status =
        version == TB_SYMMETRY_QUALIFICATION_SCHEMA_VERSION ?
        String(required_attribute(group, "symmetrized_target_subspace_status")) : "NOT_APPLICABLE"
    auxiliary_parent_audit_status =
        version == TB_SYMMETRY_QUALIFICATION_SCHEMA_VERSION ?
        String(required_attribute(group, "auxiliary_parent_audit_status")) : "NOT_APPLICABLE"
    target_scope_production_eligible =
        version == TB_SYMMETRY_QUALIFICATION_SCHEMA_VERSION ?
        Bool(required_attribute(group, "target_scope_production_eligible")) : false
    target_leakage_semantics =
        version == TB_SYMMETRY_QUALIFICATION_SCHEMA_VERSION ?
        String(required_attribute(group, "target_leakage_semantics")) :
        "LEGACY_AMPLITUDE_LEAKAGE_CONTRACT"
    target_leakage_formula_definition =
        if stored_version == TB_SYMMETRY_QUALIFICATION_SCHEMA_VERSION
            String(required_attribute(group, "target_leakage_formula_definition"))
        elseif explicit_legacy_migration &&
               stored_version == "1.7" &&
               qualification_scope == "target_subspace"
            # This version's formula is a known protocol literal, not arbitrary
            # missing mathematical data. Accept only that exact recorded formula;
            # never infer masks/inputs or promote old qualification eligibility.
            String(required_attribute(group, "target_leakage_formula_sha256")) ==
            TB_TARGET_LEAKAGE_WEIGHT_FORMULA_SHA256 || throw(
                ArgumentError(
                    "UNSUPPORTED_LEGACY_TARGET_LEAKAGE_SEMANTICS: archived TB formula differs",
                ),
            )
            TB_TARGET_LEAKAGE_WEIGHT_FORMULA_DEFINITION
        else
            "NOT_RECORDED"
        end
    target_leakage_threshold = if version == TB_SYMMETRY_QUALIFICATION_SCHEMA_VERSION
        Bool(required_attribute(group, "target_leakage_threshold_present")) ?
        Float64(required_attribute(group, "target_leakage_threshold")) : nothing
    else
        nothing
    end
    # Optional companion Tier-2 attributes remain backward compatible with archived schema-2.0 fixtures.
    _optional_string_attr(name, fallback) =
        haskey(attributes, name) ? String(read(attributes[name])) : fallback
    _optional_float_attr(name) =
        haskey(attributes, name * "_present") &&
        haskey(attributes, name) &&
        Bool(read(attributes[name * "_present"])) ? Float64(read(attributes[name])) : nothing
    tb_symmetry_tier = _optional_string_attr("tb_symmetry_tier", nothing)
    tier2_calibrated_overall = _optional_string_attr("tier2_calibrated_overall", nothing)
    tier2_calibrated_reason = _optional_string_attr("tier2_calibrated_reason", nothing)
    tier2_frame_pregate_status =
        _optional_string_attr("tier2_frame_pregate_status", "NOT_APPLICABLE")
    tier2_reference_window_definition =
        _optional_string_attr("tier2_reference_window_definition", "NOT_APPLICABLE")
    tier2_reference_band_count_range =
        _optional_string_attr("tier2_reference_band_count_range", "NOT_APPLICABLE")
    upstream_dft_star_floor_ev = _optional_float_attr("upstream_dft_star_floor_ev")
    upstream_paw_commutator_floor_ev = _optional_float_attr("upstream_paw_commutator_floor_ev")
    tier2_kstar_threshold_ev = _optional_float_attr("tier2_kstar_threshold_ev")
    tier2_h_cov_rel_threshold = _optional_float_attr("tier2_h_cov_rel_threshold")
    return TBSymmetryQualification(
        overall,
        reason,
        metrics;
        schema_version = version,
        authoritative_hamiltonian = authority,
        authoritative_hamiltonian_sha256 = authority_sha,
        energy_shift_qualification,
        maximum_energy_shift_audit_reference_ev,
        rms_energy_shift_audit_reference_ev,
        target_energy_shift_audit_status,
        symmetrized_parent_energy_shift_audit_status,
        residual_gate_phase,
        raw_preflight_diagnostic_status,
        native_difference_qualification,
        native_difference_audit_status,
        qualification_scope,
        target_anchor,
        target_complement_completion,
        target_complement_max_element_ev,
        auxiliary_parent_qualification,
        symmetrized_target_subspace_status,
        auxiliary_parent_audit_status,
        target_scope_production_eligible = target_scope_production_eligible && !legacy_record,
        target_leakage_semantics,
        target_leakage_formula_definition,
        target_leakage_threshold,
        scoped_production_eligible = scoped,
        global_production_eligible = false,
        tb_symmetry_tier,
        tier2_calibrated_overall,
        tier2_calibrated_reason,
        tier2_frame_pregate_status,
        tier2_reference_window_definition,
        tier2_reference_band_count_range,
        upstream_dft_star_floor_ev,
        upstream_paw_commutator_floor_ev,
        tier2_kstar_threshold_ev,
        tier2_h_cov_rel_threshold,
    )
end

# Atomically publish the canonical JSON sidecar.
function _write_tb_symmetry_json(filename, qualification::TBSymmetryQualification)
    path = abspath(filename)
    mkpath(dirname(path))
    temporary, io = mktemp(dirname(path); cleanup = false)
    completed = false
    try
        JSON3.write(io, _tb_symmetry_payload(qualification))
        write(io, '\n')
        close(io)
        mv(temporary, path; force = true)
        completed = true
    finally
        isopen(io) && close(io)
        !completed && isfile(temporary) && rm(temporary; force = true)
    end
    return path
end

# Divide serialized Wannier TB values by real-space degeneracy exactly once.
function _normalized_tb_operator(operator, degeneracies)
    values = copy(operator.data)
    length(degeneracies) == size(values, ndims(values)) ||
        throw(DimensionMismatch("TB degeneracy count disagrees with operator support"))
    for r_index in eachindex(degeneracies)
        selectdim(values, ndims(values), r_index) ./= degeneracies[r_index]
    end
    return Core.RealSpaceOperator(operator.spec, operator.r_vectors, values)
end

# Remove the affine WCC term from normalized Convention-II position data.
function _centerless_tb_position(position)
    home = findall(
        index -> all(iszero, @view(position.r_vectors[:, index])),
        axes(position.r_vectors, 2),
    )
    length(home) == 1 ||
        throw(ArgumentError("position operator must contain exactly one R=0 block"))
    home_index = only(home)
    values = copy(position.data)
    centers = zeros(Float64, size(values, 1), 3)
    for orbital in axes(values, 1), direction in 1:3
        center = values[orbital, orbital, direction, home_index]
        abs(imag(center)) <= 1.0e-10 ||
            throw(ArgumentError("Wannier center has a non-negligible imaginary part"))
        centers[orbital, direction] = real(center)
        values[orbital, orbital, direction, home_index] -= center
    end
    return Core.RealSpaceOperator(position.spec, position.r_vectors, values), centers
end

# Return the residual and explicit count of missing -R partners.
function _qualification_hermiticity_error(operator)
    indices =
        Dict(Tuple(operator.r_vectors[:, index]) => index for index in axes(operator.r_vectors, 2))
    maximum_error = 0.0
    missing_partners = 0
    for index in axes(operator.r_vectors, 2)
        partner = get(indices, Tuple(-operator.r_vectors[:, index]), 0)
        if partner == 0
            missing_partners += 1
            continue
        end
        if operator.spec.cartesian_rank == 0
            maximum_error = max(
                maximum_error,
                maximum(
                    abs,
                    @view(operator.data[:, :, index]) - @view(operator.data[:, :, partner])';
                    init = 0.0,
                ),
            )
        else
            for direction in 1:3
                maximum_error = max(
                    maximum_error,
                    maximum(
                        abs,
                        @view(operator.data[:, :, direction, index]) -
                        @view(operator.data[:, :, direction, partner])';
                        init = 0.0,
                    ),
                )
            end
        end
    end
    return maximum_error, missing_partners
end

# Fail Hermiticity on either numerical mismatch or incomplete R/-R support.
function _qualification_hermiticity_metric(name, operator, threshold, convention)
    value, missing_partners = _qualification_hermiticity_error(operator)
    missing_partners == 0 && return _tb_symmetry_metric(name, value, threshold, convention)
    return TBSymmetryMetric(
        name,
        value,
        threshold,
        "FAIL",
        "APPLICABLE",
        "MISSING_R_MINUS_R_PARTNERS:$(missing_partners)",
        convention,
    )
end

# Compare two operators on the exact union of their real-space support.
function _qualification_operator_difference(left, right)
    left_indices =
        Dict(Tuple(left.r_vectors[:, index]) => index for index in axes(left.r_vectors, 2))
    right_indices =
        Dict(Tuple(right.r_vectors[:, index]) => index for index in axes(right.r_vectors, 2))
    zero_block = zeros(ComplexF64, Base.front(size(left.data)))
    maximum_difference = 0.0
    for vector in union(keys(left_indices), keys(right_indices))
        left_index = get(left_indices, vector, 0)
        right_index = get(right_indices, vector, 0)
        left_block =
            left_index == 0 ? zero_block : selectdim(left.data, ndims(left.data), left_index)
        right_block =
            right_index == 0 ? zero_block : selectdim(right.data, ndims(right.data), right_index)
        maximum_difference =
            max(maximum_difference, maximum(abs, left_block .- right_block; init = 0.0))
    end
    return maximum_difference
end

# Measure idempotence of the established group projector, not input covariance.
function _qualification_projection_idempotence(operator, plan_or_context)
    projected =
        SymmetryFoundation.symmetrize_real_space_operator(operator, plan_or_context).operator
    repeated =
        SymmetryFoundation.symmetrize_real_space_operator(projected, plan_or_context).operator
    return _qualification_operator_difference(projected, repeated)
end

# Require an operation beyond the identity-only qualification placeholder.
function _nontrivial_wannier_symmetry_plan(plan)
    identity_rotation = Matrix{Int}(I, 3, 3)
    identity_representation = Matrix{ComplexF64}(
        I,
        size(plan.representation_matrices, 1),
        size(plan.representation_matrices, 2),
    )
    for operation_index in plan.operation_indices
        operation = plan.operations[operation_index]
        operation.antiunitary && return true
        operation.rotation_fractional != identity_rotation && return true
        maximum(abs, operation.translation_fractional; init = 0.0) > plan.tolerance && return true
        maximum(
            abs,
            @view(plan.representation_matrices[:, :, operation_index]) - identity_representation;
            init = 0.0,
        ) > plan.tolerance && return true
        maximum(abs, @view(plan.wannier_shifts[:, :, operation_index]); init = 0) > 0 && return true
    end
    return false
end

# Evaluate minimum-image WCC mapping for every supported representation entry.
function _qualification_wcc_residual(centers, lattice, plan)
    fractional = centers * inv(lattice)
    residual = 0.0
    support_count = 0
    for operation_index in plan.operation_indices
        operation = plan.operations[operation_index]
        representation = @view plan.representation_matrices[:, :, operation_index]
        for source in axes(representation, 2), target in axes(representation, 1)
            abs(representation[target, source]) > plan.tolerance || continue
            mapped =
                operation.rotation_fractional * vec(fractional[source, :]) .+
                operation.translation_fractional
            delta = mapped .- vec(fractional[target, :])
            delta .-= round.(delta)
            residual = max(residual, norm(transpose(delta) * lattice))
            support_count += 1
        end
    end
    support_count > 0 || throw(ArgumentError("symmetry plan has no supported WCC mapping"))
    return residual
end

# Interpolate final-TB eigenvalues with exact R-summation order and return both k-star residual and spectra.
function _qualification_kstar_spectra_and_residual(hamiltonian, degeneracies, representation)
    nk = size(representation.kpoints_fractional, 1)
    nw = size(hamiltonian.data, 1)
    nk > 0 && nw > 0 ||
        throw(ArgumentError("k-star comparison requires nonempty physical bands and k points"))
    size(representation.kpoint_map, 1) == length(representation.operations) > 0 ||
        throw(ArgumentError("k-star comparison requires a complete nonempty operation action"))
    size(representation.kpoint_map, 2) == nk ||
        throw(DimensionMismatch("representation k-point map is incomplete"))
    nr = size(hamiltonian.r_vectors, 2)
    spectra = Matrix{Float64}(undef, nw, nk)
    h_data = hamiltonian.data
    kpts = representation.kpoints_fractional
    rvecs = hamiltonian.r_vectors
    hk_buf = Matrix{ComplexF64}(undef, nw, nw)
    herm_buf = Matrix{ComplexF64}(undef, nw, nw)
    @inbounds for kpoint in 1:nk
        fill!(hk_buf, zero(ComplexF64))
        kx = kpts[kpoint, 1]
        ky = kpts[kpoint, 2]
        kz = kpts[kpoint, 3]
        for r_index in 1:nr
            phase = cis(
                2.0pi * (kx * rvecs[1, r_index] + ky * rvecs[2, r_index] + kz * rvecs[3, r_index]),
            )
            for col in 1:nw, row in 1:nw
                hk_buf[row, col] += phase * h_data[row, col, r_index]
            end
        end
        for col in 1:nw, row in 1:nw
            herm_buf[row, col] = 0.5 * (hk_buf[row, col] + conj(hk_buf[col, row]))
        end
        spectra[:, kpoint] .= eigvals!(Hermitian(herm_buf))
    end
    residual = 0.0
    @inbounds for operation in axes(representation.kpoint_map, 1), kpoint in 1:nk
        mapped = representation.kpoint_map[operation, kpoint]
        1 <= mapped <= nk || throw(ArgumentError("representation k-point map is out of range"))
        for b in 1:nw
            diff = abs(spectra[b, kpoint] - spectra[b, mapped])
            isnan(diff) && return NaN, spectra
            diff > residual && (residual = diff)
        end
    end
    return residual, spectra
end

# Return only the scalar k-star spectral residual for callers that do not need the spectrum matrix.
function _qualification_kstar_residual(hamiltonian, degeneracies, representation)
    return first(
        _qualification_kstar_spectra_and_residual(hamiltonian, degeneracies, representation),
    )
end

# Compute deterministic pure-input DFT star and spectral-norm PAW commutator floors without solver frames.
function _qualification_upstream_noise_floors(
    representation::Union{Nothing, BandRepresentation},
    tb_spectra::Union{Nothing, AbstractMatrix{Float64}};
    reference_energy_window_ev::Union{Nothing, Tuple{Real, Real}} = nothing,
)
    unavailable(reason, window_def = "NOT_AVAILABLE", band_range = "NOT_AVAILABLE") = (
        available = false,
        reason = reason,
        dft_star_floor_ev = nothing,
        paw_commutator_floor_ev = nothing,
        window_definition = window_def,
        band_count_range = band_range,
    )
    if reference_energy_window_ev !== nothing
        lo_arg = Float64(reference_energy_window_ev[1])
        hi_arg = Float64(reference_energy_window_ev[2])
        !isnan(lo_arg) && !isnan(hi_arg) && lo_arg <= hi_arg ||
            throw(ArgumentError("reference_energy_window_ev must satisfy lo <= hi without NaN"))
    end
    representation === nothing && return unavailable("UPSTREAM_REPRESENTATION_UNAVAILABLE")
    energies = representation.energies_ev
    sewing = representation.sewing_matrices
    kmap = representation.kpoint_map
    isempty(energies) && return unavailable("UPSTREAM_ENERGIES_UNAVAILABLE")
    isempty(sewing) && return unavailable("UPSTREAM_SEWING_UNAVAILABLE")
    nb, nk = size(energies)
    nops = size(kmap, 1)
    (nops > 0 && size(kmap, 2) == nk && size(sewing) == (nb, nb, nops, nk)) ||
        return unavailable("UPSTREAM_REPRESENTATION_DIMENSIONS_MISMATCH")

    # Average energies once per magnetic star orbit so W_ref(gk) == W_ref(k) bit-for-bit.
    orbit_id = zeros(Int, nk)
    e_bar = Matrix{Float64}(undef, nb, nk)
    for k in 1:nk
        orbit_id[k] != 0 && continue
        members = Int[]
        stack = Int[k]
        seen = Set{Int}([k])
        while !isempty(stack)
            cur = pop!(stack)
            push!(members, cur)
            for op in 1:nops
                mapped = kmap[op, cur]
                1 <= mapped <= nk || return unavailable("UPSTREAM_KPOINT_MAP_OUT_OF_RANGE")
                if !(mapped in seen)
                    push!(seen, mapped)
                    push!(stack, mapped)
                end
            end
        end
        sort!(members)
        oid = k
        for m in members
            orbit_id[m] = oid
        end
        inv_len = 1.0 / length(members)
        @inbounds for b in 1:nb
            acc = 0.0
            for m in members
                e_val = energies[b, m]
                isfinite(e_val) || return unavailable("UPSTREAM_ENERGIES_NONFINITE")
                acc += e_val
            end
            avg = acc * inv_len
            for m in members
                e_bar[b, m] = avg
            end
        end
    end

    lo, hi, window_def = if reference_energy_window_ev !== nothing
        lo_ev = Float64(reference_energy_window_ev[1])
        hi_ev = Float64(reference_energy_window_ev[2])
        lo_ev, hi_ev, "explicit_window_ev:[$(lo_ev),$(hi_ev)]"
    else
        (tb_spectra === nothing || isempty(tb_spectra) || !all(isfinite, tb_spectra)) &&
            return unavailable("TB_SPECTRUM_ENVELOPE_UNAVAILABLE")
        e_min = minimum(tb_spectra)
        e_max = maximum(tb_spectra)
        # Small symmetric pad captures boundary bands with sub-meV star noise while preserving star closure.
        e_min - 1.0e-4,
        e_max + 1.0e-4,
        @sprintf("tb_eigenvalue_envelope_ev:[%.6f,%.6f]", e_min, e_max)
    end

    ref_bands = Vector{Vector{Int}}(undef, nk)
    min_count = nb + 1
    max_count = 0
    for k in 1:nk
        selected = Int[]
        @inbounds for b in 1:nb
            if lo <= e_bar[b, k] <= hi
                push!(selected, b)
            end
        end
        ref_bands[k] = selected
        len = length(selected)
        len < min_count && (min_count = len)
        len > max_count && (max_count = len)
    end
    band_range = "$(min_count)..$(max_count)/$(nb)"
    max_count > 0 || return unavailable("EMPTY_REFERENCE_WINDOW", window_def, band_range)

    dft_star_floor = 0.0
    @inbounds for op in 1:nops, k in 1:nk
        mapped = kmap[op, k]
        bands = ref_bands[k]
        for b in bands
            diff = abs(energies[b, mapped] - energies[b, k])
            isfinite(diff) ||
                return unavailable("UPSTREAM_ENERGIES_NONFINITE", window_def, band_range)
            diff > dft_star_floor && (dft_star_floor = diff)
        end
    end

    paw_comm_floor = 0.0
    c_buf = Matrix{ComplexF64}(undef, max_count, max_count)
    @inbounds for k in 1:nk
        bands = ref_bands[k]
        m = length(bands)
        m == 0 && continue
        if m == 1
            b1 = bands[1]
            for op in 1:nops
                isfinite(sewing[b1, b1, op, k]) ||
                    return unavailable("UPSTREAM_SEWING_NONFINITE", window_def, band_range)
            end
            continue
        end
        for op in 1:nops
            frob2 = 0.0
            for col in 1:m
                nb_col = bands[col]
                e_col = e_bar[nb_col, k]
                for row in 1:m
                    nb_row = bands[row]
                    b_val = sewing[nb_row, nb_col, op, k]
                    isfinite(b_val) ||
                        return unavailable("UPSTREAM_SEWING_NONFINITE", window_def, band_range)
                    c_val = (e_bar[nb_row, k] - e_col) * b_val
                    c_buf[row, col] = c_val
                    frob2 += abs2(c_val)
                end
            end
            isfinite(frob2) ||
                return unavailable("UPSTREAM_SEWING_NONFINITE", window_def, band_range)
            # Exact upper-bound pruning: ||C||_2 = sigma_max(C) <= ||C||_F always holds.
            if sqrt(frob2) > paw_comm_floor
                spec_norm = first(svdvals(@view(c_buf[1:m, 1:m])))
                isfinite(spec_norm) ||
                    return unavailable("UPSTREAM_SEWING_NONFINITE", window_def, band_range)
                spec_norm > paw_comm_floor && (paw_comm_floor = spec_norm)
            end
        end
    end

    return (
        available = true,
        reason = "OK",
        dft_star_floor_ev = dft_star_floor,
        paw_commutator_floor_ev = paw_comm_floor,
        window_definition = window_def,
        band_count_range = band_range,
    )
end

# Evaluate Tier-2 upstream-noise-calibrated companion audit without ever altering Tier-1 outcomes.
function _evaluate_tier2_tb_symmetry(
    overall::String,
    reason::String,
    metrics::Vector{TBSymmetryMetric},
    h_scale_ev::Union{Nothing, Float64},
    upstream;
    frame_isometry_residual::Union{Nothing, Real} = nothing,
    frame_frozen_residual::Union{Nothing, Real} = nothing,
    frame_covariance_residual::Union{Nothing, Real} = nothing,
    frame_covariance_tolerance::Union{Nothing, Real} = nothing,
)
    if frame_covariance_tolerance !== nothing
        tol = Float64(frame_covariance_tolerance)
        isfinite(tol) && tol >= 0.0 ||
            throw(ArgumentError("frame_covariance_tolerance must be finite and nonnegative"))
    end
    frame_pregate =
        if frame_isometry_residual === nothing &&
           frame_frozen_residual === nothing &&
           frame_covariance_residual === nothing
            "NOT_PROVIDED_POSTHOC"
        elseif frame_isometry_residual === nothing ||
               frame_frozen_residual === nothing ||
               frame_covariance_residual === nothing
            "INCOMPLETE"
        else
            iso = Float64(frame_isometry_residual)
            frz = Float64(frame_frozen_residual)
            cov = Float64(frame_covariance_residual)
            cov_limit =
                frame_covariance_tolerance === nothing ? TB_TIER2_FRAME_COVARIANCE_CAP :
                min(TB_TIER2_FRAME_COVARIANCE_CAP, Float64(frame_covariance_tolerance))
            ok =
                isfinite(iso) &&
                0.0 <= iso <= TB_TIER2_FRAME_ISOMETRY_LIMIT &&
                isfinite(frz) &&
                0.0 <= frz <= TB_TIER2_FRAME_FROZEN_LIMIT &&
                isfinite(cov) &&
                0.0 <= cov <= cov_limit
            ok ? "PASS" : "FAIL"
        end

    by_name = Dict(metric.name => metric for metric in metrics)
    h_metric = get(by_name, "hamiltonian_covariance_relative_max", nothing)
    k_metric = get(by_name, "kstar_spectral_residual_ev", nothing)

    tau_kstar = nothing
    tau_h_cov = nothing
    if upstream.available
        if k_metric !== nothing && k_metric.threshold !== nothing
            raw_kstar =
                TB_TIER2_DFT_STAR_MULTIPLIER * upstream.dft_star_floor_ev +
                TB_TIER2_PAW_COMMUTATOR_KSTAR_WEIGHT * upstream.paw_commutator_floor_ev
            tau_kstar = min(TB_TIER2_KSTAR_CAP_EV, max(Float64(k_metric.threshold), raw_kstar))
        end
        if h_metric !== nothing &&
           h_metric.threshold !== nothing &&
           h_scale_ev !== nothing &&
           isfinite(h_scale_ev) &&
           h_scale_ev > 0.0
            raw_h_cov =
                TB_TIER2_HAMILTONIAN_COVARIANCE_MULTIPLIER *
                (upstream.dft_star_floor_ev + upstream.paw_commutator_floor_ev) / h_scale_ev
            tau_h_cov = min(
                TB_TIER2_HAMILTONIAN_COVARIANCE_CAP,
                max(Float64(h_metric.threshold), raw_h_cov),
            )
        end
    end

    if overall == "PASS"
        return (
            tb_symmetry_tier = "tier1_strict",
            tier2_calibrated_overall = "PASS",
            tier2_calibrated_reason = "TIER1_STRICT_PASS",
            tier2_frame_pregate_status = frame_pregate,
            tier2_reference_window_definition = upstream.window_definition,
            tier2_reference_band_count_range = upstream.band_count_range,
            upstream_dft_star_floor_ev = upstream.dft_star_floor_ev,
            upstream_paw_commutator_floor_ev = upstream.paw_commutator_floor_ev,
            tier2_kstar_threshold_ev = tau_kstar,
            tier2_h_cov_rel_threshold = tau_h_cov,
        )
    elseif overall in ("INCOMPLETE", "NOT_RUN")
        return (
            tb_symmetry_tier = lowercase(overall),
            tier2_calibrated_overall = overall,
            tier2_calibrated_reason = reason,
            tier2_frame_pregate_status = frame_pregate,
            tier2_reference_window_definition = upstream.window_definition,
            tier2_reference_band_count_range = upstream.band_count_range,
            upstream_dft_star_floor_ev = upstream.dft_star_floor_ev,
            upstream_paw_commutator_floor_ev = upstream.paw_commutator_floor_ev,
            tier2_kstar_threshold_ev = tau_kstar,
            tier2_h_cov_rel_threshold = tau_h_cov,
        )
    end

    # Safeguard 1: the remaining 6 metrics permanently obey strict Tier-1 limits.
    strict_failed = String[]
    for name in TB_SYMMETRY_REQUIRED_METRICS
        name in TB_TIER2_CALIBRATABLE_METRICS && continue
        m = get(by_name, name, nothing)
        if m === nothing ||
           m.status != "PASS" ||
           m.applicability != "APPLICABLE" ||
           m.value === nothing ||
           m.threshold === nothing ||
           !isfinite(m.value) ||
           m.value < 0.0 ||
           m.value > m.threshold
            push!(strict_failed, name)
        end
    end
    if !isempty(strict_failed)
        sort!(strict_failed)
        return (
            tb_symmetry_tier = "fail",
            tier2_calibrated_overall = "FAIL",
            tier2_calibrated_reason = "STRICT_TIER1_METRICS_FAILED:" * join(strict_failed, ","),
            tier2_frame_pregate_status = frame_pregate,
            tier2_reference_window_definition = upstream.window_definition,
            tier2_reference_band_count_range = upstream.band_count_range,
            upstream_dft_star_floor_ev = upstream.dft_star_floor_ev,
            upstream_paw_commutator_floor_ev = upstream.paw_commutator_floor_ev,
            tier2_kstar_threshold_ev = tau_kstar,
            tier2_h_cov_rel_threshold = tau_h_cov,
        )
    end

    # Safeguard 3: forbid Tier-2 activation without verified pure-input representation floors.
    if !upstream.available || tau_kstar === nothing || tau_h_cov === nothing
        return (
            tb_symmetry_tier = "fail",
            tier2_calibrated_overall = "FAIL",
            tier2_calibrated_reason = upstream.available ? "TIER2_THRESHOLDS_UNAVAILABLE" :
                                      upstream.reason,
            tier2_frame_pregate_status = frame_pregate,
            tier2_reference_window_definition = upstream.window_definition,
            tier2_reference_band_count_range = upstream.band_count_range,
            upstream_dft_star_floor_ev = upstream.dft_star_floor_ev,
            upstream_paw_commutator_floor_ev = upstream.paw_commutator_floor_ev,
            tier2_kstar_threshold_ev = tau_kstar,
            tier2_h_cov_rel_threshold = tau_h_cov,
        )
    end

    # Safeguard 2: SAWF frame hard-constraint pre-gate must pass whenever provided.
    if frame_pregate == "FAIL" || frame_pregate == "INCOMPLETE"
        return (
            tb_symmetry_tier = "fail",
            tier2_calibrated_overall = "FAIL",
            tier2_calibrated_reason = frame_pregate == "FAIL" ? "FRAME_PREGATE_FAILED" :
                                      "FRAME_PREGATE_INCOMPLETE",
            tier2_frame_pregate_status = frame_pregate,
            tier2_reference_window_definition = upstream.window_definition,
            tier2_reference_band_count_range = upstream.band_count_range,
            upstream_dft_star_floor_ev = upstream.dft_star_floor_ev,
            upstream_paw_commutator_floor_ev = upstream.paw_commutator_floor_ev,
            tier2_kstar_threshold_ev = tau_kstar,
            tier2_h_cov_rel_threshold = tau_h_cov,
        )
    end

    # Check the 2 calibratable metrics against capped pure-input Tier-2 thresholds.
    failed_t2 = String[]
    if h_metric === nothing ||
       h_metric.applicability != "APPLICABLE" ||
       h_metric.value === nothing ||
       !isfinite(h_metric.value) ||
       h_metric.value < 0.0 ||
       h_metric.value > tau_h_cov
        push!(failed_t2, "hamiltonian_covariance_relative_max")
    end
    if k_metric === nothing ||
       k_metric.applicability != "APPLICABLE" ||
       k_metric.value === nothing ||
       !isfinite(k_metric.value) ||
       k_metric.value < 0.0 ||
       k_metric.value > tau_kstar
        push!(failed_t2, "kstar_spectral_residual_ev")
    end
    if !isempty(failed_t2)
        sort!(failed_t2)
        return (
            tb_symmetry_tier = "fail",
            tier2_calibrated_overall = "FAIL",
            tier2_calibrated_reason = "EXCEEDS_TIER2_CALIBRATED_BOUNDS:" * join(failed_t2, ","),
            tier2_frame_pregate_status = frame_pregate,
            tier2_reference_window_definition = upstream.window_definition,
            tier2_reference_band_count_range = upstream.band_count_range,
            upstream_dft_star_floor_ev = upstream.dft_star_floor_ev,
            upstream_paw_commutator_floor_ev = upstream.paw_commutator_floor_ev,
            tier2_kstar_threshold_ev = tau_kstar,
            tier2_h_cov_rel_threshold = tau_h_cov,
        )
    end

    if frame_pregate == "PASS"
        return (
            tb_symmetry_tier = "tier2_upstream_calibrated",
            tier2_calibrated_overall = "PASS",
            tier2_calibrated_reason = "WITHIN_UPSTREAM_CALIBRATED_BOUNDS",
            tier2_frame_pregate_status = frame_pregate,
            tier2_reference_window_definition = upstream.window_definition,
            tier2_reference_band_count_range = upstream.band_count_range,
            upstream_dft_star_floor_ev = upstream.dft_star_floor_ev,
            upstream_paw_commutator_floor_ev = upstream.paw_commutator_floor_ev,
            tier2_kstar_threshold_ev = tau_kstar,
            tier2_h_cov_rel_threshold = tau_h_cov,
        )
    end
    return (
        tb_symmetry_tier = "tier2_posthoc_frame_unverified",
        tier2_calibrated_overall = "PASS_FRAME_PREGATE_NOT_PROVIDED",
        tier2_calibrated_reason = "WITHIN_UPSTREAM_CALIBRATED_BOUNDS_FRAME_PREGATE_NOT_PROVIDED",
        tier2_frame_pregate_status = frame_pregate,
        tier2_reference_window_definition = upstream.window_definition,
        tier2_reference_band_count_range = upstream.band_count_range,
        upstream_dft_star_floor_ev = upstream.dft_star_floor_ev,
        upstream_paw_commutator_floor_ev = upstream.paw_commutator_floor_ev,
        tier2_kstar_threshold_ev = tau_kstar,
        tier2_h_cov_rel_threshold = tau_h_cov,
    )
end

# Derive the fixed overall status without allowing partial passes to mask failures.
function _final_tb_symmetry_overall(metrics)
    names = [metric.name for metric in metrics]
    length(unique(names)) == length(names) ||
        throw(ArgumentError("final TB symmetry metric names must be unique"))
    unknown = setdiff(names, TB_SYMMETRY_REQUIRED_METRICS)
    isempty(unknown) ||
        throw(ArgumentError("unknown final TB symmetry metrics: " * join(sort!(unknown), ",")))
    # A numerical failure (including missing R/-R support) cannot be hidden by
    # absent measurements or a contradictory PASS label.
    failed = sort!([
        metric.name for metric in metrics if metric.status == "FAIL" || (
            metric.value !== nothing &&
            metric.threshold !== nothing &&
            metric.value > metric.threshold
        )
    ])
    isempty(failed) || return "FAIL", "FAILED_METRICS:" * join(failed, ",")
    missing = sort!(collect(setdiff(TB_SYMMETRY_REQUIRED_METRICS, names)))
    incomplete = [
        metric.name for metric in metrics if metric.status != "PASS" ||
        metric.applicability != "APPLICABLE" ||
        metric.value === nothing ||
        metric.threshold === nothing ||
        metric.value < 0.0
    ]
    append!(incomplete, missing)
    isempty(incomplete) ||
        return "INCOMPLETE", "MISSING_REQUIRED_METRICS:" * join(sort!(unique(incomplete)), ",")
    return "PASS", "ALL_REQUIRED_FINAL_TB_SYMMETRY_METRICS_PASS"
end

"""Resolve materialized-data, authority-policy and gauge definitions without hashing."""
function _tb_authority_identity(manifest)
    if manifest.schema_version==IO.OPERATOR_BUNDLE_SCHEMA_VERSION
        definitions=get(
            manifest.operator_qualification,
            "mathematical_definitions",
            Dict{String, Any}(),
        )
        data_digest=manifest.authoritative_hamiltonian_sha256
        policy=String(get(definitions, "authoritative_hamiltonian_policy_definition", ""))
        isempty(policy) && throw(ArgumentError("Hamiltonian authority policy definition is absent"))
        gauge=get(definitions, "hamiltonian.gauge_definition", nothing)
        return (; data_digest, contract_digest = policy, gauge_digest = gauge)
    end
    data_digest = manifest.authoritative_hamiltonian_sha256
    qualification = manifest.operator_qualification
    qualification isa AbstractDict ||
        return (; data_digest, contract_digest = data_digest, gauge_digest = nothing)
    operators = get(qualification, "operators", nothing)
    operators isa AbstractDict ||
        return (; data_digest, contract_digest = data_digest, gauge_digest = nothing)
    record = get(operators, "hamiltonian", nothing)
    record isa AbstractDict ||
        return (; data_digest, contract_digest = data_digest, gauge_digest = nothing)
    String(get(record, "source_status", get(record, "qualification", "NOT_RECORDED"))) ==
    "NOT_RECORDED" && return (; data_digest, contract_digest = data_digest, gauge_digest = nothing)

    String(get(record, "authoritative_hamiltonian", "NOT_RECORDED")) ==
    manifest.authoritative_hamiltonian || throw(
        ArgumentError(
            "HAMILTONIAN_REFERENCE_MISMATCH: TB root and Hamiltonian qualification authorities differ",
        ),
    )
    String(get(record, "authoritative_hamiltonian_definition", "NOT_RECORDED")) == data_digest ||
        throw(
            ArgumentError(
                "HAMILTONIAN_REFERENCE_MISMATCH: TB root and Hamiltonian qualification data definitions differ",
            ),
        )
    get(record, "content_authentication", "") == "NOT_PERFORMED" || throw(
        ArgumentError(
            "LEGACY_COMPLETE_EVIDENCE_REQUIRED: authority qualification requires actual definitions",
        ),
    )
    contract_digest = String(get(record, "authoritative_hamiltonian_policy_definition", ""))
    isempty(contract_digest) && throw(
        ArgumentError(
            "HAMILTONIAN_REFERENCE_MISMATCH: actual authority policy definition is missing",
        ),
    )
    raw_gauge_definition = String(get(record, "gauge_definition", "NOT_APPLICABLE"))
    gauge_digest = raw_gauge_definition == "NOT_APPLICABLE" ? nothing : raw_gauge_definition
    return (; data_digest, contract_digest, gauge_digest)
end

"""Qualify an external Packed-HDF5 file, including reading its numerical operators."""
qualify_exported_wannierization_tb(
    packed_hdf5::AbstractString,
    representation::Union{Nothing, BandRepresentation},
    plan::Union{Nothing, WannierSymmetryPlan};
    kwargs...,
) = _qualify_exported_wannierization_tb(packed_hdf5, nothing, representation, plan; kwargs...)

# Normal export transfers its local, already written operators. No numerical payload
# is read from disk. The synchronous qualification only reads these arrays; its
# normalization/projector helpers create their own copies. Nothing is cached.
qualify_exported_wannierization_tb(
    packed_hdf5::AbstractString,
    operators::AbstractDict,
    representation::Union{Nothing, BandRepresentation},
    plan::Union{Nothing, WannierSymmetryPlan};
    kwargs...,
) = _qualify_exported_wannierization_tb(packed_hdf5, operators, representation, plan; kwargs...)

# Re-read exported operators and evaluate the supplied symmetry, Hermiticity and Wannier-center residual gates.
function _qualify_exported_wannierization_tb(
    packed_hdf5::AbstractString,
    exported_operators::Union{Nothing, AbstractDict},
    representation::Union{Nothing, BandRepresentation},
    plan::Union{Nothing, WannierSymmetryPlan};
    hamiltonian_covariance_threshold::Union{Nothing, Real},
    position_covariance_threshold::Real = TB_POSITION_COVARIANCE_THRESHOLD,
    wcc_threshold_angstrom::Real = TB_WCC_ORBIT_THRESHOLD_ANGSTROM,
    hamiltonian_hermiticity_threshold_ev::Real = TB_HAMILTONIAN_HERMITICITY_THRESHOLD_EV,
    position_hermiticity_threshold_angstrom::Real = TB_POSITION_HERMITICITY_THRESHOLD_ANGSTROM,
    kstar_threshold_ev::Real = TB_KSTAR_THRESHOLD_EV,
    hamiltonian_idempotence_threshold_ev::Real = TB_HAMILTONIAN_IDEMPOTENCE_THRESHOLD_EV,
    position_idempotence_threshold_angstrom::Real = TB_POSITION_IDEMPOTENCE_THRESHOLD_ANGSTROM,
    json_file::Union{Nothing, AbstractString} = nothing,
    persist_hdf5::Bool = false,
    reference_energy_window_ev::Union{Nothing, Tuple{Real, Real}} = nothing,
    frame_isometry_residual::Union{Nothing, Real} = nothing,
    frame_frozen_residual::Union{Nothing, Real} = nothing,
    frame_covariance_residual::Union{Nothing, Real} = nothing,
    frame_covariance_tolerance::Union{Nothing, Real} = nothing,
)
    persist_hdf5 && throw(
        ArgumentError("model HDF5 stores mathematics only; record checks in model.out/model.json"),
    )
    json_file===nothing || throw(
        ArgumentError("standalone validation sidecars are removed; use the model report writer"),
    )
    thresholds = Float64[
        value for value in (
            position_covariance_threshold,
            wcc_threshold_angstrom,
            hamiltonian_hermiticity_threshold_ev,
            position_hermiticity_threshold_angstrom,
            kstar_threshold_ev,
            hamiltonian_idempotence_threshold_ev,
            position_idempotence_threshold_angstrom,
        )
    ]
    all(value -> isfinite(value) && value >= 0.0, thresholds) ||
        throw(ArgumentError("final TB symmetry thresholds must be finite and nonnegative"))
    h_threshold =
        hamiltonian_covariance_threshold === nothing ? nothing :
        Float64(hamiltonian_covariance_threshold)
    h_threshold === nothing ||
        (isfinite(h_threshold) && h_threshold >= 0.0) ||
        throw(ArgumentError("Hamiltonian covariance threshold must be finite and nonnegative"))
    if !isfile(packed_hdf5)
        qualification = _tb_symmetry_unavailable("TB_NOT_AVAILABLE", h_threshold)
        json_file === nothing || _write_tb_symmetry_json(json_file, qualification)
        return qualification
    end

    loaded = if exported_operators === nothing
        IO.read_real_space_operator_bundle(packed_hdf5)
    else
        manifest = IO.read_real_space_operator_bundle_manifest(packed_hdf5)
        Set(keys(exported_operators)) == Set(manifest.inventory) ||
            throw(ArgumentError("TB_QUALIFICATION_OPERATOR_INVENTORY_MISMATCH"))
        for (kind, operator) in exported_operators
            operator.spec.kind == kind ||
                throw(ArgumentError("TB_QUALIFICATION_OPERATOR_KIND_MISMATCH"))
            all(
                entry -> entry.component_rank == operator.spec.cartesian_rank,
                filter(entry -> entry.kind == kind, manifest.entries),
            ) || throw(
                DimensionMismatch("TB qualification component rank disagrees with metadata"),
            )
            operator.r_vectors == manifest.r_vectors ||
                throw(ArgumentError("TB_QUALIFICATION_SUPPORT_MISMATCH"))
            size(operator.data, 1) == size(operator.data, 2) == manifest.num_orbitals || throw(
                DimensionMismatch("TB qualification orbital count disagrees with metadata"),
            )
            all(isfinite, operator.data) ||
                throw(ArgumentError("TB qualification rejects non-finite operators"))
        end
        (;
            manifest,
            lattice = manifest.lattice,
            operators = exported_operators,
            degeneracies = manifest.degeneracies,
        )
    end
    authority = loaded.manifest.authoritative_hamiltonian
    authority_sha = loaded.manifest.authoritative_hamiltonian_sha256
    authority_identity = _tb_authority_identity(loaded.manifest)
    if representation !== nothing
        get(representation.conventions, "authoritative_hamiltonian", "native_dft") == authority ||
            throw(
                ArgumentError(
                    "HAMILTONIAN_REFERENCE_MISMATCH: TB and representation authorities differ",
                ),
            )
        get(representation.conventions, "authoritative_hamiltonian_sha256", "LEGACY_NATIVE_DFT") ==
        authority_identity.contract_digest || throw(
            ArgumentError(
                "HAMILTONIAN_REFERENCE_MISMATCH: TB and representation authority policy definitions differ",
            ),
        )
        if authority_identity.gauge_digest !== nothing
            get(representation.conventions, "wavefunction_gauge_definition", "NOT_RECORDED") ==
            something(authority_identity.gauge_digest) || throw(
                ArgumentError(
                    "HAMILTONIAN_REFERENCE_MISMATCH: TB and representation gauge definitions differ",
                ),
            )
        end
        if loaded.manifest.qualification_scope == "target_subspace"
            if loaded.manifest.schema_version==IO.OPERATOR_BUNDLE_SCHEMA_VERSION
                loaded.manifest.target_leakage_semantics ∉ ("NOT_RECORDED", "NOT_APPLICABLE", "") &&
                loaded.manifest.target_leakage_formula_sha256 ∉
                ("NOT_RECORDED", "NOT_APPLICABLE", "") &&
                loaded.manifest.target_leakage_threshold!==nothing &&
                isfinite(loaded.manifest.target_leakage_threshold) || throw(
                    ArgumentError(
                        "Target-subspace symmetry check requires its actual leakage semantics, formula and finite threshold",
                    ),
                )
            end
            for (key, bundle_value) in (
                ("target_leakage_semantics", loaded.manifest.target_leakage_semantics),
                (
                    "target_leakage_formula_definition",
                    loaded.manifest.target_leakage_formula_sha256,
                ),
            )
                get(representation.conventions, key, "NOT_RECORDED") == bundle_value || throw(
                    ArgumentError(
                        "TARGET_SUBSPACE_CONTRACT_MISMATCH: TB and representation $(key) differ",
                    ),
                )
            end
            representation_threshold = tryparse(
                Float64,
                get(representation.conventions, "target_leakage_threshold", "NOT_RECORDED"),
            )
            representation_threshold == loaded.manifest.target_leakage_threshold || throw(
                ArgumentError(
                    "TARGET_SUBSPACE_CONTRACT_MISMATCH: TB and representation target_leakage_threshold differ",
                ),
            )
        end
    end
    operators = loaded.operators
    metrics = TBSymmetryMetric[]
    hamiltonian =
        haskey(operators, Core.REAL_SPACE_HAMILTONIAN) ?
        _normalized_tb_operator(operators[Core.REAL_SPACE_HAMILTONIAN], loaded.degeneracies) :
        nothing
    position =
        haskey(operators, Core.REAL_SPACE_POSITION) ?
        _normalized_tb_operator(operators[Core.REAL_SPACE_POSITION], loaded.degeneracies) : nothing
    centerless_position = nothing
    centers = nothing
    if position !== nothing
        centerless_position, centers = _centerless_tb_position(position)
    end
    nontrivial_plan = plan !== nothing && _nontrivial_wannier_symmetry_plan(plan)
    projection_context =
        nontrivial_plan ? SymmetryFoundation.RealSpaceProjectionContext(plan) : nothing

    h_covariance_convention = "relative maximum_real_space_covariance_error on H(R)/degeneracy"
    if hamiltonian === nothing
        push!(
            metrics,
            _tb_symmetry_unavailable_metric(
                TB_SYMMETRY_REQUIRED_METRICS[1],
                h_threshold,
                "HAMILTONIAN_NOT_AVAILABLE",
                h_covariance_convention,
            ),
        )
    elseif plan === nothing
        push!(
            metrics,
            _tb_symmetry_unavailable_metric(
                TB_SYMMETRY_REQUIRED_METRICS[1],
                h_threshold,
                "WANNIER_SYMMETRY_PLAN_NOT_AVAILABLE",
                h_covariance_convention,
            ),
        )
    elseif !nontrivial_plan
        push!(
            metrics,
            _tb_symmetry_unavailable_metric(
                TB_SYMMETRY_REQUIRED_METRICS[1],
                h_threshold,
                "NONTRIVIAL_SYMMETRY_PLAN_NOT_AVAILABLE",
                h_covariance_convention,
            ),
        )
    elseif h_threshold === nothing
        push!(
            metrics,
            _tb_symmetry_unavailable_metric(
                TB_SYMMETRY_REQUIRED_METRICS[1],
                nothing,
                "HAMILTONIAN_COVARIANCE_THRESHOLD_UNDECLARED",
                h_covariance_convention,
            ),
        )
    else
        absolute =
            SymmetryFoundation.maximum_real_space_covariance_error(hamiltonian, projection_context)
        relative = absolute / max(maximum(abs, hamiltonian.data; init = 0.0), eps(Float64))
        push!(
            metrics,
            _tb_symmetry_metric(
                TB_SYMMETRY_REQUIRED_METRICS[1],
                relative,
                h_threshold,
                h_covariance_convention,
            ),
        )
    end

    position_covariance_convention = "r_tilde_mn,alpha(R)=r_mn,alpha(R)-delta_mn delta_R0 tau_n,alpha; normalized by degeneracy"
    if centerless_position === nothing
        push!(
            metrics,
            _tb_symmetry_unavailable_metric(
                TB_SYMMETRY_REQUIRED_METRICS[2],
                position_covariance_threshold,
                "POSITION_NOT_AVAILABLE",
                position_covariance_convention,
            ),
        )
    elseif !nontrivial_plan
        push!(
            metrics,
            _tb_symmetry_unavailable_metric(
                TB_SYMMETRY_REQUIRED_METRICS[2],
                position_covariance_threshold,
                plan === nothing ? "WANNIER_SYMMETRY_PLAN_NOT_AVAILABLE" :
                "NONTRIVIAL_SYMMETRY_PLAN_NOT_AVAILABLE",
                position_covariance_convention,
            ),
        )
    else
        absolute = SymmetryFoundation.maximum_real_space_covariance_error(
            centerless_position,
            projection_context,
        )
        relative = absolute / max(maximum(abs, centerless_position.data; init = 0.0), eps(Float64))
        push!(
            metrics,
            _tb_symmetry_metric(
                TB_SYMMETRY_REQUIRED_METRICS[2],
                relative,
                position_covariance_threshold,
                position_covariance_convention,
            ),
        )
    end

    wcc_convention = "fractional q'=Wq+tau, supported Wannier representation entries, minimum-image Cartesian norm"
    if centers === nothing
        push!(
            metrics,
            _tb_symmetry_unavailable_metric(
                TB_SYMMETRY_REQUIRED_METRICS[3],
                wcc_threshold_angstrom,
                "WANNIER_CENTERS_NOT_AVAILABLE",
                wcc_convention,
            ),
        )
    elseif !nontrivial_plan
        push!(
            metrics,
            _tb_symmetry_unavailable_metric(
                TB_SYMMETRY_REQUIRED_METRICS[3],
                wcc_threshold_angstrom,
                plan === nothing ? "WANNIER_SYMMETRY_PLAN_NOT_AVAILABLE" :
                "NONTRIVIAL_SYMMETRY_PLAN_NOT_AVAILABLE",
                wcc_convention,
            ),
        )
    else
        push!(
            metrics,
            _tb_symmetry_metric(
                TB_SYMMETRY_REQUIRED_METRICS[3],
                _qualification_wcc_residual(centers, loaded.lattice, plan),
                wcc_threshold_angstrom,
                wcc_convention,
            ),
        )
    end

    h_hermiticity_convention = "max_R |H(R)-H(-R)^dagger| after degeneracy normalization"
    push!(
        metrics,
        hamiltonian === nothing ?
        _tb_symmetry_unavailable_metric(
            TB_SYMMETRY_REQUIRED_METRICS[4],
            hamiltonian_hermiticity_threshold_ev,
            "HAMILTONIAN_NOT_AVAILABLE",
            h_hermiticity_convention,
        ) :
        _qualification_hermiticity_metric(
            TB_SYMMETRY_REQUIRED_METRICS[4],
            hamiltonian,
            hamiltonian_hermiticity_threshold_ev,
            h_hermiticity_convention,
        ),
    )
    position_hermiticity_convention = "max_R,alpha |r_alpha(R)-r_alpha(-R)^dagger| after degeneracy normalization"
    push!(
        metrics,
        position === nothing ?
        _tb_symmetry_unavailable_metric(
            TB_SYMMETRY_REQUIRED_METRICS[5],
            position_hermiticity_threshold_angstrom,
            "POSITION_NOT_AVAILABLE",
            position_hermiticity_convention,
        ) :
        _qualification_hermiticity_metric(
            TB_SYMMETRY_REQUIRED_METRICS[5],
            position,
            position_hermiticity_threshold_angstrom,
            position_hermiticity_convention,
        ),
    )

    kstar_convention = "sorted eigenvalues of final normalized TB H(k) on representation kpoint_map"
    tb_spectra = nothing
    if hamiltonian === nothing
        push!(
            metrics,
            _tb_symmetry_unavailable_metric(
                TB_SYMMETRY_REQUIRED_METRICS[6],
                kstar_threshold_ev,
                "HAMILTONIAN_NOT_AVAILABLE",
                kstar_convention,
            ),
        )
    elseif representation === nothing
        push!(
            metrics,
            _tb_symmetry_unavailable_metric(
                TB_SYMMETRY_REQUIRED_METRICS[6],
                kstar_threshold_ev,
                "BAND_REPRESENTATION_NOT_AVAILABLE",
                kstar_convention,
            ),
        )
    else
        kstar_residual, tb_spectra = _qualification_kstar_spectra_and_residual(
            hamiltonian,
            loaded.degeneracies,
            representation,
        )
        push!(
            metrics,
            _tb_symmetry_metric(
                TB_SYMMETRY_REQUIRED_METRICS[6],
                kstar_residual,
                kstar_threshold_ev,
                kstar_convention,
            ),
        )
    end

    h_idempotence_convention = "maximum union-support absolute difference P(P(H))-P(H)"
    if hamiltonian === nothing || !nontrivial_plan
        reason =
            hamiltonian === nothing ? "HAMILTONIAN_NOT_AVAILABLE" :
            plan === nothing ? "WANNIER_SYMMETRY_PLAN_NOT_AVAILABLE" :
            "NONTRIVIAL_SYMMETRY_PLAN_NOT_AVAILABLE"
        push!(
            metrics,
            _tb_symmetry_unavailable_metric(
                TB_SYMMETRY_REQUIRED_METRICS[7],
                hamiltonian_idempotence_threshold_ev,
                reason,
                h_idempotence_convention,
            ),
        )
    else
        push!(
            metrics,
            _tb_symmetry_metric(
                TB_SYMMETRY_REQUIRED_METRICS[7],
                _qualification_projection_idempotence(hamiltonian, projection_context),
                hamiltonian_idempotence_threshold_ev,
                h_idempotence_convention,
            ),
        )
    end

    position_idempotence_convention = "maximum union-support absolute difference P(P(r_tilde))-P(r_tilde)"
    if centerless_position === nothing || !nontrivial_plan
        reason =
            centerless_position === nothing ? "POSITION_NOT_AVAILABLE" :
            plan === nothing ? "WANNIER_SYMMETRY_PLAN_NOT_AVAILABLE" :
            "NONTRIVIAL_SYMMETRY_PLAN_NOT_AVAILABLE"
        push!(
            metrics,
            _tb_symmetry_unavailable_metric(
                TB_SYMMETRY_REQUIRED_METRICS[8],
                position_idempotence_threshold_angstrom,
                reason,
                position_idempotence_convention,
            ),
        )
    else
        push!(
            metrics,
            _tb_symmetry_metric(
                TB_SYMMETRY_REQUIRED_METRICS[8],
                _qualification_projection_idempotence(centerless_position, projection_context),
                position_idempotence_threshold_angstrom,
                position_idempotence_convention,
            ),
        )
    end

    overall, reason = _final_tb_symmetry_overall(metrics)
    h_scale_ev =
        hamiltonian === nothing ? nothing :
        max(maximum(abs, hamiltonian.data; init = 0.0), eps(Float64))
    upstream =
        _qualification_upstream_noise_floors(representation, tb_spectra; reference_energy_window_ev)
    tier2 = _evaluate_tier2_tb_symmetry(
        overall,
        reason,
        metrics,
        h_scale_ev,
        upstream;
        frame_isometry_residual,
        frame_frozen_residual,
        frame_covariance_residual,
        frame_covariance_tolerance,
    )
    qualification = TBSymmetryQualification(
        overall,
        reason,
        metrics;
        authoritative_hamiltonian = authority,
        authoritative_hamiltonian_sha256 = authority_sha,
        energy_shift_qualification = loaded.manifest.energy_shift_qualification,
        maximum_energy_shift_audit_reference_ev = loaded.manifest.maximum_energy_shift_audit_reference_ev,
        rms_energy_shift_audit_reference_ev = loaded.manifest.rms_energy_shift_audit_reference_ev,
        target_energy_shift_audit_status = loaded.manifest.target_energy_shift_audit_status,
        symmetrized_parent_energy_shift_audit_status = loaded.manifest.symmetrized_parent_energy_shift_audit_status,
        residual_gate_phase = loaded.manifest.residual_gate_phase,
        raw_preflight_diagnostic_status = loaded.manifest.raw_preflight_diagnostic_status,
        native_difference_qualification = loaded.manifest.native_difference_qualification,
        native_difference_audit_status = loaded.manifest.native_difference_audit_status,
        qualification_scope = loaded.manifest.qualification_scope,
        target_anchor = loaded.manifest.target_anchor,
        target_complement_completion = loaded.manifest.target_complement_completion,
        target_complement_max_element_ev = loaded.manifest.target_complement_max_element_ev,
        auxiliary_parent_qualification = loaded.manifest.auxiliary_parent_qualification,
        symmetrized_target_subspace_status = loaded.manifest.symmetrized_target_subspace_status,
        auxiliary_parent_audit_status = loaded.manifest.auxiliary_parent_audit_status,
        target_scope_production_eligible = overall == "PASS" &&
                                           loaded.manifest.target_scope_production_eligible,
        target_leakage_semantics = loaded.manifest.target_leakage_semantics,
        target_leakage_formula_definition = loaded.manifest.target_leakage_formula_sha256,
        target_leakage_threshold = loaded.manifest.target_leakage_threshold,
        scoped_production_eligible = overall == "PASS" &&
                                     loaded.manifest.scoped_production_eligible,
        global_production_eligible = false,
        tier2...,
    )
    if persist_hdf5
        HDF5.h5open(packed_hdf5, "r+") do handle
            write_tb_symmetry_qualification_group(handle, qualification)
        end
        IO.write_scientific_file_publication(
            packed_hdf5;
            artifact_schema = IO.OPERATOR_BUNDLE_SCHEMA,
            artifact_version = IO.OPERATOR_BUNDLE_SCHEMA_VERSION,
            publication_identity = loaded.manifest.publication_identity,
        )
    end
    json_file === nothing || _write_tb_symmetry_json(json_file, qualification)
    return qualification
end
