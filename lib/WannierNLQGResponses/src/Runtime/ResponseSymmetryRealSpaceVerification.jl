# Maximum covariance tolerance admitted for numerical symmetry reduction on expanded electronic responses.
const EXPANDED_SYMMETRY_MAX_COVARIANCE_TOLERANCE = 1.0e-4

# Return true only for the strongly typed scientific degeneracy/isolation exception raised at its domain source.
_is_scientific_probe_rejection_error(exc) = exc isa ScientificDomainDegeneracyError

# Normalize an integrand_covariance qualification dict and check internal status/pass consistency.
function _normalize_integrand_covariance_record(record::AbstractDict)
    normalized = Dict{String, Any}(String(key) => value for (key, value) in record)
    status_raw = get(normalized, "status", nothing)
    status_raw isa AbstractString || return nothing
    status = uppercase(strip(String(status_raw)))
    isempty(status) && return nothing
    normalized["status"] = status
    if haskey(normalized, "pass")
        pass_val = normalized["pass"]
        pass_val isa Bool || return nothing
        if status in ("PASS", "FAIL") && pass_val != (status == "PASS")
            return nothing
        end
    end
    return normalized
end

# Check that a writer-emitted or formally qualified integrand_covariance object matches its duplicated gate entry.
function _integrand_covariance_records_consistent(gate_integrand, top_integrand; require_full::Bool)
    gate_integrand isa AbstractDict && top_integrand isa AbstractDict || return false
    norm_gate = _normalize_integrand_covariance_record(gate_integrand)
    norm_top = _normalize_integrand_covariance_record(top_integrand)
    (norm_gate === nothing || norm_top === nothing) && return false
    if require_full
        for field in
            ("maximum_relative_residual", "tolerance", "contract", "reason", "external_claim")
            haskey(norm_gate, field) && haskey(norm_top, field) || return false
        end
        return norm_gate == norm_top
    end
    # Formal ResponseSymmetryQualification copies formal_gates["integrand_covariance"] into
    # qualification["integrand_covariance"] and applies get! defaults only for
    # maximum_relative_residual => nothing and tolerance => baseline artifact tolerance.
    if !haskey(norm_gate, "maximum_relative_residual") &&
       haskey(norm_top, "maximum_relative_residual") &&
       norm_top["maximum_relative_residual"] === nothing
        norm_gate["maximum_relative_residual"] = nothing
    end
    if !haskey(norm_gate, "tolerance") &&
       haskey(norm_top, "tolerance") &&
       norm_top["tolerance"] isa Real &&
       isfinite(Float64(norm_top["tolerance"])) &&
       Float64(norm_top["tolerance"]) >= 0.0 &&
       haskey(norm_gate, "evidence_sha256")
        norm_gate["tolerance"] = norm_top["tolerance"]
    end
    return norm_gate == norm_top
end

# Verify that an unsealed complete-contract artifact meets every structural and gate precondition for runtime Path A verification.
function _runtime_path_a_unsealed_admissible(artifact::ResponseSymmetryArtifact, symmetry, checks)
    symmetry isa AbstractDict && checks isa AbstractDict || return false
    get(symmetry, "wannier_representation", nothing) !== nothing || return false
    artifact.schema == "wanniernlqg.response-symmetry/1.0" || return false
    artifact.sealed === false || return false
    artifact.production_eligible === false || return false
    artifact.cartesian_rotation_policy == "group_invariant_metric" || return false
    artifact.qualification_status == "NOT_RUN" || return false
    artifact.covariance_max_relative_residual === nothing || return false
    all(get(checks, name, false) === true for name in ("identity", "inverse", "closure")) ||
        return false
    for name in ("space_group", "point_group", "tolerance_stability")
        check = get(checks, name, nothing)
        check isa AbstractDict && get(check, "pass", false) === true || return false
    end
    atom_mapping = get(checks, "atom_mapping", nothing)
    atom_mapping isa AbstractDict &&
    get(atom_mapping, "pass", false) === true &&
    get(atom_mapping, "bijection", false) === true || return false
    cartesian = get(checks, "cartesian_rotation", nothing)
    cartesian isa AbstractDict && get(cartesian, "production_pass", false) === true || return false
    qualification = get(artifact.payload, "qualification", nothing)
    qualification isa AbstractDict || return false
    uppercase(strip(String(get(qualification, "status", "")))) == "PHYSICS_HOLD" || return false
    uppercase(strip(String(get(qualification, "engineering_status", "")))) == "STRUCTURE_PASS" ||
        return false
    seal = get(qualification, "seal", nothing)
    seal isa AbstractDict &&
    get(seal, "sealed", nothing) === false &&
    get(seal, "production_eligible", nothing) === false || return false
    gates = get(qualification, "gates", nothing)
    gates isa AbstractDict || return false
    structure_gate = get(gates, "structure_magnetic_symmetry", nothing)
    structure_gate isa AbstractDict &&
    uppercase(strip(String(get(structure_gate, "status", "")))) == "PASS" || return false
    gate_integrand = get(gates, "integrand_covariance", nothing)
    top_integrand = get(qualification, "integrand_covariance", nothing)
    _integrand_covariance_records_consistent(gate_integrand, top_integrand; require_full = true) ||
        return false
    uppercase(strip(String(get(top_integrand, "status", "")))) == "NOT_RUN" || return false
    get(top_integrand, "maximum_relative_residual", :missing) === nothing || return false
    get(top_integrand, "reason", "") == "WRITER_DOES_NOT_EXECUTE_INTEGRAND_GATE" || return false
    contract_str = get(top_integrand, "contract", "")
    contract_str isa AbstractString && !isempty(strip(contract_str)) || return false
    external_claim = get(top_integrand, "external_claim", nothing)
    external_claim isa AbstractDict &&
    get(external_claim, "grants_production_eligibility", true) === false || return false
    return true
end

# Collect any declared qualification or structural warning failures that block expanded numerical symmetry reduction.
function _runtime_symmetry_declared_failures(
    artifact::ResponseSymmetryArtifact,
    point_group_warnings::Vector{String},
    effective_cov_tol::Float64,
)
    reasons = String[]
    symmetry = get(artifact.payload, "symmetry", nothing)
    checks = symmetry isa AbstractDict ? get(symmetry, "checks", nothing) : nothing
    complete_contract = artifact.cartesian_rotation_policy != "legacy_raw_unspecified"
    if checks isa AbstractDict
        atom_mapping = get(checks, "atom_mapping", nothing)
        if !(atom_mapping isa AbstractDict) || get(atom_mapping, "pass", false) !== true
            push!(reasons, "declared atom_mapping.pass is not true")
        end
        if complete_contract
            if !(atom_mapping isa AbstractDict) || get(atom_mapping, "bijection", false) !== true
                push!(reasons, "declared atom_mapping.bijection is not true")
            end
            for name in ("identity", "inverse", "closure")
                if get(checks, name, false) !== true
                    push!(reasons, "declared symmetry.checks.$(name) is not true")
                end
            end
            for name in ("space_group", "point_group", "tolerance_stability")
                check = get(checks, name, nothing)
                if !(check isa AbstractDict) || get(check, "pass", false) !== true
                    push!(reasons, "declared $(name).pass is not true")
                end
            end
            cartesian = get(checks, "cartesian_rotation", nothing)
            if !(cartesian isa AbstractDict) || get(cartesian, "production_pass", false) !== true
                push!(reasons, "declared cartesian_rotation.production_pass is not true")
            end
        else
            cartesian = get(checks, "cartesian_orthogonality", nothing)
            if cartesian isa AbstractDict &&
               get(cartesian, "production_pass", get(cartesian, "pass", true)) !== true
                push!(reasons, "declared cartesian_rotation check did not pass")
            end
        end
    else
        push!(reasons, "declared symmetry.checks missing")
    end
    qualification = get(artifact.payload, "qualification", nothing)
    if qualification isa AbstractDict
        q_status = uppercase(strip(String(get(qualification, "status", ""))))
        q_eng = uppercase(strip(String(get(qualification, "engineering_status", ""))))
        q_status == "STRUCTURE_FAIL" &&
            push!(reasons, "declared qualification.status is STRUCTURE_FAIL")
        q_eng == "STRUCTURE_FAIL" &&
            push!(reasons, "declared qualification.engineering_status is STRUCTURE_FAIL")
    end
    if complete_contract
        if !(qualification isa AbstractDict)
            push!(reasons, "declared qualification object missing")
        else
            gates = get(qualification, "gates", nothing)
            if !(gates isa AbstractDict)
                push!(reasons, "declared qualification.gates missing")
            else
                structure_gate = get(gates, "structure_magnetic_symmetry", nothing)
                if !(structure_gate isa AbstractDict) ||
                   uppercase(strip(String(get(structure_gate, "status", "")))) != "PASS"
                    push!(
                        reasons,
                        "declared qualification.gates.structure_magnetic_symmetry.status is not PASS",
                    )
                end
                gate_integrand = get(gates, "integrand_covariance", nothing)
                top_integrand = get(qualification, "integrand_covariance", nothing)
                if !_integrand_covariance_records_consistent(
                    gate_integrand,
                    top_integrand;
                    require_full = false,
                )
                    push!(
                        reasons,
                        "declared qualification.gates.integrand_covariance disagrees with qualification.integrand_covariance",
                    )
                end
            end
        end
    end
    if !isempty(point_group_warnings)
        push!(reasons, "runtime point-group Cartesian orthogonality/closure warning present")
    end
    # Official write_response_symmetry_artifact emits structural-only unsealed Format-1.0 artifacts
    # with structure_magnetic_symmetry PASS, cartesian_rotation.production_pass == true, and
    # integrand_covariance.status == "NOT_RUN" / maximum_relative_residual == nothing.
    # Only when all structural checks and duplicated integrand_covariance gate records agree
    # alongside symmetry.wannier_representation do we defer integrand certification to runtime
    # Path A whole-domain real-space verification + runtime response-integrand covariance probes.
    runtime_path_a_unsealed = _runtime_path_a_unsealed_admissible(artifact, symmetry, checks)
    if !runtime_path_a_unsealed
        if artifact.qualification_status != "PASS"
            push!(
                reasons,
                "declared integrand_covariance.status is $(artifact.qualification_status)",
            )
        end
        if artifact.covariance_max_relative_residual === nothing
            push!(reasons, "declared integrand_covariance.maximum_relative_residual is missing")
        elseif !isfinite(artifact.covariance_max_relative_residual)
            push!(reasons, "declared integrand_covariance.maximum_relative_residual is non-finite")
        elseif artifact.covariance_max_relative_residual > artifact.covariance_tolerance
            push!(
                reasons,
                "declared integrand_covariance residual $(artifact.covariance_max_relative_residual) exceeds declared tolerance $(artifact.covariance_tolerance)",
            )
        elseif artifact.covariance_max_relative_residual > effective_cov_tol
            push!(
                reasons,
                "declared integrand_covariance residual $(artifact.covariance_max_relative_residual) exceeds effective tolerance $(effective_cov_tol)",
            )
        end
    end
    return reasons
end

# Derive maximum real-space Hamiltonian and position derivative orders required by one task bundle.
function _derive_required_real_space_derivative_orders(
    cfg::EffectiveTaskConfig,
    specs::Vector{NormalizedTaskSpec},
)
    quantities = unique(spec.quantity for spec in specs)
    plan = bundle_matrix_element_plan(specs, cfg, collect(cfg.tensor_indices))
    berry_order =
        cfg.berry_multipole !== nothing && any(q -> q in BERRY_MULTIPOLE_QUANTITIES, quantities) ?
        (cfg.berry_multipole.local_derivative_order + 1) : 0
    kslice_geom_order =
        cfg.derivative_backend == :analytic &&
        any(q -> q == :berry_curvature_quadrupole, quantities) ? 3 :
        cfg.derivative_backend == :analytic && any(q -> q == :berry_curvature_dipole, quantities) ?
        2 : 0
    geom_plan_order =
        plan.geometry_derivatives === nothing ? 0 : plan.geometry_derivatives.maximum_order
    max_order_h = max(
        has_capability(plan, HAMILTONIAN_SECOND_DERIVATIVES) ? 2 :
        has_capability(plan, HAMILTONIAN_DERIVATIVES) ? 1 : 0,
        berry_order,
        kslice_geom_order,
        geom_plan_order,
    )
    max_order_r = max(
        (
            has_capability(plan, INTERNAL_CONNECTION_DERIVATIVES) ||
            has_capability(plan, WANNIER_CURVATURE)
        ) ? 1 : 0,
        berry_order > 1 ? berry_order - 1 : 0,
        kslice_geom_order > 1 ? kslice_geom_order - 1 : 0,
        geom_plan_order > 1 ? geom_plan_order - 1 : 0,
    )
    return (max_order_h = max_order_h, max_order_r = max_order_r)
end

# Parse a 3x3 integer matrix from JSON row arrays for real-space representation records.
function _parse_rep_int3x3(raw)
    raw isa AbstractVector && length(raw) == 3 || return nothing
    mat = Matrix{Int}(undef, 3, 3)
    for r in 1:3
        row = raw[r]
        row isa AbstractVector && length(row) == 3 || return nothing
        for c in 1:3
            v = row[c]
            v isa Integer || return nothing
            mat[r, c] = Int(v)
        end
    end
    return mat
end

# Parse a length-3 Float64 vector from JSON arrays for Seitz translation records.
function _parse_rep_float3(raw)
    raw isa AbstractVector && length(raw) == 3 || return nothing
    out = Vector{Float64}(undef, 3)
    for i in 1:3
        v = Float64(raw[i])
        isfinite(v) || return nothing
        out[i] = v
    end
    return out
end

# Parse optional Wannier orbital representations (inline or SHA-256-verified sidecar JSON) from a Format-1 artifact.
function _parse_artifact_wannier_representation(
    artifact::ResponseSymmetryArtifact,
    num_orbitals::Int,
)
    symmetry = get(artifact.payload, "symmetry", nothing)
    rep_raw = symmetry isa AbstractDict ? get(symmetry, "wannier_representation", nothing) : nothing
    rep_raw === nothing && return (present = false, valid = false, ops = nothing, reason = "")
    rep_raw isa AbstractDict || return (
        present = true,
        valid = false,
        ops = nothing,
        reason = "symmetry.wannier_representation must be a JSON object",
    )
    rep_obj = rep_raw
    if haskey(rep_raw, "file")
        rel_file = String(rep_raw["file"])
        expected_sha = lowercase(strip(String(get(rep_raw, "sha256", ""))))
        occursin(r"^[0-9a-f]{64}$", expected_sha) || error(
            "response symmetry wannier_representation sidecar is missing a valid sha256 digest.",
        )
        artifact_dir = dirname(
            ispath(artifact.source_path) ? realpath(artifact.source_path) : artifact.source_path,
        )
        sidecar_path =
            isabspath(rel_file) ? normpath(rel_file) : normpath(joinpath(artifact_dir, rel_file))
        isfile(sidecar_path) || error(
            "response symmetry wannier_representation sidecar file does not exist: $(sidecar_path)",
        )
        # Read sidecar bytes once into memory, verify SHA-256 on that buffer, and parse the same buffer.
        raw_bytes = read(sidecar_path)
        actual_sha = bytes2hex(sha256(raw_bytes))
        actual_sha == expected_sha || error(
            "response symmetry wannier_representation sidecar SHA-256 mismatch (expected=$(expected_sha), actual=$(actual_sha)).",
        )
        rep_obj = _response_symmetry_json_read(String(raw_bytes))
        rep_obj isa AbstractDict || return (
            present = true,
            valid = false,
            ops = nothing,
            reason = "wannier_representation sidecar root must be a JSON object",
        )
    end
    rep_nw = get(rep_obj, "num_orbitals", nothing)
    (rep_nw isa Integer && Int(rep_nw) == num_orbitals) || return (
        present = true,
        valid = false,
        ops = nothing,
        reason = "wannier_representation.num_orbitals=$(rep_nw) does not match model.num_orbitals=$(num_orbitals)",
    )
    fmt = String(get(rep_obj, "format", "sparse_triplets_v1"))
    fmt in ("sparse_triplets_v1", "dense_real_imag_v1") || return (
        present = true,
        valid = false,
        ops = nothing,
        reason = "unsupported wannier_representation format=$(repr(fmt))",
    )
    raw_ops = get(rep_obj, "operations", nothing)
    (raw_ops isa AbstractVector && !isempty(raw_ops)) || return (
        present = true,
        valid = false,
        ops = nothing,
        reason = "wannier_representation.operations must be a non-empty array",
    )
    ops_by_key = Dict{Tuple{NTuple{9, Int}, Bool}, NamedTuple}()
    id_nw = Matrix{ComplexF64}(I, num_orbitals, num_orbitals)
    for (idx, item) in enumerate(raw_ops)
        item isa AbstractDict || return (
            present = true,
            valid = false,
            ops = nothing,
            reason = "wannier_representation.operations[$(idx)] must be an object",
        )
        rf = _parse_rep_int3x3(get(item, "rotation_fractional", nothing))
        tf = _parse_rep_float3(get(item, "translation_fractional", [0.0, 0.0, 0.0]))
        anti = get(item, "antiunitary", nothing)
        (rf !== nothing && tf !== nothing && anti isa Bool) || return (
            present = true,
            valid = false,
            ops = nothing,
            reason = "wannier_representation.operations[$(idx)] has malformed rotation/translation/antiunitary",
        )
        raw_shifts = get(item, "wannier_shifts", nothing)
        (raw_shifts isa AbstractVector && length(raw_shifts) == 3) || return (
            present = true,
            valid = false,
            ops = nothing,
            reason = "wannier_representation.operations[$(idx)].wannier_shifts must have 3 rows",
        )
        shifts = Matrix{Int}(undef, 3, num_orbitals)
        for d in 1:3
            row = raw_shifts[d]
            (row isa AbstractVector && length(row) == num_orbitals) || return (
                present = true,
                valid = false,
                ops = nothing,
                reason = "wannier_representation.operations[$(idx)].wannier_shifts row $(d) length mismatch",
            )
            for w in 1:num_orbitals
                v = row[w]
                v isa Integer || return (
                    present = true,
                    valid = false,
                    ops = nothing,
                    reason = "wannier_representation.operations[$(idx)].wannier_shifts must contain integers",
                )
                shifts[d, w] = Int(v)
            end
        end
        dmat = zeros(ComplexF64, num_orbitals, num_orbitals)
        if fmt == "sparse_triplets_v1"
            entries = get(item, "entries", nothing)
            entries isa AbstractVector || return (
                present = true,
                valid = false,
                ops = nothing,
                reason = "wannier_representation.operations[$(idx)].entries missing",
            )
            for ent in entries
                (ent isa AbstractVector && length(ent) == 4) || return (
                    present = true,
                    valid = false,
                    ops = nothing,
                    reason = "wannier_representation.operations[$(idx)] sparse entry must be [row, col, re, im]",
                )
                r_i = Int(ent[1])
                c_i = Int(ent[2])
                re_v = Float64(ent[3])
                im_v = Float64(ent[4])
                (
                    1 <= r_i <= num_orbitals &&
                    1 <= c_i <= num_orbitals &&
                    isfinite(re_v) &&
                    isfinite(im_v)
                ) || return (
                    present = true,
                    valid = false,
                    ops = nothing,
                    reason = "wannier_representation.operations[$(idx)] sparse entry out of bounds or non-finite",
                )
                dmat[r_i, c_i] += ComplexF64(re_v, im_v)
            end
        else
            re_rows = get(item, "real", nothing)
            im_rows = get(item, "imag", nothing)
            (
                re_rows isa AbstractVector &&
                im_rows isa AbstractVector &&
                length(re_rows) == num_orbitals &&
                length(im_rows) == num_orbitals
            ) || return (
                present = true,
                valid = false,
                ops = nothing,
                reason = "wannier_representation.operations[$(idx)] dense real/imag row count mismatch",
            )
            for r_i in 1:num_orbitals
                rr = re_rows[r_i]
                ir = im_rows[r_i]
                (
                    rr isa AbstractVector &&
                    ir isa AbstractVector &&
                    length(rr) == num_orbitals &&
                    length(ir) == num_orbitals
                ) || return (
                    present = true,
                    valid = false,
                    ops = nothing,
                    reason = "wannier_representation.operations[$(idx)] dense real/imag col count mismatch",
                )
                for c_i in 1:num_orbitals
                    re_v = Float64(rr[c_i])
                    im_v = Float64(ir[c_i])
                    (isfinite(re_v) && isfinite(im_v)) || return (
                        present = true,
                        valid = false,
                        ops = nothing,
                        reason = "wannier_representation.operations[$(idx)] dense matrix contains non-finite value",
                    )
                    dmat[r_i, c_i] = ComplexF64(re_v, im_v)
                end
            end
        end
        u_err = norm(dmat' * dmat - id_nw)
        if !isfinite(u_err) || u_err > 1.0e-6
            return (
                present = true,
                valid = false,
                ops = nothing,
                reason = "wannier_representation.operations[$(idx)] matrix is not unitary (residual=$(u_err))",
            )
        end
        key = (Tuple(vec(rf)), anti)
        haskey(ops_by_key, key) && return (
            present = true,
            valid = false,
            ops = nothing,
            reason = "wannier_representation.operations contains duplicate (rotation_fractional, antiunitary) key at index $(idx)",
        )
        tf_norm = mod.(tf, 1.0)
        for d in 1:3
            if abs(tf_norm[d] - 1.0) <= 1.0e-12 || abs(tf_norm[d]) <= 1.0e-12
                tf_norm[d] = 0.0
            end
        end
        tf_int_shift = round.(Int, tf .- tf_norm)
        shifts_norm = shifts .- tf_int_shift
        ops_by_key[key] = (
            rotation_fractional = rf,
            translation_fractional = tf_norm,
            antiunitary = anti,
            representation = dmat,
            wannier_shifts = shifts_norm,
        )
    end
    return (present = true, valid = true, ops = ops_by_key, reason = "")
end

# Compute maximum elementwise difference and joint scale between two ComplexF64 arrays without temporary allocation.
function _real_space_max_abs_diff_and_scale(
    a::AbstractArray{ComplexF64},
    b::AbstractArray{ComplexF64},
)
    Base.require_one_based_indexing(a, b)
    size(a) == size(b) ||
        throw(DimensionMismatch("Real-space comparison array sizes $(size(a)) != $(size(b))."))
    max_diff = 0.0
    max_a = 0.0
    max_b = 0.0
    @inbounds for idx in eachindex(a, b)
        va = a[idx]
        vb = b[idx]
        da = abs(va - vb)
        aa = abs(va)
        ab = abs(vb)
        if isnan(da) || da > max_diff
            max_diff = da
        end
        if isnan(aa) || aa > max_a
            max_a = aa
        end
        if isnan(ab) || ab > max_b
            max_b = ab
        end
    end
    return max_diff, max(max_a, max_b)
end

# Verify whole-domain real-space H(R), centerless r(R), Wannier centers, and optional spin(R) covariance using Wannier orbital representations D_g.
function _verify_real_space_representation_whole_domain(
    artifact::ResponseSymmetryArtifact,
    loaded,
    cfg::EffectiveTaskConfig,
    ctx::RunContext,
    specs::Vector{NormalizedTaskSpec},
    active_operations::Vector{ResponseSymmetryOperation},
    effective_cov_tol::Float64,
    lat_tol::Float64,
)
    if loaded === nothing || !(loaded.model isa TightBindingModel)
        return (
            present = false,
            pass = false,
            max_residual = nothing,
            reason = "runtime TightBindingModel unavailable for real-space representation verification",
            summary = Dict{String, Any}(),
        )
    end
    model = loaded.model
    nw = model.num_orbitals
    parsed = _parse_artifact_wannier_representation(artifact, nw)
    !parsed.present && return (
        present = false,
        pass = false,
        max_residual = nothing,
        reason = "",
        summary = Dict{String, Any}(),
    )
    !parsed.valid && return (
        present = true,
        pass = false,
        max_residual = nothing,
        reason = parsed.reason,
        summary = Dict{String, Any}("status" => "FAIL", "reason" => parsed.reason),
    )

    nops = length(active_operations)
    ops_by_key = parsed.ops
    matched_reps = Vector{NamedTuple}(undef, nops)
    w_invs = Vector{Matrix{Int}}(undef, nops)
    lt = transpose(model.lattice)
    lt_inv = inv(lt)
    id3 = Matrix{Int}(I, 3, 3)
    key_to_idx = Dict{Tuple{NTuple{9, Int}, Bool}, Int}()
    for (op_idx, op) in enumerate(active_operations)
        key = (Tuple(vec(op.rotation_fractional)), op.antiunitary)
        haskey(key_to_idx, key) && return (
            present = true,
            pass = false,
            max_residual = nothing,
            reason = "active symmetry subgroup contains duplicate (rotation_fractional, antiunitary) key at operation $(op_idx)",
            summary = Dict{String, Any}("status" => "FAIL"),
        )
        haskey(ops_by_key, key) || return (
            present = true,
            pass = false,
            max_residual = nothing,
            reason = "wannier_representation is missing active operation $(op_idx)",
            summary = Dict{String, Any}("status" => "FAIL"),
        )
        rep = ops_by_key[key]
        op_tf = op.translation_fractional
        if length(op_tf) != 3 || !all(isfinite, op_tf)
            return (
                present = true,
                pass = false,
                max_residual = nothing,
                reason = "active operation $(op_idx) has invalid Seitz translation",
                summary = Dict{String, Any}("status" => "FAIL"),
            )
        end
        delta_t = op_tf .- rep.translation_fractional
        int_shift = round.(Int, delta_t)
        t_res = maximum(abs, delta_t .- int_shift)
        if !isfinite(t_res) || t_res > 1.0e-4
            return (
                present = true,
                pass = false,
                max_residual = t_res,
                reason = "operation $(op_idx) Seitz translation $(op_tf) disagrees with wannier_representation translation $(rep.translation_fractional) modulo Z^3 (residual=$(t_res) > 1.0e-4)",
                summary = Dict{String, Any}("status" => "FAIL"),
            )
        end
        expected_cart = lt * Float64.(op.rotation_fractional) * lt_inv
        lat_res = maximum(abs, expected_cart - op.rotation_cartesian)
        if !isfinite(lat_res) || lat_res > lat_tol
            return (
                present = true,
                pass = false,
                max_residual = lat_res,
                reason = "operation $(op_idx) Cartesian rotation disagrees with loaded model lattice (residual=$(lat_res) > $(lat_tol))",
                summary = Dict{String, Any}("status" => "FAIL"),
            )
        end
        w_inv = round.(Int, inv(Float64.(op.rotation_fractional)))
        (w_inv * op.rotation_fractional == id3 && op.rotation_fractional * w_inv == id3) || return (
            present = true,
            pass = false,
            max_residual = nothing,
            reason = "operation $(op_idx) fractional rotation is not unimodular integer-invertible",
            summary = Dict{String, Any}("status" => "FAIL"),
        )
        matched_reps[op_idx] = rep
        w_invs[op_idx] = w_inv
        key_to_idx[key] = op_idx
    end

    # Verify projective group closure of D_g and Wannier shift lattice congruence on active_operations.
    id_nw = Matrix{ComplexF64}(I, nw, nw)
    id_op_idx = get(key_to_idx, (Tuple(vec(id3)), false), 0)
    id_op_idx > 0 || return (
        present = true,
        pass = false,
        max_residual = nothing,
        reason = "active symmetry subgroup lacks identity operation",
        summary = Dict{String, Any}("status" => "FAIL"),
    )
    d_id = matched_reps[id_op_idx].representation
    ph_id = tr(d_id) / nw
    if !(
        isfinite(abs(ph_id)) &&
        abs(abs(ph_id) - 1.0) <= 1.0e-5 &&
        norm(d_id - ph_id * id_nw) <= 1.0e-5
    )
        return (
            present = true,
            pass = false,
            max_residual = nothing,
            reason = "wannier_representation identity matrix is not proportional to I",
            summary = Dict{String, Any}("status" => "FAIL"),
        )
    end
    # Precompute nonzero column supports for fast shift congruence and projective checks.
    col_supports = [Vector{Vector{Int}}(undef, nw) for _ in 1:nops]
    for op_idx in 1:nops
        dm = matched_reps[op_idx].representation
        for w in 1:nw
            col_supports[op_idx][w] = findall(r -> abs(dm[r, w]) > 1.0e-8, 1:nw)
        end
    end
    for ia in 1:nops, ib in 1:nops
        ra = matched_reps[ia]
        rb = matched_reps[ib]
        w_prod = ra.rotation_fractional * rb.rotation_fractional
        anti_prod = xor(ra.antiunitary, rb.antiunitary)
        ic = get(key_to_idx, (Tuple(vec(w_prod)), anti_prod), 0)
        ic > 0 || return (
            present = true,
            pass = false,
            max_residual = nothing,
            reason = "active symmetry subgroup is not closed for product ($(ia),$(ib))",
            summary = Dict{String, Any}("status" => "FAIL"),
        )
        rc = matched_reps[ic]
        t_diff =
            ra.rotation_fractional * rb.translation_fractional + ra.translation_fractional -
            rc.translation_fractional
        l_ab = round.(Int, t_diff)
        if maximum(abs, t_diff .- l_ab) > 1.0e-4
            return (
                present = true,
                pass = false,
                max_residual = nothing,
                reason = "Seitz translation closure failed for product ($(ia),$(ib))",
                summary = Dict{String, Any}("status" => "FAIL"),
            )
        end
        prod_d = ra.representation * (ra.antiunitary ? conj.(rb.representation) : rb.representation)
        ph = sum(conj.(rc.representation) .* prod_d) / nw
        if !(
            isfinite(abs(ph)) &&
            abs(abs(ph) - 1.0) <= 1.0e-5 &&
            norm(prod_d - ph * rc.representation) <= 1.0e-4
        )
            return (
                present = true,
                pass = false,
                max_residual = nothing,
                reason = "wannier_representation projective closure failed for product ($(ia),$(ib))",
                summary = Dict{String, Any}("status" => "FAIL"),
            )
        end
        for w in 1:nw
            tb_w = @view rb.wannier_shifts[:, w]
            tc_w = @view rc.wannier_shifts[:, w]
            w_tb = ra.rotation_fractional * tb_w
            for mid in col_supports[ib][w]
                ta_m = @view ra.wannier_shifts[:, mid]
                if (w_tb[1] + ta_m[1] - tc_w[1] != l_ab[1]) ||
                   (w_tb[2] + ta_m[2] - tc_w[2] != l_ab[2]) ||
                   (w_tb[3] + ta_m[3] - tc_w[3] != l_ab[3])
                    return (
                        present = true,
                        pass = false,
                        max_residual = nothing,
                        reason = "wannier_representation lattice-shift closure failed for product ($(ia),$(ib)) orbital $(w)->$(mid)",
                        summary = Dict{String, Any}("status" => "FAIL"),
                    )
                end
            end
        end
    end

    # Aggregate normalized H(R) and r(R), extract home-cell centers, and form centerless r_cl(R).
    h_by_r = Dict{NTuple{3, Int}, Matrix{ComplexF64}}()
    r_by_r = Dict{NTuple{3, Int}, Array{ComplexF64, 3}}()
    for r_idx in 1:model.num_r_vectors
        rk = (
            Int(model.r_vectors[1, r_idx]),
            Int(model.r_vectors[2, r_idx]),
            Int(model.r_vectors[3, r_idx]),
        )
        inv_deg = 1.0 / Float64(model.r_degeneracies[r_idx])
        hm = get!(h_by_r, rk) do
            zeros(ComplexF64, nw, nw)
        end
        @views hm .+= inv_deg .* model.hamiltonian_r[:, :, r_idx]
        rm = get!(r_by_r, rk) do
            zeros(ComplexF64, nw, nw, 3)
        end
        @views rm .+= inv_deg .* model.position_r[:, :, :, r_idx]
    end
    raw_centers_cart = zeros(Float64, 3, nw)
    if haskey(r_by_r, (0, 0, 0))
        r0 = r_by_r[(0, 0, 0)]
        for w in 1:nw, d in 1:3
            cval = real(r0[w, w, d])
            raw_centers_cart[d, w] = cval
            r0[w, w, d] -= cval
        end
    end
    q_frac = lt_inv * raw_centers_cart
    center_scale = max(cbrt(abs(det(model.lattice))), 1.0)
    max_center_err_ang = 0.0
    for op_idx in 1:nops
        rep = matched_reps[op_idx]
        rf = rep.rotation_fractional
        tf = rep.translation_fractional
        sh = rep.wannier_shifts
        for a in 1:nw
            mapped_frac = rf * @view(q_frac[:, a]) .+ tf .- @view(sh[:, a])
            for b in col_supports[op_idx][a]
                disp_cart = lt * (mapped_frac .- @view(q_frac[:, b]))
                err_ang = norm(disp_cart)
                if !isfinite(err_ang)
                    return (
                        present = true,
                        pass = false,
                        max_residual = Inf,
                        reason = "non-finite Wannier center mapping residual",
                        summary = Dict{String, Any}("status" => "FAIL"),
                    )
                end
                err_ang > max_center_err_ang && (max_center_err_ang = err_ang)
            end
        end
    end
    center_rel = max_center_err_ang / center_scale

    orders = _derive_required_real_space_derivative_orders(cfg, specs)
    max_order_h = orders.max_order_h
    max_order_r = orders.max_order_r
    atol_rs = 1.0e-10
    zero_h = zeros(ComplexF64, nw, nw)
    zero_r = zeros(ComplexF64, nw, nw, 3)
    tmp_mat = Matrix{ComplexF64}(undef, nw, nw)
    rot_h = Matrix{ComplexF64}(undef, nw, nw)
    rot_r_src = [Matrix{ComplexF64}(undef, nw, nw) for _ in 1:3]
    rot_r_dst = [Matrix{ComplexF64}(undef, nw, nw) for _ in 1:3]
    bh = zeros(Float64, max_order_h + 1)
    sh_scale = zeros(Float64, max_order_h + 1)
    br = zeros(Float64, max_order_r + 1)
    sr_scale = zeros(Float64, max_order_r + 1)
    max_h_rel = 0.0
    max_r_rel = 0.0
    max_spin_rel = 0.0
    max_sh_rel = 0.0
    max_sr_rel = 0.0
    max_shr_rel = 0.0
    fail_reason = ""

    has_shc_spec = any(spec -> spec.quantity in SPIN_HALL_QUANTITIES, specs)
    spin_obj =
        loaded.spin !== nothing ? loaded.spin :
        (loaded.spin_velocity isa SpinVelocityRealSpaceData ? loaded.spin_velocity.spin : nothing)
    spin_arr =
        spin_obj === nothing ? nothing : spin_obj isa SpinRealSpaceData ? spin_obj.spin_r : spin_obj
    spin_axes_complete = !(spin_arr isa PackedCartesianOperator) || all(spin_arr.available)
    check_spin =
        REAL_SPACE_SPIN in ctx.operator_demand.required_operators &&
        spin_arr !== nothing &&
        spin_arr isa AbstractArray{ComplexF64, 4} &&
        spin_axes_complete &&
        size(spin_arr) == (nw, nw, 3, model.num_r_vectors)
    if has_shc_spec && REAL_SPACE_SPIN in ctx.operator_demand.required_operators && !check_spin
        return (
            present = true,
            pass = false,
            max_residual = Inf,
            reason = "real-space spin operator is unavailable or incomplete for spin Hall whole-domain verification",
            summary = Dict{String, Any}("status" => "FAIL", "spin_checked" => false),
        )
    end
    need_spin_velocity_rs =
        has_shc_spec && REAL_SPACE_SPIN_TIMES_HAMILTONIAN in ctx.operator_demand.required_operators
    sh_arr =
        loaded.spin_velocity isa SpinVelocityRealSpaceData ?
        loaded.spin_velocity.spin_hamiltonian_r : nothing
    sr_arr =
        loaded.spin_velocity isa SpinVelocityRealSpaceData ? loaded.spin_velocity.spin_position_r :
        nothing
    shr_arr =
        loaded.spin_velocity isa SpinVelocityRealSpaceData ?
        loaded.spin_velocity.spin_hamiltonian_position_r : nothing
    sv_axes_complete =
        sh_arr !== nothing &&
        sr_arr !== nothing &&
        shr_arr !== nothing &&
        (!(sh_arr isa PackedCartesianOperator) || all(sh_arr.available)) &&
        (!(sr_arr isa PackedCartesianOperator) || all(sr_arr.available)) &&
        (!(shr_arr isa PackedCartesianOperator) || all(shr_arr.available))
    check_spin_velocity =
        need_spin_velocity_rs &&
        check_spin &&
        sv_axes_complete &&
        sh_arr isa AbstractArray{ComplexF64, 4} &&
        sr_arr isa AbstractArray{ComplexF64, 5} &&
        shr_arr isa AbstractArray{ComplexF64, 5} &&
        size(sh_arr) == (nw, nw, 3, model.num_r_vectors) &&
        size(sr_arr) == (nw, nw, 3, 3, model.num_r_vectors) &&
        size(shr_arr) == (nw, nw, 3, 3, model.num_r_vectors)
    if need_spin_velocity_rs && !check_spin_velocity
        return (
            present = true,
            pass = false,
            max_residual = Inf,
            reason = "real-space spin-velocity operators (SH, Sr, SHr) are unavailable or incomplete for complete_spin_velocity whole-domain verification",
            summary = Dict{String, Any}(
                "status" => "FAIL",
                "spin_checked" => check_spin,
                "spin_velocity_checked" => false,
            ),
        )
    end
    spin_by_r = Dict{NTuple{3, Int}, Array{ComplexF64, 3}}()
    if check_spin
        for r_idx in 1:model.num_r_vectors
            rk = (
                Int(model.r_vectors[1, r_idx]),
                Int(model.r_vectors[2, r_idx]),
                Int(model.r_vectors[3, r_idx]),
            )
            inv_deg = 1.0 / Float64(model.r_degeneracies[r_idx])
            sm = get!(spin_by_r, rk) do
                zeros(ComplexF64, nw, nw, 3)
            end
            @views sm .+= inv_deg .* spin_arr[:, :, :, r_idx]
        end
    end
    sh_by_r = Dict{NTuple{3, Int}, Array{ComplexF64, 3}}()
    sr_by_r = Dict{NTuple{3, Int}, Array{ComplexF64, 4}}()
    shr_by_r = Dict{NTuple{3, Int}, Array{ComplexF64, 4}}()
    if check_spin_velocity
        for r_idx in 1:model.num_r_vectors
            rk = (
                Int(model.r_vectors[1, r_idx]),
                Int(model.r_vectors[2, r_idx]),
                Int(model.r_vectors[3, r_idx]),
            )
            inv_deg = 1.0 / Float64(model.r_degeneracies[r_idx])
            shm = get!(sh_by_r, rk) do
                zeros(ComplexF64, nw, nw, 3)
            end
            @views shm .+= inv_deg .* sh_arr[:, :, :, r_idx]
            srm = get!(sr_by_r, rk) do
                zeros(ComplexF64, nw, nw, 3, 3)
            end
            @views srm .+= inv_deg .* sr_arr[:, :, :, :, r_idx]
            shrm = get!(shr_by_r, rk) do
                zeros(ComplexF64, nw, nw, 3, 3)
            end
            @views shrm .+= inv_deg .* shr_arr[:, :, :, :, r_idx]
        end
        # Subtract the right-ket Wannier-center affine offset so Sr_rel and SHr_rel
        # transform strictly linearly under arbitrary space-group translations and Wannier shifts.
        for (rk, srm) in sr_by_r
            sm = get(spin_by_r, rk, zero_r)
            @inbounds for s in 1:3, p in 1:3, col in 1:nw
                c_col = raw_centers_cart[p, col]
                c_col == 0.0 && continue
                for row in 1:nw
                    srm[row, col, p, s] -= sm[row, col, s] * c_col
                end
            end
        end
        for (rk, shrm) in shr_by_r
            shm = get(sh_by_r, rk, zero_r)
            @inbounds for s in 1:3, p in 1:3, col in 1:nw
                c_col = raw_centers_cart[p, col]
                c_col == 0.0 && continue
                for row in 1:nw
                    shrm[row, col, p, s] -= shm[row, col, s] * c_col
                end
            end
        end
    end

    # Preallocate reusable cross-operation buffer pools so multi-shift block scatter and out-of-keys leak detection stay zero-waste and bitwise identical.
    dmat_adj = Matrix{ComplexF64}(undef, nw, nw)
    h_trans = Dict{NTuple{3, Int}, Matrix{ComplexF64}}()
    h_pool = Matrix{ComplexF64}[]
    r_trans = Dict{NTuple{3, Int}, Array{ComplexF64, 3}}()
    r_pool = Array{ComplexF64, 3}[]
    s_trans = Dict{NTuple{3, Int}, Array{ComplexF64, 3}}()
    s_pool = Array{ComplexF64, 3}[]
    zero_r2 = check_spin_velocity ? zeros(ComplexF64, nw, nw, 3, 3) : zeros(ComplexF64, 0, 0, 0, 0)
    rot_r2_src =
        check_spin_velocity ? [Matrix{ComplexF64}(undef, nw, nw) for _ in 1:3, _ in 1:3] :
        Matrix{ComplexF64}[]
    rot_r2_dst =
        check_spin_velocity ? [Matrix{ComplexF64}(undef, nw, nw) for _ in 1:3, _ in 1:3] :
        Matrix{ComplexF64}[]
    r2_trans = Dict{NTuple{3, Int}, Array{ComplexF64, 4}}()
    r2_pool = Array{ComplexF64, 4}[]
    r_vec_buf = Vector{Float64}(undef, 3)
    r_cart_buf = Vector{Float64}(undef, 3)
    r_rot_buf = Vector{Float64}(undef, 3)

    for op_idx in 1:nops
        op = active_operations[op_idx]
        rep = matched_reps[op_idx]
        dmat = rep.representation
        adjoint!(dmat_adj, dmat)
        w_inv = w_invs[op_idx]
        rc = op.rotation_cartesian
        rt = transpose(rc)
        anti = op.antiunitary
        # Group orbital indices by integer Wannier shift T_{g,w} for exact BLAS block scatter.
        shift_groups = Dict{NTuple{3, Int}, Vector{Int}}()
        for w in 1:nw
            tkey = (rep.wannier_shifts[1, w], rep.wannier_shifts[2, w], rep.wannier_shifts[3, w])
            push!(get!(shift_groups, tkey) do ;
                Int[];
            end, w)
        end
        group_list = collect(pairs(shift_groups))

        empty!(h_trans)
        h_pool_used = 0
        for (r_tgt, hm) in h_by_r
            mul!(tmp_mat, dmat_adj, hm)
            mul!(rot_h, tmp_mat, dmat)
            anti && conj!(rot_h)
            for (ta, ga) in group_list, (tb, gb) in group_list
                d1 = r_tgt[1] - tb[1] + ta[1]
                d2 = r_tgt[2] - tb[2] + ta[2]
                d3 = r_tgt[3] - tb[3] + ta[3]
                r_src = (
                    w_inv[1, 1] * d1 + w_inv[1, 2] * d2 + w_inv[1, 3] * d3,
                    w_inv[2, 1] * d1 + w_inv[2, 2] * d2 + w_inv[2, 3] * d3,
                    w_inv[3, 1] * d1 + w_inv[3, 2] * d2 + w_inv[3, 3] * d3,
                )
                dest = get!(h_trans, r_src) do
                    h_pool_used += 1
                    if h_pool_used <= length(h_pool)
                        buf = h_pool[h_pool_used]
                        fill!(buf, COMPLEX_ZERO)
                        return buf
                    end
                    buf = zeros(ComplexF64, nw, nw)
                    push!(h_pool, buf)
                    return buf
                end
                @inbounds for j in gb, i in ga
                    dest[i, j] = rot_h[i, j]
                end
            end
        end

        empty!(r_trans)
        r_pool_used = 0
        for (r_tgt, rm) in r_by_r
            for d in 1:3
                mul!(tmp_mat, dmat_adj, @view(rm[:, :, d]))
                mul!(rot_r_src[d], tmp_mat, dmat)
            end
            for c in 1:3
                dst_c = rot_r_dst[c]
                fill!(dst_c, 0.0 + 0.0im)
                for d in 1:3
                    coeff = rc[d, c]
                    coeff == 0.0 && continue
                    @. dst_c += coeff * rot_r_src[d]
                end
                anti && conj!(dst_c)
            end
            for (ta, ga) in group_list, (tb, gb) in group_list
                d1 = r_tgt[1] - tb[1] + ta[1]
                d2 = r_tgt[2] - tb[2] + ta[2]
                d3 = r_tgt[3] - tb[3] + ta[3]
                r_src = (
                    w_inv[1, 1] * d1 + w_inv[1, 2] * d2 + w_inv[1, 3] * d3,
                    w_inv[2, 1] * d1 + w_inv[2, 2] * d2 + w_inv[2, 3] * d3,
                    w_inv[3, 1] * d1 + w_inv[3, 2] * d2 + w_inv[3, 3] * d3,
                )
                dest = get!(r_trans, r_src) do
                    r_pool_used += 1
                    if r_pool_used <= length(r_pool)
                        buf = r_pool[r_pool_used]
                        fill!(buf, COMPLEX_ZERO)
                        return buf
                    end
                    buf = zeros(ComplexF64, nw, nw, 3)
                    push!(r_pool, buf)
                    return buf
                end
                @inbounds for c in 1:3
                    dc = rot_r_dst[c]
                    for j in gb, i in ga
                        dest[i, j, c] = dc[i, j]
                    end
                end
            end
        end

        fill!(bh, 0.0)
        fill!(sh_scale, 0.0)
        for rk in union(keys(h_by_r), keys(h_trans))
            lh = get(h_by_r, rk, zero_h)
            rh = get(h_trans, rk, zero_h)
            diff_h, scale_h = _real_space_max_abs_diff_and_scale(lh, rh)
            r_vec_buf[1] = Float64(rk[1])
            r_vec_buf[2] = Float64(rk[2])
            r_vec_buf[3] = Float64(rk[3])
            mul!(r_cart_buf, lt, r_vec_buf)
            mul!(r_rot_buf, rt, r_cart_buf)
            w_base = max(
                max(abs(r_cart_buf[1]), abs(r_cart_buf[2]), abs(r_cart_buf[3])),
                max(abs(r_rot_buf[1]), abs(r_rot_buf[2]), abs(r_rot_buf[3])),
            )
            w_pow = 1.0
            for m in 0:max_order_h
                bh[m + 1] += w_pow * diff_h
                sh_scale[m + 1] += w_pow * scale_h
                w_pow *= w_base
            end
        end
        for m in 0:max_order_h
            bm = bh[m + 1]
            sm = sh_scale[m + 1]
            rel_m = sm > atol_rs ? (bm / sm) : (bm <= atol_rs ? 0.0 : bm / max(sm, atol_rs))
            max_h_rel = max(max_h_rel, rel_m)
            lim_m = atol_rs + effective_cov_tol * sm
            if !(isfinite(bm) && isfinite(sm) && bm <= lim_m) && isempty(fail_reason)
                fail_reason = "real-space Hamiltonian whole-domain bound failed at op=$(op_idx), order=$(m): B=$(bm) > $(lim_m) (S=$(sm), rel=$(rel_m))"
            end
        end

        fill!(br, 0.0)
        fill!(sr_scale, 0.0)
        for rk in union(keys(r_by_r), keys(r_trans))
            lr = get(r_by_r, rk, zero_r)
            rr = get(r_trans, rk, zero_r)
            diff_r, scale_r = _real_space_max_abs_diff_and_scale(lr, rr)
            r_vec_buf[1] = Float64(rk[1])
            r_vec_buf[2] = Float64(rk[2])
            r_vec_buf[3] = Float64(rk[3])
            mul!(r_cart_buf, lt, r_vec_buf)
            mul!(r_rot_buf, rt, r_cart_buf)
            w_base = max(
                max(abs(r_cart_buf[1]), abs(r_cart_buf[2]), abs(r_cart_buf[3])),
                max(abs(r_rot_buf[1]), abs(r_rot_buf[2]), abs(r_rot_buf[3])),
            )
            w_pow = 1.0
            for m in 0:max_order_r
                br[m + 1] += w_pow * diff_r
                sr_scale[m + 1] += w_pow * scale_r
                w_pow *= w_base
            end
        end
        for m in 0:max_order_r
            bm = br[m + 1]
            sm = sr_scale[m + 1]
            rel_m = sm > atol_rs ? (bm / sm) : (bm <= atol_rs ? 0.0 : bm / max(sm, atol_rs))
            max_r_rel = max(max_r_rel, rel_m)
            lim_m = atol_rs + effective_cov_tol * sm
            if !(isfinite(bm) && isfinite(sm) && bm <= lim_m) && isempty(fail_reason)
                fail_reason = "real-space position whole-domain bound failed at op=$(op_idx), order=$(m): B=$(bm) > $(lim_m) (S=$(sm), rel=$(rel_m))"
            end
        end

        if check_spin
            cpar = det(rc) < 0.0 ? -1.0 : 1.0
            empty!(s_trans)
            s_pool_used = 0
            for (r_tgt, sm) in spin_by_r
                for d in 1:3
                    mul!(tmp_mat, dmat_adj, @view(sm[:, :, d]))
                    mul!(rot_r_src[d], tmp_mat, dmat)
                end
                for c in 1:3
                    dst_c = rot_r_dst[c]
                    fill!(dst_c, 0.0 + 0.0im)
                    for d in 1:3
                        coeff = cpar * rc[d, c]
                        coeff == 0.0 && continue
                        @. dst_c += coeff * rot_r_src[d]
                    end
                    if anti
                        @. dst_c = -conj(dst_c)
                    end
                end
                for (ta, ga) in group_list, (tb, gb) in group_list
                    d1 = r_tgt[1] - tb[1] + ta[1]
                    d2 = r_tgt[2] - tb[2] + ta[2]
                    d3 = r_tgt[3] - tb[3] + ta[3]
                    r_src = (
                        w_inv[1, 1] * d1 + w_inv[1, 2] * d2 + w_inv[1, 3] * d3,
                        w_inv[2, 1] * d1 + w_inv[2, 2] * d2 + w_inv[2, 3] * d3,
                        w_inv[3, 1] * d1 + w_inv[3, 2] * d2 + w_inv[3, 3] * d3,
                    )
                    dest = get!(s_trans, r_src) do
                        s_pool_used += 1
                        if s_pool_used <= length(s_pool)
                            buf = s_pool[s_pool_used]
                            fill!(buf, COMPLEX_ZERO)
                            return buf
                        end
                        buf = zeros(ComplexF64, nw, nw, 3)
                        push!(s_pool, buf)
                        return buf
                    end
                    @inbounds for c in 1:3
                        dc = rot_r_dst[c]
                        for j in gb, i in ga
                            dest[i, j, c] = dc[i, j]
                        end
                    end
                end
            end
            bs = 0.0
            ss = 0.0
            for rk in union(keys(spin_by_r), keys(s_trans))
                ls = get(spin_by_r, rk, zero_r)
                rs = get(s_trans, rk, zero_r)
                diff_s, scale_s = _real_space_max_abs_diff_and_scale(ls, rs)
                bs += diff_s
                ss += scale_s
            end
            rel_s = ss > atol_rs ? (bs / ss) : (bs <= atol_rs ? 0.0 : bs / max(ss, atol_rs))
            max_spin_rel = max(max_spin_rel, rel_s)
            lim_s = atol_rs + effective_cov_tol * ss
            if !(isfinite(bs) && isfinite(ss) && bs <= lim_s) && isempty(fail_reason)
                fail_reason = "real-space spin whole-domain bound failed at op=$(op_idx): B=$(bs) > $(lim_s) (S=$(ss))"
            end
        end

        if check_spin_velocity
            cpar = det(rc) < 0.0 ? -1.0 : 1.0
            # Verify SH(R): rank-1 axial T-odd operator (identical law to S(R)).
            empty!(s_trans)
            s_pool_used = 0
            for (r_tgt, shm) in sh_by_r
                for d in 1:3
                    mul!(tmp_mat, dmat_adj, @view(shm[:, :, d]))
                    mul!(rot_r_src[d], tmp_mat, dmat)
                end
                for c in 1:3
                    dst_c = rot_r_dst[c]
                    fill!(dst_c, 0.0 + 0.0im)
                    for d in 1:3
                        coeff = cpar * rc[d, c]
                        coeff == 0.0 && continue
                        @. dst_c += coeff * rot_r_src[d]
                    end
                    if anti
                        @. dst_c = -conj(dst_c)
                    end
                end
                for (ta, ga) in group_list, (tb, gb) in group_list
                    d1 = r_tgt[1] - tb[1] + ta[1]
                    d2 = r_tgt[2] - tb[2] + ta[2]
                    d3 = r_tgt[3] - tb[3] + ta[3]
                    r_src = (
                        w_inv[1, 1] * d1 + w_inv[1, 2] * d2 + w_inv[1, 3] * d3,
                        w_inv[2, 1] * d1 + w_inv[2, 2] * d2 + w_inv[2, 3] * d3,
                        w_inv[3, 1] * d1 + w_inv[3, 2] * d2 + w_inv[3, 3] * d3,
                    )
                    dest = get!(s_trans, r_src) do
                        s_pool_used += 1
                        if s_pool_used <= length(s_pool)
                            buf = s_pool[s_pool_used]
                            fill!(buf, COMPLEX_ZERO)
                            return buf
                        end
                        buf = zeros(ComplexF64, nw, nw, 3)
                        push!(s_pool, buf)
                        return buf
                    end
                    @inbounds for c in 1:3
                        dc = rot_r_dst[c]
                        for j in gb, i in ga
                            dest[i, j, c] = dc[i, j]
                        end
                    end
                end
            end
            bsh = 0.0
            ssh = 0.0
            for rk in union(keys(sh_by_r), keys(s_trans))
                lsh = get(sh_by_r, rk, zero_r)
                rsh = get(s_trans, rk, zero_r)
                diff_sh, scale_sh = _real_space_max_abs_diff_and_scale(lsh, rsh)
                bsh += diff_sh
                ssh += scale_sh
            end
            rel_sh = ssh > atol_rs ? (bsh / ssh) : (bsh <= atol_rs ? 0.0 : bsh / max(ssh, atol_rs))
            max_sh_rel = max(max_sh_rel, rel_sh)
            lim_sh = atol_rs + effective_cov_tol * ssh
            if !(isfinite(bsh) && isfinite(ssh) && bsh <= lim_sh) && isempty(fail_reason)
                fail_reason = "real-space spin-Hamiltonian whole-domain bound failed at op=$(op_idx): B=$(bsh) > $(lim_sh) (S=$(ssh))"
            end

            # Verify Sr_rel(R) and SHr_rel(R): rank-2 (polar pos, axial spin) T-odd operators.
            for (op_name, op_by_r, is_shr) in
                (("spin-position", sr_by_r, false), ("spin-Hamiltonian-position", shr_by_r, true))
                empty!(r2_trans)
                r2_pool_used = 0
                for (r_tgt, om) in op_by_r
                    for ds in 1:3, dp in 1:3
                        mul!(tmp_mat, dmat_adj, @view(om[:, :, dp, ds]))
                        mul!(rot_r2_src[dp, ds], tmp_mat, dmat)
                    end
                    for cs in 1:3, cp in 1:3
                        dst_ps = rot_r2_dst[cp, cs]
                        fill!(dst_ps, 0.0 + 0.0im)
                        for ds in 1:3, dp in 1:3
                            coeff = cpar * rc[dp, cp] * rc[ds, cs]
                            coeff == 0.0 && continue
                            @. dst_ps += coeff * rot_r2_src[dp, ds]
                        end
                        if anti
                            @. dst_ps = -conj(dst_ps)
                        end
                    end
                    for (ta, ga) in group_list, (tb, gb) in group_list
                        d1 = r_tgt[1] - tb[1] + ta[1]
                        d2 = r_tgt[2] - tb[2] + ta[2]
                        d3 = r_tgt[3] - tb[3] + ta[3]
                        r_src = (
                            w_inv[1, 1] * d1 + w_inv[1, 2] * d2 + w_inv[1, 3] * d3,
                            w_inv[2, 1] * d1 + w_inv[2, 2] * d2 + w_inv[2, 3] * d3,
                            w_inv[3, 1] * d1 + w_inv[3, 2] * d2 + w_inv[3, 3] * d3,
                        )
                        dest = get!(r2_trans, r_src) do
                            r2_pool_used += 1
                            if r2_pool_used <= length(r2_pool)
                                buf = r2_pool[r2_pool_used]
                                fill!(buf, COMPLEX_ZERO)
                                return buf
                            end
                            buf = zeros(ComplexF64, nw, nw, 3, 3)
                            push!(r2_pool, buf)
                            return buf
                        end
                        @inbounds for cs in 1:3, cp in 1:3
                            dps = rot_r2_dst[cp, cs]
                            for j in gb, i in ga
                                dest[i, j, cp, cs] = dps[i, j]
                            end
                        end
                    end
                end
                bo = 0.0
                so = 0.0
                for rk in union(keys(op_by_r), keys(r2_trans))
                    lo = get(op_by_r, rk, zero_r2)
                    ro = get(r2_trans, rk, zero_r2)
                    diff_o, scale_o = _real_space_max_abs_diff_and_scale(lo, ro)
                    bo += diff_o
                    so += scale_o
                end
                rel_o = so > atol_rs ? (bo / so) : (bo <= atol_rs ? 0.0 : bo / max(so, atol_rs))
                if is_shr
                    max_shr_rel = max(max_shr_rel, rel_o)
                else
                    max_sr_rel = max(max_sr_rel, rel_o)
                end
                lim_o = atol_rs + effective_cov_tol * so
                if !(isfinite(bo) && isfinite(so) && bo <= lim_o) && isempty(fail_reason)
                    fail_reason = "real-space $(op_name) whole-domain bound failed at op=$(op_idx): B=$(bo) > $(lim_o) (S=$(so))"
                end
            end
        end
    end

    if center_rel > effective_cov_tol && isempty(fail_reason)
        fail_reason = "real-space Wannier center covariance residual $(center_rel) ($(max_center_err_ang) Ang) exceeds effective tolerance $(effective_cov_tol)"
    end
    overall_rel =
        max(center_rel, max_h_rel, max_r_rel, max_spin_rel, max_sh_rel, max_sr_rel, max_shr_rel)
    ok = isempty(fail_reason) && isfinite(overall_rel) && overall_rel <= effective_cov_tol
    if !ok && isempty(fail_reason)
        fail_reason = "real-space whole-domain covariance residual $(overall_rel) exceeds effective tolerance $(effective_cov_tol)"
    end
    summary = Dict{String, Any}(
        "status" => ok ? "PASS" : "FAIL",
        "scope" => "whole_domain_real_space_representation",
        "operation_count" => nops,
        "max_order_h" => max_order_h,
        "max_order_r" => max_order_r,
        "center_max_abs_ang" => max_center_err_ang,
        "center_relative_residual" => center_rel,
        "hamiltonian_max_relative_residual" => max_h_rel,
        "position_max_relative_residual" => max_r_rel,
        "spin_checked" => check_spin,
        "spin_max_relative_residual" => max_spin_rel,
        "overall_max_relative_residual" => overall_rel,
        "effective_tolerance" => effective_cov_tol,
    )
    if check_spin_velocity
        summary["spin_velocity_checked"] = true
        summary["spin_hamiltonian_max_relative_residual"] = max_sh_rel
        summary["spin_position_max_relative_residual"] = max_sr_rel
        summary["spin_hamiltonian_position_max_relative_residual"] = max_shr_rel
    end
    return (
        present = true,
        pass = ok,
        max_residual = overall_rel,
        reason = fail_reason,
        summary = summary,
    )
end
