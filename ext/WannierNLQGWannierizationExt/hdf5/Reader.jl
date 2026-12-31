# Validate the root publication declaration of a schema-3.0 terminal snapshot.
function _checkpoint_publication_declaration(
    handle;
    expected_identity = nothing,
    expected_version = nothing,
)
    String(required_attribute(handle, "schema")) == WANNIERIZATION_CHECKPOINT_SCHEMA ||
        throw(ArgumentError("HDF5 file is not a WannierNLQG wannierization checkpoint"))
    version = String(required_attribute(handle, "schema_version"))
    if expected_version !== nothing && !(
        expected_version in (
            WANNIERIZATION_CHECKPOINT_SCHEMA_VERSION,
            WANNIERIZATION_REFERENCED_CHECKPOINT_SCHEMA_VERSION,
        )
    )
        version == expected_version || throw(
            ArgumentError(
                "CHECKPOINT_SCHEMA_UNSUPPORTED: schema $version disagrees with expected $expected_version",
            ),
        )
        return "ARCHIVED_WIRE_" * version
    end
    (
        expected_version === nothing ?
        version in (
            WANNIERIZATION_CHECKPOINT_SCHEMA_VERSION,
            WANNIERIZATION_REFERENCED_CHECKPOINT_SCHEMA_VERSION,
        ) : version == expected_version
    ) || throw(
        ArgumentError(
            "CHECKPOINT_SCHEMA_UNSUPPORTED: schema $version is not the current checkpoint format",
        ),
    )
    haskey(HDF5.attributes(handle), "checkpoint_sha256") &&
        throw(ArgumentError("LEGACY_CHECKPOINT_CONTENT_CERTIFICATE_NOT_ALLOWED"))
    String(required_attribute(handle, "content_authentication")) == "NOT_PERFORMED" ||
        throw(ArgumentError("CHECKPOINT_CONTENT_AUTHENTICATION_POLICY_MISMATCH"))
    identity = String(required_attribute(handle, "publication_identity"))
    !isempty(strip(identity)) && ncodeunits(identity) <= 1024 && !occursin('\0', identity) ||
        throw(ArgumentError("CHECKPOINT_PUBLICATION_DECLARATION_INVALID"))
    expected_identity === nothing ||
        identity == expected_identity ||
        throw(ArgumentError("CHECKPOINT_PUBLICATION_DECLARATION_MISMATCH"))
    return identity
end

# Require an explicit publication receipt before reading a terminal snapshot.
function _checkpoint_receipt_path(source, receipt_path)
    receipt = receipt_path === nothing ? source * ".commit.toml" : abspath(receipt_path)
    if !isfile(receipt)
        HDF5.h5open(source, "r") do handle
            _checkpoint_publication_declaration(handle)
        end
        throw(
            ArgumentError(
                "CHECKPOINT_PUBLICATION_RECORD_REQUIRED: explicitly adopt current-format input",
            ),
        )
    end
    return receipt
end

"""Run a terminal snapshot reader within both source and publication receipt lifetimes."""
function _with_checkpoint_publication(
    reader,
    filename;
    expected_publication = nothing,
    receipt_path = nothing,
)
    isfile(filename) || throw(ArgumentError("wannierization checkpoint does not exist: $filename"))
    observed =
        with_scientific_source(realpath(filename); expected_record = expected_publication) do source
            receipt = _checkpoint_receipt_path(source, receipt_path)
            wire_version = HDF5.h5open(source, "r") do handle
                _checkpoint_publication_declaration(handle)
                String(required_attribute(handle, "schema_version"))
            end
            with_scientific_file_publication(
                source;
                artifact_schema = WANNIERIZATION_CHECKPOINT_SCHEMA,
                artifact_version = wire_version,
                receipt_path = receipt,
            ) do path, identity
                reader(path, identity)
            end
        end
    return observed.value
end

"""Read a schema-3.0 terminal Wannierization snapshot under its publication lifetime."""
function read_wannierization_checkpoint_hdf5(
    filename::AbstractString;
    expected_publication = nothing,
    receipt_path = nothing,
    reference_root = nothing,
)
    observed =
        _with_checkpoint_publication(filename; expected_publication, receipt_path) do path, identity
            _read_wannierization_checkpoint_from_source(
                path;
                expected_identity = identity,
                reference_root,
            )
        end
    return observed.value
end

"""Explicitly adopt a relocated schema-3.0 terminal Wannierization snapshot."""
function adopt_wannierization_checkpoint_hdf5(
    filename::AbstractString;
    receipt_path = nothing,
    reference_root = nothing,
)
    isfile(filename) || throw(ArgumentError("wannierization checkpoint does not exist: $filename"))
    observed = with_scientific_source(realpath(filename)) do source
        _read_wannierization_checkpoint_from_source(source; reference_root)
    end
    write_scientific_file_publication(
        observed.state.path;
        artifact_schema = WANNIERIZATION_CHECKPOINT_SCHEMA,
        artifact_version = observed.value.input_summary["checkpoint_schema_version"],
        publication_identity = observed.value.input_summary["checkpoint_publication_identity"],
        receipt_path,
        expected_state = observed.state,
    )
    return observed.value
end

"""Read only the current snapshot identity and persisted TB symmetry qualification report."""
function read_checkpoint_publication(filename::AbstractString; receipt_path = nothing)
    observed = _with_checkpoint_publication(filename; receipt_path) do source, identity
        HDF5.h5open(source, "r") do handle
            _checkpoint_publication_declaration(handle; expected_identity = identity)
            (; identity, qualification = read_tb_symmetry_qualification_group(handle))
        end
    end
    return observed.value
end

# Decode one validated schema-3.0 terminal HDF5 snapshot into a WannierizationResult.
function _read_wannierization_checkpoint_from_source(
    filename::AbstractString;
    expected_identity = nothing,
    wire_version = nothing,
    reference_root = nothing,
)
    HDF5.enable_complex_support()
    return HDF5.h5open(filename, "r") do handle
        publication_identity = _checkpoint_publication_declaration(
            handle;
            expected_identity,
            expected_version = wire_version,
        )
        wire_version = String(required_attribute(handle, "schema_version"))
        wire_version == WANNIERIZATION_REFERENCED_CHECKPOINT_SCHEMA_VERSION &&
            reference_root === nothing &&
            throw(ArgumentError("SCIENTIFIC_REFERENCE_ROOT_REQUIRED"))
        status = _wannierization_status(String(required_attribute(handle, "status")))
        v_matrix = Array{ComplexF64, 3}(read(handle["solution/v_matrix"]))
        centers = Matrix{Float64}(read(handle["solution/wannier_centers_cartesian"]))
        spreads = Vector{Float64}(read(handle["solution/spreads_angstrom2"]))
        history_group = handle["history"]
        iterations = Int.(read(history_group["iteration"]))
        spread_totals = Float64.(read(history_group["spread_total"]))
        spread_std = Float64.(read(history_group["spread_standard_deviation"]))
        covariance = Float64.(read(history_group["maximum_covariance_error"]))
        is_current_wire = wire_version in (
            WANNIERIZATION_CHECKPOINT_SCHEMA_VERSION,
            WANNIERIZATION_REFERENCED_CHECKPOINT_SCHEMA_VERSION,
        )
        has_diag = is_current_wire && haskey(history_group, "iteration_diagnostic_values")
        diagnostic_values = has_diag ? read(history_group["iteration_diagnostic_values"]) : nothing
        frame_distances = Dict{Int, Float64}()
        if has_diag
            size(diagnostic_values, 1) == 24 ||
                throw(ArgumentError("CHECKPOINT_DIAGNOSTIC_LAYOUT_INVALID"))
            haskey(history_group, "frame_distances") ==
            haskey(history_group, "frame_distance_iterations") ||
                throw(ArgumentError("CHECKPOINT_FRAME_DISTANCE_INCOMPLETE"))
            if haskey(history_group, "frame_distances")
                indices = Int.(read(history_group["frame_distance_iterations"]))
                distances = Float64.(read(history_group["frame_distances"]))
                length(indices) == length(distances) &&
                length(unique(indices)) == length(indices) &&
                all(i -> 1 <= i <= length(iterations), indices) ||
                    throw(ArgumentError("CHECKPOINT_FRAME_DISTANCE_INDEX_INVALID"))
                for (index, distance) in zip(indices, distances)
                    frame_distances[index] = distance
                end
            end
        end
        diagnostic_integers =
            has_diag ? read(history_group["iteration_diagnostic_integers"]) : nothing
        diagnostic_flags = has_diag ? read(history_group["iteration_diagnostic_flags"]) : nothing
        directional = has_diag ? read(history_group["omega_directional"]) : nothing
        anderson_reasons =
            has_diag && haskey(history_group, "anderson_reason") ?
            String.(read(history_group["anderson_reason"])) : nothing
        cg_restart_reasons =
            has_diag && haskey(history_group, "cg_restart_reason") ?
            String.(read(history_group["cg_restart_reason"])) : nothing
        joint_acceptance_reasons =
            has_diag && haskey(history_group, "joint_acceptance_reason") ?
            String.(read(history_group["joint_acceptance_reason"])) : nothing
        history = WannierizationIteration[]
        for index in eachindex(iterations)
            iteration_diagnostics = nothing
            if has_diag && diagnostic_integers[4, index] != 0
                dirs = directional[:, index]
                omega_dir = all(isfinite, dirs) ? (dirs[1], dirs[2], dirs[3]) : nothing
                iteration_diagnostics = WannierizationIterationDiagnostics(
                    omega_dir,
                    diagnostic_values[1, index],
                    diagnostic_values[2, index],
                    diagnostic_values[3, index],
                    get(frame_distances, index, nothing),
                    diagnostic_values[4, index],
                    diagnostic_values[5, index],
                    diagnostic_values[6, index],
                    diagnostic_values[7, index],
                    diagnostic_values[8, index],
                    diagnostic_values[9, index],
                    Int(diagnostic_integers[1, index]),
                    Bool(diagnostic_flags[1, index]),
                    Bool(diagnostic_flags[2, index]),
                    Int(diagnostic_integers[2, index]),
                    diagnostic_values[10, index],
                    diagnostic_values[11, index],
                    Int(diagnostic_integers[3, index]),
                    diagnostic_values[12, index],
                    diagnostic_values[13, index],
                    diagnostic_values[14, index],
                    diagnostic_values[15, index],
                    diagnostic_values[16, index],
                    anderson_reasons === nothing ? :not_recorded : Symbol(anderson_reasons[index]),
                    diagnostic_values[17, index],
                    Int(diagnostic_integers[5, index]),
                    Int(diagnostic_integers[6, index]),
                    Int(diagnostic_integers[7, index]),
                    diagnostic_values[18, index],
                    Bool(diagnostic_flags[3, index]),
                    cg_restart_reasons === nothing ? :not_recorded :
                    Symbol(cg_restart_reasons[index]),
                    diagnostic_values[19, index],
                    diagnostic_values[20, index],
                    Int(diagnostic_integers[8, index]),
                    diagnostic_values[21, index],
                    diagnostic_values[22, index],
                    Int(diagnostic_integers[9, index]),
                    Int(diagnostic_integers[10, index]),
                    diagnostic_values[23, index],
                    diagnostic_values[24, index],
                    joint_acceptance_reasons === nothing ? :not_recorded :
                    Symbol(joint_acceptance_reasons[index]),
                )
            end
            push!(
                history,
                WannierizationIteration(
                    iterations[index],
                    spread_totals[index],
                    spread_std[index],
                    covariance[index],
                    iteration_diagnostics,
                ),
            )
        end
        diagnostics = WannierizationDiagnostic[]
        diagnostics_group = handle["diagnostics"]
        for name in sort!(collect(keys(diagnostics_group)))
            group = diagnostics_group[name]
            context = read_string_dictionary(group)
            for meta in ("code", "severity", "message")
                delete!(context, meta)
            end
            push!(
                diagnostics,
                WannierizationDiagnostic(
                    Symbol(String(required_attribute(group, "code"))),
                    Symbol(String(required_attribute(group, "severity"))),
                    String(required_attribute(group, "message"));
                    context,
                ),
            )
        end
        input_summary = read_string_dictionary(handle["input_summary"])
        input_summary["checkpoint_schema_version"] = wire_version
        input_summary["checkpoint_publication_identity"] = publication_identity
        if !is_current_wire
            input_summary["restart_eligible"] = "false"
            input_summary["restart_input_definition_status"] = "NOT_RECORDED"
        else
            attributes = HDF5.attributes(handle)
            validate_persisted_authority_key(
                get(input_summary, "authoritative_hamiltonian", "native_dft"),
            )
            # Cross-check persisted root authority/scope attributes against input_summary.
            for key in (
                "authoritative_hamiltonian",
                "qualification_scope",
                "target_authority",
                "parent_audit_policy",
                "wavefunction_gauge_backend",
                "sewing_backend",
                WANNIERIZATION_ELIGIBILITY_SUMMARY_KEYS...,
            )
                if haskey(attributes, key) && haskey(input_summary, key)
                    String(read_hdf5_attribute_value(attributes[key], HDF5)) ==
                    input_summary[key] ||
                        throw(ArgumentError("CHECKPOINT_ATTRIBUTE_MISMATCH: $(key) differs"))
                end
            end
            for key in (
                "target_subspace_contract_definition",
                "target_leakage_semantics",
                "target_leakage_formula_definition",
                "target_leakage_threshold",
            )
                if haskey(attributes, key) && haskey(input_summary, key)
                    String(read_hdf5_attribute_value(attributes[key], HDF5)) ==
                    input_summary[key] || throw(
                        ArgumentError(
                            "TARGET_SUBSPACE_CONTRACT_MISMATCH: checkpoint $(key) differs",
                        ),
                    )
                end
            end
            if get(input_summary, "qualification_scope", "full_parent") == "target_subspace"
                _validate_persisted_target_subspace_contract(input_summary)
            end
        end
        chk = nothing
        if haskey(handle, "geometry")
            geometry = handle["geometry"]
            mp_grid_vec = Int.(read(geometry["mp_grid"]))
            chk = WannierCHK(
                size(v_matrix, 1),
                size(v_matrix, 2),
                size(v_matrix, 3),
                (mp_grid_vec[1], mp_grid_vec[2], mp_grid_vec[3]),
                Matrix{Float64}(read(geometry["kpoints_fractional"])),
                Matrix{Float64}(read(geometry["real_lattice"])),
                Matrix{Float64}(read(geometry["reciprocal_lattice"])),
                centers,
                v_matrix,
            )
        end
        stencil = nothing
        if haskey(handle, "finite_difference_stencil")
            sg = handle["finite_difference_stencil"]
            stencil = WannierizationFiniteDifferenceStencil(
                Matrix{Float64}(read(sg["vectors_cartesian"])),
                Int.(read(sg["shell_ids"])),
                Vector{Float64}(read(sg["weights"])),
                Matrix{Float64}(read(sg["target_moment"])),
                Float64(required_attribute(sg, "completeness_residual")),
            )
        end
        restart_state = nothing
        if haskey(handle, "restart_state")
            rg = handle["restart_state"]
            has_fixed =
                haskey(rg, "has_fixed_subspace") ? Bool(read(rg["has_fixed_subspace"])) : false
            fixed_proj =
                has_fixed && haskey(rg, "fixed_subspace_projectors") ?
                Array{ComplexF64, 3}(read(rg["fixed_subspace_projectors"])) : nothing
            fixed_frames =
                has_fixed && haskey(rg, "fixed_subspace_frames") ?
                Array{ComplexF64, 3}(read(rg["fixed_subspace_frames"])) : nothing
            optimizer_state = if haskey(rg, "optimizer")
                og = rg["optimizer"]
                oattrs = HDF5.attributes(og)
                z_steps = haskey(oattrs, "z_steps") ? Int(read(oattrs["z_steps"])) : 0
                u_steps = haskey(oattrs, "u_steps") ? Int(read(oattrs["u_steps"])) : 0
                z_hist =
                    haskey(og, "disentanglement_objective_history") ?
                    Vector{Float64}(read(og["disentanglement_objective_history"])) : Float64[]
                u_hist =
                    haskey(og, "localization_objective_history") ?
                    Vector{Float64}(read(og["localization_objective_history"])) : Float64[]
                _empty_terminal_optimizer_state(z_steps, u_steps, z_hist, u_hist)
            else
                _empty_terminal_optimizer_state()
            end
            restart_state = WannierizationRestartState(
                Int(required_attribute(rg, "iteration")),
                Array{ComplexF64, 3}(read(rg["frames"])),
                nothing,
                Matrix{Float64}(read(rg["centers_cartesian"])),
                Vector{Float64}(read(rg["spreads_angstrom2"])),
                Matrix{Float64}(read(rg["convergence_values"])),
                BitMatrix(Bool.(read(rg["included_bands"]))),
                Float64(required_attribute(rg, "elapsed_seconds")),
                stencil,
                optimizer_state,
                fixed_proj,
                fixed_frames,
                nothing,
                nothing,
            )
        end
        initialization_report = _read_initialization_report(handle)
        tb_qualification = read_tb_symmetry_qualification_group(
            handle;
            explicit_legacy_migration = !is_current_wire,
        )
        result = WannierizationResult(
            status,
            v_matrix,
            centers,
            spreads,
            history,
            diagnostics,
            input_summary,
            chk,
            abspath(filename),
            restart_state,
            WannierizationArtifacts(checkpoint_hdf5 = abspath(filename)),
            initialization_report,
            tb_qualification,
        )
        _validate_terminal_fixed_subspace(result)
        return result
    end
end
