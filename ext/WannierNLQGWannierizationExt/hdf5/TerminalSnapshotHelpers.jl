# Schema and contract constants for Wannierization terminal HDF5 snapshots.
const WANNIERIZATION_CHECKPOINT_SCHEMA = "WannierNLQG.wannierization_checkpoint"
const WANNIERIZATION_CHECKPOINT_SCHEMA_VERSION = "3.0"
const WANNIERIZATION_REFERENCED_CHECKPOINT_SCHEMA_VERSION = "3.1"
const WANNIERIZATION_CHECKPOINT_READABLE_SCHEMA_VERSIONS = ()
const LOCALIZATION_GRADIENT_CONTRACT = "mv_q_unwrapped_center_v2"
const JOINT_UPDATE_CONTRACT = "type_iv_block_gauss_seidel_v1"
const CHECKPOINT_DEFINITION_COMPARISON_CHUNK_BYTES = 65536

# Build a minimal completed optimizer record for terminal HDF5 snapshots.
function _empty_terminal_optimizer_state(
    z_steps::Int = 0,
    u_steps::Int = 0,
    z_history::Vector{Float64} = Float64[],
    u_history::Vector{Float64} = Float64[],
)
    return WannierizationOptimizerState(
        :fixed,
        0.5,
        1.0,
        0,
        0,
        (NaN, NaN, NaN, NaN),
        NaN,
        :completed,
        0,
        0,
        z_steps,
        u_steps,
        1,
        1.0,
        false,
        0,
        zeros(ComplexF64, 0, 0, 0),
        zeros(Float64, 0, 3),
        Float64[],
        NaN,
        z_history,
        u_history,
        Float64[],
        Float64[],
        Float64[],
        Float64[],
        Float64[],
        Float64[],
        Int[],
        Int[],
        Bool[],
        zeros(ComplexF64, 0, 0, 0),
        zeros(ComplexF64, 0, 0, 0),
        0,
        0,
        NaN,
        :EMPTY_HISTORY,
        :NOT_STARTED,
    )
end

# Validate the schema-3.0 target-subspace authority and leakage-weight policy.
function _validate_persisted_target_subspace_contract(
    summary::AbstractDict;
    require_mask_definitions::Bool = true,
)
    authority =
        validate_persisted_authority_key(get(summary, "authoritative_hamiltonian", "native_dft"))
    get(summary, "qualification_scope", "") == "target_subspace" || throw(
        ArgumentError(
            "TARGET_SUBSPACE_CONTRACT_MISMATCH: qualification_scope must be target_subspace",
        ),
    )
    get(summary, "target_authority", "") == "outer_window" || throw(
        ArgumentError("TARGET_SUBSPACE_CONTRACT_MISMATCH: target_authority must be outer_window"),
    )
    get(summary, "parent_audit_policy", "") == "audit_only" || throw(
        ArgumentError("TARGET_SUBSPACE_CONTRACT_MISMATCH: parent_audit_policy must be audit_only"),
    )
    if require_mask_definitions
        for key in
            ("disentanglement_outer_mask_definition", "disentanglement_frozen_mask_definition")
            digest = get(summary, key, "")
            (!isempty(digest) && iseven(length(digest)) && occursin(r"^[0-9a-f]+$", digest)) ||
                throw(
                    ArgumentError(
                        "TARGET_SUBSPACE_CONTRACT_MISMATCH: $(key) lacks its complete actual mask definition",
                    ),
                )
        end
    end
    contract_definition = get(summary, "target_subspace_contract_definition", "")
    (
        !isempty(contract_definition) &&
        iseven(length(contract_definition)) &&
        occursin(r"^[0-9a-f]+$", contract_definition)
    ) || throw(
        ArgumentError(
            "TARGET_SUBSPACE_CONTRACT_MISMATCH: target_subspace_contract_definition is invalid",
        ),
    )
    get(summary, "target_leakage_semantics", "") == TARGET_LEAKAGE_WEIGHT_SEMANTICS || throw(
        ArgumentError(
            "UNSUPPORTED_LEGACY_TARGET_LEAKAGE_SEMANTICS: target summary lacks PAW-S weight semantics",
        ),
    )
    get(summary, "target_leakage_formula_definition", "") ==
    TARGET_LEAKAGE_WEIGHT_FORMULA_DEFINITION || throw(
        ArgumentError("TARGET_SUBSPACE_CONTRACT_MISMATCH: target leakage formula digest differs"),
    )
    threshold = tryparse(Float64, get(summary, "target_leakage_threshold", ""))
    threshold !== nothing && isfinite(something(threshold)) && something(threshold) > 0.0 || throw(
        ArgumentError(
            "TARGET_SUBSPACE_CONTRACT_MISMATCH: target leakage weight threshold is invalid",
        ),
    )
    authority == "symmetrized_dft_hamiltonian" &&
        get(summary, "auxiliary_parent_qualification", "") != "audit_only" &&
        throw(
            ArgumentError(
                "TARGET_SUBSPACE_CONTRACT_MISMATCH: symmetrized authority requires audit-only auxiliary parent",
            ),
        )
    return authority
end

# Map one serialized status name back to the closed WannierizationStatus enum.
function _wannierization_status(name::AbstractString)
    statuses = Dict(
        "IN_PROGRESS_CHECKPOINT" => IN_PROGRESS_CHECKPOINT,
        "COMPLETED" => COMPLETED,
        "COMPLETED_WITH_WARNINGS" => COMPLETED_WITH_WARNINGS,
        "MAX_ITERATIONS" => MAX_ITERATIONS,
        "REPRESENTATION_INCOMPATIBLE" => REPRESENTATION_INCOMPATIBLE,
        "REPRESENTATION_VALIDATION_UNDETERMINED" => REPRESENTATION_VALIDATION_UNDETERMINED,
        "SINGULAR_LOCALIZATION" => SINGULAR_LOCALIZATION,
        "LOCALIZATION_FAILED" => LOCALIZATION_FAILED,
        "INVALID_INPUT" => INVALID_INPUT,
        "IO_FAILURE" => IO_FAILURE,
    )
    haskey(statuses, String(name)) || throw(ArgumentError("unknown WannierizationStatus $(name)"))
    return statuses[String(name)]
end

# Return the stable stopping reason stored independently of the typed status.
function _checkpoint_stopping_reason(result::WannierizationResult)
    haskey(result.input_summary, "stopping_reason") &&
        return result.input_summary["stopping_reason"]
    isempty(result.diagnostics) && return string(result.status)
    return String(last(result.diagnostics).code)
end

# Reject non-finite numerical states before downstream TB publication.
function _wannierization_result_is_finite(result::WannierizationResult)
    return all(isfinite, result.v_matrix) &&
           all(isfinite, result.wannier_centers_cartesian) &&
           all(isfinite, result.spreads_angstrom2) &&
           all(
               entry -> all(
                   isfinite,
                   (
                       entry.spread_total,
                       entry.spread_standard_deviation,
                       entry.maximum_covariance_error,
                   ),
               ),
               result.history,
           )
end

# Evaluate whether a completed result satisfies strict production eligibility.
function _wannierization_production_eligible(result::WannierizationResult)
    packed = result.artifacts.packed_hdf5
    representation_status = get(result.input_summary, "representation_compatible", "false")
    return get(result.input_summary, "construction_policy", "strict") == "strict" &&
           result.status in (COMPLETED, COMPLETED_WITH_WARNINGS) &&
           get(
               result.input_summary,
               "controlled_symmetrization_quality_review_recommended",
               "false",
           ) != "true" &&
           get(result.input_summary, "controlled_symmetrization_production_eligible", "true") ==
           "true" &&
           get(result.input_summary, "optimizer_schedule", "") in ("two_stage", "joint") &&
           get(result.input_summary, "u_acceptance", "") == "armijo" &&
           get(result.input_summary, "z_seal_class", "") == "CONVERGED" &&
           get(
               result.input_summary,
               "wannierization_eligibility_strictly_converged_z_seal",
               "false",
           ) == "true" &&
           get(result.input_summary, "wannierization_eligibility_export_eligible", "false") ==
           "true" &&
           representation_status in ("true", "NOT_APPLICABLE") &&
           get(result.input_summary, "physics_qualification", "") == "QUALIFIED" &&
           get(result.input_summary, "band_validation_pass", "false") == "true" &&
           result.tb_symmetry_qualification.overall == "PASS" &&
           _wannierization_result_is_finite(result) &&
           all(diagnostic -> diagnostic.severity != :error, result.diagnostics) &&
           packed !== nothing &&
           isfile(packed)
end

# Evaluate scoped production eligibility for native or symmetrized DFT authority.
function _wannierization_scoped_production_eligible(result::WannierizationResult)
    authority = validate_persisted_authority_key(
        get(result.input_summary, "authoritative_hamiltonian", "native_dft"),
    )
    authority == "symmetrized_dft_hamiltonian" || return _wannierization_production_eligible(result)
    return (
        _wannierization_production_eligible(result) &&
        get(result.input_summary, "target_scope_production_eligible", "false") == "true" &&
        get(result.input_summary, "symmetrized_dft_hamiltonian_status", "") ==
        "SYMMETRIZED_DFT_HAMILTONIAN_PASS"
    )
end

# Compute the projector covariance tolerance from config and compatibility profile.
function _projector_covariance_tolerance(
    config::WannierizationConfig,
    compatibility::RepresentationCompatibilityReport,
)
    compatibility.validation_profile == :empirical || return config.input.representation_tolerance
    measured_floor = maximum(compatibility.maximum_group_law_residuals)
    declared_budget = something(config.input.empirical_covariance_budget, measured_floor)
    return max(config.input.representation_tolerance, measured_floor, declared_budget)
end

# Prepare terminal snapshot metadata before atomic HDF5 publication.
function _checkpoint_persisted_result(
    result::WannierizationResult;
    publication_identity = nothing,
    wire_version = WANNIERIZATION_CHECKPOINT_SCHEMA_VERSION,
)
    summary = Dict{String, String}(result.input_summary)
    summary["restart_eligible"] = "false"
    summary["restart_input_definition_status"] = "NOT_RECORDED"
    if publication_identity !== nothing
        summary["checkpoint_schema_version"] = wire_version
        summary["checkpoint_publication_identity"] = String(publication_identity)
    end
    summary["construction_policy"] = get(summary, "construction_policy", "strict")
    summary["construction_policy"] in ("strict", "standard") ||
        throw(ArgumentError("CONSTRUCTION_POLICY_INVALID: unsupported persisted policy"))
    ordinary_version = get(summary, "ordinary_calculation_policy_version", nothing)
    ordinary_version === nothing ||
        ordinary_version == "1.0" ||
        throw(ArgumentError("ORDINARY_CALCULATION_POLICY_INVALID"))
    for key in WANNIERIZATION_ELIGIBILITY_SUMMARY_KEYS
        if !haskey(summary, key)
            merge!(
                summary,
                wannierization_eligibility_summary(not_evaluated_wannierization_eligibility()),
            )
            break
        end
    end
    return WannierizationResult(
        result.status,
        result.v_matrix,
        result.wannier_centers_cartesian,
        result.spreads_angstrom2,
        result.history,
        result.diagnostics,
        summary,
        result.wannier_chk,
        result.checkpoint_file,
        result.restart_state,
        result.artifacts,
        result.initialization_report,
        result.tb_symmetry_qualification,
    )
end

# Convert a formatted k-point neighbor displacement to an exact MP-grid fraction.
function _mesh_neighbor_displacement(
    representation::BandRepresentation,
    mmn::WannierMMN,
    neighbor::Int,
    kpoint::Int;
    tolerance::Float64 = 1.0e-8,
)
    target = mmn.neighbors[neighbor, kpoint]
    displacement =
        @view(representation.kpoints_fractional[target, :]) .+
        @view(mmn.reciprocal_shifts[:, neighbor, kpoint]) .-
        @view(representation.kpoints_fractional[kpoint, :])
    mesh = Float64[representation.mp_grid...]
    mesh_coordinates = displacement .* mesh
    integer_coordinates = round.(mesh_coordinates)
    maximum(abs, mesh_coordinates - integer_coordinates) <= tolerance || throw(
        ArgumentError(
            "MMN_STENCIL_INCONSISTENT_MESH: neighbour displacement is not an integer MP-grid edge",
        ),
    )
    return integer_coordinates ./ mesh
end

# Determine shell-equal finite-difference weights for the full Cartesian identity.
function _finite_difference_weights(
    representation::BandRepresentation,
    mmn::WannierMMN;
    tolerance::Float64 = 1.0e-8,
    completeness_tolerance::Float64 = 1.0e-10,
    construction_policy::Symbol = :standard,
)
    validate_ordinary_construction_policy(construction_policy)
    kpoint = 1
    vectors = Matrix{Float64}(undef, mmn.num_neighbors, 3)
    for neighbor in 1:mmn.num_neighbors
        displacement = _mesh_neighbor_displacement(representation, mmn, neighbor, kpoint; tolerance)
        vectors[neighbor, :] .= transpose(representation.reciprocal_lattice) * displacement
    end
    rank(vectors; atol = tolerance) == 3 || throw(
        ArgumentError(
            "MMN_STENCIL_INCOMPLETE_3D: neighbour vectors do not span three Cartesian dimensions",
        ),
    )
    shell_norms = Float64[]
    shell_indices = Vector{Vector{Int}}()
    shell_ids = zeros(Int, mmn.num_neighbors)
    for neighbor in axes(vectors, 1)
        length_value = norm(@view vectors[neighbor, :])
        shell = findfirst(value -> abs(value - length_value) <= tolerance, shell_norms)
        if shell === nothing
            push!(shell_norms, length_value)
            push!(shell_indices, [neighbor])
            shell_ids[neighbor] = length(shell_indices)
        else
            push!(shell_indices[shell], neighbor)
            shell_ids[neighbor] = shell
        end
    end
    system = Matrix{Float64}(undef, 9, length(shell_indices))
    for shell in eachindex(shell_indices)
        moment = zeros(Float64, 3, 3)
        for neighbor in shell_indices[shell]
            vector = @view vectors[neighbor, :]
            moment .+= vector * vector'
        end
        system[:, shell] .= vec(moment)
    end
    target = Matrix{Float64}(I, 3, 3)
    shell_weights = system \ vec(target)
    residual = norm(system * shell_weights - vec(target))
    all(isfinite, shell_weights) && isfinite(residual) ||
        throw(ArgumentError("MMN_STENCIL_NONFINITE_WEIGHTS"))
    weights = zeros(Float64, mmn.num_neighbors)
    for shell in eachindex(shell_indices), neighbor in shell_indices[shell]
        weights[neighbor] = shell_weights[shell]
    end
    return WannierizationFiniteDifferenceStencil(vectors, shell_ids, weights, target, residual)
end

# Evaluate translationally invariant full-BZ Marzari-Vanderbilt centers and spreads.
function _evaluate_full_mesh_centers_spreads_and_directions(
    frames::Vector{Matrix{ComplexF64}},
    center_images::Matrix{Float64},
    representation::BandRepresentation,
    mmn::WannierMMN,
    weights::Vector{Float64};
    center_image_policy::Symbol = :nearest_reference,
)
    center_image_policy in (:nearest_reference, :principal) ||
        throw(ArgumentError("unsupported Wannier center image policy"))
    nk = length(frames)
    num_wannier = size(frames[1], 2)
    centers = zeros(Float64, num_wannier, 3)
    r_squared = zeros(Float64, num_wannier)
    r_squared_directional = zeros(Float64, num_wannier, 3)
    for kpoint in eachindex(frames)
        for neighbor in 1:mmn.num_neighbors
            target = mmn.neighbors[neighbor, kpoint]
            overlap = frames[kpoint]' * @view(mmn.data[:, :, neighbor, kpoint]) * frames[target]
            displacement = _mesh_neighbor_displacement(representation, mmn, neighbor, kpoint)
            b_cartesian = transpose(representation.reciprocal_lattice) * displacement
            direction_norm = sum(abs2, b_cartesian)
            for wannier in 1:num_wannier
                diagonal = overlap[wannier, wannier]
                phase = angle(diagonal)
                prefactor = weights[neighbor] / nk
                centers[wannier, :] .-= prefactor * phase .* b_cartesian
                scalar_contribution = prefactor * (1.0 - abs2(diagonal) + phase^2)
                r_squared[wannier] += scalar_contribution
                if direction_norm > eps(Float64)
                    for direction in 1:3
                        r_squared_directional[wannier, direction] +=
                            scalar_contribution * abs2(b_cartesian[direction]) / direction_norm
                    end
                end
            end
        end
    end
    spreads = r_squared - vec(sum(abs2, centers; dims = 2))
    directional = vec(sum(r_squared_directional .- abs2.(centers); dims = 1))
    if center_image_policy == :nearest_reference
        fractional_offset = (center_images - centers) * inv(representation.real_lattice)
        centers .+= round.(fractional_offset) * representation.real_lattice
    end
    return centers, spreads, (directional[1], directional[2], directional[3])
end

"""
    evaluate_full_3d_wannier_spreads(v_matrix, centers, representation, mmn, plan)

Independently rebuild the complete `I₃` stencil and evaluate WCCs, per-Wannier
quadratic spreads, and Cartesian directional totals from the complete BZ in one
supplied gauge.
"""
function evaluate_full_3d_wannier_spreads(
    v_matrix::Array{ComplexF64, 3},
    centers_cartesian::AbstractMatrix{<:Real},
    representation::BandRepresentation,
    mmn::WannierMMN,
    plan::WannierSymmetryPlan;
    stencil::Union{Nothing, WannierizationFiniteDifferenceStencil} = nothing,
)
    size(v_matrix, 1) == size(representation.energies_ev, 1) ||
        throw(ArgumentError("v_matrix band dimension disagrees with representation"))
    size(v_matrix, 3) == size(representation.energies_ev, 2) ||
        throw(ArgumentError("v_matrix k-point dimension disagrees with representation"))
    centers = Matrix{Float64}(centers_cartesian)
    size(centers) == (size(v_matrix, 2), 3) ||
        throw(ArgumentError("centers must have size (num_wannier, 3)"))
    size(plan.representation_matrices, 1) == size(v_matrix, 2) ||
        throw(ArgumentError("Wannier symmetry plan dimension disagrees with v_matrix"))
    stencil = stencil === nothing ? _finite_difference_weights(representation, mmn) : stencil
    length(stencil.weights) == mmn.num_neighbors ||
        throw(DimensionMismatch("retained stencil neighbor count differs"))
    all(isfinite, stencil.weights) || throw(ArgumentError("retained stencil is nonfinite"))
    frames = [Matrix{ComplexF64}(@view v_matrix[:, :, kpoint]) for kpoint in axes(v_matrix, 3)]
    evaluated_centers, spreads, directional = _evaluate_full_mesh_centers_spreads_and_directions(
        frames,
        centers,
        representation,
        mmn,
        stencil.weights,
    )
    total = sum(spreads)
    abs(sum(directional) - total) <= 1.0e-10 ||
        throw(ArgumentError("directional spread components do not reconstruct the full-3D total"))
    return (
        centers_cartesian = evaluated_centers,
        spreads_angstrom2 = spreads,
        omega_directional = directional,
        omega_total = total,
        stencil = stencil,
    )
end

"""Evaluate the complete full-3D spread contract from a retained WannierizationResult."""
function evaluate_full_3d_wannier_spreads(
    result::WannierizationResult,
    representation::BandRepresentation,
    mmn::WannierMMN,
    plan::WannierSymmetryPlan,
)
    return evaluate_full_3d_wannier_spreads(
        result.v_matrix,
        result.wannier_centers_cartesian,
        representation,
        mmn,
        plan;
        stencil = result.restart_state === nothing ? nothing :
                  something(result.restart_state).stencil,
    )
end

"""Serialize canonical terminal WannierizationResult fields into a sequential byte stream."""
function write_checkpoint_definition(
    stream::Base.IO,
    result::WannierizationResult;
    version::Symbol = :v3_0,
)
    write(stream, "wanniernlqg.checkpoint-definition/1:", String(version), '\n')
    write(stream, string(result.status), '\n')
    for values in (result.v_matrix, result.wannier_centers_cartesian, result.spreads_angstrom2)
        write(stream, reinterpret(UInt8, Int64[ndims(values), size(values)...]))
        write(stream, reinterpret(UInt8, vec(values)))
    end
    for key in sort!(collect(keys(result.input_summary)))
        key in (
            "checkpoint_publication_identity",
            "restart_eligible",
            "restart_input_definition_status",
        ) && continue
        value = result.input_summary[key]
        write(stream, reinterpret(UInt8, Int64[ncodeunits(key), ncodeunits(value)]))
        write(stream, key, value)
    end
    write(stream, reinterpret(UInt8, Int64[length(result.history), length(result.diagnostics)]))
    for entry in result.history
        write(
            stream,
            reinterpret(UInt8, Int64[entry.iteration]),
            reinterpret(
                UInt8,
                Float64[
                    entry.spread_total,
                    entry.spread_standard_deviation,
                    entry.maximum_covariance_error,
                ],
            ),
        )
    end
    for diagnostic in result.diagnostics
        code = String(diagnostic.code)
        severity = String(diagnostic.severity)
        write(
            stream,
            reinterpret(
                UInt8,
                Int64[ncodeunits(code), ncodeunits(severity), ncodeunits(diagnostic.message)],
            ),
            code,
            severity,
            diagnostic.message,
        )
    end
    return nothing
end

"""Adopt one private sequential terminal snapshot definition for bounded comparison."""
function checkpoint_definition_stream(
    result::WannierizationResult;
    version::Symbol = :v3_0,
    reference_root = nothing,
)
    if reference_root !== nothing
        definition = scientific_input_definition_bytes(;
            reference_root,
            directory = reference_root,
        ) do stream
            write_checkpoint_definition(stream, result; version)
        end
        return scientific_input_reference_reader(definition; owns_backing = true)
    end
    return scientific_definition_stream(;
        changed_error = "CHECKPOINT_DEFINITION_STREAM_CHANGED",
    ) do stream
        write_checkpoint_definition(stream, result; version)
    end
end

"""Agree on complete sequential definition bytes across MPI ranks."""
function _checkpoint_definition_agreement(make_definition::F; comm = MPI.COMM_WORLD) where {F}
    MPI.Initialized() || throw(ArgumentError("Checkpoint agreement requires initialized MPI"))
    rank = MPI.Comm_rank(comm)
    ranks = MPI.Comm_size(comm)
    definition = nothing
    try
        packet = try
            definition = make_definition()
            (; ok = true, byte_count = definition.byte_count, error = "")
        catch exception
            (; ok = false, byte_count = 0, error = sprint(showerror, exception))
        end
        byte_count = 0
        for owner in 0:(ranks - 1)
            received = MPI.bcast(rank == owner ? packet : nothing, owner, comm)
            received.ok || throw(
                ArgumentError(
                    "MPI_PAYLOAD_DEFINITION_PREPARATION_FAILED rank=$owner: $(received.error)",
                ),
            )
            if owner == 0
                byte_count = received.byte_count
            else
                received.byte_count == byte_count || throw(
                    ArgumentError(
                        "MPI_PAYLOAD_DEFINITION_MISMATCH: definition length differs on rank $owner",
                    ),
                )
            end
        end
        matches = true
        local_error = ""
        first_mismatch_offset = nothing
        for offset in 0:CHECKPOINT_DEFINITION_COMPARISON_CHUNK_BYTES:(byte_count - 1)
            count = min(CHECKPOINT_DEFINITION_COMPARISON_CHUNK_BYTES, byte_count - offset)
            bytes = try
                read(definition, count)
            catch exception
                isempty(local_error) && (local_error = sprint(showerror, exception))
                UInt8[]
            end
            packet =
                rank == 0 ?
                (;
                    ok = length(bytes) == count && isempty(local_error),
                    bytes,
                    error = isempty(local_error) ? "incomplete root definition chunk" : local_error,
                ) : nothing
            reference = MPI.bcast(packet, 0, comm)
            reference.ok ||
                throw(ArgumentError("MPI_PAYLOAD_DEFINITION_ROOT_READ_FAILED: $(reference.error)"))
            equal_chunk = length(bytes) == count && bytes == reference.bytes
            if !equal_chunk && first_mismatch_offset === nothing
                first_mismatch_offset = offset
            end
            matches &= equal_chunk
        end
        packet = try
            complete = eof(definition)
            (;
                ok = matches && complete && isempty(local_error),
                error = isempty(local_error) ?
                        "definition bytes differ or incomplete; first differing chunk offset=$(first_mismatch_offset)" :
                        local_error,
            )
        catch exception
            (; ok = false, error = sprint(showerror, exception))
        end
        for owner in 0:(ranks - 1)
            received = MPI.bcast(rank == owner ? packet : nothing, owner, comm)
            received.ok || throw(
                ArgumentError("MPI_PAYLOAD_DEFINITION_MISMATCH rank=$owner: $(received.error)"),
            )
        end
        packet = try
            close(definition)
            definition = nothing
            (; ok = true, error = "")
        catch exception
            (; ok = false, error = sprint(showerror, exception))
        end
        for owner in 0:(ranks - 1)
            received = MPI.bcast(rank == owner ? packet : nothing, owner, comm)
            received.ok || throw(
                ArgumentError(
                    "MPI_PAYLOAD_DEFINITION_RELEASE_FAILED rank=$owner: $(received.error)",
                ),
            )
        end
        return nothing
    finally
        if definition !== nothing
            try
                close(definition; retain = true)
            catch exception
                @warn "Failed checkpoint definition scratch retained; close failed" path =
                    definition.path exception
            end
        end
    end
end

"""Compare a supplied complete scientific stream through the bounded collective protocol."""
function agree_scientific_definition_stream(make_definition::F; comm = MPI.COMM_WORLD) where {F}
    return _checkpoint_definition_agreement(make_definition; comm)
end

"""Compare accepted terminal snapshot bytes before persistence."""
function agree_terminal_checkpoint_definition(
    result::WannierizationResult;
    comm = MPI.COMM_WORLD,
    reference_root = nothing,
)
    return _checkpoint_definition_agreement(; comm) do
        checkpoint_definition_stream(result; version = :v3_0, reference_root)
    end
end
