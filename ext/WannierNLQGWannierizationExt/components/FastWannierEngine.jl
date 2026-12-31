"""Standalone WannierNLQGWannier engine adapter and terminal checkpoint bridge."""
module FastWannierEngine

import WannierNLQGWannier
import LinearAlgebra: I, mul!, svd
import Random: MersenneTwister, randn
import WannierNLQG.Core: validate_ordinary_construction_policy
import WannierNLQG.IO
import WannierNLQG.SymmetryFoundation
import WannierNLQG.Wannierization
import ..RepresentationPreparation:
    configured_num_wannier,
    construction_compatibility_quality_failure,
    effective_wannierization_mode,
    pdwf_enabled,
    reject_unsupported_wannierization_execution_modes,
    representation_source,
    symmetry_constraints_applied,
    validate_band_representation_compatibility
import ..SolverCheckpoint:
    validate_persisted_target_subspace_contract, write_wannierization_checkpoint_hdf5

# Serialize an accepted terminal state for inspection and TB reconstruction, not continuation.
function _fast_qualification_checkpoint(path, state)
    (;
        input,
        w,
        stencil,
        solved,
        conv_tol,
        z_steps,
        z_history,
        included_bands,
        final_status,
        final_stop,
        z_mix_ratio,
        symmetry,
    ) = state
    nb, nw, nk = size(w.frames)
    finite_stencil = Wannierization.WannierizationFiniteDifferenceStencil(
        permutedims(stencil.b_cartesian[:, :, 1]),
        stencil.shell_ids,
        stencil.weights,
        Matrix{Float64}(I, 3, 3),
        stencil.completeness_residual,
    )
    optimizer = Wannierization.WannierizationOptimizerState(
        :fixed,
        z_mix_ratio,
        1.0,
        0,
        solved.failed_trials,
        (NaN, NaN, NaN, NaN),
        sum(w.spreads),
        :completed,
        0,
        0,
        z_steps,
        solved.u_steps,
        1,
        1.0,
        false,
        0,
        copy(w.frames),
        copy(w.centers),
        copy(w.spreads),
        sum(w.spreads),
        z_history,
        solved.objective_history,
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
    restart = Wannierization.WannierizationRestartState(
        z_steps + solved.u_steps,
        copy(w.frames),
        nothing,
        copy(w.centers),
        copy(w.spreads),
        zeros(4, 0),
        included_bands,
        0.0,
        finite_stencil,
        optimizer,
    )
    chk = IO.WannierCHK(
        nb,
        nw,
        nk,
        input.mp_grid,
        input.kpoints,
        input.real_lattice,
        input.reciprocal_lattice,
        copy(w.centers),
        copy(w.frames),
    )
    is_sawf = symmetry isa WannierNLQGWannier.FastStarGauge
    u_opt = hasproperty(state, :u_optimizer) ? state.u_optimizer : :fletcher_reeves
    opt_suffix = u_opt === :lbfgs ? "lbfgs" : "fletcher_reeves"
    sawf_algorithm =
        is_sawf && symmetry.has_antiunitary ? "fast_magnetic_sawf_$(opt_suffix)" :
        "fast_unitary_sawf_$(opt_suffix)"
    algorithm_profile =
        is_sawf ? sawf_algorithm :
        (isempty(z_history) ? "fast_full_band_$(opt_suffix)" : "fast_smv_$(opt_suffix)")
    summary = Dict{String, String}(
        "engine" => "fast_wannier_engine_v1",
        "authoritative_hamiltonian" => "native_dft",
        "authoritative_hamiltonian_sha256" => "LEGACY_NATIVE_DFT",
        "construction_policy" => "standard",
        "construction_policy_contract" => "ordinary_construction_v2",
        "ordinary_calculation_policy_version" => "1.0",
        "requested_wannierization_mode" => is_sawf ? "symmetry_adapted" : "ordinary",
        "effective_wannierization_mode" => is_sawf ? "symmetry_adapted" : "ordinary",
        "representation_source" => is_sawf ? "provided" : "identity",
        "symmetry_constraints_applied" => is_sawf ? "true" : "false",
        "algorithm_profile" => algorithm_profile,
        "effective_algorithm_profile" => algorithm_profile,
        "smv_fletcher_reeves_two_stage_protocol" => "NOT_APPLICABLE",
        "smv_fletcher_reeves_two_stage_algorithm_contract_version" => "NOT_APPLICABLE",
        "smv_fletcher_reeves_two_stage_default_selection_reason" => "fast_opt_in_engine",
        "localization_gradient_contract" => "mv_centered_residual_unwrapped_delta_v2",
        "joint_update_contract" => "type_iv_block_gauss_seidel_v1",
        "disentanglement_limit_policy" => "standard_continue",
        "disentanglement_outer_mask_definition" => "NOT_SEALED",
        "disentanglement_frozen_mask_definition" => "NOT_SEALED",
        "z_u_stage_semantics" => "disentanglement_localization_decoupled_v1",
        "z_seal_class" => "NOT_APPLICABLE",
        "constraint_operation_scope" => "full",
        "constraint_operation_parent_indices" => "NOT_APPLICABLE",
        "stopping_reason" => final_stop,
        "has_accepted_state" => "true",
        "last_attempted_iteration" => string(z_steps + solved.u_steps),
        "last_accepted_iteration" => string(z_steps + solved.u_steps),
        "last_persisted_iteration" => string(z_steps + solved.u_steps),
        "convergence_tolerance" => string(conv_tol),
        "restart_eligible" => "false",
        "global_production_eligible" => "false",
        "restart_input_definition_status" => "NOT_RECORDED",
        "localization_algorithm" => is_sawf ? sawf_algorithm : "fast_full_band_$(opt_suffix)",
        "history_scope" => "accepted_objectives_in_optimizer_only",
        "qualification_scope" => "full_parent",
        "target_authority" => "NOT_APPLICABLE",
        "parent_audit_policy" => "legacy_hard_gate",
        "target_subspace_contract_definition" => "NOT_RECORDED",
        "target_leakage_semantics" => "NOT_APPLICABLE",
        "target_leakage_formula_definition" => "NOT_RECORDED",
        "target_leakage_threshold" => "NOT_APPLICABLE",
    )
    if hasproperty(state, :window_sewing_diagnostic) && state.window_sewing_diagnostic !== nothing
        diag = state.window_sewing_diagnostic
        summary["window_sewing_cleaned"] = string(diag.cleaned)
        summary["window_sewing_max_raw_unitarity_error"] = string(diag.max_raw_unitarity_error)
        summary["window_sewing_max_cross_leakage"] = string(diag.max_cross_leakage)
        summary["window_sewing_max_cleaned_unitarity_error"] =
            string(diag.max_cleaned_unitarity_error)
    end
    if hasproperty(state, :pdwf_resolved) && state.pdwf_resolved !== nothing
        pdwf = state.pdwf_resolved
        res = pdwf.resolution
        outer_bm = BitMatrix(hcat(pdwf.outer_masks...))
        frozen_bm = BitMatrix(hcat(pdwf.frozen_masks...))
        summary["pdwf_enabled"] = "true"
        summary["pdwf_threshold_mode"] = String(res.mode)
        summary["pdwf_dis_proj_min"] =
            res.dis_proj_min === nothing ? "NONE" : repr(res.dis_proj_min)
        summary["pdwf_dis_proj_max"] =
            res.dis_proj_max === nothing ? "NONE" : repr(res.dis_proj_max)
        summary["pdwf_otsu_num_bins"] = string(res.otsu_num_bins)
        summary["pdwf_otsu_occupied_bins"] = string(res.otsu_occupied_bins)
        summary["pdwf_otsu_class_mode"] = String(res.otsu_class_mode)
        summary["pdwf_otsu_between_class_variance"] =
            isfinite(res.otsu_between_class_variance) ? repr(res.otsu_between_class_variance) :
            "NOT_APPLICABLE"
        summary["pdwf_band_block_label_expansion_disabled"] = "true"
        summary["pdwf_diagnostics_json"] = pdwf.diagnostics_json
        summary["disentanglement_outer_mask_definition"] =
            SymmetryFoundation.qualification_mask_definition(outer_bm)
        summary["disentanglement_frozen_mask_definition"] =
            SymmetryFoundation.qualification_mask_definition(frozen_bm)
    end
    merge!(
        summary,
        Wannierization.wannierization_eligibility_summary(
            Wannierization.WannierizationEligibility(
                false,
                false,
                false,
                "NOT_EVALUATED",
                true,
                false,
                ["FAST_ENGINE_TERMINAL_STATE"],
                String[],
                ["INDEPENDENT_SCIENTIFIC_QUALIFICATION"],
                String[],
            ),
        ),
    )
    result = Wannierization.WannierizationResult(
        final_status,
        copy(w.frames),
        copy(w.centers),
        copy(w.spreads),
        Wannierization.WannierizationIteration[],
        Wannierization.WannierizationDiagnostic[],
        summary,
        chk,
        path,
        restart,
        Wannierization.WannierizationArtifacts(),
        nothing,
    )
    write_wannierization_checkpoint_hdf5(path, result)
    return path
end

# Build deterministic complex Gaussian projections when initialization=:random has no AMN.
function _fast_resolve_config_amn(
    config::Wannierization.WannierizationConfig,
    nb::Int,
    nw::Int,
    nk::Int;
    amn = nothing,
    paw_scdm_input = nothing,
)
    if paw_scdm_input !== nothing
        frames = paw_scdm_input.frames
        size(frames) == (nb, nw, nk) || throw(
            ArgumentError(
                "SCDM_INPUT_PRECONDITION: frame dimensions $(size(frames)) disagree with $((nb, nw, nk))",
            ),
        )
        all(isfinite, frames) ||
            throw(ArgumentError("SCDM_INPUT_PRECONDITION: frames contain non-finite values"))
        return IO.WannierAMN(nb, nk, nw, Array{ComplexF64, 3}(frames))
    end
    if amn !== nothing
        amn isa IO.WannierAMN && return amn
        size(amn) == (nb, nw, nk) ||
            throw(ArgumentError("AMN dimensions $(size(amn)) disagree with $((nb, nw, nk))"))
        return IO.WannierAMN(nb, nk, nw, Array{ComplexF64, 3}(amn))
    end
    rng = MersenneTwister(config.solver.random_seed)
    data = complex.(randn(rng, nb, nw, nk), randn(rng, nb, nw, nk))
    return IO.WannierAMN(nb, nk, nw, data)
end

# Measure maximum frozen-state subspace embedding residual across the authoritative frozen indices.
function _fast_config_frozen_residual(
    frames::Array{ComplexF64, 3},
    frozen_indices::AbstractVector{<:AbstractVector{Int}},
)
    nb, nw, nk = size(frames)
    length(frozen_indices) == nk || throw(
        ArgumentError("frozen_indices k-point count $(length(frozen_indices)) disagrees with $nk"),
    )
    max_residual = 0.0
    for k in 1:nk
        frozen = frozen_indices[k]
        isempty(frozen) && continue
        v = @view frames[:, :, k]
        for b in frozen
            # Exact frozen-state projector residual ||(I - V_k V_k') e_b||_2 without sqrt(eps) loss.
            proj_col = v * conj.(@view(v[b, :]))
            proj_col[b] -= 1.0
            max_residual = max(max_residual, sqrt(sum(abs2, proj_col)))
        end
    end
    return max_residual
end

# Populate iteration records from disentanglement and localization objective histories.
function _fast_iteration_history(
    z_history::Vector{Float64},
    u_history::Vector{Float64},
    covariance_error::Float64,
)
    records = Wannierization.WannierizationIteration[]
    step = 0
    for value in z_history
        isfinite(value) || continue
        step += 1
        push!(records, Wannierization.WannierizationIteration(step, value, 0.0, covariance_error))
    end
    for value in u_history
        isfinite(value) || continue
        step += 1
        push!(records, Wannierization.WannierizationIteration(step, value, 0.0, covariance_error))
    end
    return records
end

# Construct a fail-closed terminal failure result without entering the solver.
function _fast_failed_result(
    status::Wannierization.WannierizationStatus,
    diagnostics::Vector{Wannierization.WannierizationDiagnostic},
    summary::Dict{String, String},
)
    return Wannierization.WannierizationResult(
        status,
        zeros(ComplexF64, 0, 0, 0),
        zeros(Float64, 0, 3),
        Float64[],
        Wannierization.WannierizationIteration[],
        diagnostics,
        summary,
        nothing,
        nothing,
        nothing,
        Wannierization.WannierizationArtifacts(),
        nothing,
    )
end

# Validate PAW-SCDM seed preconditions against the active representation before solving.
function _validate_fast_paw_scdm_input(
    paw_scdm_input,
    representation::SymmetryFoundation.BandRepresentation,
    nb::Int,
    nw::Int,
    nk::Int,
)
    reason = nothing
    if size(paw_scdm_input.frames) != (nb, nw, nk)
        reason = "SCDM_INPUT_PRECONDITION: frame dimensions $(size(paw_scdm_input.frames)) disagree with $((nb, nw, nk))"
    elseif !all(isfinite, paw_scdm_input.frames)
        reason = "SCDM_INPUT_PRECONDITION: frames contain non-finite values"
    elseif size(paw_scdm_input.projectors) != (nb, nb, nk) ||
           !all(isfinite, paw_scdm_input.projectors)
        reason = "SCDM_INPUT_PRECONDITION: projector dimensions or finiteness invalid"
    elseif paw_scdm_input.spinor != representation.spinor
        reason = "SCDM_INPUT_PRECONDITION: spinor flag disagrees with BandRepresentation"
    elseif paw_scdm_input.mp_grid != representation.mp_grid
        reason = "SCDM_INPUT_PRECONDITION: mp_grid disagrees with BandRepresentation"
    elseif size(paw_scdm_input.kpoints_fractional) != size(representation.kpoints_fractional) ||
           maximum(
        abs,
        paw_scdm_input.kpoints_fractional .- representation.kpoints_fractional;
        init = 0.0,
    ) > 1.0e-8
        reason = "SCDM_INPUT_PRECONDITION: k-point coordinates disagree with BandRepresentation"
    else
        expected_authority = get(representation.conventions, "authoritative_hamiltonian", nothing)
        expected_definition =
            get(representation.conventions, "authoritative_hamiltonian_sha256", nothing)
        recorded_source_definition =
            get(paw_scdm_input.source_identity, "authoritative_hamiltonian_definition", "")
        if isempty(recorded_source_definition) ||
           recorded_source_definition == "MISSING" ||
           recorded_source_definition != paw_scdm_input.authoritative_hamiltonian_definition
            reason = "SCDM_INPUT_PRECONDITION: source authority definition provenance differs from PAW-SCDM artifact"
        elseif expected_authority !== nothing &&
               paw_scdm_input.authoritative_hamiltonian != expected_authority
            reason = "SCDM_INPUT_PRECONDITION: authoritative Hamiltonian disagrees with BandRepresentation"
        elseif expected_definition !== nothing &&
               expected_definition != "LEGACY_NATIVE_DFT" &&
               paw_scdm_input.authoritative_hamiltonian_definition != expected_definition
            reason = "SCDM_INPUT_PRECONDITION: authoritative Hamiltonian definition disagrees with BandRepresentation"
        else
            max_proj_err = 0.0
            for k in 1:nk
                frame = @view paw_scdm_input.frames[:, :, k]
                err = maximum(abs, paw_scdm_input.projectors[:, :, k] .- frame * frame'; init = 0.0)
                max_proj_err = max(max_proj_err, err)
            end
            if max_proj_err > 1.0e-6
                reason = "SCDM_INPUT_PRECONDITION: stored projectors disagree with frames * frames' (max_err=$(max_proj_err))"
            end
        end
    end
    return reason
end

# Polar-retract full-rank sewing matrices into a local copy solely for warned continuation.
function _fast_polar_sewing_copy(representation::SymmetryFoundation.BandRepresentation)
    sewing = copy(representation.sewing_matrices)
    for k in axes(sewing, 4), op in axes(sewing, 3)
        block = @view sewing[:, :, op, k]
        factor = svd(block)
        if !isempty(factor.S) && minimum(factor.S) > 1.0e-8 && all(isfinite, factor.S)
            sewing[:, :, op, k] .= factor.U * factor.Vt
        end
    end
    return SymmetryFoundation.BandRepresentation(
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
        sewing,
        representation.band_block_labels,
        representation.irreducible_indices,
        representation.full_to_irreducible,
        representation.full_to_operation;
        conventions = representation.conventions,
        input_sha256 = representation.input_sha256,
        input_definitions = representation.input_definitions,
        copy_arrays = false,
    )
end

# Resolve finalized PDWF masks from raw pre-Lowdin AMN with exact input binding.
function resolve_pdwf_config_windows(
    config::Wannierization.WannierizationConfig,
    eig::IO.WannierEIG,
    raw_amn,
)
    nw = configured_num_wannier(config)
    raw_amn_data = raw_amn isa IO.WannierAMN ? raw_amn.data : raw_amn
    resolved = WannierNLQGWannier.resolve_pdwf_windows(
        eig,
        nw,
        config.input.outer_min_ev,
        config.input.outer_max_ev,
        config.input.frozen_min_ev,
        config.input.frozen_max_ev,
        raw_amn_data;
        frozen_states = config.input.frozen_states,
        dis_proj_min = config.input.dis_proj_min,
        dis_proj_max = config.input.dis_proj_max,
        dis_proj_auto = config.input.dis_proj_auto,
    )
    input_binding = (;
        num_wannier = nw,
        outer_min_ev = config.input.outer_min_ev,
        outer_max_ev = config.input.outer_max_ev,
        frozen_min_ev = config.input.frozen_min_ev,
        frozen_max_ev = config.input.frozen_max_ev,
        frozen_states = collect(Tuple{Int, Int}, config.input.frozen_states),
        dis_proj_min = config.input.dis_proj_min,
        dis_proj_max = config.input.dis_proj_max,
        dis_proj_auto = config.input.dis_proj_auto,
        eig_data = copy(Float64.(eig.data)),
        raw_amn_data = copy(ComplexF64.(raw_amn_data)),
    )
    return merge(resolved, (; input_binding))
end

# Verify that a caller-supplied precomputed PDWF resolution matches the current inputs exactly.
function _validate_pdwf_resolution_binding(
    pdwf_resolved,
    config::Wannierization.WannierizationConfig,
    eig::IO.WannierEIG,
    raw_amn_check,
)
    hasproperty(pdwf_resolved, :input_binding) || throw(
        ArgumentError(
            "PDWF_PRECOMPUTED_INPUT_MISMATCH: precomputed pdwf_resolved lacks an input binding",
        ),
    )
    b = pdwf_resolved.input_binding
    nw = configured_num_wannier(config)
    b.num_wannier == nw &&
    isequal(b.outer_min_ev, config.input.outer_min_ev) &&
    isequal(b.outer_max_ev, config.input.outer_max_ev) &&
    isequal(b.frozen_min_ev, config.input.frozen_min_ev) &&
    isequal(b.frozen_max_ev, config.input.frozen_max_ev) &&
    b.frozen_states == collect(Tuple{Int, Int}, config.input.frozen_states) &&
    isequal(b.dis_proj_min, config.input.dis_proj_min) &&
    isequal(b.dis_proj_max, config.input.dis_proj_max) &&
    b.dis_proj_auto === config.input.dis_proj_auto &&
    isequal(b.eig_data, Float64.(eig.data)) || throw(
        ArgumentError(
            "PDWF_PRECOMPUTED_INPUT_MISMATCH: precomputed pdwf_resolved does not match active config or EIG",
        ),
    )
    raw_amn_check !== nothing || throw(
        ArgumentError(
            "PROJECTABILITY_INPUT_PRECONDITION: precomputed pdwf_resolved requires active raw AMN for binding verification",
        ),
    )
    raw_arr = raw_amn_check isa IO.WannierAMN ? raw_amn_check.data : raw_amn_check
    isequal(b.raw_amn_data, ComplexF64.(raw_arr)) || throw(
        ArgumentError(
            "PDWF_PRECOMPUTED_INPUT_MISMATCH: precomputed pdwf_resolved does not match active raw AMN",
        ),
    )
    return nothing
end

# Execute the promoted WannierNLQGWannier engine for a validated WannierizationConfig.
function solve_wannierization_config(
    config::Wannierization.WannierizationConfig,
    representation::SymmetryFoundation.BandRepresentation,
    eig::IO.WannierEIG,
    mmn::IO.WannierMMN,
    plan::SymmetryFoundation.WannierSymmetryPlan;
    amn = nothing,
    raw_amn = nothing,
    compatibility_report = nothing,
    paw_scdm_input = nothing,
    clean_window_sewing::Bool = false,
    window_sewing_clean_tolerance::Real = 1.0e-4,
    pdwf_resolved = nothing,
)
    reject_unsupported_wannierization_execution_modes(config)
    validate_ordinary_construction_policy(config.input.construction_policy)
    if representation.schema_version == "1.0" && all(
        key -> haskey(representation.conventions, key),
        (
            "requested_wannierization_mode",
            "effective_wannierization_mode",
            "representation_source",
            "symmetry_constraints_applied",
        ),
    )
        SymmetryFoundation.validate_public_band_representation_contract(representation)
    end
    nb, nk = size(eig.data)
    nw = configured_num_wannier(config)
    mode = effective_wannierization_mode(config)
    is_sawf = mode == :symmetry_adapted
    sc = config.solver.stage_controls
    diagnostics = Wannierization.WannierizationDiagnostic[]
    summary = Dict{String, String}(
        "engine" => "fast_wannier_engine_v1",
        "schema_version" => representation.schema_version,
        "optimizer_schedule" => String(config.solver.acceleration.schedule),
        "construction_policy" => String(config.input.construction_policy),
        "construction_policy_contract" => "ordinary_construction_v2",
        "ordinary_calculation_policy_version" => "1.0",
        "compatibility_policy_requested" => String(config.input.compatibility_policy),
        "compatibility_policy_effective" => String(config.input.compatibility_policy),
        "requested_wannierization_mode" => String(config.input.wannierization_mode),
        "effective_wannierization_mode" => String(mode),
        "representation_source" => String(representation_source(config)),
        "symmetry_constraints_applied" =>
            string(symmetry_constraints_applied(config, representation)),
        "covariance_applicability" => is_sawf ? "APPLICABLE" : "NOT_APPLICABLE",
        "covariance_qualification" => "STANDARD",
        "quality_review_status" => "NO_REPORTED_WARNING",
        "solver_dis_num_iter" => string(sc.dis_num_iter),
        "solver_dis_conv_tol" => string(sc.dis_conv_tol),
        "solver_dis_conv_window" => string(sc.dis_conv_window),
        "solver_num_iter" => string(sc.num_iter),
        "solver_conv_tol" => string(sc.conv_tol),
        "solver_conv_window" => string(sc.conv_window),
        "convergence_tolerance" => string(sc.conv_tol),
        "smv_fletcher_reeves_two_stage_protocol" => "NOT_APPLICABLE",
        "smv_fletcher_reeves_two_stage_algorithm_contract_version" => "NOT_APPLICABLE",
        "smv_fletcher_reeves_two_stage_default_selection_reason" => "fast_wannier_engine_default",
        "localization_gradient_contract" => "mv_centered_residual_unwrapped_delta_v2",
        "joint_update_contract" => "type_iv_block_gauss_seidel_v1",
        "disentanglement_limit_policy" =>
            String(config.solver.acceleration.disentanglement_limit_policy),
        "z_u_stage_semantics" => "disentanglement_localization_decoupled_v1",
        "history_scope" => "accepted_objectives_in_optimizer_only",
        "spread_metric" => "full_3d",
        "restart_eligible" => "false",
        "global_production_eligible" => "false",
        "restart_input_definition_status" => "NOT_RECORDED",
        "qualification_scope" => "full_parent",
        "target_authority" => "NOT_APPLICABLE",
        "parent_audit_policy" => "legacy_hard_gate",
        "target_subspace_contract_definition" => "NOT_RECORDED",
        "target_leakage_semantics" => "NOT_APPLICABLE",
        "target_leakage_formula_definition" => "NOT_RECORDED",
        "target_leakage_threshold" => "NOT_APPLICABLE",
        "disentanglement_outer_mask_definition" => "NOT_SEALED",
        "disentanglement_frozen_mask_definition" => "NOT_SEALED",
    )
    for key in (
        "authoritative_hamiltonian",
        "authoritative_hamiltonian_sha256",
        "qualification_scope",
        "target_authority",
        "parent_audit_policy",
        "auxiliary_parent_qualification",
        "target_subspace_contract_definition",
        "target_leakage_semantics",
        "target_leakage_formula_definition",
        "target_leakage_threshold",
        "wavefunction_gauge_backend",
        "wavefunction_gauge_hdf5_sha256",
    )
        haskey(representation.conventions, key) && (summary[key] = representation.conventions[key])
    end
    for key in ("outer_mask_definition", "frozen_mask_definition")
        haskey(representation.conventions, key) &&
            (summary["disentanglement_" * key] = representation.conventions[key])
    end
    summary["authoritative_hamiltonian"] = get(summary, "authoritative_hamiltonian", "native_dft")
    summary["authoritative_hamiltonian_sha256"] =
        get(summary, "authoritative_hamiltonian_sha256", "LEGACY_NATIVE_DFT")
    if get(representation.conventions, "qualification_scope", "") == "target_subspace"
        validate_persisted_target_subspace_contract(summary; require_mask_definitions = false)
    end

    is_pdwf = pdwf_enabled(config)
    effective_pdwf = pdwf_resolved
    if is_pdwf
        amn !== nothing || throw(
            ArgumentError(
                "PROJECTABILITY_INPUT_PRECONDITION: projectability disentanglement requires an explicit solver AMN",
            ),
        )
        raw_amn_source = raw_amn !== nothing ? raw_amn : amn
        if effective_pdwf === nothing
            effective_pdwf = resolve_pdwf_config_windows(config, eig, raw_amn_source)
        else
            _validate_pdwf_resolution_binding(effective_pdwf, config, eig, raw_amn_source)
        end
        res = effective_pdwf.resolution
        outer_bm = BitMatrix(hcat(effective_pdwf.outer_masks...))
        frozen_bm = BitMatrix(hcat(effective_pdwf.frozen_masks...))
        outer_def = SymmetryFoundation.qualification_mask_definition(outer_bm)
        frozen_def = SymmetryFoundation.qualification_mask_definition(frozen_bm)
        summary["pdwf_enabled"] = "true"
        summary["pdwf_threshold_mode"] = String(res.mode)
        summary["pdwf_dis_proj_min"] =
            res.dis_proj_min === nothing ? "NONE" : repr(res.dis_proj_min)
        summary["pdwf_dis_proj_max"] =
            res.dis_proj_max === nothing ? "NONE" : repr(res.dis_proj_max)
        summary["pdwf_otsu_num_bins"] = string(res.otsu_num_bins)
        summary["pdwf_otsu_occupied_bins"] = string(res.otsu_occupied_bins)
        summary["pdwf_otsu_class_mode"] = String(res.otsu_class_mode)
        summary["pdwf_otsu_between_class_variance"] =
            isfinite(res.otsu_between_class_variance) ? repr(res.otsu_between_class_variance) :
            "NOT_APPLICABLE"
        summary["pdwf_band_block_label_expansion_disabled"] = "true"
        summary["pdwf_diagnostics_json"] = effective_pdwf.diagnostics_json
        summary["disentanglement_outer_mask_definition"] = outer_def
        summary["disentanglement_frozen_mask_definition"] = frozen_def
        if is_sawf
            # Always re-verify representation closure directly against the active
            # (representation, plan, finalized PDWF masks) so an unbound or stale
            # caller-supplied compatibility_report cannot bypass closure; also retain
            # any failure already detected in a caller-supplied parent-group report.
            live_report = validate_band_representation_compatibility(
                representation,
                plan;
                outer_mask = effective_pdwf.outer_masks,
                frozen_mask = effective_pdwf.frozen_masks,
                tolerance = config.input.representation_tolerance,
            )
            if compatibility_report === nothing
                compatibility_report = live_report
            elseif !live_report.passed
                compatibility_report = live_report
            end
        end
    end

    warn_compat_continue = false
    if compatibility_report !== nothing
        effective_policy = config.input.compatibility_policy
        for diagnostic in compatibility_report.diagnostics
            if !is_pdwf &&
               effective_policy != :strict &&
               construction_compatibility_quality_failure(diagnostic)
                push!(
                    diagnostics,
                    Wannierization.WannierizationDiagnostic(
                        diagnostic.code,
                        diagnostic.severity,
                        diagnostic.message;
                        context = merge(
                            copy(diagnostic.context),
                            Dict(
                                "stage" => "representation_compatibility",
                                "gate_result" => "FAIL",
                                "action" => "CONTINUE_STANDARD",
                            ),
                        ),
                    ),
                )
            else
                push!(diagnostics, diagnostic)
            end
        end
        structural_failure = any(
            d -> d.severity == :error && !construction_compatibility_quality_failure(d),
            compatibility_report.diagnostics,
        )
        if is_pdwf && is_sawf
            if compatibility_report.passed !== true
                summary["pdwf_sawf_closure_status"] = "FAILED"
                summary["compatibility_admission"] = "REJECTED_PDWF_SAWF_CLOSURE"
                summary["failure_class"] = "REPRESENTATION_A"
                push!(
                    diagnostics,
                    Wannierization.WannierizationDiagnostic(
                        :PDWF_SAWF_CLOSURE_FAILED,
                        :error,
                        "PDWF outer/frozen masks failed SAWF representation closure validation (report.passed === false); band_block_labels auto-expansion is disabled for PDWF masks.";
                        context = Dict(
                            "wannierization_mode" => String(config.input.wannierization_mode),
                            "effective_wannierization_mode" => String(mode),
                            "compatibility_policy" => String(effective_policy),
                        ),
                    ),
                )
                return _fast_failed_result(
                    Wannierization.REPRESENTATION_INCOMPATIBLE,
                    diagnostics,
                    summary,
                )
            end
            summary["pdwf_sawf_closure_status"] = "PASSED"
        elseif !compatibility_report.passed && (structural_failure || effective_policy == :strict)
            effective_policy == :strict && (summary["compatibility_admission"] = "REJECTED_STRICT")
            summary["failure_class"] = "REPRESENTATION_A"
            if effective_policy == :strict
                diagnostics = Wannierization.WannierizationDiagnostic[
                    Wannierization.WannierizationDiagnostic(
                        d.code,
                        d.severity,
                        d.message;
                        context = merge(
                            copy(d.context),
                            Dict("compatibility_admission" => "REJECTED_STRICT"),
                        ),
                    ) for d in diagnostics
                ]
            end
            return _fast_failed_result(
                Wannierization.REPRESENTATION_INCOMPATIBLE,
                diagnostics,
                summary,
            )
        elseif !compatibility_report.passed
            warn_compat_continue = true
            summary["construction_quality_failed"] = "true"
            summary["quality_review_status"] = "RECOMMENDED"
            push!(
                diagnostics,
                Wannierization.WannierizationDiagnostic(
                    :REPRESENTATION_POLICY_CONTINUATION,
                    :warning,
                    "report-only representation incompatibility did not stop the non-strict run";
                    context = Dict("policy" => String(effective_policy)),
                ),
            )
        end
    end

    if paw_scdm_input !== nothing
        scdm_reason = _validate_fast_paw_scdm_input(paw_scdm_input, representation, nb, nw, nk)
        if scdm_reason !== nothing
            summary["paw_scdm_input_precondition"] = "FAIL"
            push!(
                diagnostics,
                Wannierization.WannierizationDiagnostic(
                    :SCDM_INPUT_PRECONDITION,
                    :error,
                    scdm_reason,
                ),
            )
            return _fast_failed_result(Wannierization.INVALID_INPUT, diagnostics, summary)
        end
    end
    amn_obj = _fast_resolve_config_amn(config, nb, nw, nk; amn, paw_scdm_input)
    if paw_scdm_input !== nothing
        summary["paw_scdm_input_precondition"] = "PASS"
        summary["paw_scdm_minimum_rank"] = string(minimum(paw_scdm_input.ranks; init = nw))
        summary["paw_scdm_authority_usage"] = "input_provenance_only"
        scdm_frozen_indices = WannierNLQGWannier._fast_frozen_indices(
            eig,
            config.input.frozen_min_ev,
            config.input.frozen_max_ev;
            frozen_states = config.input.frozen_states,
            band_block_labels = representation.band_block_labels,
        )
        summary["initializer_frozen_projector_residual"] = string(
            _fast_config_frozen_residual(
                Array{ComplexF64, 3}(paw_scdm_input.frames),
                scdm_frozen_indices,
            ),
        )
        summary["localization_reference"] = amn === nothing ? "initializer_fallback" : "raw_amn"
    end

    fast_input = WannierNLQGWannier.FastWannierInput(
        nb,
        nw,
        representation.mp_grid,
        is_sawf,
        sc.num_iter,
        sc.conv_tol,
        sc.conv_window == 0 ? -1 : sc.conv_window,
        sc.dis_num_iter,
        sc.dis_conv_tol,
        sc.dis_conv_window == 0 ? typemax(Int) : sc.dis_conv_window,
        config.input.outer_min_ev,
        config.input.outer_max_ev,
        config.input.frozen_min_ev,
        config.input.frozen_max_ev,
        Float64(config.solver.z_mix_ratio),
        copy(representation.real_lattice),
        copy(representation.reciprocal_lattice),
        copy(representation.kpoints_fractional),
    )

    compat_floor =
        compatibility_report === nothing ? 1.0e-3 :
        max(
            1.0e-3,
            2.0 * Float64(compatibility_report.maximum_required_block_unitarity_residual),
            2.0 * maximum(Float64.(compatibility_report.maximum_group_law_residuals); init = 0.0),
        )
    sym_tol =
        warn_compat_continue ? max(Float64(config.input.representation_tolerance), compat_floor) :
        max(Float64(config.input.representation_tolerance), 1.0e-8)
    cov_tol =
        warn_compat_continue ? max(10.0, sym_tol) :
        max(Float64(config.input.representation_tolerance), 1.0e-9)
    strict_trim_skew = (config.input.compatibility_policy == :strict) && !warn_compat_continue

    solver_representation =
        is_sawf && warn_compat_continue && compat_floor > 1.0e-3 ?
        _fast_polar_sewing_copy(representation) : representation
    effective_clean_sewing = clean_window_sewing || (warn_compat_continue && compat_floor <= 1.0e-3)
    effective_clean_tol =
        warn_compat_continue && compat_floor <= 1.0e-3 ?
        min(1.0e-3, max(Float64(window_sewing_clean_tolerance), compat_floor)) :
        Float64(window_sewing_clean_tolerance)

    fast = WannierNLQGWannier.solve_wannier_functions_fast(
        fast_input,
        eig,
        mmn,
        amn_obj;
        output_dir = nothing,
        purpose = :performance,
        band_representation = is_sawf ? solver_representation : nothing,
        symmetry_plan = is_sawf ? plan : nothing,
        projection_basis = is_sawf ? config.input.projection_basis : nothing,
        frozen_states = is_pdwf ? Tuple{Int, Int}[] : config.input.frozen_states,
        band_block_labels = is_pdwf ? nothing : representation.band_block_labels,
        precomputed_windows = is_pdwf ? effective_pdwf : nothing,
        disentanglement_limit_policy = config.solver.acceleration.disentanglement_limit_policy,
        u_optimizer = config.solver.acceleration.u_optimizer,
        lbfgs_memory = config.solver.acceleration.lbfgs_memory,
        symmetry_tolerance = sym_tol,
        covariance_tolerance = cov_tol,
        clean_window_sewing = effective_clean_sewing,
        window_sewing_clean_tolerance = effective_clean_tol,
        strict_trim_skew,
        strict_stencil = false,
        compute_tb = false,
        write_model_h5 = false,
        write_summary_json = false,
    )

    has_antiunitary = is_sawf && any(op -> op.antiunitary, representation.operations)
    u_opt = config.solver.acceleration.u_optimizer
    opt_suffix = u_opt === :lbfgs ? "lbfgs" : "fletcher_reeves"
    sawf_algorithm =
        has_antiunitary ? "fast_magnetic_sawf_$(opt_suffix)" : "fast_unitary_sawf_$(opt_suffix)"
    algorithm_profile =
        is_sawf ? sawf_algorithm :
        (
            isempty(fast.disentanglement_objective_history) ? "fast_full_band_$(opt_suffix)" :
            "fast_smv_$(opt_suffix)"
        )
    summary["algorithm_profile"] = algorithm_profile
    summary["effective_algorithm_profile"] = algorithm_profile
    summary["disentanglement_algorithm"] = is_sawf ? "fast_sawf_smv" : "fast_smv"
    summary["localization_algorithm"] = is_sawf ? sawf_algorithm : "fast_full_band_$(opt_suffix)"

    has_accepted =
        !(
            fast.status in
            (Wannierization.LOCALIZATION_FAILED, Wannierization.SINGULAR_LOCALIZATION)
        ) &&
        all(isfinite, fast.v_matrix) &&
        all(isfinite, fast.centers) &&
        all(isfinite, fast.spreads)
    total_steps = fast.z_steps + fast.u_steps
    cov_residual = is_sawf ? fast.max_frame_covariance_error : 0.0
    frozen_residual =
        has_accepted ? _fast_config_frozen_residual(fast.v_matrix, fast.frozen_indices) : Inf
    strict_hold_stopped = fast.disentanglement_strict_hold

    summary["optimizer_phase"] = strict_hold_stopped ? "disentanglement" : "completed"
    summary["disentanglement_steps"] = string(fast.z_steps)
    summary["localization_steps"] = string(fast.u_steps)
    summary["disentanglement_convergence"] =
        sc.dis_num_iter == 0 ? "SKIPPED_ZERO_STEPS" :
        strict_hold_stopped ? "NONCONVERGED_RETAINED" :
        (fast.z_converged ? "CONVERGED" : "MAX_ITERATIONS")
    summary["localization_convergence"] =
        strict_hold_stopped ? "NOT_RUN" :
        sc.num_iter == 0 ? "SKIPPED_ZERO_STEPS" :
        (
            fast.status == Wannierization.COMPLETED ||
            fast.stop == "DISENTANGLEMENT_MAX_ITERATIONS_LOCALIZATION_CONVERGED" ? "CONVERGED" :
            string(fast.status)
        )
    if strict_hold_stopped
        summary["localization_qualification"] = "NOT_RUN"
        push!(
            diagnostics,
            Wannierization.WannierizationDiagnostic(
                :DISENTANGLEMENT_MAX_STEPS_STRICT_HOLD,
                :warning,
                "disentanglement reached its step limit under strict_hold; localization stage was not run";
                context = Dict(
                    "z_steps" => string(fast.z_steps),
                    "u_steps" => "0",
                    "disentanglement_limit_policy" => "strict_hold",
                ),
            ),
        )
    end
    summary["z_seal_class"] =
        sc.dis_num_iter == 0 ? "NOT_APPLICABLE" :
        strict_hold_stopped ? "NONCONVERGED_RETAINED" :
        (fast.z_converged ? "CONVERGED" : "MAX_ITERATIONS")
    summary["stopping_reason"] = fast.stop
    summary["has_accepted_state"] = string(has_accepted)
    summary["model_qualification"] = has_accepted ? "COMPUTATION_READY" : "NOT_EVALUATED"
    summary["last_attempted_iteration"] = string(total_steps)
    summary["last_accepted_iteration"] = string(has_accepted ? total_steps : -1)
    summary["last_persisted_iteration"] = string(has_accepted ? total_steps : -1)
    summary["hard_gate_isometry"] = string(fast.max_isometry_error)
    summary["hard_gate_frozen"] = string(frozen_residual)
    summary["hard_gate_covariance"] = string(cov_residual)
    summary["hard_gate_target_symmetry"] = string(cov_residual)
    if fast.stencil.completeness_residual > 1.0e-10
        push!(
            diagnostics,
            Wannierization.WannierizationDiagnostic(
                :MMN_STENCIL_COMPLETENESS_FAILED,
                :error,
                "MMN finite-difference stencil completeness residual $(fast.stencil.completeness_residual) exceeds 1.0e-10; continuing under standard construction policy";
                context = Dict(
                    "gate_result" => "FAIL",
                    "action" => "CONTINUE_STANDARD",
                    "stage" => "finite_difference_stencil",
                    "value" => string(fast.stencil.completeness_residual),
                    "threshold" => "1.0e-10",
                ),
            ),
        )
        summary["construction_quality_failed"] = "true"
        summary["quality_review_status"] = "RECOMMENDED"
    end
    if fast.window_sewing_diagnostic !== nothing
        summary["window_sewing_cleaned"] = string(fast.window_sewing_diagnostic.cleaned)
        summary["window_sewing_max_raw_unitarity_error"] =
            string(fast.window_sewing_diagnostic.max_raw_unitarity_error)
        summary["window_sewing_max_cross_leakage"] =
            string(fast.window_sewing_diagnostic.max_cross_leakage)
        summary["window_sewing_max_cleaned_unitarity_error"] =
            string(fast.window_sewing_diagnostic.max_cleaned_unitarity_error)
    end

    finite_stencil = Wannierization.WannierizationFiniteDifferenceStencil(
        permutedims(fast.stencil.b_cartesian[:, :, 1]),
        fast.stencil.shell_ids,
        fast.stencil.weights,
        Matrix{Float64}(I, 3, 3),
        fast.stencil.completeness_residual,
    )
    internal_v = fast.v_matrix
    internal_centers = fast.centers
    internal_spreads = fast.spreads
    optimizer = Wannierization.WannierizationOptimizerState(
        :fixed,
        Float64(config.solver.z_mix_ratio),
        1.0,
        0,
        fast.failed_trials,
        (NaN, NaN, NaN, NaN),
        has_accepted ? sum(internal_spreads) : Inf,
        strict_hold_stopped ? :disentanglement : :completed,
        0,
        0,
        fast.z_steps,
        fast.u_steps,
        1,
        1.0,
        false,
        0,
        internal_v,
        internal_centers,
        internal_spreads,
        has_accepted ? sum(internal_spreads) : Inf,
        copy(fast.disentanglement_objective_history),
        copy(fast.localization_objective_history),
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
    fixed_frames = has_accepted ? internal_v : nothing
    fixed_projectors = if has_accepted
        proj = Array{ComplexF64, 3}(undef, nb, nb, nk)
        for k in 1:nk
            v = @view internal_v[:, :, k]
            mul!(@view(proj[:, :, k]), v, v')
        end
        proj
    else
        nothing
    end
    restart =
        has_accepted ?
        Wannierization.WannierizationRestartState(
            total_steps,
            internal_v,
            nothing,
            internal_centers,
            internal_spreads,
            zeros(4, 0),
            copy(fast.included_bands),
            fast.timings_ms.total_ms / 1000.0,
            finite_stencil,
            optimizer,
            fixed_projectors,
            fixed_frames,
            nothing,
            nothing,
        ) : nothing
    chk =
        has_accepted ?
        IO.WannierCHK(
            nb,
            nw,
            nk,
            representation.mp_grid,
            representation.kpoints_fractional,
            representation.real_lattice,
            representation.reciprocal_lattice,
            internal_centers,
            internal_v,
        ) : nothing
    history = _fast_iteration_history(
        fast.disentanglement_objective_history,
        fast.localization_objective_history,
        isfinite(cov_residual) ? cov_residual : 0.0,
    )
    return Wannierization.WannierizationResult(
        fast.status,
        copy(internal_v),
        copy(internal_centers),
        copy(internal_spreads),
        history,
        diagnostics,
        summary,
        chk,
        nothing,
        restart,
        Wannierization.WannierizationArtifacts(),
        nothing,
    )
end

# Supply the current accepted-state checkpoint writer only through the host facade.
function construct_wannier_functions_fast(; keywords...)
    return WannierNLQGWannier.construct_wannier_functions_fast(;
        checkpoint_writer = _fast_qualification_checkpoint,
        keywords...,
    )
end

# Internal bridge for direct in-memory solver tests without disk workflow overhead.
const _solve_wannierization_config = solve_wannierization_config

# Promoted engine integration port.
const FAST_WANNIER_ENGINE_INTEGRATION_API =
    (:construct_wannier_functions_fast, :resolve_pdwf_config_windows, :solve_wannierization_config)
# Internal test bridge exposing the promoted config solver directly.
const FAST_WANNIER_ENGINE_TEST_API = (:_solve_wannierization_config,)

end
