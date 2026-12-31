# Compact scalar metadata for one scoped block diagnostic (retaining no large arrays).
struct _StrictScopeMeta
    source_band_count::Int
    target_band_count::Int
    required_rank::Int
    numerical_rank::Int
    rank_threshold::Float64
    sigma_min::Float64
    sigma_max::Float64
    condition_estimate::Float64
    left_unitarity_residual::Float64
    right_unitarity_residual::Float64
end

# Convert a block spectral result to compact scalar metadata.
_strict_scope_meta(diag) = _StrictScopeMeta(
    diag.source_band_count,
    diag.target_band_count,
    diag.required_rank,
    diag.numerical_rank,
    diag.rank_threshold,
    diag.sigma_min,
    diag.sigma_max,
    diag.condition_estimate,
    diag.left_unitarity_residual,
    diag.right_unitarity_residual,
)

# Compact per-(operation, source_kpoint) summary reduced in deterministic (sk, op) order.
struct _StrictOpSummary
    target_kpoint::Int
    transformed_norm_residual::Float64
    recon_amp::Float64
    state_amp::Float64
    rd_recon_amp::Float64
    rd_state_amp::Float64
    target_recon_weight::Float64
    target_state_weight::Float64
    target_rd_recon_amp::Float64
    target_rd_state_amp::Float64
    target_transformed_norm_residual::Float64
    target_left_residual::Float64
    target_right_residual::Float64
    frozen_left_residual::Float64
    frozen_right_residual::Float64
    t2c_weight::Float64
    c2t_weight::Float64
    max_bidir_weight::Float64
    t2c_amp::Float64
    c2t_amp::Float64
    block_leakage::Float64
    block_leakage_target::Int
    block_leakage_source::Int
    near_block_leakage::Float64
    near_block_target::Int
    near_block_source::Int
    far_band_coupling::Float64
    far_band_target::Int
    far_band_source::Int
    left_residual::Float64
    right_residual::Float64
    pseudo_max::Float64
    aug_max::Float64
    frozen_polar_corr::Float64
    outer_unfrozen_polar_corr::Float64
    complement_polar_corr::Float64
    energy_polar_corr::Float64
    energy_polar_label::Int
    energy_polar_start::Int
    energy_polar_stop::Int
    full_meta::_StrictScopeMeta
    outer_meta::_StrictScopeMeta
    frozen_meta::_StrictScopeMeta
    outside_meta::_StrictScopeMeta
end

# Precompute target Gram matrices, pseudo Grams, factors, G-vector indices, and norm residuals once per k-point.
function _strict_precompute_kpoint_data(
    metric::_AbstractStrictSewingMetric,
    workspace::Union{_StrictQEMetricWorkspace, _StrictVASPMetricWorkspace},
    native::NativeWavefunctionData,
    nb::Int,
    target_scope_active::Bool,
    outer_indices_by_k::Vector{Vector{Int}},
)
    nk = length(native.kpoints)
    target_indices = Vector{Dict{NTuple{3, Int}, Int}}(undef, nk)
    target_grams = Vector{Matrix{ComplexF64}}(undef, nk)
    source_pseudo_grams = Vector{Matrix{ComplexF64}}(undef, nk)
    target_gram_factors = Vector{Any}(undef, nk)
    scoped_gram_factors = target_scope_active ? Vector{Any}(undef, nk) : Any[]
    aug_tmp = Matrix{ComplexF64}(undef, nb, nb)
    native_norm_residual = 0.0
    native_norm_worst = (kpoint = 0, target_band = 0, source_band = 0)
    target_norm_residual = 0.0
    target_norm_worst = (kpoint = 0, target_band = 0, source_band = 0)
    for kpoint in 1:nk
        point = native.kpoints[kpoint]::PlaneWaveKPoint
        all(isfinite, point.coefficients) ||
            throw(ArgumentError("NONFINITE_COEFFICIENT_BLOCK: strict sewing input is non-finite"))
        target_indices[kpoint] = _strict_build_g_vector_index(point.g_vectors)
        gram = Matrix{ComplexF64}(undef, nb, nb)
        pseudo_gram = Matrix{ComplexF64}(undef, nb, nb)
        proj = metric.projectors[kpoint]::Array{ComplexF64, 3}
        _strict_metric_overlap!(
            gram,
            pseudo_gram,
            aug_tmp,
            workspace,
            point.coefficients,
            point.coefficients,
            proj,
            proj,
        )
        target_grams[kpoint] = gram
        source_pseudo_grams[kpoint] = pseudo_gram
        factor = _strict_factorize_target_gram(gram)
        target_gram_factors[kpoint] = factor
        @inbounds for col in 1:nb, row in 1:nb
            val = row == col ? abs(gram[row, col] - 1.0) : abs(gram[row, col])
            if _strict_exceeds(val, native_norm_residual)
                native_norm_residual = val
                native_norm_worst = (kpoint = kpoint, target_band = row, source_band = col)
            end
        end
        if target_scope_active
            outer_idx = outer_indices_by_k[kpoint]
            isempty(outer_idx) && throw(
                ArgumentError("TARGET_SUBSPACE_EMPTY: outer mask is empty at k-point $(kpoint)"),
            )
            if length(outer_idx) == nb
                scoped_gram_factors[kpoint] = factor
                @inbounds for col in 1:nb, row in 1:nb
                    val = row == col ? abs(gram[row, col] - 1.0) : abs(gram[row, col])
                    if _strict_exceeds(val, target_norm_residual)
                        target_norm_residual = val
                        target_norm_worst = (
                            kpoint = kpoint,
                            target_band = outer_idx[row],
                            source_band = outer_idx[col],
                        )
                    end
                end
            else
                sub_gram = Matrix{ComplexF64}(@view gram[outer_idx, outer_idx])
                scoped_gram_factors[kpoint] = _strict_factorize_target_gram(sub_gram)
                n_out = length(outer_idx)
                @inbounds for col in 1:n_out, row in 1:n_out
                    val = row == col ? abs(sub_gram[row, col] - 1.0) : abs(sub_gram[row, col])
                    if _strict_exceeds(val, target_norm_residual)
                        target_norm_residual = val
                        target_norm_worst = (
                            kpoint = kpoint,
                            target_band = outer_idx[row],
                            source_band = outer_idx[col],
                        )
                    end
                end
            end
        end
    end
    return (
        target_indices = target_indices,
        target_grams = target_grams,
        source_pseudo_grams = source_pseudo_grams,
        target_gram_factors = target_gram_factors,
        scoped_gram_factors = scoped_gram_factors,
        native_norm_residual = native_norm_residual,
        native_norm_worst = native_norm_worst,
        target_norm_residual = target_scope_active ? target_norm_residual : native_norm_residual,
        target_norm_worst = target_scope_active ? target_norm_worst : native_norm_worst,
    )
end

"""
Construct `B = <psi(gk)|T†(gk) g T(k)|psi(k)>` before block polar projection.

The transformed pseudo state is reprojected in the target-k projector basis;
this incorporates atom permutation, fractional translation, orbital rotation,
spinor rotation, and antiunitary conjugation without a pseudo-only fallback.
"""
function build_augmentation_aware_band_representation(
    source::AbstractWavefunctionSource,
    native::NativeWavefunctionData,
    energies_ev::Matrix{Float64},
    operations::Vector{SymmetryOperation},
    degeneracy_tolerance_ev::Float64,
    backend::AugmentationAwareSewing;
    symmetry_inventory = nothing,
    plane_wave_convention::Symbol = :canonical,
    diagnostic_outer_masks = nothing,
    diagnostic_frozen_masks = nothing,
    strict_metric::Union{Nothing, _AbstractStrictSewingMetric} = nothing,
    block_partition_policy = nothing,
    enforce_thresholds::Bool = true,
)
    plane_wave_convention == :canonical ||
        throw(ArgumentError("PAW_SEWING_CONVENTION_UNSUPPORTED: strict sewing requires :canonical"))
    isempty(operations) && throw(ArgumentError("INVALID_SYMMETRY_ACTION: operation list is empty"))
    validate_canonical_antiunitary_channel(native, operations)
    get(native.source_metadata, "coefficient_normalization", "") in ("qe_raw", "vasp_raw") ||
        throw(ArgumentError("PAW_SEWING_RAW_COEFFICIENTS_REQUIRED: input was normalized"))
    nk = length(native.kpoints)
    nb = size(first(native.kpoints).coefficients, 1)
    spin_components = size(first(native.kpoints).coefficients, 3)
    size(energies_ev) == (nb, nk) || throw(
        ArgumentError("PAW_SEWING_SOURCE_IDENTITY_FAILED: EIG/native band dimensions disagree"),
    )
    native_energies = reduce(
        hcat,
        (native_point_metadata(native, k).energies_ev for k in eachindex(native.kpoints)),
    )
    maximum(abs, native_energies - energies_ev) <= 1.0e-5 || throw(
        ArgumentError(
            "PAW_SEWING_SOURCE_IDENTITY_FAILED: EIG differs from native eigenvalues by more than 1e-5 eV",
        ),
    )
    (diagnostic_outer_masks === nothing) == (diagnostic_frozen_masks === nothing) ||
        throw(ArgumentError("raw diagnostic outer and frozen masks must be supplied together"))
    if diagnostic_outer_masks !== nothing
        length(diagnostic_outer_masks) == nk == length(diagnostic_frozen_masks) ||
            throw(ArgumentError("raw diagnostic masks disagree with the k-point count"))
    end

    kpoints = Matrix{Float64}(undef, nk, 3)
    for (kpoint_index, point) in enumerate(native.kpoints)
        kpoints[kpoint_index, :] .= point.k_fractional
    end
    mapping, shifts = build_canonical_kpoint_action(operations, kpoints; tolerance = 1.0e-8)
    irreducible, full_to_irreducible, full_to_operation = canonical_irreducible_star_plan(mapping)
    labels = canonical_band_block_labels(energies_ev, degeneracy_tolerance_ev)
    quality_records = Dict{String, Any}[]
    quality_gate(args...; kwargs...) =
        _paw_sewing_quality_gate!(quality_records, enforce_thresholds, args...; kwargs...)
    target_scope_active = diagnostic_outer_masks !== nothing
    target_contract = if target_scope_active
        _strict_validate_target_subspace_contract(
            diagnostic_outer_masks,
            diagnostic_frozen_masks,
            energies_ev,
            mapping,
            degeneracy_tolerance_ev;
            enforce_thresholds,
        )
    else
        nothing
    end
    if target_scope_active
        quality_gate(
            "target_energy_set",
            target_contract.target_energy_residual,
            degeneracy_tolerance_ev;
            context = repr(target_contract.target_energy_worst),
        )
        quality_gate(
            "frozen_energy_set",
            target_contract.frozen_energy_residual,
            degeneracy_tolerance_ev;
            context = repr(target_contract.frozen_energy_worst),
        )
    end

    outer_indices_by_k =
        target_scope_active ? [findall(diagnostic_outer_masks[k]) for k in 1:nk] :
        [collect(1:nb) for _ in 1:nk]
    frozen_indices_by_k =
        target_scope_active ? [findall(diagnostic_frozen_masks[k]) for k in 1:nk] :
        [Int[] for _ in 1:nk]
    outer_unfrozen_by_k =
        target_scope_active ?
        [findall(diagnostic_outer_masks[k] .& .!diagnostic_frozen_masks[k]) for k in 1:nk] :
        [Int[] for _ in 1:nk]
    complement_indices_by_k =
        target_scope_active ? [findall(.!diagnostic_outer_masks[k]) for k in 1:nk] :
        [Int[] for _ in 1:nk]
    label_blocks_by_k = if !target_scope_active
        [
            let ks = sort!(unique(Vector(@view(labels[:, k]))))
                [(label, findall(==(label), @view(labels[:, k]))) for label in ks]
            end for k in 1:nk
        ]
    else
        Vector{Vector{Tuple{Int, Vector{Int}}}}()
    end

    metric, metric_native_norm_residual, metric_native_norm_worst = if strict_metric === nothing
        _strict_sewing_metric(source, native)
    else
        supplied_metric = something(strict_metric)
        length(supplied_metric.projectors) == nk || throw(
            ArgumentError("PAW_GAUGE_ARTIFACT_TAMPERED: strict metric k-point count differs"),
        )
        supplied_metric, -1.0, (kpoint = 0, target_band = 0, source_band = 0)
    end
    workspace = _strict_build_metric_workspace(metric, nb, spin_components)
    precomputed = _strict_precompute_kpoint_data(
        metric,
        workspace,
        native,
        nb,
        target_scope_active,
        outer_indices_by_k,
    )
    native_norm_residual =
        strict_metric === nothing ? metric_native_norm_residual : precomputed.native_norm_residual
    native_norm_worst =
        strict_metric === nothing ? metric_native_norm_worst : precomputed.native_norm_worst
    target_norm_residual = precomputed.target_norm_residual
    target_norm_worst = precomputed.target_norm_worst
    target_indices = precomputed.target_indices
    target_grams = precomputed.target_grams
    source_pseudo_grams = precomputed.source_pseudo_grams
    target_gram_factors = precomputed.target_gram_factors
    scoped_gram_factors = precomputed.scoped_gram_factors

    nops = length(operations)
    op_reciprocal_actions =
        [Matrix{Float64}(transpose(inv(op.rotation_fractional))) for op in operations]
    op_spin_matrices =
        [Matrix{ComplexF64}(spin_action_matrix(op, spin_components == 2)) for op in operations]
    op_spin_unitary =
        Bool[_strict_max_abs_diff_identity(mat' * mat) <= 1.0e-14 for mat in op_spin_matrices]
    op_keys = [canonical_band_operation_key(op) for op in operations]
    op_contexts_base = [
        (antiunitary = op.antiunitary, translation_fractional = Tuple(op.translation_fractional)) for op in operations
    ]

    if !target_scope_active
        for source_kpoint in 1:nk, operation_index in 1:nops
            target_kpoint = mapping[operation_index, source_kpoint]
            energy_diff = 0.0
            @inbounds for b in 1:nb
                d = abs(energies_ev[b, source_kpoint] - energies_ev[b, target_kpoint])
                _strict_exceeds(d, energy_diff) && (energy_diff = d)
            end
            quality_gate(
                "symmetry_related_energy_set",
                energy_diff,
                degeneracy_tolerance_ev;
                context = repr((operation = operation_index, source_kpoint, target_kpoint)),
            )
        end
    end

    # Build inverse k-map so we can sweep target_kpoint once (preparing conj(basis) 1x instead of nops x).
    inverse_mapping = zeros(Int, nops, nk)
    for source_kpoint in 1:nk, operation_index in 1:nops
        inverse_mapping[operation_index, mapping[operation_index, source_kpoint]] = source_kpoint
    end
    all(>(0), inverse_mapping) ||
        throw(ArgumentError("INVALID_SYMMETRY_ACTION: k-point map is not a bijection"))

    raw_sewing = Array{ComplexF64, 4}(undef, nb, nb, nops, nk)
    sewing = zeros(ComplexF64, nb, nb, nops, nk)
    raw_diagnostics = Any[]
    sizehint!(raw_diagnostics, nk * nops * (target_scope_active ? 4 : 1) + 24)
    maxima = Dict(
        "transformed_generalized_norm_residual" => 0.0,
        "reconstruction_leakage_amplitude_audit" => 0.0,
        "state_leakage_amplitude_audit" => 0.0,
        "audit_raw_direct_reconstruction_leakage_amplitude" => 0.0,
        "audit_raw_direct_state_leakage_amplitude" => 0.0,
        "target_to_complement_leakage_weight" => 0.0,
        "complement_to_target_leakage_weight" => 0.0,
        "maximum_bidirectional_leakage_weight" => 0.0,
        "target_to_complement_leakage_amplitude_audit" => 0.0,
        "complement_to_target_leakage_amplitude_audit" => 0.0,
        "target_reconstruction_leakage_weight" => 0.0,
        "target_state_leakage_weight" => 0.0,
        "audit_target_raw_direct_reconstruction_leakage_amplitude" => 0.0,
        "audit_target_raw_direct_state_leakage_amplitude" => 0.0,
        "target_generalized_norm_residual" => target_norm_residual,
        "target_raw_left_unitarity_residual" => 0.0,
        "target_raw_right_unitarity_residual" => 0.0,
        "frozen_raw_left_unitarity_residual" => 0.0,
        "frozen_raw_right_unitarity_residual" => 0.0,
        "target_normalized_polar_correction" => 0.0,
        "parent_complement_normalized_polar_correction" => 0.0,
        "nondegenerate_block_leakage" => 0.0,
        "near_block_leakage" => 0.0,
        "far_band_coupling" => 0.0,
        "raw_left_unitarity_residual" => 0.0,
        "raw_right_unitarity_residual" => 0.0,
        "normalized_polar_correction" => 0.0,
        "pseudo_component_maximum" => 0.0,
        "augmentation_component_maximum" => 0.0,
    )
    maximum_contexts = Dict{String, String}()
    weighted_partition = false
    near_gap_ev = Inf

    num_channels =
        metric isa _QEStrictSewingMetric ? metric.plan.num_channels : metric.paw.num_channels
    transformed_pool = Dict{Int, Array{ComplexF64, 3}}()
    hits_pool = Dict{Int, BitVector}()
    residual_coeff_pool = Dict{Tuple{Int, Int}, Array{ComplexF64, 3}}()
    residual_proj_pool = Dict{Int, Array{ComplexF64, 3}}()
    transformed_projectors = Array{ComplexF64, 3}(undef, nb, num_channels, spin_components)
    raw = Matrix{ComplexF64}(undef, nb, nb)
    pseudo = Matrix{ComplexF64}(undef, nb, nb)
    augmentation = Matrix{ComplexF64}(undef, nb, nb)
    transformed_norm = Matrix{ComplexF64}(undef, nb, nb)
    norm_pseudo_tmp = Matrix{ComplexF64}(undef, nb, nb)
    norm_aug_tmp = Matrix{ComplexF64}(undef, nb, nb)
    unitarity_scratch = Matrix{ComplexF64}(undef, nb, nb)

    op_summaries = Matrix{_StrictOpSummary}(undef, nops, nk)
    screen_full_recon = 0.0
    screen_full_state = 0.0
    screen_tgt_recon = 0.0
    screen_tgt_state = 0.0
    screen_full_rd_recon = 0.0
    screen_full_rd_state = 0.0
    screen_tgt_rd_recon = 0.0
    screen_tgt_rd_state = 0.0

    for target_kpoint in 1:nk
        target_point = native.kpoints[target_kpoint]::PlaneWaveKPoint
        target_projectors = metric.projectors[target_kpoint]::Array{ComplexF64, 3}
        target_basis_op = _strict_prepare_target_basis!(workspace, metric, target_kpoint)
        target_npw = size(target_point.g_vectors, 1)
        transformed = get!(transformed_pool, target_npw) do
            Array{ComplexF64, 3}(undef, nb, target_npw, spin_components)
        end
        hits = get!(hits_pool, target_npw) do
            BitVector(undef, target_npw)
        end
        target_outer_indices = outer_indices_by_k[target_kpoint]
        target_frozen_indices = frozen_indices_by_k[target_kpoint]
        target_outer_unfrozen_indices = outer_unfrozen_by_k[target_kpoint]
        target_complement_indices = complement_indices_by_k[target_kpoint]
        full_factor = target_gram_factors[target_kpoint]
        target_gram_k = target_grams[target_kpoint]
        target_index_k = target_indices[target_kpoint]

        for operation_index in 1:nops
            source_kpoint = inverse_mapping[operation_index, target_kpoint]
            source_point =
                source_kpoint == target_kpoint ? target_point :
                native.kpoints[source_kpoint]::PlaneWaveKPoint
            source_outer_indices = outer_indices_by_k[source_kpoint]
            source_frozen_indices = frozen_indices_by_k[source_kpoint]
            source_outer_unfrozen_indices = outer_unfrozen_by_k[source_kpoint]
            source_complement_indices = complement_indices_by_k[source_kpoint]

            _strict_transform_plane_wave_coefficients!(
                transformed,
                hits,
                source_point,
                target_point,
                operations[operation_index],
                @view(shifts[:, operation_index, source_kpoint]),
                target_index_k,
                op_reciprocal_actions[operation_index],
                op_spin_matrices[operation_index];
                check_finite = false,
            )
            _strict_transformed_projectors_mat!(
                transformed_projectors,
                target_basis_op,
                transformed,
            )
            _strict_metric_overlap!(
                raw,
                pseudo,
                augmentation,
                workspace,
                target_point.coefficients,
                transformed,
                target_projectors,
                transformed_projectors,
            )
            all(isfinite, raw) || throw(
                ArgumentError("NONFINITE_SEWING_BLOCK: augmentation-aware sewing is non-finite"),
            )
            raw_sewing[:, :, operation_index, source_kpoint] .= raw

            if op_spin_unitary[operation_index]
                _strict_augmentation_overlap!(
                    norm_aug_tmp,
                    workspace,
                    transformed_projectors,
                    transformed_projectors,
                )
                src_pg = source_pseudo_grams[source_kpoint]
                if operations[operation_index].antiunitary
                    @inbounds for idx in eachindex(transformed_norm)
                        transformed_norm[idx] = conj(src_pg[idx]) + norm_aug_tmp[idx]
                    end
                else
                    @inbounds for idx in eachindex(transformed_norm)
                        transformed_norm[idx] = src_pg[idx] + norm_aug_tmp[idx]
                    end
                end
            else
                _strict_metric_overlap!(
                    transformed_norm,
                    norm_pseudo_tmp,
                    norm_aug_tmp,
                    workspace,
                    transformed,
                    transformed,
                    transformed_projectors,
                    transformed_projectors,
                )
            end
            transformed_norm_residual = _strict_max_abs_diff_identity(transformed_norm)

            outer_is_full = length(source_outer_indices) == nb && length(target_outer_indices) == nb

            if target_scope_active && outer_is_full
                if !full_factor.positive_definite
                    throw(
                        ArgumentError(
                            "PAW_SEWING_TARGET_GRAM_RANK_FAILED: reconstruction target Gram is not " *
                            "positive definite at threshold $(full_factor.rank_threshold)",
                        ),
                    )
                end
                full_expansion = full_factor.factor \ raw
                reconstruction = _strict_screened_reconstruction_diagnostics(
                    workspace,
                    target_point.coefficients,
                    transformed,
                    target_projectors,
                    transformed_projectors,
                    target_gram_k,
                    transformed_norm,
                    raw,
                    full_expansion,
                    min(screen_full_recon, screen_tgt_recon),
                    min(screen_full_state, screen_tgt_state),
                    residual_coeff_pool,
                    residual_proj_pool;
                    enforce_metric = true,
                    is_qualified = true,
                )
                target_reconstruction = reconstruction
                raw_direct_reconstruction = _strict_screened_reconstruction_diagnostics(
                    workspace,
                    target_point.coefficients,
                    transformed,
                    target_projectors,
                    transformed_projectors,
                    target_gram_k,
                    transformed_norm,
                    raw,
                    raw,
                    min(screen_full_rd_recon, screen_tgt_rd_recon),
                    min(screen_full_rd_state, screen_tgt_rd_state),
                    residual_coeff_pool,
                    residual_proj_pool;
                    enforce_metric = false,
                    is_qualified = false,
                )
                target_raw_direct_reconstruction = raw_direct_reconstruction
            else
                if !full_factor.positive_definite
                    !target_scope_active && throw(
                        ArgumentError(
                            "PAW_SEWING_TARGET_GRAM_RANK_FAILED: reconstruction target Gram is not " *
                            "positive definite at threshold $(full_factor.rank_threshold)",
                        ),
                    )
                    reconstruction = (
                        reconstruction_leakage_weight = Inf,
                        state_leakage_weight = Inf,
                        reconstruction_leakage_amplitude_audit = Inf,
                        state_leakage_amplitude_audit = Inf,
                        minimum_residual_gram_eigenvalue = -Inf,
                    )
                else
                    full_expansion = full_factor.factor \ raw
                    reconstruction = _strict_screened_reconstruction_diagnostics(
                        workspace,
                        target_point.coefficients,
                        transformed,
                        target_projectors,
                        transformed_projectors,
                        target_gram_k,
                        transformed_norm,
                        raw,
                        full_expansion,
                        target_scope_active ? screen_full_recon :
                        min(screen_full_recon, screen_tgt_recon),
                        target_scope_active ? screen_full_state :
                        min(screen_full_state, screen_tgt_state),
                        residual_coeff_pool,
                        residual_proj_pool;
                        enforce_metric = !target_scope_active,
                        is_qualified = true,
                    )
                end
                raw_direct_reconstruction = _strict_screened_reconstruction_diagnostics(
                    workspace,
                    target_point.coefficients,
                    transformed,
                    target_projectors,
                    transformed_projectors,
                    target_gram_k,
                    transformed_norm,
                    raw,
                    raw,
                    target_scope_active ? screen_full_rd_recon :
                    min(screen_full_rd_recon, screen_tgt_rd_recon),
                    target_scope_active ? screen_full_rd_state :
                    min(screen_full_rd_state, screen_tgt_rd_state),
                    residual_coeff_pool,
                    residual_proj_pool;
                    enforce_metric = false,
                    is_qualified = false,
                )
                if target_scope_active
                    isempty(source_outer_indices) && throw(
                        ArgumentError(
                            "TARGET_SUBSPACE_EMPTY: outer-window authority cannot be empty",
                        ),
                    )
                    length(target_outer_indices) == length(source_outer_indices) || throw(
                        ArgumentError(
                            "PAW_SEWING_TARGET_SUBSPACE_NOT_CLOSED: mapped outer ranks disagree " *
                            "($(length(source_outer_indices))) -> ($(length(target_outer_indices)))",
                        ),
                    )
                    scoped_factor = scoped_gram_factors[target_kpoint]
                    if !scoped_factor.positive_definite
                        throw(
                            ArgumentError(
                                "PAW_SEWING_TARGET_GRAM_RANK_FAILED: reconstruction target Gram is not " *
                                "positive definite at threshold $(scoped_factor.rank_threshold)",
                            ),
                        )
                    end
                    raw_outer =
                        Matrix{ComplexF64}(@view raw[target_outer_indices, source_outer_indices])
                    scoped_expansion = scoped_factor.factor \ raw_outer
                    scoped_target_gram = Matrix{ComplexF64}(
                        @view target_gram_k[target_outer_indices, target_outer_indices]
                    )
                    scoped_transformed_gram = Matrix{ComplexF64}(
                        @view transformed_norm[source_outer_indices, source_outer_indices]
                    )
                    target_reconstruction = _strict_screened_reconstruction_diagnostics(
                        workspace,
                        target_point.coefficients,
                        transformed,
                        target_projectors,
                        transformed_projectors,
                        scoped_target_gram,
                        scoped_transformed_gram,
                        raw_outer,
                        scoped_expansion,
                        screen_tgt_recon,
                        screen_tgt_state,
                        residual_coeff_pool,
                        residual_proj_pool;
                        enforce_metric = true,
                        is_qualified = true,
                        target_indices = target_outer_indices,
                        source_indices = source_outer_indices,
                    )
                    target_raw_direct_reconstruction = _strict_screened_reconstruction_diagnostics(
                        workspace,
                        target_point.coefficients,
                        transformed,
                        target_projectors,
                        transformed_projectors,
                        scoped_target_gram,
                        scoped_transformed_gram,
                        raw_outer,
                        raw_outer,
                        screen_tgt_rd_recon,
                        screen_tgt_rd_state,
                        residual_coeff_pool,
                        residual_proj_pool;
                        enforce_metric = false,
                        is_qualified = false,
                        target_indices = target_outer_indices,
                        source_indices = source_outer_indices,
                    )
                else
                    target_reconstruction = reconstruction
                    target_raw_direct_reconstruction = raw_direct_reconstruction
                end
            end
            screen_full_recon = max(screen_full_recon, reconstruction.reconstruction_leakage_weight)
            screen_full_state = max(screen_full_state, reconstruction.state_leakage_weight)
            screen_tgt_recon =
                max(screen_tgt_recon, target_reconstruction.reconstruction_leakage_weight)
            screen_tgt_state = max(screen_tgt_state, target_reconstruction.state_leakage_weight)
            screen_full_rd_recon =
                max(screen_full_rd_recon, raw_direct_reconstruction.reconstruction_leakage_weight)
            screen_full_rd_state =
                max(screen_full_rd_state, raw_direct_reconstruction.state_leakage_weight)
            screen_tgt_rd_recon = max(
                screen_tgt_rd_recon,
                target_raw_direct_reconstruction.reconstruction_leakage_weight,
            )
            screen_tgt_rd_state =
                max(screen_tgt_rd_state, target_raw_direct_reconstruction.state_leakage_weight)

            target_transformed_norm_residual =
                outer_is_full ? transformed_norm_residual :
                _strict_max_abs_diff_identity(
                    @view transformed_norm[source_outer_indices, source_outer_indices]
                )

            frozen_is_empty = isempty(source_frozen_indices) && isempty(target_frozen_indices)
            frozen_is_outer =
                target_scope_active &&
                length(source_frozen_indices) == length(source_outer_indices) &&
                length(target_frozen_indices) == length(target_outer_indices)

            full_diag = _strict_block_spectral_diagnostics(
                raw,
                unitarity_scratch;
                compute_polar = target_scope_active &&
                                outer_is_full &&
                                (frozen_is_empty || frozen_is_outer),
            )
            length(target_outer_indices) == length(source_outer_indices) || throw(
                ArgumentError("PAW_SEWING_TARGET_SUBSPACE_NOT_CLOSED: outer mapped ranks disagree"),
            )
            if outer_is_full
                target_block_diagnostics = full_diag
            else
                outer_block =
                    Matrix{ComplexF64}(@view raw[target_outer_indices, source_outer_indices])
                target_block_diagnostics = _strict_block_spectral_diagnostics(
                    outer_block,
                    unitarity_scratch;
                    compute_polar = target_scope_active && (frozen_is_empty || frozen_is_outer),
                )
            end
            target_block_diagnostics.numerical_rank == length(source_outer_indices) || throw(
                ArgumentError(
                    "PAW_SEWING_TARGET_SUBSPACE_RANK_FAILED: outer numerical rank " *
                    "$(target_block_diagnostics.numerical_rank) differs from $(length(source_outer_indices))",
                ),
            )

            length(target_frozen_indices) == length(source_frozen_indices) || throw(
                ArgumentError(
                    "PAW_SEWING_TARGET_SUBSPACE_NOT_CLOSED: frozen mapped ranks disagree",
                ),
            )
            if frozen_is_empty
                frozen_block_diagnostics = (
                    source_band_count = 0,
                    target_band_count = 0,
                    required_rank = 0,
                    numerical_rank = 0,
                    rank_threshold = 0.0,
                    sigma_min = 0.0,
                    sigma_max = 0.0,
                    condition_estimate = Inf,
                    left_unitarity_residual = 0.0,
                    right_unitarity_residual = 0.0,
                    singular_values = Float64[],
                    polar = nothing,
                )
            elseif frozen_is_outer
                frozen_block_diagnostics = target_block_diagnostics
            else
                frozen_block =
                    Matrix{ComplexF64}(@view raw[target_frozen_indices, source_frozen_indices])
                frozen_block_diagnostics = _strict_block_spectral_diagnostics(
                    frozen_block,
                    unitarity_scratch;
                    compute_polar = target_scope_active,
                )
            end
            if !frozen_is_empty
                frozen_block_diagnostics.numerical_rank == length(source_frozen_indices) || throw(
                    ArgumentError(
                        "PAW_SEWING_TARGET_SUBSPACE_RANK_FAILED: frozen numerical rank " *
                        "$(frozen_block_diagnostics.numerical_rank) differs from $(length(source_frozen_indices))",
                    ),
                )
            end

            outside_diag = if !target_scope_active || outer_is_full
                (
                    source_band_count = 0,
                    target_band_count = 0,
                    required_rank = 0,
                    numerical_rank = 0,
                    rank_threshold = 0.0,
                    sigma_min = 0.0,
                    sigma_max = 0.0,
                    condition_estimate = Inf,
                    left_unitarity_residual = 0.0,
                    right_unitarity_residual = 0.0,
                    singular_values = Float64[],
                    polar = nothing,
                )
            else
                outside_block = Matrix{ComplexF64}(
                    @view raw[target_complement_indices, source_complement_indices]
                )
                _strict_block_spectral_diagnostics(
                    outside_block,
                    unitarity_scratch;
                    compute_polar = length(source_complement_indices) ==
                                    length(target_complement_indices),
                )
            end

            if outer_is_full
                t2c_w = 0.0
                c2t_w = 0.0
                t2c_amp = 0.0
                c2t_amp = 0.0
            else
                t2c_amp =
                    isempty(target_complement_indices) || isempty(source_outer_indices) ? 0.0 :
                    opnorm(
                        Matrix{ComplexF64}(
                            @view raw[target_complement_indices, source_outer_indices]
                        ),
                        2,
                    )
                c2t_amp =
                    isempty(target_outer_indices) || isempty(source_complement_indices) ? 0.0 :
                    opnorm(
                        Matrix{ComplexF64}(
                            @view raw[target_outer_indices, source_complement_indices]
                        ),
                        2,
                    )
                t2c_w = abs2(t2c_amp)
                c2t_w = abs2(c2t_amp)
            end

            block_leakage = 0.0
            block_leakage_target = 0
            block_leakage_source = 0
            near_block_leakage = 0.0
            near_block_target = 0
            near_block_source = 0
            far_band_coupling = 0.0
            far_band_target = 0
            far_band_source = 0
            @inbounds for target_band in 1:nb, source_band in 1:nb
                labels[target_band, target_kpoint] == labels[source_band, source_kpoint] && continue
                value = abs(raw[target_band, source_band])
                if _strict_exceeds(value, block_leakage)
                    block_leakage = value
                    block_leakage_target = target_band
                    block_leakage_source = source_band
                end
                gap_ev = abs(
                    energies_ev[target_band, target_kpoint] -
                    energies_ev[source_band, source_kpoint],
                )
                if gap_ev <= near_gap_ev
                    if _strict_exceeds(value, near_block_leakage)
                        near_block_leakage = value
                        near_block_target = target_band
                        near_block_source = source_band
                    end
                elseif _strict_exceeds(value, far_band_coupling)
                    far_band_coupling = value
                    far_band_target = target_band
                    far_band_source = source_band
                end
            end
            pseudo_max = 0.0
            aug_max = 0.0
            @inbounds for idx in eachindex(pseudo)
                vp = abs(pseudo[idx])
                _strict_exceeds(vp, pseudo_max) && (pseudo_max = vp)
                va = abs(augmentation[idx])
                _strict_exceeds(va, aug_max) && (aug_max = va)
            end

            frozen_polar_corr = -1.0
            outer_unfrozen_polar_corr = -1.0
            complement_polar_corr = -1.0
            energy_polar_corr = -1.0
            energy_polar_label = 0
            energy_polar_start = 0
            energy_polar_stop = 0
            if target_scope_active
                if !frozen_is_empty
                    raw_block = @view raw[target_frozen_indices, source_frozen_indices]
                    _paw_sewing_required_polar_rank(
                        frozen_block_diagnostics.singular_values,
                        length(source_frozen_indices),
                    )
                    polar = frozen_block_diagnostics.polar::Matrix{ComplexF64}
                    frozen_polar_corr = _strict_normalized_polar_correction(polar, raw_block)
                    sewing[
                        target_frozen_indices,
                        source_frozen_indices,
                        operation_index,
                        source_kpoint,
                    ] .= polar
                end
                if !(
                    isempty(source_outer_unfrozen_indices) &&
                    isempty(target_outer_unfrozen_indices)
                )
                    length(source_outer_unfrozen_indices) ==
                    length(target_outer_unfrozen_indices) || throw(
                        ArgumentError(
                            "PAW_SEWING_TARGET_SUBSPACE_NOT_CLOSED: outer_unfrozen dimensions disagree",
                        ),
                    )
                    if frozen_is_empty && target_block_diagnostics.polar !== nothing
                        raw_block =
                            @view raw[target_outer_unfrozen_indices, source_outer_unfrozen_indices]
                        _paw_sewing_required_polar_rank(
                            target_block_diagnostics.singular_values,
                            length(source_outer_unfrozen_indices),
                        )
                        polar = target_block_diagnostics.polar::Matrix{ComplexF64}
                    else
                        raw_block = Matrix{ComplexF64}(
                            @view raw[target_outer_unfrozen_indices, source_outer_unfrozen_indices]
                        )
                        decomposition = svd(raw_block)
                        _paw_sewing_required_polar_rank(
                            decomposition.S,
                            length(source_outer_unfrozen_indices),
                        )
                        polar = decomposition.U * decomposition.Vt
                    end
                    outer_unfrozen_polar_corr =
                        _strict_normalized_polar_correction(polar, raw_block)
                    sewing[
                        target_outer_unfrozen_indices,
                        source_outer_unfrozen_indices,
                        operation_index,
                        source_kpoint,
                    ] .= polar
                end
                if !(isempty(source_complement_indices) && isempty(target_complement_indices))
                    length(source_complement_indices) == length(target_complement_indices) || throw(
                        ArgumentError(
                            "PAW_SEWING_TARGET_SUBSPACE_NOT_CLOSED: parent_complement dimensions disagree",
                        ),
                    )
                    raw_block = @view raw[target_complement_indices, source_complement_indices]
                    polar = outside_diag.polar::Matrix{ComplexF64}
                    complement_polar_corr = _strict_normalized_polar_correction(polar, raw_block)
                    sewing[
                        target_complement_indices,
                        source_complement_indices,
                        operation_index,
                        source_kpoint,
                    ] .= polar
                end
            else
                source_blocks = label_blocks_by_k[source_kpoint]
                target_blocks = label_blocks_by_k[target_kpoint]
                for (block_idx, (label, source_block)) in enumerate(source_blocks)
                    target_block =
                        block_idx <= length(target_blocks) && target_blocks[block_idx][1] == label ?
                        target_blocks[block_idx][2] :
                        findall(==(label), @view(labels[:, target_kpoint]))
                    length(source_block) == length(target_block) || throw(
                        ArgumentError(
                            "PAW_SEWING_TARGET_SUBSPACE_NOT_CLOSED: energy-block dimensions disagree",
                        ),
                    )
                    raw_block = Matrix{ComplexF64}(@view raw[target_block, source_block])
                    decomposition = svd(raw_block)
                    _paw_sewing_required_polar_rank(decomposition.S, length(source_block))
                    polar = decomposition.U * decomposition.Vt
                    correction = _strict_normalized_polar_correction(polar, raw_block)
                    if _strict_exceeds(correction, energy_polar_corr)
                        energy_polar_corr = correction
                        energy_polar_label = label
                        energy_polar_start = first(source_block)
                        energy_polar_stop = last(source_block)
                    end
                    sewing[target_block, source_block, operation_index, source_kpoint] .= polar
                end
            end

            op_summaries[operation_index, source_kpoint] = _StrictOpSummary(
                target_kpoint,
                transformed_norm_residual,
                reconstruction.reconstruction_leakage_amplitude_audit,
                reconstruction.state_leakage_amplitude_audit,
                raw_direct_reconstruction.reconstruction_leakage_amplitude_audit,
                raw_direct_reconstruction.state_leakage_amplitude_audit,
                target_reconstruction.reconstruction_leakage_weight,
                target_reconstruction.state_leakage_weight,
                target_raw_direct_reconstruction.reconstruction_leakage_amplitude_audit,
                target_raw_direct_reconstruction.state_leakage_amplitude_audit,
                target_transformed_norm_residual,
                target_block_diagnostics.left_unitarity_residual,
                target_block_diagnostics.right_unitarity_residual,
                frozen_block_diagnostics.left_unitarity_residual,
                frozen_block_diagnostics.right_unitarity_residual,
                t2c_w,
                c2t_w,
                max(t2c_w, c2t_w),
                t2c_amp,
                c2t_amp,
                block_leakage,
                block_leakage_target,
                block_leakage_source,
                near_block_leakage,
                near_block_target,
                near_block_source,
                far_band_coupling,
                far_band_target,
                far_band_source,
                full_diag.left_unitarity_residual,
                full_diag.right_unitarity_residual,
                pseudo_max,
                aug_max,
                frozen_polar_corr,
                outer_unfrozen_polar_corr,
                complement_polar_corr,
                energy_polar_corr,
                energy_polar_label,
                energy_polar_start,
                energy_polar_stop,
                _strict_scope_meta(full_diag),
                _strict_scope_meta(target_block_diagnostics),
                _strict_scope_meta(frozen_block_diagnostics),
                _strict_scope_meta(outside_diag),
            )
        end
    end

    # Deterministic reduction in exact (source_kpoint, operation_index) order.
    for source_kpoint in 1:nk, operation_index in 1:nops
        summary = op_summaries[operation_index, source_kpoint]
        target_kpoint = summary.target_kpoint
        op_base = op_contexts_base[operation_index]
        operation_context = (
            operation = operation_index,
            source_kpoint = source_kpoint,
            target_kpoint = target_kpoint,
            antiunitary = op_base.antiunitary,
            translation_fractional = op_base.translation_fractional,
        )
        _strict_update_maximum!(
            maxima,
            maximum_contexts,
            "transformed_generalized_norm_residual",
            summary.transformed_norm_residual,
            operation_context,
        )
        _strict_update_maximum!(
            maxima,
            maximum_contexts,
            "reconstruction_leakage_amplitude_audit",
            summary.recon_amp,
            operation_context,
        )
        _strict_update_maximum!(
            maxima,
            maximum_contexts,
            "state_leakage_amplitude_audit",
            summary.state_amp,
            operation_context,
        )
        _strict_update_maximum!(
            maxima,
            maximum_contexts,
            "audit_raw_direct_reconstruction_leakage_amplitude",
            summary.rd_recon_amp,
            operation_context,
        )
        _strict_update_maximum!(
            maxima,
            maximum_contexts,
            "audit_raw_direct_state_leakage_amplitude",
            summary.rd_state_amp,
            operation_context,
        )
        _strict_update_maximum!(
            maxima,
            maximum_contexts,
            "target_reconstruction_leakage_weight",
            summary.target_recon_weight,
            operation_context,
        )
        _strict_update_maximum!(
            maxima,
            maximum_contexts,
            "target_state_leakage_weight",
            summary.target_state_weight,
            operation_context,
        )
        _strict_update_maximum!(
            maxima,
            maximum_contexts,
            "audit_target_raw_direct_reconstruction_leakage_amplitude",
            summary.target_rd_recon_amp,
            operation_context,
        )
        _strict_update_maximum!(
            maxima,
            maximum_contexts,
            "audit_target_raw_direct_state_leakage_amplitude",
            summary.target_rd_state_amp,
            operation_context,
        )
        _strict_update_maximum!(
            maxima,
            maximum_contexts,
            "target_generalized_norm_residual",
            summary.target_transformed_norm_residual,
            operation_context,
        )
        _strict_update_maximum!(
            maxima,
            maximum_contexts,
            "target_raw_left_unitarity_residual",
            summary.target_left_residual,
            operation_context,
        )
        _strict_update_maximum!(
            maxima,
            maximum_contexts,
            "target_raw_right_unitarity_residual",
            summary.target_right_residual,
            operation_context,
        )
        _strict_update_maximum!(
            maxima,
            maximum_contexts,
            "frozen_raw_left_unitarity_residual",
            summary.frozen_left_residual,
            operation_context,
        )
        _strict_update_maximum!(
            maxima,
            maximum_contexts,
            "frozen_raw_right_unitarity_residual",
            summary.frozen_right_residual,
            operation_context,
        )
        _strict_update_maximum!(
            maxima,
            maximum_contexts,
            "target_to_complement_leakage_weight",
            summary.t2c_weight,
            operation_context,
        )
        _strict_update_maximum!(
            maxima,
            maximum_contexts,
            "complement_to_target_leakage_weight",
            summary.c2t_weight,
            operation_context,
        )
        _strict_update_maximum!(
            maxima,
            maximum_contexts,
            "maximum_bidirectional_leakage_weight",
            summary.max_bidir_weight,
            operation_context,
        )
        _strict_update_maximum!(
            maxima,
            maximum_contexts,
            "target_to_complement_leakage_amplitude_audit",
            summary.t2c_amp,
            operation_context,
        )
        _strict_update_maximum!(
            maxima,
            maximum_contexts,
            "complement_to_target_leakage_amplitude_audit",
            summary.c2t_amp,
            operation_context,
        )
        _strict_update_maximum!(
            maxima,
            maximum_contexts,
            "nondegenerate_block_leakage",
            summary.block_leakage,
            merge(
                operation_context,
                (
                    target_band = summary.block_leakage_target,
                    source_band = summary.block_leakage_source,
                ),
            ),
        )
        _strict_update_maximum!(
            maxima,
            maximum_contexts,
            "near_block_leakage",
            summary.near_block_leakage,
            merge(
                operation_context,
                (target_band = summary.near_block_target, source_band = summary.near_block_source),
            ),
        )
        _strict_update_maximum!(
            maxima,
            maximum_contexts,
            "far_band_coupling",
            summary.far_band_coupling,
            merge(
                operation_context,
                (target_band = summary.far_band_target, source_band = summary.far_band_source),
            ),
        )
        _strict_update_maximum!(
            maxima,
            maximum_contexts,
            "raw_left_unitarity_residual",
            summary.left_residual,
            operation_context,
        )
        _strict_update_maximum!(
            maxima,
            maximum_contexts,
            "raw_right_unitarity_residual",
            summary.right_residual,
            operation_context,
        )
        _strict_update_maximum!(
            maxima,
            maximum_contexts,
            "pseudo_component_maximum",
            summary.pseudo_max,
            operation_context,
        )
        _strict_update_maximum!(
            maxima,
            maximum_contexts,
            "augmentation_component_maximum",
            summary.aug_max,
            operation_context,
        )

        op_key = op_keys[operation_index]
        _strict_push_scoped_diagnostic!(
            raw_diagnostics,
            :full,
            summary.full_meta,
            source_kpoint,
            target_kpoint,
            operation_index,
            op_key,
        )
        if target_scope_active
            _strict_push_scoped_diagnostic!(
                raw_diagnostics,
                :outer,
                summary.outer_meta,
                source_kpoint,
                target_kpoint,
                operation_index,
                op_key,
            )
            _strict_push_scoped_diagnostic!(
                raw_diagnostics,
                :frozen,
                summary.frozen_meta,
                source_kpoint,
                target_kpoint,
                operation_index,
                op_key,
            )
            _strict_push_scoped_diagnostic!(
                raw_diagnostics,
                :outside,
                summary.outside_meta,
                source_kpoint,
                target_kpoint,
                operation_index,
                op_key,
            )
            if summary.frozen_polar_corr >= 0.0
                _strict_update_maximum!(
                    maxima,
                    maximum_contexts,
                    "target_normalized_polar_correction",
                    summary.frozen_polar_corr,
                    merge(operation_context, (scope = :frozen,)),
                )
                _strict_update_maximum!(
                    maxima,
                    maximum_contexts,
                    "normalized_polar_correction",
                    summary.frozen_polar_corr,
                    merge(operation_context, (scope = :frozen,)),
                )
            end
            if summary.outer_unfrozen_polar_corr >= 0.0
                _strict_update_maximum!(
                    maxima,
                    maximum_contexts,
                    "target_normalized_polar_correction",
                    summary.outer_unfrozen_polar_corr,
                    merge(operation_context, (scope = :outer_unfrozen,)),
                )
                _strict_update_maximum!(
                    maxima,
                    maximum_contexts,
                    "normalized_polar_correction",
                    summary.outer_unfrozen_polar_corr,
                    merge(operation_context, (scope = :outer_unfrozen,)),
                )
            end
            if summary.complement_polar_corr >= 0.0
                _strict_update_maximum!(
                    maxima,
                    maximum_contexts,
                    "parent_complement_normalized_polar_correction",
                    summary.complement_polar_corr,
                    merge(operation_context, (scope = :parent_complement,)),
                )
            end
        elseif summary.energy_polar_corr >= 0.0
            _strict_update_maximum!(
                maxima,
                maximum_contexts,
                "normalized_polar_correction",
                summary.energy_polar_corr,
                merge(
                    operation_context,
                    (
                        block_label = summary.energy_polar_label,
                        block_start = summary.energy_polar_start,
                        block_stop = summary.energy_polar_stop,
                    ),
                ),
            )
        end
    end

    _strict_source_definition(source, native)
    raw_representation = BandRepresentation(
        "1.5",
        native.source_code,
        native.spinor,
        native.structure.lattice,
        native.reciprocal_lattice,
        native.mp_grid,
        kpoints,
        energies_ev,
        operations,
        mapping,
        shifts,
        raw_sewing,
        labels,
        irreducible,
        full_to_irreducible,
        full_to_operation;
        conventions = Dict(
            "sewing_backend" => band_sewing_backend_key(backend),
            "content_authentication" => "NOT_PERFORMED",
        ),
        input_sha256 = Dict{String, String}(),
    )
    product_table =
        build_representation_product_table(operations, native.spinor; tolerance = 1.0e-10)
    all_masks = [trues(nb) for _ in 1:nk]
    authority_masks = target_scope_active ? diagnostic_outer_masks : all_masks
    reciprocal_shift_residual =
        _strict_reciprocal_shift_residual(raw_representation, product_table, op_reciprocal_actions)
    authority_diag = _strict_raw_group_law_and_projective_diagnostics(
        raw_representation,
        product_table,
        authority_masks,
        op_reciprocal_actions,
        backend.thresholds.group_law,
        reciprocal_shift_residual,
    )
    group_residuals = authority_diag.group_residuals
    reciprocal_cocycle_residual = authority_diag.reciprocal_cocycle_residual
    group_worst_cases = authority_diag.group_worst_cases
    projective_group_residuals = authority_diag.projective_residuals
    cocycle_phase_residuals = authority_diag.cocycle_residuals
    projective_worst_cases = authority_diag.projective_worst_cases

    outer_matches_all = target_scope_active && all(all, diagnostic_outer_masks)
    frozen_matches_outer =
        target_scope_active &&
        all(k -> diagnostic_frozen_masks[k] == diagnostic_outer_masks[k], 1:nk)
    frozen_diag = if !target_scope_active || frozen_matches_outer
        authority_diag
    else
        _strict_raw_group_law_and_projective_diagnostics(
            raw_representation,
            product_table,
            diagnostic_frozen_masks,
            op_reciprocal_actions,
            backend.thresholds.group_law,
            reciprocal_shift_residual,
        )
    end
    frozen_group_residuals = frozen_diag.group_residuals
    frozen_group_worst_cases = frozen_diag.group_worst_cases
    frozen_projective_group_residuals = frozen_diag.projective_residuals
    frozen_cocycle_phase_residuals = frozen_diag.cocycle_residuals
    frozen_projective_worst_cases = frozen_diag.projective_worst_cases

    parent_diag = if !target_scope_active || outer_matches_all
        authority_diag
    else
        _strict_raw_group_law_and_projective_diagnostics(
            raw_representation,
            product_table,
            all_masks,
            op_reciprocal_actions,
            backend.thresholds.group_law,
            reciprocal_shift_residual,
        )
    end
    parent_group_residuals = parent_diag.group_residuals
    parent_reciprocal_cocycle_residual = parent_diag.reciprocal_cocycle_residual
    parent_group_worst_cases = parent_diag.group_worst_cases
    parent_projective_group_residuals = parent_diag.projective_residuals
    parent_cocycle_phase_residuals = parent_diag.cocycle_residuals
    parent_projective_worst_cases = parent_diag.projective_worst_cases
    little_group_spectra = _strict_little_group_spectrum_records(raw_representation, product_table)
    _strict_reciprocal_shift_cocycle_gate(
        reciprocal_cocycle_residual,
        backend.thresholds.group_law;
        context = repr(group_worst_cases),
    )

    thresholds = backend.thresholds
    begin
        quality_gate(
            target_scope_active ? "target_generalized_norm" : "generalized_norm",
            target_scope_active ? target_norm_residual : native_norm_residual,
            thresholds.generalized_norm,
            context = repr(target_scope_active ? target_norm_worst : native_norm_worst),
        )
        quality_gate(
            target_scope_active ? "target_transformed_generalized_norm" :
            "transformed_generalized_norm",
            target_scope_active ? maxima["target_generalized_norm_residual"] :
            maxima["transformed_generalized_norm_residual"],
            thresholds.generalized_norm,
            context = get(
                maximum_contexts,
                target_scope_active ? "target_generalized_norm_residual" :
                "transformed_generalized_norm_residual",
                "NOT_RECORDED",
            ),
        )
        quality_gate(
            target_scope_active ? "target_s_reconstruction" : "s_reconstruction",
            target_scope_active ? maxima["target_reconstruction_leakage_weight"] :
            maxima["reconstruction_leakage_amplitude_audit"],
            target_scope_active ? thresholds.target_leakage_weight : thresholds.reconstruction,
            context = get(
                maximum_contexts,
                target_scope_active ? "target_reconstruction_leakage_weight" :
                "reconstruction_leakage_amplitude_audit",
                "NOT_RECORDED",
            ),
        )
        if target_scope_active
            for name in (
                "target_state_leakage_weight",
                "target_to_complement_leakage_weight",
                "complement_to_target_leakage_weight",
            )
                quality_gate(
                    name,
                    maxima[name],
                    thresholds.target_leakage_weight,
                    context = get(maximum_contexts, name, "NOT_RECORDED"),
                )
            end
            quality_gate(
                "frozen_raw_unitarity",
                max(
                    maxima["frozen_raw_left_unitarity_residual"],
                    maxima["frozen_raw_right_unitarity_residual"],
                ),
                thresholds.raw_unitarity,
                context = get(
                    maximum_contexts,
                    maxima["frozen_raw_left_unitarity_residual"] >=
                    maxima["frozen_raw_right_unitarity_residual"] ?
                    "frozen_raw_left_unitarity_residual" : "frozen_raw_right_unitarity_residual",
                    "NOT_RECORDED",
                ),
            )
        else
            quality_gate(
                "state_leakage_amplitude",
                maxima["state_leakage_amplitude_audit"],
                thresholds.state_leakage_amplitude,
                context = get(maximum_contexts, "state_leakage_amplitude_audit", "NOT_RECORDED"),
            )
            block_leakage_key =
                weighted_partition ? "near_block_leakage" : "nondegenerate_block_leakage"
            quality_gate(
                block_leakage_key,
                maxima[block_leakage_key],
                thresholds.nondegenerate_block_leakage,
                context = get(maximum_contexts, block_leakage_key, "NOT_RECORDED"),
            )
        end
        quality_gate(
            target_scope_active ? "target_raw_unitarity" : "raw_unitarity",
            target_scope_active ?
            max(
                maxima["target_raw_left_unitarity_residual"],
                maxima["target_raw_right_unitarity_residual"],
            ) : max(maxima["raw_left_unitarity_residual"], maxima["raw_right_unitarity_residual"]),
            thresholds.raw_unitarity,
            context = get(
                maximum_contexts,
                target_scope_active ?
                (
                    maxima["target_raw_left_unitarity_residual"] >=
                    maxima["target_raw_right_unitarity_residual"] ?
                    "target_raw_left_unitarity_residual" : "target_raw_right_unitarity_residual"
                ) :
                (
                    maxima["raw_left_unitarity_residual"] >=
                    maxima["raw_right_unitarity_residual"] ? "raw_left_unitarity_residual" :
                    "raw_right_unitarity_residual"
                ),
                "NOT_RECORDED",
            ),
        )
        quality_gate(
            "normalized_polar_correction",
            maxima["normalized_polar_correction"],
            thresholds.normalized_polar_correction,
            context = get(maximum_contexts, "normalized_polar_correction", "NOT_RECORDED"),
        )
        quality_gate(
            "raw_group_law",
            max(maximum(group_residuals), maximum(frozen_group_residuals)),
            thresholds.group_law,
        )
        quality_gate(
            "raw_cocycle",
            max(maximum(cocycle_phase_residuals), maximum(frozen_cocycle_phase_residuals)),
            thresholds.cocycle,
        )
    end

    parent_audit_values = Float64[
        native_norm_residual,
        maxima["transformed_generalized_norm_residual"],
        maxima["reconstruction_leakage_amplitude_audit"],
        max(maxima["raw_left_unitarity_residual"], maxima["raw_right_unitarity_residual"]),
        maxima["parent_complement_normalized_polar_correction"],
        maximum(parent_group_residuals),
        maximum(parent_cocycle_phase_residuals),
    ]
    parent_audit_limits = Float64[
        thresholds.generalized_norm,
        thresholds.generalized_norm,
        thresholds.reconstruction,
        thresholds.raw_unitarity,
        thresholds.normalized_polar_correction,
        thresholds.group_law,
        thresholds.cocycle,
    ]
    parent_audit_exceeded =
        target_scope_active && (
            target_contract.parent_energy_status == :AUDIT_EXCEEDED ||
            !all(isfinite, parent_audit_values) ||
            any(parent_audit_values .> parent_audit_limits)
        )
    append!(raw_diagnostics, quality_records)
    conventions = Dict{String, String}(native.source_metadata)
    conventions["paw_sewing_gate_records_json"] = String(JSON3.write(quality_records))
    conventions["paw_sewing_construction_policy"] = enforce_thresholds ? "strict" : "standard"
    conventions["paw_sewing_quality_failed"] =
        string(any(record -> record["context"]["gate_result"] == "FAIL", quality_records))
    merge!(
        conventions,
        Dict(
            "bloch_phase" => "exp(+i(k+G).r)",
            "center_phase" => "exp(-2pi*i*k.T)",
            "fourier" => "H(k)=sum_R exp(+2pi*i*k.R) H(R)",
            "lattice" => "cartesian row vectors in Angstrom",
            "kpoints" => "fractional row vectors",
            "sewing" => "rows target bands, columns source bands",
            "sewing_definition" => "<psi_m(k_g)|Tdagger(k_g) g T(k)|psi_n(k)>",
            "sewing_backend" => band_sewing_backend_key(backend),
            "sewing_metric" => "Cdagger_C_plus_Pdagger_Q0_P",
            "sewing_construction" => "augmentation_aware_matrix_element",
            "reconstruction_coefficient_map" => "positive_definite_target_gram_solve",
            "raw_direct_reconstruction_qualification" => "AUDIT_ONLY_NO_HARD_GATE",
            "physical_overlap_available" => "true",
            "coefficient_normalization" =>
                get(native.source_metadata, "coefficient_normalization", "raw"),
            "representation_cutoff" => "full_native_wavefunction_cutoff",
            "transformed_projector_overlap" => "recomputed_in_target_k_basis",
            "atom_mapping_contract" => "implicit_in_target_basis_reprojection",
            "generalized_norm_maximum_residual" => string(native_norm_residual),
            "generalized_norm_worst" => repr(native_norm_worst),
            "target_contract_active" => string(target_scope_active),
            "target_authority_scope" =>
                target_scope_active ? "outer_window_ragged" : "full_parent_legacy",
            "target_contract_status" => enforce_thresholds ? "PASS" : "NOT_ENFORCED_DIAGNOSTIC",
            "parent_audit_policy" =>
                target_scope_active ? "REPORT_ONLY_NO_PHYSICS_HARD_GATE" : "LEGACY_HARD_GATE",
            "parent_audit_status" =>
                !target_scope_active ? "NOT_APPLICABLE" :
                parent_audit_exceeded ? "AUDIT_EXCEEDED" : "AUDIT_PASS",
            "target_generalized_norm_maximum_residual" => string(target_norm_residual),
            "target_generalized_norm_worst" => repr(target_norm_worst),
            "target_energy_set_residual_ev" =>
                target_scope_active ? string(target_contract.target_energy_residual) : "0.0",
            "target_energy_set_worst" =>
                target_scope_active ? repr(target_contract.target_energy_worst) : "NOT_APPLICABLE",
            "frozen_energy_set_residual_ev" =>
                target_scope_active ? string(target_contract.frozen_energy_residual) : "0.0",
            "frozen_energy_set_worst" =>
                target_scope_active ? repr(target_contract.frozen_energy_worst) : "NOT_APPLICABLE",
            "parent_energy_set_audit_residual_ev" =>
                target_scope_active ? string(target_contract.parent_energy_residual) : "0.0",
            "parent_energy_set_audit_worst" =>
                target_scope_active ? repr(target_contract.parent_energy_worst) : "NOT_APPLICABLE",
            "parent_energy_set_audit_status" =>
                target_scope_active ? string(target_contract.parent_energy_status) :
                "NOT_APPLICABLE",
            "raw_group_law_UU_UA_AU_AA" => join(group_residuals, ","),
            "block_leakage_gate" =>
                target_scope_active ? "four_independent_target_leakage_weights" :
                weighted_partition ? "near_block_leakage" : "nondegenerate_block_leakage",
            "target_leakage_semantics" => TARGET_LEAKAGE_WEIGHT_SEMANTICS,
            "target_leakage_formula_definition" => TARGET_LEAKAGE_WEIGHT_FORMULA_DEFINITION,
            "target_leakage_threshold" => string(thresholds.target_leakage_weight),
            "far_band_coupling_qualification" =>
                weighted_partition ? "report_only_post_gauge_covariance_authoritative" : "legacy",
            "raw_group_law_worst_cases" => repr(group_worst_cases),
            "raw_projective_group_law_UU_UA_AU_AA" => join(projective_group_residuals, ","),
            "raw_cocycle_phase_UU_UA_AU_AA" => join(cocycle_phase_residuals, ","),
            "raw_projective_group_law_worst_cases" => repr(projective_worst_cases),
            "frozen_raw_group_law_UU_UA_AU_AA" => join(frozen_group_residuals, ","),
            "frozen_raw_group_law_worst_cases" => repr(frozen_group_worst_cases),
            "frozen_raw_projective_group_law_UU_UA_AU_AA" =>
                join(frozen_projective_group_residuals, ","),
            "frozen_raw_cocycle_phase_UU_UA_AU_AA" => join(frozen_cocycle_phase_residuals, ","),
            "frozen_raw_projective_group_law_worst_cases" => repr(frozen_projective_worst_cases),
            "raw_reciprocal_cocycle_residual" => string(reciprocal_cocycle_residual),
            "parent_audit_raw_group_law_UU_UA_AU_AA" => join(parent_group_residuals, ","),
            "parent_audit_raw_group_law_worst_cases" => repr(parent_group_worst_cases),
            "parent_audit_raw_projective_group_law_UU_UA_AU_AA" =>
                join(parent_projective_group_residuals, ","),
            "parent_audit_raw_cocycle_phase_UU_UA_AU_AA" =>
                join(parent_cocycle_phase_residuals, ","),
            "parent_audit_raw_projective_group_law_worst_cases" =>
                repr(parent_projective_worst_cases),
            "parent_audit_raw_reciprocal_cocycle_residual" =>
                string(parent_reciprocal_cocycle_residual),
            "raw_little_group_spectrum_convention" => "unitary eigvals(B); antiunitary eigvals(B*conj(B)); raw pre-polar energy blocks",
            "raw_little_group_spectrum_record_count" => string(length(little_group_spectra)),
            "paw_sewing_thresholds" => repr(thresholds),
        ),
    )
    for (index, record) in enumerate(little_group_spectra)
        conventions[@sprintf("raw_little_group_spectrum_%06d", index)] = record
    end
    for (key, value) in maxima
        conventions["strict_$(key)_maximum"] = string(value)
    end
    for (key, context) in maximum_contexts
        conventions["strict_$(key)_worst_context"] = context
    end
    if metric isa _QEStrictSewingMetric
        conventions["augmentation_backend"] = "native_qe_upf_beta_q0"
        conventions["qe_metric_kind"] = metric.metric_kind
    else
        conventions["augmentation_backend"] = "native_vasp_potcar_projector_q0"
    end
    if symmetry_inventory !== nothing
        conventions["magnetic_structure"] = string(symmetry_inventory.magnetic)
        conventions["msg_type"] = string(symmetry_inventory.msg_type)
        conventions["msg_uni_number"] =
            symmetry_inventory.uni_number === nothing ? "unavailable" :
            string(symmetry_inventory.uni_number)
        conventions["msg_hall_number"] = string(symmetry_inventory.hall_number)
        conventions["msg_unitary_operation_count"] =
            string(symmetry_inventory.unitary_operation_count)
        conventions["msg_antiunitary_operation_count"] =
            string(symmetry_inventory.antiunitary_operation_count)
        conventions["magnetic_symmetry_tolerance"] = string(symmetry_inventory.symmetry_tolerance)
    end
    conventions["content_authentication"] = "NOT_PERFORMED"
    representation = BandRepresentation(
        "1.5",
        native.source_code,
        native.spinor,
        native.structure.lattice,
        native.reciprocal_lattice,
        native.mp_grid,
        kpoints,
        energies_ev,
        operations,
        mapping,
        shifts,
        sewing,
        labels,
        irreducible,
        full_to_irreducible,
        full_to_operation;
        conventions,
        input_sha256 = Dict{String, String}(),
    )
    return (representation = representation, construction_diagnostics = raw_diagnostics)
end
