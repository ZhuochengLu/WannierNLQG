# Cached q=0 augmentation workspace avoiding per-(k,op) allocations.
struct _StrictQEMetricWorkspace
    atom_blocks::Vector{Tuple{UnitRange{Int}, Array{ComplexF64, 4}}}
    q0_hermitian::Bool
    scratch_mm::Matrix{ComplexF64}
    scratch_chan::Matrix{ComplexF64}
    conj_basis_pool::Dict{Tuple{Int, Int}, Matrix{ComplexF64}}
end

# Cached VASP q=0 augmentation workspace avoiding per-(k,op) allocations.
struct _StrictVASPMetricWorkspace
    q0::Matrix{ComplexF64}
    q0_hermitian::Bool
    scratch_mm::Matrix{ComplexF64}
    scratch_chan::Matrix{ComplexF64}
end

# Build reusable QE q=0 augmentation blocks and scratch buffers once per representation build.
function _strict_build_metric_workspace(
    metric::_QEStrictSewingMetric,
    num_bands::Int,
    spin_components::Int,
)
    rounded_zero = (0.0, 0.0, 0.0)
    zero_b = zeros(3)
    atom_blocks = Tuple{UnitRange{Int}, Array{ComplexF64, 4}}[]
    max_atom_channels = 1
    q0_hermitian = true
    for atom in metric.plan.atoms
        dataset = metric.upf_data[atom.atomic_type_label]
        dataset.metric_kind == :norm_conserving && continue
        q0 = get!(
            metric.finite_b_cache,
            (atom.atomic_type_label, rounded_zero, spin_components, metric.spinorbit),
        ) do
            scalar = _qe_finite_b_scalar_matrix(dataset, atom.channels, zero_b)
            _qe_spin_augmentation_matrix(
                scalar,
                dataset,
                atom.channels,
                spin_components,
                metric.spinorbit,
            )
        end
        if q0_hermitian
            for sl in 1:spin_components, sr in 1:spin_components, a in axes(q0, 1), b in axes(q0, 2)
                if !(abs(q0[a, b, sl, sr] - conj(q0[b, a, sr, sl])) <= 1.0e-13)
                    q0_hermitian = false
                    break
                end
            end
        end
        push!(atom_blocks, (atom.channel_range, conj.(q0)))
        max_atom_channels = max(max_atom_channels, length(atom.channel_range))
    end
    return _StrictQEMetricWorkspace(
        atom_blocks,
        q0_hermitian,
        Matrix{ComplexF64}(undef, num_bands, num_bands),
        Matrix{ComplexF64}(undef, num_bands, max_atom_channels),
        Dict{Tuple{Int, Int}, Matrix{ComplexF64}}(),
    )
end

# Build reusable VASP q=0 augmentation cache and scratch buffers once per representation build.
function _strict_build_metric_workspace(
    metric::_VASPStrictSewingMetric,
    num_bands::Int,
    spin_components::Int,
)
    _ = spin_components
    q0 = Matrix{ComplexF64}(metric.paw.q0_augmentation)
    q0_hermitian = isempty(q0) || maximum(abs, q0 - q0') <= 1.0e-13
    return _StrictVASPMetricWorkspace(
        q0,
        q0_hermitian,
        Matrix{ComplexF64}(undef, num_bands, num_bands),
        Matrix{ComplexF64}(undef, num_bands, max(size(q0, 1), 1)),
    )
end

# Copy elementwise complex conjugate into a concrete preallocated destination matrix.
function _strict_conj_matrix!(dest::Matrix{ComplexF64}, src::Matrix{ComplexF64})
    @inbounds for idx in eachindex(src)
        dest[idx] = conj(src[idx])
    end
    return dest
end

# Prepare the concrete target-k projector contraction matrix once per target k-point.
function _strict_prepare_target_basis!(
    workspace::_StrictQEMetricWorkspace,
    metric::_QEStrictSewingMetric,
    target_kpoint::Int,
)
    basis = metric.projector_bases[target_kpoint]::Matrix{ComplexF64}
    basis_key = size(basis)
    conj_basis = get!(workspace.conj_basis_pool, basis_key) do
        Matrix{ComplexF64}(undef, basis_key...)
    end
    return _strict_conj_matrix!(conj_basis, basis)
end

# Prepare the concrete VASP target-k projector contraction matrix once per target k-point.
function _strict_prepare_target_basis!(
    workspace::_StrictVASPMetricWorkspace,
    metric::_VASPStrictSewingMetric,
    target_kpoint::Int,
)
    _ = workspace
    basis = metric.projector_bases[target_kpoint]::Matrix{ComplexF64}
    return Matrix{ComplexF64}(transpose(basis))
end

# Reproject one transformed state set using a concrete pre-prepared target-k projector basis matrix.
function _strict_transformed_projectors_mat!(
    values::Array{ComplexF64, 3},
    basis_op::Matrix{ComplexF64},
    transformed::Array{ComplexF64, 3},
)
    for spin in axes(transformed, 3)
        mul!(@view(values[:, :, spin]), @view(transformed[:, :, spin]), basis_op)
    end
    return values
end

# Reproject one transformed QE state set in the authoritative target-k basis.
function _strict_transformed_projectors(
    metric::_QEStrictSewingMetric,
    target_kpoint::Int,
    transformed::Array{ComplexF64, 3},
)
    basis = metric.projector_bases[target_kpoint]
    conj_basis = conj(basis)
    values = Array{ComplexF64, 3}(
        undef,
        size(transformed, 1),
        metric.plan.num_channels,
        size(transformed, 3),
    )
    for spin in axes(transformed, 3)
        mul!(@view(values[:, :, spin]), @view(transformed[:, :, spin]), conj_basis)
    end
    return values
end

# Reproject one transformed VASP state set in the authoritative target-k basis.
function _strict_transformed_projectors(
    metric::_VASPStrictSewingMetric,
    target_kpoint::Int,
    transformed::Array{ComplexF64, 3},
)
    basis = metric.projector_bases[target_kpoint]
    basis_t = transpose(basis)
    values = Array{ComplexF64, 3}(
        undef,
        size(transformed, 1),
        metric.paw.num_channels,
        size(transformed, 3),
    )
    for spin in axes(transformed, 3)
        mul!(@view(values[:, :, spin]), @view(transformed[:, :, spin]), basis_t)
    end
    return values
end

# Zero-allocation QE q=0 augmentation-only contraction using pre-conjugated Q₀ blocks.
function _strict_augmentation_overlap!(
    augmentation::Matrix{ComplexF64},
    workspace::_StrictQEMetricWorkspace,
    left_projectors::AbstractArray{ComplexF64, 3},
    right_projectors::AbstractArray{ComplexF64, 3},
)
    rows = size(left_projectors, 1)
    cols = size(right_projectors, 1)
    scratch = @view workspace.scratch_mm[1:rows, 1:cols]
    fill!(augmentation, zero(ComplexF64))
    spin_components = size(left_projectors, 3)
    for (channel_range, conj_q0) in workspace.atom_blocks
        nchan = length(channel_range)
        tmp = @view workspace.scratch_chan[1:rows, 1:nchan]
        for spin_left in 1:spin_components, spin_right in 1:spin_components
            mul!(
                tmp,
                @view(left_projectors[:, channel_range, spin_left]),
                @view(conj_q0[:, :, spin_left, spin_right]),
            )
            mul!(scratch, tmp, @view(right_projectors[:, channel_range, spin_right])')
            @inbounds for idx in eachindex(augmentation)
                augmentation[idx] += conj(scratch[idx])
            end
        end
    end
    return augmentation
end

# Zero-allocation VASP q=0 augmentation-only contraction using cached Q₀.
function _strict_augmentation_overlap!(
    augmentation::Matrix{ComplexF64},
    workspace::_StrictVASPMetricWorkspace,
    left_projectors::AbstractArray{ComplexF64, 3},
    right_projectors::AbstractArray{ComplexF64, 3},
)
    rows = size(left_projectors, 1)
    cols = size(right_projectors, 1)
    scratch = @view workspace.scratch_mm[1:rows, 1:cols]
    fill!(augmentation, zero(ComplexF64))
    q0 = workspace.q0
    nchan = size(q0, 1)
    size(left_projectors, 2) == nchan == size(q0, 2) ||
        throw(ArgumentError("PAW_SEWING_PROJECTOR_DIMENSION_MISMATCH: Q₀ dimensions disagree"))
    size(left_projectors, 3) == size(right_projectors, 3) ||
        throw(ArgumentError("PAW_SEWING_SPIN_MISMATCH: projector spin dimensions disagree"))
    tmp = @view workspace.scratch_chan[1:rows, 1:nchan]
    for spin in axes(left_projectors, 3)
        mul!(tmp, @view(left_projectors[:, :, spin]), q0)
        mul!(scratch, tmp, @view(right_projectors[:, :, spin])')
        @inbounds for idx in eachindex(augmentation)
            augmentation[idx] += conj(scratch[idx])
        end
    end
    return augmentation
end

# Zero-allocation QE q=0 augmentation contraction using pre-conjugated Q₀ blocks.
function _strict_metric_overlap!(
    total::Matrix{ComplexF64},
    pseudo::Matrix{ComplexF64},
    augmentation::Matrix{ComplexF64},
    workspace::_StrictQEMetricWorkspace,
    left_coefficients::AbstractArray{ComplexF64, 3},
    right_coefficients::AbstractArray{ComplexF64, 3},
    left_projectors::AbstractArray{ComplexF64, 3},
    right_projectors::AbstractArray{ComplexF64, 3},
)
    rows = size(left_coefficients, 1)
    cols = size(right_coefficients, 1)
    scratch = @view workspace.scratch_mm[1:rows, 1:cols]
    size(left_coefficients, 2) == size(right_coefficients, 2) || throw(
        ArgumentError("PAW_SEWING_PLANE_WAVE_MAPPING_INCOMPLETE: coefficient widths disagree"),
    )
    size(left_coefficients, 3) == size(right_coefficients, 3) ||
        throw(ArgumentError("PAW_SEWING_SPIN_MISMATCH: coefficient spin dimensions disagree"))
    fill!(pseudo, zero(ComplexF64))
    for spin in axes(left_coefficients, 3)
        mul!(scratch, @view(left_coefficients[:, :, spin]), @view(right_coefficients[:, :, spin])')
        @inbounds for idx in eachindex(pseudo)
            pseudo[idx] += conj(scratch[idx])
        end
    end
    _strict_augmentation_overlap!(augmentation, workspace, left_projectors, right_projectors)
    @inbounds for idx in eachindex(total)
        total[idx] = pseudo[idx] + augmentation[idx]
    end
    return total, pseudo, augmentation
end

# Zero-allocation VASP q=0 augmentation contraction using cached Q₀.
function _strict_metric_overlap!(
    total::Matrix{ComplexF64},
    pseudo::Matrix{ComplexF64},
    augmentation::Matrix{ComplexF64},
    workspace::_StrictVASPMetricWorkspace,
    left_coefficients::AbstractArray{ComplexF64, 3},
    right_coefficients::AbstractArray{ComplexF64, 3},
    left_projectors::AbstractArray{ComplexF64, 3},
    right_projectors::AbstractArray{ComplexF64, 3},
)
    rows = size(left_coefficients, 1)
    cols = size(right_coefficients, 1)
    scratch = @view workspace.scratch_mm[1:rows, 1:cols]
    size(left_coefficients, 2) == size(right_coefficients, 2) || throw(
        ArgumentError("PAW_SEWING_PLANE_WAVE_MAPPING_INCOMPLETE: coefficient widths disagree"),
    )
    size(left_coefficients, 3) == size(right_coefficients, 3) ||
        throw(ArgumentError("PAW_SEWING_SPIN_MISMATCH: coefficient spin dimensions disagree"))
    fill!(pseudo, zero(ComplexF64))
    for spin in axes(left_coefficients, 3)
        mul!(scratch, @view(left_coefficients[:, :, spin]), @view(right_coefficients[:, :, spin])')
        @inbounds for idx in eachindex(pseudo)
            pseudo[idx] += conj(scratch[idx])
        end
    end
    _strict_augmentation_overlap!(augmentation, workspace, left_projectors, right_projectors)
    @inbounds for idx in eachindex(total)
        total[idx] = pseudo[idx] + augmentation[idx]
    end
    return total, pseudo, augmentation
end

# Contract the complete QE physical q=0 metric, including SOC augmentation.
function _strict_metric_overlap(
    metric::_QEStrictSewingMetric,
    left_coefficients::Array{ComplexF64, 3},
    right_coefficients::Array{ComplexF64, 3},
    left_projectors::Array{ComplexF64, 3},
    right_projectors::Array{ComplexF64, 3},
)
    pseudo = _strict_pseudo_overlap(left_coefficients, right_coefficients)
    zero_b = zeros(3)
    augmentation = _qe_augmentation_block(
        left_projectors,
        right_projectors,
        metric.upf_data,
        metric.plan,
        zero_b,
        zero_b,
        metric.spinorbit,
        metric.finite_b_cache,
    )
    return pseudo + augmentation, pseudo, augmentation
end

# Contract the complete VASP physical q=0 metric.
function _strict_metric_overlap(
    metric::_VASPStrictSewingMetric,
    left_coefficients::Array{ComplexF64, 3},
    right_coefficients::Array{ComplexF64, 3},
    left_projectors::Array{ComplexF64, 3},
    right_projectors::Array{ComplexF64, 3},
)
    pseudo = _strict_pseudo_overlap(left_coefficients, right_coefficients)
    augmentation =
        _strict_scalar_q0_overlap(left_projectors, right_projectors, metric.paw.q0_augmentation)
    return pseudo + augmentation, pseudo, augmentation
end

# Pre-factorize one Hermitian target Gram block once per k-point.
function _strict_factorize_target_gram(target_gram::AbstractMatrix{ComplexF64})
    all(isfinite, target_gram) ||
        throw(ArgumentError("NONFINITE_TARGET_GRAM: reconstruction target metric is non-finite"))
    hermitian_target_gram = Hermitian(0.5 .* (target_gram + target_gram'))
    decomposition = eigen(hermitian_target_gram)
    maximum_eigenvalue = maximum(decomposition.values)
    rank_threshold = max(size(target_gram)...) * eps(Float64) * max(maximum_eigenvalue, 1.0)
    if minimum(decomposition.values) <= rank_threshold
        return (
            positive_definite = false,
            rank_threshold = rank_threshold,
            factor = nothing,
            gram = Matrix{ComplexF64}(hermitian_target_gram),
        )
    end
    return (
        positive_definite = true,
        rank_threshold = rank_threshold,
        factor = cholesky(hermitian_target_gram),
        gram = Matrix{ComplexF64}(hermitian_target_gram),
    )
end

# Evaluate PAW-S residual weights via exact Gram screening with automatic exact R' S R fallback.
function _strict_screened_reconstruction_diagnostics(
    workspace::Union{_StrictQEMetricWorkspace, _StrictVASPMetricWorkspace},
    target_coefficients::Array{ComplexF64, 3},
    transformed_coefficients::Array{ComplexF64, 3},
    target_projectors::Array{ComplexF64, 3},
    transformed_projectors::Array{ComplexF64, 3},
    target_gram::AbstractMatrix{ComplexF64},
    transformed_gram::AbstractMatrix{ComplexF64},
    raw_block::AbstractMatrix{ComplexF64},
    expansion::AbstractMatrix{ComplexF64},
    min_recon_threshold::Float64,
    min_state_threshold::Float64,
    residual_coeff_pool::Dict{Tuple{Int, Int}, Array{ComplexF64, 3}},
    residual_proj_pool::Dict{Int, Array{ComplexF64, 3}};
    enforce_metric::Bool = true,
    is_qualified::Bool = false,
    target_indices::Union{Nothing, Vector{Int}} = nothing,
    source_indices::Union{Nothing, Vector{Int}} = nothing,
)
    ns = size(raw_block, 2)
    if workspace.q0_hermitian
        # M_res = G_X - B' * C - C' * B + C' * G_T * C (simplifies to G_X - B' * C when G_T * C == B).
        b_adj_c = raw_block' * expansion
        m_gram = if is_qualified
            transformed_gram .- b_adj_c
        else
            gt_c = target_gram * expansion
            transformed_gram .- b_adj_c .- b_adj_c' .+ expansion' * gt_c
        end
        hermitian_gram = Hermitian(0.5 .* (m_gram + m_gram'))
        eigs = eigvals(hermitian_gram)
        min_eig = minimum(eigs)
        max_eig = maximum(eigs)
        max_diag = -Inf
        @inbounds for idx in 1:ns
            d = real(hermitian_gram[idx, idx])
            _strict_exceeds(d, max_diag) && (max_diag = d)
        end
        inv_sqrt_ns = 1.0 / sqrt(Float64(ns))
        c_frob = norm(expansion) * inv_sqrt_ns
        scale = max(
            1.0,
            norm(transformed_gram) * inv_sqrt_ns,
            c_frob * c_frob * (norm(target_gram) * inv_sqrt_ns),
            (norm(raw_block) * inv_sqrt_ns) * c_frob,
        )
        margin = 1.0e-12 * scale
        rw = max(max_eig, 0.0)
        sw = max(max_diag, 0.0)
        if isfinite(min_eig) &&
           isfinite(max_eig) &&
           isfinite(max_diag) &&
           min_eig >= -1.0e-10 + margin &&
           min_eig >= -1.0e-11 &&
           rw + margin < min_recon_threshold &&
           sw + margin < min_state_threshold &&
           sw <= rw + margin
            return (
                reconstruction_leakage_weight = rw,
                state_leakage_weight = sw,
                reconstruction_leakage_amplitude_audit = sqrt(rw),
                state_leakage_amplitude_audit = sqrt(sw),
                minimum_residual_gram_eigenvalue = min_eig,
            )
        end
    end

    # Exact explicit R = X - C^T * T fallback (triggers on record-breakers, near-ties, or indefinite candidates).
    npw = size(transformed_coefficients, 2)
    nspin = size(transformed_coefficients, 3)
    nchan = size(transformed_projectors, 2)
    residual_coefficients = get!(residual_coeff_pool, (ns, npw)) do
        Array{ComplexF64, 3}(undef, ns, npw, nspin)
    end
    residual_projectors = get!(residual_proj_pool, ns) do
        Array{ComplexF64, 3}(undef, ns, nchan, nspin)
    end
    expansion_t = transpose(expansion)
    if target_indices === nothing && source_indices === nothing
        copyto!(residual_coefficients, transformed_coefficients)
        copyto!(residual_projectors, transformed_projectors)
        for spin in 1:nspin
            mul!(
                @view(residual_coefficients[:, :, spin]),
                expansion_t,
                @view(target_coefficients[:, :, spin]),
                -1.0 + 0.0im,
                1.0 + 0.0im,
            )
            mul!(
                @view(residual_projectors[:, :, spin]),
                expansion_t,
                @view(target_projectors[:, :, spin]),
                -1.0 + 0.0im,
                1.0 + 0.0im,
            )
        end
    else
        t_idx = target_indices::Vector{Int}
        s_idx = source_indices::Vector{Int}
        t_coeff_sub = Array{ComplexF64, 3}(target_coefficients[t_idx, :, :])
        t_proj_sub = Array{ComplexF64, 3}(target_projectors[t_idx, :, :])
        for spin in 1:nspin
            @inbounds for g in 1:npw, i in 1:ns
                residual_coefficients[i, g, spin] = transformed_coefficients[s_idx[i], g, spin]
            end
            @inbounds for c in 1:nchan, i in 1:ns
                residual_projectors[i, c, spin] = transformed_projectors[s_idx[i], c, spin]
            end
            mul!(
                @view(residual_coefficients[:, :, spin]),
                expansion_t,
                @view(t_coeff_sub[:, :, spin]),
                -1.0 + 0.0im,
                1.0 + 0.0im,
            )
            mul!(
                @view(residual_projectors[:, :, spin]),
                expansion_t,
                @view(t_proj_sub[:, :, spin]),
                -1.0 + 0.0im,
                1.0 + 0.0im,
            )
        end
    end
    overlap = Matrix{ComplexF64}(undef, ns, ns)
    pseudo_tmp = Matrix{ComplexF64}(undef, ns, ns)
    aug_tmp = Matrix{ComplexF64}(undef, ns, ns)
    _strict_metric_overlap!(
        overlap,
        pseudo_tmp,
        aug_tmp,
        workspace,
        residual_coefficients,
        residual_coefficients,
        residual_projectors,
        residual_projectors,
    )
    hermitian_overlap = Hermitian(0.5 .* (overlap + overlap'))
    eigenvalues = eigvals(hermitian_overlap)
    diagonal = real.(diag(hermitian_overlap))
    minimum_eigenvalue = minimum(eigenvalues)
    if minimum_eigenvalue < -1.0e-10
        enforce_metric &&
            throw(ArgumentError("PAW_SEWING_METRIC_INDEFINITE: reconstruction has negative S norm"))
        return (
            reconstruction_leakage_weight = Inf,
            state_leakage_weight = Inf,
            reconstruction_leakage_amplitude_audit = Inf,
            state_leakage_amplitude_audit = Inf,
            minimum_residual_gram_eigenvalue = minimum_eigenvalue,
        )
    end
    reconstruction_weight = max(maximum(eigenvalues), 0.0)
    state_weight = max(maximum(diagonal), 0.0)
    state_weight <= reconstruction_weight + 64 * eps(max(reconstruction_weight, 1.0)) || throw(
        ArgumentError(
            "PAW_SEWING_WEIGHT_ORDER_HOLD: state leakage weight exceeds reconstruction weight",
        ),
    )
    return (
        reconstruction_leakage_weight = reconstruction_weight,
        state_leakage_weight = state_weight,
        reconstruction_leakage_amplitude_audit = sqrt(reconstruction_weight),
        state_leakage_amplitude_audit = sqrt(state_weight),
        minimum_residual_gram_eigenvalue = minimum_eigenvalue,
    )
end

"""Evaluate PAW-S residual weights for one supplied target-basis coefficient map."""
function _strict_reconstruction_residual_diagnostics(
    metric::_AbstractStrictSewingMetric,
    target_coefficients::Array{ComplexF64, 3},
    transformed_coefficients::Array{ComplexF64, 3},
    target_projectors::Array{ComplexF64, 3},
    transformed_projectors::Array{ComplexF64, 3},
    expansion::Matrix{ComplexF64},
    ;
    enforce_metric::Bool = true,
)
    residual_coefficients = copy(transformed_coefficients)
    residual_projectors = copy(transformed_projectors)
    expansion_t = transpose(expansion)
    for spin in axes(transformed_coefficients, 3)
        mul!(
            @view(residual_coefficients[:, :, spin]),
            expansion_t,
            @view(target_coefficients[:, :, spin]),
            -1.0 + 0.0im,
            1.0 + 0.0im,
        )
        mul!(
            @view(residual_projectors[:, :, spin]),
            expansion_t,
            @view(target_projectors[:, :, spin]),
            -1.0 + 0.0im,
            1.0 + 0.0im,
        )
    end
    overlap, _, _ = _strict_metric_overlap(
        metric,
        residual_coefficients,
        residual_coefficients,
        residual_projectors,
        residual_projectors,
    )
    hermitian_overlap = Hermitian(0.5 .* (overlap + overlap'))
    eigenvalues = eigvals(hermitian_overlap)
    diagonal = real.(diag(hermitian_overlap))
    minimum_eigenvalue = minimum(eigenvalues)
    if minimum_eigenvalue < -1.0e-10
        enforce_metric &&
            throw(ArgumentError("PAW_SEWING_METRIC_INDEFINITE: reconstruction has negative S norm"))
        return (
            reconstruction_leakage_weight = Inf,
            state_leakage_weight = Inf,
            reconstruction_leakage_amplitude_audit = Inf,
            state_leakage_amplitude_audit = Inf,
            minimum_residual_gram_eigenvalue = minimum_eigenvalue,
        )
    end
    reconstruction_weight = max(maximum(eigenvalues), 0.0)
    state_weight = max(maximum(diagonal), 0.0)
    state_weight <= reconstruction_weight + 64 * eps(max(reconstruction_weight, 1.0)) || throw(
        ArgumentError(
            "PAW_SEWING_WEIGHT_ORDER_HOLD: state leakage weight exceeds reconstruction weight",
        ),
    )
    return (
        reconstruction_leakage_weight = reconstruction_weight,
        state_leakage_weight = state_weight,
        reconstruction_leakage_amplitude_audit = sqrt(reconstruction_weight),
        state_leakage_amplitude_audit = sqrt(state_weight),
        minimum_residual_gram_eigenvalue = minimum_eigenvalue,
    )
end

"""
Return Gram-aware physical residual norms for `g psi - target * C`.

With target states stored by row and `B = <target|S|g psi>`, the qualified
coefficient map is `C = G_target^-1 B`, not `B` itself unless the target frame
is exactly PAW-S orthonormal.  The positive-definite solve makes the result
basis covariant without hiding rank loss behind a pseudoinverse.
"""
function _strict_reconstruction_diagnostics(
    metric::_AbstractStrictSewingMetric,
    target_coefficients::Array{ComplexF64, 3},
    transformed_coefficients::Array{ComplexF64, 3},
    target_projectors::Array{ComplexF64, 3},
    transformed_projectors::Array{ComplexF64, 3},
    raw::Matrix{ComplexF64},
    ;
    enforce_metric::Bool = true,
)
    target_gram, _, _ = _strict_metric_overlap(
        metric,
        target_coefficients,
        target_coefficients,
        target_projectors,
        target_projectors,
    )
    all(isfinite, target_gram) ||
        throw(ArgumentError("NONFINITE_TARGET_GRAM: reconstruction target metric is non-finite"))
    hermitian_target_gram = Hermitian(0.5 .* (target_gram + target_gram'))
    decomposition = eigen(hermitian_target_gram)
    maximum_eigenvalue = maximum(decomposition.values)
    rank_threshold = max(size(target_gram)...) * eps(Float64) * max(maximum_eigenvalue, 1.0)
    if minimum(decomposition.values) <= rank_threshold
        enforce_metric && throw(
            ArgumentError(
                "PAW_SEWING_TARGET_GRAM_RANK_FAILED: reconstruction target Gram is not " *
                "positive definite at threshold $(rank_threshold)",
            ),
        )
        return (
            reconstruction_leakage_weight = Inf,
            state_leakage_weight = Inf,
            reconstruction_leakage_amplitude_audit = Inf,
            state_leakage_amplitude_audit = Inf,
            minimum_residual_gram_eigenvalue = -Inf,
        )
    end
    expansion = cholesky(hermitian_target_gram) \ raw
    return _strict_reconstruction_residual_diagnostics(
        metric,
        target_coefficients,
        transformed_coefficients,
        target_projectors,
        transformed_projectors,
        expansion;
        enforce_metric,
    )
end

# Retain the former direct-B diagnostic as report-only audit evidence.
function _strict_raw_direct_reconstruction_diagnostics(
    metric::_AbstractStrictSewingMetric,
    target_coefficients::Array{ComplexF64, 3},
    transformed_coefficients::Array{ComplexF64, 3},
    target_projectors::Array{ComplexF64, 3},
    transformed_projectors::Array{ComplexF64, 3},
    raw::Matrix{ComplexF64},
    ;
    enforce_metric::Bool = true,
)
    return _strict_reconstruction_residual_diagnostics(
        metric,
        target_coefficients,
        transformed_coefficients,
        target_projectors,
        transformed_projectors,
        raw;
        enforce_metric,
    )
end

# Return the explicit two-way target/complement weights requested by the
# authority contract.  Squared spectral norms are used so the dimensionless
# probability-weight gate is basis invariant inside either subspace.
function _strict_bidirectional_target_complement_leakage(
    raw::Matrix{ComplexF64},
    target_outer::BitVector,
    source_outer::BitVector,
)
    target_indices = findall(target_outer)
    source_indices = findall(source_outer)
    target_complement = findall(.!target_outer)
    source_complement = findall(.!source_outer)
    target_to_complement_amplitude =
        isempty(target_complement) || isempty(source_indices) ? 0.0 :
        opnorm(Matrix{ComplexF64}(@view raw[target_complement, source_indices]), 2)
    complement_to_target_amplitude =
        isempty(target_indices) || isempty(source_complement) ? 0.0 :
        opnorm(Matrix{ComplexF64}(@view raw[target_indices, source_complement]), 2)
    target_to_complement_weight = abs2(target_to_complement_amplitude)
    complement_to_target_weight = abs2(complement_to_target_amplitude)
    return (
        target_to_complement_leakage_weight = target_to_complement_weight,
        complement_to_target_leakage_weight = complement_to_target_weight,
        maximum_leakage_weight = max(target_to_complement_weight, complement_to_target_weight),
        target_to_complement_leakage_amplitude_audit = target_to_complement_amplitude,
        complement_to_target_leakage_amplitude_audit = complement_to_target_amplitude,
    )
end

# Fail closed on a required scoped PAW block before any polar repair.  Keeping
# rank and both isometry directions explicit prevents a rectangular or
# one-sided near-isometry from being promoted as a target representation.
function _strict_required_square_block_diagnostics(
    raw::Matrix{ComplexF64},
    target_indices::Vector{Int},
    source_indices::Vector{Int},
    scope::Symbol,
)
    length(target_indices) == length(source_indices) || throw(
        ArgumentError("PAW_SEWING_TARGET_SUBSPACE_NOT_CLOSED: $(scope) mapped ranks disagree"),
    )
    isempty(source_indices) && return (
        required_rank = 0,
        numerical_rank = 0,
        rank_threshold = 0.0,
        sigma_min = 0.0,
        sigma_max = 0.0,
        left_unitarity_residual = 0.0,
        right_unitarity_residual = 0.0,
    )
    block = Matrix{ComplexF64}(@view raw[target_indices, source_indices])
    singular_values = svdvals(block)
    sigma_max = maximum(singular_values)
    sigma_min = minimum(singular_values)
    rank_threshold = max(size(block)...) * eps(Float64) * max(sigma_max, 1.0)
    numerical_rank = count(>(rank_threshold), singular_values)
    required_rank = length(source_indices)
    numerical_rank == required_rank || throw(
        ArgumentError(
            "PAW_SEWING_TARGET_SUBSPACE_RANK_FAILED: $(scope) numerical rank " *
            "$(numerical_rank) differs from $(required_rank)",
        ),
    )
    identity_matrix = Matrix{ComplexF64}(I, required_rank, required_rank)
    return (
        required_rank,
        numerical_rank,
        rank_threshold,
        sigma_min,
        sigma_max,
        left_unitarity_residual = maximum(abs, block * block' - identity_matrix),
        right_unitarity_residual = maximum(abs, block' * block - identity_matrix),
    )
end

# Validate the ragged authority masks and distinguish target closure from the
# complete-parent energy audit.  Parent mismatch is deliberately returned as
# evidence and never raised here.
function _strict_validate_target_subspace_contract(
    outer_masks::Vector{BitVector},
    frozen_masks::Vector{BitVector},
    energies_ev::Matrix{Float64},
    mapping::Matrix{Int},
    tolerance_ev::Float64;
    enforce_thresholds::Bool = true,
)
    nb, nk = size(energies_ev)
    length(outer_masks) == nk == length(frozen_masks) ||
        throw(ArgumentError("TARGET_SUBSPACE_MASK_KPOINT_MISMATCH"))
    all(isfinite, energies_ev) || throw(ArgumentError("NONFINITE_TARGET_SUBSPACE_ENERGIES"))
    target_energy_residual = 0.0
    frozen_energy_residual = 0.0
    parent_energy_residual = 0.0
    target_worst = (operation = 0, source_kpoint = 0, target_kpoint = 0)
    frozen_worst = target_worst
    parent_worst = target_worst
    outer_sorted = Vector{Vector{Float64}}(undef, nk)
    frozen_sorted = Vector{Vector{Float64}}(undef, nk)
    parent_sorted = Vector{Vector{Float64}}(undef, nk)
    for kpoint in 1:nk
        length(outer_masks[kpoint]) == nb == length(frozen_masks[kpoint]) ||
            throw(ArgumentError("TARGET_SUBSPACE_MASK_BAND_MISMATCH"))
        any(outer_masks[kpoint]) ||
            throw(ArgumentError("TARGET_SUBSPACE_EMPTY: outer mask is empty at k-point $(kpoint)"))
        all((.!frozen_masks[kpoint]) .| outer_masks[kpoint]) || throw(
            ArgumentError(
                "TARGET_SUBSPACE_FROZEN_NOT_CONTAINED: frozen mask escapes outer at k-point $(kpoint)",
            ),
        )
        outer_sorted[kpoint] =
            sort!(Float64[energies_ev[b, kpoint] for b in 1:nb if outer_masks[kpoint][b]])
        frozen_sorted[kpoint] =
            sort!(Float64[energies_ev[b, kpoint] for b in 1:nb if frozen_masks[kpoint][b]])
        parent_sorted[kpoint] = sort!(Vector{Float64}(@view(energies_ev[:, kpoint])))
    end
    for source_kpoint in 1:nk, operation_index in axes(mapping, 1)
        target_kpoint = mapping[operation_index, source_kpoint]
        src_outer = outer_sorted[source_kpoint]
        tgt_outer = outer_sorted[target_kpoint]
        length(src_outer) == length(tgt_outer) || throw(
            ArgumentError(
                "PAW_SEWING_TARGET_SUBSPACE_NOT_CLOSED: outer rank $(length(src_outer)) " *
                "maps to $(length(tgt_outer)); operation=$(operation_index), " *
                "source_kpoint=$(source_kpoint), target_kpoint=$(target_kpoint)",
            ),
        )
        src_frozen = frozen_sorted[source_kpoint]
        tgt_frozen = frozen_sorted[target_kpoint]
        length(src_frozen) == length(tgt_frozen) || throw(
            ArgumentError(
                "PAW_SEWING_FROZEN_SUBSPACE_NOT_CLOSED: frozen rank $(length(src_frozen)) " *
                "maps to $(length(tgt_frozen))",
            ),
        )
        frozen_local = 0.0
        @inbounds for i in eachindex(src_frozen)
            d = abs(src_frozen[i] - tgt_frozen[i])
            _strict_exceeds(d, frozen_local) && (frozen_local = d)
        end
        if _strict_exceeds(frozen_local, frozen_energy_residual)
            frozen_energy_residual = frozen_local
            frozen_worst = (
                operation = operation_index,
                source_kpoint = source_kpoint,
                target_kpoint = target_kpoint,
            )
        end
        target_local = 0.0
        @inbounds for i in eachindex(src_outer)
            d = abs(src_outer[i] - tgt_outer[i])
            _strict_exceeds(d, target_local) && (target_local = d)
        end
        if _strict_exceeds(target_local, target_energy_residual)
            target_energy_residual = target_local
            target_worst = (
                operation = operation_index,
                source_kpoint = source_kpoint,
                target_kpoint = target_kpoint,
            )
        end
        src_parent = parent_sorted[source_kpoint]
        tgt_parent = parent_sorted[target_kpoint]
        parent_local = 0.0
        @inbounds for i in eachindex(src_parent)
            d = abs(src_parent[i] - tgt_parent[i])
            _strict_exceeds(d, parent_local) && (parent_local = d)
        end
        if _strict_exceeds(parent_local, parent_energy_residual)
            parent_energy_residual = parent_local
            parent_worst = (
                operation = operation_index,
                source_kpoint = source_kpoint,
                target_kpoint = target_kpoint,
            )
        end
    end
    !enforce_thresholds ||
        target_energy_residual <= tolerance_ev ||
        throw(
            ArgumentError(
                "PAW_SEWING_TARGET_SUBSPACE_NOT_CLOSED: target energy-set residual " *
                "$(target_energy_residual) exceeds $(tolerance_ev); worst=$(repr(target_worst))",
            ),
        )
    !enforce_thresholds ||
        frozen_energy_residual <= tolerance_ev ||
        throw(
            ArgumentError(
                "PAW_SEWING_FROZEN_SUBSPACE_NOT_CLOSED: frozen energy-set residual " *
                "$(frozen_energy_residual) exceeds $(tolerance_ev); worst=$(repr(frozen_worst))",
            ),
        )
    return (
        target_energy_residual = target_energy_residual,
        target_energy_worst = target_worst,
        frozen_energy_residual = frozen_energy_residual,
        frozen_energy_worst = frozen_worst,
        parent_energy_residual = parent_energy_residual,
        parent_energy_worst = parent_worst,
        parent_energy_status = parent_energy_residual <= tolerance_ev ? :AUDIT_PASS :
                               :AUDIT_EXCEEDED,
    )
end

# Convert one scalar failed strict gate into the public fail-stop classification.
function _strict_sewing_gate(
    metric::AbstractString,
    value::Real,
    threshold::Real;
    context::AbstractString = "NOT_RECORDED",
)
    isfinite(value) && value <= threshold || throw(
        ArgumentError(
            "PAW_SEWING_HOLD: $(metric)=$(value) exceeds frozen threshold $(threshold); " *
            "worst_context=$(context)",
        ),
    )
    return nothing
end

"""Retain a quality check and its action while keeping nonfinite measurements fatal."""
function _paw_sewing_quality_gate!(
    records,
    enforce_thresholds,
    metric,
    value,
    threshold;
    context::AbstractString = "NOT_RECORDED",
)
    isfinite(value) || _strict_sewing_gate(metric, value, threshold; context)
    passed = value <= threshold
    push!(
        records,
        Dict{String, Any}(
            "code" => "PAW_SEWING_QUALITY_CHECK",
            "severity" => passed ? "info" : "error",
            "message" => "Original PAW sewing quality check retained.",
            "context" => Dict{String, String}(
                "stage" => "representation_preparation",
                "metric" => String(metric),
                "value" => string(value),
                "threshold" => string(threshold),
                "gate_result" => passed ? "PASS" : "FAIL",
                "action" =>
                    passed ? "CONTINUE" : enforce_thresholds ? "STOP" : "CONTINUE_STANDARD",
                "construction_policy" => enforce_thresholds ? "strict" : "standard",
                "worst_context" => context,
            ),
        ),
    )
    enforce_thresholds && _strict_sewing_gate(metric, value, threshold; context)
    return nothing
end

"""Reject a necessary polar block with insufficient rank, reusing its computed singular values."""
function _paw_sewing_required_polar_rank(values, dimension)
    all(isfinite, values) ||
        throw(ArgumentError("NONFINITE_SEWING_BLOCK: polar spectrum is nonfinite"))
    threshold = dimension * eps(Float64) * max(maximum(values), 1.0)
    count(>(threshold), values) == dimension || throw(
        ArgumentError(
            "PAW_SEWING_TARGET_SUBSPACE_RANK_FAILED: necessary polar block is rank deficient",
        ),
    )
    return nothing
end

# Apply the frozen group-law tolerance to the numerically reconstructed
# reciprocal-shift cocycle. Floating-point roundoff is not a structural hold.
function _strict_reciprocal_shift_cocycle_gate(
    value::Real,
    threshold::Real;
    root_cause::AbstractString = "PAW_SEWING_HOLD",
    context::AbstractString = "NOT_RECORDED",
)
    isfinite(value) && 0.0 <= value <= threshold || throw(
        ArgumentError(
            "$(root_cause): reciprocal-shift cocycle residual $(value) exceeds frozen " *
            "threshold $(threshold); worst_context=$(context)",
        ),
    )
    return nothing
end
