# Use Julia's selected LAPACK trampoline and configured integer ABI, never a vendor path.
const FAST_LAPACK_LIBRARY = LinearAlgebra.LAPACK.liblapack

# Call the same zheev ABI as stdlib syev!, with caller-owned work and result arrays.
function _fast_heev!(vectors, values, work, rwork, lwork, info)
    n = LinearAlgebra.BlasInt(size(vectors, 1))
    leading = LinearAlgebra.BlasInt(stride(vectors, 2))
    ccall(
        (LinearAlgebra.BLAS.@blasfunc(zheev_), FAST_LAPACK_LIBRARY),
        Cvoid,
        (
            Ref{UInt8},
            Ref{UInt8},
            Ref{LinearAlgebra.BlasInt},
            Ptr{ComplexF64},
            Ref{LinearAlgebra.BlasInt},
            Ptr{Float64},
            Ptr{ComplexF64},
            Ref{LinearAlgebra.BlasInt},
            Ptr{Float64},
            Ref{LinearAlgebra.BlasInt},
            Clong,
            Clong,
        ),
        'V',
        'U',
        n,
        vectors,
        leading,
        values,
        work,
        LinearAlgebra.BlasInt(lwork),
        rwork,
        info,
        1,
        1,
    )
    iszero(info[]) || throw(ArgumentError("Hermitian eigensystem failed: $(info[])"))
    return nothing
end

# Allocate all gauge, objective, trial and LAPACK storage before optimization.
function _fast_workspace(frames, nn)
    nb, nw, nk = size(frames)
    eig_vectors = zeros(ComplexF64, nw, nw, nk)
    eig_values = zeros(nw, nk)
    work = Vector{ComplexF64}(undef, 1)
    rwork = Vector{Float64}(undef, max(1, 3nw - 2))
    info = Ref{LinearAlgebra.BlasInt}(0)
    _fast_heev!(@view(eig_vectors[:, :, 1]), @view(eig_values[:, 1]), work, rwork, -1, info)
    lwork = Int(real(work[1]))
    resize!(work, lwork)
    return FastGaugeWorkspace(
        frames,
        similar(frames),
        zeros(ComplexF64, nw, nw, nn, nk),
        zeros(ComplexF64, nw, nw, nn, nk),
        zeros(ComplexF64, nw, nw * nn),
        zeros(ComplexF64, nw, nn, nk),
        zeros(ComplexF64, nw),
        zeros(ComplexF64, nw),
        zeros(ComplexF64, nw, nw, nk),
        zeros(ComplexF64, nw, nw, nk),
        zeros(ComplexF64, nw, nw, nk),
        zeros(ComplexF64, nw, nw, nk),
        eig_values,
        eig_vectors,
        work,
        rwork,
        lwork,
        info,
        zeros(ComplexF64, nw, nw),
        zeros(ComplexF64, nw, nw),
        zeros(ComplexF64, nw, nw, nk),
        zeros(ComplexF64, nw, nb),
        zeros(ComplexF64, nw, nw),
        zeros(ComplexF64, nw, nw),
        zeros(nw, nn, nk),
        ones(ComplexF64, nw, nn, nk),
        zeros(nw, 3),
        zeros(nw, 3),
        zeros(nw, 3),
        zeros(nw, 3),
        zeros(nw),
        zeros(nw),
    )
end

"""Refresh dimensionless links as V(k)' M(k,b) V(k+b) in owned workspace storage."""
function _fast_links!(w, mmn)
    for kpoint in axes(w.frames, 3), neighbor in 1:mmn.num_neighbors
        target = mmn.neighbors[neighbor, kpoint]
        mul!(w.raw_left, @view(w.frames[:, :, kpoint])', @view(mmn.data[:, :, neighbor, kpoint]))
        mul!(@view(w.links[:, :, neighbor, kpoint]), w.raw_left, @view(w.frames[:, :, target]))
    end
    return nothing
end

# Recenter the phase chart once per accepted step, outside the trial loop.
function _fast_reference!(w, stencil)
    w.phase_reference .= w.centers
    for kpoint in axes(w.phase, 3), neighbor in axes(w.phase, 2), orbital in axes(w.phase, 1)
        phase =
            w.phase_reference[orbital, 1] * stencil.b_cartesian[1, neighbor, kpoint] +
            w.phase_reference[orbital, 2] * stencil.b_cartesian[2, neighbor, kpoint] +
            w.phase_reference[orbital, 3] * stencil.b_cartesian[3, neighbor, kpoint]
        w.ref_phase[orbital, neighbor, kpoint] = cis(phase)
    end
    return nothing
end

"""Evaluate centered MV spreads in Angstrom squared, mutating phase/center scratch only."""
function _fast_objective!(
    w,
    links,
    stencil,
    symmetry::AbstractFastGaugeSymmetry = FastUnconstrainedGauge(),
)
    fill!(w.center_delta, 0.0)
    fill!(w.spread_raw, 0.0)
    nk = size(links, 4)
    @inbounds for kpoint in 1:nk, neighbor in axes(links, 3), orbital in axes(links, 1)
        diagonal = links[orbital, orbital, neighbor, kpoint]
        isfinite(diagonal) && abs(diagonal) > 1e-12 ||
            return (ok = false, objective = Inf, reason = :SINGULAR_DIAGONAL)
        phi = angle(diagonal * w.ref_phase[orbital, neighbor, kpoint])
        isfinite(phi) && pi - abs(phi) > 1e-6 ||
            return (ok = false, objective = Inf, reason = :NONSMOOTH_PHASE_CHART)
        w.phase[orbital, neighbor, kpoint] = phi
        weight = stencil.weights[neighbor] / nk
        for axis in 1:3
            w.center_delta[orbital, axis] -=
                weight * phi * stencil.b_cartesian[axis, neighbor, kpoint]
        end
        w.spread_raw[orbital] += weight * (1.0 - abs2(diagonal) + phi * phi)
    end
    _fast_finalize_objective!(w, symmetry)
    objective = sum(w.spreads)
    return (ok = isfinite(objective), objective = objective, reason = :NONSMOOTH_PHASE_CHART)
end

"""Evaluate the same centered MV objective using only trial link diagonals."""
function _fast_objective_diagonals!(
    w,
    diag_links,
    stencil,
    symmetry::AbstractFastGaugeSymmetry = FastUnconstrainedGauge(),
)
    fill!(w.center_delta, 0.0)
    fill!(w.spread_raw, 0.0)
    nk = size(diag_links, 3)
    @inbounds for kpoint in 1:nk, neighbor in axes(diag_links, 2), orbital in axes(diag_links, 1)
        diagonal = diag_links[orbital, neighbor, kpoint]
        isfinite(diagonal) && abs(diagonal) > 1e-12 ||
            return (ok = false, objective = Inf, reason = :SINGULAR_DIAGONAL)
        phi = angle(diagonal * w.ref_phase[orbital, neighbor, kpoint])
        isfinite(phi) && pi - abs(phi) > 1e-6 ||
            return (ok = false, objective = Inf, reason = :NONSMOOTH_PHASE_CHART)
        w.phase[orbital, neighbor, kpoint] = phi
        weight = stencil.weights[neighbor] / nk
        for axis in 1:3
            w.center_delta[orbital, axis] -=
                weight * phi * stencil.b_cartesian[axis, neighbor, kpoint]
        end
        w.spread_raw[orbital] += weight * (1.0 - abs2(diagonal) + phi * phi)
    end
    _fast_finalize_objective!(w, symmetry)
    objective = sum(w.spreads)
    return (ok = isfinite(objective), objective = objective, reason = :NONSMOOTH_PHASE_CHART)
end

"""Compute the MV descent generator once per upper entry, using exact anti-Hermiticity."""
function _fast_gradient!(w, stencil, symmetry::AbstractFastGaugeSymmetry = FastUnconstrainedGauge())
    fill!(w.gradient, 0)
    nw, _, nn, nk = size(w.links)
    @inbounds for kpoint in 1:nk, neighbor in 1:nn
        weight = stencil.weights[neighbor]
        for column in 1:nw
            diagonal = w.links[column, column, neighbor, kpoint]
            q =
                weight * (
                    w.phase[column, neighbor, kpoint] +
                    w.center_delta[column, 1] * stencil.b_cartesian[1, neighbor, kpoint] +
                    w.center_delta[column, 2] * stencil.b_cartesian[2, neighbor, kpoint] +
                    w.center_delta[column, 3] * stencil.b_cartesian[3, neighbor, kpoint]
                )
            w.grad_inv_phase[column] = q / diagonal
            w.grad_conj[column] = weight * conj(diagonal)
        end
        for column in 1:nw, row in 1:column
            link_rc = w.links[row, column, neighbor, kpoint]
            link_cr = w.links[column, row, neighbor, kpoint]
            g_rc =
                0.5 * (link_rc * w.grad_conj[column] - conj(link_cr * w.grad_conj[row])) +
                0.5im * (link_rc * w.grad_inv_phase[column] + conj(link_cr * w.grad_inv_phase[row]))
            w.gradient[row, column, kpoint] += g_rc
            if row < column
                w.gradient[column, row, kpoint] -= conj(g_rc)
            end
        end
    end
    w.gradient .*= 4.0 / nk
    _fast_project_gradient!(w, symmetry)
    return nothing
end

# Diagonalize iD once per search direction using the prequeried LAPACK workspace.
function _fast_direction_spectrum!(w, ::FastUnconstrainedGauge = FastUnconstrainedGauge())
    _fast_direction_spectrum_at!(w, axes(w.direction, 3))
    return nothing
end

"""Diagonalize the search direction only at irreducible representatives."""
function _fast_direction_spectrum!(w, symmetry::FastStarGauge)
    _fast_direction_spectrum_at!(w, symmetry.representatives)
    return nothing
end

"""Reuse the caller-owned LAPACK workspace on the selected k-point indices."""
function _fast_direction_spectrum_at!(w, indices)
    for kpoint in indices
        @views w.eig_vecs[:, :, kpoint] .= im .* w.direction[:, :, kpoint]
        _fast_heev!(
            @view(w.eig_vecs[:, :, kpoint]),
            @view(w.eig_vals[:, kpoint]),
            w.heev_work,
            w.heev_rwork,
            w.heev_lwork,
            w.heev_info,
        )
    end
    return nothing
end

"""Form exp(scale D) from the cached Hermitian spectrum, without new factorizations."""
function _fast_rotations!(w, scale, ::FastUnconstrainedGauge = FastUnconstrainedGauge())
    nw = size(w.rotation, 1)
    @inbounds for kpoint in axes(w.rotation, 3)
        for column in 1:nw
            phase = cis(-scale * w.eig_vals[column, kpoint])
            for row in 1:nw
                w.left[row, column] = w.eig_vecs[row, column, kpoint] * phase
            end
        end
        mul!(@view(w.rotation[:, :, kpoint]), w.left, @view(w.eig_vecs[:, :, kpoint])')
    end
    return nothing
end

"""Synthesize IBZ exponentials once, then conjugate them onto each full-BZ star."""
function _fast_rotations!(w, scale, symmetry::FastStarGauge)
    nw = size(w.rotation, 1)
    @inbounds for r in symmetry.representatives
        for column in 1:nw
            phase = cis(-scale * w.eig_vals[column, r])
            for row in 1:nw
                w.left[row, column] = w.eig_vecs[row, column, r] * phase
            end
        end
        mul!(@view(w.star_sum[:, :, r]), w.left, @view(w.eig_vecs[:, :, r])')
    end
    for k in axes(w.rotation, 3)
        r = symmetry.representative_for[k]
        matrix = @view symmetry.conjugator[:, :, k]
        if symmetry.star_antiunitary[k]
            @inbounds for column in 1:nw, row in 1:nw
                w.right[row, column] = conj(w.star_sum[row, column, r])
            end
            mul!(w.left, matrix, w.right)
        else
            mul!(w.left, matrix, @view(w.star_sum[:, :, r]))
        end
        mul!(@view(w.rotation[:, :, k]), w.left, matrix')
    end
    return nothing
end

# Batch the left rotation across all neighbors, then complete each right rotation.
function _fast_trial_links!(w, mmn)
    nw, _, nn, nk = size(w.links)
    for kpoint in 1:nk
        mul!(
            w.left_batch,
            @view(w.rotation[:, :, kpoint])',
            reshape(@view(w.links[:, :, :, kpoint]), nw, nw * nn),
        )
        for neighbor in 1:nn
            target = mmn.neighbors[neighbor, kpoint]
            columns = ((neighbor - 1) * nw + 1):(neighbor * nw)
            mul!(
                @view(w.trial_links[:, :, neighbor, kpoint]),
                @view(w.left_batch[:, columns]),
                @view(w.rotation[:, :, target]),
            )
        end
    end
    return nothing
end

# Reuse trial_links for R_k' M; probe only diagonals of its right-rotated blocks.
function _fast_trial_diagonals!(w, mmn)
    nw, _, nn, nk = size(w.links)
    for kpoint in 1:nk
        mul!(
            reshape(@view(w.trial_links[:, :, :, kpoint]), nw, nw * nn),
            @view(w.rotation[:, :, kpoint])',
            reshape(@view(w.links[:, :, :, kpoint]), nw, nw * nn),
        )
        @inbounds for neighbor in 1:nn
            target = mmn.neighbors[neighbor, kpoint]
            for orbital in 1:nw
                diagonal = zero(ComplexF64)
                for column in 1:nw
                    diagonal +=
                        w.trial_links[orbital, column, neighbor, kpoint] *
                        w.rotation[column, orbital, target]
                end
                w.trial_diag[orbital, neighbor, kpoint] = diagonal
            end
        end
    end
    return nothing
end

# Accept a diagonal trial: rotate frames and finish only the deferred right GEMMs.
function _fast_commit_trial_links!(w, mmn)
    for kpoint in axes(w.frames, 3)
        mul!(
            @view(w.trial_frames[:, :, kpoint]),
            @view(w.frames[:, :, kpoint]),
            @view(w.rotation[:, :, kpoint]),
        )
    end
    copyto!(w.frames, w.trial_frames)
    for kpoint in axes(w.links, 4), neighbor in axes(w.links, 3)
        target = mmn.neighbors[neighbor, kpoint]
        mul!(
            @view(w.links[:, :, neighbor, kpoint]),
            @view(w.trial_links[:, :, neighbor, kpoint]),
            @view(w.rotation[:, :, target]),
        )
    end
    return nothing
end

# Commit frame rotations only after a finite Armijo-accepted link trial.
function _fast_commit_trial!(w)
    for kpoint in axes(w.frames, 3)
        mul!(
            @view(w.trial_frames[:, :, kpoint]),
            @view(w.frames[:, :, kpoint]),
            @view(w.rotation[:, :, kpoint])
        )
    end
    copyto!(w.frames, w.trial_frames)
    copyto!(w.links, w.trial_links)
    return nothing
end

# Measure the terminal Bloch-frame isometry in Frobenius norm.
function _fast_isometry_error(frames)
    return maximum(axes(frames, 3)) do kpoint
        norm(@view(frames[:, :, kpoint])' * @view(frames[:, :, kpoint]) - I)
    end
end

# Apply one terminal finite/isometry gate and refresh any polar-repaired accepted state.
function _fast_terminal!(
    w,
    mmn,
    stencil,
    ::FastUnconstrainedGauge = FastUnconstrainedGauge();
    outer_indices = nothing,
    frozen_indices = nothing,
)
    all(isfinite, w.frames) && all(isfinite, w.centers) && all(isfinite, w.spreads) ||
        throw(ArgumentError("nonfinite terminal localization state"))
    _fast_terminal_windows(w.frames, outer_indices, frozen_indices)
    error = _fast_isometry_error(w.frames)
    error <= 1e-10 || throw(ArgumentError("terminal frame isometry error exceeds 1e-10"))
    if error > 1e-13
        for kpoint in axes(w.frames, 3)
            if outer_indices === nothing
                factor = svd(@view w.frames[:, :, kpoint])
                mul!(@view(w.frames[:, :, kpoint]), factor.U, factor.Vt)
            else
                outer = outer_indices[kpoint]
                factor = svd(@view w.frames[outer, :, kpoint])
                w.frames[outer, :, kpoint] = factor.U * factor.Vt
            end
        end
        _fast_links!(w, mmn)
        evaluation = _fast_objective!(w, w.links, stencil)
        evaluation.ok || throw(ArgumentError("polar-repaired terminal phase chart is invalid"))
        error = _fast_isometry_error(w.frames)
        error <= 1e-10 || throw(ArgumentError("polar repair failed terminal isometry"))
        _fast_terminal_windows(w.frames, outer_indices, frozen_indices)
    end
    return (isometry = error, frame_covariance = 0.0)
end

"""Certify SAWF isometry and covariance, repairing only drift beyond the isometry gate."""
function _fast_terminal!(
    w,
    mmn,
    stencil,
    symmetry::FastStarGauge;
    outer_indices = nothing,
    frozen_indices = nothing,
)
    all(isfinite, w.frames) && all(isfinite, w.centers) && all(isfinite, w.spreads) ||
        throw(ArgumentError("nonfinite terminal localization state"))
    _fast_terminal_windows(w.frames, outer_indices, frozen_indices)
    iso = _fast_isometry_error(w.frames)
    cov = _fast_frame_covariance_error(
        w.frames,
        symmetry.representation,
        symmetry.plan;
        outer_indices,
    )
    if iso > 1e-10
        for r in symmetry.representatives
            if outer_indices === nothing
                factor = svd(@view w.frames[:, :, r])
                mul!(@view(w.frames[:, :, r]), factor.U, factor.Vt)
            else
                outer = outer_indices[r]
                factor = svd(@view w.frames[outer, :, r])
                fill!(@view(w.frames[:, :, r]), zero(ComplexF64))
                w.frames[outer, :, r] = factor.U * factor.Vt
            end
        end
        _fast_expand_sawf_frames!(w.frames, symmetry.representation, symmetry.plan; outer_indices)
        _fast_links!(w, mmn)
        evaluation = _fast_objective!(w, w.links, stencil, symmetry)
        evaluation.ok || throw(ArgumentError("polar-repaired terminal phase chart is invalid"))
        iso = _fast_isometry_error(w.frames)
        cov = _fast_frame_covariance_error(
            w.frames,
            symmetry.representation,
            symmetry.plan;
            outer_indices,
        )
        _fast_terminal_windows(w.frames, outer_indices, frozen_indices)
    end
    iso <= 1e-9 || throw(ArgumentError("terminal SAWF frame isometry error exceeds 1e-9"))
    cov <= symmetry.covariance_tolerance ||
        throw(ArgumentError("terminal SAWF frame covariance error exceeds tolerance"))
    return (isometry = iso, frame_covariance = cov)
end

# Enforce optional window invariants without scanning full-band Step 1 states.
function _fast_terminal_windows(frames, outer, frozen)
    if outer !== nothing
        _fast_outside_support_error(frames, outer) == 0.0 ||
            throw(ArgumentError("terminal frame leaves outer window"))
    end
    if frozen !== nothing
        _fast_frozen_residual(frames, frozen) <= 1e-10 ||
            throw(ArgumentError("terminal frame loses frozen bands"))
    end
    return nothing
end

"""Evaluate centers, spreads, and terminal invariants without entering U localization."""
function _fast_evaluate_without_localization!(
    w::FastGaugeWorkspace,
    mmn::IO.WannierMMN,
    stencil::FastStencilPlan,
    symmetry::AbstractFastGaugeSymmetry = FastUnconstrainedGauge();
    initial_centers = nothing,
    outer_indices = nothing,
    frozen_indices = nothing,
    status = WannierContracts.MAX_ITERATIONS,
    stop::String = "DISENTANGLEMENT_MAX_STEPS_STRICT_HOLD",
)
    _fast_links!(w, mmn)
    if initial_centers !== nothing
        size(initial_centers) == size(w.centers) && all(isfinite, initial_centers) ||
            throw(ArgumentError("initial localization centers have invalid dimensions or values"))
        copyto!(w.centers, initial_centers)
        _fast_reference!(w, stencil)
    end
    evaluation = _fast_objective!(w, w.links, stencil, symmetry)
    out_status = status
    out_stop = stop
    if !evaluation.ok
        out_status =
            evaluation.reason == :SINGULAR_DIAGONAL ? WannierContracts.SINGULAR_LOCALIZATION :
            WannierContracts.LOCALIZATION_FAILED
        out_stop = String(evaluation.reason)
    end
    terminal = _fast_terminal!(w, mmn, stencil, symmetry; outer_indices, frozen_indices)
    return (;
        status = out_status,
        stop = out_stop,
        initial_objective = evaluation.objective,
        u_steps = 0,
        trials = 0,
        failed_trials = 0,
        max_isometry_error = terminal.isometry,
        max_frame_covariance_error = terminal.frame_covariance,
        objective_history = Float64[],
    )
end

# Preallocated ring-buffer workspace for left-trivialized Riemannian L-BFGS on u(N_w) / u(N_w)^G.
struct _FastLBFGSWorkspace
    m::Int
    use_ibz::Bool
    representatives::Vector{Int}
    counts::Vector{Float64}
    s_ring::Array{ComplexF64, 4}
    y_ring::Array{ComplexF64, 4}
    rho_ring::Vector{Float64}
    alpha_buf::Vector{Float64}
    g_curr::Array{ComplexF64, 3}
    g_prev::Array{ComplexF64, 3}
    d_curr::Array{ComplexF64, 3}
    q_buf::Array{ComplexF64, 3}
end

# Preallocate a full-BZ L-BFGS ring buffer for unconstrained localization.
function _fast_lbfgs_workspace(w, symmetry::FastUnconstrainedGauge, m::Int)
    nw, nk = size(w.frames, 2), size(w.frames, 3)
    return _FastLBFGSWorkspace(
        m,
        false,
        collect(1:nk),
        ones(Float64, nk),
        zeros(ComplexF64, nw, nw, nk, m),
        zeros(ComplexF64, nw, nw, nk, m),
        zeros(Float64, m),
        zeros(Float64, m),
        zeros(ComplexF64, nw, nw, nk),
        zeros(ComplexF64, nw, nw, nk),
        zeros(ComplexF64, nw, nw, nk),
        zeros(ComplexF64, nw, nw, nk),
    )
end

# Preallocate an IBZ-only star-weighted L-BFGS ring buffer for SAWF localization.
function _fast_lbfgs_workspace(w, symmetry::FastStarGauge, m::Int)
    nw = size(w.frames, 2)
    reps = symmetry.representatives
    n_slots = length(reps)
    return _FastLBFGSWorkspace(
        m,
        true,
        reps,
        Float64.(symmetry.counts),
        zeros(ComplexF64, nw, nw, n_slots, m),
        zeros(ComplexF64, nw, nw, n_slots, m),
        zeros(Float64, m),
        zeros(Float64, m),
        zeros(ComplexF64, nw, nw, n_slots),
        zeros(ComplexF64, nw, nw, n_slots),
        zeros(ComplexF64, nw, nw, n_slots),
        zeros(ComplexF64, nw, nw, n_slots),
    )
end

# Copy full-BZ or IBZ-representative tangent matrices into the L-BFGS scratch buffer.
function _fast_lbfgs_extract!(
    dst::Array{ComplexF64, 3},
    src::Array{ComplexF64, 3},
    lb::_FastLBFGSWorkspace,
)
    if !lb.use_ibz
        copyto!(dst, src)
        return nothing
    end
    reps = lb.representatives
    @inbounds for slot in eachindex(reps)
        r = reps[slot]
        for j in axes(dst, 2), i in axes(dst, 1)
            dst[i, j, slot] = src[i, j, r]
        end
    end
    return nothing
end

# Write full-BZ or IBZ-representative search directions back into the gauge workspace.
function _fast_lbfgs_scatter!(
    dst::Array{ComplexF64, 3},
    src::Array{ComplexF64, 3},
    lb::_FastLBFGSWorkspace,
)
    if !lb.use_ibz
        copyto!(dst, src)
        return nothing
    end
    reps = lb.representatives
    @inbounds for slot in eachindex(reps)
        r = reps[slot]
        for j in axes(src, 2), i in axes(src, 1)
            dst[i, j, r] = src[i, j, slot]
        end
    end
    return nothing
end

# Compute the real star-weighted Frobenius inner product across active tangent slots.
function _fast_lbfgs_ip(A::Array{ComplexF64, 3}, B::Array{ComplexF64, 3}, counts::Vector{Float64})
    acc = 0.0
    @inbounds for slot in eachindex(counts)
        c = counts[slot]
        s = 0.0
        for j in axes(A, 2), i in axes(A, 1)
            a = A[i, j, slot]
            b = B[i, j, slot]
            s += real(a) * real(b) + imag(a) * imag(b)
        end
        acc += c * s
    end
    return acc
end

# Compute the real star-weighted inner product between ring slot `idx` and buffer `B`.
function _fast_lbfgs_ip_ring(
    ring::Array{ComplexF64, 4},
    idx::Int,
    B::Array{ComplexF64, 3},
    counts::Vector{Float64},
)
    acc = 0.0
    @inbounds for slot in eachindex(counts)
        c = counts[slot]
        s = 0.0
        for j in axes(B, 2), i in axes(B, 1)
            a = ring[i, j, slot, idx]
            b = B[i, j, slot]
            s += real(a) * real(b) + imag(a) * imag(b)
        end
        acc += c * s
    end
    return acc
end

# Compute the real star-weighted squared Frobenius norm of ring slot `idx`.
function _fast_lbfgs_ip_ring_self(ring::Array{ComplexF64, 4}, idx::Int, counts::Vector{Float64})
    acc = 0.0
    @inbounds for slot in eachindex(counts)
        c = counts[slot]
        s = 0.0
        for j in axes(ring, 2), i in axes(ring, 1)
            a = ring[i, j, slot, idx]
            s += abs2(a)
        end
        acc += c * s
    end
    return acc
end

# Accumulate `dst += scale * ring[:, :, :, idx]` in place without allocation.
function _fast_lbfgs_axpy_ring!(
    dst::Array{ComplexF64, 3},
    scale::Float64,
    ring::Array{ComplexF64, 4},
    idx::Int,
)
    @inbounds for slot in axes(dst, 3), j in axes(dst, 2), i in axes(dst, 1)
        dst[i, j, slot] += scale * ring[i, j, slot, idx]
    end
    return nothing
end

# Measure (sy, ss, yy) for s = last_scale * d_curr and y = g_prev - g_curr with zero allocation.
function _fast_lbfgs_pair_stats(
    last_scale::Float64,
    d_curr::Array{ComplexF64, 3},
    g_prev::Array{ComplexF64, 3},
    g_curr::Array{ComplexF64, 3},
    counts::Vector{Float64},
)
    sy = 0.0
    ss = 0.0
    yy = 0.0
    @inbounds for slot in eachindex(counts)
        c = counts[slot]
        sy_s = 0.0
        ss_s = 0.0
        yy_s = 0.0
        for j in axes(d_curr, 2), i in axes(d_curr, 1)
            s_val = last_scale * d_curr[i, j, slot]
            y_val = g_prev[i, j, slot] - g_curr[i, j, slot]
            sy_s += real(s_val) * real(y_val) + imag(s_val) * imag(y_val)
            ss_s += abs2(s_val)
            yy_s += abs2(y_val)
        end
        sy += c * sy_s
        ss += c * ss_s
        yy += c * yy_s
    end
    return sy, ss, yy
end

# Store accepted step/gradient-difference pair `(s, y, 1/sy)` into ring slot `idx`.
function _fast_lbfgs_store_pair!(
    lb::_FastLBFGSWorkspace,
    idx::Int,
    last_scale::Float64,
    sy::Float64,
)
    s_ring, y_ring = lb.s_ring, lb.y_ring
    d_curr, g_prev, g_curr = lb.d_curr, lb.g_prev, lb.g_curr
    @inbounds for slot in axes(d_curr, 3), j in axes(d_curr, 2), i in axes(d_curr, 1)
        s_ring[i, j, slot, idx] = last_scale * d_curr[i, j, slot]
        y_ring[i, j, slot, idx] = g_prev[i, j, slot] - g_curr[i, j, slot]
    end
    lb.rho_ring[idx] = 1.0 / sy
    return nothing
end

"""Localize a fixed subspace by preallocated ring-buffer Riemannian L-BFGS and Armijo search."""
function _fast_localize_lbfgs!(
    w,
    mmn,
    stencil,
    num_iter,
    conv_tol,
    conv_window,
    lbfgs_memory::Int;
    symmetry::AbstractFastGaugeSymmetry = FastUnconstrainedGauge(),
    initial_centers = nothing,
    outer_indices = nothing,
    frozen_indices = nothing,
)
    lbfgs_memory >= 1 || throw(ArgumentError("lbfgs_memory must be at least 1"))
    _fast_links!(w, mmn)
    if initial_centers !== nothing
        size(initial_centers) == size(w.centers) && all(isfinite, initial_centers) ||
            throw(ArgumentError("initial localization centers have invalid dimensions or values"))
        copyto!(w.centers, initial_centers)
        _fast_reference!(w, stencil)
    end
    evaluation = _fast_objective!(w, w.links, stencil, symmetry)
    initial = evaluation.objective
    history = Float64[initial]
    sizehint!(history, num_iter + 1)
    status = WannierContracts.MAX_ITERATIONS
    stop = "MAX_ITERATIONS_REACHED"
    steps, trials, failures = 0, 0, 0
    if !evaluation.ok
        status =
            evaluation.reason == :SINGULAR_DIAGONAL ? WannierContracts.SINGULAR_LOCALIZATION :
            WannierContracts.LOCALIZATION_FAILED
        stop = String(evaluation.reason)
    elseif num_iter == 0
        status = WannierContracts.COMPLETED_WITH_WARNINGS
        stop = "OPTIMIZATION_SKIPPED"
    else
        lb = _fast_lbfgs_workspace(w, symmetry, lbfgs_memory)
        counts = lb.counts
        m = lb.m
        alpha_0 = size(w.frames, 3) / (4.0 * sum(stencil.weights))
        hist_len = 0
        head = 0
        have_prev = false
        last_scale = alpha_0
        for iteration in 1:num_iter
            _fast_reference!(w, stencil)
            evaluation = _fast_objective!(w, w.links, stencil, symmetry)
            if !evaluation.ok
                status = WannierContracts.LOCALIZATION_FAILED
                stop = String(evaluation.reason)
                break
            end
            base = evaluation.objective
            _fast_gradient!(w, stencil, symmetry)
            _fast_lbfgs_extract!(lb.g_curr, w.gradient, lb)
            norm2 = _fast_lbfgs_ip(lb.g_curr, lb.g_curr, counts)
            if iszero(norm2) || (conv_window > 1 && sqrt(norm2 / length(w.gradient)) <= 1e-14)
                status, stop = WannierContracts.COMPLETED, "STATIONARY_GRADIENT"
                break
            end
            if have_prev
                sy, ss, yy =
                    _fast_lbfgs_pair_stats(last_scale, lb.d_curr, lb.g_prev, lb.g_curr, counts)
                if isfinite(sy) &&
                   isfinite(ss) &&
                   isfinite(yy) &&
                   sy > 1e-12 * sqrt(ss * yy) &&
                   yy > 0.0
                    head = (head % m) + 1
                    hist_len = min(hist_len + 1, m)
                    _fast_lbfgs_store_pair!(lb, head, last_scale, sy)
                end
            end
            used_lbfgs = hist_len > 0
            if used_lbfgs
                copyto!(lb.q_buf, lb.g_curr)
                for age in 0:(hist_len - 1)
                    idx = mod1(head - age, m)
                    a_val = lb.rho_ring[idx] * _fast_lbfgs_ip_ring(lb.s_ring, idx, lb.q_buf, counts)
                    lb.alpha_buf[age + 1] = a_val
                    _fast_lbfgs_axpy_ring!(lb.q_buf, -a_val, lb.y_ring, idx)
                end
                yy_last = _fast_lbfgs_ip_ring_self(lb.y_ring, head, counts)
                gamma = (1.0 / lb.rho_ring[head]) / yy_last
                @. lb.d_curr = gamma * lb.q_buf
                for age in (hist_len - 1):-1:0
                    idx = mod1(head - age, m)
                    b_val =
                        lb.rho_ring[idx] * _fast_lbfgs_ip_ring(lb.y_ring, idx, lb.d_curr, counts)
                    _fast_lbfgs_axpy_ring!(lb.d_curr, lb.alpha_buf[age + 1] - b_val, lb.s_ring, idx)
                end
                slope = _fast_lbfgs_ip(lb.g_curr, lb.d_curr, counts)
                dirnorm = _fast_lbfgs_ip(lb.d_curr, lb.d_curr, counts)
                if !(isfinite(slope) && isfinite(dirnorm) && slope > 1e-4 * sqrt(norm2 * dirnorm))
                    copyto!(lb.d_curr, lb.g_curr)
                    slope = norm2
                    hist_len = 0
                    head = 0
                    used_lbfgs = false
                end
            else
                copyto!(lb.d_curr, lb.g_curr)
                slope = norm2
            end
            _fast_lbfgs_scatter!(w.direction, lb.d_curr, lb)
            _fast_direction_spectrum!(w, symmetry)
            scale = used_lbfgs ? 1.0 : alpha_0
            accepted = false
            last_reason = :LINE_SEARCH_FAILED
            for trial in 1:14
                _fast_rotations!(w, scale, symmetry)
                _fast_trial_diagonals!(w, mmn)
                candidate = _fast_objective_diagonals!(w, w.trial_diag, stencil, symmetry)
                trials += 1
                curvature = candidate.objective - base + scale * slope
                quadratic =
                    candidate.ok &&
                    curvature > eps(Float64) * max(1.0, abs(base), abs(candidate.objective)) ?
                    slope * scale^2 / (2 * curvature) : NaN
                if candidate.ok && candidate.objective <= base - 1e-4 * scale * slope + 1e-12
                    _fast_commit_trial_links!(w, mmn)
                    push!(history, candidate.objective)
                    steps += 1
                    accepted = true
                    last_scale = scale
                    break
                end
                failures += 1
                last_reason = candidate.ok ? :LINE_SEARCH_FAILED : candidate.reason
                scale = isfinite(quadratic) ? clamp(quadratic, 0.1scale, 0.5scale) : 0.5scale
            end
            if !accepted && used_lbfgs
                hist_len = 0
                head = 0
                copyto!(lb.d_curr, lb.g_curr)
                slope = norm2
                _fast_lbfgs_scatter!(w.direction, lb.d_curr, lb)
                _fast_direction_spectrum!(w, symmetry)
                scale = alpha_0
                for trial in 1:12
                    _fast_rotations!(w, scale, symmetry)
                    _fast_trial_diagonals!(w, mmn)
                    candidate = _fast_objective_diagonals!(w, w.trial_diag, stencil, symmetry)
                    trials += 1
                    curvature = candidate.objective - base + scale * slope
                    quadratic =
                        candidate.ok &&
                        curvature > eps(Float64) * max(1.0, abs(base), abs(candidate.objective)) ?
                        slope * scale^2 / (2 * curvature) : NaN
                    if candidate.ok && candidate.objective <= base - 1e-4 * scale * slope + 1e-12
                        _fast_commit_trial_links!(w, mmn)
                        push!(history, candidate.objective)
                        steps += 1
                        accepted = true
                        last_scale = scale
                        break
                    end
                    failures += 1
                    last_reason = candidate.ok ? :LINE_SEARCH_FAILED : candidate.reason
                    scale = isfinite(quadratic) ? clamp(quadratic, 0.1scale, 0.5scale) : 0.5scale
                end
            end
            if !accepted
                _fast_objective!(w, w.links, stencil, symmetry)
                status =
                    last_reason == :SINGULAR_DIAGONAL ? WannierContracts.SINGULAR_LOCALIZATION :
                    WannierContracts.LOCALIZATION_FAILED
                stop = String(last_reason)
                break
            end
            copyto!(lb.g_prev, lb.g_curr)
            have_prev = true
            if conv_window > 1 &&
               WannierContracts.wannier_stage_stability(history, conv_tol; relative = false) >=
               conv_window
                status, stop = WannierContracts.COMPLETED, "CONVERGED_OBJECTIVE_WINDOW"
                break
            end
        end
    end
    terminal = _fast_terminal!(w, mmn, stencil, symmetry; outer_indices, frozen_indices)
    return (;
        status,
        stop,
        initial_objective = initial,
        u_steps = steps,
        trials,
        failed_trials = failures,
        max_isometry_error = terminal.isometry,
        max_frame_covariance_error = terminal.frame_covariance,
        objective_history = history,
    )
end

"""Localize a fixed subspace by preallocated Fletcher-Reeves CG or Riemannian L-BFGS with Armijo search."""
function _fast_localize!(
    w,
    mmn,
    stencil,
    num_iter,
    conv_tol,
    conv_window;
    symmetry::AbstractFastGaugeSymmetry = FastUnconstrainedGauge(),
    initial_centers = nothing,
    outer_indices = nothing,
    frozen_indices = nothing,
    u_optimizer::Symbol = :fletcher_reeves,
    lbfgs_memory::Int = 15,
)
    u_optimizer in (:fletcher_reeves, :lbfgs) ||
        throw(ArgumentError("u_optimizer must be :fletcher_reeves or :lbfgs, got :$(u_optimizer)"))
    lbfgs_memory >= 1 || throw(ArgumentError("lbfgs_memory must be at least 1"))
    if u_optimizer === :lbfgs
        return _fast_localize_lbfgs!(
            w,
            mmn,
            stencil,
            num_iter,
            conv_tol,
            conv_window,
            lbfgs_memory;
            symmetry,
            initial_centers,
            outer_indices,
            frozen_indices,
        )
    end
    _fast_links!(w, mmn)
    if initial_centers !== nothing
        size(initial_centers) == size(w.centers) && all(isfinite, initial_centers) ||
            throw(ArgumentError("initial localization centers have invalid dimensions or values"))
        copyto!(w.centers, initial_centers)
        _fast_reference!(w, stencil)
    end
    evaluation = _fast_objective!(w, w.links, stencil, symmetry)
    initial = evaluation.objective
    history = Float64[initial]
    sizehint!(history, num_iter + 1)
    status = WannierContracts.MAX_ITERATIONS
    stop = "MAX_ITERATIONS_REACHED"
    steps, trials, failures = 0, 0, 0
    if !evaluation.ok
        status =
            evaluation.reason == :SINGULAR_DIAGONAL ? WannierContracts.SINGULAR_LOCALIZATION :
            WannierContracts.LOCALIZATION_FAILED
        stop = String(evaluation.reason)
    elseif num_iter == 0
        status = WannierContracts.COMPLETED_WITH_WARNINGS
        stop = "OPTIMIZATION_SKIPPED"
    else
        alpha_0 = size(w.frames, 3) / (4.0 * sum(stencil.weights))
        step_hint = alpha_0
        last_norm = 0.0
        for iteration in 1:num_iter
            _fast_reference!(w, stencil)
            evaluation = _fast_objective!(w, w.links, stencil, symmetry)
            if !evaluation.ok
                status = WannierContracts.LOCALIZATION_FAILED
                stop = String(evaluation.reason)
                break
            end
            base = evaluation.objective
            _fast_gradient!(w, stencil, symmetry)
            norm2 = sum(abs2, w.gradient)
            if iszero(norm2) || (conv_window > 1 && sqrt(norm2 / length(w.gradient)) <= 1e-14)
                status, stop = WannierContracts.COMPLETED, "STATIONARY_GRADIENT"
                break
            end
            restart = iteration == 1 || (iteration - 1) % 20 == 0 || last_norm <= 0
            beta = restart ? 0.0 : norm2 / last_norm
            restart |= !isfinite(beta) || beta > 10.0
            beta = restart ? 0.0 : beta
            @. w.direction = w.gradient + beta * w.previous_direction
            slope = real(LinearAlgebra.dot(w.gradient, w.direction))
            dirnorm = sum(abs2, w.direction)
            if !(slope > 1e-3 * sqrt(norm2 * dirnorm))
                copyto!(w.direction, w.gradient)
                slope = norm2
                restart = true
            end
            restart && (step_hint = alpha_0)
            _fast_direction_spectrum!(w, symmetry)
            scale = step_hint
            accepted = false
            last_reason = :LINE_SEARCH_FAILED
            for trial in 1:12
                _fast_rotations!(w, scale, symmetry)
                _fast_trial_diagonals!(w, mmn)
                candidate = _fast_objective_diagonals!(w, w.trial_diag, stencil, symmetry)
                trials += 1
                curvature = candidate.objective - base + scale * slope
                quadratic =
                    candidate.ok &&
                    curvature > eps(Float64) * max(1.0, abs(base), abs(candidate.objective)) ?
                    slope * scale^2 / (2 * curvature) : NaN
                if candidate.ok && candidate.objective <= base - 1e-4 * scale * slope + 1e-12
                    _fast_commit_trial_links!(w, mmn)
                    push!(history, candidate.objective)
                    steps += 1
                    accepted = true
                    step_hint =
                        isfinite(quadratic) ? clamp(quadratic, 0.25alpha_0, 8alpha_0) : scale
                    break
                end
                failures += 1
                last_reason = candidate.ok ? :LINE_SEARCH_FAILED : candidate.reason
                scale = isfinite(quadratic) ? clamp(quadratic, 0.1scale, 0.5scale) : 0.5scale
            end
            if !accepted
                _fast_objective!(w, w.links, stencil, symmetry)
                status =
                    last_reason == :SINGULAR_DIAGONAL ? WannierContracts.SINGULAR_LOCALIZATION :
                    WannierContracts.LOCALIZATION_FAILED
                stop = String(last_reason)
                break
            end
            copyto!(w.previous_direction, w.direction)
            last_norm = norm2
            if conv_window > 1 &&
               WannierContracts.wannier_stage_stability(history, conv_tol; relative = false) >=
               conv_window
                status, stop = WannierContracts.COMPLETED, "CONVERGED_OBJECTIVE_WINDOW"
                break
            end
        end
    end
    terminal = _fast_terminal!(w, mmn, stencil, symmetry; outer_indices, frozen_indices)
    return (;
        status,
        stop,
        initial_objective = initial,
        u_steps = steps,
        trials,
        failed_trials = failures,
        max_isometry_error = terminal.isometry,
        max_frame_covariance_error = terminal.frame_covariance,
        objective_history = history,
    )
end
