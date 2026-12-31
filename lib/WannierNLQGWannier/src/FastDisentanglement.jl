"""Measure the largest excluded-row amplitude in the original Bloch band gauge."""
function _fast_outside_support_error(frames, outer)
    error = 0.0
    for kpoint in axes(frames, 3), band in axes(frames, 1)
        if !(band in outer[kpoint])
            for column in axes(frames, 2)
                error = max(error, abs(frames[band, column, kpoint]))
            end
        end
    end
    return error
end

"""Measure max norm of (I - F F') e_b over frozen Bloch bands, without cancellation."""
function _fast_frozen_residual(frames, frozen)
    error = 0.0
    for kpoint in axes(frames, 3), band in frozen[kpoint]
        square = 0.0
        for row in axes(frames, 1)
            value = zero(ComplexF64)
            for column in axes(frames, 2)
                value += frames[row, column, kpoint] * conj(frames[band, column, kpoint])
            end
            square += abs2(value - (row == band))
        end
        error = max(error, sqrt(square))
    end
    return error
end

# Certify finite isometric subspaces, exact outer support and frozen containment.
function _fast_check_subspace(frames, windows)
    all(isfinite, frames) && _fast_isometry_error(frames) <= 1e-12 ||
        throw(ArgumentError("invalid disentanglement frame isometry"))
    _fast_outside_support_error(frames, windows.outer) == 0.0 ||
        throw(ArgumentError("disentanglement frame leaves outer window"))
    _fast_frozen_residual(frames, windows.frozen) <= 1e-12 ||
        throw(ArgumentError("disentanglement frame loses frozen bands"))
    return nothing
end

"""Polar-project outer AMN, then select free Q P Q eigenvectors with exact frozen columns."""
function _fast_initial_disentanglement_frames(amn, windows)
    nb, nw, nk = size(amn.data)
    frames = zeros(ComplexF64, nb, nw, nk)
    for kpoint in 1:nk
        outer = windows.outer[kpoint]
        frozen = windows.frozen[kpoint]
        free = windows.free[kpoint]
        nf = length(frozen)
        needed = nw - nf
        outer_factor = svd(Matrix{ComplexF64}(@view amn.data[outer, :, kpoint]); full = false)
        all(isfinite, outer_factor.S) && minimum(outer_factor.S) > 1e-12 ||
            throw(ArgumentError("rank-deficient outer-window AMN"))
        u_outer = outer_factor.U * outer_factor.Vt
        if nf == 0
            frames[outer, :, kpoint] = u_outer
        else
            for (column, band) in enumerate(frozen)
                frames[band, column, kpoint] = 1.0
            end
            if needed > 0
                if length(free) == needed
                    for column in 1:needed
                        frames[free[column], nf + column, kpoint] = 1.0
                    end
                else
                    free_local = findall(band -> band in free, outer)
                    free_proj = Matrix{ComplexF64}(@view u_outer[free_local, :])
                    free_factor = svd(free_proj; full = true)
                    all(isfinite, free_factor.S) && all(isfinite, free_factor.U) ||
                        throw(ArgumentError("nonfinite free-window AMN spectrum"))
                    frames[free, (nf + 1):nw, kpoint] = free_factor.U[:, 1:needed]
                end
            end
        end
    end
    _fast_check_subspace(frames, windows)
    return frames
end

# Precompute frozen contractions and compact free blocks before the SMV hot loop.
function _fast_disentanglement_workspace(frames, windows, mmn, stencil)
    _, nw, nk = size(frames)
    free, frozen = windows.free, windows.frozen
    nfree = length.(free)
    needed = nw .- length.(frozen)
    max_nfree, max_needed = maximum(nfree), maximum(needed)
    m_free_free = Matrix{Matrix{ComplexF64}}(undef, mmn.num_neighbors, nk)
    z_const = [zeros(ComplexF64, count, count) for count in nfree]
    w_in = [zeros(ComplexF64, count, count) for count in nfree]
    w_sum = sum(stencil.weights)
    const_frozen_omega = 0.0
    for kpoint in 1:nk
        frozen_tr_k = 0.0
        for neighbor in 1:mmn.num_neighbors
            target = mmn.neighbors[neighbor, kpoint]
            weight = stencil.weights[neighbor]
            m_free_free[neighbor, kpoint] =
                Matrix{ComplexF64}(@view mmn.data[free[kpoint], free[target], neighbor, kpoint])
            outgoing =
                Matrix{ComplexF64}(@view mmn.data[free[kpoint], frozen[target], neighbor, kpoint])
            incoming =
                Matrix{ComplexF64}(@view mmn.data[frozen[kpoint], free[target], neighbor, kpoint])
            mul!(z_const[kpoint], outgoing, outgoing', weight, 1.0)
            mul!(w_in[target], incoming', incoming, weight, 1.0)
            frozen_tr_k +=
                weight * sum(abs2, @view mmn.data[frozen[kpoint], frozen[target], neighbor, kpoint])
        end
        const_frozen_omega += length(frozen[kpoint]) * w_sum - frozen_tr_k
    end
    for blocks in (z_const, w_in), block in blocks
        _fast_hermitianize!(block)
    end
    f_free =
        [Matrix{ComplexF64}(@view frames[free[k], (length(frozen[k]) + 1):nw, k]) for k in 1:nk]
    eig_size = max(1, max_nfree)
    eig_buf = zeros(ComplexF64, max_nfree, max_nfree)
    eig_vals = zeros(eig_size)
    work = Vector{ComplexF64}(undef, 1)
    rwork = Vector{Float64}(undef, max(1, 3eig_size - 2))
    info = Ref{LinearAlgebra.BlasInt}(0)
    query_buf = max_nfree == 0 ? zeros(ComplexF64, 1, 1) : eig_buf
    _fast_heev!(query_buf, eig_vals, work, rwork, -1, info)
    lwork = Int(real(work[1]))
    resize!(work, lwork)
    return FastDisentanglementWorkspace(
        frames,
        copy(frames),
        m_free_free,
        z_const,
        w_in,
        const_frozen_omega,
        any(!isempty, frozen),
        f_free,
        [zeros(ComplexF64, count, count) for count in nfree],
        [zeros(ComplexF64, count, count) for count in nfree],
        zeros(ComplexF64, max_nfree, max_needed),
        zeros(ComplexF64, max_nfree, max_needed),
        eig_buf,
        eig_vals,
        work,
        rwork,
        lwork,
        info,
        windows.outer,
        frozen,
        free,
    )
end

# Complete a HERK upper triangle and force an exactly real diagonal, without allocation.
function _fast_hermitianize!(matrix)
    @inbounds for column in axes(matrix, 2)
        matrix[column, column] = real(matrix[column, column])
        for row in 1:(column - 1)
            matrix[column, row] = conj(matrix[row, column])
        end
    end
    return nothing
end

"""Assemble compact free Z blocks and exact mean Omega_I, including all frozen traces."""
function _fast_assemble_z_and_omega_i!(dw, mmn, stencil)
    nk = size(dw.frames, 3)
    w_sum = sum(stencil.weights)
    omega_i_sum = dw.const_frozen_omega
    for kpoint in 1:nk
        fk = dw.f_free[kpoint]
        nfree, needed = size(fk)
        needed == 0 && continue
        zk = dw.z_curr[kpoint]
        copyto!(zk, dw.z_const[kpoint])
        for neighbor in 1:mmn.num_neighbors
            target = mmn.neighbors[neighbor, kpoint]
            f_tgt = dw.f_free[target]
            isempty(f_tgt) && continue
            buf = @view dw.neighbor_buf[1:nfree, 1:size(f_tgt, 2)]
            mul!(buf, dw.m_free_free[neighbor, kpoint], f_tgt)
            LinearAlgebra.BLAS.herk!('U', 'N', stencil.weights[neighbor], buf, 1.0, zk)
        end
        _fast_hermitianize!(zk)
        zf = @view dw.zf_buf[1:nfree, 1:needed]
        mul!(zf, zk, fk)
        tr_free = real(LinearAlgebra.dot(fk, zf))
        omega_i_sum += needed * w_sum - tr_free
        if dw.has_frozen
            mul!(zf, dw.w_in[kpoint], fk)
            omega_i_sum -= real(LinearAlgebra.dot(fk, zf))
        end
    end
    omega_i = omega_i_sum / nk
    isfinite(omega_i) || throw(ArgumentError("nonfinite invariant spread"))
    return omega_i
end

"""Advance compact damped SMV projectors; synchronize exact frozen columns and outer zeros."""
function _fast_disentangle_step!(dw, z_mix_ratio, first_step)
    fill!(dw.trial_frames, zero(ComplexF64))
    nw = size(dw.frames, 2)
    for kpoint in axes(dw.frames, 3)
        frozen, free = dw.frozen[kpoint], dw.free[kpoint]
        nf, nfree = length(frozen), length(free)
        needed = nw - nf
        @inbounds for column in 1:nf
            dw.trial_frames[frozen[column], column, kpoint] = 1.0
        end
        needed == 0 && continue
        fk = dw.f_free[kpoint]
        if nfree == needed
            @inbounds for column in 1:needed, row in 1:nfree
                fk[row, column] = row == column
            end
        else
            z_source = dw.z_curr[kpoint]
            if z_mix_ratio < 1.0
                previous = dw.z_prev[kpoint]
                if first_step
                    copyto!(previous, z_source)
                else
                    @. previous = z_mix_ratio * z_source + (1.0 - z_mix_ratio) * previous
                end
                z_source = previous
            end
            @inbounds for column in 1:nfree
                dw.eig_buf[column, column] = real(z_source[column, column])
                for row in 1:(column - 1)
                    value = 0.5 * (z_source[row, column] + conj(z_source[column, row]))
                    dw.eig_buf[row, column] = value
                    dw.eig_buf[column, row] = conj(value)
                end
            end
            _fast_heev!(
                @view(dw.eig_buf[1:nfree, 1:nfree]),
                @view(dw.eig_vals[1:nfree]),
                dw.heev_work,
                dw.heev_rwork,
                dw.heev_lwork,
                dw.heev_info,
            )
            @inbounds for column in 1:needed, row in 1:nfree
                fk[row, column] = dw.eig_buf[row, nfree - column + 1]
            end
        end
        @inbounds for column in 1:needed, row in 1:nfree
            dw.trial_frames[free[row], nf + column, kpoint] = fk[row, column]
        end
    end
    copyto!(dw.frames, dw.trial_frames)
    return nothing
end

"""Run ordinary SMV Z iterations and relative objective-window stopping, retaining history."""
function _fast_disentangle!(
    dw,
    mmn,
    stencil,
    dis_num_iter,
    dis_conv_tol,
    dis_conv_window,
    z_mix_ratio,
)
    omega_i_0 = _fast_assemble_z_and_omega_i!(dw, mmn, stencil)
    history = Float64[omega_i_0]
    sizehint!(history, dis_num_iter + 1)
    z_steps = 0
    z_converged = dis_num_iter == 0
    for step in 1:dis_num_iter
        _fast_disentangle_step!(dw, z_mix_ratio, step == 1)
        z_steps += 1
        push!(history, _fast_assemble_z_and_omega_i!(dw, mmn, stencil))
        if dis_conv_window > 0 &&
           WannierContracts.wannier_stage_stability(history, dis_conv_tol; relative = true) >=
           dis_conv_window
            z_converged = true
            break
        end
    end
    return (;
        z_steps,
        z_converged,
        z_initial_omega_i = omega_i_0,
        z_final_omega_i = last(history),
        z_history = history,
    )
end

"""Canonicalize the selected Hamiltonian then apply the AMN polar gauge inside the same subspace."""
function _fast_extract_and_align_subspace!(frames, eig, amn, windows)
    for kpoint in axes(frames, 3)
        outer = windows.outer[kpoint]
        frame = Matrix{ComplexF64}(@view frames[outer, :, kpoint])
        h_sub = frame' * LinearAlgebra.Diagonal(eig.data[outer, kpoint]) * frame
        h_sub = 0.5 * (h_sub + h_sub')
        spectrum = LinearAlgebra.eigen!(LinearAlgebra.Hermitian(h_sub))
        frame = frame * spectrum.vectors
        overlap = frame' * @view(amn.data[outer, :, kpoint])
        factor = svd(overlap)
        all(isfinite, factor.S) || throw(ArgumentError("nonfinite subspace AMN spectrum"))
        rotation = factor.U * factor.Vt
        all(isfinite, rotation) && norm(rotation' * rotation - I) <= 1e-12 ||
            throw(ArgumentError("invalid subspace AMN polar gauge"))
        fill!(@view(frames[:, :, kpoint]), zero(ComplexF64))
        frames[outer, :, kpoint] = frame * rotation
    end
    _fast_check_subspace(frames, windows)
    return nothing
end
