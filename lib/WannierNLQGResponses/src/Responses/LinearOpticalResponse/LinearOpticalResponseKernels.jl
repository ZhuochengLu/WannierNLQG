
const LINEAR_OPTICAL_TERMS = (:drude, :quantum_metric, :berry_curvature, :total)

# Zero-allocation 3x3 spectral pair contraction returned as a flat 9-tuple in column-major (a, b) order.
@inline function _lor_conventional_spectral_pair_9(
    connection::Array{ComplexF64, 3},
    left::UnitRange{Int},
    right::UnitRange{Int},
)
    q11 = 0.0 + 0.0im;
    q21 = 0.0 + 0.0im;
    q31 = 0.0 + 0.0im
    q12 = 0.0 + 0.0im;
    q22 = 0.0 + 0.0im;
    q32 = 0.0 + 0.0im
    q13 = 0.0 + 0.0im;
    q23 = 0.0 + 0.0im;
    q33 = 0.0 + 0.0im
    @inbounds for m in right, n in left
        c_nm1 = connection[n, m, 1]
        c_nm2 = connection[n, m, 2]
        c_nm3 = connection[n, m, 3]
        c_mn1 = connection[m, n, 1]
        c_mn2 = connection[m, n, 2]
        c_mn3 = connection[m, n, 3]
        q11 += c_nm1 * c_mn1
        q21 += c_nm2 * c_mn1
        q31 += c_nm3 * c_mn1
        q12 += c_nm1 * c_mn2
        q22 += c_nm2 * c_mn2
        q32 += c_nm3 * c_mn2
        q13 += c_nm1 * c_mn3
        q23 += c_nm2 * c_mn3
        q33 += c_nm3 * c_mn3
    end
    return (q11, q21, q31, q12, q22, q32, q13, q23, q33)
end

"""Complex optical point conductivity in S m² with shape (energy,a,b,term).

Both resonant and antiresonant poles are retained. Physical linewidths are in eV;
the derivative of the occupation is in inverse eV, distinct from either linewidth.
"""
function linear_optical_response(
    geometry,
    photon_energies;
    projector = false,
    fermi_energy,
    temperature,
    gamma_intra_ev,
    gamma_inter_ev,
    fs_kind = :none,
    eta_fs_ev = 0.0,
)
    nfreq = length(photon_energies)
    result = zeros(ComplexF64, nfreq, 3, 3, length(LINEAR_OPTICAL_TERMS))
    energy = geometry.energies
    blocks = geometry.blocks
    nb = length(energy)
    cov_h = geometry.covariant_hamiltonian
    connection = geometry.connection
    curv = geometry.curvature
    sd = size(connection, 3)
    1 <= sd <= 3 || throw(
        DimensionMismatch(
            "linear_optical_response geometry Cartesian dimension must be in 1:3; got $(sd)",
        ),
    )
    size(connection) == (nb, nb, sd) || throw(
        DimensionMismatch("geometry.connection size $(size(connection)) != ($(nb), $(nb), $(sd))"),
    )
    size(cov_h) == (nb, nb, sd) || throw(
        DimensionMismatch(
            "geometry.covariant_hamiltonian size $(size(cov_h)) != ($(nb), $(nb), $(sd))",
        ),
    )
    size(curv) == (nb, nb, sd, sd) || throw(
        DimensionMismatch("geometry.curvature size $(size(curv)) != ($(nb), $(nb), $(sd), $(sd))"),
    )
    for block in blocks
        !isempty(block) && 1 <= first(block) && last(block) <= nb ||
            throw(BoundsError(energy, block))
    end
    if projector && sd != 3
        throw(
            DimensionMismatch(
                "linear_optical_response projector mode requires 3D geometry; got spatial dimension $(sd)",
            ),
        )
    end
    factor = RESPONSE_CHARGE_C^2 / RESPONSE_HBAR_JS * 1e-20
    photons = Vector{Float64}(undef, nfreq)
    inv_intra = Vector{ComplexF64}(undef, nfreq)
    z_vec = Vector{ComplexF64}(undef, nfreq)
    z2_vec = Vector{ComplexF64}(undef, nfreq)
    all_photons_finite = true
    max_abs_photon = 0.0
    min_nonzero_photon = Inf
    @inbounds for (index, raw_photon) in enumerate(photon_energies)
        photon = Float64(raw_photon)
        photons[index] = photon
        inv_intra[index] = inv(gamma_intra_ev - im * photon)
        z = ComplexF64(photon, gamma_inter_ev)
        z_vec[index] = z
        z2_vec[index] = z * z
        if isfinite(photon)
            ap = abs(photon)
            ap > max_abs_photon && (max_abs_photon = ap)
            ap > 0.0 && ap < min_nonzero_photon && (min_nonzero_photon = ap)
        else
            all_photons_finite = false
        end
    end
    all_inv_intra_finite = all(isfinite, inv_intra)
    safe_inv_intra =
        all_inv_intra_finite &&
        isfinite(gamma_intra_ev) &&
        all_photons_finite &&
        all(idx -> 1.0e-100 <= abs(gamma_intra_ev - im * photons[idx]) <= 1.0e100, 1:nfreq)
    all_z_finite = all(isfinite, z_vec) && all(isfinite, z2_vec)

    # Precompute block occupations once per k point.
    nblocks = length(blocks)
    block_occ = Vector{Float64}(undef, nblocks)
    @inbounds for i in 1:nblocks
        block_occ[i] = response_occupation(energy[first(blocks[i])], fermi_energy, temperature)
    end

    # Term 1: Drude intraband conductivity.
    if projector
        for block in blocks
            derivative = response_fermi_derivative(
                energy[first(block)],
                fermi_energy,
                temperature,
                fs_kind,
                eta_fs_ev,
            )
            velocity = MatrixElements.projector_block_velocity(geometry, block)
            @inbounds for b in 1:3, a in 1:3
                w = factor * derivative * velocity[a, b]
                if safe_inv_intra
                    for index in 1:nfreq
                        result[index, a, b, 1] += w * inv_intra[index]
                    end
                else
                    for index in 1:nfreq
                        result[index, a, b, 1] += w / (gamma_intra_ev - im * photons[index])
                    end
                end
            end
        end
    else
        @inbounds for block in blocks
            for n in block
                derivative = response_fermi_derivative(
                    energy[n],
                    fermi_energy,
                    temperature,
                    fs_kind,
                    eta_fs_ev,
                )
                safe_block_vel = true
                for m in block
                    for a in 1:sd
                        if !(abs(cov_h[n, m, a]) <= 1.0e140 && abs(cov_h[m, n, a]) <= 1.0e140)
                            safe_block_vel = false
                            break
                        end
                    end
                    safe_block_vel || break
                end
                # Preserve 0 * Inf = NaN propagation on overflowing velocity products (e.g. |v| ~ 1e200).
                iszero(derivative) &&
                    isfinite(gamma_intra_ev) &&
                    all_inv_intra_finite &&
                    safe_block_vel &&
                    continue
                if safe_block_vel
                    for b in 1:sd, a in 1:sd
                        acc = 0.0
                        for m in block
                            acc += real(cov_h[n, m, a] * cov_h[m, n, b])
                        end
                        weight = factor * derivative * acc
                        if safe_inv_intra
                            for index in 1:nfreq
                                result[index, a, b, 1] += weight * inv_intra[index]
                            end
                        else
                            for index in 1:nfreq
                                result[index, a, b, 1] +=
                                    weight / (gamma_intra_ev - im * photons[index])
                            end
                        end
                    end
                else
                    for m in block, b in 1:sd, a in 1:sd
                        weight = factor * derivative * real(cov_h[n, m, a] * cov_h[m, n, b])
                        for index in 1:nfreq
                            result[index, a, b, 1] +=
                                weight / (gamma_intra_ev - im * photons[index])
                        end
                    end
                end
            end
        end
    end

    # Term 2 (quantum metric) and interband part of Term 3 (Berry curvature).
    gamma_inter_finite = isfinite(gamma_inter_ev)
    safe_inter_fast =
        all_photons_finite &&
        all_z_finite &&
        gamma_inter_finite &&
        abs(gamma_inter_ev) >= 1.0e-100 &&
        abs(gamma_inter_ev) <= 1.0e100 &&
        max_abs_photon <= 1.0e100 &&
        (min_nonzero_photon == Inf || 2.0 * min_nonzero_photon * abs(gamma_inter_ev) >= 1.0e-200)
    if sd == 3
        @inbounds for i in 1:nblocks
            left = blocks[i]
            e_left = energy[first(left)]
            occ_left = block_occ[i]
            for j in (i + 1):nblocks
                right = blocks[j]
                gap = energy[first(right)] - e_left
                occupation = occ_left - block_occ[j]
                if projector
                    q_mat = projector_spectral_pair(geometry, left, right)
                    q = (
                        q_mat[1, 1],
                        q_mat[2, 1],
                        q_mat[3, 1],
                        q_mat[1, 2],
                        q_mat[2, 2],
                        q_mat[3, 2],
                        q_mat[1, 3],
                        q_mat[2, 3],
                        q_mat[3, 3],
                    )
                else
                    q = _lor_conventional_spectral_pair_9(connection, left, right)
                end
                # Skip exact-zero occupation pairs while preserving invalid-data (NaN/Inf/0-denom) propagation.
                if iszero(occupation) &&
                   isfinite(gap) &&
                   gamma_inter_finite &&
                   all_z_finite &&
                   all(isfinite, q) &&
                   (
                       (safe_inter_fast && abs(gap) <= 1.0e100) || all(idx -> begin
                           d = gap * gap - z2_vec[idx]
                           isfinite(d) && !iszero(d) && isfinite(inv(d))
                       end, 1:nfreq)
                   )
                    continue
                end
                gap2 = gap * gap
                fac_occ = factor * occupation
                two_fac_occ_gap = 2.0 * fac_occ * gap
                two_fac_occ_gap2 = 2.0 * fac_occ * gap2
                rq11 = real(q[1]);
                rq21 = real(q[2]);
                rq31 = real(q[3])
                rq12 = real(q[4]);
                rq22 = real(q[5]);
                rq32 = real(q[6])
                rq13 = real(q[7]);
                rq23 = real(q[8]);
                rq33 = real(q[9])
                iq11 = imag(q[1]);
                iq21 = imag(q[2]);
                iq31 = imag(q[3])
                iq12 = imag(q[4]);
                iq22 = imag(q[5]);
                iq32 = imag(q[6])
                iq13 = imag(q[7]);
                iq23 = imag(q[8]);
                iq33 = imag(q[9])
                for index in 1:nfreq
                    denom = gap2 - z2_vec[index]
                    inv_denom = inv(denom)
                    if isfinite(inv_denom)
                        w_qm = (-im * two_fac_occ_gap) * z_vec[index] * inv_denom
                        w_bc = two_fac_occ_gap2 * inv_denom
                    else
                        w_qm = (-im * two_fac_occ_gap) * z_vec[index] / denom
                        w_bc = two_fac_occ_gap2 / denom
                    end
                    result[index, 1, 1, 2] += w_qm * rq11
                    result[index, 2, 1, 2] += w_qm * rq21
                    result[index, 3, 1, 2] += w_qm * rq31
                    result[index, 1, 2, 2] += w_qm * rq12
                    result[index, 2, 2, 2] += w_qm * rq22
                    result[index, 3, 2, 2] += w_qm * rq32
                    result[index, 1, 3, 2] += w_qm * rq13
                    result[index, 2, 3, 2] += w_qm * rq23
                    result[index, 3, 3, 2] += w_qm * rq33
                    result[index, 1, 1, 3] += w_bc * iq11
                    result[index, 2, 1, 3] += w_bc * iq21
                    result[index, 3, 1, 3] += w_bc * iq31
                    result[index, 1, 2, 3] += w_bc * iq12
                    result[index, 2, 2, 3] += w_bc * iq22
                    result[index, 3, 2, 3] += w_bc * iq32
                    result[index, 1, 3, 3] += w_bc * iq13
                    result[index, 2, 3, 3] += w_bc * iq23
                    result[index, 3, 3, 3] += w_bc * iq33
                end
            end
        end
    else
        q_buf = Matrix{ComplexF64}(undef, sd, sd)
        @inbounds for i in 1:nblocks
            left = blocks[i]
            e_left = energy[first(left)]
            occ_left = block_occ[i]
            for j in (i + 1):nblocks
                right = blocks[j]
                gap = energy[first(right)] - e_left
                occupation = occ_left - block_occ[j]
                fill!(q_buf, 0.0 + 0.0im)
                for b in 1:sd, a in 1:sd
                    acc_q = 0.0 + 0.0im
                    for m in right, n in left
                        acc_q += connection[n, m, a] * connection[m, n, b]
                    end
                    q_buf[a, b] = acc_q
                end
                if iszero(occupation) &&
                   isfinite(gap) &&
                   gamma_inter_finite &&
                   all_z_finite &&
                   all(isfinite, q_buf) &&
                   (
                       (safe_inter_fast && abs(gap) <= 1.0e100) || all(idx -> begin
                           d = gap * gap - z2_vec[idx]
                           isfinite(d) && !iszero(d) && isfinite(inv(d))
                       end, 1:nfreq)
                   )
                    continue
                end
                gap2 = gap * gap
                fac_occ = factor * occupation
                two_fac_occ_gap = 2.0 * fac_occ * gap
                two_fac_occ_gap2 = 2.0 * fac_occ * gap2
                for index in 1:nfreq
                    denom = gap2 - z2_vec[index]
                    inv_denom = inv(denom)
                    if isfinite(inv_denom)
                        w_qm = (-im * two_fac_occ_gap) * z_vec[index] * inv_denom
                        w_bc = two_fac_occ_gap2 * inv_denom
                    else
                        w_qm = (-im * two_fac_occ_gap) * z_vec[index] / denom
                        w_bc = two_fac_occ_gap2 / denom
                    end
                    for b in 1:sd, a in 1:sd
                        qab = q_buf[a, b]
                        result[index, a, b, 2] += w_qm * real(qab)
                        result[index, a, b, 3] += w_bc * imag(qab)
                    end
                end
            end
        end
    end

    # Ambient-curvature contact term combined into Term 3 (Berry curvature).
    contact = zeros(Float64, 3, 3)
    if projector
        for i in 1:nblocks
            occupation = block_occ[i]
            curvature = MatrixElements.projector_block_curvature(geometry, blocks[i])
            @inbounds for b in 1:3, a in 1:3
                contact[a, b] -= factor * occupation * curvature[a, b]
            end
        end
    else
        @inbounds for n in eachindex(energy)
            occ_n = response_occupation(energy[n], fermi_energy, temperature)
            for b in 1:sd, a in 1:sd
                contact[a, b] -= factor * occ_n * real(curv[n, n, a, b])
            end
        end
    end
    @inbounds for b in 1:3, a in 1:3
        c_ab = contact[a, b]
        for index in 1:nfreq
            result[index, a, b, 3] += c_ab
            result[index, a, b, 4] =
                result[index, a, b, 1] + result[index, a, b, 2] + result[index, a, b, 3]
        end
    end
    return result
end

"""Convert positive-frequency conductivity to increments; background only follows full BZ integration."""
function model_dielectric_response(conductivity, photon_energies; integrated::Bool)
    valid=findall(>(0), photon_energies)
    increments=copy(conductivity[valid, :, :, :])
    for (row, index) in enumerate(valid)
        increments[row, :, :, :].*=im/(RESPONSE_EPSILON0*photon_energies[index]/RESPONSE_HBAR_EVS)
    end
    total=copy(increments[:, :, :, end])
    if integrated
        for row in eachindex(valid), a in 1:3
            total[row, a, a]+=1
        end
    end
    return (;
        indices = valid,
        increments,
        total,
        undefined_zero_frequency = findall(iszero, photon_energies),
    )
end
