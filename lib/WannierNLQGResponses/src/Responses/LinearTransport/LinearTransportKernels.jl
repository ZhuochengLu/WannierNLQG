
const LINEAR_TRANSPORT_TERMS = (:drude, :quantum_metric, :berry_curvature, :total)

"""Build every μ-independent dc transport contraction once for one k point."""
function linear_transport_kernel(geometry; projector = false)
    energy = geometry.energies
    drude = Tuple{Float64, Matrix{Float64}}[]
    if projector
        for block in geometry.blocks
            push!(
                drude,
                (
                    energy[first(block)],
                    Matrix{Float64}(MatrixElements.projector_block_velocity(geometry, block)),
                ),
            )
        end
    else
        for block in geometry.blocks, n in block
            weight = zeros(Float64, 3, 3)
            for m in block, b in 1:3, a in 1:3
                weight[a, b] += real(
                    geometry.covariant_hamiltonian[n, m, a] *
                    geometry.covariant_hamiltonian[m, n, b],
                )
            end
            push!(drude, (energy[n], weight))
        end
    end
    interband = Tuple{Float64, Float64, Float64, Matrix{ComplexF64}}[]
    for i in eachindex(geometry.blocks), j in (i + 1):length(geometry.blocks)
        left, right = geometry.blocks[i], geometry.blocks[j]
        push!(
            interband,
            (
                energy[first(left)],
                energy[first(right)],
                energy[first(right)] - energy[first(left)],
                Matrix{ComplexF64}(
                    projector ? projector_spectral_pair(geometry, left, right) :
                    conventional_spectral_pair(geometry, left, right),
                ),
            ),
        )
    end
    contact = Tuple{Float64, Matrix{Float64}}[]
    if projector
        for block in geometry.blocks
            push!(
                contact,
                (
                    energy[first(block)],
                    Matrix{Float64}(MatrixElements.projector_block_curvature(geometry, block)),
                ),
            )
        end
    else
        for n in eachindex(energy)
            curvature = zeros(Float64, 3, 3)
            for b in 1:3, a in 1:3
                curvature[a, b] = real(geometry.curvature[n, n, a, b])
            end
            push!(contact, (energy[n], curvature))
        end
    end
    return (; drude, interband, contact)
end

"""Strict vectorized dc point conductivity in S m², prior to BZ weights and cell volume.

The dimensions are μ, Cartesian, Cartesian, and the named term order
`drude, quantum_metric, berry_curvature, total`. The Berry-curvature channel
combines the ambient-curvature contact and interband Hall summands.
"""
function linear_transport_response(
    geometry;
    projector = false,
    fermi_energies::Vector{Float64},
    temperature,
    gamma_intra_ev,
    gamma_inter_ev,
    fs_kind = :none,
    eta_fs_ev = 0.0,
)
    return _linear_transport_response(
        geometry,
        Val(temperature == 0);
        projector,
        fermi_energies,
        temperature,
        gamma_intra_ev,
        gamma_inter_ev,
        fs_kind,
        eta_fs_ev,
    )
end

# Zero-allocation 3x3 spectral pair contraction returned as a flat 9-tuple in column-major (a, b) order.
@inline function _lt_conventional_spectral_pair_9(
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
        c_nm1 = connection[n, m, 1];
        c_nm2 = connection[n, m, 2];
        c_nm3 = connection[n, m, 3]
        c_mn1 = connection[m, n, 1];
        c_mn2 = connection[m, n, 2];
        c_mn3 = connection[m, n, 3]
        q11 += c_nm1 * c_mn1;
        q21 += c_nm2 * c_mn1;
        q31 += c_nm3 * c_mn1
        q12 += c_nm1 * c_mn2;
        q22 += c_nm2 * c_mn2;
        q32 += c_nm3 * c_mn2
        q13 += c_nm1 * c_mn3;
        q23 += c_nm2 * c_mn3;
        q33 += c_nm3 * c_mn3
    end
    return (q11, q21, q31, q12, q22, q32, q13, q23, q33)
end

# Two bounded specializations: T=0 exact-zero arithmetic and the unchanged
# positive-temperature arithmetic. No physical threshold or band mask is added.
function _linear_transport_response(
    geometry,
    ::Val{SKIP_ZERO};
    projector = false,
    fermi_energies::Vector{Float64},
    temperature,
    gamma_intra_ev,
    gamma_inter_ev,
    fs_kind = :none,
    eta_fs_ev = 0.0,
) where {SKIP_ZERO}
    axis = validate_fermi_energies(fermi_energies)
    nmu = length(axis)
    energy = geometry.energies
    blocks = geometry.blocks
    nb = length(energy)
    cov_h = geometry.covariant_hamiltonian
    connection = geometry.connection
    curv = geometry.curvature
    sd = size(connection, 3)
    1 <= sd <= 3 || throw(
        DimensionMismatch(
            "linear_transport_response geometry Cartesian dimension must be in 1:3; got $(sd)",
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
                "linear_transport_response projector mode requires 3D geometry; got spatial dimension $(sd)",
            ),
        )
    end
    factor = RESPONSE_CHARGE_C^2 / RESPONSE_HBAR_JS * 1e-20
    if projector
        # Keep the four algebraic summands in their original accumulation order so
        # the unchanged total retains its established numerical baseline.
        summands = zeros(Float64, nmu, 3, 3, 5)
        kernel = linear_transport_kernel(geometry; projector = true)
        eligible = if SKIP_ZERO
            [
                isfinite(gap) &&
                    isfinite(gamma_inter_ev) &&
                    !iszero(gap^2 + gamma_inter_ev^2) &&
                    all(isfinite, q) for (_, _, gap, q) in kernel.interband
            ]
        else
            nothing
        end
        for (mu_index, fermi_energy) in enumerate(axis)
            for (energy_val, weight) in kernel.contact
                occupation = response_occupation(energy_val, fermi_energy, temperature)
                @views summands[mu_index, :, :, 1] .-= factor * occupation .* weight
            end
            for (energy_val, weight) in kernel.drude
                derivative = response_fermi_derivative(
                    energy_val,
                    fermi_energy,
                    temperature,
                    fs_kind,
                    eta_fs_ev,
                )
                @views summands[mu_index, :, :, 2] .+=
                    factor * derivative .* weight ./ gamma_intra_ev
            end
            for (index, (left_energy, right_energy, gap, q)) in enumerate(kernel.interband)
                occupation =
                    response_occupation(left_energy, fermi_energy, temperature) -
                    response_occupation(right_energy, fermi_energy, temperature)
                if SKIP_ZERO && eligible[index] && iszero(occupation)
                    continue
                end
                denom = gap * gap + gamma_inter_ev * gamma_inter_ev
                inv_denom = inv(denom)
                if isfinite(inv_denom)
                    w_qm = 2.0 * factor * occupation * gap * gamma_inter_ev * inv_denom
                    w_bc = 2.0 * factor * occupation * (gap * gap) * inv_denom
                else
                    w_qm = 2.0 * factor * occupation * gap * gamma_inter_ev / denom
                    w_bc = 2.0 * factor * occupation * (gap * gap) / denom
                end
                @inbounds for b in 1:3, a in 1:3
                    summands[mu_index, a, b, 3] += w_qm * real(q[a, b])
                    summands[mu_index, a, b, 4] += w_bc * imag(q[a, b])
                end
            end
            @views summands[mu_index, :, :, 5] .=
                dropdims(sum(summands[mu_index, :, :, 1:4]; dims = 3); dims = 3)
        end
        result = zeros(Float64, nmu, 3, 3, length(LINEAR_TRANSPORT_TERMS))
        @views result[:, :, :, 1] .= summands[:, :, :, 2]
        @views result[:, :, :, 2] .= summands[:, :, :, 3]
        @views result[:, :, :, 3] .= summands[:, :, :, 1] .+ summands[:, :, :, 4]
        @views result[:, :, :, 4] .= summands[:, :, :, 5]
        return result
    end

    # Conventional path: zero per-pair heap allocations, precomputed mu-independent weights.
    result = zeros(Float64, nmu, 3, 3, length(LINEAR_TRANSPORT_TERMS))
    nblocks = length(blocks)
    inv_gamma_intra = inv(gamma_intra_ev)
    safe_gamma_intra =
        isfinite(gamma_intra_ev) &&
        isfinite(inv_gamma_intra) &&
        1.0e-100 <= abs(gamma_intra_ev) <= 1.0e100
    gamma2 = gamma_inter_ev * gamma_inter_ev
    gamma_inter_finite = isfinite(gamma_inter_ev)

    # Precompute block occupations for all mu into a compact nblocks x nmu table.
    block_occ = Matrix{Float64}(undef, nblocks, nmu)
    @inbounds for mu_idx in 1:nmu
        mu = axis[mu_idx]
        for i in 1:nblocks
            block_occ[i, mu_idx] = response_occupation(energy[first(blocks[i])], mu, temperature)
        end
    end

    # Contact curvature term (into result[:, :, :, 3]).
    @inbounds for n in eachindex(energy)
        en = energy[n]
        for mu_idx in 1:nmu
            occ = response_occupation(en, axis[mu_idx], temperature)
            w = -factor * occ
            for b in 1:sd, a in 1:sd
                result[mu_idx, a, b, 3] += w * real(curv[n, n, a, b])
            end
        end
    end

    # Drude term (into result[:, :, :, 1]).
    if sd == 3
        @inbounds for block in blocks
            for n in block
                en = energy[n]
                w11 = 0.0;
                w21 = 0.0;
                w31 = 0.0
                w12 = 0.0;
                w22 = 0.0;
                w32 = 0.0
                w13 = 0.0;
                w23 = 0.0;
                w33 = 0.0
                for m in block
                    h_nm1 = cov_h[n, m, 1];
                    h_nm2 = cov_h[n, m, 2];
                    h_nm3 = cov_h[n, m, 3]
                    h_mn1 = cov_h[m, n, 1];
                    h_mn2 = cov_h[m, n, 2];
                    h_mn3 = cov_h[m, n, 3]
                    w11 += real(h_nm1 * h_mn1);
                    w21 += real(h_nm2 * h_mn1);
                    w31 += real(h_nm3 * h_mn1)
                    w12 += real(h_nm1 * h_mn2);
                    w22 += real(h_nm2 * h_mn2);
                    w32 += real(h_nm3 * h_mn2)
                    w13 += real(h_nm1 * h_mn3);
                    w23 += real(h_nm2 * h_mn3);
                    w33 += real(h_nm3 * h_mn3)
                end
                max_w = max(
                    abs(w11),
                    abs(w21),
                    abs(w31),
                    abs(w12),
                    abs(w22),
                    abs(w32),
                    abs(w13),
                    abs(w23),
                    abs(w33),
                )
                safe_w = max_w <= 1.0e100
                for mu_idx in 1:nmu
                    deriv =
                        response_fermi_derivative(en, axis[mu_idx], temperature, fs_kind, eta_fs_ev)
                    if safe_gamma_intra &&
                       safe_w &&
                       (iszero(deriv) || 1.0e-100 <= abs(deriv) <= 1.0e100)
                        scale = factor * deriv * inv_gamma_intra
                        result[mu_idx, 1, 1, 1] += scale * w11
                        result[mu_idx, 2, 1, 1] += scale * w21
                        result[mu_idx, 3, 1, 1] += scale * w31
                        result[mu_idx, 1, 2, 1] += scale * w12
                        result[mu_idx, 2, 2, 1] += scale * w22
                        result[mu_idx, 3, 2, 1] += scale * w32
                        result[mu_idx, 1, 3, 1] += scale * w13
                        result[mu_idx, 2, 3, 1] += scale * w23
                        result[mu_idx, 3, 3, 1] += scale * w33
                    else
                        fw = factor * deriv
                        result[mu_idx, 1, 1, 1] += (fw * w11) / gamma_intra_ev
                        result[mu_idx, 2, 1, 1] += (fw * w21) / gamma_intra_ev
                        result[mu_idx, 3, 1, 1] += (fw * w31) / gamma_intra_ev
                        result[mu_idx, 1, 2, 1] += (fw * w12) / gamma_intra_ev
                        result[mu_idx, 2, 2, 1] += (fw * w22) / gamma_intra_ev
                        result[mu_idx, 3, 2, 1] += (fw * w32) / gamma_intra_ev
                        result[mu_idx, 1, 3, 1] += (fw * w13) / gamma_intra_ev
                        result[mu_idx, 2, 3, 1] += (fw * w23) / gamma_intra_ev
                        result[mu_idx, 3, 3, 1] += (fw * w33) / gamma_intra_ev
                    end
                end
            end
        end
    else
        w_buf = Matrix{Float64}(undef, sd, sd)
        @inbounds for block in blocks
            for n in block
                en = energy[n]
                max_w = 0.0
                for b in 1:sd, a in 1:sd
                    acc = 0.0
                    for m in block
                        acc += real(cov_h[n, m, a] * cov_h[m, n, b])
                    end
                    w_buf[a, b] = acc
                    max_w = max(max_w, abs(acc))
                end
                safe_w = max_w <= 1.0e100
                for mu_idx in 1:nmu
                    deriv =
                        response_fermi_derivative(en, axis[mu_idx], temperature, fs_kind, eta_fs_ev)
                    if safe_gamma_intra &&
                       safe_w &&
                       (iszero(deriv) || 1.0e-100 <= abs(deriv) <= 1.0e100)
                        scale = factor * deriv * inv_gamma_intra
                        for b in 1:sd, a in 1:sd
                            result[mu_idx, a, b, 1] += scale * w_buf[a, b]
                        end
                    else
                        fw = factor * deriv
                        for b in 1:sd, a in 1:sd
                            result[mu_idx, a, b, 1] += (fw * w_buf[a, b]) / gamma_intra_ev
                        end
                    end
                end
            end
        end
    end

    # Interband quantum metric (slot 2) and Berry curvature (slot 3).
    if sd == 3
        @inbounds for i in 1:nblocks
            left = blocks[i]
            e_left = energy[first(left)]
            for j in (i + 1):nblocks
                right = blocks[j]
                gap = energy[first(right)] - e_left
                denom = gap * gap + gamma2
                inv_denom = inv(denom)
                use_inv_denom = isfinite(inv_denom)
                q = _lt_conventional_spectral_pair_9(connection, left, right)
                pair_eligible =
                    SKIP_ZERO &&
                    isfinite(gap) &&
                    gamma_inter_finite &&
                    !iszero(denom) &&
                    all(isfinite, q)
                base_qm = use_inv_denom ? (2.0 * factor * gap * gamma_inter_ev * inv_denom) : 0.0
                base_bc = use_inv_denom ? (2.0 * factor * (gap * gap) * inv_denom) : 0.0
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
                for mu_idx in 1:nmu
                    occupation = block_occ[i, mu_idx] - block_occ[j, mu_idx]
                    if pair_eligible && iszero(occupation)
                        continue
                    end
                    if use_inv_denom
                        w_qm = occupation * base_qm
                        w_bc = occupation * base_bc
                    else
                        w_qm = (2.0 * factor * occupation * gap * gamma_inter_ev) / denom
                        w_bc = (2.0 * factor * occupation * (gap * gap)) / denom
                    end
                    result[mu_idx, 1, 1, 2] += w_qm * rq11
                    result[mu_idx, 2, 1, 2] += w_qm * rq21
                    result[mu_idx, 3, 1, 2] += w_qm * rq31
                    result[mu_idx, 1, 2, 2] += w_qm * rq12
                    result[mu_idx, 2, 2, 2] += w_qm * rq22
                    result[mu_idx, 3, 2, 2] += w_qm * rq32
                    result[mu_idx, 1, 3, 2] += w_qm * rq13
                    result[mu_idx, 2, 3, 2] += w_qm * rq23
                    result[mu_idx, 3, 3, 2] += w_qm * rq33
                    result[mu_idx, 1, 1, 3] += w_bc * iq11
                    result[mu_idx, 2, 1, 3] += w_bc * iq21
                    result[mu_idx, 3, 1, 3] += w_bc * iq31
                    result[mu_idx, 1, 2, 3] += w_bc * iq12
                    result[mu_idx, 2, 2, 3] += w_bc * iq22
                    result[mu_idx, 3, 2, 3] += w_bc * iq32
                    result[mu_idx, 1, 3, 3] += w_bc * iq13
                    result[mu_idx, 2, 3, 3] += w_bc * iq23
                    result[mu_idx, 3, 3, 3] += w_bc * iq33
                end
            end
        end
    else
        q_buf = Matrix{ComplexF64}(undef, sd, sd)
        @inbounds for i in 1:nblocks
            left = blocks[i]
            e_left = energy[first(left)]
            for j in (i + 1):nblocks
                right = blocks[j]
                gap = energy[first(right)] - e_left
                denom = gap * gap + gamma2
                inv_denom = inv(denom)
                use_inv_denom = isfinite(inv_denom)
                for b in 1:sd, a in 1:sd
                    acc_q = 0.0 + 0.0im
                    for m in right, n in left
                        acc_q += connection[n, m, a] * connection[m, n, b]
                    end
                    q_buf[a, b] = acc_q
                end
                pair_eligible =
                    SKIP_ZERO &&
                    isfinite(gap) &&
                    gamma_inter_finite &&
                    !iszero(denom) &&
                    all(isfinite, q_buf)
                base_qm = use_inv_denom ? (2.0 * factor * gap * gamma_inter_ev * inv_denom) : 0.0
                base_bc = use_inv_denom ? (2.0 * factor * (gap * gap) * inv_denom) : 0.0
                for mu_idx in 1:nmu
                    occupation = block_occ[i, mu_idx] - block_occ[j, mu_idx]
                    if pair_eligible && iszero(occupation)
                        continue
                    end
                    if use_inv_denom
                        w_qm = occupation * base_qm
                        w_bc = occupation * base_bc
                    else
                        w_qm = (2.0 * factor * occupation * gap * gamma_inter_ev) / denom
                        w_bc = (2.0 * factor * occupation * (gap * gap)) / denom
                    end
                    for b in 1:sd, a in 1:sd
                        qab = q_buf[a, b]
                        result[mu_idx, a, b, 2] += w_qm * real(qab)
                        result[mu_idx, a, b, 3] += w_bc * imag(qab)
                    end
                end
            end
        end
    end

    @inbounds for b in 1:3, a in 1:3, mu_idx in 1:nmu
        result[mu_idx, a, b, 4] =
            result[mu_idx, a, b, 1] + result[mu_idx, a, b, 2] + result[mu_idx, a, b, 3]
    end
    return result
end
