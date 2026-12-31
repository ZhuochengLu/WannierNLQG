# G24: a single II/III row after canonical pure-frequency cancellation.
function third_harmonic_partition_row!(coeff, policy, energy, numerator, u, xi, d, tau, h)
    pd, _ = harmonic_gap_inverse(policy, d)
    ph, _ = harmonic_gap_inverse(policy, h)
    gx, _ = harmonic_resolvent(policy, energy, d, xi)
    gt, _ = harmonic_resolvent(policy, energy, h, tau)
    coeff[1, 1] += -im * numerator * ((xi / u) * pd * gx * gt - (tau / u) * pd * ph * gt)
    coeff[2, 2] += -im * numerator * pd * ph / u
    return nothing
end

# Evaluate regrouped THG coefficients using precomputed (b, a)/(c, b, a) BLAS commutators and O(N_b^2) contractions.
function _third_harmonic_regrouped_from_shared!(
    coeff,
    workspace::ThirdHarmonicWorkspace,
    phi::Int,
    c::Int,
    b::Int,
    a::Int,
    y_mat,
    w0,
    dw0,
    comm0,
    comm_z,
)
    geometry = workspace.geometry
    occupation = workspace.occupations
    factors = workspace.gap_factors
    batch = workspace.batch
    t = geometry.ratios
    finite = geometry.finite_literature_derivatives
    numerator = geometry.literature_derivative_numerators
    v = geometry.velocities
    grad = geometry.gradients
    hess = geometry.hessians
    fvals = occupation.values
    f1 = occupation.first
    f2 = occupation.second
    p_static = factors.static_gap_principal
    dp_static = factors.static_gap_derivative
    bare_inv = factors.bare_position_inverse
    g1 = batch.g1;
    dg1 = batch.dg1
    g2 = batch.g2
    g3 = batch.g3;
    dg3 = batch.dg3
    m1 = batch.m1;
    m0 = batch.m0
    s1 = batch.s1;
    s2 = batch.s2;
    s3 = batch.s3
    q1 = batch.q1;
    q2 = batch.q2;
    q3 = batch.q3
    r1_mat = batch.r1;
    r2_mat = batch.r2;
    r3_mat = batch.r3
    _, dy, bmat, _, _, z, _, _, _, _, _, _, _, _ = workspace.matrices
    count = length(fvals)

    fill!(coeff, 0.0 + 0.0im)
    c11 = -im * harmonic_contract(w0, comm0)
    c22 = 0.0 + 0.0im
    c33 = 0.0 + 0.0im

    # Sector II (external current diagonal): exact O(N_b^2) contraction of pair commutators M1, M0.
    inv3 = 1.0 / 3.0
    two3 = 2.0 / 3.0
    acc_ii_11 = 0.0 + 0.0im
    acc_ii_22 = 0.0 + 0.0im
    @inbounds for n in 1:count
        vn = v[n, n, phi]
        for l in 1:count
            # Row 1 + Row 2: h1 = E_l - E_n
            t_nlc = t[n, l, c]
            g2_ln = g2[l, n]
            p_ln = p_static[l, n]
            m0_ln = m0[l, n]
            acc_ii_11 += vn * t_nlc * g2_ln * (inv3 * m1[l, n] - two3 * p_ln * m0_ln)
            acc_ii_22 += vn * t_nlc * (inv3 * p_ln * m0_ln)
            # Row 3 + Row 4: h2 = E_n - E_l
            t_lnc = t[l, n, c]
            g2_nl = g2[n, l]
            p_nl = p_static[n, l]
            m0_nl = m0[n, l]
            acc_ii_11 += vn * t_lnc * g2_nl * (-inv3 * m1[n, l] + two3 * p_nl * m0_nl)
            acc_ii_22 += vn * t_lnc * (-inv3 * p_nl * m0_nl)
        end
    end
    c11 += -im * acc_ii_11
    c22 += -im * acc_ii_22

    # Sector III + Sector IoR/IoL + Sector Id/J: single O(N_b^2) off-diagonal pass.
    @inbounds for n in 1:count
        vn_diag = v[n, n, phi]
        curv_n = hess[n, phi, c]
        fn = fvals[n]
        fna = f1[n, a]
        fnb = f1[n, b]
        fnab = f2[n, a, b]
        gnb = grad[n, b]
        gnc = grad[n, c]
        s1_n = s1[n];
        s2_n = s2[n];
        s3_n = s3[n]
        t_nnb = t[n, n, b];
        t_nnc = t[n, n, c]
        y_nn = y_mat[n, n];
        z_nn = z[n, n]
        for m in 1:count
            m == n && continue
            pd = p_static[m, n]
            dpd = dp_static[m, n]
            g1_mn = g1[m, n];
            dg1_mn = dg1[m, n]
            gm1_mn = g1[n, m];
            dgm1_mn = dg1[n, m]
            g2_mn = g2[m, n];
            gm2_mn = g2[n, m]
            g3_mn = g3[m, n];
            dg3_mn = dg3[m, n]
            v_nm = v[n, m, phi]
            t_mnc = t[m, n, c]
            t_nmc = t[n, m, c]

            # Sector III: exact O(N_b^2) contraction of 1D vectors s1, s2, s3.
            w_iii = v_nm * t_mnc * pd
            c11 += -im * w_iii * (1.5 * g3_mn * (s1_n - s1[m]) - 0.5 * (s2_n - s2[m]))
            c22 += -im * w_iii * (0.5 * (s3_n - s3[m]))

            # Sector IoR/IoL: exact exclusion of l == m and l == n from commutators.
            b_excl =
                bmat[m, n] - (t[m, m, b] * y_mat[m, n] - y_mat[m, m] * t[m, n, b]) -
                (t[m, n, b] * y_nn - y_mat[m, n] * t_nnb)
            z_excl =
                comm_z[m, n] - (t[m, m, c] * z[m, n] - z[m, m] * t_mnc) -
                (t_mnc * z_nn - z[m, n] * t_nnc)
            h1_io = dw0[m, n] * g2_mn * b_excl
            h2_io = -w0[m, n] * z_excl
            dt_diag_c = t[m, m, c] - t_nnc
            r1_excl = -r1_mat[m, n] + dt_diag_c * q1[m, n]
            r2_excl = -r2_mat[m, n] + dt_diag_c * q2[m, n]
            r3_excl = -r3_mat[m, n] + dt_diag_c * q3[m, n]
            w_io = v_nm * pd
            c11 += -im * (h1_io + h2_io + w_io * (3.0 * g3_mn * r1_excl - 2.0 * r2_excl))
            c22 += -im * (w_io * r3_excl)

            # Sector IdR/IdL/IdC and JR/JL/JC.
            f = fn - fvals[m]
            fa = fna - f1[m, a]
            fb = fnb - f1[m, b]
            fab = fnab - f2[m, a, b]
            db = grad[m, b] - gnb
            dc = grad[m, c] - gnc
            t_mna = t[m, n, a]
            t_nma = t[n, m, a]
            t_mnb = t[m, n, b]
            t_nmb = t[n, m, b]
            aplus = t_mna * f * pd
            aminus = -t_nma * f * pd
            fpd = iszero(f) ? 0.0 : f * pd
            forward_pg = optical_derivative_combination(
                finite[m, n, a, b],
                numerator[m, n, a, b],
                bare_inv[m, n],
                fpd,
            )
            reverse_pg = optical_derivative_combination(
                finite[n, m, a, b],
                numerator[n, m, a, b],
                bare_inv[n, m],
                fpd,
            )
            daplus = im * forward_pg + t_mna * fb * pd + t_mna * f * dpd * db
            daminus = -im * reverse_pg - t_nma * fb * pd - t_nma * f * dpd * db
            dpplus = daplus * g1_mn + aplus * dg1_mn * db
            dpminus = daminus * gm1_mn - aminus * dgm1_mn * db
            pa = t_nmb * t_mna
            pb = t_nma * t_mnb
            pc = t_nmc * t_mnb
            pb2 = t_nmb * t_mnc
            pd2 = pd * pd
            r1 = curv_n * f * pd2 * (pa * g1_mn + pb * gm1_mn) / 6.0
            r2 = -vn_diag * (t_nmc * g2_mn * dpplus + dpminus * t_mnc * gm2_mn) * inv3
            r3 = 2.0 * vn_diag * pd * (t_nmc * g2_mn * daplus - daminus * t_mnc * gm2_mn) * inv3
            r4 = -4.0 * vn_diag * fa * pd2 * (pc * g2_mn + pb2 * gm2_mn) * inv3
            l1 = -curv_n * f * pd2 * (pa + pb) / 6.0
            l2 = vn_diag * pd * (-t_nmc * daplus + daminus * t_mnc) * inv3
            l3 = 2.0 * vn_diag * fa * pd2 * (pc + pb2) * inv3
            quadratic = -curv_n * f * pd * (pa - pb) / 6.0 + vn_diag * fa * pd * (pc - pb2) * inv3
            c11 += -im * (r1 + r2 + r3 + r4)
            c22 += -im * (l1 + l2 + l3)
            c33 += -im * quadratic

            # Preserve signed P and task weight before the complete R/Q numerator.
            fapd = iszero(fa) ? 0.0 : fa * pd
            derivative_ratio_weight =
                -im * optical_derivative_combination(
                    finite[n, m, phi, c],
                    numerator[n, m, phi, c],
                    bare_inv[n, m],
                    fapd,
                )
            t_nmphi = t[n, m, phi]
            derivative_ratio_resolvent_weight =
                derivative_ratio_weight * g3_mn - t_nmphi * dg3_mn * dc * pd * fa
            first_j = dw0[m, n] * g2_mn * dy[m, n]
            second_j =
                2.0 * dw0[m, n] * g2_mn * t_mnb * pd * fa -
                3.0 * derivative_ratio_resolvent_weight * t_mnb
            third_j = 4.5 * t_nmphi * t_mnc * pd * fab * g3_mn
            c11 += im * (first_j + second_j + third_j)
            c22 += im * (derivative_ratio_weight * t_mnb - 1.5 * t_nmphi * t_mnc * pd * fab)
            c33 += -0.5im * t_nmphi * t_mnc * fab
        end
    end
    c44 = 0.0 + 0.0im
    @inbounds for n in 1:count
        c44 += hess[n, phi, c] * f2[n, a, b]
    end
    coeff[1, 1] = c11
    coeff[2, 2] = c22
    coeff[3, 3] = c33
    coeff[4, 4] = (-im / 6.0) * c44
    return coeff
end

"""
Independent regular/pole formulation, G21--G25 and theory 0.19--0.38.

EEE sector I uses a masked commutator; II/III and IoR/IoL use exact algebraic
commutator and vector factorizations over precomputed frequency resolvents.
Coefficients use Fourier raw units and conductivity pole classification.
"""
function third_harmonic_regrouped!(workspace, policy, energy, component, energies)
    phi, c, b, a = component
    geometry = workspace.geometry
    occupation = workspace.occupations
    factors = _harmonic_gap_factors!(workspace.gap_factors, policy, energies)
    batch = workspace.batch
    _third_harmonic_resolvents!(batch, policy, Float64(energy), energies)
    t = geometry.ratios
    fvals = occupation.values
    f1 = occupation.first
    p_static = factors.static_gap_principal
    g1 = batch.g1
    g2 = batch.g2
    count = length(energies)
    y, _, _, c0, _, z, _, w0, _, dw0, _, comm0, _, _ = workspace.matrices

    # Prepare single-component pair/triple matrices into batch scratch.
    @inbounds for n in 1:count
        fn = fvals[n]
        for m in 1:count
            a0v = t[m, n, a] * (fn - fvals[m]) * p_static[m, n]
            batch.a0_axes[m, n, a] = a0v
            batch.a1_axes[m, n, a] = a0v * g1[m, n]
        end
    end
    @views harmonic_commutator!(batch.m1, t[:, :, b], batch.a1_axes[:, :, a])
    @views harmonic_commutator!(batch.m0, t[:, :, b], batch.a0_axes[:, :, a])
    s1 = batch.s1;
    s2 = batch.s2;
    s3 = batch.s3
    @inbounds for n in 1:count
        fn = fvals[n]
        acc1 = 0.0 + 0.0im;
        acc2 = 0.0 + 0.0im;
        acc3 = 0.0 + 0.0im
        for p in 1:count
            fpn = fn - fvals[p]
            fnp = -fpn
            t1 = t[n, p, b] * t[p, n, a] * fpn
            t2 = t[n, p, a] * t[p, n, b] * fnp
            g1_pn = g1[p, n];
            p_pn = p_static[p, n]
            g1_np = g1[n, p];
            p_np = p_static[n, p]
            acc1 += t1 * g1_pn - t2 * g1_np
            acc2 += t1 * (p_pn * g1_pn) - t2 * (p_np * g1_np)
            acc3 += t1 * p_pn - t2 * p_np
        end
        s1[n] = acc1;
        s2[n] = acc2;
        s3[n] = acc3
    end
    q1 = batch.q1;
    q2 = batch.q2;
    q3 = batch.q3
    @inbounds for n in 1:count
        fna = f1[n, a]
        for l in 1:count
            w = t[l, n, b] * (fna - f1[l, a])
            g2_ln = g2[l, n];
            p_ln = p_static[l, n]
            q1[l, n] = w * g2_ln
            q2[l, n] = w * (p_ln * g2_ln)
            q3[l, n] = w * p_ln
        end
    end
    @views harmonic_commutator!(comm0, t[:, :, c], c0)
    @views harmonic_commutator!(batch.comm_z, t[:, :, c], z)
    @views harmonic_commutator!(batch.r1, t[:, :, c], q1)
    @views harmonic_commutator!(batch.r2, t[:, :, c], q2)
    @views harmonic_commutator!(batch.r3, t[:, :, c], q3)
    coeff = @view workspace.coefficients[:, :, 2]
    _third_harmonic_regrouped_from_shared!(
        coeff,
        workspace,
        phi,
        c,
        b,
        a,
        y,
        w0,
        dw0,
        comm0,
        batch.comm_z,
    )
    return workspace
end
