# Evaluate unregrouped THG coefficients using precomputed (c, b, a) commutators and shared (phi)/(phi, c) vertices.
function _third_harmonic_unregrouped_from_shared!(
    coeff,
    workspace::ThirdHarmonicWorkspace,
    phi::Int,
    c::Int,
    b::Int,
    a::Int,
    w0,
    w1,
    dw0,
    dw1,
    comm0,
    comm1,
    comm_z,
    comm_j,
)
    geometry = workspace.geometry
    occupation = workspace.occupations
    t = geometry.ratios
    g2 = workspace.batch.g2
    _, dy, _, c0, c1, _, _, _, _, _, _, _, _, _ = workspace.matrices
    f1 = occupation.first
    f2 = occupation.second
    count = length(occupation.values)
    fill!(coeff, 0.0 + 0.0im)
    coeff[1, 1] = -im * harmonic_contract(w0, comm0)
    coeff[1, 2] = -im * (harmonic_contract(w1, comm0) + harmonic_contract(w0, comm1))
    coeff[1, 3] = -im * harmonic_contract(w1, comm1)
    coeff[2, 1] = -im * harmonic_contract(dw0, c0) + im * harmonic_contract(w0, comm_z)
    coeff[2, 2] =
        -im * (harmonic_contract(dw1, c0) + harmonic_contract(dw0, c1)) +
        im * harmonic_contract(w1, comm_z) +
        im * harmonic_contract(w0, comm_j)
    coeff[2, 3] = -im * harmonic_contract(dw1, c1) + im * harmonic_contract(w1, comm_j)
    acc31 = 0.0 + 0.0im
    acc32 = 0.0 + 0.0im
    acc33 = 0.0 + 0.0im
    @inbounds for n in 1:count
        fna = f1[n, a]
        fnab = f2[n, a, b]
        for m in 1:count
            m == n && continue
            dw0_g2 = dw0[m, n] * g2[m, n]
            fa = fna - f1[m, a]
            fab = fnab - f2[m, a, b]
            acc31 += dw0_g2 * dy[m, n]
            acc32 += dw0_g2 * t[m, n, b] * fa
            acc33 += w0[m, n] * t[m, n, c] * fab
        end
    end
    coeff[3, 1] = im * acc31
    coeff[3, 2] = im * acc32
    coeff[3, 3] = -0.5im * acc33
    acc44 = 0.0 + 0.0im
    @inbounds for n in 1:count
        acc44 += geometry.hessians[n, phi, c] * f2[n, a, b]
    end
    coeff[4, 4] = (-im / 6.0) * acc44
    return coeff
end

"""
Evaluate A4/G16--G20 by commutator contraction, O(N_b^3), without four-band tensors.

Returns the four unregrouped groups as coefficients indexed by pure pole degree
0:3. All prefactors are Fourier raw units (e=hbar=1); no SI/volume factor is applied.
"""
function third_harmonic_unregrouped!(workspace, policy, energy, component, energies)
    phi, c, b, a = component
    t = workspace.geometry.ratios
    _, _, _, c0, c1, z, j, w0, w1, dw0, dw1, comm0, comm1, tmp = workspace.matrices
    batch = workspace.batch
    @views harmonic_commutator!(comm0, t[:, :, c], c0)
    @views harmonic_commutator!(comm1, t[:, :, c], c1)
    @views harmonic_commutator!(batch.comm_z, t[:, :, c], z)
    @views harmonic_commutator!(batch.comm_j, t[:, :, c], j)
    coeff = @view workspace.coefficients[:, :, 1]
    _third_harmonic_unregrouped_from_shared!(
        coeff,
        workspace,
        phi,
        c,
        b,
        a,
        w0,
        w1,
        dw0,
        dw1,
        comm0,
        comm1,
        batch.comm_z,
        batch.comm_j,
    )
    return workspace
end
