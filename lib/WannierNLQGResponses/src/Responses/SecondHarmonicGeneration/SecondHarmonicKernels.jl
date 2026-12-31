
"""Keep ordinary SHG velocity and endpoint semantics unchanged."""
_second_harmonic_velocity(data)=data.hamiltonian_derivatives
"""Both SHG backends use I0, so a small gap is not an extra error gate."""
_second_harmonic_singular_pair(data, difference)=false
"""Return the declared cutoff inverse for an outer SHG gap."""
_second_harmonic_endpoint_inverse(data, difference)=bare_energy_inverse(difference)
"""Select singleton bands of the shared adjacent-gap BCD partition."""
function _second_harmonic_bcd_enabled(data, n, tolerance)
    energies=data.spectrum.energies
    return (n==1 || energies[n]-energies[n - 1]>tolerance) &&
           (n==length(energies) || energies[n + 1]-energies[n]>tolerance)
end
"""Retain the orthogonal full connection curl and commutators."""
function _second_harmonic_curvature(data, n, bare)
    energies=data.spectrum.energies;
    connection=data.internal_connection
    curvature = zeros(Float64, 3, 3)
    for a in 1:3, b in 1:3
        a == b && continue
        value =
            data.internal_connection_derivatives[n, n, b, a] -
            data.internal_connection_derivatives[n, n, a, b]
        for p in eachindex(energies)
            value +=
                connection[n, p, b] * bare[p, n, a] - bare[n, p, a] * connection[p, n, b] -
                connection[n, p, a] * bare[p, n, b] + bare[n, p, b] * connection[p, n, a] -
                im * (bare[n, p, a] * bare[p, n, b] - bare[n, p, b] * bare[p, n, a])
        end
        curvature[a, b] = real(value)
    end
    return curvature
end
"""Retain the historical orthogonal regularized energy Hessian."""
function _second_harmonic_hessian(data, n, b, c, eta)
    energies=data.spectrum.energies;
    velocity=_second_harmonic_velocity(data)
    hessian=real(data.hamiltonian_second_derivatives[n, n, b, c])
    for p in eachindex(energies)
        p==n && continue
        hessian+=2real(
            velocity[n, p, b]*velocity[p, n, c],
        )*second_harmonic_principal(energies[n]-energies[p], eta)
    end
    return hessian
end
"""Metric finite-eta terms use physical velocity, shared HF Hessian and full scalar Berry curvature."""
_second_harmonic_velocity(
    data::KPointMatrixData{H, P},
) where {H, P <: NonorthogonalPositionMatrixData}=data.velocity_vertices
# Metric SHG shares the existing bare endpoint inverse and isolated-band mask.
# Its optional cutoff optical vertices do not replace the scalar Hessian.
"""Use the same differentiated D_eta energy Hessian in metric semiclassical SHG."""
function _second_harmonic_hessian(
    data::KPointMatrixData{H, P},
    n,
    b,
    c,
    eta,
) where {H, P <: NonorthogonalPositionMatrixData}
    data.position.second_order_generation[] == data.generation || throw(
        ArgumentError(
            "NONORTHOGONAL_SECOND_ORDER_GEOMETRY_NOT_PREPARED: energy_second_derivatives was not computed for this k-point generation; request HAMILTONIAN_SECOND_DERIVATIVES, INTERNAL_CONNECTION_DERIVATIVES, or OPTICAL_CUTOFF_VERTICES.",
        ),
    )
    return data.position.energy_second_derivatives[n, b, c]
end
"""Use the shared bare isolated-band metric curvature only for admitted BCD bands."""
function _second_harmonic_curvature(
    data::KPointMatrixData{H, P},
    n,
    bare,
) where {H, P <: NonorthogonalPositionMatrixData}
    return MatrixElements.isolated_band_curvature(data, n)
end

"""Ordered algebraic SHG contributions; each susceptibility/conductivity total is their sum."""
const SECOND_HARMONIC_TERMS = (
    "interband_derivative",
    "interband_velocity",
    "three_band",
    "transport_derivative",
    "transport_velocity",
    "berry_curvature_dipole",
    "semiclassical",
)

"""Eighteen Cartesian components with symmetric incident-field indices, in axis-major order."""
const SECOND_HARMONIC_COMPONENTS =
    [(a, b, c) for a in 1:3 for (b, c) in ((1, 1), (2, 2), (3, 3), (2, 3), (1, 3), (1, 2))]

"""Finite-width delta kernel in inverse eV; Gaussian uses exp(-x^2), not exp(-x^2/2)."""
@inline function second_harmonic_delta(energy, width, gaussian::Bool)
    x = energy / width
    return gaussian ? exp(-x * x) / (sqrt(pi) * width) : inv(pi * width * (1 + x * x))
end

"""Real principal-value regularization x/(x^2+eta^2), including a finite zero at x=0."""
@inline second_harmonic_principal(energy, width) = energy / (energy * energy + width * width)

"""Resonant energy kernel D(x)=PV(1/x)+i*pi*delta(x); width and x use eV."""
@inline second_harmonic_resonance(energy, width, gaussian) = complex(
    second_harmonic_principal(energy, width),
    pi * second_harmonic_delta(energy, width, gaussian),
)

"""Legacy temperature switch and stable Fermi occupation; no low-temperature replacement."""
@inline function second_harmonic_occupation(energy, fermi, temperature)
    temperature <= 1.0e-7 && return energy <= fermi ? 1.0 : 0.0
    x = (energy - fermi) / (8.617333262145e-5 * temperature)
    return x >= 0 ? exp(-x) / (1 + exp(-x)) : inv(1 + exp(x))
end

"""
Evaluate seven SHG contributions at one k point into (frequency,component,term,quantity).

Quantity 1 is susceptibility before e/(eps0*volume)*1e12; quantity 2 is
conductivity before e^2/(hbar*volume). Incident-field indices are symmetric.
Frequency-dependent contractions follow separate finite-width alpha/sigma kernels.
The three-band sum is contracted before the frequency loop without truncating bands.
When `split_time_reversal=true`, the 4th axis has length >= 4 storing
`(chi_i, chi_c, sigma_i, sigma_c)` separated outside the frequency loop:
for susceptibility `real(w)` is i-type (T-even) and `im*imag(w)` is c-type (T-odd);
for conductivity (`sigma = -2i*omega*eps0*chi`) `im*imag(w)` is i-type (T-even) and
`real(w)` is c-type (T-odd).
"""
function second_harmonic_response!(
    output,
    data,
    frequencies,
    components;
    fermi_energy,
    temperature,
    broadening,
    low_frequency_broadening,
    gaussian,
    intermediate_regularization,
    eta_correction,
    degeneracy_threshold,
    split_time_reversal::Bool = false,
)
    all(
        width->isfinite(width)&&width>0,
        (broadening, low_frequency_broadening, intermediate_regularization),
    ) || throw(
        ArgumentError(
            "SHG optical widths and intermediate_regularization must be finite and positive in eV",
        ),
    )
    isfinite(degeneracy_threshold)&&degeneracy_threshold>=0 ||
        throw(ArgumentError("SHG degeneracy_threshold must be finite and nonnegative in eV"))
    Base.require_one_based_indexing(output, frequencies)
    nfreq = length(frequencies)
    ncomp = length(components)
    req_q = split_time_reversal ? 4 : 2
    ndims(output) == 4 &&
    size(output, 1) >= nfreq &&
    size(output, 2) >= ncomp &&
    size(output, 3) >= 7 &&
    size(output, 4) >= req_q || throw(
        DimensionMismatch(
            "SHG output size $(size(output)) incompatible with required (>= $(nfreq), >= $(ncomp), >= 7, >= $(req_q))",
        ),
    )
    for (a, b, c) in components
        1 <= a <= 3 && 1 <= b <= 3 && 1 <= c <= 3 ||
            throw(ArgumentError("SHG tensor component $((a, b, c)) indices must lie in 1:3"))
    end
    if data isa KPointMatrixData && data.position isa NonorthogonalPositionMatrixData
        data.position.second_order_generation[] == data.generation || throw(
            ArgumentError(
                "NONORTHOGONAL_SECOND_ORDER_GEOMETRY_NOT_PREPARED: energy_second_derivatives was not computed for this k-point generation; request HAMILTONIAN_SECOND_DERIVATIVES, INTERNAL_CONNECTION_DERIVATIVES, or OPTICAL_CUTOFF_VERTICES.",
            ),
        )
    end
    energies = data.spectrum.energies
    Base.require_one_based_indexing(energies)
    velocity = _second_harmonic_velocity(data)
    eta = intermediate_regularization
    count = length(energies)
    size(velocity) == (count, count, 3) || throw(
        DimensionMismatch(
            "SHG requires 3D velocity vertices of size ($(count), $(count), 3); got $(size(velocity))",
        ),
    )
    fill!(output, 0)
    (nfreq == 0 || ncomp == 0) && return output
    occupations = Vector{Float64}(undef, count)
    @inbounds for i in 1:count
        occupations[i] = second_harmonic_occupation(energies[i], fermi_energy, temperature)
    end
    active_pairs = Matrix{Bool}(undef, count, count)
    @inbounds for m in 1:count, n in 1:count
        active_pairs[n, m] = n != m && abs(occupations[n] - occupations[m]) >= 1.0e-10
    end
    dipole, regular_dipole, derivative, bare =
        cutoff_optical_position_vertices(data, eta, eta_correction; active_pairs)
    size(dipole) == (count, count, 3) &&
    size(regular_dipole) == (count, count, 3) &&
    size(derivative) == (count, count, 3, 3) || throw(
        DimensionMismatch(
            "SHG requires 3D optical position vertices; got dipole=$(size(dipole)), regular=$(size(regular_dipole)), derivative=$(size(derivative))",
        ),
    )
    low_vec = Vector{Float64}(undef, nfreq)
    @inbounds for f in 1:nfreq
        low_vec[f] = second_harmonic_principal(frequencies[f], low_frequency_broadening)
    end
    d1_vec = Vector{ComplexF64}(undef, nfreq)
    d2_vec = Vector{ComplexF64}(undef, nfreq)
    dn_vec = Vector{ComplexF64}(undef, nfreq)
    p1_vec = Vector{Float64}(undef, count)
    p2_vec = Vector{Float64}(undef, count)
    p3_vec = Vector{Float64}(undef, count)
    s1_mat = Matrix{ComplexF64}(undef, 3, 3)
    s2_mat = Matrix{ComplexF64}(undef, 3, 3)
    s3_mat = Matrix{ComplexF64}(undef, 3, 3)
    @inbounds for n in 1:count, m in 1:count
        n == m && continue
        occupation = occupations[n] - occupations[m]
        abs(occupation) < 1.0e-10 && continue
        en = energies[n]
        em = energies[m]
        difference = em - en
        _second_harmonic_singular_pair(data, difference) &&
            throw(ArgumentError("Occupied SHG pair has a singular energy denominator"))
        inverse = _second_harmonic_endpoint_inverse(data, difference)
        for p in 1:count
            (p == n || p == m) && continue
            ep = energies[p]
            p1_vec[p] = second_harmonic_principal(2.0 * ep - en - em, eta)
            p2_vec[p] = second_harmonic_principal(2.0 * en - em - ep, eta)
            p3_vec[p] = second_harmonic_principal(2.0 * em - ep - en, eta)
        end
        for c in 1:3, b in 1:c
            acc1 = 0.0 + 0.0im
            for p in 1:count
                (p == n || p == m) && continue
                acc1 +=
                    (
                        regular_dipole[m, p, b] * regular_dipole[p, n, c] +
                        regular_dipole[m, p, c] * regular_dipole[p, n, b]
                    ) * p1_vec[p]
            end
            s1_mat[b, c] = acc1
            s1_mat[c, b] = acc1
        end
        for b in 1:3, a in 1:3
            acc2 = 0.0 + 0.0im
            acc3 = 0.0 + 0.0im
            for p in 1:count
                (p == n || p == m) && continue
                acc2 += regular_dipole[m, p, a] * regular_dipole[p, n, b] * p2_vec[p]
                acc3 += regular_dipole[p, n, a] * regular_dipole[m, p, b] * p3_vec[p]
            end
            s2_mat[a, b] = acc2
            s3_mat[a, b] = acc3
        end
        for f in 1:nfreq
            energy = frequencies[f]
            d1_vec[f] = second_harmonic_resonance(difference - energy, broadening, gaussian)
            d2_vec[f] = second_harmonic_resonance(difference - 2.0 * energy, broadening, gaussian)
            dn_vec[f] = second_harmonic_resonance(-difference - energy, broadening, gaussian)
        end
        factor = 0.5im * occupation
        factor_inv = factor * inverse
        half_occ = 0.5 * occupation
        im_occ_diff = im * occupation * difference
        dv1 = real(velocity[m, m, 1] - velocity[n, n, 1])
        dv2 = real(velocity[m, m, 2] - velocity[n, n, 2])
        dv3 = real(velocity[m, m, 3] - velocity[n, n, 3])
        dv = (dv1, dv2, dv3)
        for (component, (a, b, c)) in enumerate(components)
            d_nma = dipole[n, m, a]
            d_nmb = dipole[n, m, b]
            d_nmc = dipole[n, m, c]
            d_mnb = dipole[m, n, b]
            d_mnc = dipole[m, n, c]
            first = d_nma * (derivative[m, n, b, c] + derivative[m, n, c, b])
            second = derivative[n, m, a, b] * d_mnc + derivative[n, m, a, c] * d_mnb
            third = d_nma * (d_mnb * dv[c] + d_mnc * dv[b]) * inverse
            fourth = derivative[n, m, b, a] * d_mnc + derivative[n, m, c, a] * d_mnb
            fifth = (-dv[a]) * (d_nmb * d_mnc + d_nmc * d_mnb)
            triple_first = d_nma * s1_mat[b, c]
            triple_other =
                s2_mat[a, b] * d_nmc +
                s2_mat[a, c] * d_nmb +
                d_nmb * s3_mat[a, c] +
                d_nmc * s3_mat[a, b]
            first_plus_second = first + second
            w1_chi = factor_inv * (2.0 * first)
            w2_chi = factor_inv * second
            w3_chi = factor_inv * first_plus_second
            w_t2_chi = factor_inv * third
            w_t3_1_chi = occupation * triple_first
            w_t3_2_chi = half_occ * triple_other
            w_t4_chi = factor_inv * (0.5 * fourth)
            w_t5_chi = factor * (0.25 * fifth)
            w_t1_1_sig = occupation * first
            w_t1_2_sig = occupation * second
            w_t2_sig = occupation * third
            w_t3_1_sig = im_occ_diff * triple_first
            w_t3_2_sig = im_occ_diff * triple_other
            w_t4_sig = (0.5 * occupation) * fourth
            w_t5_sig = (0.25 * occupation) * fifth
            if !split_time_reversal
                for f in 1:nfreq
                    d1 = d1_vec[f]
                    d2 = d2_vec[f]
                    dn = dn_vec[f]
                    low = low_vec[f]
                    output[f, component, 1, 1] += w1_chi * d2 + w2_chi * d1 + w3_chi * low
                    output[f, component, 2, 1] += w_t2_chi * (d1 - 4.0 * d2 - low)
                    output[f, component, 3, 1] += w_t3_1_chi * d2 + w_t3_2_chi * dn
                    output[f, component, 4, 1] -= w_t4_chi * (d1 + low)
                    output[f, component, 5, 1] -= w_t5_chi * d1 * (low * low)
                    output[f, component, 1, 2] += w_t1_1_sig * d2 + w_t1_2_sig * d1
                    output[f, component, 2, 2] += w_t2_sig * (d1 - 2.0 * d2)
                    output[f, component, 3, 2] -= w_t3_1_sig * d2 - w_t3_2_sig * dn
                    output[f, component, 4, 2] -= w_t4_sig * d1
                    output[f, component, 5, 2] -= w_t5_sig * d1 * low
                end
            else
                # Gate 0 Decision 1 locked i-type (T-even) / c-type (T-odd) split:
                # chi: real(w) -> i-type (slot 1), im*imag(w) -> c-type (slot 2)
                # sigma = -2i*omega*eps0*chi: im*imag(w) -> i-type (slot 3), real(w) -> c-type (slot 4)
                w1_chi_i, w1_chi_c = real(w1_chi), im * imag(w1_chi)
                w2_chi_i, w2_chi_c = real(w2_chi), im * imag(w2_chi)
                w3_chi_i, w3_chi_c = real(w3_chi), im * imag(w3_chi)
                wt2_chi_i, wt2_chi_c = real(w_t2_chi), im * imag(w_t2_chi)
                wt31_chi_i, wt31_chi_c = real(w_t3_1_chi), im * imag(w_t3_1_chi)
                wt32_chi_i, wt32_chi_c = real(w_t3_2_chi), im * imag(w_t3_2_chi)
                wt4_chi_i, wt4_chi_c = real(w_t4_chi), im * imag(w_t4_chi)
                wt5_chi_i, wt5_chi_c = real(w_t5_chi), im * imag(w_t5_chi)
                wt11_sig_i, wt11_sig_c = im * imag(w_t1_1_sig), real(w_t1_1_sig)
                wt12_sig_i, wt12_sig_c = im * imag(w_t1_2_sig), real(w_t1_2_sig)
                wt2_sig_i, wt2_sig_c = im * imag(w_t2_sig), real(w_t2_sig)
                wt31_sig_i, wt31_sig_c = im * imag(w_t3_1_sig), real(w_t3_1_sig)
                wt32_sig_i, wt32_sig_c = im * imag(w_t3_2_sig), real(w_t3_2_sig)
                wt4_sig_i, wt4_sig_c = im * imag(w_t4_sig), real(w_t4_sig)
                wt5_sig_i, wt5_sig_c = im * imag(w_t5_sig), real(w_t5_sig)
                for f in 1:nfreq
                    d1 = d1_vec[f]
                    d2 = d2_vec[f]
                    dn = dn_vec[f]
                    low = low_vec[f]
                    k2_chi = d1 - 4.0 * d2 - low
                    k4_chi = d1 + low
                    k5_chi = d1 * (low * low)
                    k2_sig = d1 - 2.0 * d2
                    k5_sig = d1 * low
                    output[f, component, 1, 1] += w1_chi_i * d2 + w2_chi_i * d1 + w3_chi_i * low
                    output[f, component, 2, 1] += wt2_chi_i * k2_chi
                    output[f, component, 3, 1] += wt31_chi_i * d2 + wt32_chi_i * dn
                    output[f, component, 4, 1] -= wt4_chi_i * k4_chi
                    output[f, component, 5, 1] -= wt5_chi_i * k5_chi
                    output[f, component, 1, 2] += w1_chi_c * d2 + w2_chi_c * d1 + w3_chi_c * low
                    output[f, component, 2, 2] += wt2_chi_c * k2_chi
                    output[f, component, 3, 2] += wt31_chi_c * d2 + wt32_chi_c * dn
                    output[f, component, 4, 2] -= wt4_chi_c * k4_chi
                    output[f, component, 5, 2] -= wt5_chi_c * k5_chi
                    output[f, component, 1, 3] += wt11_sig_i * d2 + wt12_sig_i * d1
                    output[f, component, 2, 3] += wt2_sig_i * k2_sig
                    output[f, component, 3, 3] -= wt31_sig_i * d2 - wt32_sig_i * dn
                    output[f, component, 4, 3] -= wt4_sig_i * d1
                    output[f, component, 5, 3] -= wt5_sig_i * k5_sig
                    output[f, component, 1, 4] += wt11_sig_c * d2 + wt12_sig_c * d1
                    output[f, component, 2, 4] += wt2_sig_c * k2_sig
                    output[f, component, 3, 4] -= wt31_sig_c * d2 - wt32_sig_c * dn
                    output[f, component, 4, 4] -= wt4_sig_c * d1
                    output[f, component, 5, 4] -= wt5_sig_c * k5_sig
                end
            end
        end
    end
    temperature <= 1.0e-7 && return output
    second_harmonic_one_band!(
        output,
        data,
        frequencies,
        components,
        bare;
        fermi_energy,
        temperature,
        low_frequency_broadening,
        gaussian,
        eta,
        degeneracy_threshold,
        split_time_reversal,
    )
    return output
end

"""
Add finite-temperature semiclassical and corrected BCD terms, retaining legacy Gaussian derivatives.

Curvature F_ac is the full curl of the Hamiltonian-gauge Berry connection:
rotated connection derivative plus both commutators with the unregularized
eigenvector derivative. Consequently F_aa=0 and the BCD aaa tensor is zero.
"""
function second_harmonic_one_band!(
    output,
    data,
    frequencies,
    components,
    bare;
    fermi_energy,
    temperature,
    low_frequency_broadening,
    gaussian,
    eta,
    degeneracy_threshold,
    split_time_reversal::Bool = false,
)
    Base.require_one_based_indexing(output, frequencies)
    if data isa KPointMatrixData && data.position isa NonorthogonalPositionMatrixData
        data.position.second_order_generation[] == data.generation || throw(
            ArgumentError(
                "NONORTHOGONAL_SECOND_ORDER_GEOMETRY_NOT_PREPARED: energy_second_derivatives was not computed for this k-point generation; request HAMILTONIAN_SECOND_DERIVATIVES, INTERNAL_CONNECTION_DERIVATIVES, or OPTICAL_CUTOFF_VERTICES.",
            ),
        )
    end
    energies = data.spectrum.energies
    velocity = _second_harmonic_velocity(data)
    kt = 8.617333262145e-5 * temperature
    nfreq = length(frequencies)
    ncomp = length(components)
    req_q = split_time_reversal ? 4 : 2
    ndims(output) == 4 &&
    size(output, 1) >= nfreq &&
    size(output, 2) >= ncomp &&
    size(output, 3) >= 7 &&
    size(output, 4) >= req_q || throw(
        DimensionMismatch(
            "SHG one-band output size $(size(output)) incompatible with required (>= $(nfreq), >= $(ncomp), >= 7, >= $(req_q))",
        ),
    )
    for (a, b, c) in components
        1 <= a <= 3 && 1 <= b <= 3 && 1 <= c <= 3 ||
            throw(ArgumentError("SHG tensor component $((a, b, c)) indices must lie in 1:3"))
    end
    size(velocity) == (length(energies), length(energies), 3) || throw(
        DimensionMismatch(
            "SHG one-band requires 3D velocity vertices of size ($(length(energies)), $(length(energies)), 3); got $(size(velocity))",
        ),
    )
    low_vec = Vector{Float64}(undef, nfreq)
    kernel_vec = Vector{ComplexF64}(undef, nfreq)
    @inbounds for f in 1:nfreq
        energy = frequencies[f]
        low = second_harmonic_principal(energy, low_frequency_broadening)
        low_vec[f] = low
        kernel_vec[f] = low - im * second_harmonic_delta(energy, low_frequency_broadening, gaussian)
    end
    hess_mat = Matrix{Float64}(undef, 3, 3)
    @inbounds for n in eachindex(energies)
        offset = energies[n] - fermi_energy
        abs(offset) > 5.0 * kt && continue
        first_derivative = -exp(-0.5 * (offset / kt)^2) / (kt * sqrt(2.0 * pi))
        second_derivative = -offset / (kt * kt) * first_derivative
        isolated = _second_harmonic_bcd_enabled(data, n, degeneracy_threshold)
        curvature = isolated ? _second_harmonic_curvature(data, n, bare) : nothing
        v_n = (real(velocity[n, n, 1]), real(velocity[n, n, 2]), real(velocity[n, n, 3]))
        for c in 1:3, b in 1:c
            h_bc = _second_harmonic_hessian(data, n, b, c, eta)
            hess_mat[b, c] = h_bc
            hess_mat[c, b] = h_bc
        end
        for (component, (a, b, c)) in enumerate(components)
            semiclassical =
                second_derivative * v_n[a] * v_n[b] * v_n[c] +
                first_derivative * v_n[a] * hess_mat[b, c]
            bcd =
                isolated ?
                first_derivative * (v_n[b] * curvature[a, c] + v_n[c] * curvature[a, b]) : 0.0
            c61 = 0.25 * bcd
            c62 = 0.5im * bcd
            c71 = 0.25im * semiclassical
            c72 = 0.5 * semiclassical
            if !split_time_reversal
                for f in 1:nfreq
                    low = low_vec[f]
                    kernel = kernel_vec[f]
                    kl = kernel * low
                    output[f, component, 6, 1] -= c61 * kl
                    output[f, component, 6, 2] += c62 * kernel
                    output[f, component, 7, 1] -= c71 * kl * low
                    output[f, component, 7, 2] -= c72 * kl
                end
            else
                # Term 6 (BCD): c61 real -> chi i-type (slot 1); c62 pure imag -> sigma i-type (slot 3).
                # Term 7 (semiclassical): c71 pure imag -> chi c-type (slot 2); c72 real -> sigma c-type (slot 4).
                for f in 1:nfreq
                    low = low_vec[f]
                    kernel = kernel_vec[f]
                    kl = kernel * low
                    output[f, component, 6, 1] -= c61 * kl
                    output[f, component, 6, 3] += c62 * kernel
                    output[f, component, 7, 2] -= c71 * kl * low
                    output[f, component, 7, 4] -= c72 * kl
                end
            end
        end
    end
    return output
end
