# Four observable groups, in the declared conductivity-based classification.
const THIRD_HARMONIC_UNREGROUPED_TERMS=("eee", "iee_group", "iie_group", "iii")
const THIRD_HARMONIC_REGROUPED_TERMS=("regular", "linear_pole", "quadratic_pole", "cubic_pole")
const THIRD_HARMONIC_COMPONENTS=[
    (phi, c, b, a) for phi in 1:3 for (c, b, a) in (
        (1, 1, 1),
        (2, 2, 2),
        (3, 3, 3),
        (1, 1, 2),
        (1, 1, 3),
        (1, 2, 2),
        (2, 2, 3),
        (1, 3, 3),
        (2, 3, 3),
        (1, 2, 3),
    )
]

"""One bounded scalar-gap cache per THG worker.

Bare position inverses use E_ket-E_bra; independent static resolvent factors use
E_bra-E_ket. The key is the ordered energy vector and actual static matrix width.
No occupation, frame-dependent matrix or global mutable cache is stored here.
"""
mutable struct HarmonicGapFactors
    energies::Vector{Float64}
    width::Float64
    bare_position_inverse::Matrix{Float64}
    static_gap_principal::Matrix{Float64}
    static_gap_derivative::Matrix{Float64}
end
"""Allocate worker-private gap factors with invalid energy and width keys, requiring refill before reuse."""
HarmonicGapFactors(
    count::Integer,
)=HarmonicGapFactors(
    fill(NaN, count),
    NaN,
    zeros(count, count),
    zeros(count, count),
    zeros(count, count),
)

"""Refill gap factors when energies or policy width change; invalidate the width before writing so failed refills cannot reuse a stale key."""
function _harmonic_gap_factors!(cache::HarmonicGapFactors, policy, energies)
    length(energies)==length(cache.energies) || throw(DimensionMismatch("THG worker band axis"))
    cache.width==policy.gap_width && cache.energies==energies && return cache
    cache.width=NaN # A failed refill must not leave the old key on partial arrays.
    for ket in eachindex(energies), bra in eachindex(energies)
        difference=energies[ket]-energies[bra]
        cache.bare_position_inverse[bra, ket]=bare_energy_inverse(difference)
        cache.static_gap_principal[bra, ket], cache.static_gap_derivative[bra, ket] =
            harmonic_gap_inverse(policy, -difference)
    end
    cache.energies .= energies
    cache.width=policy.gap_width
    return cache
end

"""Per-frequency resolvent and shared Cartesian vertex scratch reused across ordered THG quadruples."""
struct ThirdHarmonicBatchScratch
    g1::Matrix{ComplexF64}
    dg1::Matrix{ComplexF64}
    g2::Matrix{ComplexF64}
    g3::Matrix{ComplexF64}
    dg3::Matrix{ComplexF64}
    y_axes::Array{ComplexF64, 3}
    w0_axes::Array{ComplexF64, 3}
    w1_axes::Array{ComplexF64, 3}
    dw0_pairs::Array{ComplexF64, 4}
    dw1_pairs::Array{ComplexF64, 4}
    a1_axes::Array{ComplexF64, 3}
    a0_axes::Array{ComplexF64, 3}
    m1::Matrix{ComplexF64}
    m0::Matrix{ComplexF64}
    s1::Vector{ComplexF64}
    s2::Vector{ComplexF64}
    s3::Vector{ComplexF64}
    q1::Matrix{ComplexF64}
    q2::Matrix{ComplexF64}
    q3::Matrix{ComplexF64}
    r1::Matrix{ComplexF64}
    r2::Matrix{ComplexF64}
    r3::Matrix{ComplexF64}
    comm_z::Matrix{ComplexF64}
    comm_j::Matrix{ComplexF64}
end

# Allocate fixed O(N_b^2) per-worker batch scratch for deduplicated THG evaluation.
function ThirdHarmonicBatchScratch(count::Integer)
    n = Int(count)
    return ThirdHarmonicBatchScratch(
        zeros(ComplexF64, n, n),
        zeros(ComplexF64, n, n),
        zeros(ComplexF64, n, n),
        zeros(ComplexF64, n, n),
        zeros(ComplexF64, n, n),
        zeros(ComplexF64, n, n, 3),
        zeros(ComplexF64, n, n, 3),
        zeros(ComplexF64, n, n, 3),
        zeros(ComplexF64, n, n, 3, 3),
        zeros(ComplexF64, n, n, 3, 3),
        zeros(ComplexF64, n, n, 3),
        zeros(ComplexF64, n, n, 3),
        zeros(ComplexF64, n, n),
        zeros(ComplexF64, n, n),
        zeros(ComplexF64, n),
        zeros(ComplexF64, n),
        zeros(ComplexF64, n),
        zeros(ComplexF64, n, n),
        zeros(ComplexF64, n, n),
        zeros(ComplexF64, n, n),
        zeros(ComplexF64, n, n),
        zeros(ComplexF64, n, n),
        zeros(ComplexF64, n, n),
        zeros(ComplexF64, n, n),
        zeros(ComplexF64, n, n),
    )
end

# Validate that every internal buffer in a ThirdHarmonicWorkspace matches a common band count and 1-based axes.
function _validate_third_harmonic_workspace_parts(
    geometry,
    occupations::HarmonicOccupationWorkspace,
    matrices::NTuple{14, Matrix{ComplexF64}},
    gap_factors::HarmonicGapFactors,
    coefficients::Array{ComplexF64, 3},
    batch::ThirdHarmonicBatchScratch;
    expected_bands::Union{Nothing, Int} = nothing,
)
    Base.require_one_based_indexing(
        geometry.ratios,
        coefficients,
        occupations.values,
        occupations.first,
        occupations.second,
        gap_factors.energies,
        gap_factors.bare_position_inverse,
        gap_factors.static_gap_principal,
        gap_factors.static_gap_derivative,
    )
    nb = expected_bands === nothing ? size(geometry.ratios, 1) : expected_bands
    size(geometry.ratios) == (nb, nb, 3) || throw(
        DimensionMismatch(
            "THG workspace geometry.ratios size $(size(geometry.ratios)) incompatible with expected ($(nb), $(nb), 3)",
        ),
    )
    if geometry isa ThirdOrderGeometry
        Base.require_one_based_indexing(
            geometry.dipoles,
            geometry.velocities,
            geometry.velocity_derivatives,
            geometry.gradients,
            geometry.hessians,
            geometry.bare,
            geometry.regular,
            geometry.regular_dipoles,
            geometry.commutator_a,
            geometry.commutator_h,
            geometry.diagnostics,
            geometry.gap_diagnostics,
        )
        geometry.dipole_derivatives === nothing ||
            Base.require_one_based_indexing(geometry.dipole_derivatives)
        geometry.finite_literature_derivatives === nothing ||
            Base.require_one_based_indexing(geometry.finite_literature_derivatives)
        geometry.literature_derivative_numerators === nothing ||
            Base.require_one_based_indexing(geometry.literature_derivative_numerators)
        geometry.ratio_derivatives === nothing ||
            Base.require_one_based_indexing(geometry.ratio_derivatives)
        size(geometry.dipoles) == (nb, nb, 3) &&
        size(geometry.velocities) == (nb, nb, 3) &&
        size(geometry.velocity_derivatives) == (nb, nb, 3, 3) &&
        size(geometry.gradients) == (nb, 3) &&
        size(geometry.hessians) == (nb, 3, 3) &&
        size(geometry.bare) == (nb, nb, 3) &&
        size(geometry.regular) == (nb, nb, 3) &&
        size(geometry.regular_dipoles) == (nb, nb, 3) &&
        size(geometry.commutator_a) == (nb, nb) &&
        size(geometry.commutator_h) == (nb, nb) &&
        (
            geometry.dipole_derivatives === nothing ||
            size(geometry.dipole_derivatives) == (nb, nb, 3, 3)
        ) &&
        (
            geometry.finite_literature_derivatives === nothing ||
            size(geometry.finite_literature_derivatives) == (nb, nb, 3, 3)
        ) &&
        (
            geometry.literature_derivative_numerators === nothing ||
            size(geometry.literature_derivative_numerators) == (nb, nb, 3, 3)
        ) &&
        (
            geometry.ratio_derivatives === nothing ||
            size(geometry.ratio_derivatives) == (nb, nb, 3, 3)
        ) || throw(
            DimensionMismatch(
                "THG workspace ThirdOrderGeometry buffers are incompatible with band count $(nb)",
            ),
        )
    end
    length(occupations.values) == nb &&
    size(occupations.first) == (nb, 3) &&
    size(occupations.second) == (nb, 3, 3) || throw(
        DimensionMismatch(
            "THG workspace occupations buffers are incompatible with band count $(nb)",
        ),
    )
    for (idx, mat) in enumerate(matrices)
        size(mat) == (nb, nb) || throw(
            DimensionMismatch("THG workspace matrices[$(idx)] size $(size(mat)) != ($(nb), $(nb))"),
        )
    end
    length(gap_factors.energies) == nb &&
    size(gap_factors.bare_position_inverse) == (nb, nb) &&
    size(gap_factors.static_gap_principal) == (nb, nb) &&
    size(gap_factors.static_gap_derivative) == (nb, nb) || throw(
        DimensionMismatch(
            "THG workspace gap_factors buffers are incompatible with band count $(nb)",
        ),
    )
    size(coefficients) == (4, 4, 2) || throw(
        DimensionMismatch("THG workspace coefficients size $(size(coefficients)) != (4, 4, 2)"),
    )
    batch_ok =
        size(batch.g1) == (nb, nb) &&
        size(batch.dg1) == (nb, nb) &&
        size(batch.g2) == (nb, nb) &&
        size(batch.g3) == (nb, nb) &&
        size(batch.dg3) == (nb, nb) &&
        size(batch.y_axes) == (nb, nb, 3) &&
        size(batch.w0_axes) == (nb, nb, 3) &&
        size(batch.w1_axes) == (nb, nb, 3) &&
        size(batch.dw0_pairs) == (nb, nb, 3, 3) &&
        size(batch.dw1_pairs) == (nb, nb, 3, 3) &&
        size(batch.a1_axes) == (nb, nb, 3) &&
        size(batch.a0_axes) == (nb, nb, 3) &&
        size(batch.m1) == (nb, nb) &&
        size(batch.m0) == (nb, nb) &&
        length(batch.s1) == nb &&
        length(batch.s2) == nb &&
        length(batch.s3) == nb &&
        size(batch.q1) == (nb, nb) &&
        size(batch.q2) == (nb, nb) &&
        size(batch.q3) == (nb, nb) &&
        size(batch.r1) == (nb, nb) &&
        size(batch.r2) == (nb, nb) &&
        size(batch.r3) == (nb, nb) &&
        size(batch.comm_z) == (nb, nb) &&
        size(batch.comm_j) == (nb, nb)
    batch_ok || throw(
        DimensionMismatch(
            "THG workspace ThirdHarmonicBatchScratch buffers are incompatible with band count $(nb)",
        ),
    )
    return nothing
end

"""O(N_b^2) worker scratch for the two independent THG formulations."""
struct ThirdHarmonicWorkspace{G}
    geometry::G
    occupations::HarmonicOccupationWorkspace
    matrices::NTuple{14, Matrix{ComplexF64}}
    gap_factors::HarmonicGapFactors
    coefficients::Array{ComplexF64, 3}
    batch::ThirdHarmonicBatchScratch
    function ThirdHarmonicWorkspace{G}(
        geometry::G,
        occupations::HarmonicOccupationWorkspace,
        matrices::NTuple{14, Matrix{ComplexF64}},
        gap_factors::HarmonicGapFactors,
        coefficients::Array{ComplexF64, 3},
        batch::ThirdHarmonicBatchScratch,
    ) where {G}
        _validate_third_harmonic_workspace_parts(
            geometry,
            occupations,
            matrices,
            gap_factors,
            coefficients,
            batch,
        )
        return new{G}(geometry, occupations, matrices, gap_factors, coefficients, batch)
    end
end

# Construct a validated ThirdHarmonicWorkspace from explicit preallocated components.
ThirdHarmonicWorkspace(
    geometry::G,
    occupations::HarmonicOccupationWorkspace,
    matrices::NTuple{14, Matrix{ComplexF64}},
    gap_factors::HarmonicGapFactors,
    coefficients::Array{ComplexF64, 3},
    batch::ThirdHarmonicBatchScratch,
) where {G} =
    ThirdHarmonicWorkspace{G}(geometry, occupations, matrices, gap_factors, coefficients, batch)

# Fixed scratch size independent of mesh and frequency counts.
"""Allocate combined THG geometry, occupations, fourteen scratch matrices, gap factors, fixed-size coefficients and batch scratch once per worker."""
ThirdHarmonicWorkspace(
    count::Integer,
)=ThirdHarmonicWorkspace(
    ThirdOrderGeometry(count, Val(:combined)),
    HarmonicOccupationWorkspace(count),
    ntuple(_->zeros(ComplexF64, count, count), 14),
    HarmonicGapFactors(count),
    zeros(ComplexF64, 4, 4, 2),
    ThirdHarmonicBatchScratch(count),
)

# Nonconjugating contraction; unlike dot it preserves the physical band order.
function harmonic_contract(first, second)
    result = 0.0 + 0.0im
    @inbounds for index in eachindex(first, second)
        result += first[index] * second[index]
    end
    return result
end

# Output-first commutator with disjoint scratch and inputs.
function harmonic_commutator!(output, first, second)
    mul!(output, first, second)
    mul!(output, second, first, -1.0, 1.0)
    return output
end

# Fill the five N_b x N_b harmonic resolvent matrices once per (k, omega).
function _third_harmonic_resolvents!(
    batch::ThirdHarmonicBatchScratch,
    policy,
    energy::Float64,
    energies::AbstractVector{Float64},
)
    count = length(energies)
    g1 = batch.g1;
    dg1 = batch.dg1
    g2 = batch.g2
    g3 = batch.g3;
    dg3 = batch.dg3
    @inbounds for n in 1:count
        en = energies[n]
        for m in 1:count
            gap = energies[m] - en
            g1[m, n], dg1[m, n] = harmonic_resolvent(policy, energy, gap, 1)
            g2[m, n], _ = harmonic_resolvent(policy, energy, gap, 2)
            g3[m, n], dg3[m, n] = harmonic_resolvent(policy, energy, gap, 3)
        end
    end
    return batch
end

# Fill single-axis (a/phi) and (phi, c) vertices once per (k, omega) for active Cartesian axes.
function _third_harmonic_shared_vertices!(
    workspace::ThirdHarmonicWorkspace,
    policy,
    energies::AbstractVector{Float64},
    active_a::NTuple{3, Bool},
    active_phi::NTuple{3, Bool},
    active_phi_c::NTuple{9, Bool},
    needs_regrouped::Bool,
)
    batch = workspace.batch
    geometry = workspace.geometry
    occupation = workspace.occupations
    factors = workspace.gap_factors
    t = geometry.ratios
    v = geometry.velocities
    dv = geometry.velocity_derivatives
    grad = geometry.gradients
    fvals = occupation.values
    p_static = factors.static_gap_principal
    g1 = batch.g1
    g3 = batch.g3
    dg3 = batch.dg3
    count = length(energies)

    for a in 1:3
        active_a[a] || continue
        @inbounds for n in 1:count
            fn = fvals[n]
            for m in 1:count
                f = fn - fvals[m]
                tf = t[m, n, a] * f
                batch.y_axes[m, n, a] = tf * g1[m, n]
                if needs_regrouped
                    a0v = tf * p_static[m, n]
                    batch.a0_axes[m, n, a] = a0v
                    batch.a1_axes[m, n, a] = a0v * g1[m, n]
                end
            end
        end
    end

    for phi in 1:3
        active_phi[phi] || continue
        @inbounds for n in 1:count
            for m in 1:count
                if m == n
                    batch.w0_axes[m, n, phi] = 0.0 + 0.0im
                    batch.w1_axes[m, n, phi] = v[n, m, phi] / 3.0
                else
                    batch.w0_axes[m, n, phi] = v[n, m, phi] * g3[m, n]
                    batch.w1_axes[m, n, phi] = 0.0 + 0.0im
                end
            end
        end
    end

    for c in 1:3, phi in 1:3
        active_phi_c[(c - 1) * 3 + phi] || continue
        @inbounds for n in 1:count
            gnc = grad[n, c]
            for m in 1:count
                if m == n
                    batch.dw0_pairs[m, n, phi, c] = 0.0 + 0.0im
                    batch.dw1_pairs[m, n, phi, c] = dv[n, m, phi, c] / 3.0
                else
                    batch.dw0_pairs[m, n, phi, c] =
                        dv[n, m, phi, c] * g3[m, n] + v[n, m, phi] * (grad[m, c] - gnc) * dg3[m, n]
                    batch.dw1_pairs[m, n, phi, c] = 0.0 + 0.0im
                end
            end
        end
    end
    return batch
end

# Fill pair-dependent (b, a) vertices (dy, z, j, bmat, c0, c1) and regrouped pair caches once per (b, a).
function _third_harmonic_pair_vertices!(
    workspace::ThirdHarmonicWorkspace,
    b::Int,
    a::Int,
    needs_unregrouped::Bool,
    needs_regrouped::Bool,
)
    batch = workspace.batch
    geometry = workspace.geometry
    occupation = workspace.occupations
    factors = workspace.gap_factors
    t = geometry.ratios
    finite = geometry.finite_literature_derivatives
    numerator = geometry.literature_derivative_numerators
    grad = geometry.gradients
    fvals = occupation.values
    f1 = occupation.first
    bare_inv = factors.bare_position_inverse
    p_static = factors.static_gap_principal
    g1 = batch.g1;
    dg1 = batch.dg1
    g2 = batch.g2
    count = length(fvals)
    _, dy, bmat, c0, c1, z, j, _, _, _, _, _, _, _ = workspace.matrices

    @inbounds for n in 1:count
        fn = fvals[n]
        fnb = f1[n, b]
        fna = f1[n, a]
        gnb = grad[n, b]
        for m in 1:count
            f = fn - fvals[m]
            fb = fnb - f1[m, b]
            fa = fna - f1[m, a]
            t_mna = t[m, n, a]
            dy_mn =
                (
                    im * optical_derivative_combination(
                        finite[m, n, a, b],
                        numerator[m, n, a, b],
                        bare_inv[m, n],
                        f,
                    ) + t_mna * fb
                ) * g1[m, n] + t_mna * f * (grad[m, b] - gnb) * dg1[m, n]
            dy[m, n] = dy_mn
            g2_mn = g2[m, n]
            z[m, n] = g2_mn * dy_mn
            if needs_unregrouped
                j[m, n] = g2_mn * t[m, n, b] * fa
            end
        end
    end

    @views harmonic_commutator!(bmat, t[:, :, b], batch.y_axes[:, :, a])
    @inbounds for n in 1:count, m in 1:count
        if m == n
            c0[m, n] = 0.0 + 0.0im
            c1[m, n] = bmat[m, n] * 0.5
        else
            c0[m, n] = g2[m, n] * bmat[m, n]
            c1[m, n] = 0.0 + 0.0im
        end
    end

    if needs_regrouped
        # Sector II pair commutators M1 = [T_b, A1_a], M0 = [T_b, A0_a].
        @views harmonic_commutator!(batch.m1, t[:, :, b], batch.a1_axes[:, :, a])
        @views harmonic_commutator!(batch.m0, t[:, :, b], batch.a0_axes[:, :, a])
        # Sector III 1D vectors s1[n], s2[n], s3[n] summed over p.
        s1 = batch.s1;
        s2 = batch.s2;
        s3 = batch.s3
        @inbounds for n in 1:count
            fn = fvals[n]
            acc1 = 0.0 + 0.0im
            acc2 = 0.0 + 0.0im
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
            s1[n] = acc1
            s2[n] = acc2
            s3[n] = acc3
        end
        # Sector IoR/IoL pair matrices Q1, Q2, Q3.
        q1 = batch.q1;
        q2 = batch.q2;
        q3 = batch.q3
        @inbounds for n in 1:count
            fna = f1[n, a]
            for l in 1:count
                w = t[l, n, b] * (fna - f1[l, a])
                g2_ln = g2[l, n]
                p_ln = p_static[l, n]
                q1[l, n] = w * g2_ln
                q2[l, n] = w * (p_ln * g2_ln)
                q3[l, n] = w * p_ln
            end
        end
    end
    return batch
end

# Prepare G12--G15 for an ordered input triple; diagonal poles remain separate.
function third_harmonic_vertices!(workspace, policy, energy, component, energies)
    phi, c, b, a = component
    geometry = workspace.geometry
    occupation = workspace.occupations
    count = length(occupation.values)
    t = geometry.ratios
    finite = geometry.finite_literature_derivatives
    numerator = geometry.literature_derivative_numerators
    factors = _harmonic_gap_factors!(workspace.gap_factors, policy, energies)
    v = geometry.velocities
    dv = geometry.velocity_derivatives
    grad = geometry.gradients
    fvals = occupation.values
    f1 = occupation.first
    batch = workspace.batch
    _third_harmonic_resolvents!(batch, policy, Float64(energy), energies)
    g1 = batch.g1;
    dg1 = batch.dg1
    g2 = batch.g2
    g3 = batch.g3;
    dg3 = batch.dg3
    y, dy, bmat, c0, c1, z, j, w0, w1, dw0, dw1, comm0, comm1, tmp = workspace.matrices
    @inbounds for n in 1:count
        fn = fvals[n]
        fnb = f1[n, b]
        fna = f1[n, a]
        gnb = grad[n, b]
        gnc = grad[n, c]
        for m in 1:count
            f = fn - fvals[m]
            fb = fnb - f1[m, b]
            fa = fna - f1[m, a]
            g1_mn = g1[m, n];
            dg1_mn = dg1[m, n]
            g2_mn = g2[m, n]
            g3_mn = g3[m, n];
            dg3_mn = dg3[m, n]
            t_mna = t[m, n, a]
            y[m, n] = t_mna * f * g1_mn
            dy_mn =
                (
                    im * optical_derivative_combination(
                        finite[m, n, a, b],
                        numerator[m, n, a, b],
                        factors.bare_position_inverse[m, n],
                        f,
                    ) + t_mna * fb
                ) * g1_mn + t_mna * f * (grad[m, b] - gnb) * dg1_mn
            dy[m, n] = dy_mn
            z[m, n] = g2_mn * dy_mn
            j[m, n] = g2_mn * t[m, n, b] * fa
            if m == n
                w0[m, n] = 0.0 + 0.0im
                w1[m, n] = v[n, m, phi] / 3.0
                dw0[m, n] = 0.0 + 0.0im
                dw1[m, n] = dv[n, m, phi, c] / 3.0
            else
                w0[m, n] = v[n, m, phi] * g3_mn
                w1[m, n] = 0.0 + 0.0im
                dw0[m, n] = dv[n, m, phi, c] * g3_mn + v[n, m, phi] * (grad[m, c] - gnc) * dg3_mn
                dw1[m, n] = 0.0 + 0.0im
            end
        end
    end
    @views harmonic_commutator!(bmat, t[:, :, b], y)
    @inbounds for n in 1:count, m in 1:count
        if m == n
            c0[m, n] = 0.0 + 0.0im
            c1[m, n] = bmat[m, n] * 0.5
        else
            c0[m, n] = g2[m, n] * bmat[m, n]
            c1[m, n] = 0.0 + 0.0im
        end
    end
    return workspace
end
