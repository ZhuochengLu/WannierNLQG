# Encode an ordered THG quadruple (phi, c, b, a) in 1:81.
@inline _thg_quad_index(phi::Int, c::Int, b::Int, a::Int) =
    ((((a - 1) * 3 + (b - 1)) * 3 + (c - 1)) * 3 + phi)

"""
Evaluate both formalizations with G38 observable lowering and input permutation averaging.

Output axes are (energy,component,term,observable,formulation). Observable slots
are conductivity then susceptibility; formulation slots are unregrouped then
regrouped. Raw Fourier units include factor 8 through the kernels' i prefactors.
Charge, hbar, primitive-cell measure and k weights are applied exactly once by Runtime.
"""
function third_harmonic_response!(
    output,
    workspace::ThirdHarmonicWorkspace,
    data,
    energies,
    components;
    fermi_energy,
    temperature,
    policy,
    eta_correction,
    exact_occupations,
    formulation = :both,
)
    formulation in (:both, :unregrouped, :regrouped) ||
        throw(ArgumentError("unknown third-harmonic formulation"))
    Base.require_one_based_indexing(output, energies)
    nfreq = length(energies)
    ncomp = length(components)
    ndims(output) == 5 &&
    size(output, 1) >= nfreq &&
    size(output, 2) >= ncomp &&
    size(output, 3) >= 4 &&
    size(output, 4) >= 2 &&
    size(output, 5) >= 2 || throw(
        DimensionMismatch(
            "THG output size $(size(output)) incompatible with required (>= $(nfreq), >= $(ncomp), >= 4, >= 2, >= 2)",
        ),
    )
    for (phi, c, b, a) in components
        1 <= phi <= 3 && 1 <= c <= 3 && 1 <= b <= 3 && 1 <= a <= 3 ||
            throw(ArgumentError("THG tensor component $((phi, c, b, a)) indices must lie in 1:3"))
    end
    bands = data.spectrum.energies
    nb = length(bands)
    _validate_third_harmonic_workspace_parts(
        workspace.geometry,
        workspace.occupations,
        workspace.matrices,
        workspace.gap_factors,
        workspace.coefficients,
        workspace.batch;
        expected_bands = nb,
    )
    hd = data.hamiltonian_derivatives
    if hd !== nothing
        size(hd) == (nb, nb, 3) || throw(
            DimensionMismatch(
                "THG requires 3D hamiltonian_derivatives of size ($(nb), $(nb), 3); got $(size(hd))",
            ),
        )
    end
    fill!(output, 0)
    (isempty(energies) || isempty(components)) && return output
    prepare_third_order_band_geometry!(workspace.geometry, data; regularization = policy.gap_width)
    harmonic_occupations!(
        workspace.occupations,
        workspace.geometry,
        bands,
        fermi_energy,
        temperature,
        exact_occupations,
    )
    prepare_third_order_combined_geometry!(
        workspace.geometry,
        data;
        regularization = policy.gap_width,
        eta_correction,
    )
    _harmonic_gap_factors!(workspace.gap_factors, policy, bands)

    # Deduplicate the 6 permutations of each requested component into at most 81 ordered quadruples.
    # For each ordered quadruple q in 1:81, record (component_index, weight = multiplicity / 6).
    quad_targets = [Tuple{Int, Float64}[] for _ in 1:81]
    quad_active = falses(81)
    active_a_arr = falses(3)
    active_phi_arr = falses(3)
    active_phi_c_arr = falses(9)
    active_ba = falses(3, 3)
    active_cba = falses(3, 3, 3)
    for (component_index, (phi, c, b, a)) in enumerate(components)
        # Count multiplicity of each distinct ordered permutation for this component.
        perms = ((c, b, a), (c, a, b), (b, c, a), (b, a, c), (a, c, b), (a, b, c))
        for p_idx in 1:6
            tc, tb, ta = perms[p_idx]
            # Check if (tc, tb, ta) already appeared earlier in perms.
            seen = false
            for prev in 1:(p_idx - 1)
                if perms[prev] == (tc, tb, ta)
                    seen = true
                    break
                end
            end
            seen && continue
            mult = 1
            for nxt in (p_idx + 1):6
                if perms[nxt] == (tc, tb, ta)
                    mult += 1
                end
            end
            q = _thg_quad_index(phi, tc, tb, ta)
            push!(quad_targets[q], (component_index, mult / 6.0))
            quad_active[q] = true
            active_a_arr[ta] = true
            active_phi_arr[phi] = true
            active_phi_c_arr[(tc - 1) * 3 + phi] = true
            active_ba[tb, ta] = true
            active_cba[tc, tb, ta] = true
        end
    end
    active_a = (active_a_arr[1], active_a_arr[2], active_a_arr[3])
    active_phi = (active_phi_arr[1], active_phi_arr[2], active_phi_arr[3])
    active_phi_c = ntuple(i -> active_phi_c_arr[i], Val(9))

    needs_unregrouped = formulation != :regrouped
    needs_regrouped = formulation != :unregrouped
    batch = workspace.batch
    t = workspace.geometry.ratios
    _, _, _, c0, c1, z, j, _, _, _, _, comm0, comm1, _ = workspace.matrices
    coeff_u = @view workspace.coefficients[:, :, 1]
    coeff_r = @view workspace.coefficients[:, :, 2]

    for (energy_index, energy_val) in enumerate(energies)
        energy = Float64(energy_val)
        _third_harmonic_resolvents!(batch, policy, energy, bands)
        _third_harmonic_shared_vertices!(
            workspace,
            policy,
            bands,
            active_a,
            active_phi,
            active_phi_c,
            needs_regrouped,
        )
        low0 = harmonic_low_pole(policy, energy, 0)
        low1 = harmonic_low_pole(policy, energy, 1)
        low2 = harmonic_low_pole(policy, energy, 2)
        low3 = harmonic_low_pole(policy, energy, 3)
        low4 = harmonic_low_pole(policy, energy, 4)
        low_cond = (low0, low1, low2, low3)
        low_chi = ((im / 3.0) * low1, (im / 3.0) * low2, (im / 3.0) * low3, (im / 3.0) * low4)

        for a in 1:3, b in 1:3
            active_ba[b, a] || continue
            _third_harmonic_pair_vertices!(workspace, b, a, needs_unregrouped, needs_regrouped)
            y_a = @view batch.y_axes[:, :, a]
            for c in 1:3
                active_cba[c, b, a] || continue
                tc_mat = @view t[:, :, c]
                harmonic_commutator!(comm0, tc_mat, c0)
                harmonic_commutator!(batch.comm_z, tc_mat, z)
                if needs_unregrouped
                    harmonic_commutator!(comm1, tc_mat, c1)
                    harmonic_commutator!(batch.comm_j, tc_mat, j)
                end
                if needs_regrouped
                    harmonic_commutator!(batch.r1, tc_mat, batch.q1)
                    harmonic_commutator!(batch.r2, tc_mat, batch.q2)
                    harmonic_commutator!(batch.r3, tc_mat, batch.q3)
                end
                for phi in 1:3
                    q = _thg_quad_index(phi, c, b, a)
                    quad_active[q] || continue
                    w0_phi = @view batch.w0_axes[:, :, phi]
                    w1_phi = @view batch.w1_axes[:, :, phi]
                    dw0_phic = @view batch.dw0_pairs[:, :, phi, c]
                    dw1_phic = @view batch.dw1_pairs[:, :, phi, c]
                    if needs_unregrouped
                        _third_harmonic_unregrouped_from_shared!(
                            coeff_u,
                            workspace,
                            phi,
                            c,
                            b,
                            a,
                            w0_phi,
                            w1_phi,
                            dw0_phic,
                            dw1_phic,
                            comm0,
                            comm1,
                            batch.comm_z,
                            batch.comm_j,
                        )
                    end
                    if needs_regrouped
                        _third_harmonic_regrouped_from_shared!(
                            coeff_r,
                            workspace,
                            phi,
                            c,
                            b,
                            a,
                            y_a,
                            w0_phi,
                            dw0_phic,
                            comm0,
                            batch.comm_z,
                        )
                    end
                    targets = quad_targets[q]
                    @inbounds for (component_index, weight) in targets
                        if needs_unregrouped
                            for degree in 1:4, term in 1:4
                                cval = coeff_u[term, degree] * weight
                                output[energy_index, component_index, term, 1, 1] +=
                                    cval * low_cond[degree]
                                output[energy_index, component_index, term, 2, 1] +=
                                    cval * low_chi[degree]
                            end
                        end
                        if needs_regrouped
                            for degree in 1:4, term in 1:4
                                cval = coeff_r[term, degree] * weight
                                output[energy_index, component_index, term, 1, 2] +=
                                    cval * low_cond[degree]
                                output[energy_index, component_index, term, 2, 2] +=
                                    cval * low_chi[degree]
                            end
                        end
                    end
                end
            end
        end
    end
    return output
end
