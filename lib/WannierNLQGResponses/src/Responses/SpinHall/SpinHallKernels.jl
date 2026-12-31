# Spin Hall conductivity (DC & AC) Kubo point kernels with exact i-type / c-type separation.
#
# Physical conventions (Qiao et al., Phys. Rev. B 98, 214402 (2018); Ryoo, Park, & Souza,
# Phys. Rev. B 99, 235113 (2019)):
# - Underlying Pauli spin-current operator: J_sigma^{alpha, gamma} = (1/2){hbar*v_alpha, sigma^gamma}
#   in units of eV * Angstrom, where sigma^gamma are the dimensionless Pauli matrices.
# - Velocity operator: V_beta = hbar*v_beta = d_{k_beta} H^W + i [H^W, A_beta^W] in eV * Angstrom.
# - The physical angular-momentum factor (hbar/2) and carrier charge (q_e = -e) are applied once
#   in the documented SI prefactor. Outputs are expressed in units of (hbar/2e) * S * m^2 for the
#   unweighted k-point integrand, (hbar/2e) * S/m for 3D BZ integrals, (hbar/2e) * S for 2D sheet
#   integrals (sigma^2D = L_z * sigma^3D), and (hbar/2e) * S*m for 1D integrals.
# - Universal unit conversion: 1 (hbar/e) (Ohm*cm)^-1 = 200 (hbar/2e) S/m.

"""SI k-point integrand prefactor (e^2 / hbar) * 1e-20 in units of (hbar/2e) S*m^2."""
const SPIN_HALL_KPOINT_PREFACTOR_SI = RESPONSE_CHARGE_C^2 / RESPONSE_HBAR_JS * 1.0e-20

"""Exact universal conversion factor: 1 (hbar/e)(Ohm*cm)^-1 = 200 (hbar/2e) S/m."""
const SPIN_HALL_HBAR_OVER_E_OHM_CM_TO_HBAR_OVER_2E_S_M = 200.0

"""Exact 2D quantum spin Hall conductance quantum 2e^2/h = e^2/(pi*hbar) in (hbar/2e) S."""
const SPIN_HALL_QUANTUM_2D_HBAR_OVER_2E_S = RESPONSE_CHARGE_C^2 / (pi * RESPONSE_HBAR_JS)

"""Reusable per-worker scratch buffers for spin Hall conductivity k-point evaluation."""
struct SpinHallWorkerWorkspace
    velocity::Array{ComplexF64, 3}
    finite_spin_velocity::Array{ComplexF64, 4}
    mat_tmp1::Matrix{ComplexF64}
    mat_tmp2::Matrix{ComplexF64}
    z_vec::Vector{ComplexF64}
    z2_vec::Vector{ComplexF64}
    ac_i_weight::Vector{ComplexF64}
    ac_c_weight::Vector{ComplexF64}
    block_occ::Matrix{Float64}
end

"""Allocate one worker-local spin Hall conductivity scratch workspace."""
function make_spin_hall_worker_workspace(
    num_orbitals::Int,
    spatial_dimension::Int,
    num_energies::Int;
    finite_model::Bool = false,
)
    return SpinHallWorkerWorkspace(
        zeros(ComplexF64, num_orbitals, num_orbitals, spatial_dimension),
        zeros(
            ComplexF64,
            finite_model ? num_orbitals : 0,
            finite_model ? num_orbitals : 0,
            finite_model ? spatial_dimension : 0,
            finite_model ? 3 : 0,
        ),
        zeros(ComplexF64, num_orbitals, num_orbitals),
        zeros(ComplexF64, num_orbitals, num_orbitals),
        zeros(ComplexF64, num_energies),
        zeros(ComplexF64, num_energies),
        zeros(ComplexF64, num_energies),
        zeros(ComplexF64, num_energies),
        zeros(Float64, num_orbitals, num_energies),
    )
end

# Assemble complete physical velocity V_beta = d_beta H^H + i (E_n - E_m) A_beta^H in eV*Angstrom.
function _spin_hall_prepare_velocity!(
    velocity::Array{ComplexF64, 3},
    energies::Vector{Float64},
    derivatives::Array{ComplexF64, 3},
    internal_connection::Array{ComplexF64, 3},
    required_axes,
)
    Base.require_one_based_indexing(velocity, energies, derivatives, internal_connection)
    nb = length(energies)
    size(velocity, 1) == nb && size(velocity, 2) == nb || throw(
        DimensionMismatch(
            "spin Hall velocity scratch size $(size(velocity)) incompatible with $(nb) bands",
        ),
    )
    size(derivatives, 1) == nb && size(derivatives, 2) == nb || throw(
        DimensionMismatch(
            "spin Hall derivatives size $(size(derivatives)) incompatible with $(nb) bands",
        ),
    )
    size(internal_connection, 1) == nb && size(internal_connection, 2) == nb || throw(
        DimensionMismatch(
            "spin Hall internal_connection size $(size(internal_connection)) incompatible with $(nb) bands",
        ),
    )
    max_vel = size(velocity, 3)
    max_der = size(derivatives, 3)
    max_con = size(internal_connection, 3)
    for axis in required_axes
        1 <= axis <= max_vel && 1 <= axis <= max_der && 1 <= axis <= max_con || throw(
            BoundsError(
                "spin Hall velocity axis $(axis) exceeds bounds (vel=$(max_vel), deriv=$(max_der), conn=$(max_con))",
            ),
        )
    end
    @inbounds for axis in required_axes
        for m in 1:nb, n in 1:nb
            velocity[n, m, axis] =
                derivatives[n, m, axis] +
                1.0im * (energies[n] - energies[m]) * internal_connection[n, m, axis]
        end
    end
    return velocity
end

# Assemble closed finite-subspace Pauli spin-velocity J_sigma^{a,s} = (V_a * sigma^s + sigma^s * V_a) / 2.
function _spin_hall_prepare_finite_spin_velocity!(
    out::Array{ComplexF64, 4},
    velocity::Array{ComplexF64, 3},
    spin_hamiltonian_gauge::Array{ComplexF64, 3},
    tmp1::Matrix{ComplexF64},
    tmp2::Matrix{ComplexF64},
    required_pairs,
)
    Base.require_one_based_indexing(out, velocity, spin_hamiltonian_gauge, tmp1, tmp2)
    nb = size(velocity, 1)
    size(velocity, 2) == nb ||
        throw(DimensionMismatch("velocity matrix must be square; got $(size(velocity))"))
    size(out, 1) == nb && size(out, 2) == nb && size(out, 4) == 3 || throw(
        DimensionMismatch(
            "finite_spin_velocity workspace size $(size(out)) incompatible with $(nb) bands and 3 spin axes",
        ),
    )
    size(spin_hamiltonian_gauge, 1) == nb &&
    size(spin_hamiltonian_gauge, 2) == nb &&
    size(spin_hamiltonian_gauge, 3) == 3 || throw(
        DimensionMismatch(
            "spin_hamiltonian_gauge size $(size(spin_hamiltonian_gauge)) incompatible with $(nb) bands and 3 spin axes",
        ),
    )
    size(tmp1) == (nb, nb) && size(tmp2) == (nb, nb) || throw(
        DimensionMismatch(
            "spin Hall mat_tmp scratch sizes ($(size(tmp1)), $(size(tmp2))) incompatible with ($(nb), $(nb))",
        ),
    )
    max_a = min(size(out, 3), size(velocity, 3))
    for (a, s) in required_pairs
        1 <= a <= max_a && 1 <= s <= 3 || throw(
            BoundsError(
                "spin Hall finite spin-velocity pair ($(a), $(s)) out of bounds (a in 1:$(max_a), s in 1:3)",
            ),
        )
        va = @view velocity[:, :, a]
        ss = @view spin_hamiltonian_gauge[:, :, s]
        mul!(tmp1, va, ss)
        mul!(tmp2, ss, va)
        dest = @view out[:, :, a, s]
        @. dest = 0.5 * (tmp1 + tmp2)
    end
    return out
end

# Check shared dimensions and physical bounds before either kernel enters unchecked loops.
function _validate_spin_hall_point(
    out,
    ws,
    energies,
    velocity,
    spin_velocity,
    components,
    energy_axis,
    temperature,
    split_time_reversal,
)
    Base.require_one_based_indexing(
        out,
        energies,
        velocity,
        spin_velocity,
        components,
        energy_axis,
        ws.z_vec,
        ws.z2_vec,
        ws.ac_i_weight,
        ws.ac_c_weight,
        ws.block_occ,
    )
    nE = length(energy_axis)
    ncomp = length(components)
    nch = split_time_reversal ? 2 : 1
    size(out) == (nE, ncomp, nch) || throw(
        DimensionMismatch(
            "spin_hall_kpoint! output size $(size(out)) != ($(nE), $(ncomp), $(nch))",
        ),
    )
    nb = length(energies)
    nb > 0 || throw(ArgumentError("spin_hall_kpoint! requires at least one band"))
    all(isfinite, energies) || throw(ArgumentError("spin_hall_kpoint! energies must be finite"))
    size(velocity, 1) == nb && size(velocity, 2) == nb || throw(
        DimensionMismatch(
            "spin_hall_kpoint! velocity size $(size(velocity)) incompatible with $(nb) bands",
        ),
    )
    size(spin_velocity, 1) == nb && size(spin_velocity, 2) == nb && size(spin_velocity, 4) == 3 ||
        throw(
            DimensionMismatch(
                "spin_hall_kpoint! spin_velocity size $(size(spin_velocity)) incompatible with $(nb) bands and 3 spin axes",
            ),
        )
    sdim_v = size(velocity, 3)
    sdim_sv = size(spin_velocity, 3)
    sdim_phys = min(sdim_v, sdim_sv)
    for (a, b, s) in components
        1 <= a <= sdim_phys && 1 <= b <= sdim_v && 1 <= s <= 3 || throw(
            ArgumentError(
                "spin_hall_kpoint! component ($(a), $(b), $(s)) out of bounds for physical spatial axes 1:$(sdim_phys) (spin_velocity 1:$(sdim_sv), velocity 1:$(sdim_v)), spin axes 1:3",
            ),
        )
    end
    isfinite(temperature) && temperature >= 0.0 ||
        throw(ArgumentError("spin_hall_kpoint! temperature must be finite and nonnegative"))
    return nothing
end

"""
Evaluate the DC k-point spin Hall conductivity integrand in `(hbar/2e) S*m^2` into `out`.

`out` has shape `(n_energies, n_components, n_channels)`, where `n_channels = 2` when
`split_time_reversal = true` (slot 1 = `i-type` T-even spin Berry curvature channel from
`Im(J_nm^{a,s} V_mn^b)`, slot 2 = `c-type` T-odd magnetic/dissipative channel from
`Re(J_nm^{a,s} V_mn^b)`) and `n_channels = 1` when `split_time_reversal = false`
(total `channel_i + channel_c`).

The scan axis contains chemical potentials in eV. Zero broadening is allowed.
"""
function dc_spin_hall_kpoint!(
    out::Array{ComplexF64, 3},
    ws::SpinHallWorkerWorkspace,
    energies::Vector{Float64},
    velocity::Array{ComplexF64, 3},
    spin_velocity::Array{ComplexF64, 4},
    components::AbstractVector{NTuple{3, Int}},
    energy_axis::Vector{Float64};
    temperature::Float64 = 0.0,
    broadening_ev::Float64 = 0.0,
    gap_tolerance::Float64 = 1.0e-10,
    split_time_reversal::Bool = false,
)
    _validate_spin_hall_point(
        out,
        ws,
        energies,
        velocity,
        spin_velocity,
        components,
        energy_axis,
        temperature,
        split_time_reversal,
    )
    eta = broadening_ev
    nb = length(energies)
    nE = length(energy_axis)
    isfinite(eta) && eta >= 0.0 ||
        throw(ArgumentError("DC spin Hall conductivity requires finite broadening_ev >= 0"))
    all(isfinite, energy_axis) ||
        throw(ArgumentError("DC spin Hall conductivity fermi_energies must be finite"))
    size(ws.block_occ, 1) >= nb && size(ws.block_occ, 2) >= nE || throw(
        DimensionMismatch(
            "spin_hall_kpoint! workspace block_occ size $(size(ws.block_occ)) < ($(nb), $(nE))",
        ),
    )
    fill!(out, 0.0 + 0.0im)
    (isempty(components) || nE == 0) && return out
    blocks = MatrixElements.spectral_subspace_blocks(energies; gap_tolerance)
    nblocks = length(blocks)
    nblocks <= 1 && return out
    ncomp = length(components)
    pref = SPIN_HALL_KPOINT_PREFACTOR_SI
    eta2 = eta * eta
    @inbounds for e_idx in 1:nE
        mu = energy_axis[e_idx]
        for bi in 1:nblocks
            ws.block_occ[bi, e_idx] =
                response_occupation(energies[first(blocks[bi])], mu, temperature)
        end
    end
    @inbounds for bi in 1:nblocks
        left = blocks[bi]
        e_left = energies[first(left)]
        for bj in (bi + 1):nblocks
            right = blocks[bj]
            gap = energies[first(right)] - e_left
            denom = gap * gap + eta2
            inv_denom = inv(denom)
            c_scale = eta == 0.0 ? 0.0 : (-2.0 * pref * eta / gap) * inv_denom
            i_scale = -2.0 * pref * inv_denom
            any_occ = false
            for e_idx in 1:nE
                if ws.block_occ[bi, e_idx] != ws.block_occ[bj, e_idx]
                    any_occ = true
                    break
                end
            end
            any_occ || continue
            for c_idx in 1:ncomp
                a, b, s = components[c_idx]
                m_re = 0.0
                m_im = 0.0
                for m in right, n in left
                    prod_val = spin_velocity[n, m, a, s] * velocity[m, n, b]
                    m_re += real(prod_val)
                    m_im += imag(prod_val)
                end
                for e_idx in 1:nE
                    f_nm = ws.block_occ[bi, e_idx] - ws.block_occ[bj, e_idx]
                    f_nm == 0.0 && continue
                    val_i = ComplexF64(f_nm * i_scale * m_im, 0.0)
                    val_c = ComplexF64(f_nm * c_scale * m_re, 0.0)
                    if split_time_reversal
                        out[e_idx, c_idx, 1] += val_i
                        out[e_idx, c_idx, 2] += val_c
                    else
                        out[e_idx, c_idx, 1] += val_i + val_c
                    end
                end
            end
        end
    end
    return out
end

"""
Overwrite the AC integrand in (hbar/2e) S*m^2 for nonnegative photon energies (eV)
at fixed Fermi energy and positive broadening. The energy, component and channel
axes follow the DC kernel. Split channels retain the T-even and T-odd parts.
"""
function ac_spin_hall_kpoint!(
    out::Array{ComplexF64, 3},
    ws::SpinHallWorkerWorkspace,
    energies::Vector{Float64},
    velocity::Array{ComplexF64, 3},
    spin_velocity::Array{ComplexF64, 4},
    components::AbstractVector{NTuple{3, Int}},
    energy_axis::Vector{Float64};
    fermi_energy::Float64,
    temperature::Float64 = 0.0,
    broadening_ev::Float64,
    gap_tolerance::Float64 = 1.0e-10,
    split_time_reversal::Bool = false,
)
    _validate_spin_hall_point(
        out,
        ws,
        energies,
        velocity,
        spin_velocity,
        components,
        energy_axis,
        temperature,
        split_time_reversal,
    )
    eta = broadening_ev
    nb = length(energies)
    nE = length(energy_axis)
    isfinite(eta) && eta > 0.0 ||
        throw(ArgumentError("AC spin Hall conductivity requires finite broadening_ev > 0"))
    isfinite(fermi_energy) ||
        throw(ArgumentError("AC spin Hall conductivity fermi_energy must be finite"))
    all(x -> isfinite(x) && x >= 0.0, energy_axis) ||
        throw(ArgumentError("AC spin Hall conductivity photon_energies must be finite and >= 0"))
    length(ws.z_vec) >= nE &&
    length(ws.z2_vec) >= nE &&
    length(ws.ac_i_weight) >= nE &&
    length(ws.ac_c_weight) >= nE ||
        throw(DimensionMismatch("spin_hall_kpoint! workspace frequency scratch capacity < $(nE)"))
    size(ws.block_occ, 1) >= nb && size(ws.block_occ, 2) >= 1 || throw(
        DimensionMismatch(
            "spin_hall_kpoint! workspace block_occ size $(size(ws.block_occ)) < ($(nb), 1)",
        ),
    )
    fill!(out, 0.0 + 0.0im)
    (isempty(components) || nE == 0) && return out
    blocks = MatrixElements.spectral_subspace_blocks(energies; gap_tolerance)
    nblocks = length(blocks)
    nblocks <= 1 && return out
    return _accumulate_ac_spin_hall!(
        out,
        ws,
        energies,
        velocity,
        spin_velocity,
        components,
        energy_axis,
        blocks,
        fermi_energy,
        temperature,
        eta,
        split_time_reversal,
    )
end

"""
Accumulate complete block-pair traces into a cleared AC integrand. Each active
pair shares its complex frequency weights across all Cartesian components.
The worker owns the scratch and only the current energy prefix is valid.
"""
function _accumulate_ac_spin_hall!(
    out,
    ws,
    energies,
    velocity,
    spin_velocity,
    components,
    energy_axis,
    blocks,
    fermi_energy,
    temperature,
    eta,
    split_time_reversal,
)
    nE = length(energy_axis)
    ncomp = length(components)
    nblocks = length(blocks)
    pref = SPIN_HALL_KPOINT_PREFACTOR_SI
    @inbounds for e_idx in 1:nE
        z = ComplexF64(energy_axis[e_idx], eta)
        ws.z_vec[e_idx] = z
        ws.z2_vec[e_idx] = z * z
    end
    @inbounds for bi in 1:nblocks
        ws.block_occ[bi, 1] =
            response_occupation(energies[first(blocks[bi])], fermi_energy, temperature)
    end
    @inbounds for bi in 1:nblocks
        left = blocks[bi]
        e_left = energies[first(left)]
        occ_left = ws.block_occ[bi, 1]
        for bj in (bi + 1):nblocks
            right = blocks[bj]
            f_nm = occ_left - ws.block_occ[bj, 1]
            f_nm == 0.0 && continue
            gap = energies[first(right)] - e_left
            gap2 = gap * gap
            i_fac = -2.0 * pref * f_nm
            c_fac = (2.0im * pref * f_nm) / gap
            for e_idx in 1:nE
                inv_denom = inv(gap2 - ws.z2_vec[e_idx])
                ws.ac_i_weight[e_idx] = i_fac * inv_denom
                ws.ac_c_weight[e_idx] = (c_fac * ws.z_vec[e_idx]) * inv_denom
            end
            for c_idx in 1:ncomp
                a, b, s = components[c_idx]
                m_re = 0.0
                m_im = 0.0
                for m in right, n in left
                    prod_val = spin_velocity[n, m, a, s] * velocity[m, n, b]
                    m_re += real(prod_val)
                    m_im += imag(prod_val)
                end
                for e_idx in 1:nE
                    val_i = ws.ac_i_weight[e_idx] * m_im
                    val_c = ws.ac_c_weight[e_idx] * m_re
                    if split_time_reversal
                        out[e_idx, c_idx, 1] += val_i
                        out[e_idx, c_idx, 2] += val_c
                    else
                        out[e_idx, c_idx, 1] += val_i + val_c
                    end
                end
            end
        end
    end
    return out
end

# Test whether one exported MatrixElementKind capability bit is populated in KPointMatrixData.
@inline _shc_has_capability(mask::UInt64, kind::MatrixElements.MatrixElementKind) =
    !iszero(mask & (UInt64(1) << Int(kind)))

# Test whether one (velocity_direction, spin_direction) pair was computed in SpinVelocityMatrixData.
@inline _shc_spin_velocity_pair_computed(sv, velocity_direction::Int, spin_direction::Int) =
    !iszero(
        sv.computed_pair_mask &
        (UInt16(1) << ((spin_direction - 1) * 3 + (velocity_direction - 1))),
    )

"""
Prepare velocity and the spin-current vertex at one prepared `KPointMatrixData` point.

When `finite_model == false`, consumes the complete real-space `data.spin_velocity.hamiltonian_gauge`
operator chain (`sHu`/`sIu`); when `finite_model == true`, constructs the closed finite-subspace
vertex `J_sigma^{a,s} = (V_a * sigma^s + sigma^s * V_a) / 2` from `data.spin.hamiltonian_gauge`.
"""
function _prepare_spin_hall_operators!(
    ws,
    data,
    components,
    finite_model,
    velocity_axes,
    spin_velocity_pairs,
)
    Base.require_one_based_indexing(components)
    data.hamiltonian !== nothing && data.hamiltonian.derivatives !== nothing || throw(
        ArgumentError(
            "SPIN_HALL_HAMILTONIAN_DERIVATIVES_NOT_PREPARED: KPointMatrixData lacks hamiltonian_derivatives",
        ),
    )
    data.position !== nothing && data.position.internal_connection !== nothing || throw(
        ArgumentError(
            "SPIN_HALL_INTERNAL_CONNECTION_NOT_PREPARED: KPointMatrixData lacks internal_connection",
        ),
    )
    phys_sdim = size(data.hamiltonian_derivatives, 3)
    for (a, b, s) in components
        1 <= a <= phys_sdim && 1 <= b <= phys_sdim && 1 <= s <= 3 || throw(
            ArgumentError(
                "SPIN_HALL_COMPONENT_AXIS_OUT_OF_BOUNDS: component ($(a), $(b), $(s)) exceeds prepared spatial_dimension=$(phys_sdim) and spin axes 1:3",
            ),
        )
    end
    required_vel_axes = if velocity_axes === nothing
        axes_set = Int[]
        for (a, b, _) in components
            b in axes_set || push!(axes_set, b)
            if finite_model
                a in axes_set || push!(axes_set, a)
            end
        end
        sort!(axes_set)
    else
        for (a, b, _) in components
            b in velocity_axes || throw(
                ArgumentError(
                    "SPIN_HALL_INCOMPLETE_VELOCITY_AXES: velocity axis $(b) required by component ($(a), $(b), _) is missing from velocity_axes",
                ),
            )
            if finite_model && !(a in velocity_axes)
                throw(
                    ArgumentError(
                        "SPIN_HALL_INCOMPLETE_VELOCITY_AXES: finite-model velocity axis $(a) required by component ($(a), $(b), _) is missing from velocity_axes",
                    ),
                )
            end
        end
        velocity_axes
    end
    _spin_hall_prepare_velocity!(
        ws.velocity,
        data.spectrum.energies,
        data.hamiltonian_derivatives,
        data.internal_connection,
        required_vel_axes,
    )
    spin_vel = if finite_model
        data.spin !== nothing && _shc_has_capability(data.computed_mask, MatrixElements.SPIN) ||
            throw(
                ArgumentError(
                    "SPIN_HALL_SPIN_NOT_COMPUTED: defined_finite_model requires computed SPIN capability in KPointMatrixData",
                ),
            )
        required_pairs = if spin_velocity_pairs === nothing
            pairs_list = Tuple{Int, Int}[]
            for (a, _, s) in components
                (a, s) in pairs_list || push!(pairs_list, (a, s))
            end
            pairs_list
        else
            for (a, _, s) in components
                (a, s) in spin_velocity_pairs || throw(
                    ArgumentError(
                        "SPIN_HALL_INCOMPLETE_SPIN_VELOCITY_PAIRS: finite-model pair ($(a), $(s)) required by components is missing from spin_velocity_pairs",
                    ),
                )
            end
            spin_velocity_pairs
        end
        _spin_hall_prepare_finite_spin_velocity!(
            ws.finite_spin_velocity,
            ws.velocity,
            data.spin.hamiltonian_gauge,
            ws.mat_tmp1,
            ws.mat_tmp2,
            required_pairs,
        )
    else
        data.spin_velocity !== nothing &&
        _shc_has_capability(data.computed_mask, MatrixElements.SPIN_VELOCITY) || throw(
            ArgumentError(
                "SPIN_HALL_SPIN_VELOCITY_NOT_COMPUTED: complete_spin_velocity requires computed SPIN_VELOCITY capability in KPointMatrixData",
            ),
        )
        for (a, _, s) in components
            if spin_velocity_pairs !== nothing && !((a, s) in spin_velocity_pairs)
                throw(
                    ArgumentError(
                        "SPIN_HALL_INCOMPLETE_SPIN_VELOCITY_PAIRS: complete-model pair ($(a), $(s)) required by components is missing from spin_velocity_pairs",
                    ),
                )
            end
            _shc_spin_velocity_pair_computed(data.spin_velocity, a, s) || throw(
                ArgumentError(
                    "SPIN_HALL_UNPREPARED_SPIN_VELOCITY_PAIR: spin-velocity pair ($(a), $(s)) was not computed in KPointMatrixData for spatial_dimension=$(phys_sdim)",
                ),
            )
        end
        data.spin_velocity.hamiltonian_gauge
    end
    return spin_vel
end

"""Overwrite the DC spin Hall integrand from a prepared point using worker-owned velocity scratch."""
function dc_spin_hall_conductivity_kpoint!(
    out::Array{ComplexF64, 3},
    ws::SpinHallWorkerWorkspace,
    data::KPointMatrixData,
    components::AbstractVector{NTuple{3, Int}},
    energy_axis::Vector{Float64};
    temperature::Float64 = 0.0,
    broadening_ev::Float64 = 0.0,
    gap_tolerance::Float64 = 1.0e-10,
    finite_model::Bool = false,
    split_time_reversal::Bool = false,
    velocity_axes = nothing,
    spin_velocity_pairs = nothing,
)
    spin_vel = _prepare_spin_hall_operators!(
        ws,
        data,
        components,
        finite_model,
        velocity_axes,
        spin_velocity_pairs,
    )
    return dc_spin_hall_kpoint!(
        out,
        ws,
        data.spectrum.energies,
        ws.velocity,
        spin_vel,
        components,
        energy_axis;
        temperature,
        broadening_ev,
        gap_tolerance,
        split_time_reversal,
    )
end

"""Overwrite the AC spin Hall integrand from a prepared point using worker-owned velocity scratch."""
function ac_spin_hall_conductivity_kpoint!(
    out::Array{ComplexF64, 3},
    ws::SpinHallWorkerWorkspace,
    data::KPointMatrixData,
    components::AbstractVector{NTuple{3, Int}},
    energy_axis::Vector{Float64};
    fermi_energy::Float64,
    temperature::Float64 = 0.0,
    broadening_ev::Float64,
    gap_tolerance::Float64 = 1.0e-10,
    finite_model::Bool = false,
    split_time_reversal::Bool = false,
    velocity_axes = nothing,
    spin_velocity_pairs = nothing,
)
    spin_vel = _prepare_spin_hall_operators!(
        ws,
        data,
        components,
        finite_model,
        velocity_axes,
        spin_velocity_pairs,
    )
    return ac_spin_hall_kpoint!(
        out,
        ws,
        data.spectrum.energies,
        ws.velocity,
        spin_vel,
        components,
        energy_axis;
        fermi_energy,
        temperature,
        broadening_ev,
        gap_tolerance,
        split_time_reversal,
    )
end
