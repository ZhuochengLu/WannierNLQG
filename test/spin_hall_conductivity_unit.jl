using Test
using LinearAlgebra
using JSON3
using SHA
using WannierNLQG

const _SHC_IO = WannierNLQG.IO
const _SHC_CORE = WannierNLQG.Core
const _SHC_RESP = WannierNLQG.Responses
const _SHC_RT = WannierNLQG.Runtime

struct _ZeroBasedCompVector{T} <: AbstractVector{T}
    data::Vector{T}
end
Base.size(v::_ZeroBasedCompVector) = size(v.data)
Base.axes(v::_ZeroBasedCompVector) = (0:(length(v.data) - 1),)
Base.getindex(v::_ZeroBasedCompVector, i::Int) = v.data[i + 1]

function _write_shc_bundle(
    path::AbstractString,
    tb::_SHC_CORE.TightBindingModel;
    spin_r = nothing,
    sh_r = nothing,
    sr_r = nothing,
    shr_r = nothing,
)
    ops = Dict{_SHC_CORE.RealSpaceOperatorKind, _SHC_CORE.RealSpaceOperator}(
        _SHC_CORE.REAL_SPACE_HAMILTONIAN => _SHC_CORE.RealSpaceOperator(
            _SHC_CORE.RealSpaceOperatorSymmetrySpec(_SHC_CORE.REAL_SPACE_HAMILTONIAN, 0, 1, 1),
            tb.r_vectors,
            tb.hamiltonian_r,
        ),
        _SHC_CORE.REAL_SPACE_POSITION => _SHC_CORE.RealSpaceOperator(
            _SHC_CORE.RealSpaceOperatorSymmetrySpec(_SHC_CORE.REAL_SPACE_POSITION, 1, -1, 1),
            tb.r_vectors,
            tb.position_r,
        ),
    )
    if spin_r !== nothing
        ops[_SHC_CORE.REAL_SPACE_SPIN] = _SHC_CORE.RealSpaceOperator(
            _SHC_CORE.RealSpaceOperatorSymmetrySpec(_SHC_CORE.REAL_SPACE_SPIN, 1, 1, -1),
            tb.r_vectors,
            spin_r,
        )
    end
    if sh_r !== nothing
        ops[_SHC_CORE.REAL_SPACE_SPIN_TIMES_HAMILTONIAN] = _SHC_CORE.RealSpaceOperator(
            _SHC_CORE.RealSpaceOperatorSymmetrySpec(
                _SHC_CORE.REAL_SPACE_SPIN_TIMES_HAMILTONIAN,
                1,
                1,
                -1,
            ),
            tb.r_vectors,
            sh_r,
        )
    end
    if sr_r !== nothing
        ops[_SHC_CORE.REAL_SPACE_SPIN_TIMES_POSITION] = _SHC_CORE.RealSpaceOperator(
            _SHC_CORE.RealSpaceOperatorSymmetrySpec(
                _SHC_CORE.REAL_SPACE_SPIN_TIMES_POSITION,
                2,
                -1,
                -1,
            ),
            tb.r_vectors,
            sr_r,
        )
    end
    if shr_r !== nothing
        ops[_SHC_CORE.REAL_SPACE_SPIN_TIMES_HAMILTONIAN_POSITION] = _SHC_CORE.RealSpaceOperator(
            _SHC_CORE.RealSpaceOperatorSymmetrySpec(
                _SHC_CORE.REAL_SPACE_SPIN_TIMES_HAMILTONIAN_POSITION,
                2,
                -1,
                -1,
            ),
            tb.r_vectors,
            shr_r,
        )
    end
    nw = tb.num_orbitals
    r0_idx = findfirst(
        idx ->
            tb.r_vectors[1, idx] == 0 && tb.r_vectors[2, idx] == 0 && tb.r_vectors[3, idx] == 0,
        1:tb.num_r_vectors,
    )
    centers_cart = zeros(Float64, nw, 3)
    if r0_idx !== nothing
        for w in 1:nw, d in 1:3
            centers_cart[w, d] = real(tb.position_r[w, w, d, r0_idx])
        end
    end
    centers_frac = centers_cart * inv(tb.lattice)
    geom = Dict(
        "wannier_center_policy" => "keep_input",
        "real_space_replica_policy" => "input",
        "production_eligible" => false,
        "minimum_distance_materialized" => false,
        "mp_grid" => [2, 2, 2],
        "wannier_center_tolerance" => 1.0e-8,
        "wigner_seitz_tolerance" => 1.0e-5,
        "wigner_seitz_search_size" => 3,
        "raw_wannier_centers_cartesian" => centers_cart,
        "raw_wannier_centers_fractional" => centers_frac,
        "final_wannier_centers_cartesian" => centers_cart,
        "final_wannier_centers_fractional" => centers_frac,
        "center_alignment_lattice_shifts" => zeros(Int, nw, 3),
        "replica_mapping_reference" => "INPUT_SUPPORT_UNMATERIALIZED",
    )
    return _SHC_IO.write_real_space_operator_bundle(
        path,
        tb.lattice,
        tb.r_degeneracies,
        ops;
        geometry = geom,
    )
end

# Construct a 4-band 2D BHZ quantum spin Hall tight-binding model on a square lattice
# (orbitals: s_up, p_up, s_dn, p_dn) with optional T-preserving Rashba spin mixing and
# optional T-breaking Zeeman exchange field.
function _make_bhz_spin_model(;
    a::Float64 = 4.0,
    lz::Float64 = 10.0,
    mass::Float64 = 1.0,
    rashba::Float64 = 0.0,
    zeeman_x::Float64 = 0.0,
    zeeman_z::Float64 = 0.0,
    tilt_x::Float64 = 0.0,
    centers::Matrix{Float64} = zeros(Float64, 3, 4),
)
    lattice = Matrix{Float64}(Diagonal([a, a, lz]))
    r_list = [(0, 0, 0), (1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0)]
    nr = length(r_list)
    r_vectors = zeros(Int, 3, nr)
    for (idx, rv) in enumerate(r_list)
        r_vectors[:, idx] .= rv
    end
    r_deg = ones(Int, nr)

    tau_0 = ComplexF64[1 0; 0 1]
    tau_x = ComplexF64[0 1; 1 0]
    tau_y = ComplexF64[0 -im; im 0]
    tau_z = ComplexF64[1 0; 0 -1]
    sig_0 = ComplexF64[1 0; 0 1]
    sig_x = ComplexF64[0 1; 1 0]
    sig_y = ComplexF64[0 -im; im 0]
    sig_z = ComplexF64[1 0; 0 -1]

    # Spin-up QWZ block: d = (sin(kx a), sin(ky a), cos(kx a) + cos(ky a) - mass) -> C_up = +1 for mass=1.
    # Spin-down partner H_dn(k) = H_up^*(-k): d = (-sin(kx a), sin(ky a), cos(kx a) + cos(ky a) - mass) -> C_dn = -1.
    # With e^{i k.R}:
    #   cos(kx a) = 0.5*(e^{+ikx a} + e^{-ikx a})
    #   sin(kx a) = (1/(2i))*(e^{+ikx a} - e^{-ikx a}) = -0.5im*e^{+ikx a} + 0.5im*e^{-ikx a}
    h_r = zeros(ComplexF64, 4, 4, nr)
    h_r[:, :, 1] .=
        -mass .* kron(sig_0, tau_z) .+ zeeman_z .* kron(sig_z, tau_0) .+
        zeeman_x .* kron(sig_x, tau_0)
    # R = (+1, 0, 0)
    h_r[:, :, 2] .=
        0.5 .* kron(sig_0, tau_z) .+ (-0.5im) .* kron(sig_z, tau_x) .+
        (-0.5im * (-rashba)) .* kron(sig_y, tau_x) .+ (0.5 * tilt_x) .* kron(sig_0, tau_0)
    # R = (-1, 0, 0) = H(+1,0,0)'
    h_r[:, :, 3] .= h_r[:, :, 2]'
    # R = (0, +1, 0)
    h_r[:, :, 4] .=
        0.5 .* kron(sig_0, tau_z) .+ (-0.5im) .* kron(sig_0, tau_y) .+
        (-0.5im * rashba) .* kron(sig_x, tau_x)
    # R = (0, -1, 0) = H(0,+1,0)'
    h_r[:, :, 5] .= h_r[:, :, 4]'

    spin_onsite = zeros(ComplexF64, 4, 4, 3)
    spin_onsite[:, :, 1] .= kron(sig_x, tau_0)
    spin_onsite[:, :, 2] .= kron(sig_y, tau_0)
    spin_onsite[:, :, 3] .= kron(sig_z, tau_0)

    return RealSpaceTBInput(;
        lattice = lattice,
        r_vectors = r_vectors,
        hamiltonian_r = h_r,
        orbital_positions = centers,
        operators = (; spin = spin_onsite),
    )
end

# Independent direct-Kubo reference evaluation over all (n, m) interband pairs on a uniform k-mesh.
function _independent_direct_kubo_shc(
    tb::_SHC_CORE.TightBindingModel,
    spin_onsite::Array{ComplexF64, 3},
    k_mesh::Tuple,
    spatial_dimension::Int,
    energy_axis::Vector{Float64};
    regime::Symbol,
    fermi_energy::Float64 = 0.0,
    temperature::Float64 = 0.0,
    broadening_ev::Float64 = 0.0,
    gap_tolerance::Float64 = 1.0e-10,
)
    nw = tb.num_orbitals
    nr = tb.num_r_vectors
    r_cart = transpose(tb.lattice) * Float64.(tb.r_vectors)
    components = _SHC_RESP.response_component_tuples(:spin_hall_conductivity, spatial_dimension)
    nE = length(energy_axis)
    ncomp = length(components)
    accum = zeros(ComplexF64, nE, ncomp)
    mesh3 = (k_mesh[1], length(k_mesh) >= 2 ? k_mesh[2] : 1, length(k_mesh) >= 3 ? k_mesh[3] : 1)
    nk_total = prod(mesh3)
    pref = _SHC_RESP.SpinHall.SPIN_HALL_KPOINT_PREFACTOR_SI

    occ_fn(e, mu) =
        temperature <= 0.0 ? (e == mu ? 0.5 : (e < mu ? 1.0 : 0.0)) :
        inv(
            1.0 +
            exp(clamp((e - mu) / (_SHC_RT.BOLTZMANN_CONSTANT_EV_K * temperature), -700.0, 700.0)),
        )

    for k3 in 0:(mesh3[3] - 1), k2 in 0:(mesh3[2] - 1), k1 in 0:(mesh3[1] - 1)
        k_frac = (k1 / mesh3[1], k2 / mesh3[2], k3 / mesh3[3])
        H = zeros(ComplexF64, nw, nw)
        dH = zeros(ComplexF64, nw, nw, 3)
        A_w = zeros(ComplexF64, nw, nw, 3)
        for r in 1:nr
            phase =
                cis(
                    2pi * (
                        k_frac[1] * tb.r_vectors[1, r] +
                        k_frac[2] * tb.r_vectors[2, r] +
                        k_frac[3] * tb.r_vectors[3, r]
                    ),
                ) / tb.r_degeneracies[r]
            @views H .+= phase .* tb.hamiltonian_r[:, :, r]
            for a in 1:3
                @views dH[:, :, a] .+= (im * r_cart[a, r] * phase) .* tb.hamiltonian_r[:, :, r]
                @views A_w[:, :, a] .+= phase .* tb.position_r[:, :, a, r]
            end
        end
        F = eigen(Hermitian(H))
        E = F.values
        U = F.vectors
        V = zeros(ComplexF64, nw, nw, spatial_dimension)
        for a in 1:spatial_dimension
            h1 = U' * dH[:, :, a] * U
            A_bar = U' * A_w[:, :, a] * U
            for m in 1:nw, n in 1:nw
                V[n, m, a] = h1[n, m] + im * (E[n] - E[m]) * A_bar[n, m]
            end
        end
        S = zeros(ComplexF64, nw, nw, 3)
        for s in 1:3
            S[:, :, s] .= U' * spin_onsite[:, :, s] * U
        end
        J = zeros(ComplexF64, nw, nw, spatial_dimension, 3)
        for a in 1:spatial_dimension, s in 1:3
            J[:, :, a, s] .= 0.5 .* (V[:, :, a] * S[:, :, s] .+ S[:, :, s] * V[:, :, a])
        end
        exact_deg_tol = 32.0 * eps(Float64) * max(1.0, maximum(abs, E))
        for (c_idx, (a, b, s)) in enumerate(components)
            for n in 1:nw, m in 1:nw
                gap_mn = E[m] - E[n]
                abs(gap_mn) <= exact_deg_tol && continue
                abs(gap_mn) <= gap_tolerance &&
                    error("SPECTRAL_CROSS_BLOCK_GAP_UNRESOLVED: gap=$(abs(gap_mn))")
                M_nm = J[n, m, a, s] * V[m, n, b]
                im_M = imag(M_nm)
                re_M = real(M_nm)
                for (e_idx, e_val) in enumerate(energy_axis)
                    mu = regime == :dc ? e_val : fermi_energy
                    z =
                        regime == :dc ? ComplexF64(0.0, broadening_ev) :
                        ComplexF64(e_val, broadening_ev)
                    fnm = occ_fn(E[n], mu) - occ_fn(E[m], mu)
                    fnm == 0.0 && continue
                    denom = gap_mn * gap_mn - z * z
                    # Ordered (n,m) + (m,n) contributes factor 1 per pair (equivalent to factor 2 over I < J).
                    accum[e_idx, c_idx] +=
                        (-pref * fnm / denom) * im_M +
                        (im * pref * fnm * z / (gap_mn * denom)) * re_M
                end
            end
        end
    end
    inv_measure_si = if spatial_dimension == 3
        inv(abs(det(tb.lattice)) * 1.0e-30)
    elseif spatial_dimension == 2
        inv(norm(cross(vec(tb.lattice[1, :]), vec(tb.lattice[2, :]))) * 1.0e-20)
    else
        inv(norm(vec(tb.lattice[1, :])) * 1.0e-10)
    end
    return accum .* (inv_measure_si / Float64(nk_total))
end

# Measure the warmed block loop with concrete arguments, excluding partition construction.
function ac_accumulation_bytes(args::Vararg{Any, N}) where {N}
    return @allocated _SHC_RESP.SpinHall._accumulate_ac_spin_hall!(args...)
end

# Direct per-component Kubo reference with a degenerate block and an inactive pair.
function check_ac_weights()
    sh = _SHC_RESP.SpinHall
    energies = [-1.5, -1.5, -0.7, 0.0, 0.9]
    blocks = [1:2, 3:3, 4:4, 5:5]
    occ = [1.0, 1.0, 0.5, 0.0]
    components =
        _SHC_RESP.response_component_tuples(:ac_spin_hall_conductivity, 3)::Vector{NTuple{3, Int}}
    @test length(components) == 27
    v = [complex(n + 0.3m, b - 0.7n) for n in 1:5, m in 1:5, b in 1:3]
    j = [complex(0.2n - a, m + 0.4s) for n in 1:5, m in 1:5, a in 1:3, s in 1:3]
    eta = 0.045
    pref = sh.SPIN_HALL_KPOINT_PREFACTOR_SI
    ws = sh.make_spin_hall_worker_workspace(5, 3, 7)
    for axis in ([0.0, 0.2, 1.5, 2.1, 0.7], [0.4]), split in (true, false)
        fill!(ws.ac_i_weight, NaN)
        fill!(ws.ac_c_weight, NaN)
        actual = zeros(ComplexF64, length(axis), 27, split ? 2 : 1)
        expected = zero(actual)
        for bi in eachindex(blocks), bj in (bi + 1):length(blocks)
            left, right = blocks[bi], blocks[bj]
            gap = energies[first(right)] - energies[first(left)]
            f = occ[bi] - occ[bj]
            f == 0 && continue
            for (c, (a, b, s)) in enumerate(components)
                trace = 0.0 + 0.0im
                for m in right, n in left
                    trace += j[n, m, a, s] * v[m, n, b]
                end
                for (e, photon) in enumerate(axis)
                    z = complex(photon, eta)
                    reciprocal = inv(gap * gap - z * z)
                    even = (-2.0 * pref * f * reciprocal) * imag(trace)
                    odd = ((2.0im * pref * f) / gap * z * reciprocal) * real(trace)
                    if split
                        expected[e, c, 1] += even
                        expected[e, c, 2] += odd
                    else
                        expected[e, c, 1] += even + odd
                    end
                end
            end
        end
        sh.ac_spin_hall_kpoint!(
            actual,
            ws,
            energies,
            v,
            j,
            components,
            axis;
            fermi_energy = 0.0,
            broadening_ev = eta,
            split_time_reversal = split,
        )
        for channel in axes(actual, 3)
            @test !iszero(expected[:, :, channel])
            @test maximum(abs, actual[:, :, channel] .- expected[:, :, channel]) == 0.0
        end
        fill!(actual, 0)
        bytes = ac_accumulation_bytes(
            actual,
            ws,
            energies,
            v,
            j,
            components,
            axis,
            blocks,
            0.0,
            0.0,
            eta,
            split,
        )
        @test bytes == 0
        @test actual == expected
    end
    for field in (:ac_i_weight, :ac_c_weight)
        short_ws = sh.make_spin_hall_worker_workspace(5, 3, 1)
        empty!(getfield(short_ws, field))
        @test_throws DimensionMismatch sh.ac_spin_hall_kpoint!(
            zeros(ComplexF64, 1, 27, 1),
            short_ws,
            energies,
            v,
            j,
            components,
            [0.4];
            fermi_energy = 0.0,
            broadening_ev = eta,
        )
    end
end

@testset "AC spin Hall weights in all 27 components" begin
    check_ac_weights()
end

@testset "Spin Hall preparation without explicit task plans" begin
    model = _make_bhz_spin_model()
    mesh = BZMesh(k_mesh = (2, 2), spatial_dimension = 2)
    plane = KSlice(
        k_mesh = (2, 2),
        spatial_dimension = 2,
        origin = (0.0, 0.0),
        vector_1 = (1.0, 0.0),
        vector_2 = (0.0, 1.0),
    )
    dc = SpinHallParameters(
        fermi_energies = [0.0],
        temperature = 0.0,
        input_semantics = :defined_finite_model,
    )
    ac = ACSpinHallParameters(
        photon_energies = [1.2],
        fermi_energy = 0.0,
        temperature = 0.0,
        broadening_ev = 0.1,
        input_semantics = :defined_finite_model,
    )
    mktempdir() do directory
        for (label, physics) in (("SHC", dc), ("ACSHC", ac), ("SHCK", dc), ("ACSHCK", ac))
            slice = endswith(label, "K")
            observable =
                slice ? KSliceSelection(component = TensorComponent(1, 2, 3)) : FullTensor()
            config = TaskConfig(;
                model,
                sampling = slice ? plane : mesh,
                tasks = [TaskSpec(; id = label, quantity = label, physics, observable)],
                execution = ExecutionOptions(fourier_backend = "direct"),
                output = OutputOptions(output_root = directory, progress_enabled = false),
            )
            cfg = only(_SHC_RT.compile_task_configs(config))
            specs = _SHC_RT.validate_config(cfg)
            ctx = _SHC_RT.prepare_run_context(cfg, specs)
            prepared = if slice
                _SHC_RT._run_kslice_bundle_fused!(cfg, ctx, specs; prepare_only = true)
            else
                controls = _SHC_RT.make_bundle_plan(cfg, specs).controls
                _SHC_RT._run_integral_bundle_fused!(cfg, ctx, specs, controls; prepare_only = true)
            end
            try
                @test prepared isa _SHC_RT.PreparedResponseTask
                contract = first(prepared.point_evaluators).value_contract
                @test contract.prefactor == :raw_shc_integrand
                @test contract.shape == (1, slice ? 1 : 12, 1)
            finally
                prepared.cleanup!()
            end
        end
    end
end

@testset "Spin Hall Conductivity (Wave 3B — DC & AC, SI units, magnetic symmetry, 2D KSlice)" begin
    @testset "SI unit constants and universal conversion" begin
        @test _SHC_RESP.SpinHall.SPIN_HALL_HBAR_OVER_E_OHM_CM_TO_HBAR_OVER_2E_S_M == 200.0
        expected_q2d = _SHC_RESP.RESPONSE_CHARGE_C^2 / (pi * _SHC_RESP.RESPONSE_HBAR_JS)
        @test isapprox(
            _SHC_RESP.SpinHall.SPIN_HALL_QUANTUM_2D_HBAR_OVER_2E_S,
            expected_q2d;
            rtol = 1e-15,
        )
        @test isapprox(
            _SHC_RESP.SpinHall.SPIN_HALL_QUANTUM_2D_HBAR_OVER_2E_S,
            7.74809173e-5;
            rtol = 1e-8,
        )
    end

    @testset "2D QSH BHZ quantized DC sheet conductivity, L_z*sigma_3D, pure T symmetry, and gauge invariance" begin
        model_qsh = _make_bhz_spin_model(; a = 4.0, lz = 10.0, mass = 1.0)
        q2d = _SHC_RESP.SpinHall.SPIN_HALL_QUANTUM_2D_HBAR_OVER_2E_S
        mktempdir() do tmp
            # 2D sheet DC conductivity
            cfg_2d = TaskConfig(
                model = model_qsh,
                sampling = BZMesh(; k_mesh = (28, 28), spatial_dimension = 2),
                tasks = [
                    TaskSpec(
                        id = "bhz_dc_2d",
                        quantity = "SHC",
                        method = "Conventional",
                        physics = SpinHallParameters(;
                            fermi_energies = [-0.2, 0.0, 0.2],
                            temperature = 0.0,
                            broadening_ev = 0.0,
                            input_semantics = :defined_finite_model,
                        ),
                        observable = FullTensor(),
                    ),
                ],
                execution = ExecutionOptions(fourier_backend = "direct"),
                output = OutputOptions(
                    output_root = joinpath(tmp, "out_2d"),
                    system_name = "bhz",
                    progress_enabled = false,
                ),
            )
            res_2d = WannierNLQG.run(cfg_2d)
            tbl_2d = read_spin_hall_result(joinpath(tmp, "out_2d", "bhz_dc_2d"))
            @test tbl_2d.quantity == :spin_hall_conductivity
            @test tbl_2d.scope == :bz_integral
            @test tbl_2d.spatial_dimension == 2
            @test tbl_2d.units == "(hbar/2e) S"
            @test length(tbl_2d.components) == 12
            idx_xyz = findfirst(==((1, 2, 3)), tbl_2d.components)
            idx_yxz = findfirst(==((2, 1, 3)), tbl_2d.components)
            for row in 1:3
                @test abs(real(tbl_2d.values[row, idx_xyz]) - q2d) < 1.0e-10
                @test abs(imag(tbl_2d.values[row, idx_xyz])) < 1.0e-14
                @test abs(real(tbl_2d.values[row, idx_yxz]) + q2d) < 1.0e-10
                @test abs(imag(tbl_2d.values[row, idx_yxz])) < 1.0e-14
            end

            # 3D bulk normalization satisfies sigma_2D = L_z * sigma_3D exactly
            cfg_3d = TaskConfig(
                model = model_qsh,
                sampling = BZMesh(; k_mesh = (28, 28, 1), spatial_dimension = 3),
                tasks = [
                    TaskSpec(
                        id = "bhz_dc_3d",
                        quantity = "spin_hall_conductivity",
                        method = "Conventional",
                        physics = SpinHallParameters(;
                            fermi_energies = [0.0],
                            temperature = 0.0,
                            broadening_ev = 0.0,
                            input_semantics = :defined_finite_model,
                        ),
                        observable = FullTensor(),
                    ),
                ],
                execution = ExecutionOptions(fourier_backend = "direct"),
                output = OutputOptions(
                    output_root = joinpath(tmp, "out_3d"),
                    system_name = "bhz",
                    progress_enabled = false,
                ),
            )
            WannierNLQG.run(cfg_3d)
            tbl_3d = read_spin_hall_result(joinpath(tmp, "out_3d", "bhz_dc_3d"))
            @test tbl_3d.spatial_dimension == 3
            @test tbl_3d.units == "(hbar/2e) S/m"
            @test length(tbl_3d.components) == 27
            idx_xyz_3d = findfirst(==((1, 2, 3)), tbl_3d.components)
            lz_m = 10.0e-10
            @test abs(lz_m * tbl_3d.values[1, idx_xyz_3d] - tbl_2d.values[2, idx_xyz]) < 1.0e-15

            # Pure time-reversal symmetry preserves nonzero quantized SHC and matches Full-BZ
            tr_rep = ComplexF64[0 0 -1 0; 0 0 0 -1; 1 0 0 0; 0 1 0 0]
            ops_tr = [
                PointOrbitalSymmetryOperation(;
                    rotation_fractional = Matrix{Int}(I, 3, 3),
                    translation_fractional = zeros(Float64, 3),
                    representation = Matrix{ComplexF64}(I, 4, 4),
                    antiunitary = false,
                ),
                PointOrbitalSymmetryOperation(;
                    rotation_fractional = Matrix{Int}(I, 3, 3),
                    translation_fractional = zeros(Float64, 3),
                    representation = tr_rep,
                    antiunitary = true,
                ),
            ]
            sym_path =
                write_native_response_symmetry(joinpath(tmp, "tr_sym.json"), model_qsh, ops_tr)
            cfg_tr = TaskConfig(
                model = model_qsh,
                sampling = BZMesh(; k_mesh = (28, 28), spatial_dimension = 2),
                tasks = [
                    TaskSpec(
                        id = "bhz_tr_ibz",
                        quantity = "SHC",
                        method = "Conventional",
                        physics = SpinHallParameters(;
                            fermi_energies = [-0.2, 0.0, 0.2],
                            temperature = 0.0,
                            broadening_ev = 0.0,
                            input_semantics = :defined_finite_model,
                        ),
                        observable = FullTensor(),
                    ),
                ],
                execution = ExecutionOptions(
                    fourier_backend = "direct",
                    response_symmetry_file = sym_path,
                    response_symmetry_kmesh_mode = "reduced",
                    response_symmetry_report_enabled = true,
                ),
                output = OutputOptions(
                    output_root = joinpath(tmp, "out_tr"),
                    system_name = "bhz",
                    progress_enabled = false,
                ),
            )
            WannierNLQG.run(cfg_tr)
            tbl_tr = read_spin_hall_result(joinpath(tmp, "out_tr", "bhz_tr_ibz"))
            @test maximum(abs, tbl_tr.values .- tbl_2d.values) < 1.0e-12
            @test abs(real(tbl_tr.values[2, idx_xyz]) - q2d) < 1.0e-10

            # Gauge invariance under arbitrary unitary orbital rotation
            rng_mat = ComplexF64[
                1.0 0.3+0.2im -0.1+0.4im 0.2-0.1im
                -0.2+0.1im 0.9 0.3-0.2im -0.4+0.1im
                0.1+0.3im -0.2-0.1im 1.1 0.2+0.3im
                -0.3+0.2im 0.1+0.4im -0.2+0.1im 0.8
            ]
            Q_rot = Matrix(qr(rng_mat).Q)
            tb_orig = model_qsh.model
            h_rot = similar(tb_orig.hamiltonian_r)
            for r in 1:tb_orig.num_r_vectors
                h_rot[:, :, r] .= Q_rot * tb_orig.hamiltonian_r[:, :, r] * Q_rot'
            end
            s_rot = similar(model_qsh.operators.spin)
            for s in 1:3
                s_rot[:, :, s] .= Q_rot * model_qsh.operators.spin[:, :, s] * Q_rot'
            end
            model_rot = RealSpaceTBInput(;
                lattice = tb_orig.lattice,
                r_vectors = tb_orig.r_vectors,
                hamiltonian_r = h_rot,
                orbital_positions = zeros(Float64, 3, 4),
                operators = (; spin = s_rot),
            )
            cfg_rot = TaskConfig(
                model = model_rot,
                sampling = BZMesh(; k_mesh = (10, 10), spatial_dimension = 2),
                tasks = [
                    TaskSpec(
                        id = "rot_ac",
                        quantity = "ACSHC",
                        method = "Conventional",
                        physics = ACSpinHallParameters(;
                            photon_energies = [0.0, 1.5, 2.5],
                            fermi_energy = 0.0,
                            temperature = 0.0,
                            broadening_ev = 0.1,
                            input_semantics = :defined_finite_model,
                        ),
                        observable = FullTensor(),
                    ),
                ],
                execution = ExecutionOptions(fourier_backend = "direct"),
                output = OutputOptions(
                    output_root = joinpath(tmp, "out_rot"),
                    system_name = "bhz_rot",
                    progress_enabled = false,
                ),
            )
            cfg_unrot = TaskConfig(
                model = model_qsh,
                sampling = BZMesh(; k_mesh = (10, 10), spatial_dimension = 2),
                tasks = cfg_rot.tasks,
                execution = cfg_rot.execution,
                output = OutputOptions(
                    output_root = joinpath(tmp, "out_unrot"),
                    system_name = "bhz",
                    progress_enabled = false,
                ),
            )
            WannierNLQG.run(cfg_rot)
            WannierNLQG.run(cfg_unrot)
            t_rot = read_spin_hall_result(joinpath(tmp, "out_rot", "rot_ac"))
            t_unrot = read_spin_hall_result(joinpath(tmp, "out_unrot", "rot_ac"))
            @test maximum(abs, t_rot.values .- t_unrot.values) < 1.0e-12
        end
    end

    @testset "2D Rashba + Zeeman multiband DC & AC vs independent Kubo, AC(0)=DC, identity=-LOR, Mixed=Direct" begin
        model_rz = _make_bhz_spin_model(;
            a = 4.0,
            lz = 10.0,
            mass = 1.1,
            rashba = 0.45,
            zeeman_x = 0.25,
            zeeman_z = 0.30,
            tilt_x = 0.15,
        )
        k_mesh = (8, 8)
        dc_mus = [-0.8, 0.0, 0.6]
        ac_omegas = [0.0, 0.8, 1.8, 2.6]
        eta = 0.08

        ref_dc_clean = _independent_direct_kubo_shc(
            model_rz.model,
            model_rz.operators.spin,
            k_mesh,
            2,
            dc_mus;
            regime = :dc,
            temperature = 300.0,
            broadening_ev = 0.0,
        )
        ref_dc_broad = _independent_direct_kubo_shc(
            model_rz.model,
            model_rz.operators.spin,
            k_mesh,
            2,
            [0.0];
            regime = :dc,
            temperature = 300.0,
            broadening_ev = eta,
        )
        ref_ac = _independent_direct_kubo_shc(
            model_rz.model,
            model_rz.operators.spin,
            k_mesh,
            2,
            ac_omegas;
            regime = :ac,
            fermi_energy = 0.0,
            temperature = 300.0,
            broadening_ev = eta,
        )

        mktempdir() do tmp
            cfg_multi = TaskConfig(
                model = model_rz,
                sampling = BZMesh(; k_mesh, spatial_dimension = 2),
                tasks = [
                    TaskSpec(
                        id = "dc_clean",
                        quantity = "SHC",
                        physics = SpinHallParameters(;
                            fermi_energies = dc_mus,
                            temperature = 300.0,
                            broadening_ev = 0.0,
                            input_semantics = :defined_finite_model,
                        ),
                    ),
                    TaskSpec(
                        id = "dc_broad",
                        quantity = "SHC",
                        physics = SpinHallParameters(;
                            fermi_energies = [0.0],
                            temperature = 300.0,
                            broadening_ev = eta,
                            input_semantics = :defined_finite_model,
                        ),
                    ),
                    TaskSpec(
                        id = "ac_spec",
                        quantity = "ACSHC",
                        physics = ACSpinHallParameters(;
                            photon_energies = ac_omegas,
                            fermi_energy = 0.0,
                            temperature = 300.0,
                            broadening_ev = eta,
                            input_semantics = :defined_finite_model,
                        ),
                    ),
                ],
                execution = ExecutionOptions(fourier_backend = "direct"),
                output = OutputOptions(
                    output_root = joinpath(tmp, "direct"),
                    system_name = "rz",
                    progress_enabled = false,
                ),
            )
            WannierNLQG.run(cfg_multi)
            t_dc_clean = read_spin_hall_result(joinpath(tmp, "direct", "dc_clean"))
            t_dc_broad = read_spin_hall_result(joinpath(tmp, "direct", "dc_broad"))
            t_ac = read_spin_hall_result(joinpath(tmp, "direct", "ac_spec"))

            @test maximum(abs, t_dc_clean.values .- ref_dc_clean) < 1.0e-12
            @test maximum(abs, t_dc_broad.values .- ref_dc_broad) < 1.0e-12
            @test maximum(abs, t_ac.values .- ref_ac) < 1.0e-12
            # AC at omega = 0 with broadening eta equals DC with broadening eta identically
            @test maximum(abs, t_ac.values[1, :] .- t_dc_broad.values[1, :]) < 1.0e-13
            # Both real and imaginary AC components are nontrivially populated (absorption peak)
            @test maximum(abs, real.(t_ac.values)) > 1.0e-7
            @test maximum(abs, imag.(t_ac.values)) > 1.0e-7

            # Mixed FFT vs Direct Fourier equivalence
            cfg_mixed = TaskConfig(
                model = model_rz,
                sampling = BZMesh(; k_mesh, spatial_dimension = 2),
                tasks = [cfg_multi.tasks[3]],
                execution = ExecutionOptions(
                    fourier_backend = "mixed",
                    NKdiv = (2, 2),
                    NKFFT = (4, 4),
                ),
                output = OutputOptions(
                    output_root = joinpath(tmp, "mixed"),
                    system_name = "rz",
                    progress_enabled = false,
                ),
            )
            WannierNLQG.run(cfg_mixed)
            t_ac_mixed = read_spin_hall_result(joinpath(tmp, "mixed", "ac_spec"))
            @test maximum(abs, t_ac_mixed.values .- t_ac.values) < 1.0e-13

            # Identity spin channel (sigma^z -> I_4) reproduces -LinearOpticalResponse interband
            spin_id = zeros(ComplexF64, 4, 4, 3)
            for s in 1:3
                spin_id[:, :, s] .= Matrix{ComplexF64}(I, 4, 4)
            end
            model_id = RealSpaceTBInput(;
                lattice = model_rz.model.lattice,
                r_vectors = model_rz.model.r_vectors,
                hamiltonian_r = model_rz.model.hamiltonian_r,
                orbital_positions = zeros(Float64, 3, 4),
                operators = (; spin = spin_id),
            )
            cfg_lor_cmp = TaskConfig(
                model = model_id,
                sampling = BZMesh(; k_mesh = (6, 6, 1), spatial_dimension = 3),
                tasks = [
                    TaskSpec(
                        id = "shc_id",
                        quantity = "ACSHC",
                        physics = ACSpinHallParameters(;
                            photon_energies = [0.6, 1.5],
                            fermi_energy = 0.0,
                            temperature = 300.0,
                            broadening_ev = 0.12,
                            input_semantics = :defined_finite_model,
                        ),
                    ),
                    TaskSpec(
                        id = "lor_ref",
                        quantity = "LOR",
                        method = "Conventional",
                        physics = LinearOpticalResponseParameters(;
                            photon_energies = [0.6, 1.5],
                            fermi_energy = 0.0,
                            temperature = 300.0,
                            relaxation = SeparateRelaxation(;
                                gamma_intra_ev = 0.12,
                                gamma_inter_ev = 0.12,
                            ),
                        ),
                        numerics = Numerics(; denominator_regularization = 1.0e-9),
                    ),
                ],
                execution = ExecutionOptions(fourier_backend = "direct"),
                output = OutputOptions(
                    output_root = joinpath(tmp, "lor_cmp"),
                    system_name = "id_cmp",
                    progress_enabled = false,
                ),
            )
            WannierNLQG.run(cfg_lor_cmp)
            t_shc_id = read_spin_hall_result(joinpath(tmp, "lor_cmp", "shc_id"))
            # Read LOR quantum_metric + berry_curvature interband components
            _read_lor_dat(p) = begin
                col_line = ""
                rows = Vector{Vector{Float64}}()
                for line in eachline(p)
                    s = strip(line)
                    isempty(s) && continue
                    if startswith(s, "#")
                        !occursin("=", s) && (col_line = strip(s[2:end]))
                    else
                        push!(rows, parse.(Float64, split(s)))
                    end
                end
                toks = split(col_line)[2:end]
                labels = [replace(toks[2 * k - 1], "_real" => "") for k in 1:(length(toks) ÷ 2)]
                vals = Matrix{ComplexF64}(undef, length(rows), length(labels))
                for (r, row) in enumerate(rows), k in eachindex(labels)
                    vals[r, k] = ComplexF64(row[1 + 2 * k - 1], row[1 + 2 * k])
                end
                (labels = labels, values = vals)
            end
            lor_qm = _read_lor_dat(
                joinpath(tmp, "lor_cmp", "lor_ref", "linear_optical_response_quantum_metric.dat"),
            )
            lor_bc = _read_lor_dat(
                joinpath(tmp, "lor_cmp", "lor_ref", "linear_optical_response_berry_curvature.dat"),
            )
            lor_inter = lor_qm.values .+ lor_bc.values
            # Compare every (a, b) with spin_axis = 3 (identity operator) against -lor_inter
            for (lor_idx, lbl) in enumerate(lor_qm.labels)
                a = lbl[1] == 'x' ? 1 : lbl[1] == 'y' ? 2 : 3
                b = lbl[2] == 'x' ? 1 : lbl[2] == 'y' ? 2 : 3
                shc_idx = findfirst(==((a, b, 3)), t_shc_id.components)
                scale_ref = max(maximum(abs, lor_inter[:, lor_idx]), 1.0)
                @test maximum(abs, t_shc_id.values[:, shc_idx] .+ lor_inter[:, lor_idx]) /
                      scale_ref < 1.0e-12
            end
        end
    end

    @testset "DC and AC magnetic point-group symmetry: mirror/inversion axial signs & antiunitary dual i/c IBZ" begin
        # 1. Exact tensor-projector checks for M_z (det=-1) and Inversion P (det=-1)
        R_id = Matrix{Float64}(I, 3, 3)
        R_mz = Diagonal([1.0, 1.0, -1.0]) |> Matrix
        R_inv = -Matrix{Float64}(I, 3, 3)
        op_id = _SHC_IO.ResponseSymmetryOperation(Matrix{Int}(I, 3, 3), zeros(3), R_id, false)
        op_mz =
            _SHC_IO.ResponseSymmetryOperation(Diagonal([1, 1, -1]) |> Matrix, zeros(3), R_mz, false)
        op_inv = _SHC_IO.ResponseSymmetryOperation(-Matrix{Int}(I, 3, 3), zeros(3), R_inv, false)

        # Under M_z (det(R) = -1): sigma_{xy}^z has R_xx R_yy R_zz det(R) = (+1)(+1)(-1)(-1) = +1 (allowed),
        # while sigma_{xy}^x has (+1)(+1)(+1)(-1) = -1 (forbidden)!
        p_mz = _SHC_RESP.response_symmetry_projector(
            :spin_hall_conductivity,
            2,
            [op_id, op_mz];
            component_part = :i_type,
        )
        labels_2d = _SHC_RESP.response_component_labels(:spin_hall_conductivity, 2)
        idx_xyz = findfirst(==("xyz"), labels_2d)
        idx_xyx = findfirst(==("xyx"), labels_2d)
        idx_xyy = findfirst(==("xyy"), labels_2d)
        @test abs(p_mz[idx_xyz, idx_xyz] - 1.0) < 1.0e-12
        @test abs(p_mz[idx_xyx, idx_xyx]) < 1.0e-12
        @test abs(p_mz[idx_xyy, idx_xyy]) < 1.0e-12

        # Under Inversion P (det(R) = -1): R_aa R_bb R_cc det(R) = (-1)^3 * (-1) = +1 -> ALL components allowed!
        p_inv = _SHC_RESP.response_symmetry_projector(
            :spin_hall_conductivity,
            3,
            [op_id, op_inv];
            component_part = :i_type,
        )
        @test maximum(abs, p_inv .- Matrix{Float64}(I, 27, 27)) < 1.0e-12

        # 2. Antiunitary magnetic point-group operation (M_x * T) with finite broadening eta > 0 (DC & AC):
        # Construct a magnetic 2D model invariant under g = M_x * T where:
        #   R_frac = diag(-1, 1, 1), det(R) = -1, antiunitary = true
        #   Under M_x * T: k = (kx, ky) -> -R*k = (kx, -ky)
        #   Orbital rep: D = M_x_spin * T_spin (x) tau_0 = (-i*sig_x) * (-i*sig_y) = -i*sig_z -> D = sig_z (x) tau_0!
        #   Verify spin action: D * conj(sig_a) * D' = (-1) * det(R) * R * sig = +R * sig = (-sig_x, +sig_y, +sig_z)!
        #     sig_z * conj(sig_x) * sig_z = sig_z * sig_x * sig_z = -sig_x (match!)
        #     sig_z * conj(sig_y) * sig_z = sig_z * (-sig_y) * sig_z = +sig_y (match!)
        #     sig_z * conj(sig_z) * sig_z = +sig_z (match!)
        #   Check BHZ + zeeman_z + tilt_x (NO zeeman_x, NO rashba? Wait: check Rashba!):
        #     d_x*sig_z*tau_x = sin(kx)*sig_z*tau_x: under M_x*T, sin(kx) -> sin(kx), D*conj(sig_z*tau_x)*D' = +sig_z*tau_x (invariant!)
        #     d_y*sig_0*tau_y = sin(ky)*sig_0*tau_y: sin(-ky) = -sin(ky), conj(tau_y) = -tau_y -> (-1)*(-1) = +1 (invariant!)
        #     d_z*sig_0*tau_z = (cos kx + cos ky - M)*sig_0*tau_z -> invariant!
        #     zeeman_z*sig_z*tau_0: D*conj(sig_z)*D' = +sig_z -> invariant! (breaks T, keeps M_x*T!)
        #     rashba: sin(ky)*sig_x*tau_x -> (-sin ky)*(-sig_x)*tau_x = +invariant!
        #             -sin(kx)*sig_y*tau_x -> -sin(kx)*(+sig_y)*tau_x = +invariant!
        #     tilt_x*cos(kx)*sig_0*tau_0 -> invariant!
        model_mag = _make_bhz_spin_model(;
            a = 4.0,
            lz = 10.0,
            mass = 1.1,
            rashba = 0.4,
            zeeman_x = 0.0,
            zeeman_z = 0.35,
            tilt_x = 0.2,
        )
        R_mx = Matrix{Int}(Diagonal([-1, 1, 1]))
        D_mxt = kron(ComplexF64[1 0; 0 -1], ComplexF64[1 0; 0 1])
        ops_mag = [
            PointOrbitalSymmetryOperation(;
                rotation_fractional = Matrix{Int}(I, 3, 3),
                translation_fractional = zeros(Float64, 3),
                representation = Matrix{ComplexF64}(I, 4, 4),
                antiunitary = false,
            ),
            PointOrbitalSymmetryOperation(;
                rotation_fractional = R_mx,
                translation_fractional = zeros(Float64, 3),
                representation = D_mxt,
                antiunitary = true,
            ),
        ]
        mktempdir() do tmp
            sym_mag_path =
                write_native_response_symmetry(joinpath(tmp, "mxt_sym.json"), model_mag, ops_mag)
            eta = 0.12
            tasks_mag = [
                TaskSpec(
                    id = "mag_dc",
                    quantity = "SHC",
                    physics = SpinHallParameters(;
                        fermi_energies = [-0.5, 0.0, 0.5],
                        temperature = 300.0,
                        broadening_ev = eta,
                        input_semantics = :defined_finite_model,
                    ),
                ),
                TaskSpec(
                    id = "mag_ac",
                    quantity = "ACSHC",
                    physics = ACSpinHallParameters(;
                        photon_energies = [0.0, 1.0, 2.0],
                        fermi_energy = 0.0,
                        temperature = 300.0,
                        broadening_ev = eta,
                        input_semantics = :defined_finite_model,
                    ),
                ),
            ]
            cfg_full = TaskConfig(
                model = model_mag,
                sampling = BZMesh(; k_mesh = (10, 10), spatial_dimension = 2),
                tasks = tasks_mag,
                execution = ExecutionOptions(fourier_backend = "direct"),
                output = OutputOptions(
                    output_root = joinpath(tmp, "mag_full"),
                    system_name = "mag",
                    progress_enabled = false,
                ),
            )
            cfg_ibz = TaskConfig(
                model = model_mag,
                sampling = BZMesh(; k_mesh = (10, 10), spatial_dimension = 2),
                tasks = tasks_mag,
                execution = ExecutionOptions(
                    fourier_backend = "direct",
                    response_symmetry_file = sym_mag_path,
                    response_symmetry_kmesh_mode = "reduced",
                    response_symmetry_report_enabled = true,
                ),
                output = OutputOptions(
                    output_root = joinpath(tmp, "mag_ibz"),
                    system_name = "mag",
                    progress_enabled = false,
                ),
            )
            WannierNLQG.run(cfg_full)
            WannierNLQG.run(cfg_ibz)

            full_dc = read_spin_hall_result(joinpath(tmp, "mag_full", "mag_dc"))
            ibz_dc = read_spin_hall_result(joinpath(tmp, "mag_ibz", "mag_dc"))
            full_ac = read_spin_hall_result(joinpath(tmp, "mag_full", "mag_ac"))
            ibz_ac = read_spin_hall_result(joinpath(tmp, "mag_ibz", "mag_ac"))

            @test maximum(abs, ibz_dc.values .- full_dc.values) < 1.0e-12
            @test maximum(abs, ibz_ac.values .- full_ac.values) < 1.0e-12

            # Verify BOTH i-type-allowed and c-type-allowed components are simultaneously nonzero
            # in BOTH real and imaginary parts of AC (confirming naive Re=i/Im=c would fail!).
            # Under M_x*T (R = diag(-1,1,1), det=-1, eta_g=-1):
            #   i-type sign for (x,y,z): det(R)*(-1)*(+1)*(+1) = +1 (i-type allowed, c-type forbidden)
            #   c-type sign for (x,x,z): eta_g*det(R)*(-1)*(-1)*(+1) = +1 (c-type allowed, i-type forbidden)
            i_xyz = findfirst(==((1, 2, 3)), full_ac.components)
            i_xxz = findfirst(==((1, 1, 3)), full_ac.components)
            @test maximum(abs, real.(full_ac.values[:, i_xyz])) > 1.0e-7
            @test maximum(abs, imag.(full_ac.values[:, i_xyz])) > 1.0e-7
            @test maximum(abs, real.(full_ac.values[:, i_xxz])) > 1.0e-7
            @test maximum(abs, imag.(full_ac.values[:, i_xxz])) > 1.0e-7
            # And in DC with eta > 0, c-type (x,x,z) is real and nonzero while i-type (x,y,z) is real and nonzero!
            @test maximum(abs, real.(full_dc.values[:, i_xxz])) > 1.0e-7
            @test maximum(abs, real.(full_dc.values[:, i_xyz])) > 1.0e-7
        end
    end

    @testset "Format-1 external response_symmetry.json Path A + Path B certification (6-op complete_spin_velocity & fail-closed)" begin
        # Build a 2D magnetic BHZ model invariant under g = M_x * T (R = diag(-1,1,1), D = sig_z (x) tau_0)
        # with nontrivial symmetric Wannier centers c_w = (0, y_w, 0) invariant under M_x:
        #   R_mx * (0, y_w, 0) = (0, y_w, 0) with zero lattice shift!
        centers_sym = Float64[
            0.0 0.0 0.0 0.0
            0.6 0.6 0.6 0.6
            0.0 0.0 0.0 0.0
        ]
        model_f1 = _make_bhz_spin_model(;
            a = 4.0,
            lz = 10.0,
            mass = 1.1,
            rashba = 0.4,
            zeeman_x = 0.0,
            zeeman_z = 0.35,
            tilt_x = 0.2,
            centers = centers_sym,
        )
        tb = model_f1.model
        nr = tb.num_r_vectors
        spin_r = zeros(ComplexF64, 4, 4, 3, nr)
        spin_r[:, :, :, 1] .= model_f1.operators.spin
        sh_r = zeros(ComplexF64, 4, 4, 3, nr)
        sr_r = zeros(ComplexF64, 4, 4, 3, 3, nr)
        shr_r = zeros(ComplexF64, 4, 4, 3, 3, nr)
        for r in 1:nr, s in 1:3
            sh_r[:, :, s, r] .= model_f1.operators.spin[:, :, s] * tb.hamiltonian_r[:, :, r]
        end
        # Closed-subspace right-center affine term Sr(R)[a,b,p,s] = S(R)[a,b,s] * c_b[p],
        # SHr(R)[a,b,p,s] = SH(R)[a,b,s] * c_b[p], PLUS a nontrivial M_x*T-covariant external
        # contribution on (pos=y, spin=z):
        #   Under M_x*T (cpar=-1, R=diag(-1,1,1), anti=true, D=sig_z (x) tau_0):
        #   coeff(pos=y, spin=z) = (-1)*(+1)*(+1) = -1, anti gives -conj -> +conj!
        #   So a real anti-Hermitian matrix commuting with D (kron(sig_0, [0 1; -1 0])) is
        #   both strictly M_x*T-covariant AND survives Hermitianization of -i*SHr!
        anti_tau = ComplexF64[0 1; -1 0]
        sig_0 = ComplexF64[1 0; 0 1]
        for r in 1:nr, s in 1:3, p in 1:3, col in 1:4, row in 1:4
            sr_r[row, col, p, s, r] = spin_r[row, col, s, r] * centers_sym[p, col]
            shr_r[row, col, p, s, r] = sh_r[row, col, s, r] * centers_sym[p, col]
        end
        shr_r[:, :, 2, 3, 1] .+= 0.22 .* kron(sig_0, anti_tau)

        R_id = Matrix{Int}(I, 3, 3)
        R_mx = Matrix{Int}(Diagonal([-1, 1, 1]))
        D_id = Matrix{ComplexF64}(I, 4, 4)
        D_mxt = kron(ComplexF64[1 0; 0 -1], ComplexF64[1 0; 0 1])
        mat_rows(m) = [[m[i, j] for j in axes(m, 2)] for i in axes(m, 1)]
        make_f1_op(rf, anti) = Dict(
            "rotation_fractional" => mat_rows(rf),
            "translation_fractional" => [0.0, 0.0, 0.0],
            "rotation_cartesian" => mat_rows(Float64.(rf)),
            "antiunitary" => anti,
        )
        make_rep_op(rf, anti, dmat) = begin
            ents = Any[]
            for c in axes(dmat, 2), r in axes(dmat, 1)
                v = dmat[r, c]
                abs(v) > 1.0e-14 && push!(ents, [r, c, real(v), imag(v)])
            end
            Dict(
                "rotation_fractional" => mat_rows(rf),
                "translation_fractional" => [0.0, 0.0, 0.0],
                "antiunitary" => anti,
                "wannier_shifts" => mat_rows(zeros(Int, 3, 4)),
                "entries" => ents,
            )
        end
        write_f1_sym(path, bundle_path) = begin
            bsha = open(bundle_path, "r") do io
                bytes2hex(SHA.sha256(io))
            end
            payload = Dict{String, Any}(
                "schema" => "wanniernlqg.response-symmetry/1.0",
                "provenance" => Dict(
                    "model" => Dict("sha256" => bsha),
                    "structure" => Dict("sha256" => bsha),
                ),
                "symmetry" => Dict(
                    "point_group_operations" =>
                        [make_f1_op(R_id, false), make_f1_op(R_mx, true)],
                    "checks" => Dict(
                        "identity" => true,
                        "inverse" => true,
                        "closure" => true,
                        "atom_mapping" => Dict("pass" => true),
                    ),
                    "wannier_representation" => Dict(
                        "format" => "sparse_triplets_v1",
                        "num_orbitals" => 4,
                        "operations" => [
                            make_rep_op(R_id, false, D_id),
                            make_rep_op(R_mx, true, D_mxt),
                        ],
                    ),
                ),
                "qualification" => Dict(
                    "integrand_covariance" => Dict(
                        "status" => "PASS",
                        "tolerance" => 1.0e-8,
                        "maximum_relative_residual" => 0.0,
                    ),
                ),
            )
            open(path, "w") do io
                JSON3.pretty(io, payload)
            end
            path
        end

        mktempdir() do tmp
            h5_ok = joinpath(tmp, "f1_shc_ok.h5")
            _write_shc_bundle(h5_ok, tb; spin_r, sh_r, sr_r, shr_r)
            sym_ok = write_f1_sym(joinpath(tmp, "f1_shc_ok_sym.json"), h5_ok)
            shc_task_f1 = TaskSpec(
                id = "f1_shc_ac",
                quantity = "ACSHC",
                physics = ACSpinHallParameters(;
                    photon_energies = [0.0, 1.2],
                    fermi_energy = 0.0,
                    temperature = 300.0,
                    broadening_ev = 0.1,
                    input_semantics = :complete_spin_velocity,
                ),
            )
            res_full = WannierNLQG.run(
                TaskConfig(
                    model = ModelInput(real_space_operator_bundle_file = h5_ok),
                    sampling = BZMesh(; k_mesh = (8, 8), spatial_dimension = 2),
                    tasks = [shc_task_f1],
                    execution = ExecutionOptions(fourier_backend = "direct"),
                    output = OutputOptions(
                        output_root = joinpath(tmp, "f1_full"),
                        progress_enabled = false,
                    ),
                ),
            )
            res_ibz = WannierNLQG.run(
                TaskConfig(
                    model = ModelInput(real_space_operator_bundle_file = h5_ok),
                    sampling = BZMesh(; k_mesh = (8, 8), spatial_dimension = 2),
                    tasks = [shc_task_f1],
                    execution = ExecutionOptions(
                        fourier_backend = "direct",
                        response_symmetry_file = sym_ok,
                        response_symmetry_kmesh_mode = "reduced",
                        response_symmetry_report_enabled = true,
                    ),
                    output = OutputOptions(
                        output_root = joinpath(tmp, "f1_ibz"),
                        progress_enabled = false,
                    ),
                ),
            )
            t_full = read_spin_hall_result(joinpath(tmp, "f1_full", "f1_shc_ac"))
            t_ibz = read_spin_hall_result(joinpath(tmp, "f1_ibz", "f1_shc_ac"))
            @test maximum(abs, t_ibz.values .- t_full.values) < 1.0e-12
            summary_f1 = JSON3.read(
                read(
                    joinpath(tmp, "f1_ibz", "f1_shc_ac", "response_symmetry_summary.json"),
                    String,
                ),
                Dict{String, Any},
            )
            @test summary_f1["whole_domain_coverage_certified"] == true
            rs_ver = summary_f1["real_space_representation_verification"]
            @test rs_ver["status"] == "PASS"
            @test rs_ver["spin_checked"] == true
            @test rs_ver["spin_velocity_checked"] == true
            @test rs_ver["spin_hamiltonian_position_max_relative_residual"] < 1.0e-12

            # Negative 1: break spin operator symmetry while keeping H, r symmetric -> FAIL CLOSED under strict
            spin_bad = copy(spin_r)
            spin_bad[1, 3, 3, 1] += 0.25
            spin_bad[3, 1, 3, 1] += 0.25
            h5_bad_spin = joinpath(tmp, "f1_shc_bad_spin.h5")
            _write_shc_bundle(h5_bad_spin, tb; spin_r = spin_bad)
            sym_bad_spin = write_f1_sym(joinpath(tmp, "f1_shc_bad_spin_sym.json"), h5_bad_spin)
            @test_throws ErrorException WannierNLQG.run(
                TaskConfig(
                    model = ModelInput(real_space_operator_bundle_file = h5_bad_spin),
                    sampling = BZMesh(; k_mesh = (6, 6), spatial_dimension = 2),
                    tasks = [
                        TaskSpec(
                            id = "bad_spin",
                            quantity = "SHC",
                            physics = SpinHallParameters(;
                                fermi_energies = [0.0],
                                temperature = 0.0,
                                input_semantics = :defined_finite_model,
                            ),
                        ),
                    ],
                    execution = ExecutionOptions(
                        fourier_backend = "direct",
                        response_symmetry_file = sym_bad_spin,
                        response_symmetry_kmesh_mode = "reduced",
                    ),
                    output = OutputOptions(
                        output_root = joinpath(tmp, "f1_bad_spin"),
                        progress_enabled = false,
                    ),
                ),
            )

            # Negative 2: keep H, r, S, SH, Sr symmetric, break SHr only -> Path A FAIL CLOSED under strict
            shr_bad = copy(shr_r)
            shr_bad[:, :, 1, 3, 1] .+= 0.30 .* kron(sig_0, anti_tau)
            h5_bad_shr = joinpath(tmp, "f1_shc_bad_shr.h5")
            _write_shc_bundle(h5_bad_shr, tb; spin_r, sh_r, sr_r, shr_r = shr_bad)
            sym_bad_shr = write_f1_sym(joinpath(tmp, "f1_shc_bad_shr_sym.json"), h5_bad_shr)
            @test_throws ErrorException WannierNLQG.run(
                TaskConfig(
                    model = ModelInput(real_space_operator_bundle_file = h5_bad_shr),
                    sampling = BZMesh(; k_mesh = (6, 6), spatial_dimension = 2),
                    tasks = [shc_task_f1],
                    execution = ExecutionOptions(
                        fourier_backend = "direct",
                        response_symmetry_file = sym_bad_shr,
                        response_symmetry_kmesh_mode = "reduced",
                    ),
                    output = OutputOptions(
                        output_root = joinpath(tmp, "f1_bad_shr"),
                        progress_enabled = false,
                    ),
                ),
            )
        end
    end

    @testset "2D KSlice spatial_dimension = 2, component = [1, 2, 3] end-to-end & integral consistency" begin
        model_qsh = _make_bhz_spin_model(; a = 4.0, lz = 10.0, mass = 1.0, rashba = 0.25)
        mktempdir() do tmp
            k_mesh = (6, 6)
            cfg_ks = TaskConfig(
                model = model_qsh,
                sampling = KSlice(;
                    k_mesh,
                    spatial_dimension = 2,
                    origin = (0.0, 0.0),
                    vector_1 = (1.0, 0.0),
                    vector_2 = (0.0, 1.0),
                ),
                tasks = [
                    TaskSpec(
                        id = "shck_dc",
                        quantity = "SHCK",
                        physics = SpinHallParameters(;
                            fermi_energies = [0.0],
                            temperature = 0.0,
                            broadening_ev = 0.0,
                            input_semantics = :defined_finite_model,
                        ),
                        observable = KSliceSelection(; component = TensorComponent(1, 2, 3)),
                    ),
                    TaskSpec(
                        id = "shck_ac",
                        quantity = "ACSHCK",
                        physics = ACSpinHallParameters(;
                            photon_energies = [1.2],
                            fermi_energy = 0.0,
                            temperature = 0.0,
                            broadening_ev = 0.1,
                            input_semantics = :defined_finite_model,
                        ),
                        observable = KSliceSelection(; component = TensorComponent(1, 2, 3)),
                    ),
                ],
                execution = ExecutionOptions(fourier_backend = "direct"),
                output = OutputOptions(
                    output_root = joinpath(tmp, "kslice_2d"),
                    system_name = "qsh2d",
                    progress_enabled = false,
                ),
            )
            WannierNLQG.run(cfg_ks)
            ks_dc = read_spin_hall_result(joinpath(tmp, "kslice_2d", "shck_dc"))
            ks_ac = read_spin_hall_result(joinpath(tmp, "kslice_2d", "shck_ac"))
            @test ks_dc.spatial_dimension == 2
            @test ks_dc.scope == :k_slice
            @test ks_dc.units == "(hbar/2e) S*m^2"
            @test ks_dc.components == [(1, 2, 3)]
            @test size(ks_dc.values) == (36, 1)
            @test ks_ac.spatial_dimension == 2
            @test ks_ac.quantity == :ac_spin_hall_conductivity
            @test ks_ac.components == [(1, 2, 3)]

            # Full-BZ mean of unweighted KSlice divided by in-plane area A_2D (m^2) recovers 2D BZMesh integral
            cfg_int = TaskConfig(
                model = model_qsh,
                sampling = BZMesh(; k_mesh, spatial_dimension = 2),
                tasks = [
                    TaskSpec(
                        id = "shc_dc_ref",
                        quantity = "SHC",
                        physics = SpinHallParameters(;
                            fermi_energies = [0.0],
                            temperature = 0.0,
                            broadening_ev = 0.0,
                            input_semantics = :defined_finite_model,
                        ),
                    ),
                ],
                execution = ExecutionOptions(fourier_backend = "direct"),
                output = OutputOptions(
                    output_root = joinpath(tmp, "bz_ref"),
                    system_name = "qsh2d",
                    progress_enabled = false,
                ),
            )
            WannierNLQG.run(cfg_int)
            bz_dc = read_spin_hall_result(joinpath(tmp, "bz_ref", "shc_dc_ref"))
            idx_xyz = findfirst(==((1, 2, 3)), bz_dc.components)
            area_m2 = 4.0 * 4.0 * 1.0e-20
            mean_kslice_2d = sum(ks_dc.values[:, 1]) / (length(ks_dc.values[:, 1]) * area_m2)
            @test abs(mean_kslice_2d - bz_dc.values[1, idx_xyz]) < 1.0e-13

            # TOML KSlice with spatial_dimension = 2 and component = [1, 2, 3] MUST keep spatial_dimension == 2
            toml_path = joinpath(tmp, "shck_2d.toml")
            write(
                toml_path,
                """
                [model]
                source = "julia"
                identity = "bhz-2d"

                [response.sampling]
                kind = "k_slice"
                spatial_dimension = 2
                k_mesh = [4, 4]
                origin = [0.0, 0.0]
                vector_1 = [1.0, 0.0]
                vector_2 = [0.0, 1.0]

                [response.execution]
                fourier_backend = "direct"

                [response.tasks.shck_2d]
                kind = "SHCK"
                fermi_energies_ev = [0.0]
                temperature_k = 0.0
                input_semantics = "defined_finite_model"

                [response.tasks.shck_2d.observable]
                kind = "kslice"
                component = [1, 2, 3]

                [output]
                output_root = "$(joinpath(tmp, "toml_ks_out"))"
                progress_enabled = false
                """,
            )
            res_toml = read_task_input(toml_path; model = model_qsh)
            @test isempty(res_toml.pending)
            @test res_toml.config.sampling.spatial_dimension == 2
            @test res_toml.effective["response"]["sampling"]["spatial_dimension"] == 2
            run_task_input(res_toml; record_directory = joinpath(tmp, "toml_ks_rec"))
            ks_toml_tbl = read_spin_hall_result(joinpath(tmp, "toml_ks_out", "shck_2d"))
            @test ks_toml_tbl.spatial_dimension == 2
            @test ks_toml_tbl.components == [(1, 2, 3)]

            ac_toml = replace(
                read(toml_path, String),
                "SHCK" => "ACSHCK",
                "fermi_energies_ev = [0.0]" => "photon_energies_ev = [1.2]\nfermi_energy_ev = 0.0\nbroadening_ev = 0.1",
            )
            ac_path = joinpath(tmp, "acshck_2d.toml")
            write(ac_path, ac_toml)
            ac_resolution = read_task_input(ac_path; model = model_qsh)
            @test isempty(ac_resolution.pending)
            @test ac_resolution.config.sampling.spatial_dimension == 2
            @test only(ac_resolution.config.tasks).physics isa ACSpinHallParameters
            @test only(_SHC_RT.compile_task_configs(ac_resolution.config)).spatial_dimension == 2

            # Invalid spatial axes (alpha = 3 or beta = 3 on spatial_dimension = 2) fail fast
            # in BOTH typed API (_SHC_RT.compile_task_configs) and TOML (NO silent promotion to 3D!)
            for bad_comp in ((3, 1, 3), (1, 3, 3))
                typed_err = try
                    _SHC_RT.compile_task_configs(
                        TaskConfig(
                            model = model_qsh,
                            sampling = KSlice(;
                                k_mesh = (4, 4),
                                spatial_dimension = 2,
                                origin = (0.0, 0.0),
                                vector_1 = (1.0, 0.0),
                                vector_2 = (0.0, 1.0),
                            ),
                            tasks = [
                                TaskSpec(
                                    id = "bad_axis",
                                    quantity = "SHCK",
                                    physics = SpinHallParameters(;
                                        fermi_energies = [0.0],
                                        temperature = 0.0,
                                        input_semantics = :defined_finite_model,
                                    ),
                                    observable = KSliceSelection(;
                                        component = TensorComponent(bad_comp...),
                                    ),
                                ),
                            ],
                            execution = ExecutionOptions(fourier_backend = "direct"),
                        ),
                    )
                    nothing
                catch exc
                    exc
                end
                @test typed_err !== nothing && !(typed_err isa UndefVarError)
                @test occursin("exceeds", lowercase(sprint(showerror, typed_err))) ||
                      occursin("invalid", lowercase(sprint(showerror, typed_err))) ||
                      occursin("dimension", lowercase(sprint(showerror, typed_err))) ||
                      occursin("component", lowercase(sprint(showerror, typed_err))) ||
                      occursin("axis", lowercase(sprint(showerror, typed_err)))

                toml_bad = joinpath(tmp, "shck_bad_$(bad_comp[1])_$(bad_comp[2]).toml")
                write(
                    toml_bad,
                    """
                    [model]
                    source = "julia"
                    identity = "bhz-2d"

                    [response.sampling]
                    kind = "k_slice"
                    spatial_dimension = 2
                    k_mesh = [4, 4]
                    origin = [0.0, 0.0]
                    vector_1 = [1.0, 0.0]
                    vector_2 = [0.0, 1.0]

                    [response.execution]
                    fourier_backend = "direct"

                    [response.tasks.shck_bad]
                    kind = "SHCK"
                    fermi_energies_ev = [0.0]
                    temperature_k = 0.0
                    input_semantics = "defined_finite_model"

                    [response.tasks.shck_bad.observable]
                    kind = "kslice"
                    component = [$(bad_comp[1]), $(bad_comp[2]), $(bad_comp[3])]
                    """,
                )
                toml_err = try
                    read_task_input(toml_bad; model = model_qsh)
                    nothing
                catch exc
                    exc
                end
                @test toml_err !== nothing && !(toml_err isa UndefVarError)
            end
        end
    end

    @testset "Complete sHu/sIu vs defined_finite_model guard, Packed HDF5, TOML effective_config 0.0 replay, and CLI templates" begin
        model_bhz =
            _make_bhz_spin_model(; a = 4.0, lz = 10.0, mass = 1.0, rashba = 0.3, zeeman_z = 0.2)
        tb = model_bhz.model
        spin_r = zeros(ComplexF64, 4, 4, 3, tb.num_r_vectors)
        spin_r[:, :, :, 1] .= model_bhz.operators.spin
        # Build matching point-orbital SH, Sr, SHr (for closed finite model)
        sh_r = zeros(ComplexF64, 4, 4, 3, tb.num_r_vectors)
        sr_r = zeros(ComplexF64, 4, 4, 3, 3, tb.num_r_vectors)
        shr_r = zeros(ComplexF64, 4, 4, 3, 3, tb.num_r_vectors)
        for r in 1:tb.num_r_vectors, s in 1:3
            sh_r[:, :, s, r] .= model_bhz.operators.spin[:, :, s] * tb.hamiltonian_r[:, :, r]
        end
        # Also create an anti-Hermitian external-band-perturbed SHr (since -i*SHr is Hermitianized)
        # to prove complete_spin_velocity consumes SH/Sr/SHr!
        shr_ext = copy(shr_r)
        shr_ext[1, 2, 1, 3, 1] += 0.35 + 0.15im
        shr_ext[2, 1, 1, 3, 1] += -0.35 + 0.15im

        mktempdir() do tmp
            h5_hr = joinpath(tmp, "hr_only.h5")
            h5_spin = joinpath(tmp, "spin_only.h5")
            h5_sv_closed = joinpath(tmp, "sv_closed.h5")
            h5_sv_ext = joinpath(tmp, "sv_ext.h5")

            _write_shc_bundle(h5_hr, tb)
            _write_shc_bundle(h5_spin, tb; spin_r)
            _write_shc_bundle(h5_sv_closed, tb; spin_r, sh_r, sr_r, shr_r)
            _write_shc_bundle(h5_sv_ext, tb; spin_r, sh_r, sr_r, shr_r = shr_ext)

            # 1. Default complete_spin_velocity FAILS FAST on spin-only bundle (no silent downgrade!)
            @test_throws Exception WannierNLQG.run(
                TaskConfig(
                    model = ModelInput(real_space_operator_bundle_file = h5_spin),
                    sampling = BZMesh(; k_mesh = (4, 4), spatial_dimension = 2),
                    tasks = [
                        TaskSpec(
                            id = "fail_sv",
                            quantity = "SHC",
                            physics = SpinHallParameters(;
                                fermi_energies = [0.0],
                                temperature = 0.0,
                            ),
                        ),
                    ],
                    execution = ExecutionOptions(fourier_backend = "direct"),
                    output = OutputOptions(
                        output_root = joinpath(tmp, "fail_sv_out"),
                        progress_enabled = false,
                    ),
                ),
            )

            # 2. H/r-only bundle FAILS FAST even under defined_finite_model
            @test_throws Exception WannierNLQG.run(
                TaskConfig(
                    model = ModelInput(real_space_operator_bundle_file = h5_hr),
                    sampling = BZMesh(; k_mesh = (4, 4), spatial_dimension = 2),
                    tasks = [
                        TaskSpec(
                            id = "fail_hr",
                            quantity = "SHC",
                            physics = SpinHallParameters(;
                                fermi_energies = [0.0],
                                temperature = 0.0,
                                input_semantics = :defined_finite_model,
                            ),
                        ),
                    ],
                    execution = ExecutionOptions(fourier_backend = "direct"),
                    output = OutputOptions(
                        output_root = joinpath(tmp, "fail_hr_out"),
                        progress_enabled = false,
                    ),
                ),
            )

            # 3. defined_finite_model on spin_only matches complete_spin_velocity on closed point-orbital bundle
            #    AND differs cleanly when nontrivial SHr external-band correction is present.
            for (label, bpath, sem) in (
                ("fin", h5_spin, :defined_finite_model),
                ("sv_closed", h5_sv_closed, :complete_spin_velocity),
                ("sv_ext", h5_sv_ext, :complete_spin_velocity),
            )
                WannierNLQG.run(
                    TaskConfig(
                        model = ModelInput(real_space_operator_bundle_file = bpath),
                        sampling = BZMesh(; k_mesh = (6, 6), spatial_dimension = 2),
                        tasks = [
                            TaskSpec(
                                id = label,
                                quantity = "ACSHC",
                                physics = ACSpinHallParameters(;
                                    photon_energies = [0.5, 1.5],
                                    fermi_energy = 0.0,
                                    temperature = 0.0,
                                    broadening_ev = 0.1,
                                    input_semantics = sem,
                                ),
                            ),
                        ],
                        execution = ExecutionOptions(fourier_backend = "direct"),
                        output = OutputOptions(
                            output_root = joinpath(tmp, "cmp_" * label),
                            progress_enabled = false,
                        ),
                    ),
                )
            end
            t_fin = read_spin_hall_result(joinpath(tmp, "cmp_fin", "fin"))
            t_svc = read_spin_hall_result(joinpath(tmp, "cmp_sv_closed", "sv_closed"))
            t_sve = read_spin_hall_result(joinpath(tmp, "cmp_sv_ext", "sv_ext"))
            @test maximum(abs, t_fin.values .- t_svc.values) < 1.0e-13
            @test maximum(abs, t_sve.values .- t_svc.values) > 1.0e-7

            # 4. TOML DC & AC effective_config.toml cross-directory lossless 0.0 replay
            toml_dir = joinpath(tmp, "toml_src")
            replay_dir = joinpath(tmp, "toml_replay")
            mkpath(toml_dir)
            mkpath(replay_dir)
            toml_file = joinpath(toml_dir, "shc_dc_ac.toml")
            write(
                toml_file,
                """
                [model]
                source = "wannier"
                real_space_operator_bundle_file = "../sv_closed.h5"

                [response.sampling]
                kind = "bz_mesh"
                k_mesh = [4, 4]
                spatial_dimension = 2

                [response.execution]
                fourier_backend = "direct"

                [response.tasks.shc_dc]
                kind = "SHC"
                fermi_energies_ev = [-0.2, 0.0, 0.2]
                temperature_k = 0.0
                input_semantics = "complete_spin_velocity"

                [response.tasks.shc_ac]
                kind = "ac_spin_hall_conductivity"
                photon_energies_ev = [0.0, 1.0]
                fermi_energy_ev = 0.0
                temperature_k = 0.0
                broadening_ev = 0.1
                input_semantics = "complete_spin_velocity"

                [output]
                output_root = "../toml_run_1"
                progress_enabled = false
                """,
            )
            res1 = read_task_input(toml_file)
            @test isempty(res1.pending)
            run_task_input(res1; record_directory = joinpath(tmp, "rec1"))
            eff_path = joinpath(tmp, "rec1", "effective_config.toml")
            @test isfile(eff_path)
            # Replay effective_config.toml from a separate directory into a fresh output root
            eff_text = replace(read(eff_path, String), "toml_run_1" => "toml_run_2")
            eff_copy = joinpath(replay_dir, "effective_copy.toml")
            write(eff_copy, eff_text)
            res2 = read_task_input(eff_copy)
            @test isempty(res2.pending)
            run_task_input(res2; record_directory = joinpath(tmp, "rec2"))
            for tid in ("shc_dc", "shc_ac")
                r1 = read_spin_hall_result(joinpath(tmp, "toml_run_1", tid))
                r2 = read_spin_hall_result(joinpath(tmp, "toml_run_2", tid))
                @test maximum(abs, r1.values .- r2.values) == 0.0
                @test reinterpret(UInt8, vec(r1.values)) == reinterpret(UInt8, vec(r2.values))
            end

            # 5. list_tasks & init_template integration
            tasks_all = list_tasks()
            shc_row = only(filter(r -> r.quantity == "spin_hall_conductivity", tasks_all))
            @test shc_row.short_labels == ["SHC", "SHCK"]
            ac_row = only(filter(r -> r.quantity == "ac_spin_hall_conductivity", tasks_all))
            @test ac_row.short_labels == ["ACSHC", "ACSHCK"]
            @test shc_row.samplings == ["bz_mesh", "k_slice"]
            @test shc_row.methods == ["conventional"]
            @test shc_row.symmetry_supported == true
            @test shc_row.nonorthogonal_supported == false
            @test shc_row.requires_spin == true
            @test shc_row.tensor_rank == 3
            @test length(shc_row.required_operators) == 6
            @test isempty(
                filter(
                    r -> r.quantity == "spin_hall_conductivity",
                    list_tasks(; sampling = "k_region"),
                ),
            )
            @test isempty(
                filter(
                    r -> r.quantity == "spin_hall_conductivity",
                    list_tasks(; source = "abacus"),
                ),
            )

            @test ac_row.required_operators == shc_row.required_operators
            @test ac_row.symmetry_supported && ac_row.requires_spin
            for label in ("SHC", "ACSHC", "SHCK", "ACSHCK", "SHC,ACSHC")
                path = joinpath(tmp, "template_$label.toml")
                slice = endswith(label, "K")
                init_template(
                    path;
                    tasks = label,
                    sampling = slice ? "k_slice" : "bz_mesh",
                    from_model = h5_sv_closed,
                )
                template = read(path, String)
                @test occursin("fermi_energies_ev =", template) == startswith(label, "SHC")
                @test occursin("photon_energies_ev =", template) == occursin("ACSHC", label)
                @test occursin("fermi_energy_ev =", template) == occursin("ACSHC", label)
                @test !isempty(read_task_input(path).pending)
            end
            tpl_sv = joinpath(tmp, "tpl_sv.toml")
            init_template(tpl_sv; tasks = "SHC", from_model = h5_sv_closed)
            tpl_sv_res = read_task_input(tpl_sv)
            @test !isempty(tpl_sv_res.pending)
            @test occursin("complete_spin_velocity", read(tpl_sv, String))

            tpl_spin = joinpath(tmp, "tpl_spin.toml")
            init_template(tpl_spin; tasks = "SHC", from_model = h5_spin)
            @test occursin("defined_finite_model", read(tpl_spin, String))

            @test_throws ArgumentError init_template(
                joinpath(tmp, "bad_kreg.toml");
                tasks = "SHC",
                sampling = "k_region",
            )
            @test_throws ArgumentError init_template(
                joinpath(tmp, "bad_nonorth.toml");
                tasks = "SHC",
                source = "abacus",
            )
        end
    end

    @testset "Parameter and negative validation guards" begin
        # Unsupported axes are absent from the respective constructors.
        @test_throws MethodError SpinHallParameters(;
            fermi_energies = [0.0],
            photon_energies = [1.0],
            fermi_energy = 0.0,
            temperature = 0.0,
            broadening_ev = 0.1,
        )
        @test fieldnames(SpinHallParameters) ==
              (:fermi_energies, :temperature, :broadening_ev, :input_semantics)
        @test fieldnames(ACSpinHallParameters) ==
              (:photon_energies, :fermi_energy, :temperature, :broadening_ev, :input_semantics)
        ac = (;
            photon_energies = [0.1],
            fermi_energy = 0.3,
            temperature = 100.0,
            broadening_ev = 0.1,
        )
        for invalid in (
            (; photon_energies = [false]),
            (; photon_energies = [-0.1]),
            (; photon_energies = Float64[]),
            (; photon_energies = [Inf]),
            (; temperature = true),
            (; temperature = -1.0),
            (; fermi_energy = false),
            (; fermi_energy = NaN),
            (; broadening_ev = true),
            (; broadening_ev = Inf),
            (; input_semantics = :unknown),
        )
            @test_throws ArgumentError ACSpinHallParameters(; merge(ac, invalid)...)
        end
        # AC requires strictly positive broadening_ev
        @test_throws ArgumentError ACSpinHallParameters(;
            photon_energies = [1.0],
            fermi_energy = 0.0,
            temperature = 0.0,
            broadening_ev = 0.0,
        )
        @test_throws UndefKeywordError ACSpinHallParameters(;
            photon_energies = [1.0],
            fermi_energy = 0.0,
            temperature = 0.0,
        )
        # DC rejects negative broadening_ev
        @test_throws ArgumentError SpinHallParameters(;
            fermi_energies = [0.0],
            temperature = 0.0,
            broadening_ev = -0.01,
        )
        # Invalid input_semantics
        @test_throws ArgumentError SpinHallParameters(;
            fermi_energies = [0.0],
            temperature = 0.0,
            input_semantics = :projected_energy_overlap,
        )
        # TOML rejects mixing DC and AC keys, and cross-family input_semantics
        @test_throws ArgumentError resolve_task_input(
            Dict{String, Any}(
                "model" => Dict("source" => "wannier", "model_file" => "dummy_tb.dat"),
                "response" => Dict(
                    "sampling" =>
                        Dict("kind" => "bz_mesh", "k_mesh" => [2, 2], "spatial_dimension" => 2),
                    "execution" => Dict("fourier_backend" => "direct"),
                    "tasks" => Dict(
                        "bad" => Dict(
                            "kind" => "SHC",
                            "fermi_energies_ev" => [0.0],
                            "photon_energies_ev" => [1.0],
                            "temperature_k" => 0.0,
                            "broadening_ev" => 0.1,
                        ),
                    ),
                ),
            );
            check_paths = false,
        )
        @test_throws ArgumentError resolve_task_input(
            Dict{String, Any}(
                "model" => Dict("source" => "wannier", "model_file" => "dummy_tb.dat"),
                "response" => Dict(
                    "sampling" => Dict(
                        "kind" => "bz_mesh",
                        "k_mesh" => [2, 2, 2],
                        "spatial_dimension" => 3,
                    ),
                    "execution" => Dict("fourier_backend" => "direct"),
                    "tasks" => Dict(
                        "bad_oam" => Dict(
                            "kind" => "OM",
                            "fermi_energies_ev" => [0.0],
                            "temperature_k" => 0.0,
                            "input_semantics" => "complete_spin_velocity",
                        ),
                    ),
                ),
            );
            check_paths = false,
        )
    end

    @testset "Spin Hall input, bounds, serialization, and symmetry regression guards" begin
        model_qsh = _make_bhz_spin_model(; a = 4.0, lz = 10.0, mass = 1.0, rashba = 0.25)

        # 1. P1-01 + P2-05: Legacy seed inputs MUST be rejected for complete_spin_velocity
        #    and legacy defined_finite_model MUST require spin_enabled + spin_file + checkpoint_file
        mktempdir() do tmp
            seed_prefix = joinpath(tmp, "sample")
            tb_file = seed_prefix * "_tb.dat"
            # Write minimal syntactically valid text TB header
            write(
                tb_file,
                """
                # minimal test tb
                4.0 0.0 0.0
                0.0 4.0 0.0
                0.0 0.0 10.0
                2
                1
                1

                0 0 0
                1 1 0.0 0.0
                1 2 0.0 0.0
                2 1 0.0 0.0
                2 2 0.0 0.0

                0 0 0
                1 1 0.0 0.0 0.0 0.0 0.0 0.0
                1 2 0.0 0.0 0.0 0.0 0.0 0.0
                2 1 0.0 0.0 0.0 0.0 0.0 0.0
                2 2 0.0 0.0 0.0 0.0 0.0 0.0
                """,
            )
            for ext in (".spn", ".chk", ".eig", ".mmn")
                write(seed_prefix * ext, "placeholder")
            end
            # Runtime Paths guard rejects legacy seed for complete_spin_velocity
            err_seed = try
                WannierNLQG.run(
                    TaskConfig(
                        model = ModelInput(; seedname = seed_prefix),
                        sampling = BZMesh(; k_mesh = (2, 2), spatial_dimension = 2),
                        tasks = [
                            TaskSpec(
                                id = "shc_seed",
                                quantity = "SHC",
                                physics = SpinHallParameters(;
                                    fermi_energies = [0.0],
                                    temperature = 0.0,
                                    input_semantics = :complete_spin_velocity,
                                ),
                            ),
                        ],
                        execution = ExecutionOptions(fourier_backend = "direct"),
                        output = OutputOptions(
                            output_root = joinpath(tmp, "out_seed"),
                            progress_enabled = false,
                        ),
                    ),
                )
                nothing
            catch exc
                exc
            end
            @test err_seed !== nothing
            @test occursin("SPIN_HALL_COMPLETE_OPERATORS_REQUIRED", sprint(showerror, err_seed))

            # TOML check rejects legacy text TB under complete_spin_velocity (never CONFIG_VALIDATED)
            toml_legacy_comp = joinpath(tmp, "legacy_complete.toml")
            write(
                toml_legacy_comp,
                """
                [model]
                source = "wannier"
                model_file = "$(tb_file)"

                [response.sampling]
                kind = "bz_mesh"
                k_mesh = [2, 2]
                spatial_dimension = 2

                [response.execution]
                fourier_backend = "direct"

                [response.tasks.shc]
                kind = "SHC"
                fermi_energies_ev = [0.0]
                temperature_k = 0.0
                input_semantics = "complete_spin_velocity"
                """,
            )
            err_toml_comp = try
                read_task_input(toml_legacy_comp)
                nothing
            catch exc
                exc
            end
            @test err_toml_comp isa ArgumentError
            @test occursin(
                "SPIN_HALL_COMPLETE_OPERATORS_REQUIRED",
                sprint(showerror, err_toml_comp),
            )

            # TOML check rejects legacy text TB defined_finite_model without spin_file/checkpoint_file
            toml_legacy_fin = joinpath(tmp, "legacy_finite_nospin.toml")
            write(
                toml_legacy_fin,
                """
                [model]
                source = "wannier"
                model_file = "$(tb_file)"

                [response.sampling]
                kind = "bz_mesh"
                k_mesh = [2, 2]
                spatial_dimension = 2

                [response.execution]
                fourier_backend = "direct"

                [response.tasks.shc]
                kind = "SHC"
                fermi_energies_ev = [0.0]
                temperature_k = 0.0
                input_semantics = "defined_finite_model"
                """,
            )
            err_toml_fin = try
                read_task_input(toml_legacy_fin)
                nothing
            catch exc
                exc
            end
            @test err_toml_fin !== nothing
            @test occursin("spin_file and checkpoint_file", sprint(showerror, err_toml_fin)) ||
                  occursin(
                "SPIN_HALL_FINITE_MODEL_SPIN_INPUT_REQUIRED",
                sprint(showerror, err_toml_fin),
            )

            # Template generated from *_tb.dat switches SHC to defined_finite_model + spin_enabled = true
            tpl_tb = joinpath(tmp, "tpl_tb.toml")
            init_template(tpl_tb; tasks = "SHC", from_model = tb_file)
            tpl_tb_txt = read(tpl_tb, String)
            @test occursin("defined_finite_model", tpl_tb_txt)
            @test occursin("spin_enabled = true", tpl_tb_txt)
            @test read_task_input(tpl_tb).metadata["status"] == "PENDING_REQUIRED_INPUT"
        end

        # 2. P1-03 + P2-02: Sampling dimension vs normalization dimension & direct low-D native model
        for (mesh_bad, sdim_bad) in (((8, 8), 1), ((8,), 2), ((8, 8, 1), 2), ((8,), 3))
            err_dim = try
                _SHC_RT.compile_task_configs(
                    TaskConfig(
                        model = model_qsh,
                        sampling = BZMesh(; k_mesh = mesh_bad, spatial_dimension = sdim_bad),
                        tasks = [
                            TaskSpec(
                                id = "dim_bad",
                                quantity = "SHC",
                                physics = SpinHallParameters(;
                                    fermi_energies = [0.0],
                                    temperature = 0.0,
                                    input_semantics = :defined_finite_model,
                                ),
                            ),
                        ],
                        execution = ExecutionOptions(fourier_backend = "direct"),
                    ),
                )
                nothing
            catch exc
                exc
            end
            @test err_dim !== nothing
        end
        # Reject 1D KSlice for SHC
        err_ks1 = try
            _SHC_RT.compile_task_configs(
                TaskConfig(
                    model = model_qsh,
                    sampling = KSlice(;
                        k_mesh = (4, 4),
                        spatial_dimension = 1,
                        origin = (0.0, 0.0),
                        vector_1 = (1.0, 0.0),
                        vector_2 = (0.0, 1.0),
                    ),
                    tasks = [
                        TaskSpec(
                            id = "ks1_bad",
                            quantity = "SHCK",
                            physics = SpinHallParameters(;
                                fermi_energies = [0.0],
                                temperature = 0.0,
                                input_semantics = :defined_finite_model,
                            ),
                            observable = KSliceSelection(; component = TensorComponent(1, 1, 3)),
                        ),
                    ],
                    execution = ExecutionOptions(fourier_backend = "direct"),
                ),
            )
            nothing
        catch exc
            exc
        end
        @test err_ks1 isa ArgumentError &&
              occursin("SPIN_HALL_KSLICE_DIMENSION_INVALID", sprint(showerror, err_ks1))

        # Direct 2D native model (2x2 lattice) rejects spatial_dimension = 1 and records A_2D metadata at spatial_dimension = 2
        model_2d_direct = RealSpaceTBInput(;
            lattice = Matrix{Float64}(Diagonal([4.0, 4.0])),
            r_vectors = model_qsh.model.r_vectors[1:2, :],
            hamiltonian_r = model_qsh.model.hamiltonian_r,
            orbital_positions = zeros(Float64, 2, 4),
            operators = (; spin = model_qsh.operators.spin),
        )
        err_nat2d = try
            _SHC_RT.compile_task_configs(
                TaskConfig(
                    model = model_2d_direct,
                    sampling = BZMesh(; k_mesh = (4, 4), spatial_dimension = 1),
                    tasks = [
                        TaskSpec(
                            id = "nat2d_bad",
                            quantity = "SHC",
                            physics = SpinHallParameters(;
                                fermi_energies = [0.0],
                                temperature = 0.0,
                                input_semantics = :defined_finite_model,
                            ),
                        ),
                    ],
                    execution = ExecutionOptions(fourier_backend = "direct"),
                ),
            )
            nothing
        catch exc
            exc
        end
        @test err_nat2d isa ArgumentError
        mktempdir() do tmp
            WannierNLQG.run(
                TaskConfig(
                    model = model_2d_direct,
                    sampling = BZMesh(; k_mesh = (6, 6), spatial_dimension = 2),
                    tasks = [
                        TaskSpec(
                            id = "nat2d_ok",
                            quantity = "SHC",
                            physics = SpinHallParameters(;
                                fermi_energies = [0.0],
                                temperature = 0.0,
                                input_semantics = :complete_spin_velocity,
                            ),
                        ),
                    ],
                    execution = ExecutionOptions(fourier_backend = "direct"),
                    output = OutputOptions(
                        output_root = joinpath(tmp, "nat2d"),
                        progress_enabled = false,
                    ),
                ),
            )
            meta_txt = read(joinpath(tmp, "nat2d", "nat2d_ok", "spin_hall_metadata.txt"), String)
            @test !occursin("NOT_APPLICABLE_DEFINED_FINITE_MODEL", meta_txt)
            @test occursin("NATIVE_POINT_ORBITAL_DERIVED_SPIN_VELOCITY", meta_txt)
            @test occursin("input_source_kind = \"native_point_orbital_derived\"", meta_txt)
            run_meta_txt = read(joinpath(tmp, "nat2d", "nat2d_ok", "metadata.txt"), String)
            @test occursin("in-plane area A_2D", run_meta_txt)

            # P2-R2-02: low-D SHCK reports unweighted integrand (not 3D reference volume),
            # and mixed low-D SHC + LOR reports per-task normalization in both TaskInput and Paths metadata
            WannierNLQG.run(
                TaskConfig(
                    model = model_2d_direct,
                    sampling = KSlice(;
                        k_mesh = (3, 3),
                        spatial_dimension = 2,
                        origin = (0.0, 0.0),
                        vector_1 = (1.0, 0.0),
                        vector_2 = (0.0, 1.0),
                    ),
                    tasks = [
                        TaskSpec(
                            id = "nat2d_shck",
                            quantity = "SHCK",
                            physics = SpinHallParameters(;
                                fermi_energies = [0.0],
                                temperature = 0.0,
                                input_semantics = :defined_finite_model,
                            ),
                            observable = KSliceSelection(; component = TensorComponent(1, 2, 3)),
                        ),
                    ],
                    execution = ExecutionOptions(fourier_backend = "direct"),
                    output = OutputOptions(
                        output_root = joinpath(tmp, "nat2d_ks"),
                        progress_enabled = false,
                    ),
                ),
            )
            ks_meta_txt = read(joinpath(tmp, "nat2d_ks", "nat2d_shck", "metadata.txt"), String)
            @test occursin("unweighted k-point integrand in (hbar/2e) S*m^2", ks_meta_txt)
            @test !occursin("three-dimensional reference-cell volume", ks_meta_txt)

            mixed_res = resolve_task_input(
                Dict{String, Any}(
                    "model" => Dict{String, Any}("source" => "julia", "identity" => "m2d"),
                    "response" => Dict{String, Any}(
                        "sampling" => Dict{String, Any}(
                            "kind" => "bz_mesh",
                            "k_mesh" => [4, 4],
                            "spatial_dimension" => 2,
                        ),
                        "execution" => Dict{String, Any}("fourier_backend" => "direct"),
                        "tasks" => Dict{String, Any}(
                            "shc_t" => Dict{String, Any}(
                                "kind" => "SHC",
                                "fermi_energies_ev" => [0.0],
                                "temperature_k" => 0.0,
                                "input_semantics" => "defined_finite_model",
                            ),
                            "ahc_t" => Dict{String, Any}(
                                "kind" => "AHC",
                                "fermi_energies_ev" => [0.0],
                                "temperature_k" => 0.0,
                            ),
                        ),
                    ),
                    "output" => Dict{String, Any}("output_root" => joinpath(tmp, "mix_out")),
                );
                model = model_2d_direct,
                check_paths = false,
            )
            npg_mix = mixed_res.metadata["native_physical_geometry"]
            @test occursin("per-task normalization", npg_mix["coefficient_normalization"])
            @test occursin(
                "in-plane area A_2D",
                npg_mix["per_task_coefficient_normalization"]["shc_t"],
            )
            @test occursin(
                "completed three-dimensional reference cell",
                npg_mix["per_task_coefficient_normalization"]["ahc_t"],
            )

            # P2-R2-03: Packed HDF5 bundle + legacy seed/spin fields rejected by check/read_task_input
            h5_mix = joinpath(tmp, "packed_only.h5")
            s_mix = zeros(ComplexF64, 4, 4, 3, model_qsh.model.num_r_vectors)
            s_mix[:, :, :, 1] .= model_qsh.operators.spin
            sh_mix = zeros(ComplexF64, 4, 4, 3, model_qsh.model.num_r_vectors)
            sr_mix = zeros(ComplexF64, 4, 4, 3, 3, model_qsh.model.num_r_vectors)
            shr_mix = zeros(ComplexF64, 4, 4, 3, 3, model_qsh.model.num_r_vectors)
            for r in 1:model_qsh.model.num_r_vectors, s in 1:3
                sh_mix[:, :, s, r] .=
                    model_qsh.operators.spin[:, :, s] * model_qsh.model.hamiltonian_r[:, :, r]
            end
            _write_shc_bundle(
                h5_mix,
                model_qsh.model;
                spin_r = s_mix,
                sh_r = sh_mix,
                sr_r = sr_mix,
                shr_r = shr_mix,
            )
            for bad_field in (
                "seedname = \"leftover\"",
                "spin_enabled = true",
                "spin_file = \"leftover.spn\"",
                "checkpoint_file = \"leftover.chk\"",
                "spin_file_formatted = true",
            )
                toml_bad_mix = joinpath(tmp, "packed_conflict_$(hash(bad_field)).toml")
                write(
                    toml_bad_mix,
                    """
                    [model]
                    source = "wannier"
                    real_space_operator_bundle_file = "$(h5_mix)"
                    $(bad_field)

                    [response.sampling]
                    kind = "bz_mesh"
                    k_mesh = [2, 2]
                    spatial_dimension = 2

                    [response.execution]
                    fourier_backend = "direct"

                    [response.tasks.shc]
                    kind = "SHC"
                    fermi_energies_ev = [0.0]
                    temperature_k = 0.0
                    input_semantics = "complete_spin_velocity"
                    """,
                )
                @test_throws ArgumentError read_task_input(toml_bad_mix)
            end
        end

        # 3. P1-04: Direct memory -> disk -> readback 0.0 & negative corruption/truncation/unit/layout tests
        mktempdir() do tmp
            comps_2d = _SHC_RESP.response_component_tuples(:spin_hall_conductivity, 2)
            coords_dc = reshape([-0.3, 0.0, 0.45], :, 1)
            vals_dc = ComplexF64[
                (1.234567890123456e-5 * r - 3.141592653589793e-6 * c) +
                im * (2.718281828459045e-7 * r + 1.414213562373095e-8 * c) for
                r in 1:3, c in 1:length(comps_2d)
            ]
            hdrs_dc = Pair{String, String}[
                "quantity" => "spin_hall_conductivity",
                "scope" => "bz_integral",
                "spatial_dimension" => "2",
                "fermi_energies_count" => "3",
            ]
            p_dc = joinpath(tmp, "direct_dc.dat")
            _SHC_IO.write_spin_hall_result_table(
                p_dc,
                coords_dc,
                ["mu_eV"],
                vals_dc,
                comps_2d;
                units = "(hbar/2e) S",
                headers = hdrs_dc,
                digits = 17,
            )
            rb_dc = read_spin_hall_result(p_dc)
            @test maximum(abs, rb_dc.values .- vals_dc) == 0.0
            @test reinterpret(UInt8, vec(rb_dc.values)) == reinterpret(UInt8, vec(vals_dc))
            @test maximum(abs, rb_dc.coordinates .- coords_dc) == 0.0

            # Direct KSlice memory -> disk -> readback 0.0
            coords_ks = Float64[0.0 0.0 0.0; 0.5 0.0 0.0; 0.0 0.5 0.0; 0.5 0.5 0.0]
            vals_ks = reshape(
                ComplexF64[
                    1.1e-24 + 2.2e-25im,
                    -3.3e-24 + 4.4e-25im,
                    5.5e-24 - 6.6e-25im,
                    -7.7e-24 - 8.8e-25im,
                ],
                4,
                1,
            )
            hdrs_ks = Pair{String, String}[
                "quantity" => "ac_spin_hall_conductivity",
                "scope" => "k_slice",
                "spatial_dimension" => "2",
                "energy_eV" => "1.25",
                "kpoints_count" => "4",
                "component_indices" => "1,2,3",
            ]
            p_ks = joinpath(tmp, "direct_ks.dat")
            _SHC_IO.write_spin_hall_result_table(
                p_ks,
                coords_ks,
                ["kx", "ky", "kz"],
                vals_ks,
                [(1, 2, 3)];
                units = "(hbar/2e) S*m^2",
                headers = hdrs_ks,
                digits = 17,
            )
            rb_ks = read_spin_hall_result(p_ks)
            @test maximum(abs, rb_ks.values .- vals_ks) == 0.0
            @test reinterpret(UInt8, vec(rb_ks.values)) == reinterpret(UInt8, vec(vals_ks))

            @test rb_dc.quantity == :spin_hall_conductivity
            @test rb_ks.quantity == :ac_spin_hall_conductivity
            @test rb_ks.axis == [1.25]
            @test !haskey(rb_ks.headers, "regime")
            directory = mktempdir(tmp)
            canonical_dc = joinpath(directory, "spin_hall_conductivity.dat")
            cp(p_dc, canonical_dc)
            @test read_spin_hall_result(directory).values == vals_dc
            canonical_ac = joinpath(directory, "ac_spin_hall_conductivity_kslice.dat")
            cp(p_ks, canonical_ac)
            @test_throws ArgumentError read_spin_hall_result(directory)
            @test read_spin_hall_result(canonical_ac).values == vals_ks
            for (source, name) in (
                (p_dc, "ac_spin_hall_conductivity.dat"),
                (p_dc, "spin_hall_conductivity_kslice.dat"),
                (p_ks, "ac_spin_hall_conductivity.dat"),
                (p_ks, "spin_hall_conductivity_kslice.dat"),
            )
                mismatch = joinpath(mktempdir(tmp), name)
                cp(source, mismatch)
                @test_throws ArgumentError read_spin_hall_result(mismatch)
            end
            for (source, before, after) in (
                (p_dc, "mu_eV", "energy_eV"),
                (p_dc, "fermi_energies_count", "photon_energies_count"),
                (p_ks, "energy_eV=1.25", "energy_eV=-1"),
                (p_ks, "energy_eV", "mu_eV"),
                (p_ks, "kpoints_count", "photon_energies_count"),
            )
                malformed = joinpath(tmp, "malformed.dat")
                write(malformed, replace(read(source, String), before => after))
                @test_throws ArgumentError read_spin_hall_result(malformed)
            end

            # Truncation negative: drop last data row on DC integral and on KSlice
            dc_lines = readlines(p_dc)
            p_dc_trunc = joinpath(tmp, "trunc_dc.dat")
            write(p_dc_trunc, join(dc_lines[1:(end - 1)], "\n") * "\n")
            @test_throws ArgumentError read_spin_hall_result(p_dc_trunc)

            ks_lines = readlines(p_ks)
            p_ks_trunc = joinpath(tmp, "trunc_ks.dat")
            write(p_ks_trunc, join(ks_lines[1:(end - 1)], "\n") * "\n")
            @test_throws ArgumentError read_spin_hall_result(p_ks_trunc)

            # Wrong units (2D carrying 3D unit) rejected on both write and read
            @test_throws ArgumentError _SHC_IO.write_spin_hall_result_table(
                joinpath(tmp, "bad_unit_w.dat"),
                coords_dc,
                ["mu_eV"],
                vals_dc,
                comps_2d;
                units = "(hbar/2e) S/m",
                headers = hdrs_dc,
            )
            p_bad_unit = joinpath(tmp, "bad_unit_r.dat")
            write(
                p_bad_unit,
                replace(read(p_dc, String), "# units=(hbar/2e) S" => "# units=(hbar/2e) S/m"),
            )
            @test_throws ArgumentError read_spin_hall_result(p_bad_unit)

            # KSlice component_indices mismatch rejected on both write and read
            p_bad_comp = joinpath(tmp, "bad_comp_r.dat")
            write(
                p_bad_comp,
                replace(
                    read(p_ks, String),
                    "# component_indices=1,2,3" => "# component_indices=2,1,3",
                ),
            )
            @test_throws ArgumentError read_spin_hall_result(p_bad_comp)

            # Duplicate header rejected
            p_dup_hdr = joinpath(tmp, "dup_hdr.dat")
            write(
                p_dup_hdr,
                replace(
                    read(p_dc, String),
                    "# quantity=spin_hall_conductivity" => "# quantity=spin_hall_conductivity\n# quantity=spin_hall_conductivity",
                ),
            )
            @test_throws ArgumentError read_spin_hall_result(p_dup_hdr)

            # Incomplete integral component set & duplicate component & multi-component KSlice & empty headers rejected
            @test_throws ArgumentError _SHC_IO.write_spin_hall_result_table(
                joinpath(tmp, "inc_comp.dat"),
                coords_dc,
                ["mu_eV"],
                vals_dc[:, 1:11],
                comps_2d[1:11];
                units = "(hbar/2e) S",
                headers = hdrs_dc,
            )
            @test_throws ArgumentError _SHC_IO.write_spin_hall_result_table(
                joinpath(tmp, "multi_ks.dat"),
                coords_ks,
                ["kx", "ky", "kz"],
                hcat(vals_ks, vals_ks),
                [(1, 2, 3), (2, 1, 3)];
                units = "(hbar/2e) S*m^2",
                headers = hdrs_ks,
            )
            @test_throws ArgumentError _SHC_IO.write_spin_hall_result_table(
                joinpath(tmp, "no_hdr.dat"),
                coords_dc,
                ["mu_eV"],
                vals_dc,
                comps_2d;
                units = "(hbar/2e) S",
                headers = Pair{String, String}[],
            )

            # P1-R2-01: Duplicate / reversed / overwritten / precision-merged DC Fermi energies & duplicate schema header
            @test_throws ArgumentError _SHC_IO.write_spin_hall_result_table(
                joinpath(tmp, "dup_fermi_w.dat"),
                reshape([-0.3, 0.0, 0.0], :, 1),
                ["mu_eV"],
                vals_dc,
                comps_2d;
                units = "(hbar/2e) S",
                headers = hdrs_dc,
            )
            @test_throws ArgumentError _SHC_IO.write_spin_hall_result_table(
                joinpath(tmp, "rev_fermi_w.dat"),
                reshape([0.45, 0.0, -0.3], :, 1),
                ["mu_eV"],
                vals_dc,
                comps_2d;
                units = "(hbar/2e) S",
                headers = hdrs_dc,
            )
            # Equal-row-count tampering: overwrite 3rd DC row with 2nd DC row
            p_dc_overwrite = joinpath(tmp, "overwrite_dc.dat")
            ov_lines = copy(dc_lines)
            ov_lines[end] = ov_lines[end - 1]
            write(p_dc_overwrite, join(ov_lines, "\n") * "\n")
            @test_throws ArgumentError read_spin_hall_result(p_dc_overwrite)
            # Reversed DC rows on disk rejected on read
            p_dc_rev = joinpath(tmp, "rev_dc.dat")
            rev_lines = vcat(dc_lines[1:(end - 3)], reverse(dc_lines[(end - 2):end]))
            write(p_dc_rev, join(rev_lines, "\n") * "\n")
            @test_throws ArgumentError read_spin_hall_result(p_dc_rev)
            # Adjacent DC energies collapsing under reduced output precision (digits=7) rejected on write
            @test_throws ArgumentError _SHC_IO.write_spin_hall_result_table(
                joinpath(tmp, "prec_collapse_w.dat"),
                reshape([0.10000000, 0.100000001, 0.5], :, 1),
                ["mu_eV"],
                vals_dc,
                comps_2d;
                units = "(hbar/2e) S",
                headers = hdrs_dc,
                digits = 7,
            )
            # Duplicate "schema" header rejected on BOTH write and read
            @test_throws ArgumentError _SHC_IO.write_spin_hall_result_table(
                joinpath(tmp, "dup_schema_w.dat"),
                coords_dc,
                ["mu_eV"],
                vals_dc,
                comps_2d;
                units = "(hbar/2e) S",
                headers = vcat(
                    Pair{String, String}[
                        "schema" => _SHC_IO.SPIN_HALL_RESULT_SCHEMA_VERSION,
                        "schema" => _SHC_IO.SPIN_HALL_RESULT_SCHEMA_VERSION,
                    ],
                    hdrs_dc,
                ),
            )
            p_dup_schema_r = joinpath(tmp, "dup_schema_r.dat")
            write(
                p_dup_schema_r,
                replace(
                    read(p_dc, String),
                    "# schema=$(_SHC_IO.SPIN_HALL_RESULT_SCHEMA_VERSION)" => "# schema=$(_SHC_IO.SPIN_HALL_RESULT_SCHEMA_VERSION)\n# schema=$(_SHC_IO.SPIN_HALL_RESULT_SCHEMA_VERSION)",
                ),
            )
            @test_throws ArgumentError read_spin_hall_result(p_dup_schema_r)
        end

        # 4. P1-05: Low-level exported spin_hall_kpoint! & spin_hall_conductivity_kpoint! bounds safety
        ws_small = _SHC_RESP.SpinHall.make_spin_hall_worker_workspace(2, 2, 1; finite_model = true)
        e2 = [-1.0, 1.0]
        v2 = zeros(ComplexF64, 2, 2, 2)
        sv2 = zeros(ComplexF64, 2, 2, 2, 3)
        out2 = zeros(ComplexF64, 2, 1, 1)
        # Reused undersized workspace (1 energy slot vs 2 energies) fails safely with DimensionMismatch
        @test_throws DimensionMismatch _SHC_RESP.SpinHall.ac_spin_hall_kpoint!(
            out2,
            ws_small,
            e2,
            v2,
            sv2,
            [(1, 2, 3)],
            [0.5, 1.5];
            fermi_energy = 0.0,
            broadening_ev = 0.1,
        )
        @test_throws DimensionMismatch _SHC_RESP.SpinHall.dc_spin_hall_kpoint!(
            out2,
            ws_small,
            e2,
            v2,
            sv2,
            [(1, 2, 3)],
            [-0.5, 0.5];
            broadening_ev = 0.0,
        )
        # Out-of-bounds component rejected cleanly before @inbounds
        out1 = zeros(ComplexF64, 1, 1, 1)
        @test_throws ArgumentError _SHC_RESP.SpinHall.dc_spin_hall_kpoint!(
            out1,
            ws_small,
            e2,
            v2,
            sv2,
            [(3, 1, 3)],
            [0.0];
        )
        # P1-R2-02A: 0-based AbstractVector components rejected before @inbounds (DC and AC)
        zb_comps = _ZeroBasedCompVector(NTuple{3, Int}[(1, 2, 3)])
        @test_throws ArgumentError _SHC_RESP.SpinHall.dc_spin_hall_kpoint!(
            out1,
            ws_small,
            e2,
            v2,
            sv2,
            zb_comps,
            [0.0];
        )
        @test_throws ArgumentError _SHC_RESP.SpinHall.ac_spin_hall_kpoint!(
            out1,
            ws_small,
            e2,
            v2,
            sv2,
            zb_comps,
            [0.5];
            fermi_energy = 0.0,
            broadening_ev = 0.1,
        )
        # spin_hall_conductivity_kpoint! finite_model + complete-mode physical dimension & prepared-pair guards
        let
            tb = model_qsh.model
            spin_r = zeros(ComplexF64, 4, 4, 3, tb.num_r_vectors)
            spin_r[:, :, :, 1] .= model_qsh.operators.spin
            cfg_fin = only(
                _SHC_RT.compile_task_configs(
                    TaskConfig(
                        model = model_qsh,
                        sampling = BZMesh(; k_mesh = (4, 4), spatial_dimension = 2),
                        tasks = [
                            TaskSpec(
                                id = "kpt_test",
                                quantity = "SHC",
                                physics = SpinHallParameters(;
                                    fermi_energies = [0.0],
                                    temperature = 0.0,
                                    input_semantics = :defined_finite_model,
                                ),
                            ),
                        ],
                        execution = ExecutionOptions(fourier_backend = "direct"),
                    ),
                ),
            )
            plan_k =
                _SHC_RT.bundle_matrix_element_plan(_SHC_RT.normalize_task_specs(cfg_fin), cfg_fin)
            mws = _SHC_RESP.MatrixElements.MatrixElementWorkspace(
                tb,
                plan_k,
                _SHC_RESP.MatrixElements.MatrixElementSources(;
                    spin = _SHC_RESP.MatrixElements.SpinRealSpaceData(spin_r),
                ),
            )
            _SHC_RESP.MatrixElements.prepare_real_space!(mws, tb)
            kdata = _SHC_RESP.MatrixElements.compute_kpoint!(mws, tb, [0.17, 0.29, 0.0])
            ws_a = _SHC_RESP.SpinHall.make_spin_hall_worker_workspace(4, 2, 1; finite_model = true)
            ws_b = _SHC_RESP.SpinHall.make_spin_hall_worker_workspace(4, 2, 1; finite_model = true)
            oa = zeros(ComplexF64, 1, 1, 1)
            ob = zeros(ComplexF64, 1, 1, 1)
            _SHC_RESP.SpinHall.dc_spin_hall_conductivity_kpoint!(
                oa,
                ws_a,
                kdata,
                [(1, 2, 3)],
                [0.0];
                finite_model = true,
            )
            _SHC_RESP.SpinHall.dc_spin_hall_conductivity_kpoint!(
                ob,
                ws_b,
                kdata,
                [(1, 2, 3)],
                [0.0];
                finite_model = true,
                velocity_axes = [1, 2],
                spin_velocity_pairs = [(1, 3)],
            )
            @test oa == ob && abs(oa[1, 1, 1]) > 0.0
            @test_throws ArgumentError _SHC_RESP.SpinHall.dc_spin_hall_conductivity_kpoint!(
                oa,
                ws_a,
                kdata,
                [(1, 2, 3)],
                [0.0];
                finite_model = true,
                velocity_axes = [1, 2],
                spin_velocity_pairs = (),
            )
            @test_throws ArgumentError _SHC_RESP.SpinHall.dc_spin_hall_conductivity_kpoint!(
                oa,
                ws_a,
                kdata,
                zb_comps,
                [0.0];
                finite_model = true,
            )

            # P1-R2-02B: 2D complete KSlice KPointMatrixData (only pair (1,3) computed) rejects:
            #  (i) out-of-bounds physical axis (3,1,3) in DC & AC,
            #  (ii) unprepared in-plane pair (2,3) via component (2,1,3) in DC & AC,
            #  (iii) 0-based components vector,
            #  (iv) explicit incomplete spin_velocity_pairs.
            cfg_comp_ks = only(
                _SHC_RT.compile_task_configs(
                    TaskConfig(
                        model = model_qsh,
                        sampling = KSlice(;
                            k_mesh = (2, 2),
                            spatial_dimension = 2,
                            origin = (0.0, 0.0, 0.0),
                            vector_1 = (1.0, 0.0, 0.0),
                            vector_2 = (0.0, 1.0, 0.0),
                        ),
                        tasks = [
                            TaskSpec(
                                id = "kpt_comp_ks",
                                quantity = "SHCK",
                                physics = SpinHallParameters(;
                                    fermi_energies = [0.0],
                                    temperature = 0.0,
                                    input_semantics = :complete_spin_velocity,
                                ),
                                observable = KSliceSelection(;
                                    component = TensorComponent(1, 2, 3),
                                ),
                            ),
                        ],
                        execution = ExecutionOptions(fourier_backend = "direct"),
                    ),
                ),
            )
            specs_comp_ks = _SHC_RT.normalize_task_specs(cfg_comp_ks)
            plan_comp_ks = _SHC_RT.bundle_matrix_element_plan(
                specs_comp_ks,
                cfg_comp_ks,
                collect(Int, cfg_comp_ks.tensor_indices),
            )
            sv_sources = _SHC_RESP.MatrixElements.native_matrix_sources(
                model_qsh,
                _SHC_RT.operator_demand_plan(specs_comp_ks, cfg_comp_ks),
            )
            mws_comp = _SHC_RESP.MatrixElements.MatrixElementWorkspace(tb, plan_comp_ks, sv_sources)
            _SHC_RESP.MatrixElements.prepare_real_space!(mws_comp, tb)
            kdata_comp = _SHC_RESP.MatrixElements.compute_kpoint!(mws_comp, tb, [0.17, 0.29, 0.0])
            ws_comp =
                _SHC_RESP.SpinHall.make_spin_hall_worker_workspace(4, 2, 1; finite_model = false)
            # Valid prepared pair (1,3) succeeds
            _SHC_RESP.SpinHall.dc_spin_hall_conductivity_kpoint!(
                oa,
                ws_comp,
                kdata_comp,
                [(1, 2, 3)],
                [0.0];
                finite_model = false,
            )
            @test abs(oa[1, 1, 1]) > 0.0
            # Out-of-bounds 3rd spatial axis on 2D complete data rejected in DC & AC
            for (kernel!, axis_e, controls) in (
                (
                    _SHC_RESP.SpinHall.dc_spin_hall_conductivity_kpoint!,
                    [0.0],
                    (; broadening_ev = 0.0),
                ),
                (
                    _SHC_RESP.SpinHall.ac_spin_hall_conductivity_kpoint!,
                    [0.5],
                    (; fermi_energy = 0.0, broadening_ev = 0.1),
                ),
            )
                err_oob = try
                    kernel!(
                        oa,
                        ws_comp,
                        kdata_comp,
                        [(3, 1, 3)],
                        axis_e;
                        controls...,
                        finite_model = false,
                    )
                    nothing
                catch exc
                    exc
                end
                @test err_oob isa ArgumentError &&
                      occursin("SPIN_HALL_COMPONENT_AXIS_OUT_OF_BOUNDS", sprint(showerror, err_oob))
                # Unprepared pair (2,3) in KSlice data rejected in DC & AC
                err_unprep = try
                    kernel!(
                        oa,
                        ws_comp,
                        kdata_comp,
                        [(2, 1, 3)],
                        axis_e;
                        controls...,
                        finite_model = false,
                    )
                    nothing
                catch exc
                    exc
                end
                @test err_unprep isa ArgumentError && occursin(
                    "SPIN_HALL_UNPREPARED_SPIN_VELOCITY_PAIR",
                    sprint(showerror, err_unprep),
                )
                # Explicit incomplete spin_velocity_pairs rejected
                @test_throws ArgumentError kernel!(
                    oa,
                    ws_comp,
                    kdata_comp,
                    [(1, 2, 3)],
                    axis_e;
                    controls...,
                    finite_model = false,
                    spin_velocity_pairs = Tuple{Int, Int}[],
                )
                # 0-based components rejected
                @test_throws ArgumentError kernel!(
                    oa,
                    ws_comp,
                    kdata_comp,
                    zb_comps,
                    axis_e;
                    controls...,
                    finite_model = false,
                )
            end
        end

        # 5. P2-04: Exact degeneracy invariance, unresolved small gap fail-fast, and exact E == mu (f = 1/2) at T = 0
        let
            ws_b = _SHC_RESP.SpinHall.make_spin_hall_worker_workspace(3, 2, 1)
            e_deg = [-1.0, -1.0, 1.0]
            v_deg = zeros(ComplexF64, 3, 3, 2)
            v_deg[1, 3, 2] = 0.6 + 0.2im;
            v_deg[3, 1, 2] = conj(v_deg[1, 3, 2])
            v_deg[2, 3, 2] = -0.3 + 0.5im;
            v_deg[3, 2, 2] = conj(v_deg[2, 3, 2])
            sv_deg = zeros(ComplexF64, 3, 3, 2, 3)
            sv_deg[1, 3, 1, 3] = 0.4 - 0.7im;
            sv_deg[3, 1, 1, 3] = conj(sv_deg[1, 3, 1, 3])
            sv_deg[2, 3, 1, 3] = 0.5 + 0.1im;
            sv_deg[3, 2, 1, 3] = conj(sv_deg[2, 3, 1, 3])
            out_a = zeros(ComplexF64, 1, 1, 1)
            out_b = zeros(ComplexF64, 1, 1, 1)
            _SHC_RESP.SpinHall.dc_spin_hall_kpoint!(
                out_a,
                ws_b,
                e_deg,
                v_deg,
                sv_deg,
                [(1, 2, 3)],
                [0.0];
            )
            # Rotate inside exact 2-fold degenerate block by arbitrary unitary U2
            theta = 0.73
            U3 = ComplexF64[
                cos(theta) exp(0.4im)*sin(theta) 0.0
                -exp(-0.4im)*sin(theta) cos(theta) 0.0
                0.0 0.0 1.0
            ]
            v_rot = similar(v_deg);
            sv_rot = similar(sv_deg)
            for a in 1:2
                v_rot[:, :, a] .= U3' * v_deg[:, :, a] * U3
                for s in 1:3
                    sv_rot[:, :, a, s] .= U3' * sv_deg[:, :, a, s] * U3
                end
            end
            _SHC_RESP.SpinHall.dc_spin_hall_kpoint!(
                out_b,
                ws_b,
                e_deg,
                v_rot,
                sv_rot,
                [(1, 2, 3)],
                [0.0];
            )
            out_full_ref = out_a[1, 1, 1]
            # P2-R2-04: Verify exact nonzero analytic magnitude and tight relative invariance on SI scale
            m_im_analytic =
                imag(sv_deg[1, 3, 1, 3] * v_deg[3, 1, 2] + sv_deg[2, 3, 1, 3] * v_deg[3, 2, 2])
            expected_analytic = ComplexF64(
                (-2.0 * _SHC_RESP.SpinHall.SPIN_HALL_KPOINT_PREFACTOR_SI / 4.0) * m_im_analytic,
                0.0,
            )
            @test abs(m_im_analytic) > 0.1
            @test abs(out_full_ref) > 1.0e-25
            @test isapprox(out_full_ref, expected_analytic; rtol = 1.0e-14, atol = 0.0)
            @test isapprox(out_b[1, 1, 1], out_full_ref; rtol = 1.0e-14, atol = 0.0)

            # Unresolved small gap (1e-9 between 32*eps and gap_tolerance=1e-6) throws SPECTRAL_CROSS_BLOCK_GAP_UNRESOLVED
            e_small = [-1.0, -1.0 + 1.0e-9, 1.0]
            err_gap = try
                _SHC_RESP.SpinHall.dc_spin_hall_kpoint!(
                    zeros(ComplexF64, 1, 1, 1),
                    ws_b,
                    e_small,
                    v_deg,
                    sv_deg,
                    [(1, 2, 3)],
                    [0.0];
                    gap_tolerance = 1.0e-6,
                )
                nothing
            catch exc
                exc
            end
            @test err_gap !== nothing &&
                  occursin("SPECTRAL_CROSS_BLOCK_GAP_UNRESOLVED", sprint(showerror, err_gap))

            # Exact Fermi-level hit E == mu at T = 0 gives f = 0.5 (half the full-occupied transition weight)
            out_half = zeros(ComplexF64, 1, 1, 1)
            _SHC_RESP.SpinHall.dc_spin_hall_kpoint!(
                out_half,
                ws_b,
                e_deg,
                v_deg,
                sv_deg,
                [(1, 2, 3)],
                [-1.0];
                temperature = 0.0,
            )
            @test isapprox(out_half[1, 1, 1], 0.5 * out_full_ref; rtol = 1.0e-14)
        end

        # 6. SHC symmetry report i-type/c-type labels & distinct Wannier centers with unequal shifts (P2-R2-05)
        let
            # 2D model with distinct centers AND unequal Wannier shifts under M_x * T:
            #   R_mx = diag(-1, 1, 1), a = 4.0, lz = 10.0:
            #   Site A (orbitals 1,2): c_A = (0.0, 0.4, 0.0) -> frac (0.0, 0.1, 0.0) -> shift T_A = (0, 0, 0)
            #   Site B (orbitals 3,4): c_B = (2.0, 0.4, 0.0) -> frac (0.5, 0.1, 0.0) -> shift T_B = (-1, 0, 0)
            #   Hence T_A - T_B = (+1, 0, 0) != 0, exercising inter-site relative shift handling and
            #   right-ket center subtraction on genuinely nonzero off-center Sr_rel and SHr_rel.
            a = 4.0;
            lz = 10.0
            lat = Matrix{Float64}(Diagonal([a, a, lz]))
            c_dist = Float64[
                0.0 0.0 2.0 2.0
                0.4 0.4 0.4 0.4
                0.0 0.0 0.0 0.0
            ]
            sig_0 = ComplexF64[1 0; 0 1]
            sig_x = ComplexF64[0 1; 1 0]
            sig_y = ComplexF64[0 -im; im 0]
            sig_z = ComplexF64[1 0; 0 -1]
            tau_0 = ComplexF64[1 0; 0 1]
            r_vecs = Int[
                0 1 -1 0 0 1 -1 1 -1 2 -2 2 -2 2 -2
                0 0 0 1 -1 1 -1 -1 1 0 0 1 -1 -1 1
                0 0 0 0 0 0 0 0 0 0 0 0 0 0 0
            ]
            nr_d = size(r_vecs, 2)
            r_idx_map = Dict(Tuple(r_vecs[:, idx]) => idx for idx in 1:nr_d)
            R_id = Matrix{Int}(I, 3, 3)
            R_mx = Matrix{Int}(Diagonal([-1, 1, 1]))
            D_id = Matrix{ComplexF64}(I, 4, 4)
            # For M_x * T (antiunitary, det = -1, axial = diag(-1, 1, 1)): D = kron(tau_0, sig_z)
            D_mxt = kron(tau_0, sig_z)
            shifts_mxt = Int[
                0 0 -1 -1
                0 0 0 0
                0 0 0 0
            ]
            # Helper to apply M_x * T transform to an operator with orbital shifts T_i and axial/polar weights
            function sym_avg_rank0(arr)
                out = zeros(ComplexF64, 4, 4, nr_d)
                for r in 1:nr_d
                    rk = Tuple(r_vecs[:, r])
                    rn = (-rk[1], rk[2], rk[3])
                    for col in 1:4, row in 1:4
                        abs(arr[row, col, r]) == 0.0 && continue
                        val = D_mxt[row, row] * conj(arr[row, col, r]) * conj(D_mxt[col, col])
                        tr = (
                            rn[1] - shifts_mxt[1, row] + shifts_mxt[1, col],
                            rn[2] - shifts_mxt[2, row] + shifts_mxt[2, col],
                            rn[3] - shifts_mxt[3, row] + shifts_mxt[3, col],
                        )
                        j = r_idx_map[tr]
                        out[row, col, j] += 0.5 * val
                        out[row, col, r] += 0.5 * arr[row, col, r]
                    end
                end
                return out
            end
            axial_mxt = Float64[-1.0, 1.0, 1.0]
            polar_mxt = Float64[-1.0, 1.0, 1.0]
            function sym_avg_rank1(arr)
                out = zeros(ComplexF64, 4, 4, 3, nr_d)
                for r in 1:nr_d
                    rk = Tuple(r_vecs[:, r])
                    rn = (-rk[1], rk[2], rk[3])
                    for s in 1:3, col in 1:4, row in 1:4
                        abs(arr[row, col, s, r]) == 0.0 && continue
                        val =
                            axial_mxt[s] *
                            D_mxt[row, row] *
                            conj(arr[row, col, s, r]) *
                            conj(D_mxt[col, col])
                        tr = (
                            rn[1] - shifts_mxt[1, row] + shifts_mxt[1, col],
                            rn[2] - shifts_mxt[2, row] + shifts_mxt[2, col],
                            rn[3] - shifts_mxt[3, row] + shifts_mxt[3, col],
                        )
                        j = r_idx_map[tr]
                        out[row, col, s, j] += 0.5 * val
                        out[row, col, s, r] += 0.5 * arr[row, col, s, r]
                    end
                end
                return out
            end
            function sym_avg_rank2(arr)
                out = zeros(ComplexF64, 4, 4, 3, 3, nr_d)
                for r in 1:nr_d
                    rk = Tuple(r_vecs[:, r])
                    rn = (-rk[1], rk[2], rk[3])
                    for s in 1:3, p in 1:3, col in 1:4, row in 1:4
                        abs(arr[row, col, p, s, r]) == 0.0 && continue
                        val =
                            polar_mxt[p] *
                            axial_mxt[s] *
                            D_mxt[row, row] *
                            conj(arr[row, col, p, s, r]) *
                            conj(D_mxt[col, col])
                        tr = (
                            rn[1] - shifts_mxt[1, row] + shifts_mxt[1, col],
                            rn[2] - shifts_mxt[2, row] + shifts_mxt[2, col],
                            rn[3] - shifts_mxt[3, row] + shifts_mxt[3, col],
                        )
                        j = r_idx_map[tr]
                        out[row, col, p, s, j] += 0.5 * val
                        out[row, col, p, s, r] += 0.5 * arr[row, col, p, s, r]
                    end
                end
                return out
            end
            # Seed generic inter-site A-B couplings across R=(0,0,0), (-1,0,0), (1,0,0), (0,+-1,0)
            h_raw = zeros(ComplexF64, 4, 4, nr_d)
            h_raw[:, :, 1] .= Diagonal([-0.9, -0.7, 0.8, 1.1])
            # A-B hopping at R=(0,0,0) maps to R=(-1,0,0) under M_x*T because T_A - T_B = (+1,0,0)
            h_raw[1, 3, 1] = 0.42 + 0.11im;
            h_raw[3, 1, 1] = conj(h_raw[1, 3, 1])
            h_raw[2, 4, 1] = 0.37 - 0.09im;
            h_raw[4, 2, 1] = conj(h_raw[2, 4, 1])
            h_raw[1, 4, 4] = 0.19 + 0.15im;
            h_raw[4, 1, 5] = conj(h_raw[1, 4, 4])
            h_d = sym_avg_rank0(h_raw)
            # Enforce exact R/-R Hermiticity
            for (rk, ri) in r_idx_map
                rj = r_idx_map[(-rk[1], -rk[2], -rk[3])]
                if ri <= rj
                    avg = 0.5 .* (h_d[:, :, ri] .+ h_d[:, :, rj]')
                    h_d[:, :, ri] .= avg
                    h_d[:, :, rj] .= avg'
                end
            end
            s_raw = zeros(ComplexF64, 4, 4, 3, nr_d)
            s_raw[:, :, 1, 1] .= kron(tau_0, sig_x)
            s_raw[:, :, 2, 1] .= kron(tau_0, sig_y)
            s_raw[:, :, 3, 1] .= kron(tau_0, sig_z)
            s_raw[1, 3, 3, 1] = 0.12;
            s_raw[3, 1, 3, 1] = 0.12
            s_d = sym_avg_rank1(s_raw)
            for (rk, ri) in r_idx_map
                rj = r_idx_map[(-rk[1], -rk[2], -rk[3])]
                if ri <= rj
                    for s in 1:3
                        avg = 0.5 .* (s_d[:, :, s, ri] .+ s_d[:, :, s, rj]')
                        s_d[:, :, s, ri] .= avg
                        s_d[:, :, s, rj] .= avg'
                    end
                end
            end
            sh_d = zeros(ComplexF64, 4, 4, 3, nr_d)
            for r1 in 1:nr_d, r2 in 1:nr_d
                rk1 = Tuple(r_vecs[:, r1])
                rk2 = Tuple(r_vecs[:, r2])
                j = get(r_idx_map, (rk1[1] + rk2[1], rk1[2] + rk2[2], rk1[3] + rk2[3]), 0)
                j == 0 && continue
                for s in 1:3
                    sh_d[:, :, s, j] .+= s_d[:, :, s, r1] * h_d[:, :, r2]
                end
            end
            # Nonzero off-center Sr_rel and SHr_rel across unequal-shift A-B bonds
            sr_rel_raw = zeros(ComplexF64, 4, 4, 3, 3, nr_d)
            sr_rel_raw[1, 3, 1, 3, 1] = 0.28 + 0.07im
            sr_rel_raw[3, 1, 2, 3, 1] = -0.21 + 0.14im
            sr_rel_raw[2, 4, 1, 2, 4] = 0.18 - 0.05im
            sr_rel = sym_avg_rank2(sr_rel_raw)
            shr_rel_raw = zeros(ComplexF64, 4, 4, 3, 3, nr_d)
            shr_rel_raw[1, 3, 1, 3, 1] = 0.34 - 0.12im
            shr_rel_raw[3, 1, 2, 3, 1] = 0.25 + 0.16im
            shr_rel_raw[2, 4, 1, 1, 4] = -0.22 + 0.08im
            shr_rel = sym_avg_rank2(shr_rel_raw)
            @test maximum(abs, sr_rel) > 0.1
            @test maximum(abs, shr_rel) > 0.1
            # Add right-ket center c_dist[p, col] to form stored Convention-II Sr and SHr
            sr_d = copy(sr_rel)
            shr_d = copy(shr_rel)
            shr_wrong_center = copy(shr_rel)
            for r in 1:nr_d, s in 1:3, p in 1:3, col in 1:4, row in 1:4
                sr_d[row, col, p, s, r] += s_d[row, col, s, r] * c_dist[p, col]
                shr_d[row, col, p, s, r] += sh_d[row, col, s, r] * c_dist[p, col]
                # Deliberately use BRA center c_dist[p, row] instead of KET center c_dist[p, col]
                shr_wrong_center[row, col, p, s, r] += sh_d[row, col, s, r] * c_dist[p, row]
            end
            tb_d = RealSpaceTBInput(;
                lattice = lat,
                r_vectors = r_vecs,
                hamiltonian_r = h_d,
                orbital_positions = c_dist,
            ).model
            mat_rows(m) = [[m[i, j] for j in axes(m, 2)] for i in axes(m, 1)]
            make_op(rf, anti) = Dict(
                "rotation_fractional" => mat_rows(rf),
                "translation_fractional" => [0.0, 0.0, 0.0],
                "rotation_cartesian" => mat_rows(Float64.(rf)),
                "antiunitary" => anti,
            )
            make_rep(rf, anti, dmat, shf) = begin
                ents = Any[]
                for c in axes(dmat, 2), r in axes(dmat, 1)
                    v = dmat[r, c]
                    abs(v) > 1.0e-14 && push!(ents, [r, c, real(v), imag(v)])
                end
                Dict(
                    "rotation_fractional" => mat_rows(rf),
                    "translation_fractional" => [0.0, 0.0, 0.0],
                    "antiunitary" => anti,
                    "wannier_shifts" => mat_rows(shf),
                    "entries" => ents,
                )
            end
            mktempdir() do tmp
                h5_dist = joinpath(tmp, "f1_distinct_centers.h5")
                _write_shc_bundle(
                    h5_dist,
                    tb_d;
                    spin_r = s_d,
                    sh_r = sh_d,
                    sr_r = sr_d,
                    shr_r = shr_d,
                )
                bsha = open(h5_dist, "r") do io
                    bytes2hex(SHA.sha256(io))
                end
                sym_dist = joinpath(tmp, "f1_distinct_sym.json")
                open(sym_dist, "w") do io
                    JSON3.pretty(
                        io,
                        Dict{String, Any}(
                            "schema" => "wanniernlqg.response-symmetry/1.0",
                            "provenance" => Dict(
                                "model" => Dict("sha256" => bsha),
                                "structure" => Dict("sha256" => bsha),
                            ),
                            "symmetry" => Dict(
                                "point_group_operations" =>
                                    [make_op(R_id, false), make_op(R_mx, true)],
                                "checks" => Dict(
                                    "identity" => true,
                                    "inverse" => true,
                                    "closure" => true,
                                    "atom_mapping" => Dict("pass" => true),
                                ),
                                "wannier_representation" => Dict(
                                    "format" => "sparse_triplets_v1",
                                    "num_orbitals" => 4,
                                    "operations" => [
                                        make_rep(R_id, false, D_id, zeros(Int, 3, 4)),
                                        make_rep(R_mx, true, D_mxt, shifts_mxt),
                                    ],
                                ),
                            ),
                            "qualification" => Dict(
                                "integrand_covariance" => Dict(
                                    "status" => "PASS",
                                    "tolerance" => 1.0e-8,
                                    "maximum_relative_residual" => 0.0,
                                ),
                            ),
                        ),
                    )
                end
                WannierNLQG.run(
                    TaskConfig(
                        model = ModelInput(real_space_operator_bundle_file = h5_dist),
                        sampling = BZMesh(; k_mesh = (4, 4), spatial_dimension = 2),
                        tasks = [
                            TaskSpec(
                                id = "dist_shc",
                                quantity = "ACSHC",
                                physics = ACSpinHallParameters(;
                                    photon_energies = [0.5],
                                    fermi_energy = 0.0,
                                    temperature = 300.0,
                                    broadening_ev = 0.1,
                                    input_semantics = :complete_spin_velocity,
                                ),
                            ),
                        ],
                        execution = ExecutionOptions(
                            fourier_backend = "direct",
                            response_symmetry_file = sym_dist,
                            response_symmetry_kmesh_mode = "reduced",
                            response_symmetry_report_enabled = true,
                        ),
                        output = OutputOptions(
                            output_root = joinpath(tmp, "dist_out"),
                            progress_enabled = true,
                        ),
                    ),
                )
                s_dist = JSON3.read(
                    read(
                        joinpath(tmp, "dist_out", "dist_shc", "response_symmetry_summary.json"),
                        String,
                    ),
                    Dict{String, Any},
                )
                @test s_dist["whole_domain_coverage_certified"] == true
                @test s_dist["real_space_representation_verification"]["spin_velocity_checked"] ==
                      true
                @test s_dist["real_space_representation_verification"]["spin_position_max_relative_residual"] <
                      1.0e-12
                @test s_dist["real_space_representation_verification"]["spin_hamiltonian_position_max_relative_residual"] <
                      1.0e-12
                shc_rep = s_dist["responses"]["ac_spin_hall_conductivity"]
                @test all(
                    line -> !startswith(line, "Re ") && !startswith(line, "Im "),
                    shc_rep["pre_frequency_i_type"]["symmetry_relations"],
                )
                @test all(
                    line -> !startswith(line, "Re ") && !startswith(line, "Im "),
                    shc_rep["pre_frequency_c_type"]["symmetry_relations"],
                )
                out_text = read(joinpath(tmp, "dist_out", "dist_shc", "WannierNLQG.out"), String)
                @test occursin(
                    "spin-current direction, electric-field direction, spin-polarization axis",
                    out_text,
                )
                @test occursin("i-type channel (T-even, Im M_nm)", out_text)
                @test occursin("c-type channel (T-odd, Re M_nm)", out_text)

                # Wrong-center negative test: bra center c_row instead of ket center c_col MUST fail strict covariance
                h5_wrong = joinpath(tmp, "f1_wrong_center.h5")
                _write_shc_bundle(
                    h5_wrong,
                    tb_d;
                    spin_r = s_d,
                    sh_r = sh_d,
                    sr_r = sr_d,
                    shr_r = shr_wrong_center,
                )
                wsha = open(h5_wrong, "r") do io
                    bytes2hex(SHA.sha256(io))
                end
                sym_wrong = joinpath(tmp, "f1_wrong_sym.json")
                write(sym_wrong, replace(read(sym_dist, String), bsha => wsha))
                err_wc = try
                    WannierNLQG.run(
                        TaskConfig(
                            model = ModelInput(real_space_operator_bundle_file = h5_wrong),
                            sampling = BZMesh(; k_mesh = (4, 4), spatial_dimension = 2),
                            tasks = [
                                TaskSpec(
                                    id = "wrong_center_shc",
                                    quantity = "ACSHC",
                                    physics = ACSpinHallParameters(;
                                        photon_energies = [0.5],
                                        fermi_energy = 0.0,
                                        temperature = 300.0,
                                        broadening_ev = 0.1,
                                        input_semantics = :complete_spin_velocity,
                                    ),
                                ),
                            ],
                            execution = ExecutionOptions(
                                fourier_backend = "direct",
                                response_symmetry_file = sym_wrong,
                                response_symmetry_kmesh_mode = "reduced",
                                response_symmetry_policy = "strict",
                            ),
                            output = OutputOptions(
                                output_root = joinpath(tmp, "wrong_out"),
                                progress_enabled = false,
                            ),
                        ),
                    )
                    nothing
                catch exc
                    exc
                end
                @test err_wc !== nothing &&
                      occursin("RESPONSE_SYMMETRY_COVARIANCE_REJECTED", sprint(showerror, err_wc))
            end

            # 7. P1-R2-03 + P2-R2-01: True explicit independent 6-operator RealSpaceTBInput
            #    (positive covariant pass + H,S-symmetric / SHr-broken negative in strict & diagnostic)
            mktempdir() do tmp
                tb_bhz = model_qsh.model
                nr_b = tb_bhz.num_r_vectors
                s_6 = zeros(ComplexF64, 4, 4, 3, nr_b)
                s_6[:, :, :, 1] .= model_qsh.operators.spin
                sh_6 = zeros(ComplexF64, 4, 4, 3, nr_b)
                sr_6 = zeros(ComplexF64, 4, 4, 3, 3, nr_b)
                shr_6 = zeros(ComplexF64, 4, 4, 3, 3, nr_b)
                for r in 1:nr_b, s in 1:3
                    sh_6[:, :, s, r] .=
                        model_qsh.operators.spin[:, :, s] * tb_bhz.hamiltonian_r[:, :, r]
                end
                # Add a genuine nonzero T-symmetric (T-odd) off-center SHr_rel term on R=0:
                # Basis order is spin (x) orbital, so D_T = kron([0 -1; 1 0], tau_0):
                # conj(i * kron(sig_0, tau_x)) = -i * kron(sig_0, tau_x) -> T-odd & anti-Hermitian.
                shr_6[:, :, 1, 3, 1] .+= 0.25im .* kron(sig_0, ComplexF64[0 1; 1 0])
                ops_6_sym = (
                    spin_r = s_6,
                    spin_hamiltonian_r = sh_6,
                    spin_position_r = sr_6,
                    spin_hamiltonian_position_r = shr_6,
                )
                native_6_sym = RealSpaceTBInput(
                    tb_bhz,
                    ops_6_sym,
                    NamedTuple(),
                    "",
                    :point_orbitals,
                    "Convention_II",
                    3,
                )
                @test _SHC_CORE.native_spin_velocity_source_kind(native_6_sym) ==
                      :explicit_independent_six_operator
                @test _SHC_CORE.native_spin_velocity_source_kind(model_qsh) ==
                      :point_orbital_closed_derived

                D_T = kron(ComplexF64[0 -1; 1 0], ComplexF64[1 0; 0 1])
                tr_ops = PointOrbitalSymmetryOperation[
                    PointOrbitalSymmetryOperation(;
                        rotation_fractional = R_id,
                        representation = D_id,
                    ),
                    PointOrbitalSymmetryOperation(;
                        rotation_fractional = R_id,
                        antiunitary = true,
                        representation = D_T,
                    ),
                ]
                sym_6_ok = write_native_response_symmetry(
                    joinpath(tmp, "native6_sym.json"),
                    native_6_sym,
                    tr_ops,
                )
                res_6_full = WannierNLQG.run(
                    TaskConfig(
                        model = native_6_sym,
                        sampling = BZMesh(; k_mesh = (4, 4), spatial_dimension = 2),
                        tasks = [
                            TaskSpec(
                                id = "n6_full",
                                quantity = "ACSHC",
                                physics = ACSpinHallParameters(;
                                    photon_energies = [1.5],
                                    fermi_energy = 0.0,
                                    temperature = 0.0,
                                    broadening_ev = 0.2,
                                    input_semantics = :complete_spin_velocity,
                                ),
                            ),
                        ],
                        execution = ExecutionOptions(
                            fourier_backend = "direct",
                            response_symmetry_file = sym_6_ok,
                            response_symmetry_kmesh_mode = "full",
                            response_symmetry_report_enabled = true,
                        ),
                        output = OutputOptions(
                            output_root = joinpath(tmp, "n6_full"),
                            progress_enabled = false,
                        ),
                    ),
                )
                res_6_red = WannierNLQG.run(
                    TaskConfig(
                        model = native_6_sym,
                        sampling = BZMesh(; k_mesh = (4, 4), spatial_dimension = 2),
                        tasks = [
                            TaskSpec(
                                id = "n6_red",
                                quantity = "ACSHC",
                                physics = ACSpinHallParameters(;
                                    photon_energies = [1.5],
                                    fermi_energy = 0.0,
                                    temperature = 0.0,
                                    broadening_ev = 0.2,
                                    input_semantics = :complete_spin_velocity,
                                ),
                            ),
                        ],
                        execution = ExecutionOptions(
                            fourier_backend = "direct",
                            response_symmetry_file = sym_6_ok,
                            response_symmetry_kmesh_mode = "reduced",
                            response_symmetry_policy = "strict",
                            response_symmetry_report_enabled = true,
                        ),
                        output = OutputOptions(
                            output_root = joinpath(tmp, "n6_red"),
                            progress_enabled = false,
                        ),
                    ),
                )
                n6_meta =
                    read(joinpath(tmp, "n6_red", "n6_red", "ac_spin_hall_metadata.txt"), String)
                @test occursin("NATIVE_EXPLICIT_SIX_OPERATOR_SPIN_VELOCITY", n6_meta)
                @test occursin("input_source_kind = \"native_explicit_six_operator\"", n6_meta)
                rb_6_full = read_spin_hall_result(joinpath(tmp, "n6_full", "n6_full"))
                rb_6_red = read_spin_hall_result(joinpath(tmp, "n6_red", "n6_red"))
                @test maximum(abs, rb_6_full.values .- rb_6_red.values) < 1.0e-12

                # Negative counterexample: keep H and S strictly T-symmetric, break ONLY independent SHr with T-even anti-Hermitian term
                shr_6_broken = copy(shr_6)
                shr_6_broken[:, :, 1, 3, 1] .+=
                    0.45im .*
                    (kron(sig_z, ComplexF64[0 1; 1 0]) .+ kron(sig_x, ComplexF64[1 0; 0 -1]))
                native_6_broken = RealSpaceTBInput(
                    tb_bhz,
                    (
                        spin_r = s_6,
                        spin_hamiltonian_r = sh_6,
                        spin_position_r = sr_6,
                        spin_hamiltonian_position_r = shr_6_broken,
                    ),
                    NamedTuple(),
                    "",
                    :point_orbitals,
                    "Convention_II",
                    3,
                )
                sym_6_broken = write_native_response_symmetry(
                    joinpath(tmp, "native6_broken_sym.json"),
                    native_6_broken,
                    tr_ops,
                )
                # Strict policy MUST reject (never NATIVE_MODEL_VALIDATED)
                err_6_strict = try
                    WannierNLQG.run(
                        TaskConfig(
                            model = native_6_broken,
                            sampling = BZMesh(; k_mesh = (4, 4), spatial_dimension = 2),
                            tasks = [
                                TaskSpec(
                                    id = "n6_brk_strict",
                                    quantity = "ACSHC",
                                    physics = ACSpinHallParameters(;
                                        photon_energies = [1.5],
                                        fermi_energy = 0.0,
                                        temperature = 0.0,
                                        broadening_ev = 0.2,
                                        input_semantics = :complete_spin_velocity,
                                    ),
                                ),
                            ],
                            execution = ExecutionOptions(
                                fourier_backend = "direct",
                                response_symmetry_file = sym_6_broken,
                                response_symmetry_kmesh_mode = "reduced",
                                response_symmetry_policy = "strict",
                            ),
                            output = OutputOptions(
                                output_root = joinpath(tmp, "n6_brk_strict"),
                                progress_enabled = false,
                            ),
                        ),
                    )
                    nothing
                catch exc
                    exc
                end
                @test err_6_strict !== nothing && occursin(
                    "RESPONSE_SYMMETRY_COVARIANCE_REJECTED",
                    sprint(showerror, err_6_strict),
                )

                # Diagnostic policy MUST warn, fall back to full unprojected evaluation, and preserve the real c-type response
                WannierNLQG.run(
                    TaskConfig(
                        model = native_6_broken,
                        sampling = BZMesh(; k_mesh = (4, 4), spatial_dimension = 2),
                        tasks = [
                            TaskSpec(
                                id = "n6_brk_diag",
                                quantity = "ACSHC",
                                physics = ACSpinHallParameters(;
                                    photon_energies = [1.5],
                                    fermi_energy = 0.0,
                                    temperature = 0.0,
                                    broadening_ev = 0.2,
                                    input_semantics = :complete_spin_velocity,
                                ),
                            ),
                        ],
                        execution = ExecutionOptions(
                            fourier_backend = "direct",
                            response_symmetry_file = sym_6_broken,
                            response_symmetry_kmesh_mode = "reduced",
                            response_symmetry_policy = "diagnostic",
                            response_symmetry_report_enabled = true,
                        ),
                        output = OutputOptions(
                            output_root = joinpath(tmp, "n6_brk_diag"),
                            progress_enabled = false,
                        ),
                    ),
                )
                WannierNLQG.run(
                    TaskConfig(
                        model = native_6_broken,
                        sampling = BZMesh(; k_mesh = (4, 4), spatial_dimension = 2),
                        tasks = [
                            TaskSpec(
                                id = "n6_brk_nosym",
                                quantity = "ACSHC",
                                physics = ACSpinHallParameters(;
                                    photon_energies = [1.5],
                                    fermi_energy = 0.0,
                                    temperature = 0.0,
                                    broadening_ev = 0.2,
                                    input_semantics = :complete_spin_velocity,
                                ),
                            ),
                        ],
                        execution = ExecutionOptions(fourier_backend = "direct"),
                        output = OutputOptions(
                            output_root = joinpath(tmp, "n6_brk_nosym"),
                            progress_enabled = false,
                        ),
                    ),
                )
                rb_brk_diag = read_spin_hall_result(joinpath(tmp, "n6_brk_diag", "n6_brk_diag"))
                rb_brk_nosym = read_spin_hall_result(joinpath(tmp, "n6_brk_nosym", "n6_brk_nosym"))
                @test maximum(abs, rb_brk_diag.values .- rb_brk_nosym.values) < 1.0e-12
                # Verify real T-breaking c-type signal was preserved (not killed by unverified T-projection)
                idx_xxz = findfirst(==((1, 1, 3)), rb_brk_diag.components)
                @test idx_xxz !== nothing
                @test abs(rb_brk_diag.values[1, idx_xxz]) > 1.0e-6
                @test abs(rb_6_full.values[1, idx_xxz]) < 1.0e-12
                brk_sum = JSON3.read(
                    read(
                        joinpath(
                            tmp,
                            "n6_brk_diag",
                            "n6_brk_diag",
                            "response_symmetry_summary.json",
                        ),
                        String,
                    ),
                    Dict{String, Any},
                )
                @test brk_sum["explanation_only"] == true
                @test brk_sum["numerical_tensor_projection_applied"] == false
                @test brk_sum["integrand_covariance"]["status"] == "FAIL"
                @test any(w -> occursin("spin_hamiltonian_position_r", w), brk_sum["warnings"])
                ok_sum = JSON3.read(
                    read(
                        joinpath(tmp, "n6_red", "n6_red", "response_symmetry_summary.json"),
                        String,
                    ),
                    Dict{String, Any},
                )
                @test ok_sum["explanation_only"] == false
                @test ok_sum["numerical_tensor_projection_applied"] == true
                @test ok_sum["integrand_covariance"]["status"] == "PASS"
            end
        end
    end
end
