module AbacusNaoLocalizedUnit

using LinearAlgebra
using Test
using TOML
using WannierNLQG

const C = WannierNLQG.Core
const IOm = WannierNLQG.IO
const R = WannierNLQG.Runtime

# Pure-stdlib zero-based AbstractArray wrapper for testing one-based indexing guards (P1-N05).
struct _ZeroBasedArray{T, N, A <: AbstractArray{T, N}} <: AbstractArray{T, N}
    parent::A
end
Base.size(x::_ZeroBasedArray) = size(x.parent)
Base.axes(x::_ZeroBasedArray) = map(n -> 0:(n - 1), size(x.parent))
Base.getindex(x::_ZeroBasedArray{T, N}, I::Vararg{Int, N}) where {T, N} =
    getindex(x.parent, map(i -> i + 1, I)...)

# Helper: build a dense synthetic ABACUS CSR text file for H(R) or S(R).
function _write_abacus_hs_csr(
    path::AbstractString,
    header_label::AbstractString,
    blocks::Vector{Tuple{NTuple{3, Int}, Matrix{ComplexF64}}};
    complex_entries::Bool = false,
    step::Int = 0,
)
    dim = size(blocks[1][2], 1)
    open(path, "w") do io
        println(io, "STEP: ", step)
        println(io, "Matrix Dimension of ", header_label, "(R): ", dim)
        println(io, "Matrix number of ", header_label, "(R): ", length(blocks))
        for (Rvec, mat) in blocks
            vals = String[]
            cols = Int[]
            indptr = Int[0]
            for row in 1:dim
                for col in 1:dim
                    v = mat[row, col]
                    if abs(v) > 0.0
                        if complex_entries
                            push!(vals, "($(real(v)),$(imag(v)))")
                        else
                            push!(vals, string(real(v)))
                        end
                        push!(cols, col - 1)
                    end
                end
                push!(indptr, length(vals))
            end
            println(io, Rvec[1], " ", Rvec[2], " ", Rvec[3], " ", length(vals))
            if !isempty(vals)
                println(io, join(vals, " "))
                println(io, join(cols, " "))
                println(io, join(indptr, " "))
            end
        end
    end
    return path
end

# Helper: build a synthetic ABACUS data-rR-sparse.csr file from (R, (dim, dim, 3)) real arrays.
function _write_abacus_rr_csr(
    path::AbstractString,
    blocks::Vector{Tuple{NTuple{3, Int}, Array{Float64, 3}}};
    step::Int = 0,
)
    dim = size(blocks[1][2], 1)
    open(path, "w") do io
        println(io, "STEP: ", step)
        println(io, "Matrix Dimension of r(R): ", dim)
        println(io, "Matrix number of r(R): ", length(blocks))
        for (Rvec, cube) in blocks
            println(io, Rvec[1], " ", Rvec[2], " ", Rvec[3])
            for axis in 1:3
                vals = String[]
                cols = Int[]
                indptr = Int[0]
                for row in 1:dim
                    for col in 1:dim
                        v = cube[row, col, axis]
                        if abs(v) > 0.0
                            push!(vals, string(v))
                            push!(cols, col - 1)
                        end
                    end
                    push!(indptr, length(vals))
                end
                println(io, length(vals))
                if !isempty(vals)
                    println(io, join(vals, " "))
                    println(io, join(cols, " "))
                    println(io, join(indptr, " "))
                end
            end
        end
    end
    return path
end

# Build a clean non-centrosymmetric synthetic ABACUS fixture (nspin = 1, 2, or 4)
# with exact Hermitian H(R)/S(R) and exact affine position r(R) - r(-R)^dag = R_cart * S(R).
function _make_synthetic_abacus_fixture(
    case_dir::AbstractString;
    nspin::Int = 1,
    include_rr::Bool = true,
    include_orb::Bool = true,
    complex_sr_nspin4::Bool = true,
    use_out_subdir::Bool = true,
    orbital_subdir::Union{Nothing, AbstractString} = nothing,
    suffix::AbstractString = "synth",
)
    mkpath(case_dir)
    out_dir = use_out_subdir ? joinpath(case_dir, "OUT." * suffix) : String(case_dir)
    mkpath(out_dir)
    lat0 = 6.0 # Bohr
    # 1 atom with 1s + 1p = 4 spatial orbitals (s, pz, px, py).
    orb_rel = "X.orb"
    if orbital_subdir !== nothing
        mkpath(joinpath(case_dir, orbital_subdir))
        write(joinpath(case_dir, "INPUT"), "INPUT_PARAMETERS\norbital_dir $(orbital_subdir)\n")
        orb_dest = joinpath(case_dir, orbital_subdir, orb_rel)
    else
        orb_dest = joinpath(case_dir, orb_rel)
    end
    if include_orb
        write(
            orb_dest,
            """
            ---------------------------------------------------------------------------
            Element                     X
            Lmax                        1
            Number of Sorbital-->       1
            Number of Porbital-->       1
            SUMMARY END
            """,
        )
    end
    write(
        joinpath(case_dir, "STRU"),
        """
        ATOMIC_SPECIES
        X 1.0 X.upf

        NUMERICAL_ORBITAL
        $(orb_rel)

        LATTICE_CONSTANT
        $(lat0)

        LATTICE_VECTORS
        1.0 0.0 0.0
        0.0 1.0 0.0
        0.0 0.0 1.0

        ATOMIC_POSITIONS
        Direct
        X
        0.0
        1
        0.0 0.0 0.0 0 0 0
        """,
    )

    R0 = (0, 0, 0)
    Rxp = (1, 0, 0)
    Rxm = (-1, 0, 0)
    # Spatial 4x4 Hermitian H0, Hp, Hm and positive-definite S0, Sp, Sm.
    H0_sp = ComplexF64[
        -0.40 0.02 0.05 0.00
        0.02 0.30 0.03 0.01
        0.05 0.03 0.55 0.02
        0.00 0.01 0.02 0.70
    ]
    Hp_sp = ComplexF64[
        -0.06 0.01 0.04 0.00
        -0.01 -0.04 0.02 0.00
        -0.02 0.01 -0.03 0.01
        0.00 0.00 0.01 -0.02
    ]
    Hm_sp = Matrix(Hp_sp')
    S0_sp = ComplexF64[
        1.00 0.00 0.00 0.00
        0.00 1.00 0.00 0.00
        0.00 0.00 1.00 0.00
        0.00 0.00 0.00 1.00
    ]
    Sp_sp = ComplexF64[
        0.04 0.00 0.01 0.00
        0.00 0.03 0.00 0.00
        -0.01 0.00 0.03 0.00
        0.00 0.00 0.00 0.02
    ]
    Sm_sp = Matrix(Sp_sp')

    # Exact real position cubes satisfying r(R) - r(-R)^T = R_cart * S(R) in Bohr.
    r0_sp = zeros(Float64, 4, 4, 3)
    # Onsite dipoles s-px (x), s-py (y), s-pz (z)
    r0_sp[1, 3, 1] = 0.45
    r0_sp[3, 1, 1] = 0.45
    r0_sp[1, 4, 2] = 0.35
    r0_sp[4, 1, 2] = 0.35
    r0_sp[1, 2, 3] = 0.30
    r0_sp[2, 1, 3] = 0.30
    rp_sp = zeros(Float64, 4, 4, 3)
    rm_sp = zeros(Float64, 4, 4, 3)
    # For R = (+1,0,0), R_cart = (lat0, 0, 0): choose q = 0.1 * sym, r(+R) = q + 0.5*R_cart*S(+R), r(-R) = (q - 0.5*R_cart*S(+R))^T
    q_x = Float64[
        0.05 0.00 0.02 0.00
        0.00 0.02 0.00 0.00
        0.02 0.00 0.03 0.00
        0.00 0.00 0.00 0.01
    ]
    rp_sp[:, :, 1] .= q_x .+ 0.5 * lat0 .* real.(Sp_sp)
    rm_sp[:, :, 1] .= transpose(q_x .- 0.5 * lat0 .* real.(Sp_sp))

    if nspin == 1
        _write_abacus_hs_csr(
            joinpath(out_dir, "data-HR-sparse_SPIN0.csr"),
            "H",
            [(R0, H0_sp), (Rxp, Hp_sp), (Rxm, Hm_sp)];
            complex_entries = false,
        )
        _write_abacus_hs_csr(
            joinpath(out_dir, "data-SR-sparse_SPIN0.csr"),
            "S",
            [(R0, S0_sp), (Rxp, Sp_sp), (Rxm, Sm_sp)];
            complex_entries = false,
        )
        include_rr && _write_abacus_rr_csr(
            joinpath(out_dir, "data-rR-sparse.csr"),
            [(R0, r0_sp), (Rxp, rp_sp), (Rxm, rm_sp)],
        )
    elseif nspin == 2
        H0_dn = copy(H0_sp)
        for i in 1:4
            H0_dn[i, i] += 0.12
        end
        _write_abacus_hs_csr(
            joinpath(out_dir, "data-HR-sparse_SPIN0.csr"),
            "H",
            [(R0, H0_sp), (Rxp, Hp_sp), (Rxm, Hm_sp)];
            complex_entries = false,
        )
        _write_abacus_hs_csr(
            joinpath(out_dir, "data-HR-sparse_SPIN1.csr"),
            "H",
            [(R0, H0_dn), (Rxp, Hp_sp), (Rxm, Hm_sp)];
            complex_entries = false,
        )
        _write_abacus_hs_csr(
            joinpath(out_dir, "data-SR-sparse_SPIN0.csr"),
            "S",
            [(R0, S0_sp), (Rxp, Sp_sp), (Rxm, Sm_sp)];
            complex_entries = false,
        )
        include_rr && _write_abacus_rr_csr(
            joinpath(out_dir, "data-rR-sparse.csr"),
            [(R0, r0_sp), (Rxp, rp_sp), (Rxm, rm_sp)],
        )
    elseif nspin == 4
        # Interleaved spinor order: iw = 2*(i-1) + s, s in 1:2.
        interleave(M) = kron(M, Matrix{ComplexF64}(I, 2, 2))
        H0_4 = interleave(H0_sp)
        # Add Hermitian SOC coupling inside p shell (pz=2, px=3, py=4).
        soc = 0.025im
        H0_4[3, 6] += soc
        H0_4[6, 3] += conj(soc)
        H0_4[5, 7] += 0.02im
        H0_4[7, 5] -= 0.02im
        Hp_4 = interleave(Hp_sp)
        Hm_4 = Matrix(Hp_4')
        S0_4 = interleave(S0_sp)
        Sp_4 = interleave(Sp_sp)
        Sm_4 = interleave(Sm_sp)
        _write_abacus_hs_csr(
            joinpath(out_dir, "data-HR-sparse_SPIN0.csr"),
            "H",
            [(R0, H0_4), (Rxp, Hp_4), (Rxm, Hm_4)];
            complex_entries = true,
        )
        _write_abacus_hs_csr(
            joinpath(out_dir, "data-SR-sparse_SPIN0.csr"),
            "S",
            [(R0, S0_4), (Rxp, Sp_4), (Rxm, Sm_4)];
            complex_entries = complex_sr_nspin4,
        )
        if include_rr
            r0_4 = zeros(Float64, 8, 8, 3)
            rp_4 = zeros(Float64, 8, 8, 3)
            rm_4 = zeros(Float64, 8, 8, 3)
            for a in 1:3
                r0_4[:, :, a] .= real.(interleave(ComplexF64.(r0_sp[:, :, a])))
                rp_4[:, :, a] .= real.(interleave(ComplexF64.(rp_sp[:, :, a])))
                rm_4[:, :, a] .= real.(interleave(ComplexF64.(rm_sp[:, :, a])))
            end
            _write_abacus_rr_csr(
                joinpath(out_dir, "data-rR-sparse.csr"),
                [(R0, r0_4), (Rxp, rp_4), (Rxm, rm_4)],
            )
        end
    else
        error("unsupported nspin=$nspin")
    end
    return (case_dir = String(case_dir), out_dir = out_dir)
end

@testset "Unified NAO normalization layer and real-SH transforms" begin
    @test haskey(IOm.LOCALIZED_UNIT_CONVENTIONS, :legacy_openmx)
    @test haskey(IOm.LOCALIZED_UNIT_CONVENTIONS, :abacus_native)
    @test haskey(IOm.LOCALIZED_UNIT_CONVENTIONS, :codata_2018_ry_bohr)
    ab_u = IOm.localized_unit_factors(:abacus_native)
    @test ab_u.energy_to_ev == 13.605698
    @test ab_u.length_to_angstrom == 0.5291770
    @test_throws ArgumentError IOm.localized_unit_factors(:unknown_units)

    @test IOm.canonical_real_spherical_harmonic_labels(0) == ("s",)
    @test IOm.canonical_real_spherical_harmonic_labels(1) == ("pz", "px", "py")
    @test length(IOm.canonical_real_spherical_harmonic_labels(2)) == 5
    @test length(IOm.canonical_real_spherical_harmonic_labels(3)) == 7
    @test_throws ArgumentError IOm.canonical_real_spherical_harmonic_labels(-1)

    # Verified ABACUS Condon-Shortley phase (-1)^|m| in m = [0, +1, -1, +2, -2, +3, -3] order.
    @test IOm.real_spherical_harmonic_shell_transform(:abacus_real_sh, 0) == ([1], [1.0])
    @test IOm.real_spherical_harmonic_shell_transform(:abacus_real_sh, 1) ==
          ([1, 2, 3], [1.0, -1.0, -1.0])
    @test IOm.real_spherical_harmonic_shell_transform(:abacus_real_sh, 2) ==
          ([1, 2, 3, 4, 5], [1.0, -1.0, -1.0, 1.0, 1.0])
    @test IOm.real_spherical_harmonic_shell_transform(:abacus_real_sh, 3) ==
          ([1, 2, 3, 4, 5, 6, 7], [1.0, -1.0, -1.0, 1.0, 1.0, -1.0, -1.0])
    for l in 0:3
        perm, signs = IOm.real_spherical_harmonic_shell_transform(:abacus_real_sh, l)
        @test sort(perm) == collect(1:(2 * l + 1))
        @test all(s -> s == 1.0 || s == -1.0, signs)
    end
    @test_throws ArgumentError IOm.real_spherical_harmonic_shell_transform(:unsupported_sh, 1)

    p_sc, s_sc =
        IOm.build_localized_orbital_transform(:abacus_real_sh, [[0, 1]]; spin_ordering = :scalar)
    p_bl, s_bl =
        IOm.build_localized_orbital_transform(:abacus_real_sh, [[0, 1]]; spin_ordering = :blocked)
    p_in, s_in = IOm.build_localized_orbital_transform(
        :abacus_real_sh,
        [[0, 1]];
        spin_ordering = :interleaved,
    )
    @test p_sc == [1, 2, 3, 4] && s_sc == [1.0, 1.0, -1.0, -1.0]
    @test p_bl == collect(1:8) && s_bl == [1.0, 1.0, -1.0, -1.0, 1.0, 1.0, -1.0, -1.0]
    @test p_in == collect(1:8) && s_in == [1.0, 1.0, 1.0, 1.0, -1.0, -1.0, -1.0, -1.0]
end

@testset "ABACUS CSR reader nspin=1/2/4, real-SH sign invariance, and H/S-only Band admission" begin
    mktempdir() do root
        # 1) nspin = 1 with OUT.* subdir and explicit orbital_dir fallback in INPUT.
        f1 = _make_synthetic_abacus_fixture(
            joinpath(root, "case_s1");
            nspin = 1,
            include_rr = true,
            orbital_subdir = "orbs",
        )
        in_can = IOm.read_abacus_localized_input(f1.case_dir; orbital_order = :canonical_real_sh)
        in_nat = IOm.read_abacus_localized_input(f1.case_dir; orbital_order = :abacus_native)
        in_cod = IOm.read_abacus_localized_input(
            f1.case_dir;
            orbital_order = :canonical_real_sh,
            unit_convention = :codata_2018_ry_bohr,
        )
        in_direct_stru = IOm.read_abacus_localized_input(joinpath(f1.case_dir, "STRU"))
        in_direct_hr =
            IOm.read_abacus_localized_input(joinpath(f1.out_dir, "data-HR-sparse_SPIN0.csr"))
        @test in_can.parameters.nspin == 1
        @test in_can.parameters.abacus_real_sh_sign_transform_applied == true
        @test in_nat.parameters.abacus_real_sh_sign_transform_applied == false
        @test in_can.model.representation_diagnostics.raw.position_translation_max_entry_angstrom <
              1e-13
        @test maximum(abs, in_can.model.hamiltonian_r .- in_direct_stru.model.hamiltonian_r) == 0.0
        @test maximum(abs, in_can.model.hamiltonian_r .- in_direct_hr.model.hamiltonian_r) == 0.0
        # s-px onsite dipole flips sign under Condon-Shortley (-1)^1 while s-pz stays unchanged.
        idx0 = only(
            findall(j -> in_can.model.r_vectors[:, j] == [0, 0, 0], 1:in_can.model.num_r_vectors),
        )
        @test real(in_can.model.position_r[1, 3, 1, idx0]) ≈
              -real(in_nat.model.position_r[1, 3, 1, idx0])
        @test real(in_can.model.position_r[1, 2, 3, idx0]) ≈
              real(in_nat.model.position_r[1, 2, 3, idx0])
        # Unit conversion ratio matches explicit constants.
        @test real(in_cod.model.hamiltonian_r[1, 1, idx0]) /
              real(in_can.model.hamiltonian_r[1, 1, idx0]) ≈ (13.605693122994 / 13.605698) atol =
            1e-12
        # Compact retain_raw = false and Convention_I both work cleanly.
        in_compact = IOm.read_abacus_localized_input(
            f1.case_dir;
            retain_raw = false,
            wannier_center_convention = "Convention_I",
        )
        @test in_compact.model.raw_arrays_retained == false
        @test in_compact.wannier_center_convention == "Convention_I"

        # Verify basis invariance of physical optical response between :canonical_real_sh and :abacus_native.
        lor_task = TaskSpec(
            id = "lor",
            quantity = "Linear_Optical_Response",
            method = "Conventional",
            physics = LinearOpticalResponseParameters(
                photon_energies = [10.0],
                fermi_energy = 0.0,
                temperature = 300.0,
                relaxation = SeparateRelaxation(gamma_intra_ev = 0.05, gamma_inter_ev = 0.05),
            ),
            numerics = Numerics(denominator_regularization = 0.001),
            observable = FullTensor(),
        )
        res_can = WannierNLQG.run(
            TaskConfig(
                model = in_can,
                sampling = BZMesh(k_mesh = (2, 1, 1), spatial_dimension = 3),
                tasks = [lor_task],
                execution = ExecutionOptions(fourier_backend = "direct"),
                output = OutputOptions(
                    output_root = joinpath(root, "out_lor_can"),
                    progress_enabled = false,
                ),
            ),
        )
        res_nat = WannierNLQG.run(
            TaskConfig(
                model = in_nat,
                sampling = BZMesh(k_mesh = (2, 1, 1), spatial_dimension = 3),
                tasks = [lor_task],
                execution = ExecutionOptions(fourier_backend = "direct"),
                output = OutputOptions(
                    output_root = joinpath(root, "out_lor_nat"),
                    progress_enabled = false,
                ),
            ),
        )
        @test res_can.qualification.qualification_status == "COMPUTATION_READY"
        @test res_nat.qualification.qualification_status == "COMPUTATION_READY"
        # Read back all optical conductivity/dielectric .dat tables and verify unitary real-SH invariance.
        lor_dats_can = sort!(filter(p -> endswith(p, ".dat"), res_can.outputs))
        lor_dats_nat = sort!(filter(p -> endswith(p, ".dat"), res_nat.outputs))
        @test !isempty(lor_dats_can) && basename.(lor_dats_can) == basename.(lor_dats_nat)
        parse_dat(p) = [
            parse.(Float64, split(line)) for
            line in eachline(p) if !isempty(strip(line)) && !startswith(strip(line), "#")
        ]
        for (p_can, p_nat) in zip(lor_dats_can, lor_dats_nat)
            rows_can = parse_dat(p_can)
            rows_nat = parse_dat(p_nat)
            @test length(rows_can) == length(rows_nat) && !isempty(rows_can)
            for (r_c, r_n) in zip(rows_can, rows_nat)
                @test maximum(abs, r_c .- r_n) < 1e-10
            end
        end

        # 2) H/S-only (position_r === nothing): 5-layer Band KPath admission + optical fail-fast!
        f1_hs = _make_synthetic_abacus_fixture(
            joinpath(root, "case_s1_hs");
            nspin = 1,
            include_rr = false,
        )
        in_hs = IOm.read_abacus_localized_input(f1_hs.case_dir)
        in_hs_explicit =
            IOm.read_abacus_localized_input(f1.case_dir; operator_scope = :hamiltonian_overlap)
        @test in_hs.model.position_r === nothing
        @test in_hs_explicit.model.position_r === nothing
        @test !haskey(in_hs_explicit.parameters.auxiliary_file_identities, "rr")
        @test_throws ArgumentError IOm.read_abacus_localized_input(
            f1_hs.case_dir;
            operator_scope = :hamiltonian_overlap_position,
        )
        @test_throws ArgumentError IOm.read_abacus_localized_input(
            f1.case_dir;
            operator_scope = :hamiltonian_overlap,
            rr_file = joinpath(f1.out_dir, "data-rR-sparse.csr"),
        )
        # Reject wrong primary CSR file.
        @test_throws ArgumentError IOm.read_abacus_localized_input(
            joinpath(f1.out_dir, "data-SR-sparse_SPIN0.csr"),
        )

        # Band KPath on H/S-only matches H/S/r Band KPath bit-for-bit (0.0).
        kpath =
            KPath(nodes = [("G", (0.0, 0.0, 0.0)), ("X", (0.5, 0.0, 0.0))], kpoints_per_segment = 5)
        band_task = TaskSpec(
            id = "band",
            quantity = "Band",
            physics = BandParameters(fermi_energy = 0.0),
            numerics = Numerics(),
        )
        res_band_full = WannierNLQG.run(
            TaskConfig(
                model = in_can,
                sampling = kpath,
                tasks = [band_task],
                execution = ExecutionOptions(fourier_backend = "direct"),
                output = OutputOptions(
                    output_root = joinpath(root, "out_band_full"),
                    progress_enabled = false,
                ),
            ),
        )
        res_band_hs = WannierNLQG.run(
            TaskConfig(
                model = in_hs,
                sampling = kpath,
                tasks = [band_task],
                execution = ExecutionOptions(fourier_backend = "direct"),
                output = OutputOptions(
                    output_root = joinpath(root, "out_band_hs"),
                    progress_enabled = false,
                ),
            ),
        )
        @test res_band_hs.qualification.qualification_status == "COMPUTATION_READY"
        band_dat_full = only(filter(p -> endswith(p, ".dat"), res_band_full.outputs))
        band_dat_hs = only(filter(p -> endswith(p, ".dat"), res_band_hs.outputs))
        @test read(band_dat_full) == read(band_dat_hs)

        # Optical task on H/S-only fails fast BEFORE output directory creation!
        forbidden_dir = joinpath(root, "forbidden_hs_lor")
        @test_throws ErrorException WannierNLQG.run(
            TaskConfig(
                model = in_hs,
                sampling = BZMesh(k_mesh = (2, 1, 1), spatial_dimension = 3),
                tasks = [lor_task],
                execution = ExecutionOptions(fourier_backend = "direct"),
                output = OutputOptions(output_root = forbidden_dir, progress_enabled = false),
            ),
        )
        @test !ispath(forbidden_dir)

        # Orthogonal Band demand plan retains REAL_SPACE_POSITION unchanged.
        orth_cfg = R.compile_task_config(
            TaskConfig(
                model = ModelInput(
                    model_file = joinpath(
                        dirname(@__DIR__),
                        "examples",
                        "fixtures",
                        "synthetic_runtime",
                        "synthetic_tb.dat",
                    ),
                ),
                sampling = kpath,
                tasks = [band_task],
                execution = ExecutionOptions(fourier_backend = "direct"),
                output = OutputOptions(output_root = joinpath(root, "unused")),
            ),
            band_task,
        )
        orth_demand = R.operator_demand_plan(R.normalize_task_specs(orth_cfg), orth_cfg)
        @test C.REAL_SPACE_POSITION in orth_demand.required_operators

        # 3) nspin = 2 collinear spin-polarized.
        f2 = _make_synthetic_abacus_fixture(joinpath(root, "case_s2"); nspin = 2)
        @test_throws ArgumentError IOm.read_abacus_localized_input(f2.case_dir)
        @test_throws ArgumentError IOm.read_abacus_localized_input(
            f2.case_dir;
            magnetic_state = :collinear,
            spin_orbit_coupling = true,
        )
        @test_throws ArgumentError IOm.read_abacus_localized_input(
            f2.case_dir;
            magnetic_state = :noncollinear,
            spin_orbit_coupling = false,
        )
        in2 = IOm.read_abacus_localized_input(
            f2.case_dir;
            magnetic_state = :collinear,
            spin_orbit_coupling = false,
        )
        @test in2.model.num_orbitals == 8
        @test in2.model.spin_ordering == :blocked
        @test in2.model.spin_representation == :collinear
        @test in2.model.hamiltonian_r[1, 1, idx0] != in2.model.hamiltonian_r[5, 5, idx0]

        # 4) nspin = 4 spinor + SOC (both complex SR as ABACUS v3.10.1 emits and real SR).
        for (tag, cplx_sr) in (("cplx_sr", true), ("real_sr", false))
            f4 = _make_synthetic_abacus_fixture(
                joinpath(root, "case_s4_" * tag);
                nspin = 4,
                complex_sr_nspin4 = cplx_sr,
            )
            @test_throws ArgumentError IOm.read_abacus_localized_input(f4.case_dir)
            in4 = IOm.read_abacus_localized_input(
                f4.case_dir;
                magnetic_state = :noncollinear,
                spin_orbit_coupling = true,
            )
            @test in4.model.num_orbitals == 8
            @test in4.model.spin_ordering == :interleaved
            @test in4.model.spin_representation == :spinor
            @test in4.model.spin_orbit_coupling == true
            @test abs(imag(in4.model.hamiltonian_r[3, 6, idx0])) > 0.1
        end

        # 5) Missing .orb fails under :canonical_real_sh and succeeds under :abacus_native.
        f_noorb = _make_synthetic_abacus_fixture(
            joinpath(root, "case_noorb");
            nspin = 1,
            include_orb = false,
        )
        @test_throws ArgumentError IOm.read_abacus_localized_input(
            f_noorb.case_dir;
            orbital_order = :canonical_real_sh,
        )
        in_noorb = IOm.read_abacus_localized_input(f_noorb.case_dir; orbital_order = :abacus_native)
        @test in_noorb.parameters.orbital_order == :abacus_native
        @test in_noorb.parameters.abacus_real_sh_sign_transform_applied == false

        # 6) Multi-OUT.* directory fails without explicit hr_file and succeeds with explicit hr_file.
        mkpath(joinpath(f1.case_dir, "OUT.second"))
        cp(
            joinpath(f1.out_dir, "data-HR-sparse_SPIN0.csr"),
            joinpath(f1.case_dir, "OUT.second", "data-HR-sparse_SPIN0.csr"),
        )
        @test_throws ArgumentError IOm.read_abacus_localized_input(f1.case_dir)
        in_multi = IOm.read_abacus_localized_input(
            f1.case_dir;
            hr_file = joinpath(f1.out_dir, "data-HR-sparse_SPIN0.csr"),
        )
        @test maximum(abs, in_multi.model.hamiltonian_r .- in_can.model.hamiltonian_r) == 0.0
    end
end

@testset "ABACUS TOML frontend, lossless effective_config roundtrip, and template CLI" begin
    mktempdir() do root
        f1 = _make_synthetic_abacus_fixture(joinpath(root, "ab_s1"); nspin = 1, include_rr = true)
        f1_hs = _make_synthetic_abacus_fixture(
            joinpath(root, "ab_s1_hs");
            nspin = 1,
            include_rr = false,
        )
        f2 = _make_synthetic_abacus_fixture(joinpath(root, "ab_s2"); nspin = 2, include_rr = true)
        f4 = _make_synthetic_abacus_fixture(joinpath(root, "ab_s4"); nspin = 4, include_rr = true)

        # list_tasks parity with openmx nonorthogonal allowlist.
        @test list_tasks(; source = "abacus") == list_tasks(; source = "openmx")
        @test list_tasks(; sampling = "k_path", source = "abacus") ==
              list_tasks(; sampling = "k_path", source = "openmx")

        # TOML [model] source = "abacus" Band + effective_config.toml lossless 0.0 roundtrip.
        toml_s1 = joinpath(root, "s1_band.toml")
        write(
            toml_s1,
            """
            [model]
            source = "abacus"
            model_dir = "ab_s1"

            [response]
            fermi_energy_ev = 0.0

            [response.sampling]
            kind = "k_path"
            kpoints_per_segment = 5

            [response.sampling.nodes]
            label = ["G", "X"]
            fractional_coordinates = [[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]]

            [response.execution]
            fourier_backend = "direct"

            [response.tasks.band]
            kind = "band_structure"

            [output]
            output_root = "res_s1"
            progress_enabled = false
            """,
        )
        res1 = read_task_input(toml_s1)
        @test res1.metadata["status"] == "CONFIG_VALIDATED"
        @test res1.metadata["native_file_loader"] == "read_abacus_localized_input"
        @test res1.effective["output"]["system_name"] == "ab_s1"
        rec_dir = joinpath(root, "records_s1")
        write_task_input_resolution(res1, rec_dir)
        eff_path = joinpath(rec_dir, "effective_config.toml")
        @test isfile(eff_path)
        replayed = read_task_input(eff_path)
        @test replayed.metadata["status"] == "CONFIG_VALIDATED"
        @test maximum(
            abs,
            replayed.config.model.model.hamiltonian_r .- res1.config.model.model.hamiltonian_r,
        ) == 0.0
        @test maximum(
            abs,
            replayed.config.model.model.overlap_r .- res1.config.model.model.overlap_r,
        ) == 0.0
        @test maximum(
            abs,
            replayed.config.model.model.position_r .- res1.config.model.model.position_r,
        ) == 0.0

        # H/S-only ABACUS TOML: Band passes + roundtrips, shift_current fails fast!
        toml_hs_band = joinpath(root, "hs_band.toml")
        write(
            toml_hs_band,
            replace(
                read(toml_s1, String),
                "\"ab_s1\"" => "\"ab_s1_hs\"",
                "\"res_s1\"" => "\"res_hs\"",
            ),
        )
        res_hs = read_task_input(toml_hs_band)
        @test res_hs.metadata["status"] == "CONFIG_VALIDATED"
        @test res_hs.config.model.model.position_r === nothing
        @test !haskey(res_hs.effective["model"], "rr_file")
        rec_hs = joinpath(root, "records_hs")
        write_task_input_resolution(res_hs, rec_hs)
        replayed_hs = read_task_input(joinpath(rec_hs, "effective_config.toml"))
        @test replayed_hs.metadata["status"] == "CONFIG_VALIDATED"
        @test replayed_hs.config.model.model.position_r === nothing
        @test maximum(
            abs,
            replayed_hs.config.model.model.hamiltonian_r .- res_hs.config.model.model.hamiltonian_r,
        ) == 0.0

        toml_hs_sc = joinpath(root, "hs_sc.toml")
        write(
            toml_hs_sc,
            """
            [model]
            source = "abacus"
            model_dir = "ab_s1_hs"

            [response]
            fermi_energy_ev = 0.0
            temperature_k = 300.0
            photon_energies_ev = [1.0]

            [response.sampling]
            kind = "bz_mesh"
            k_mesh = [2, 1, 1]
            spatial_dimension = 3

            [response.execution]
            fourier_backend = "direct"

            [response.tasks.sc]
            kind = "shift_current"
            """,
        )
        @test_throws ArgumentError read_task_input(toml_hs_sc)

        # Spinful nspin = 2 and nspin = 4 remain PENDING until magnetic_state & spin_orbit_coupling are supplied.
        for (tag, dir_name, mag, soc) in
            (("s2", "ab_s2", "collinear", false), ("s4", "ab_s4", "noncollinear", true))
            p_pending = joinpath(root, "$(tag)_pending.toml")
            write(p_pending, replace(read(toml_s1, String), "\"ab_s1\"" => "\"$(dir_name)\""))
            res_p = read_task_input(p_pending)
            @test res_p.metadata["status"] == "PENDING_REQUIRED_INPUT"
            @test "model.magnetic_state" in res_p.pending
            @test "model.spin_orbit_coupling" in res_p.pending

            p_ready = joinpath(root, "$(tag)_ready.toml")
            write(
                p_ready,
                replace(
                    read(p_pending, String),
                    "model_dir = \"$(dir_name)\"" => "model_dir = \"$(dir_name)\"\nmagnetic_state = \"$(mag)\"\nspin_orbit_coupling = $(soc)",
                ),
            )
            res_r = read_task_input(p_ready)
            @test res_r.metadata["status"] == "CONFIG_VALIDATED"
            rec_r = joinpath(root, "records_$(tag)")
            write_task_input_resolution(res_r, rec_r)
            replayed_r = read_task_input(joinpath(rec_r, "effective_config.toml"))
            @test replayed_r.metadata["status"] == "CONFIG_VALIDATED"
            @test maximum(
                abs,
                replayed_r.config.model.model.hamiltonian_r .-
                res_r.config.model.model.hamiltonian_r,
            ) == 0.0
        end

        # Template CLI / init_template with --source abacus and --from-model (dir, STRU, HR CSR, H/S-only).
        tpl_src = joinpath(root, "tpl_abacus.toml")
        init_template(tpl_src; tasks = "shift_current", source = "abacus")
        txt_src = read(tpl_src, String)
        @test occursin("source = \"abacus\"", txt_src)
        @test !occursin("Wannier90", txt_src)
        @test_throws ArgumentError init_template(
            joinpath(root, "tpl_sym.toml");
            tasks = "shift_current",
            source = "abacus",
            symmetry = "reduced",
        )

        # --from-model pointing to ABACUS directory allows creating job.toml inside that directory.
        in_dir_tpl = joinpath(f1.case_dir, "job.toml")
        init_template(in_dir_tpl; tasks = "shift_current", from_model = f1.case_dir)
        @test isfile(in_dir_tpl)
        @test occursin("source = \"abacus\"", read(in_dir_tpl, String))
        @test occursin("orbital_order = \"canonical_real_sh\"", read(in_dir_tpl, String))

        # --from-model unconditionally refuses overwriting STRU, HR, SR, rR, .orb, or the dir itself even with overwrite=true!
        stru_before = read(joinpath(f1.case_dir, "STRU"))
        hr_before = read(joinpath(f1.out_dir, "data-HR-sparse_SPIN0.csr"))
        orb_before = read(joinpath(f1.case_dir, "X.orb"))
        for protected in (
            f1.case_dir,
            joinpath(f1.case_dir, "STRU"),
            joinpath(f1.out_dir, "data-HR-sparse_SPIN0.csr"),
            joinpath(f1.out_dir, "data-SR-sparse_SPIN0.csr"),
            joinpath(f1.out_dir, "data-rR-sparse.csr"),
            joinpath(f1.case_dir, "X.orb"),
        )
            @test_throws ArgumentError init_template(
                protected;
                overwrite = true,
                tasks = "band_structure",
                from_model = f1.case_dir,
            )
        end
        @test read(joinpath(f1.case_dir, "STRU")) == stru_before
        @test read(joinpath(f1.out_dir, "data-HR-sparse_SPIN0.csr")) == hr_before
        @test read(joinpath(f1.case_dir, "X.orb")) == orb_before

        # Symlink alias protection on ABACUS directory.
        link_dir = joinpath(root, "ab_s1_link")
        symlink(f1.case_dir, link_dir)
        @test_throws ArgumentError init_template(
            joinpath(link_dir, "STRU");
            overwrite = true,
            tasks = "band_structure",
            from_model = f1.case_dir,
        )
        @test read(joinpath(f1.case_dir, "STRU")) == stru_before

        # --from-model on H/S-only ABACUS admits band_structure and rejects shift_current.
        tpl_hs = joinpath(root, "tpl_hs_band.toml")
        init_template(tpl_hs; tasks = "band_structure", from_model = f1_hs.case_dir)
        @test occursin("operator_scope = \"hamiltonian_overlap\"", read(tpl_hs, String))
        @test_throws ArgumentError init_template(
            joinpath(root, "tpl_hs_sc.toml");
            tasks = "shift_current",
            from_model = f1_hs.case_dir,
        )

        # --from-model on spinful nspin = 2 leaves magnetic_state/spin_orbit_coupling commented (pending).
        tpl_s2 = joinpath(root, "tpl_s2.toml")
        init_template(tpl_s2; tasks = "band_structure", from_model = f2.case_dir)
        txt_s2 = read(tpl_s2, String)
        @test occursin("nspin = 2", txt_s2)
        @test occursin("# magnetic_state", txt_s2)
        @test occursin("# spin_orbit_coupling", txt_s2)

        # --from-model on direct STRU and direct HR CSR files.
        tpl_stru = joinpath(root, "tpl_from_stru.toml")
        init_template(
            tpl_stru;
            tasks = "band_structure",
            from_model = joinpath(f1.case_dir, "STRU"),
        )
        @test occursin("stru_file =", read(tpl_stru, String))
        tpl_hr = joinpath(root, "tpl_from_hr.toml")
        init_template(
            tpl_hr;
            tasks = "band_structure",
            from_model = joinpath(f1.out_dir, "data-HR-sparse_SPIN0.csr"),
        )
        @test occursin("hr_file =", read(tpl_hr, String))

        # P2-07: Generated templates contain zero forbidden third-party software names in prose/comments.
        for tpl_file in (tpl_src, in_dir_tpl, tpl_hs, tpl_s2, tpl_stru, tpl_hr)
            txt = read(tpl_file, String)
            for forbidden in ("Wannier90", "OpenMX", "ABACUS", "JSON3", "HCubature")
                @test !occursin(forbidden, txt)
            end
        end

        # P2-03: list_tasks(source="abacus") reports hamiltonian-only (no position) for Band,
        # whereas source="wannier" retains hamiltonian + position.
        ab_kpath = list_tasks(; sampling = "k_path", source = "abacus")
        @test only(ab_kpath).required_operators == ["hamiltonian"]
        wan_kpath = list_tasks(; sampling = "k_path", source = "wannier")
        @test only(wan_kpath).required_operators == ["hamiltonian", "position"]

        # P2-05: source="abacus" populates metadata["native_representation"].
        @test haskey(res1.metadata, "native_representation")
        @test res1.metadata["native_representation"] !== nothing

        # P2-04: Invalid scalar/enum/budget settings fail fast even when model_dir/hr_file is omitted.
        for (tag, bad_model) in (
            ("bad_nspin", "nspin = 3"),
            ("bad_budget", "max_model_bytes = -10"),
            ("bad_order", "orbital_order = \"invalid\""),
            ("bad_scope_rr", "operator_scope = \"hamiltonian_overlap\"\nrr_file = \"dummy.csr\""),
        )
            bad_toml = joinpath(root, "$(tag).toml")
            write(
                bad_toml,
                """
                [model]
                source = "abacus"
                $(bad_model)

                [response]
                fermi_energy_ev = 0.0

                [response.sampling]
                kind = "k_path"

                [response.sampling.nodes]
                label = ["G", "X"]
                fractional_coordinates = [[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]]

                [response.execution]
                fourier_backend = "direct"

                [response.tasks.band]
                kind = "band_structure"
                """,
            )
            @test_throws ArgumentError read_task_input(bad_toml)
        end

        # P2-06: Omitting output.output_root pins resolved output_root in effective_config.toml across cwd changes.
        toml_no_out = joinpath(root, "no_output_root.toml")
        write(
            toml_no_out,
            """
            [model]
            source = "abacus"
            model_dir = "ab_s1"

            [response]
            fermi_energy_ev = 0.0

            [response.sampling]
            kind = "k_path"
            kpoints_per_segment = 5

            [response.sampling.nodes]
            label = ["G", "X"]
            fractional_coordinates = [[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]]

            [response.execution]
            fourier_backend = "direct"

            [response.tasks.band]
            kind = "band_structure"
            """,
        )
        res_no_out = read_task_input(toml_no_out)
        @test res_no_out.metadata["status"] == "CONFIG_VALIDATED"
        @test haskey(res_no_out.effective["output"], "output_root")
        rec_no_out = joinpath(root, "records_no_out")
        write_task_input_resolution(res_no_out, rec_no_out)
        other_cwd = joinpath(root, "other_cwd")
        mkpath(other_cwd)
        replayed_cwd = cd(other_cwd) do
            read_task_input(joinpath(rec_no_out, "effective_config.toml"))
        end
        @test replayed_cwd.effective["output"]["output_root"] ==
              res_no_out.effective["output"]["output_root"]
    end
end

@testset "Wave 2 Codex audit regressions (P1-01..P1-09, P2-01..P2-09)" begin
    # P1-01 & P2-01: Signed permutation validation, non-identity transform with nonzero centers, and view inputs.
    lat = Matrix{Float64}(I, 3, 3) .* 5.0
    rvecs = Int[0; 0; 0;;]
    H_mat = reshape(
        ComplexF64[
            -1.0 0.1 0.2 0.3
            0.1 0.5 0.05 0.15
            0.2 0.05 0.8 0.25
            0.3 0.15 0.25 1.2
        ],
        4,
        4,
        1,
    )
    S_mat = reshape(Matrix{ComplexF64}(I, 4, 4), 4, 4, 1)
    r_mat = zeros(ComplexF64, 4, 4, 3, 1)
    r_mat[1, 3, 1, 1] = 0.4
    r_mat[3, 1, 1, 1] = 0.4
    centers_4 = Float64[0.1 0.2 0.3 0.4; 0.0 0.5 1.0 1.5; -0.2 0.0 0.2 0.4]
    for (bad_perm, bad_signs) in (
        ([0, 1, 2, 3], [1.0, 1.0, 1.0, 1.0]),
        ([1, 1, 2, 3], [1.0, 1.0, 1.0, 1.0]),
        ([1, 2, 3, 5], [1.0, 1.0, 1.0, 1.0]),
        ([1, 2, 3, 4], [1.0, 2.0, 1.0, 1.0]),
        ([1, 2, 3, 4], [1.0, 0.0, 1.0, 1.0]),
    )
        @test_throws ArgumentError IOm.normalize_localized_nao_input(;
            lattice_angstrom = lat,
            r_vectors = rvecs,
            hamiltonian_ev = H_mat,
            overlap_r = S_mat,
            position_angstrom = r_mat,
            orbital_centers_cartesian = centers_4,
            orbital_transform = (bad_perm, bad_signs),
        )
    end
    perm_ni = [3, 1, 4, 2]
    signs_ni = [1.0, -1.0, 1.0, -1.0]
    in_view = IOm.normalize_localized_nao_input(;
        lattice_angstrom = lat,
        r_vectors = rvecs,
        hamiltonian_ev = view(H_mat, :, :, :),
        overlap_r = view(S_mat, :, :, :),
        position_angstrom = view(r_mat, :, :, :, :),
        orbital_centers_cartesian = view(centers_4, :, :),
        orbital_transform = (perm_ni, signs_ni),
    )
    U_ni = zeros(Float64, 4, 4)
    for i in 1:4
        U_ni[i, perm_ni[i]] = signs_ni[i]
    end
    @test in_view.model.hamiltonian_r[:, :, 1] ≈ U_ni * H_mat[:, :, 1] * U_ni'
    @test in_view.model.position_r[:, :, 1, 1] ≈ U_ni * r_mat[:, :, 1, 1] * U_ni'
    @test in_view.model.orbital_centers_cartesian == centers_4[:, perm_ni]

    mktempdir() do root
        # P1-02: INPUT file is protected against overwrite (direct path and symlink).
        f_inp = _make_synthetic_abacus_fixture(
            joinpath(root, "case_inp");
            nspin = 1,
            orbital_subdir = "orbs",
        )
        inp_file = joinpath(f_inp.case_dir, "INPUT")
        inp_bytes = read(inp_file)
        @test_throws ArgumentError init_template(
            inp_file;
            overwrite = true,
            tasks = "band_structure",
            from_model = f_inp.case_dir,
        )
        inp_link = joinpath(root, "INPUT_link")
        symlink(inp_file, inp_link)
        @test_throws ArgumentError init_template(
            inp_link;
            overwrite = true,
            tasks = "band_structure",
            from_model = f_inp.case_dir,
        )
        @test read(inp_file) == inp_bytes

        # P1-03 & P2-09: CSR operator role mismatch, STEP mismatch, file aliasing, and contradictory headers
        # tested inside complete valid case directories while asserting exact failure reasons.
        sr_path = joinpath(f_inp.out_dir, "data-SR-sparse_SPIN0.csr")
        hr_path = joinpath(f_inp.out_dir, "data-HR-sparse_SPIN0.csr")
        rr_path = joinpath(f_inp.out_dir, "data-rR-sparse.csr")

        f_disg_hr = _make_synthetic_abacus_fixture(joinpath(root, "case_disguised_hr"); nspin = 1)
        cp(
            joinpath(f_disg_hr.out_dir, "data-SR-sparse_SPIN0.csr"),
            joinpath(f_disg_hr.out_dir, "data-HR-sparse_SPIN0.csr");
            force = true,
        )
        err_hr_role = try
            IOm.read_abacus_localized_input(f_disg_hr.case_dir)
            nothing
        catch e
            e
        end
        @test err_hr_role isa ArgumentError &&
              occursin("CSR operator role mismatch", err_hr_role.msg)

        # Pass H-tagged CSR as sr_file -> role mismatch!
        h_copy = joinpath(root, "disguised_sr.csr")
        cp(hr_path, h_copy)
        err_sr_role = try
            IOm.read_abacus_localized_input(f_inp.case_dir; sr_file = h_copy)
            nothing
        catch e
            e
        end
        @test err_sr_role isa ArgumentError &&
              occursin("CSR operator role mismatch", err_sr_role.msg)

        # File aliasing hr_file == sr_file (and symlink alias).
        err_alias = try
            IOm.read_abacus_localized_input(f_inp.case_dir; sr_file = hr_path)
            nothing
        catch e
            e
        end
        @test err_alias isa ArgumentError && occursin("must not alias", err_alias.msg)
        hr_sym = joinpath(root, "hr_alias.csr")
        symlink(hr_path, hr_sym)
        @test_throws ArgumentError IOm.read_abacus_localized_input(f_inp.case_dir; sr_file = hr_sym)

        # STEP mismatch in SR and rR.
        sr_step1 = joinpath(root, "sr_step1.csr")
        write(sr_step1, replace(read(sr_path, String), "STEP: 0" => "STEP: 1"; count = 1))
        err_sr_step = try
            IOm.read_abacus_localized_input(f_inp.case_dir; sr_file = sr_step1)
            nothing
        catch e
            e
        end
        @test err_sr_step isa ArgumentError && occursin("STEP mismatch", err_sr_step.msg)
        rr_step1 = joinpath(root, "rr_step1.csr")
        write(rr_step1, replace(read(rr_path, String), "STEP: 0" => "STEP: 1"; count = 1))
        err_rr_step = try
            IOm.read_abacus_localized_input(f_inp.case_dir; rr_file = rr_step1)
            nothing
        catch e
            e
        end
        @test err_rr_step isa ArgumentError && occursin("STEP mismatch", err_rr_step.msg)

        # Inconsistent dim/nr role tags in header inside a complete valid case directory.
        f_bad_hdr = _make_synthetic_abacus_fixture(joinpath(root, "case_bad_hdr"); nspin = 1)
        bad_hdr_path = joinpath(f_bad_hdr.out_dir, "data-HR-sparse_SPIN0.csr")
        write(
            bad_hdr_path,
            replace(
                read(bad_hdr_path, String),
                "Matrix number of H(R):" => "Matrix number of S(R):";
                count = 1,
            ),
        )
        err_bad_hdr = try
            IOm.read_abacus_localized_input(f_bad_hdr.case_dir)
            nothing
        catch e
            e
        end
        @test err_bad_hdr isa ArgumentError &&
              occursin("inconsistent CSR operator tags", err_bad_hdr.msg)

        # P1-04: Explicit hr_file forbids cross-case mixing (case A + B/OUT.B HR with identical dim & different lattice);
        # multi-OUT inside same case succeeds and effective_config.toml replays full H/S/r/lattice/centers/aux provenance.
        case_a_sep =
            _make_synthetic_abacus_fixture(joinpath(root, "sep_case_A"); nspin = 1, suffix = "A")
        case_b_sep =
            _make_synthetic_abacus_fixture(joinpath(root, "sep_case_B"); nspin = 1, suffix = "B")
        write(
            joinpath(case_b_sep.case_dir, "STRU"),
            replace(read(joinpath(case_b_sep.case_dir, "STRU"), String), "6.0" => "7.5"; count = 1),
        )
        err_xcase = try
            IOm.read_abacus_localized_input(
                case_a_sep.case_dir;
                hr_file = joinpath(case_b_sep.out_dir, "data-HR-sparse_SPIN0.csr"),
            )
            nothing
        catch e
            e
        end
        @test err_xcase isa ArgumentError &&
              occursin("does not belong to explicit hr_file case", err_xcase.msg)

        multi_root = joinpath(root, "multi_out_case")
        f_a = _make_synthetic_abacus_fixture(multi_root; nspin = 2, suffix = "A")
        f_b = _make_synthetic_abacus_fixture(multi_root; nspin = 1, suffix = "B")
        # Passing OUT.A (contains its own HR) with hr_file in OUT.B must fail!
        @test_throws ArgumentError IOm.read_abacus_localized_input(
            f_a.out_dir;
            hr_file = joinpath(f_b.out_dir, "data-HR-sparse_SPIN0.csr"),
        )
        # Passing case_dir (no root HR) with hr_file in OUT.B selects OUT.B companions (nspin=1, ignores OUT.A's SPIN1).
        in_outb = IOm.read_abacus_localized_input(
            multi_root;
            hr_file = joinpath(f_b.out_dir, "data-HR-sparse_SPIN0.csr"),
        )
        @test in_outb.parameters.nspin == 1
        # Root HR coexisting with OUT.B: TOML with explicit OUT.B hr_file omits conflicting model_dir and replays cleanly!
        cp(
            joinpath(f_a.out_dir, "data-HR-sparse_SPIN0.csr"),
            joinpath(multi_root, "data-HR-sparse_SPIN0.csr"),
        )
        cp(
            joinpath(f_a.out_dir, "data-HR-sparse_SPIN1.csr"),
            joinpath(multi_root, "data-HR-sparse_SPIN1.csr"),
        )
        toml_outb = joinpath(root, "multi_outb.toml")
        write(
            toml_outb,
            """
            [model]
            source = "abacus"
            hr_file = "multi_out_case/OUT.B/data-HR-sparse_SPIN0.csr"
            stru_file = "multi_out_case/STRU"

            [response]
            fermi_energy_ev = 0.0

            [response.sampling]
            kind = "k_path"
            kpoints_per_segment = 5

            [response.sampling.nodes]
            label = ["G", "X"]
            fractional_coordinates = [[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]]

            [response.execution]
            fourier_backend = "direct"

            [response.tasks.band]
            kind = "band_structure"

            [output]
            output_root = "res_multi_outb"
            progress_enabled = false
            """,
        )
        res_outb = read_task_input(toml_outb)
        @test res_outb.metadata["status"] == "CONFIG_VALIDATED"
        @test !haskey(res_outb.effective["model"], "model_dir")
        rec_outb = joinpath(root, "records_multi_outb")
        write_task_input_resolution(res_outb, rec_outb)
        replayed_outb = read_task_input(joinpath(rec_outb, "effective_config.toml"))
        @test replayed_outb.metadata["status"] == "CONFIG_VALIDATED"
        @test replayed_outb.config.model.parameters.nspin == 1
        @test maximum(
            abs,
            replayed_outb.config.model.model.hamiltonian_r .-
            res_outb.config.model.model.hamiltonian_r,
        ) == 0.0
        @test maximum(
            abs,
            replayed_outb.config.model.model.overlap_r .- res_outb.config.model.model.overlap_r,
        ) == 0.0
        @test maximum(
            abs,
            replayed_outb.config.model.model.position_r .- res_outb.config.model.model.position_r,
        ) == 0.0
        @test replayed_outb.config.model.model.lattice == res_outb.config.model.model.lattice
        @test replayed_outb.config.model.model.orbital_centers_cartesian ==
              res_outb.config.model.model.orbital_centers_cartesian
        @test replayed_outb.config.model.parameters.auxiliary_source_files ==
              res_outb.config.model.parameters.auxiliary_source_files
        @test replayed_outb.config.model.parameters.auxiliary_file_identities ==
              res_outb.config.model.parameters.auxiliary_file_identities

        # P1-05: Dual INPUT conflict rejection, OUT.*/INPUT nspin=2 missing SPIN1 rejection,
        # and consistent INPUT auxiliary source identity across initial load & effective_config.toml replay.
        f_miss_s1 = _make_synthetic_abacus_fixture(joinpath(root, "case_miss_spin1"); nspin = 1)
        write(joinpath(f_miss_s1.case_dir, "INPUT"), "INPUT_PARAMETERS\nnspin 2\n")
        @test_throws ArgumentError IOm.read_abacus_localized_input(f_miss_s1.case_dir)

        # Dual INPUT: case/INPUT declares nspin 1 while OUT.*/INPUT declares nspin 2 -> conflict rejected!
        f_dual_inp = _make_synthetic_abacus_fixture(joinpath(root, "case_dual_input"); nspin = 1)
        write(joinpath(f_dual_inp.case_dir, "INPUT"), "INPUT_PARAMETERS\nnspin 1\n")
        write(joinpath(f_dual_inp.out_dir, "INPUT"), "INPUT_PARAMETERS\nnspin 2\n")
        err_dual = try
            IOm.read_abacus_localized_input(f_dual_inp.case_dir)
            nothing
        catch e
            e
        end
        @test err_dual isa ArgumentError && occursin("conflicting nspin declarations", err_dual.msg)

        # case/INPUT omits nspin while OUT.*/INPUT declares nspin 2 and SPIN1 is missing -> rejected!
        write(joinpath(f_dual_inp.case_dir, "INPUT"), "INPUT_PARAMETERS\nsuffix synth\n")
        err_out_nspin2 = try
            IOm.read_abacus_localized_input(f_dual_inp.case_dir)
            nothing
        catch e
            e
        end
        @test err_out_nspin2 isa ArgumentError &&
              occursin("refusing to downgrade", err_out_nspin2.msg)

        # Root INPUT + OUT.*/STRU (no root STRU): replay preserves identical INPUT auxiliary source identity!
        f_out_stru = _make_synthetic_abacus_fixture(joinpath(root, "case_out_stru"); nspin = 1)
        write(joinpath(f_out_stru.case_dir, "INPUT"), "INPUT_PARAMETERS\nnspin 1\n")
        mv(joinpath(f_out_stru.case_dir, "STRU"), joinpath(f_out_stru.out_dir, "STRU"))
        toml_out_stru = joinpath(root, "out_stru.toml")
        write(
            toml_out_stru,
            """
            [model]
            source = "abacus"
            model_dir = "case_out_stru"

            [response]
            fermi_energy_ev = 0.0

            [response.sampling]
            kind = "k_path"
            kpoints_per_segment = 5

            [response.sampling.nodes]
            label = ["G", "X"]
            fractional_coordinates = [[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]]

            [response.execution]
            fourier_backend = "direct"

            [response.tasks.band]
            kind = "band_structure"

            [output]
            output_root = "res_out_stru"
            progress_enabled = false
            """,
        )
        res_os = read_task_input(toml_out_stru)
        @test haskey(res_os.config.model.parameters.auxiliary_source_files, "input")
        rec_os = joinpath(root, "records_out_stru")
        write_task_input_resolution(res_os, rec_os)
        replayed_os = read_task_input(joinpath(rec_os, "effective_config.toml"))
        @test replayed_os.config.model.parameters.auxiliary_source_files ==
              res_os.config.model.parameters.auxiliary_source_files
        @test replayed_os.config.model.parameters.auxiliary_file_identities ==
              res_os.config.model.parameters.auxiliary_file_identities

        f_conflict_s2 =
            _make_synthetic_abacus_fixture(joinpath(root, "case_conflict_nspin"); nspin = 2)
        write(joinpath(f_conflict_s2.case_dir, "INPUT"), "INPUT_PARAMETERS\nnspin 1\n")
        @test_throws ArgumentError IOm.read_abacus_localized_input(
            f_conflict_s2.case_dir;
            magnetic_state = :collinear,
            spin_orbit_coupling = false,
        )

        # P1-06 & P2-09: Heterogeneous 2-species STRU (reversed ATOMIC_POSITIONS, nonzero centers, all 4 coord modes, swapped .orb rejected).
        het_dir = joinpath(root, "het_2species")
        mkpath(joinpath(het_dir, "OUT.het"))
        write(
            joinpath(het_dir, "Ga.orb"),
            "Element Ga\nLmax 1\nNumber of Sorbital--> 1\nNumber of Porbital--> 1\nSUMMARY END\n",
        )
        write(
            joinpath(het_dir, "As.orb"),
            "Element As\nLmax 0\nNumber of Sorbital--> 1\nSUMMARY END\n",
        )
        H5 = reshape(Diagonal(ComplexF64[-0.5, 0.1, 0.2, 0.3, 0.6]), 5, 5)
        S5 = Matrix{ComplexF64}(I, 5, 5)
        _write_abacus_hs_csr(
            joinpath(het_dir, "OUT.het", "data-HR-sparse_SPIN0.csr"),
            "H",
            [((0, 0, 0), Matrix(H5))],
        )
        _write_abacus_hs_csr(
            joinpath(het_dir, "OUT.het", "data-SR-sparse_SPIN0.csr"),
            "S",
            [((0, 0, 0), S5)],
        )
        lat0_het = 8.0
        b2a = IOm.localized_unit_factors(:abacus_native).length_to_angstrom
        # Ga at Direct (0.1, 0.2, 0.3), As at Direct (0.5, 0.6, 0.7), listed REVERSED (As before Ga) in ATOMIC_POSITIONS!
        ga_frac = [0.1, 0.2, 0.3]
        as_frac = [0.5, 0.6, 0.7]
        ga_bohr = ga_frac .* lat0_het
        as_bohr = as_frac .* lat0_het
        coord_specs = (
            ("Direct", as_frac, ga_frac),
            ("Cartesian", as_frac, ga_frac),
            ("Cartesian_au", as_bohr, ga_bohr),
            ("Cartesian_angstrom", as_bohr .* b2a, ga_bohr .* b2a),
        )
        ref_centers = nothing
        for (mode, as_c, ga_c) in coord_specs
            stru_p = joinpath(het_dir, "STRU_$(mode)")
            write(
                stru_p,
                """
                ATOMIC_SPECIES
                Ga1 69.7 Ga.orb
                As 74.9 As.orb

                NUMERICAL_ORBITAL
                Ga.orb
                As.orb

                LATTICE_CONSTANT
                $(lat0_het)

                LATTICE_VECTORS
                1.0 0.0 0.0
                0.0 1.0 0.0
                0.0 0.0 1.0

                ATOMIC_POSITIONS
                $(mode)
                As
                0.0
                1
                $(as_c[1]) $(as_c[2]) $(as_c[3]) 0 0 0
                Ga1
                0.0
                1
                $(ga_c[1]) $(ga_c[2]) $(ga_c[3]) 0 0 0
                """,
            )
            in_m = IOm.read_abacus_localized_input(het_dir; stru_file = stru_p)
            @test in_m.parameters.atom_labels == ["Ga1", "As"]
            @test in_m.parameters.orbital_counts == [4, 1]
            # Orbitals 1..4 must carry Ga's position, orbital 5 must carry As's position!
            @test in_m.model.orbital_centers_cartesian[:, 1] ≈ ga_bohr .* b2a atol = 1e-12
            @test in_m.model.orbital_centers_cartesian[:, 5] ≈ as_bohr .* b2a atol = 1e-12
            if ref_centers === nothing
                ref_centers = in_m.model.orbital_centers_cartesian
            else
                @test in_m.model.orbital_centers_cartesian ≈ ref_centers atol = 1e-12
            end
        end
        # Swapping Ga.orb and As.orb fails Element-vs-species check even though total dim could match!
        @test_throws ArgumentError IOm.read_abacus_localized_input(
            het_dir;
            stru_file = joinpath(het_dir, "STRU_Direct"),
            orbital_files = [joinpath(het_dir, "As.orb"), joinpath(het_dir, "Ga.orb")],
        )

        # P1-07: .orb resolved via symlink and POSIX symlink/.. without lexical folding.
        f_orb_sym = _make_synthetic_abacus_fixture(
            joinpath(root, "case_orb_sym");
            nspin = 1,
            include_orb = false,
        )
        real_orb_root = joinpath(root, "real_orb_root")
        real_orb_sub = joinpath(real_orb_root, "sub")
        mkpath(real_orb_sub)
        write(
            joinpath(real_orb_root, "X.orb"),
            "Element X\nLmax 1\nNumber of Sorbital--> 1\nNumber of Porbital--> 1\nSUMMARY END\n",
        )
        # Put a decoy wrong-Element X.orb in case_orb_sym/ so lexical folding of link_sub/../X.orb would fail!
        write(
            joinpath(f_orb_sym.case_dir, "X.orb"),
            "Element WrongEl\nLmax 1\nNumber of Sorbital--> 1\nNumber of Porbital--> 1\nSUMMARY END\n",
        )
        symlink(real_orb_sub, joinpath(f_orb_sym.case_dir, "link_sub"))
        in_orb_sym = IOm.read_abacus_localized_input(
            f_orb_sym.case_dir;
            orbital_files = [joinpath(f_orb_sym.case_dir, "link_sub", "..", "X.orb")],
        )
        @test in_orb_sym.parameters.abacus_real_sh_sign_transform_applied == true

        # P1-08: Post-import modification of auxiliary files triggers NATIVE_SOURCE_FILE_IDENTITY_MISMATCH.
        f_aux = _make_synthetic_abacus_fixture(
            joinpath(root, "case_aux_toctou");
            nspin = 1,
            orbital_subdir = "orbs",
        )
        in_aux = IOm.read_abacus_localized_input(f_aux.case_dir)
        @test IOm.native_source_file_identity(in_aux) isa String
        # Touch/append newline to SR after import -> must trigger mismatch!
        open(joinpath(f_aux.out_dir, "data-SR-sparse_SPIN0.csr"), "a") do io
            write(io, "\n")
        end
        @test_throws ArgumentError IOm.native_source_file_identity(in_aux)
        @test_throws ArgumentError IOm.write_native_model_definition(IOBuffer(), in_aux)

        # P1-09 & P2-02 & P2-09: Stage-accurate joint peak-memory budget (strictly above every single CSR block
        # and covering projection work h_pair/s_pair/r_mid), bounded first-token probe, and strict .orb header checks.
        f_bud = _make_synthetic_abacus_fixture(joinpath(root, "case_budget"); nspin = 1)
        # Single CSR dense sizes for dim=4, nr=3: H=768 B, S=768 B, rR=2304 B.
        # Temp CSR = 5*768 = 3840 B; dense (retain_raw=false, abacus_native => 2 copies * 5 ops * 768) = 7680 B;
        # proj_work (h_pair, s_pair, r_mid) = 3 * 256 = 768 B => total = 12288 B.
        single_rr_bytes = 4 * 4 * 3 * 3 * sizeof(ComplexF64)
        no_proj_bytes = (5 * 768) + (2 * 5 * 768) # 11520 B (excludes 768 B projection work)
        full_peak_bytes = no_proj_bytes + 3 * 4 * 4 * sizeof(ComplexF64) # 12288 B
        @test single_rr_bytes < 4096 < no_proj_bytes < (no_proj_bytes + 256) < full_peak_bytes
        for tight_budget in (4096, no_proj_bytes + 256)
            err_bud = try
                IOm.read_abacus_localized_input(
                    f_bud.case_dir;
                    orbital_order = :abacus_native,
                    retain_raw = false,
                    max_model_bytes = tight_budget,
                )
                nothing
            catch e
                e
            end
            @test err_bud isa ArgumentError &&
                  occursin("exceeds declared model budget", err_bud.msg)
        end
        in_bud_ok = IOm.read_abacus_localized_input(
            f_bud.case_dir;
            orbital_order = :abacus_native,
            retain_raw = false,
            max_model_bytes = full_peak_bytes,
        )
        @test in_bud_ok.model.num_orbitals == 4
        # Bounded first-token probe rejects oversized leading whitespace/token without full-line split.
        @test_throws ArgumentError IOm._read_abacus_first_token(
            IOBuffer(repeat(" ", 5000) * "1.0\n"),
            "oversized.csr",
        )

        # P1-N01: Partial missing multi-species .orb set still unconditionally protects existing .orb files!
        part_orb_dir = joinpath(root, "partial_orb_case")
        mkpath(joinpath(part_orb_dir, "OUT.part"))
        cp(
            joinpath(het_dir, "OUT.het", "data-HR-sparse_SPIN0.csr"),
            joinpath(part_orb_dir, "OUT.part", "data-HR-sparse_SPIN0.csr"),
        )
        cp(
            joinpath(het_dir, "OUT.het", "data-SR-sparse_SPIN0.csr"),
            joinpath(part_orb_dir, "OUT.part", "data-SR-sparse_SPIN0.csr"),
        )
        cp(joinpath(het_dir, "STRU_Direct"), joinpath(part_orb_dir, "STRU"))
        cp(joinpath(het_dir, "Ga.orb"), joinpath(part_orb_dir, "Ga.orb"))
        # As.orb intentionally omitted -> template falls back to abacus_native, but Ga.orb MUST remain protected!
        ga_orb_path = joinpath(part_orb_dir, "Ga.orb")
        ga_orb_bytes = read(ga_orb_path)
        @test_throws ArgumentError init_template(
            ga_orb_path;
            overwrite = true,
            tasks = "band_structure",
            from_model = part_orb_dir,
        )
        ga_orb_link = joinpath(root, "ga_orb_link.orb")
        symlink(ga_orb_path, ga_orb_link)
        @test_throws ArgumentError init_template(
            ga_orb_link;
            overwrite = true,
            tasks = "band_structure",
            from_model = part_orb_dir,
        )
        @test read(ga_orb_path) == ga_orb_bytes

        # P1-N02: Explicit INPUT orbital_dir takes precedence over stale same-named .orb in case_dir,
        # and distinct ambiguous .orb files across stru_dir/case_dir without orbital_dir are rejected.
        f_odir_prio = _make_synthetic_abacus_fixture(
            joinpath(root, "case_orb_prio");
            nspin = 1,
            orbital_subdir = "new_basis",
        )
        # Drop a stale 1s-only X.orb in case_dir root (wrong shell count = 1 != 4); INPUT orbital_dir must win!
        write(
            joinpath(f_odir_prio.case_dir, "X.orb"),
            "Element X\nLmax 0\nNumber of Sorbital--> 1\nSUMMARY END\n",
        )
        in_prio = IOm.read_abacus_localized_input(f_odir_prio.case_dir)
        @test in_prio.parameters.auxiliary_source_files["orb_1"] ==
              realpath(joinpath(f_odir_prio.case_dir, "new_basis", "X.orb"))

        # Ambiguous distinct X.orb in OUT.* (where STRU sits) and case_dir with no orbital_dir -> rejected!
        f_orb_amb = _make_synthetic_abacus_fixture(joinpath(root, "case_orb_ambig"); nspin = 1)
        mv(joinpath(f_orb_amb.case_dir, "STRU"), joinpath(f_orb_amb.out_dir, "STRU"))
        cp(joinpath(f_orb_amb.case_dir, "X.orb"), joinpath(f_orb_amb.out_dir, "X.orb"))
        err_amb = try
            IOm.read_abacus_localized_input(f_orb_amb.case_dir)
            nothing
        catch e
            e
        end
        @test err_amb isa ArgumentError && occursin("ambiguous orbital file", err_amb.msg)
        # Explicit orbital_files retains highest precedence and overrides ambiguity cleanly.
        in_amb_override = IOm.read_abacus_localized_input(
            f_orb_amb.case_dir;
            orbital_files = [joinpath(f_orb_amb.case_dir, "X.orb")],
        )
        @test in_amb_override.model.num_orbitals == 4

        # P1-N05: Zero-based AbstractArray rejected on zero-copy retain_raw=false paths in both IO and Core.
        zb_H = _ZeroBasedArray(H_mat)
        zb_S = _ZeroBasedArray(S_mat)
        zb_r = _ZeroBasedArray(r_mat)
        @test_throws ArgumentError IOm.normalize_localized_nao_input(;
            lattice_angstrom = lat,
            r_vectors = rvecs,
            hamiltonian_ev = zb_H,
            overlap_r = S_mat,
            position_angstrom = r_mat,
            orbital_transform = nothing,
            retain_raw = false,
        )
        @test_throws ArgumentError IOm.normalize_localized_nao_input(;
            lattice_angstrom = lat,
            r_vectors = rvecs,
            hamiltonian_ev = H_mat,
            overlap_r = zb_S,
            position_angstrom = zb_r,
            orbital_transform = nothing,
            retain_raw = false,
        )
        @test_throws ArgumentError C.NonorthogonalLocalizedModel(;
            lattice = lat,
            r_vectors = rvecs,
            hamiltonian_r = zb_H,
            overlap_r = S_mat,
            position_r = r_mat,
            retain_raw = false,
        )

        # P2-07: Public unit-convention descriptions and unsupported --from-model errors contain zero third-party prose brands.
        for conv in (:legacy_openmx, :abacus_native, :codata_2018_ry_bohr)
            desc = IOm.LOCALIZED_UNIT_CONVENTIONS[conv].description
            for forbidden in ("Wannier90", "OpenMX", "ABACUS")
                @test !occursin(forbidden, desc)
            end
        end
        unknown_model = joinpath(root, "mystery.xyz")
        write(unknown_model, "dummy\n")
        err_fmt = try
            init_template(joinpath(root, "out_bad.toml"); tasks = "SC", from_model = unknown_model)
            nothing
        catch e
            e
        end
        @test err_fmt isa ArgumentError
        for forbidden in ("Wannier90", "OpenMX", "ABACUS")
            @test !occursin(forbidden, err_fmt.msg)
        end
        for (bad_tag, bad_orb_text) in (
            ("no_end", "Element X\nLmax 1\nNumber of Sorbital--> 1\nNumber of Porbital--> 1\n"),
            (
                "dup_elem",
                "Element X\nElement X\nLmax 1\nNumber of Sorbital--> 1\nNumber of Porbital--> 1\nSUMMARY END\n",
            ),
            (
                "dup_lmax",
                "Element X\nLmax 1\nLmax 1\nNumber of Sorbital--> 1\nNumber of Porbital--> 1\nSUMMARY END\n",
            ),
            (
                "dup_shell",
                "Element X\nLmax 1\nNumber of Sorbital--> 1\nNumber of Sorbital--> 1\nSUMMARY END\n",
            ),
            (
                "exceed_lmax",
                "Element X\nLmax 0\nNumber of Sorbital--> 1\nNumber of Porbital--> 1\nSUMMARY END\n",
            ),
            ("huge_shell", "Element X\nLmax 0\nNumber of Sorbital--> 999999999\nSUMMARY END\n"),
        )
            bad_orb = joinpath(root, "bad_$(bad_tag).orb")
            write(bad_orb, bad_orb_text)
            @test_throws ArgumentError IOm.read_abacus_localized_input(
                f_bud.case_dir;
                orbital_files = [bad_orb],
            )
        end

        # P2-09: Malformed CSR files (bad indptr, non-monotonic indptr, unsorted/dup col, OOB col, trailing garbage).
        bad_csr_cases = (
            (
                "bad_indptr_end",
                "STEP: 0\nMatrix Dimension of H(R): 2\nMatrix number of H(R): 1\n0 0 0 1\n1.0\n0\n0 0 2\n",
            ),
            (
                "nonmono_indptr",
                "STEP: 0\nMatrix Dimension of H(R): 2\nMatrix number of H(R): 1\n0 0 0 1\n1.0\n0\n0 2 1\n",
            ),
            (
                "unsorted_col",
                "STEP: 0\nMatrix Dimension of H(R): 2\nMatrix number of H(R): 1\n0 0 0 2\n1.0 1.0\n1 0\n0 2 2\n",
            ),
            (
                "oob_col",
                "STEP: 0\nMatrix Dimension of H(R): 2\nMatrix number of H(R): 1\n0 0 0 1\n1.0\n2\n0 1 1\n",
            ),
            (
                "trailing_garbage",
                "STEP: 0\nMatrix Dimension of H(R): 2\nMatrix number of H(R): 1\n0 0 0 1\n1.0\n0\n0 1 1\nextra\n",
            ),
        )
        for (bad_tag, csr_txt) in bad_csr_cases
            bad_p = joinpath(root, "malformed_$(bad_tag).csr")
            write(bad_p, csr_txt)
            @test_throws ArgumentError IOm._read_abacus_hs_csr(bad_p; expected_role = "H")
        end
    end
end

end
