module NativeModelSymmetryHotpathTests

using WannierNLQG, LinearAlgebra, Random, Test, JSON3, SHA, Printf

include(joinpath(@__DIR__, "support", "NativeModelSymmetryTestSupport.jl"))
using .NativeModelSymmetryTestSupport:
    _build_mm2prime_test_model,
    _build_pt_afm_test_model,
    _build_centrosym_nonmag_test_model,
    _read_dat_matrix,
    _read_sym_summary

const R = WannierNLQG.Runtime
const RR = WannierNLQG.WannierNLQGResponses.Runtime
const C = WannierNLQG.Core
const ROOT = dirname(dirname(pathof(WannierNLQG)))

@testset "Phase 3 Commit 3.2: IntegralDriver IBZ zero-alloc & Path A pool-reuse regressions" begin
    RSP = WannierNLQG.Responses
    ME = WannierNLQG.MatrixElements

    # --- 1. IntegralSymmetryReductionCache & _accumulate_integral_symmetry_state! zero-alloc + exact 0.0 parity ---
    for (qty, method_s, tensor_sz, rank_n) in (
        ("SC", "Conventional", (5, 3, 3, 3), 3),
        ("IC", "Conventional", (5, 3, 3, 3), 3),
        ("SSC", "Conventional", (5, 3, 3, 3, 3), 4),
        ("ISC", "Conventional", (5, 3, 3, 3, 3), 4),
    )
        spec = only(
            RR.validate_config(
                RR.EffectiveTaskConfig(
                    tasks = [(qty, method_s, "Integral")],
                    k_mesh = (2, 2, 2),
                    fourier_backend = "direct",
                    photon_energies = [0.5, 1.0, 1.5, 2.0, 2.5],
                    spatial_dimension = 3,
                    tensor_indices = rank_n == 4 ? (1, 1, 1, 1) : (1, 1, 1),
                ),
            ),
        )
        # Non-trivial m_z unitary symmetry operation
        mz_op = WannierNLQG.IO.ResponseSymmetryOperation(
            Int[1 0 0; 0 1 0; 0 0 -1],
            zeros(3),
            Float64[1 0 0; 0 1 0; 0 0 -1],
            false,
        )
        id_op = WannierNLQG.IO.ResponseSymmetryOperation(
            Matrix{Int}(I, 3, 3),
            zeros(3),
            Matrix{Float64}(I, 3, 3),
            false,
        )
        tplan = RR._response_tensor_symmetry_plan(
            spec.quantity,
            3,
            [id_op, mz_op];
            numerical_reduction = true,
        )
        @test tplan !== nothing
        @test tplan.accumulation_path == :selected_component_kernel_compact_coefficients
        nE = tensor_sz[1]
        n_coeff = size(tplan.basis, 2) + size(tplan.imaginary_basis, 2)
        acc = RR.IntegralTaskAccumulator(
            spec,
            String[],
            [zeros(ComplexF64, tensor_sz...)],
            zeros(ComplexF64, tensor_sz...),
            zeros(ComplexF64, tensor_sz...),
            tplan,
            [zeros(ComplexF64, nE, n_coeff)],
            zeros(ComplexF64, nE, n_coeff),
            zeros(ComplexF64, nE, n_coeff),
            [zeros(ComplexF64, tensor_sz...)],
        )
        # Repeated accessors allocate 0 bytes
        cv1 = RR.integral_symmetry_component_vectors(acc)
        @test cv1 !== nothing && !isempty(cv1)
        @test (@allocated RR.integral_symmetry_component_vectors(acc)) == 0
        if rank_n == 3
            ct3 = RR.integral_symmetry_component_tuples_3(acc)
            @test ct3 !== nothing && length(ct3) == length(cv1)
            @test (@allocated RR.integral_symmetry_component_tuples_3(acc)) == 0
            @test_throws DimensionMismatch RR.integral_symmetry_component_tuples_4(acc)
        else
            ct4 = RR.integral_symmetry_component_tuples_4(acc)
            @test ct4 !== nothing && length(ct4) == length(cv1)
            @test (@allocated RR.integral_symmetry_component_tuples_4(acc)) == 0
            @test_throws DimensionMismatch RR.integral_symmetry_component_tuples_3(acc)
        end

        # Fill scratch with deterministic complex values and compare vs naive splat contraction
        rng_c = MersenneTwister(3200 + rank_n)
        scratch = acc.scratch_data[1]
        scratch .= randn(rng_c, tensor_sz...) .+ im .* randn(rng_c, tensor_sz...)
        coeff_ref = zeros(ComplexF64, nE, n_coeff)
        comps = RSP.response_component_tuples(spec.quantity, 3)
        rcount = size(tplan.basis, 2)
        for e in 1:nE, b in 1:rcount
            val = 0.0
            for ci in tplan.raw_component_indices
                val += tplan.basis[ci, b] * real(scratch[e, comps[ci]...])
            end
            coeff_ref[e, b] += val
        end
        for e in 1:nE, b in axes(tplan.imaginary_basis, 2)
            val = 0.0
            for ci in tplan.raw_component_indices
                val += tplan.imaginary_basis[ci, b] * imag(scratch[e, comps[ci]...])
            end
            coeff_ref[e, rcount + b] += val
        end
        fill!(acc.worker_coefficients[1], 0.0 + 0.0im)
        RR.accumulate_integral_symmetry_coefficients!([acc], 1, 1)
        @test maximum(abs, acc.worker_coefficients[1] .- coeff_ref) == 0.0
        # Zero allocation on repeated contraction
        cache = something(acc.symmetry_reduction_cache)
        alloc_contract = @allocated RR._accumulate_integral_symmetry_state!(
            scratch,
            acc.worker_coefficients[1],
            cache,
        )
        @test alloc_contract == 0
        # Bounds/dimension rejection on bad coefficient matrix or bad column cache
        @test_throws DimensionMismatch RR._accumulate_integral_symmetry_state!(
            scratch,
            zeros(ComplexF64, nE + 1, n_coeff),
            cache,
        )
        bad_cache = RR.IntegralSymmetryReductionCache(
            cache.quantity,
            cache.axis_sizes,
            [1],
            [[1, 1, 1]],
            [(1, 1, 1)],
            NTuple{4, Int}[],
            [0],
            zeros(Float64, 1, size(cache.real_basis, 2)),
            zeros(Float64, 1, size(cache.imag_basis, 2)),
            cache.component_rank,
            cache.selected_component_kernel,
            cache.plan_ref,
            cache.full_real_basis,
            cache.full_imag_basis,
            cache.real_proj_basis,
            cache.imag_proj_basis,
            cache.real_forbidden,
            cache.imag_forbidden,
        )
        @test_throws BoundsError RR._accumulate_integral_symmetry_state!(
            scratch,
            acc.worker_coefficients[1],
            bad_cache,
        )
        # S-P1-04: same total length but reshaped trailing tensor axes must throw without mutating coefficients!
        bad_shape_dims = ndims(scratch) == 4 ? (nE, 1, 9, 3) : (nE, 1, 9, 3, 3)
        bad_shape_scratch = reshape(copy(scratch), bad_shape_dims)
        coeff_snap = copy(acc.worker_coefficients[1])
        @test_throws DimensionMismatch RR._accumulate_integral_symmetry_state!(
            bad_shape_scratch,
            acc.worker_coefficients[1],
            cache,
        )
        @test acc.worker_coefficients[1] == coeff_snap
    end

    # --- 2. Deduplicated _compute_conventional_shift_current_selected_kernel! exact 0.0 parity ---
    mm2_model_c32, mm2_ops_c32, _ = _build_mm2prime_test_model()
    c32_root = mktempdir()
    mm2_art_c32 = write_native_response_symmetry(
        joinpath(c32_root, "mm2_c32.json"),
        mm2_model_c32,
        mm2_ops_c32,
    )
    let
        tb = mm2_model_c32.model
        sc_ecfg = RR.EffectiveTaskConfig(
            tasks = [("SC", "Conventional", "Integral")],
            k_mesh = (2, 2, 2),
            fourier_backend = "direct",
            photon_energies = [1.0],
            spatial_dimension = 3,
        )
        plan = RR.bundle_matrix_element_plan(RR.validate_config(sc_ecfg), sc_ecfg)
        ws = ME.MatrixElementWorkspace(tb, plan)
        ME.prepare_real_space!(ws, tb)
        data = ME.compute_kpoint!(ws, tb, [0.13, 0.27, 0.31]; denominator_regularization = 1.0e-3)
        nw = tb.num_orbitals
        sel_tuples = NTuple{3, Int}[(1, 1, 2), (1, 2, 1), (3, 2, 3), (3, 3, 2), (2, 2, 2)]
        gd_scratch = RSP._ConventionalGeneralizedDerivativeScratch(nw)
        for strat in (:scalar, :auto)
            k_full = zeros(ComplexF64, nw, nw, 3, 3, 3)
            g_full = zeros(ComplexF64, nw, nw, 3, 3)
            RSP.compute_conventional_shift_current_kernel!(
                k_full,
                g_full,
                data,
                1,
                nw,
                nw,
                3;
                _generalized_derivative_scratch = gd_scratch,
                _generalized_derivative_strategy = strat,
            )
            k_sel = zeros(ComplexF64, nw, nw, 3, 3, 3)
            g_sel = zeros(ComplexF64, nw, nw, 3, 3)
            RSP._compute_conventional_shift_current_selected_kernel!(
                k_sel,
                g_sel,
                data,
                1,
                nw,
                nw,
                3,
                sel_tuples;
                _generalized_derivative_scratch = gd_scratch,
                _generalized_derivative_strategy = strat,
            )
            for (a, b, c) in sel_tuples
                @test maximum(abs, k_sel[:, :, a, b, c] .- k_full[:, :, a, b, c]) == 0.0
            end
        end
        # Reject out-of-range component tuple and invalid spatial_dimension
        @test_throws BoundsError RSP._compute_conventional_shift_current_selected_kernel!(
            zeros(ComplexF64, nw, nw, 3, 3, 3),
            zeros(ComplexF64, nw, nw, 3, 3),
            data,
            1,
            nw,
            nw,
            3,
            NTuple{3, Int}[(1, 4, 1)],
        )
        @test_throws ArgumentError RSP._compute_conventional_shift_current_selected_kernel!(
            zeros(ComplexF64, nw, nw, 3, 3, 3),
            zeros(ComplexF64, nw, nw, 3, 3),
            data,
            1,
            nw,
            nw,
            4,
            NTuple{3, Int}[(1, 1, 1)],
        )
    end

    # --- 3. End-to-end IBZ parity across Shift_Current (all 4 methods), Injection_Current, SSC, ISC ---
    mesh_c32 = BZMesh(k_mesh = (4, 4, 4), spatial_dimension = 3)
    for (qty, meth, btype, bval) in (
        ("Shift_Current", "Conventional", "Gaussian", 0.08),
        ("Shift_Current", "Projector", "Gaussian", 0.08),
        ("Shift_Current", "Geometric_Loop", "Gaussian", 0.08),
        ("Shift_Current", "Wilson_Loop", "Gaussian", 0.08),
        ("Injection_Current", "Conventional", "Gaussian", 0.08),
    )
        spec_c32 = TaskSpec(
            id = lowercase(qty) * "_" * lowercase(meth),
            quantity = qty,
            method = meth,
            physics = OpticalParameters(
                fermi_energy = -0.25,
                temperature = 300.0,
                photon_energies = [1.2, 1.8],
            ),
            numerics = Numerics(
                broadening = bval,
                broadening_type = btype,
                denominator_regularization = 0.02,
            ),
            observable = FullTensor(),
        )
        res_f = WannierNLQG.run(
            TaskConfig(
                model = mm2_model_c32,
                sampling = mesh_c32,
                tasks = [spec_c32],
                execution = ExecutionOptions(
                    fourier_backend = "mixed",
                    NKdiv = (2, 2, 2),
                    NKFFT = (2, 2, 2),
                    response_symmetry_file = mm2_art_c32,
                    response_symmetry_report_enabled = true,
                    response_symmetry_kmesh_mode = "full",
                ),
                output = OutputOptions(
                    output_root = mktempdir(),
                    progress_enabled = false,
                    response_output_digits = 16,
                ),
            ),
        )
        res_r = WannierNLQG.run(
            TaskConfig(
                model = mm2_model_c32,
                sampling = mesh_c32,
                tasks = [spec_c32],
                execution = ExecutionOptions(
                    fourier_backend = "mixed",
                    NKdiv = (2, 2, 2),
                    NKFFT = (2, 2, 2),
                    response_symmetry_file = mm2_art_c32,
                    response_symmetry_report_enabled = true,
                    response_symmetry_kmesh_mode = "reduced",
                ),
                output = OutputOptions(
                    output_root = mktempdir(),
                    progress_enabled = false,
                    response_output_digits = 16,
                ),
            ),
        )
        @test _read_sym_summary(res_r).k_mesh.representative_count < 64
        df = sort(filter(p -> endswith(p, ".dat"), res_f.outputs))
        dr = sort(filter(p -> endswith(p, ".dat"), res_r.outputs))
        @test length(df) == length(dr) > 0
        for (pa, pb) in zip(df, dr)
            ma = _read_dat_matrix(pa)
            mb = _read_dat_matrix(pb)
            sc = max(maximum(abs, @view ma[:, 2:end]), 1.0)
            @test isapprox(ma, mb; atol = 1.0e-10 * sc, rtol = 1.0e-9)
        end
    end

    # Spinful m_z non-centrosymmetric model for Shift_Spin_Current & Injection_Spin_Current IBZ parity
    let
        lat_sp = Matrix{Float64}(I, 3, 3) * 3.0
        r_sp = [(0, 0, 0), (1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
        rmap_sp = Dict(rv => i for (i, rv) in enumerate(r_sp))
        nr_sp = length(r_sp)
        rv_sp = zeros(Int, 3, nr_sp)
        for (i, v) in enumerate(r_sp)
            rv_sp[:, i] .= collect(v)
        end
        rng_sp = MersenneTwister(3209)
        h_raw = zeros(ComplexF64, 4, 4, nr_sp)
        h_raw[:, :, 1] = Diagonal([-1.5, -1.1, 1.1, 1.6])
        for i in 2:2:nr_sp
            blk = 0.12 * (randn(rng_sp, 4, 4) + im * randn(rng_sp, 4, 4))
            h_raw[:, :, i] = blk
            h_raw[:, :, i + 1] = blk'
        end
        # U(m_z) = I_2 kron sigma_z => U^2 = I, U' sigma_{x,y} U = -sigma_{x,y}, U' sigma_z U = +sigma_z
        U_mz = Matrix{ComplexF64}(Diagonal(ComplexF64[1, -1, 1, -1]))
        h_sp = zeros(ComplexF64, 4, 4, nr_sp)
        for (i, (rx, ry, rz)) in enumerate(r_sp)
            j = rmap_sp[(rx, ry, -rz)]
            h_sp[:, :, i] = 0.5 .* (h_raw[:, :, i] .+ U_mz' * h_raw[:, :, j] * U_mz)
        end
        for (i, (rx, ry, rz)) in enumerate(r_sp)
            neg = rmap_sp[(-rx, -ry, -rz)]
            if i == neg
                h_sp[:, :, i] = 0.5 .* (h_sp[:, :, i] .+ h_sp[:, :, i]')
            elseif i < neg
                avg = 0.5 .* (h_sp[:, :, i] .+ h_sp[:, :, neg]')
                h_sp[:, :, i] = avg
                h_sp[:, :, neg] = avg'
            end
        end
        # Distinct x-positions break inversion while keeping z=0 (exact m_z)
        tau_sp = Float64[0.0 0.0 0.21 0.21; 0.0 0.0 0.0 0.0; 0.0 0.0 0.0 0.0]
        s_sp = zeros(ComplexF64, 4, 4, 3)
        sx = ComplexF64[0 1; 1 0]
        sy = ComplexF64[0 -im; im 0]
        sz = ComplexF64[1 0; 0 -1]
        s_sp[:, :, 1] = kron(Matrix{ComplexF64}(I, 2, 2), sx)
        s_sp[:, :, 2] = kron(Matrix{ComplexF64}(I, 2, 2), sy)
        s_sp[:, :, 3] = kron(Matrix{ComplexF64}(I, 2, 2), sz)
        sp_model = RealSpaceTBInput(
            lattice = lat_sp,
            r_vectors = rv_sp,
            hamiltonian_r = h_sp,
            orbital_positions = tau_sp,
            position_model = :point_orbitals,
            operators = (spin = s_sp,),
        )
        I3 = Matrix{Int}(I, 3, 3)
        mz = Matrix(Diagonal(Int[1, 1, -1]))
        sp_ops = [
            PointOrbitalSymmetryOperation(
                rotation_fractional = I3,
                representation = Matrix{ComplexF64}(I, 4, 4),
            ),
            PointOrbitalSymmetryOperation(rotation_fractional = mz, representation = U_mz),
        ]
        sp_art =
            write_native_response_symmetry(joinpath(c32_root, "mz_spin.json"), sp_model, sp_ops)
        for qty in ("Shift_Spin_Current", "Injection_Spin_Current")
            spec_sp = TaskSpec(
                id = lowercase(qty),
                quantity = qty,
                method = "Conventional",
                physics = OpticalParameters(
                    fermi_energy = 0.0,
                    temperature = 300.0,
                    photon_energies = [2.4],
                ),
                numerics = Numerics(
                    broadening = 0.12,
                    broadening_type = "Gaussian",
                    denominator_regularization = 0.02,
                ),
                observable = FullTensor(),
            )
            rf_sp = WannierNLQG.run(
                TaskConfig(
                    model = sp_model,
                    sampling = BZMesh(k_mesh = (2, 2, 4), spatial_dimension = 3),
                    tasks = [spec_sp],
                    execution = ExecutionOptions(
                        fourier_backend = "direct",
                        response_symmetry_file = sp_art,
                        response_symmetry_report_enabled = true,
                        response_symmetry_kmesh_mode = "full",
                    ),
                    output = OutputOptions(
                        output_root = mktempdir(),
                        progress_enabled = false,
                        response_output_digits = 16,
                    ),
                ),
            )
            rr_sp = WannierNLQG.run(
                TaskConfig(
                    model = sp_model,
                    sampling = BZMesh(k_mesh = (2, 2, 4), spatial_dimension = 3),
                    tasks = [spec_sp],
                    execution = ExecutionOptions(
                        fourier_backend = "direct",
                        response_symmetry_file = sp_art,
                        response_symmetry_report_enabled = true,
                        response_symmetry_kmesh_mode = "reduced",
                    ),
                    output = OutputOptions(
                        output_root = mktempdir(),
                        progress_enabled = false,
                        response_output_digits = 16,
                    ),
                ),
            )
            @test _read_sym_summary(rr_sp).k_mesh.representative_count < 16
            df = sort(filter(p -> endswith(p, ".dat"), rf_sp.outputs))
            dr = sort(filter(p -> endswith(p, ".dat"), rr_sp.outputs))
            @test length(df) == length(dr) > 0
            for (pa, pb) in zip(df, dr)
                ma = _read_dat_matrix(pa)
                mb = _read_dat_matrix(pb)
                sc = max(maximum(abs, @view ma[:, 2:end]), 1.0)
                @test isapprox(ma, mb; atol = 1.0e-10 * sc, rtol = 1.0e-9)
            end
        end
    end

    # --- 4. Path A _verify_real_space_representation_whole_domain pool reuse: multi-shift scatter + bitwise 0.0 + out-of-keys leak ---
    let
        # Direct helper unit checks on _real_space_max_abs_diff_and_scale
        a1 = ComplexF64[1.0 + 0.0im 2.0im; -3.0 0.5]
        b1 = ComplexF64[1.0 + 0.0im 2.5im; -3.0 0.5]
        d1, s1 = RR._real_space_max_abs_diff_and_scale(a1, b1)
        @test d1 == 0.5 && s1 == 3.0
        a_nan = copy(a1);
        a_nan[2, 1] = NaN + 0.0im
        dn, sn = RR._real_space_max_abs_diff_and_scale(a_nan, b1)
        @test isnan(dn) && isnan(sn)
        @test_throws DimensionMismatch RR._real_space_max_abs_diff_and_scale(
            a1,
            zeros(ComplexF64, 2, 3),
        )

        # 4-orbital cubic model with two distinct Wannier shift groups under C2z / m_x:
        # orbitals 1,2 at (0,0,0) => T=(0,0,0); orbitals 3,4 at (0.5,0,0) => T=(-1,0,0).
        # Ops order [E, C2z, m_y, m_x] forces pool expansion (C2z), shrink+reuse (m_y), and re-expansion (m_x).
        lat_p = Matrix{Float64}(I, 3, 3) * 4.0
        r_list = NTuple{3, Int}[]
        for ix in -1:1, iy in -1:1, iz in -1:1
            push!(r_list, (ix, iy, iz))
        end
        nr_p = length(r_list)
        rmap_p = Dict(v => i for (i, v) in enumerate(r_list))
        rv_p = zeros(Int, 3, nr_p)
        for (i, v) in enumerate(r_list)
            rv_p[:, i] .= collect(v)
        end
        I3 = Matrix{Int}(I, 3, 3)
        C2z = Matrix(Diagonal(Int[-1, -1, 1]))
        mx = Matrix(Diagonal(Int[-1, 1, 1]))
        my = Matrix(Diagonal(Int[1, -1, 1]))
        ops_p = [
            WannierNLQG.IO.ResponseSymmetryOperation(I3, zeros(3), Float64.(I3), false),
            WannierNLQG.IO.ResponseSymmetryOperation(C2z, zeros(3), Float64.(C2z), false),
            WannierNLQG.IO.ResponseSymmetryOperation(my, zeros(3), Float64.(my), false),
            WannierNLQG.IO.ResponseSymmetryOperation(mx, zeros(3), Float64.(mx), false),
        ]
        # Build H(R) and centerless r(R) that are strictly covariant (with nonzero multi-shift inter-sublattice couplings)
        h_p = zeros(ComplexF64, 4, 4, nr_p)
        r_p = zeros(ComplexF64, 4, 4, 3, nr_p)
        # On-site energies & Wannier centers: (0,0,0) for orbs 1,2; (2.0,0,0) = 0.5*a for orbs 3,4
        r0_idx = rmap_p[(0, 0, 0)]
        h_p[:, :, r0_idx] = Diagonal(ComplexF64[-1.2, -0.7, 0.8, 1.3])
        r_p[3, 3, 1, r0_idx] = 2.0
        r_p[4, 4, 1, r0_idx] = 2.0
        # Inter-sublattice symmetric nearest-neighbor coupling between (0,0,0) and (0.5,0,0) at R=(0,0,0) and R=(-1,0,0)
        # Under C2z/m_x with T_1=(0,0,0), T_3=(-1,0,0): R_src = W^{-1}(R - T_b + T_a).
        # For a=1, b=3, R=(0,0,0) -> W^{-1}(0 - (-1,0,0) + 0) = (-1,0,0); R=(-1,0,0) -> W^{-1}((-1,0,0)-(-1,0,0)) = (0,0,0).
        rm1_idx = rmap_p[(-1, 0, 0)]
        rp1_idx = rmap_p[(1, 0, 0)]
        h_p[1, 3, r0_idx] = 0.35;
        h_p[1, 3, rm1_idx] = 0.35
        h_p[3, 1, r0_idx] = 0.35;
        h_p[3, 1, rp1_idx] = 0.35
        h_p[2, 4, r0_idx] = -0.25;
        h_p[2, 4, rm1_idx] = -0.25
        h_p[4, 2, r0_idx] = -0.25;
        h_p[4, 2, rp1_idx] = -0.25
        # Symmetric z-direction r(R) off-diagonal along (1,3)
        r_p[1, 3, 3, r0_idx] = 0.15;
        r_p[1, 3, 3, rm1_idx] = 0.15
        r_p[3, 1, 3, r0_idx] = 0.15;
        r_p[3, 1, 3, rp1_idx] = 0.15
        # Also spin operator with s_z invariant under E, C2z; sign-flipped under m_x, m_y -> make s_z=0, only test nonzero with D=I on covariant zero/small check
        s_p = zeros(ComplexF64, 4, 4, 3, nr_p)

        function _make_rep_p_op(rf_m, shifts_mat)
            return Dict(
                "rotation_fractional" => [collect(rf_m[i, :]) for i in 1:3],
                "translation_fractional" => [0.0, 0.0, 0.0],
                "antiunitary" => false,
                "wannier_shifts" => [[shifts_mat[i, w] for w in 1:4] for i in 1:3],
                "entries" => [[w, w, 1.0, 0.0] for w in 1:4],
            )
        end
        sh_zero = zeros(Int, 3, 4)
        sh_half = Int[0 0 -1 -1; 0 0 0 0; 0 0 0 0]
        rep_p = Dict(
            "format" => "sparse_triplets_v1",
            "num_orbitals" => 4,
            "operations" => [
                _make_rep_p_op(I3, sh_zero),
                _make_rep_p_op(C2z, sh_half),
                _make_rep_p_op(my, sh_zero),
                _make_rep_p_op(mx, sh_half),
            ],
        )

        # Independent naive non-pooled reference for exact bitwise 0.0 comparison
        function _naive_whole_domain_ref(h_arr, r_arr, reps_shifts)
            h_by_r = Dict(r_list[i] => copy(h_arr[:, :, i]) for i in 1:nr_p)
            r_by_r = Dict(r_list[i] => copy(r_arr[:, :, :, i]) for i in 1:nr_p)
            for w in 1:4, d in 1:3
                r_by_r[(0, 0, 0)][w, w, d] -= real(r_by_r[(0, 0, 0)][w, w, d])
            end
            lt = transpose(lat_p)
            zh = zeros(ComplexF64, 4, 4)
            zr = zeros(ComplexF64, 4, 4, 3)
            max_hr = 0.0;
            max_rr = 0.0
            for (op, sh_m) in zip(ops_p, reps_shifts)
                w_inv = round.(Int, inv(Float64.(op.rotation_fractional)))
                rc = op.rotation_cartesian
                rt = transpose(rc)
                sg = Dict{NTuple{3, Int}, Vector{Int}}()
                for w in 1:4
                    push!(get!(sg, (sh_m[1, w], sh_m[2, w], sh_m[3, w]), Int[]), w)
                end
                gl = collect(pairs(sg))
                ht = Dict{NTuple{3, Int}, Matrix{ComplexF64}}()
                for (rtgt, hm) in h_by_r, (ta, ga) in gl, (tb, gb) in gl
                    d = (rtgt[1] - tb[1] + ta[1], rtgt[2] - tb[2] + ta[2], rtgt[3] - tb[3] + ta[3])
                    rsrc = (
                        w_inv[1, 1] * d[1] + w_inv[1, 2] * d[2] + w_inv[1, 3] * d[3],
                        w_inv[2, 1] * d[1] + w_inv[2, 2] * d[2] + w_inv[2, 3] * d[3],
                        w_inv[3, 1] * d[1] + w_inv[3, 2] * d[2] + w_inv[3, 3] * d[3],
                    )
                    dest = get!(ht, rsrc) do
                        zeros(ComplexF64, 4, 4)
                    end
                    for j in gb, i in ga
                        dest[i, j] = hm[i, j]
                    end
                end
                rt_d = Dict{NTuple{3, Int}, Array{ComplexF64, 3}}()
                for (rtgt, rm) in r_by_r
                    rot_r = zeros(ComplexF64, 4, 4, 3)
                    for c in 1:3, d in 1:3
                        rot_r[:, :, c] .+= rc[d, c] .* rm[:, :, d]
                    end
                    for (ta, ga) in gl, (tb, gb) in gl
                        d = (
                            rtgt[1] - tb[1] + ta[1],
                            rtgt[2] - tb[2] + ta[2],
                            rtgt[3] - tb[3] + ta[3],
                        )
                        rsrc = (
                            w_inv[1, 1] * d[1] + w_inv[1, 2] * d[2] + w_inv[1, 3] * d[3],
                            w_inv[2, 1] * d[1] + w_inv[2, 2] * d[2] + w_inv[2, 3] * d[3],
                            w_inv[3, 1] * d[1] + w_inv[3, 2] * d[2] + w_inv[3, 3] * d[3],
                        )
                        dest = get!(rt_d, rsrc) do
                            zeros(ComplexF64, 4, 4, 3)
                        end
                        for c in 1:3, j in gb, i in ga
                            dest[i, j, c] = rot_r[i, j, c]
                        end
                    end
                end
                bh = zeros(Float64, 2);
                shs = zeros(Float64, 2)
                for rk in union(keys(h_by_r), keys(ht))
                    lh = get(h_by_r, rk, zh);
                    rh = get(ht, rk, zh)
                    dh = maximum(abs, lh .- rh);
                    sch = max(maximum(abs, lh), maximum(abs, rh))
                    rcart = lt * Float64[rk[1], rk[2], rk[3]];
                    rrot = rt * rcart
                    wb = max(maximum(abs, rcart), maximum(abs, rrot))
                    wp = 1.0
                    for m in 0:1
                        bh[m + 1] += wp * dh;
                        shs[m + 1] += wp * sch;
                        wp *= wb
                    end
                end
                for m in 0:1
                    rel =
                        shs[m + 1] > 1e-10 ? bh[m + 1] / shs[m + 1] :
                        (bh[m + 1] <= 1e-10 ? 0.0 : bh[m + 1] / 1e-10)
                    max_hr = max(max_hr, rel)
                end
                br = zeros(Float64, 2);
                srs = zeros(Float64, 2)
                for rk in union(keys(r_by_r), keys(rt_d))
                    lr = get(r_by_r, rk, zr);
                    rr_v = get(rt_d, rk, zr)
                    dr = maximum(abs, lr .- rr_v);
                    scr = max(maximum(abs, lr), maximum(abs, rr_v))
                    rcart = lt * Float64[rk[1], rk[2], rk[3]];
                    rrot = rt * rcart
                    wb = max(maximum(abs, rcart), maximum(abs, rrot))
                    wp = 1.0
                    for m in 0:1
                        br[m + 1] += wp * dr;
                        srs[m + 1] += wp * scr;
                        wp *= wb
                    end
                end
                for m in 0:1
                    rel =
                        srs[m + 1] > 1e-10 ? br[m + 1] / srs[m + 1] :
                        (br[m + 1] <= 1e-10 ? 0.0 : br[m + 1] / 1e-10)
                    max_rr = max(max_rr, rel)
                end
            end
            return max_hr, max_rr
        end

        _c32_geometry(n_orb::Int) = Dict(
            "wannier_center_policy" => "keep_input",
            "real_space_replica_policy" => "input",
            "production_eligible" => false,
            "minimum_distance_materialized" => false,
            "mp_grid" => [2, 2, 2],
            "wannier_center_tolerance" => 1.0e-8,
            "wigner_seitz_tolerance" => 1.0e-5,
            "wigner_seitz_search_size" => 3,
            "raw_wannier_centers_cartesian" => zeros(Float64, n_orb, 3),
            "raw_wannier_centers_fractional" => zeros(Float64, n_orb, 3),
            "final_wannier_centers_cartesian" => zeros(Float64, n_orb, 3),
            "final_wannier_centers_fractional" => zeros(Float64, n_orb, 3),
            "center_alignment_lattice_shifts" => zeros(Int, n_orb, 3),
            "replica_mapping_reference" => "INPUT_SUPPORT_UNMATERIALIZED",
        )
        _c32_sha256(p) =
            open(p, "r") do io
                bytes2hex(SHA.sha256(io))
            end

        function _run_path_a_check(h_arr, r_arr, tag)
            h5p = joinpath(c32_root, "patha_$(tag).h5")
            WannierNLQG.IO.write_real_space_operator_bundle(
                h5p,
                lat_p,
                ones(Int, nr_p),
                Dict(
                    C.REAL_SPACE_HAMILTONIAN => C.RealSpaceOperator(
                        C.RealSpaceOperatorSymmetrySpec(C.REAL_SPACE_HAMILTONIAN, 0, 1, 1),
                        rv_p,
                        h_arr,
                    ),
                    C.REAL_SPACE_POSITION => C.RealSpaceOperator(
                        C.RealSpaceOperatorSymmetrySpec(C.REAL_SPACE_POSITION, 1, -1, 1),
                        rv_p,
                        r_arr,
                    ),
                );
                geometry = _c32_geometry(4),
            )
            artp = joinpath(c32_root, "patha_$(tag).json")
            open(artp, "w") do io
                JSON3.pretty(
                    io,
                    Dict(
                        "schema" => "wanniernlqg.response-symmetry/1.0",
                        "provenance" => Dict(
                            "model" => Dict("sha256" => _c32_sha256(h5p)),
                            "structure" => Dict("sha256" => _c32_sha256(h5p)),
                        ),
                        "symmetry" => Dict(
                            "point_group_operations" => [
                                Dict(
                                    "rotation_fractional" => [
                                        collect(op.rotation_fractional[i, :]) for i in 1:3
                                    ],
                                    "translation_fractional" =>
                                        collect(op.translation_fractional),
                                    "rotation_cartesian" =>
                                        [collect(op.rotation_cartesian[i, :]) for i in 1:3],
                                    "antiunitary" => op.antiunitary,
                                ) for op in ops_p
                            ],
                            "wannier_representation" => rep_p,
                            "checks" => Dict(
                                "identity" => true,
                                "inverse" => true,
                                "closure" => true,
                                "atom_mapping" => Dict("pass" => true, "bijection" => true),
                            ),
                        ),
                        "qualification" => Dict(
                            "integrand_covariance" => Dict(
                                "status" => "PASS",
                                "maximum_relative_residual" => 0.0,
                                "tolerance" => 1.0e-8,
                            ),
                        ),
                    ),
                )
            end
            tcfg = TaskConfig(
                model = ModelInput(real_space_operator_bundle_file = h5p),
                sampling = BZMesh(k_mesh = (2, 2, 2), spatial_dimension = 3),
                tasks = [
                    TaskSpec(
                        id = "lor_p",
                        quantity = "LOR",
                        method = "Conventional",
                        physics = LinearOpticalResponseParameters(
                            fermi_energy = 0.0,
                            temperature = 300.0,
                            photon_energies = [1.0],
                            relaxation = SeparateRelaxation(
                                gamma_intra_ev = 0.1,
                                gamma_inter_ev = 0.1,
                            ),
                        ),
                        observable = FullTensor(),
                    ),
                ],
                execution = ExecutionOptions(
                    fourier_backend = "direct",
                    response_symmetry_file = artp,
                    response_symmetry_policy = "strict",
                    response_symmetry_kmesh_mode = "reduced",
                ),
                output = OutputOptions(output_root = mktempdir(), progress_enabled = false),
            )
            ecfg = only(RR.compile_task_configs(tcfg))
            nspecs = RR.validate_config(ecfg)
            ctx = RR.prepare_run_context(ecfg, nspecs)
            loaded = RR.load_runtime_model_and_sources(ctx, ecfg)
            art = WannierNLQG.IO.read_response_symmetry_artifact(artp)
            return RR._verify_real_space_representation_whole_domain(
                art,
                loaded,
                ecfg,
                ctx,
                nspecs,
                ops_p,
                1.0e-8,
                1.0e-5,
            )
        end

        # (a) Exact covariant multi-shift-group model: PASS and bitwise 0.0 match to naive reference
        ver_ok = _run_path_a_check(h_p, r_p, "ok")
        ref_hr_ok, ref_rr_ok =
            _naive_whole_domain_ref(h_p, r_p, [sh_zero, sh_half, sh_zero, sh_half])
        @test ver_ok.pass === true
        @test ver_ok.summary["hamiltonian_max_relative_residual"] == ref_hr_ok == 0.0
        @test ver_ok.summary["position_max_relative_residual"] == ref_rr_ok == 0.0

        # (b) Small perturbation inside keys(h_by_r): bitwise 0.0 match to naive reference
        h_pert = copy(h_p)
        h_pert[1, 3, r0_idx] += 3.0e-9
        h_pert[3, 1, r0_idx] += 3.0e-9
        ver_pert = _run_path_a_check(h_pert, r_p, "pert")
        ref_hr_p, ref_rr_p =
            _naive_whole_domain_ref(h_pert, r_p, [sh_zero, sh_half, sh_zero, sh_half])
        @test ver_pert.pass === true
        @test abs(ver_pert.summary["hamiltonian_max_relative_residual"] - ref_hr_p) == 0.0
        @test abs(ver_pert.summary["position_max_relative_residual"] - ref_rr_p) == 0.0
        @test ver_pert.summary["hamiltonian_max_relative_residual"] > 0.0

        # (c) Out-of-keys leak negative test: boundary coupling at R=(1,0,0) for (1,3) maps under C2z/m_x
        # to r_src = W^{-1}((1,0,0) - (-1,0,0) + (0,0,0)) = (-2,0,0) NOT IN keys(h_by_r)!
        # Must be caught (pass === false) and match naive reference bitwise!
        h_leak = copy(h_p)
        h_leak[1, 3, rp1_idx] = 0.25
        h_leak[3, 1, rm1_idx] = 0.25
        ver_leak = _run_path_a_check(h_leak, r_p, "leak")
        ref_hr_l, ref_rr_l =
            _naive_whole_domain_ref(h_leak, r_p, [sh_zero, sh_half, sh_zero, sh_half])
        @test ver_leak.pass === false
        @test abs(ver_leak.summary["hamiltonian_max_relative_residual"] - ref_hr_l) == 0.0
        @test ver_leak.summary["hamiltonian_max_relative_residual"] > 0.1
    end
end

@testset "Phase 3 Commit 3.3 adversarial regressions (S-P1-01..05, S-P1-09, D-P2-04)" begin
    RR = WannierNLQG.WannierNLQGResponses.Runtime
    RSP = WannierNLQG.Responses
    ME = WannierNLQG.MatrixElements

    # Helper comparing two ComplexF64 values with exact NaN/Inf/signed-zero (signbit) parity
    function _exact_complex_eq(a::ComplexF64, b::ComplexF64)
        return isequal(real(a), real(b)) && isequal(imag(a), imag(b))
    end

    # 1. S-P1-01 & R2-P2-01: Subnormal / -0.0 / negative subnormal / 0*Inf / NaN*0 weight-order parity
    #    tested directly through ALL 7 actual production selected-component execution entry points.
    let
        cases = (
            (0.0, Inf, ComplexF64(2.0, -1.0)),
            (-0.0, 1.0, ComplexF64(2.0, -1.0)),
            (1.0, -0.0, ComplexF64(-2.0, 1.0)),
            (-nextfloat(0.0), 0.5, ComplexF64(Inf, -0.0)),
            (-nextfloat(0.0), 0.5, ComplexF64(NaN, 0.0)),
            (NaN, 0.0, ComplexF64(2.0, -1.0)),
            (nextfloat(0.0), 0.5, ComplexF64(Inf, 0.0)),
            (nextfloat(0.0), 0.5, ComplexF64(NaN, 0.0)),
            (1.0, 0.25, ComplexF64(3.0, -2.0)),
            (-1.0, 0.25, ComplexF64(-0.0, -0.0)),
        )
        pref = ComplexF64(0.75, 0.25)
        n = 2
        nE = 2
        for (occ_val, d_val, k_val) in cases
            occ = zeros(Float64, n, n)
            occ[1, 2] = occ_val
            delta = zeros(Float64, nE, n, n)
            delta[1, 1, 2] = d_val
            ediff = ones(Float64, n, n)
            ediff[1, 2] = 0.8
            kern3 = zeros(ComplexF64, n, n, 3, 3, 3)
            kern3[1, 2, 1, 2, 2] = k_val
            kern4 = zeros(ComplexF64, n, n, 3, 3, 3, 3)
            kern4[1, 2, 1, 2, 2, 3] = k_val

            # (1) Projector SC actual production selected helper vs full reference
            t_pfull = zeros(ComplexF64, nE, 3, 3, 3)
            RSP.accumulate_projector_response_shift_current_response!(
                t_pfull,
                kern3,
                reshape(occ, 1, n, n),
                delta,
                pref,
                n,
                3,
            )
            t_psel = zeros(ComplexF64, nE, 3, 3, 3)
            RR._accumulate_selected_projector_shift_current!(
                t_psel,
                NTuple{3, Int}[(1, 2, 2)],
                kern3,
                occ,
                delta,
                pref,
                n,
            )
            @test _exact_complex_eq(t_psel[1, 1, 2, 2], t_pfull[1, 1, 2, 2])
            @test _exact_complex_eq(t_psel[2, 1, 2, 2], t_pfull[2, 1, 2, 2])

            # (2) Wilson SC actual production selected helper vs full reference
            t_wfull = zeros(ComplexF64, nE, 3, 3, 3)
            RSP.accumulate_conventional_response!(t_wfull, kern3, occ, delta, pref, 1, n, 3)
            t_wsel = zeros(ComplexF64, nE, 3, 3, 3)
            RR._accumulate_selected_wilson_shift_current!(
                t_wsel,
                NTuple{3, Int}[(1, 2, 2)],
                kern3,
                occ,
                delta,
                pref,
                1,
                n,
            )
            @test _exact_complex_eq(t_wsel[1, 1, 2, 2], t_wfull[1, 1, 2, 2])
            @test _exact_complex_eq(t_wsel[2, 1, 2, 2], t_wfull[2, 1, 2, 2])

            # (3) Geometric SC actual production selected helper vs full reference
            fw = Float64[1.25, 0.5]
            t_gfull = zeros(ComplexF64, nE, 3, 3, 3)
            RSP.accumulate_geometric_loop_shift_current_response!(
                t_gfull,
                kern3,
                reshape(occ, 1, n, n),
                delta,
                fw,
                pref,
                n,
                3,
            )
            t_gsel = zeros(ComplexF64, nE, 3, 3, 3)
            RR._accumulate_selected_geometric_shift_current!(
                t_gsel,
                NTuple{3, Int}[(1, 2, 2)],
                kern3,
                occ,
                delta,
                fw,
                pref,
                n,
            )
            @test _exact_complex_eq(t_gsel[1, 1, 2, 2], t_gfull[1, 1, 2, 2])
            @test _exact_complex_eq(t_gsel[2, 1, 2, 2], t_gfull[2, 1, 2, 2])
        end

        # (4)-(7) Actual production _accumulate_selected_{conventional_shift,injection,injection_spin,shift_spin}_current!
        #         with exact signbit/NaN/Inf/subnormal parity against full production paths.
        ws_sc = RSP.make_shift_current_conventional_workspace(2, 2, 3, 1)
        data2 = ws_sc.data
        data2.internal_connection .= ComplexF64(0.15, -0.05)
        data2.gauge_correction .= ComplexF64(0.1, 0.02)
        data2.hamiltonian_derivatives .= ComplexF64(0.3, -0.1)
        data2.internal_connection_derivatives .= ComplexF64(0.05, 0.04)
        data2.hamiltonian_second_derivatives .= ComplexF64(0.02, -0.03)
        data2.inverse_energy_differences .= 0.5
        data2.berry_connection .= ComplexF64(0.2, -0.1)
        data2.energy_differences .= 0.8
        data2.energy_differences[1, 1] = 0.0
        data2.energy_differences[2, 2] = 0.0
        # Also populate spin & spin-velocity channels for injection-spin & shift-spin production entries
        function _make_spin_ws_pair()
            s_arr = zeros(ComplexF64, 2, 2, 3, 1)
            sh_arr = zeros(ComplexF64, 2, 2, 3, 1)
            sr_arr = zeros(ComplexF64, 2, 2, 3, 3, 1)
            shr_arr = zeros(ComplexF64, 2, 2, 3, 3, 1)
            spin_src = ME.SpinRealSpaceData(s_arr; copy_data = false)
            svel_src = ME.SpinVelocityRealSpaceData(spin_src, sh_arr, sr_arr, shr_arr, nothing)
            me_src = ME.MatrixElementSources(spin = spin_src, spin_velocity = svel_src)
            me_plan = ME.compile_matrix_plan(
                ME.MatrixElementRequest(
                    ME.BERRY_CONNECTION,
                    ME.SPIN_VELOCITY,
                    ME.INTERNAL_CONNECTION,
                    ME.INTERNAL_CONNECTION_DERIVATIVES,
                    ME.HAMILTONIAN_SECOND_DERIVATIVES;
                    spatial_dimension = 3,
                );
                source_gauge_required = false,
            )
            me_ws = ME.MatrixElementWorkspace(2, 1, me_plan, me_src)
            ws_out = RSP.make_shift_spin_current_conventional_workspace(
                2,
                1,
                3,
                2;
                matrix_elements = me_ws,
            )
            ws_out.data.spectrum.energies .= Float64[-0.4, 0.4]
            ws_out.data.berry_connection .= data2.berry_connection
            ws_out.data.internal_connection .= data2.internal_connection
            ws_out.data.internal_connection_derivatives .= data2.internal_connection_derivatives
            ws_out.data.hamiltonian_derivatives .= data2.hamiltonian_derivatives
            ws_out.data.hamiltonian_second_derivatives .= data2.hamiltonian_second_derivatives
            ws_out.data.energy_differences .= data2.energy_differences
            ws_out.data.spin.hamiltonian_gauge .= ComplexF64(0.25, -0.1)
            ws_out.data.spin_velocity.hamiltonian_gauge .= ComplexF64(0.35, 0.05)
            ws_out.data.spin_velocity.hamiltonian_gauge[2, 2, :, :] .= ComplexF64(0.9, -0.15)
            return ws_out
        end
        ws_ssc = _make_spin_ws_pair()
        data_isc = ws_ssc.data
        cfg_eta = (denominator_regularization = 1.0e-3,)
        for (occ_val, d_val) in (
            (0.0, Inf),
            (-0.0, 1.0),
            (1.0, -0.0),
            (-nextfloat(0.0), 0.5),
            (NaN, 0.0),
            (nextfloat(0.0), 0.5),
            (1.0, 0.25),
        )
            occ = zeros(Float64, 2, 2)
            occ[1, 2] = occ_val
            delta = zeros(Float64, 2, 2, 2)
            delta[1, 1, 2] = d_val
            tscreen_dense = (
                occupation_differences = occ,
                delta = delta,
                use_active_pair_list = false,
                active_pair_mask = nothing,
                active_pairs_nmajor = NTuple{2, Int}[],
                active_pairs_mmajor = NTuple{2, Int}[],
                derivative_required_pairs_nmajor = NTuple{2, Int}[],
                active_pairs_nmajor_length = 0,
                active_pairs_mmajor_length = 0,
                derivative_required_pairs_nmajor_length = 0,
            )
            # (4) Conventional SC production entry
            t_sc_sel = zeros(ComplexF64, 2, 3, 3, 3)
            RR._accumulate_selected_conventional_shift_current!(
                t_sc_sel,
                NTuple{3, Int}[(1, 2, 2)],
                ws_sc,
                data2,
                tscreen_dense,
                pref,
                1,
                2,
                2,
                3,
            )
            k_sc_f = zeros(ComplexF64, 2, 2, 3, 3, 3)
            g_sc_f = zeros(ComplexF64, 2, 2, 3, 3)
            RSP.compute_conventional_shift_current_kernel!(k_sc_f, g_sc_f, data2, 1, 2, 2, 3)
            t_sc_full = zeros(ComplexF64, 2, 3, 3, 3)
            RSP.accumulate_conventional_response!(t_sc_full, k_sc_f, occ, delta, pref, 1, 2, 3)
            @test _exact_complex_eq(t_sc_sel[1, 1, 2, 2], t_sc_full[1, 1, 2, 2])
            @test _exact_complex_eq(t_sc_sel[2, 1, 2, 2], t_sc_full[2, 1, 2, 2])

            # (5) Injection Current production entry
            ic_kern = zeros(ComplexF64, 2, 2, 3, 3, 3)
            t_ic_sel = zeros(ComplexF64, 2, 3, 3, 3)
            RR._accumulate_selected_injection_current!(
                t_ic_sel,
                Vector{Int}[[1, 2, 2]],
                NTuple{3, Int}[(1, 2, 2)],
                ic_kern,
                data2,
                tscreen_dense,
                pref,
                1,
                2,
                3,
            )
            ic_kern_f = zeros(ComplexF64, 2, 2, 3, 3, 3)
            RSP.compute_injection_current_kernel!(ic_kern_f, data2, 1, 2, 3)
            t_ic_full = zeros(ComplexF64, 2, 3, 3, 3)
            RSP.accumulate_injection_current_response!(
                t_ic_full,
                ic_kern_f,
                occ,
                delta,
                pref,
                1,
                2,
                3,
            )
            @test _exact_complex_eq(t_ic_sel[1, 1, 2, 2], t_ic_full[1, 1, 2, 2])
            @test _exact_complex_eq(t_ic_sel[2, 1, 2, 2], t_ic_full[2, 1, 2, 2])

            # (6) Injection Spin Current production entry
            isc_kern = zeros(ComplexF64, 2, 2, 3, 3, 3, 3)
            t_isc_sel = zeros(ComplexF64, 2, 3, 3, 3, 3)
            RR._accumulate_selected_injection_spin_current!(
                t_isc_sel,
                Vector{Int}[[1, 2, 2, 3]],
                NTuple{4, Int}[(1, 2, 2, 3)],
                isc_kern,
                data_isc,
                tscreen_dense,
                pref,
                1,
                2,
                3,
            )
            isc_kern_f = zeros(ComplexF64, 2, 2, 3, 3, 3, 3)
            RSP.compute_injection_spin_current_kernel!(isc_kern_f, data_isc, 1, 2, 3)
            t_isc_full = zeros(ComplexF64, 2, 3, 3, 3, 3)
            RSP.accumulate_injection_spin_current_response!(
                t_isc_full,
                isc_kern_f,
                occ,
                delta,
                pref,
                1,
                2,
                3,
            )
            @test _exact_complex_eq(t_isc_sel[1, 1, 2, 2, 3], t_isc_full[1, 1, 2, 2, 3])
            @test _exact_complex_eq(t_isc_sel[2, 1, 2, 2, 3], t_isc_full[2, 1, 2, 2, 3])

            # (7) Shift Spin Current production entry
            t_ssc_sel = zeros(ComplexF64, 2, 3, 3, 3, 3)
            RR._accumulate_selected_shift_spin_current!(
                t_ssc_sel,
                Vector{Int}[[1, 2, 2, 3]],
                NTuple{4, Int}[(1, 2, 2, 3)],
                ws_ssc,
                data_isc,
                tscreen_dense,
                cfg_eta,
                pref,
                1,
                2,
                3,
            )
            ws_ssc_f = _make_spin_ws_pair()
            RSP.compute_shift_spin_current_vertices!(
                ws_ssc_f,
                cfg_eta.denominator_regularization,
                3,
            )
            RSP.compute_shift_spin_current_kernel!(ws_ssc_f, 1, 2, 3)
            t_ssc_full = zeros(ComplexF64, 2, 3, 3, 3, 3)
            RSP.accumulate_shift_spin_current_response!(
                t_ssc_full,
                ws_ssc_f.response_kernel,
                occ,
                delta,
                data_isc.energy_differences,
                cfg_eta.denominator_regularization,
                pref,
                1,
                2,
                3,
            )
            @test _exact_complex_eq(t_ssc_sel[1, 1, 2, 2, 3], t_ssc_full[1, 1, 2, 2, 3])
            @test _exact_complex_eq(t_ssc_sel[2, 1, 2, 2, 3], t_ssc_full[2, 1, 2, 2, 3])
        end
    end

    # 2. S-P1-02, S-P1-03, S-P1-05: Band-window pair bounds, failure atomicity, dual-source consistency,
    #    and 64-orbital 32-band-window bidirectional-overlap GEMM strategy parity
    let
        nw = 64
        bs = 17
        be = 48
        lat64 = Float64[4.0 0.0 0.0; 0.0 4.2 0.0; 0.0 0.0 4.5]
        rv64 = Int[0 1 -1; 0 0 0; 0 0 0]
        rdeg64 = Int[1, 1, 1]
        hr64 = zeros(ComplexF64, nw, nw, 3)
        rr64 = zeros(ComplexF64, nw, nw, 3, 3)
        en_diag = collect(range(-2.0, 2.0; length = nw))
        for i in 1:nw
            hr64[i, i, 1] = en_diag[i]
            hr64[i, i, 2] = 0.04 * cos(0.2 * i)
            hr64[i, i, 3] = conj(hr64[i, i, 2])
            for a in 1:3
                rr64[i, i, a, 1] = 0.05 * sin(0.3 * i + a)
            end
            if i < nw
                v = ComplexF64(0.03 * sin(0.7 * i), 0.02 * cos(0.5 * i))
                hr64[i, i + 1, 1] = v
                hr64[i + 1, i, 1] = conj(v)
                hr64[i, i + 1, 2] = 0.015 * v
                hr64[i + 1, i, 3] = conj(0.015 * v)
                for a in 1:3
                    rv_a = ComplexF64(0.01 * cos(0.4 * i + a), 0.01 * sin(0.3 * i - a))
                    rr64[i, i + 1, a, 1] = rv_a
                    rr64[i + 1, i, a, 1] = conj(rv_a)
                    rr64[i, i + 1, a, 2] = 0.005 * rv_a
                    rr64[i + 1, i, a, 3] = conj(0.005 * rv_a)
                end
            end
        end
        tb64 = WannierNLQG.Core.TightBindingModel(lat64, nw, 3, rdeg64, rv64, hr64, rr64)
        ecfg64 = RR.EffectiveTaskConfig(
            tasks = [("SC", "Conventional", "Integral")],
            k_mesh = (2, 2, 2),
            fourier_backend = "direct",
            photon_energies = [1.0],
            spatial_dimension = 3,
        )
        plan64 = RR.bundle_matrix_element_plan(RR.validate_config(ecfg64), ecfg64)
        ws64 = ME.prepare_real_space!(ME.MatrixElementWorkspace(tb64, plan64), tb64)
        kdata =
            ME.compute_kpoint!(ws64, tb64, [0.11, 0.23, 0.37]; denominator_regularization = 1e-3)
        k_buf = fill(ComplexF64(7.0, -3.0), nw, nw, 3, 3, 3)
        g_buf = fill(ComplexF64(-2.0, 5.0), nw, nw, 3, 3)
        k_snap = copy(k_buf)
        g_snap = copy(g_buf)
        gd_scratch = RSP._ConventionalGeneralizedDerivativeScratch(nw)

        # (a) S-P1-02: out-of-window pair (1, 20) rejected under :rectangular_gemm without mutating outputs
        @test_throws BoundsError RSP._compute_conventional_shift_current_selected_kernel!(
            k_buf,
            g_buf,
            kdata,
            bs,
            be,
            nw,
            3,
            [(1, 1, 1)];
            active_pairs_nmajor = [(1, 20)],
            active_pair_count = 1,
            _generalized_derivative_scratch = gd_scratch,
            _generalized_derivative_strategy = :rectangular_gemm,
        )
        @test k_buf == k_snap && g_buf == g_snap

        # (b) S-P1-02: inverted band window & active_pair_count == -2 rejected atomically
        @test_throws ArgumentError RSP._compute_conventional_shift_current_selected_kernel!(
            k_buf,
            g_buf,
            kdata,
            be,
            bs,
            nw,
            3,
            [(1, 1, 1)],
        )
        @test_throws ArgumentError RSP._compute_conventional_shift_current_selected_kernel!(
            k_buf,
            g_buf,
            kdata,
            bs,
            be,
            nw,
            3,
            [(1, 1, 1)];
            active_pairs_nmajor = [(bs, bs)],
            active_pair_count = -2,
        )
        @test k_buf == k_snap && g_buf == g_snap

        # (c) S-P1-03: invalid second component [(1,1,1), (1,4,1)] does NOT zero (1,1,1)
        @test_throws BoundsError RSP._compute_conventional_shift_current_selected_kernel!(
            k_buf,
            g_buf,
            kdata,
            bs,
            be,
            nw,
            3,
            [(1, 1, 1), (1, 4, 1)],
        )
        @test k_buf == k_snap && g_buf == g_snap

        # (d) S-P1-03: incompatible GEMM scratch fails BEFORE clearing k_buf / g_buf
        small_gd = RSP._ConventionalGeneralizedDerivativeScratch(8)
        @test_throws DimensionMismatch RSP._compute_conventional_shift_current_selected_kernel!(
            k_buf,
            g_buf,
            kdata,
            bs,
            be,
            nw,
            3,
            [(1, 1, 1)];
            _generalized_derivative_scratch = small_gd,
            _generalized_derivative_strategy = :rectangular_gemm,
        )
        @test k_buf == k_snap && g_buf == g_snap

        # (e) S-P1-02: nmajor/mmajor pair mismatch rejected
        @test_throws ArgumentError RR._validate_active_pair_lists_match(
            [(17, 18), (17, 19)],
            2,
            [(17, 18), (18, 19)],
            2,
            bs,
            be,
        )
        @test RR._validate_active_pair_lists_match(
            [(17, 18), (17, 19), (18, 17)],
            3,
            [(18, 17), (17, 18), (17, 19)],
            3,
            bs,
            be,
        ) == 3

        # (f) S-P1-03: mismatched component_vectors vs component_tuples rejected
        @test_throws ArgumentError RR._validate_selected_component_representations(
            [[1, 1, 2]],
            [(1, 2, 1)],
        )

        # (g) S-P1-05: 64-orbital window 32 (17:48), 512 bidirectional pairs (density = 512/1024 = 0.5 < 0.70)
        #     Verify deduplicated union count == 512 (NOT 1024), so :auto selects :scalar identically to full!
        bidir_pairs = NTuple{2, Int}[]
        for n in bs:(bs + 15), m in (bs + 16):be
            push!(bidir_pairs, (n, m))
            push!(bidir_pairs, (m, n))
        end
        sort!(bidir_pairs)
        @test length(bidir_pairs) == 512
        _, norm_deriv_pairs, norm_deriv_cnt = RSP._normalize_conventional_band_window_and_pairs(
            nw,
            bs,
            be,
            nothing,
            bidir_pairs,
            length(bidir_pairs),
            nothing,
            -1,
        )
        union_cnt = RSP._count_deduplicated_derivative_union_pairs(
            bs,
            be,
            nothing,
            norm_deriv_pairs,
            norm_deriv_cnt,
        )
        @test union_cnt == 512
        @test RSP._select_conventional_generalized_derivative_strategy(nw, 32, union_cnt) ===
              :scalar

        sel_comps = NTuple{3, Int}[(1, 2, 3), (2, 1, 1), (3, 3, 2)]
        for strat in (:auto, :scalar, :rectangular_gemm, :full_gemm)
            kf = zeros(ComplexF64, nw, nw, 3, 3, 3)
            gf = zeros(ComplexF64, nw, nw, 3, 3)
            RSP.compute_conventional_shift_current_kernel!(
                kf,
                gf,
                kdata,
                bs,
                be,
                nw,
                3;
                active_pairs_nmajor = bidir_pairs,
                active_pair_count = length(bidir_pairs),
                derivative_required_pairs_nmajor = bidir_pairs,
                derivative_pair_count = length(bidir_pairs),
                _generalized_derivative_scratch = gd_scratch,
                _generalized_derivative_strategy = strat,
            )
            ks = zeros(ComplexF64, nw, nw, 3, 3, 3)
            gs = zeros(ComplexF64, nw, nw, 3, 3)
            RSP._compute_conventional_shift_current_selected_kernel!(
                ks,
                gs,
                kdata,
                bs,
                be,
                nw,
                3,
                sel_comps;
                active_pairs_nmajor = bidir_pairs,
                active_pair_count = length(bidir_pairs),
                derivative_required_pairs_nmajor = bidir_pairs,
                derivative_pair_count = length(bidir_pairs),
                _generalized_derivative_scratch = gd_scratch,
                _generalized_derivative_strategy = strat,
            )
            for (a, b, c) in sel_comps
                ref_slice = @view kf[bs:be, bs:be, a, b, c]
                got_slice = @view ks[bs:be, bs:be, a, b, c]
                scale = maximum(abs, ref_slice)
                max_err = maximum(abs, got_slice .- ref_slice)
                @test max_err <= max(1e-12 * scale, 1e-13 * scale)
                if strat in (:auto, :scalar)
                    @test max_err == 0.0
                end
            end
        end

        # (h) S-P1-01 end-to-end production helper parity under subnormal underflow (nextfloat(0.0)*0.5 == 0.0) & 0*Inf
        let
            kdata_inf = deepcopy(kdata)
            kdata_inf.position.berry_connection[bs, bs + 1, 2] = ComplexF64(Inf, 0.0)
            occ_sub = zeros(Float64, nw, nw)
            occ_sub[bs, bs + 1] = nextfloat(0.0)
            delta_sub = zeros(Float64, 2, nw, nw)
            delta_sub[1, bs, bs + 1] = 0.5
            delta_sub[2, bs, bs + 1] = Inf
            occ_sub[bs + 1, bs] = 0.0
            delta_sub[2, bs + 1, bs] = Inf
            ws_sc_prod = (
                response_kernel = zeros(ComplexF64, nw, nw, 3, 3, 3),
                generalized_position_derivative = zeros(ComplexF64, nw, nw, 3, 3),
                generalized_derivative_scratch = gd_scratch,
            )
            tscreen = (
                occupation_differences = occ_sub,
                delta = delta_sub,
                use_active_pair_list = false,
                active_pair_mask = nothing,
                active_pairs_nmajor = NTuple{2, Int}[],
                active_pairs_nmajor_length = 0,
                active_pairs_mmajor = NTuple{2, Int}[],
                active_pairs_mmajor_length = 0,
                derivative_required_pairs_nmajor = nothing,
                derivative_required_pairs_nmajor_length = 0,
            )
            t_prod_sel = zeros(ComplexF64, 2, 3, 3, 3)
            RR._accumulate_selected_conventional_shift_current!(
                t_prod_sel,
                NTuple{3, Int}[(1, 2, 2)],
                ws_sc_prod,
                kdata_inf,
                tscreen,
                ComplexF64(1.0, 0.0),
                bs,
                be,
                nw,
                3,
            )
            k_ref_inf = zeros(ComplexF64, nw, nw, 3, 3, 3)
            g_ref_inf = zeros(ComplexF64, nw, nw, 3, 3)
            RSP.compute_conventional_shift_current_kernel!(
                k_ref_inf,
                g_ref_inf,
                kdata_inf,
                bs,
                be,
                nw,
                3;
                _generalized_derivative_scratch = gd_scratch,
            )
            t_prod_full = zeros(ComplexF64, 2, 3, 3, 3)
            RSP.accumulate_conventional_response!(
                t_prod_full,
                k_ref_inf,
                occ_sub,
                delta_sub,
                ComplexF64(1.0, 0.0),
                bs,
                be,
                3,
            )
            @test _exact_complex_eq(t_prod_sel[1, 1, 2, 2], t_prod_full[1, 1, 2, 2])
            @test _exact_complex_eq(t_prod_sel[2, 1, 2, 2], t_prod_full[2, 1, 2, 2])
        end
    end

    # 3. S-P1-09: Mixed pending-lane batch flush failure atomicity
    let
        pending = fill(ComplexF64(-1.0, 0.0), 2, 2)
        pcount = Int[1]
        plane = Int[1]
        btargets = Vector{Vector{Int}}([[1, 2]])
        pslots = Dict(10 => 1, 20 => 2)
        buf1 = ComplexF64[10.0, 20.0]
        buf2_bad = ComplexF64[30.0] # wrong length!
        bufs = Vector{Vector{ComplexF64}}([buf1, buf2_bad])
        buf1_snap = copy(buf1)
        pending[1, 1] = 1.0
        pending[2, 1] = 2.0
        pending_snap = copy(pending)
        pfilled_s = [BitVector([true, false])]
        @test_throws DimensionMismatch RR._lane_block_record_and_flush!(
            pending,
            pcount,
            plane,
            btargets,
            pslots,
            bufs,
            1,
            20,
            1,
            ComplexF64[3.0, 4.0],
            pfilled_s,
        )
        # First target, pending_count, and pending_worker must remain untouched!
        @test buf1 == buf1_snap
        @test pcount[1] == 1
        @test pending == pending_snap

        # Out-of-range ordinal rejected atomically
        pslots_bad = Dict(10 => 1, 20 => 3)
        @test_throws BoundsError RR._lane_block_record_and_flush!(
            pending,
            pcount,
            plane,
            btargets,
            pslots_bad,
            Vector{Vector{ComplexF64}}([buf1, ComplexF64[30.0, 40.0]]),
            1,
            20,
            1,
            ComplexF64[3.0, 4.0],
            pfilled_s,
        )
        @test pcount[1] == 1 && buf1 == buf1_snap
    end

    # 4. D-P2-04: Explicit MPI exception fallback for unsupported exception types (DomainError / KeyError)
    let
        pd = RR._mpi_root_exception_payload(DomainError(-1.0, "c33 domain"), nothing)
        @test pd.kind === :error
        @test occursin("DomainError", pd.message)
        @test_throws ErrorException RR._rethrow_mpi_root_exception(pd.kind, pd.message, pd.extra)
        pk = RR._mpi_root_exception_payload(KeyError(:missing_c33), nothing)
        @test pk.kind === :error
        @test occursin("KeyError", pk.message)
        @test_throws ErrorException RR._rethrow_mpi_root_exception(pk.kind, pk.message, pk.extra)
    end
end

@testset "Phase 3 Commit 3.4 adversarial regressions (R2-P0-02, R2-P1-02..04, R2-P1-06)" begin
    RR = WannierNLQG.WannierNLQGResponses.Runtime
    RSP = WannierNLQG.Responses
    rng34 = MersenneTwister(0x3434)

    # 1. R2-P0-02 + R2-P1-02 + R2-P1-03: Full GEMM invalid derivative_pair_count, over-capacity tail,
    #    oversized 65x65 scratch, duplicate/incomplete explicit deriv list, and unidirectional active pair parity
    let
        nw = 64
        ws = RSP.make_shift_current_conventional_workspace(nw, 1, 3, 1)
        d = ws.data
        d.internal_connection .= randn(rng34, ComplexF64, size(d.internal_connection))
        d.gauge_correction .= randn(rng34, ComplexF64, size(d.gauge_correction))
        d.hamiltonian_derivatives .= randn(rng34, ComplexF64, size(d.hamiltonian_derivatives))
        d.internal_connection_derivatives .=
            randn(rng34, ComplexF64, size(d.internal_connection_derivatives))
        d.hamiltonian_second_derivatives .=
            randn(rng34, ComplexF64, size(d.hamiltonian_second_derivatives))
        d.inverse_energy_differences .= randn(rng34, size(d.inverse_energy_differences))
        d.berry_connection .= randn(rng34, ComplexF64, size(d.berry_connection))

        rk = fill(ComplexF64(5.5, -2.5), nw, nw, 3, 3, 3)
        gd = fill(ComplexF64(-1.25, 3.75), nw, nw, 3, 3)
        rk_snap = copy(rk)
        gd_snap = copy(gd)

        # (a) R2-P0-02 counterexample: derivative_required_pairs_nmajor === nothing with derivative_pair_count = 2
        @test_throws ArgumentError RSP.compute_conventional_shift_current_kernel!(
            rk,
            gd,
            d,
            1,
            nw,
            nw,
            3;
            active_pairs_nmajor = NTuple{2, Int}[(1, 2)],
            active_pair_count = 1,
            derivative_required_pairs_nmajor = nothing,
            derivative_pair_count = 2,
            _generalized_derivative_scratch = ws.generalized_derivative_scratch,
            _generalized_derivative_strategy = :full_gemm,
        )
        @test rk == rk_snap && gd == gd_snap

        # (b) R2-P1-02 counterexample: 65x65 GEMM scratch paired with 64x64 matrices must fail BEFORE clearing outputs
        oversized_scratch = RSP._ConventionalGeneralizedDerivativeScratch(65)
        @test_throws DimensionMismatch RSP.compute_conventional_shift_current_kernel!(
            rk,
            gd,
            d,
            1,
            nw,
            nw,
            3;
            _generalized_derivative_scratch = oversized_scratch,
            _generalized_derivative_strategy = :full_gemm,
        )
        @test rk == rk_snap && gd == gd_snap
        @test_throws DimensionMismatch RSP._compute_conventional_shift_current_selected_kernel!(
            rk,
            gd,
            d,
            1,
            nw,
            nw,
            3,
            NTuple{3, Int}[(1, 2, 2)];
            _generalized_derivative_scratch = oversized_scratch,
            _generalized_derivative_strategy = :full_gemm,
        )
        @test rk == rk_snap && gd == gd_snap

        # (c) Duplicate explicit derivative list rejected before clearing outputs
        @test_throws ArgumentError RSP.compute_conventional_shift_current_kernel!(
            rk,
            gd,
            d,
            1,
            nw,
            nw,
            3;
            active_pairs_nmajor = NTuple{2, Int}[(1, 2)],
            active_pair_count = 1,
            derivative_required_pairs_nmajor = NTuple{2, Int}[(1, 2), (2, 1), (1, 2)],
            derivative_pair_count = 3,
        )
        @test rk == rk_snap && gd == gd_snap

        # (d) Incomplete explicit derivative list (missing reverse pair (2, 1)) rejected
        @test_throws ArgumentError RSP.compute_conventional_shift_current_kernel!(
            rk,
            gd,
            d,
            1,
            nw,
            nw,
            3;
            active_pairs_nmajor = NTuple{2, Int}[(1, 2)],
            active_pair_count = 1,
            derivative_required_pairs_nmajor = NTuple{2, Int}[(1, 2)],
            derivative_pair_count = 1,
        )
        @test rk == rk_snap && gd == gd_snap

        # (e) Over-capacity active_pairs_nmajor with invalid tail beyond active_pair_count succeeds cleanly
        #     and unidirectional [(1, 2)] without derivative list agrees across full scalar, full GEMM, and selected!
        overcap_pairs = NTuple{2, Int}[(1, 2), (999, 999)]
        rk_fs = zeros(ComplexF64, nw, nw, 3, 3, 3)
        gd_fs = zeros(ComplexF64, nw, nw, 3, 3)
        rk_fg = zeros(ComplexF64, nw, nw, 3, 3, 3)
        gd_fg = zeros(ComplexF64, nw, nw, 3, 3)
        rk_ss = zeros(ComplexF64, nw, nw, 3, 3, 3)
        gd_ss = zeros(ComplexF64, nw, nw, 3, 3)
        RSP.compute_conventional_shift_current_kernel!(
            rk_fs,
            gd_fs,
            d,
            1,
            nw,
            nw,
            3;
            active_pairs_nmajor = overcap_pairs,
            active_pair_count = 1,
            _generalized_derivative_strategy = :scalar,
        )
        RSP.compute_conventional_shift_current_kernel!(
            rk_fg,
            gd_fg,
            d,
            1,
            nw,
            nw,
            3;
            active_pairs_nmajor = overcap_pairs,
            active_pair_count = 1,
            _generalized_derivative_scratch = ws.generalized_derivative_scratch,
            _generalized_derivative_strategy = :full_gemm,
        )
        RSP._compute_conventional_shift_current_selected_kernel!(
            rk_ss,
            gd_ss,
            d,
            1,
            nw,
            nw,
            3,
            NTuple{3, Int}[(1, 2, 3), (2, 1, 1)];
            active_pairs_nmajor = overcap_pairs,
            active_pair_count = 1,
            _generalized_derivative_strategy = :scalar,
        )
        # Unidirectional (1, 2) must compute nonzero reverse derivative (2, 1) identically in full and selected
        @test gd_fs[2, 1, 2, 1] != 0.0
        @test rk_fs[1, 2, 1, 2, 3] == rk_ss[1, 2, 1, 2, 3]
        @test rk_fs[1, 2, 2, 1, 1] == rk_ss[1, 2, 2, 1, 1]
        @test isapprox(rk_fg[1, 2, 1, 2, 3], rk_fs[1, 2, 1, 2, 3]; rtol = 1e-12, atol = 1e-12)
        @test isapprox(rk_fg[1, 2, 2, 1, 1], rk_fs[1, 2, 2, 1, 1]; rtol = 1e-12, atol = 1e-12)
    end

    # 2. R2-P1-04: IntegralSymmetryReductionCache detects swapped same-shape plan, in-place basis sign flip,
    #    and in-place raw_component_indices reordering
    let
        mz_op = WannierNLQG.IO.ResponseSymmetryOperation(
            Int[1 0 0; 0 1 0; 0 0 -1],
            zeros(3),
            Float64[1 0 0; 0 1 0; 0 0 -1],
            false,
        )
        id_op = WannierNLQG.IO.ResponseSymmetryOperation(
            Matrix{Int}(I, 3, 3),
            zeros(3),
            Matrix{Float64}(I, 3, 3),
            false,
        )
        spec_sc = only(
            RR.validate_config(
                RR.EffectiveTaskConfig(
                    tasks = [("SC", "Conventional", "Integral")],
                    k_mesh = (2, 2, 2),
                    fourier_backend = "direct",
                    photon_energies = [0.5, 1.0],
                    spatial_dimension = 3,
                    tensor_indices = (1, 1, 1),
                ),
            ),
        )
        plan_a = RR._response_tensor_symmetry_plan(
            spec_sc.quantity,
            3,
            [id_op, mz_op];
            numerical_reduction = true,
        )
        plan_b = RR._response_tensor_symmetry_plan(
            spec_sc.quantity,
            3,
            [id_op, mz_op];
            numerical_reduction = true,
        )
        @test plan_a !== nothing && plan_b !== nothing
        nE = 2
        real_c = size(plan_a.basis, 2)
        imag_c = size(plan_a.imaginary_basis, 2)
        acc = RR.IntegralTaskAccumulator(
            spec_sc,
            String[],
            [zeros(ComplexF64, nE, 3, 3, 3)],
            zeros(ComplexF64, nE, 3, 3, 3),
            zeros(ComplexF64, nE, 3, 3, 3),
            plan_a,
            [zeros(ComplexF64, nE, real_c + imag_c)],
            zeros(ComplexF64, nE, real_c + imag_c),
            zeros(ComplexF64, nE, real_c + imag_c),
            [zeros(ComplexF64, nE, 3, 3, 3)],
        )
        # Normal accumulation and reconstruction work cleanly
        something(acc.scratch_data)[1][1, 1, 1, 1] = ComplexF64(1.5, -0.25)
        RR.accumulate_integral_symmetry_coefficients!([acc], 1, 1)
        something(acc.global_coefficients) .= something(acc.worker_coefficients)[1]
        RR.reconstruct_integral_symmetry_tensor!(acc)
        @test isapprox(acc.global_data[1, 1, 1, 1], ComplexF64(1.5, 0.0); atol = 1e-12)

        # Swapping to a same-shape distinct plan_b must fail in both accumulate & reconstruct
        acc.tensor_symmetry_plan = plan_b
        @test_throws ArgumentError RR.accumulate_integral_symmetry_coefficients!([acc], 1, 1)
        @test_throws ArgumentError RR.reconstruct_integral_symmetry_tensor!(acc)
        acc.tensor_symmetry_plan = plan_a

        # In-place basis sign flip on plan_a must be caught
        orig_col1 = copy(plan_a.basis[:, 1])
        plan_a.basis[:, 1] .*= -1.0
        try
            @test_throws ArgumentError RR.accumulate_integral_symmetry_coefficients!([acc], 1, 1)
            @test_throws ArgumentError RR.reconstruct_integral_symmetry_tensor!(acc)
        finally
            plan_a.basis[:, 1] .= orig_col1
        end

        # In-place raw_component_indices swap on plan_a must be caught
        if length(plan_a.raw_component_indices) >= 2
            r1, r2 = plan_a.raw_component_indices[1], plan_a.raw_component_indices[2]
            plan_a.raw_component_indices[1], plan_a.raw_component_indices[2] = r2, r1
            try
                @test_throws ArgumentError RR.accumulate_integral_symmetry_coefficients!(
                    [acc],
                    1,
                    1,
                )
                @test_throws ArgumentError RR.reconstruct_integral_symmetry_tensor!(acc)
            finally
                plan_a.raw_component_indices[1], plan_a.raw_component_indices[2] = r1, r2
            end
        end
    end

    # 3. R2-P1-06: Mixed pending-lane duplicate slot and distinct-lane alias rejection (atomicity preserved)
    let
        pending = fill(ComplexF64(-1.0, 0.0), 2, 2)
        pcount = Int[0]
        plane = Int[0]
        pfilled = [falses(2)]
        btargets = Vector{Vector{Int}}([[1, 2]])
        pslots_dup = Dict(101 => 1, 102 => 1)
        buf1 = ComplexF64[10.0, 20.0]
        buf2 = ComplexF64[30.0, 40.0]
        bufs = Vector{Vector{ComplexF64}}([buf1, buf2])
        b1_snap = copy(buf1);
        b2_snap = copy(buf2)

        # (a) 10-arg call rejects non-bijective single-batch point_slots immediately
        @test_throws ArgumentError RR._lane_block_record_and_flush!(
            pending,
            pcount,
            plane,
            btargets,
            pslots_dup,
            bufs,
            1,
            101,
            1,
            ComplexF64[1.0, 2.0],
        )
        @test pcount[1] == 0 && buf1 == b1_snap && buf2 == b2_snap

        # (b) 11-arg call with pending_filled rejects duplicate slot on second write atomically
        RR._lane_block_record_and_flush!(
            pending,
            pcount,
            plane,
            btargets,
            pslots_dup,
            bufs,
            1,
            101,
            1,
            ComplexF64[1.0, 2.0],
            pfilled,
        )
        @test pcount[1] == 1 && pfilled[1][1] && !pfilled[1][2]
        pending_snap = copy(pending)
        @test_throws ArgumentError RR._lane_block_record_and_flush!(
            pending,
            pcount,
            plane,
            btargets,
            pslots_dup,
            bufs,
            1,
            102,
            1,
            ComplexF64[3.0, 4.0],
            pfilled,
        )
        @test pcount[1] == 1 && pending == pending_snap && buf1 == b1_snap && buf2 == b2_snap

        # (c) Distinct-lane aliased buffers rejected atomically on flush
        pslots_ok = Dict(101 => 1, 102 => 2)
        bufs_alias = Vector{Vector{ComplexF64}}([buf1, buf1])
        @test_throws ArgumentError RR._lane_block_record_and_flush!(
            pending,
            pcount,
            plane,
            btargets,
            pslots_ok,
            bufs_alias,
            1,
            102,
            1,
            ComplexF64[3.0, 4.0],
            pfilled,
        )
        @test pcount[1] == 1 && pending == pending_snap && buf1 == b1_snap
    end
end

@testset "Phase 3 Commit 3.5 adversarial regressions (Audit #3 P0-01..03, P1-01..03)" begin
    RR = WannierNLQG.WannierNLQGResponses.Runtime
    RSP = WannierNLQG.Responses
    ME = WannierNLQG.MatrixElements
    rng35 = MersenneTwister(0x3535)

    # 1. P0-01: Single canonical bidirectional band-pair union across full-window, mask-only, active-list, and GEMM/scalar/selected
    let
        nw = 64
        ws = RSP.make_shift_current_conventional_workspace(nw, 1, 3, 1)
        d = ws.data
        fill!(d.internal_connection, 0.0 + 0.0im)
        fill!(d.gauge_correction, 0.0 + 0.0im)
        fill!(d.hamiltonian_derivatives, 0.0 + 0.0im)
        fill!(d.internal_connection_derivatives, 0.0 + 0.0im)
        fill!(d.hamiltonian_second_derivatives, 0.0 + 0.0im)
        fill!(d.inverse_energy_differences, 0.0)
        fill!(d.berry_connection, 0.0 + 0.0im)
        # Audit #3 exact analytic setup: D12=i, D21=-i, r21=r12=1 => -i*(D12*r21 - D21*r12) = 2.0
        d.internal_connection_derivatives[1, 2, 1, 1] = 1.0im
        d.internal_connection_derivatives[2, 1, 1, 1] = -1.0im
        d.berry_connection[1, 2, 1] = 1.0 + 0.0im
        d.berry_connection[2, 1, 1] = 1.0 + 0.0im

        rk = fill(ComplexF64(9.0, -4.0), nw, nw, 3, 3, 3)
        gd = fill(ComplexF64(-3.0, 7.0), nw, nw, 3, 3)
        rk_snap = copy(rk)
        gd_snap = copy(gd)

        # (a) Full window + empty explicit derivative list rejected with zero write
        @test_throws ArgumentError RSP.compute_conventional_shift_current_kernel!(
            rk,
            gd,
            d,
            1,
            nw,
            nw,
            3;
            derivative_required_pairs_nmajor = NTuple{2, Int}[],
            _generalized_derivative_scratch = ws.generalized_derivative_scratch,
            _generalized_derivative_strategy = :full_gemm,
        )
        @test rk == rk_snap && gd == gd_snap

        # (b) Mask-only + empty, missing-reverse, and extraneous superset derivative lists rejected with zero write
        mask12 = falses(nw, nw)
        mask12[1, 2] = true
        for bad_deriv in
            (NTuple{2, Int}[], NTuple{2, Int}[(1, 2)], NTuple{2, Int}[(1, 2), (2, 1), (3, 4)])
            @test_throws ArgumentError RSP.compute_conventional_shift_current_kernel!(
                rk,
                gd,
                d,
                1,
                nw,
                nw,
                3;
                active_pair_mask = mask12,
                derivative_required_pairs_nmajor = bad_deriv,
                _generalized_derivative_scratch = ws.generalized_derivative_scratch,
                _generalized_derivative_strategy = :full_gemm,
            )
            @test rk == rk_snap && gd == gd_snap
            @test_throws ArgumentError RSP._compute_conventional_shift_current_selected_kernel!(
                rk,
                gd,
                d,
                1,
                nw,
                nw,
                3,
                NTuple{3, Int}[(1, 1, 1)];
                active_pair_mask = mask12,
                derivative_required_pairs_nmajor = bad_deriv,
                _generalized_derivative_scratch = ws.generalized_derivative_scratch,
                _generalized_derivative_strategy = :full_gemm,
            )
            @test rk == rk_snap && gd == gd_snap
        end

        # (c) Audit #3 reverse example: 1 active pair with full-window superset derivative list rejected
        full_pairs = [(n, m) for n in 1:nw for m in 1:nw]
        @test_throws ArgumentError RSP.compute_conventional_shift_current_kernel!(
            rk,
            gd,
            d,
            1,
            nw,
            nw,
            3;
            active_pairs_nmajor = NTuple{2, Int}[(1, 2)],
            active_pair_count = 1,
            derivative_required_pairs_nmajor = full_pairs,
            derivative_pair_count = length(full_pairs),
            _generalized_derivative_scratch = ws.generalized_derivative_scratch,
            _generalized_derivative_strategy = :auto,
        )
        @test rk == rk_snap && gd == gd_snap

        # (d) Valid equivalent full/mask/list calls agree identically across scalar, full_gemm, rectangular_gemm, and selected (= 2.0)
        valid_deriv12 = NTuple{2, Int}[(1, 2), (2, 1)]
        for strat in (:scalar, :full_gemm, :rectangular_gemm)
            rk_full_w = zeros(ComplexF64, nw, nw, 3, 3, 3)
            gd_full_w = zeros(ComplexF64, nw, nw, 3, 3)
            RSP.compute_conventional_shift_current_kernel!(
                rk_full_w,
                gd_full_w,
                d,
                1,
                nw,
                nw,
                3;
                derivative_required_pairs_nmajor = full_pairs,
                _generalized_derivative_scratch = ws.generalized_derivative_scratch,
                _generalized_derivative_strategy = strat,
            )
            rk_mask = zeros(ComplexF64, nw, nw, 3, 3, 3)
            gd_mask = zeros(ComplexF64, nw, nw, 3, 3)
            RSP.compute_conventional_shift_current_kernel!(
                rk_mask,
                gd_mask,
                d,
                1,
                nw,
                nw,
                3;
                active_pair_mask = mask12,
                derivative_required_pairs_nmajor = valid_deriv12,
                _generalized_derivative_scratch = ws.generalized_derivative_scratch,
                _generalized_derivative_strategy = strat,
            )
            rk_sel = zeros(ComplexF64, nw, nw, 3, 3, 3)
            gd_sel = zeros(ComplexF64, nw, nw, 3, 3)
            RSP._compute_conventional_shift_current_selected_kernel!(
                rk_sel,
                gd_sel,
                d,
                1,
                nw,
                nw,
                3,
                NTuple{3, Int}[(1, 1, 1)];
                active_pair_mask = mask12,
                derivative_required_pairs_nmajor = valid_deriv12,
                _generalized_derivative_scratch = ws.generalized_derivative_scratch,
                _generalized_derivative_strategy = strat,
            )
            @test rk_full_w[1, 2, 1, 1, 1] == ComplexF64(2.0, 0.0)
            @test rk_mask[1, 2, 1, 1, 1] == ComplexF64(2.0, 0.0)
            @test rk_sel[1, 2, 1, 1, 1] == ComplexF64(2.0, 0.0)
        end
    end

    # 2. P0-02: Full write x read alias guard (direct internal_connection_derivatives alias + 64-bit reinterpret pair-list alias)
    let
        nw = 3
        ws = RSP.make_shift_current_conventional_workspace(nw, 1, 3, 1)
        d = ws.data
        d.internal_connection .= randn(rng35, ComplexF64, size(d.internal_connection))
        d.gauge_correction .= randn(rng35, ComplexF64, size(d.gauge_correction))
        d.hamiltonian_derivatives .= randn(rng35, ComplexF64, size(d.hamiltonian_derivatives))
        d.internal_connection_derivatives .=
            randn(rng35, ComplexF64, size(d.internal_connection_derivatives))
        d.hamiltonian_second_derivatives .=
            randn(rng35, ComplexF64, size(d.hamiltonian_second_derivatives))
        d.inverse_energy_differences .= randn(rng35, size(d.inverse_energy_differences))
        d.berry_connection .= randn(rng35, ComplexF64, size(d.berry_connection))

        rk = fill(ComplexF64(4.25, -1.75), nw, nw, 3, 3, 3)
        gd = fill(ComplexF64(-2.5, 6.25), nw, nw, 3, 3)
        rk_snap = copy(rk)
        icd_snap = copy(d.internal_connection_derivatives)

        # (a) Audit #3 exact direct alias: generalized_position_derivative === d.internal_connection_derivatives
        @test_throws ArgumentError RSP.compute_conventional_shift_current_kernel!(
            rk,
            d.internal_connection_derivatives,
            d,
            1,
            nw,
            nw,
            3,
        )
        @test rk == rk_snap && d.internal_connection_derivatives == icd_snap
        @test_throws ArgumentError RSP._compute_conventional_shift_current_selected_kernel!(
            rk,
            d.internal_connection_derivatives,
            d,
            1,
            nw,
            nw,
            3,
            NTuple{3, Int}[(1, 1, 1)],
        )
        @test rk == rk_snap && d.internal_connection_derivatives == icd_snap

        # (b) Audit #3 exact 64-bit reinterpret(NTuple{2,Int}, vec(rk)) alias as active_pairs_nmajor and derivative list
        if Sys.WORD_SIZE == 64
            rk_alias = fill(ComplexF64(1.0, 2.0), nw, nw, 3, 3, 3)
            reint_pairs = view(reinterpret(NTuple{2, Int}, vec(rk_alias)), 1:1)
            reint_pairs[1] = (1, 2)
            rk_alias_bytes_before = copy(reinterpret(UInt8, vec(rk_alias)))
            gd_snap = copy(gd)
            @test_throws ArgumentError RSP.compute_conventional_shift_current_kernel!(
                rk_alias,
                gd,
                d,
                1,
                nw,
                nw,
                3;
                active_pairs_nmajor = reint_pairs,
                active_pair_count = 1,
            )
            @test reinterpret(UInt8, vec(rk_alias)) == rk_alias_bytes_before
            @test reint_pairs[1] == (1, 2) && gd == gd_snap
            @test_throws ArgumentError RSP._compute_conventional_shift_current_selected_kernel!(
                rk_alias,
                gd,
                d,
                1,
                nw,
                nw,
                3,
                NTuple{3, Int}[(1, 1, 1)];
                active_pairs_nmajor = reint_pairs,
                active_pair_count = 1,
            )
            @test reinterpret(UInt8, vec(rk_alias)) == rk_alias_bytes_before
            @test reint_pairs[1] == (1, 2) && gd == gd_snap

            # Alias via derivative_required_pairs_nmajor against generalized_position_derivative
            gd_alias = fill(ComplexF64(3.0, -1.0), nw, nw, 3, 3)
            reint_deriv = view(reinterpret(NTuple{2, Int}, vec(gd_alias)), 1:2)
            reint_deriv[1] = (1, 2)
            reint_deriv[2] = (2, 1)
            gd_alias_bytes_before = copy(reinterpret(UInt8, vec(gd_alias)))
            @test_throws ArgumentError RSP.compute_conventional_shift_current_kernel!(
                rk,
                gd_alias,
                d,
                1,
                nw,
                nw,
                3;
                active_pairs_nmajor = NTuple{2, Int}[(1, 2)],
                active_pair_count = 1,
                derivative_required_pairs_nmajor = reint_deriv,
                derivative_pair_count = 2,
            )
            @test reinterpret(UInt8, vec(gd_alias)) == gd_alias_bytes_before
            @test rk == rk_snap
        end
    end

    # 3. P0-03: Shared full workspace capability / virtual-band / Cartesian-axis validation across scalar and GEMM
    let
        nw = 3
        ws = RSP.make_shift_current_conventional_workspace(nw, 1, 3, 1)
        d = ws.data
        rk = fill(ComplexF64(2.5, -1.5), nw, nw, 3, 3, 3)
        gd = fill(ComplexF64(1.25, 0.75), nw, nw, 3, 3)
        rk_snap = copy(rk)
        gd_snap = copy(gd)

        # (a) Audit #3 exact short virtual-band axis: d.position.internal_connection = 2x2x3 in 3-band workspace (even with band_end=2)
        orig_ic = d.position.internal_connection
        d.position.internal_connection = zeros(ComplexF64, 2, 2, 3)
        try
            for strat in (:scalar, :full_gemm, :rectangular_gemm)
                @test_throws DimensionMismatch RSP.compute_conventional_shift_current_kernel!(
                    rk,
                    gd,
                    d,
                    1,
                    2,
                    nw,
                    3;
                    _generalized_derivative_scratch = ws.generalized_derivative_scratch,
                    _generalized_derivative_strategy = strat,
                )
                @test rk == rk_snap && gd == gd_snap
                @test_throws DimensionMismatch RSP._compute_conventional_shift_current_selected_kernel!(
                    rk,
                    gd,
                    d,
                    1,
                    2,
                    nw,
                    3,
                    NTuple{3, Int}[(3, 1, 3)];
                    _generalized_derivative_scratch = ws.generalized_derivative_scratch,
                    _generalized_derivative_strategy = strat,
                )
                @test rk == rk_snap && gd == gd_snap
            end
        finally
            d.position.internal_connection = orig_ic
        end

        # (b) Short Cartesian axis on internal_connection (3x3x2 with spatial_dimension=3)
        d.position.internal_connection = zeros(ComplexF64, 3, 3, 2)
        try
            @test_throws DimensionMismatch RSP.compute_conventional_shift_current_kernel!(
                rk,
                gd,
                d,
                1,
                nw,
                nw,
                3,
            )
            @test rk == rk_snap && gd == gd_snap
            @test_throws DimensionMismatch RSP._compute_conventional_shift_current_selected_kernel!(
                rk,
                gd,
                d,
                1,
                nw,
                nw,
                3,
                NTuple{3, Int}[(1, 2, 3)],
            )
            @test rk == rk_snap && gd == gd_snap
        finally
            d.position.internal_connection = orig_ic
        end

        # (c) Missing capability (internal_connection_derivatives === nothing)
        d_missing = deepcopy(d)
        pos_missing = ME.PositionMatrixData(
            d_missing.position.wannier_gauge,
            d_missing.position.internal_connection,
            d_missing.position.wannier_connection_derivatives,
            nothing,
            d_missing.position.inverse_energy_differences,
            d_missing.position.gauge_correction,
            d_missing.position.berry_connection,
            d_missing.position.wannier_curvature,
            d_missing.position.hamiltonian_curvature,
            d_missing.position.velocity_vertices,
            d_missing.position.source_gauge_hamiltonian_derivatives,
            d_missing.position.source_gauge_berry_connection,
            d_missing.position.source_gauge_velocity_vertices,
        )
        d_bad = ME.KPointMatrixData(
            d_missing.spectrum,
            d_missing.fourier_factors,
            d_missing.hamiltonian,
            pos_missing,
            d_missing.spin,
            d_missing.spin_velocity,
            d_missing.computed_mask,
            d_missing.generation,
            d_missing.kpoint,
            d_missing.subspace_position,
            d_missing.spectral_gap_tolerance,
            d_missing.position_regularization_ev,
            d_missing.spin_degeneracy_threshold_ev,
            d_missing.metric_external,
            d_missing.metric_external_generation,
            d_missing.metric_completion_required,
        )
        @test_throws ArgumentError RSP.compute_conventional_shift_current_kernel!(
            rk,
            gd,
            d_bad,
            1,
            nw,
            nw,
            3,
        )
        @test rk == rk_snap && gd == gd_snap
        @test_throws ArgumentError RSP._compute_conventional_shift_current_selected_kernel!(
            rk,
            gd,
            d_bad,
            1,
            nw,
            nw,
            3,
            NTuple{3, Int}[(1, 1, 1)],
        )
        @test rk == rk_snap && gd == gd_snap
    end

    # 4. P1-01: Mixed Fourier atomic phase-factor staging (A -> bad B -> restore A matches fresh provider bit-for-bit)
    let
        lat = Matrix{Float64}(I, 3, 3)
        rv = Int[1 0; 0 1; 0 0]
        hr = zeros(ComplexF64, 2, 2, 2)
        hr[:, :, 1] = ComplexF64[1.0 0.3 + 0.1im; 0.3 - 0.1im -1.0]
        hr[:, :, 2] = ComplexF64[0.2 0.1 - 0.2im; 0.1 + 0.2im 0.4]
        rr_pos = zeros(ComplexF64, 2, 2, 3, 2)
        rr_pos[1, 2, 1, 1] = 0.25 + 0.05im
        rr_pos[2, 1, 1, 1] = 0.25 - 0.05im
        rr_pos[1, 2, 2, 2] = -0.15 + 0.1im
        rr_pos[2, 1, 2, 2] = -0.15 - 0.1im
        tb = WannierNLQG.Core.TightBindingModel(lat, 2, 2, Int[1, 2], rv, hr, rr_pos)
        plan = ME.compile_matrix_plan(
            ME.MatrixElementRequest(
                ME.HAMILTONIAN_DERIVATIVES,
                ME.INTERNAL_CONNECTION;
                spatial_dimension = 3,
            ),
        )
        grid, _ = ME.mixed_fourier_grid(tb, (4, 4, 2); nkdiv = (2, 2, 1), nkfft = (2, 2, 2))
        ws_test = ME.prepare_real_space!(ME.MatrixElementWorkspace(tb, plan), tb)
        ws_ref = ME.prepare_real_space!(ME.MatrixElementWorkspace(tb, plan), tb)
        ME.enable_mixed_fourier!(ws_test, tb, grid)
        ME.enable_mixed_fourier!(ws_ref, tb, grid)
        try
            prov_test = ME._mixed_provider(ws_test)
            # Key A: block (0, 0, 0), delta (0.0, 0.0, 0.0) -> pack group :H
            k_a = Float64[0.0, 0.0, 0.0]
            ME.begin_mixed_kpoint!(ws_test, k_a, (0, 0, 0))
            dest_h = zeros(ComplexF64, 2, 2)
            @test ME._mixed_copy!(dest_h, ws_test, tb, :H, k_a)
            key_a_snap = prov_test.pack_key
            factors_a_snap = copy(prov_test.pack_factors)

            # Switch to Key B (different block -> different phase on r1) with corrupted r_degeneracies:
            # (i) shortened vector, (ii) zero degeneracy, (iii) negative degeneracy
            k_b = Float64[0.25, 0.0, 0.0]
            ME.begin_mixed_kpoint!(ws_test, k_b, (1, 0, 0))
            saved_deg = pop!(tb.r_degeneracies)
            try
                @test_throws DimensionMismatch ME._mixed_copy!(dest_h, ws_test, tb, :H, k_b)
                @test prov_test.pack_key == key_a_snap
                @test prov_test.pack_factors == factors_a_snap
            finally
                push!(tb.r_degeneracies, saved_deg)
            end
            tb.r_degeneracies[2] = 0
            try
                @test_throws ArgumentError ME._mixed_copy!(dest_h, ws_test, tb, :H, k_b)
                @test prov_test.pack_key == key_a_snap
                @test prov_test.pack_factors == factors_a_snap
            finally
                tb.r_degeneracies[2] = saved_deg
            end
            tb.r_degeneracies[2] = -3
            try
                @test_throws ArgumentError ME._mixed_copy!(dest_h, ws_test, tb, :H, k_b)
                @test prov_test.pack_key == key_a_snap
                @test prov_test.pack_factors == factors_a_snap
            finally
                tb.r_degeneracies[2] = saved_deg
            end

            # Restore key A and request another unpacked group (:dH) -> must match fresh provider bit-for-bit
            ME.begin_mixed_kpoint!(ws_test, k_a, (0, 0, 0))
            ME.begin_mixed_kpoint!(ws_ref, k_a, (0, 0, 0))
            dh_test = zeros(ComplexF64, 2, 2, 3)
            dh_ref = zeros(ComplexF64, 2, 2, 3)
            @test ME._mixed_copy!(dh_test, ws_test, tb, :dH, k_a)
            @test ME._mixed_copy!(dh_ref, ws_ref, tb, :dH, k_a)
            @test dh_test == dh_ref
            @test maximum(abs, dh_test .- dh_ref) == 0.0
        finally
            ME.disable_mixed_fourier!(ws_test)
            ME.disable_mixed_fourier!(ws_ref)
        end
    end

    # 5. P1-02: Multi-point pending batch requires pending_filled, validates fixed width and aliases on FIRST write
    let
        pending = fill(ComplexF64(-9.0, 0.0), 2, 2)
        pcount = Int[0]
        plane = Int[0]
        pfilled = [falses(2)]
        btargets = Vector{Vector{Int}}([[1, 2]])
        pslots_bij = Dict(101 => 1, 102 => 2)
        buf1 = ComplexF64[10.0, 20.0]
        buf2 = ComplexF64[30.0, 40.0]
        bufs = Vector{Vector{ComplexF64}}([buf1, buf2])
        p_snap = copy(pending)
        b1_snap = copy(buf1)
        b2_snap = copy(buf2)

        # (a) Multi-point batch omitting pending_filled is rejected immediately even for bijective point_slots
        @test_throws ArgumentError RR._lane_block_record_and_flush!(
            pending,
            pcount,
            plane,
            btargets,
            pslots_bij,
            bufs,
            1,
            101,
            1,
            ComplexF64[1.0, 2.0],
        )
        @test pcount[1] == 0 &&
              plane[1] == 0 &&
              pending == p_snap &&
              buf1 == b1_snap &&
              buf2 == b2_snap

        # (b) Audit #3 mixed-width counterexample: buffers len 2, first call value len 1 rejected ON FIRST CALL
        @test_throws DimensionMismatch RR._lane_block_record_and_flush!(
            pending,
            pcount,
            plane,
            btargets,
            pslots_bij,
            bufs,
            1,
            101,
            1,
            ComplexF64[1.0],
            pfilled,
        )
        @test pcount[1] == 0 &&
              plane[1] == 0 &&
              !any(pfilled[1]) &&
              pending == p_snap &&
              buf1 == b1_snap

        # (c) First call pending_worker overlapping buffers[1] rejected ON FIRST CALL with zero write
        bufs_overlap = Vector{AbstractVector{ComplexF64}}([view(pending, :, 1), buf2])
        @test_throws ArgumentError RR._lane_block_record_and_flush!(
            pending,
            pcount,
            plane,
            btargets,
            pslots_bij,
            bufs_overlap,
            1,
            101,
            1,
            ComplexF64[1.0, 2.0],
            pfilled,
        )
        @test pcount[1] == 0 &&
              plane[1] == 0 &&
              !any(pfilled[1]) &&
              pending == p_snap &&
              buf2 == b2_snap
    end

    # 6. P1-03: IntegralTaskAccumulator symmetry state validation (half-empty, 10-arg bad cols, reconstruct sentinel, two-phase accumulate)
    let
        mz_op = WannierNLQG.IO.ResponseSymmetryOperation(
            Int[1 0 0; 0 1 0; 0 0 -1],
            zeros(3),
            Float64[1 0 0; 0 1 0; 0 0 -1],
            false,
        )
        id_op = WannierNLQG.IO.ResponseSymmetryOperation(
            Matrix{Int}(I, 3, 3),
            zeros(3),
            Matrix{Float64}(I, 3, 3),
            false,
        )
        spec_sc = only(
            RR.validate_config(
                RR.EffectiveTaskConfig(
                    tasks = [("SC", "Conventional", "Integral")],
                    k_mesh = (2, 2, 2),
                    fourier_backend = "direct",
                    photon_energies = [0.5, 1.0],
                    spatial_dimension = 3,
                    tensor_indices = (1, 1, 1),
                ),
            ),
        )
        plan_sc = RR._response_tensor_symmetry_plan(
            spec_sc.quantity,
            3,
            [id_op, mz_op];
            numerical_reduction = true,
        )
        nE = 2
        nc = size(plan_sc.basis, 2) + size(plan_sc.imaginary_basis, 2)
        @test nc >= 2

        # (a) 10-arg constructor rejects global_coefficients with 1 fewer column immediately
        @test_throws DimensionMismatch RR.IntegralTaskAccumulator(
            spec_sc,
            String[],
            [zeros(ComplexF64, nE, 3, 3, 3)],
            zeros(ComplexF64, nE, 3, 3, 3),
            zeros(ComplexF64, nE, 3, 3, 3),
            plan_sc,
            [zeros(ComplexF64, nE, nc)],
            zeros(ComplexF64, nE, nc),
            zeros(ComplexF64, nE, nc - 1),
            [zeros(ComplexF64, nE, 3, 3, 3)],
        )

        # Build two valid symmetry accumulators
        mk_acc() = RR.IntegralTaskAccumulator(
            spec_sc,
            String[],
            [zeros(ComplexF64, nE, 3, 3, 3)],
            zeros(ComplexF64, nE, 3, 3, 3),
            fill(ComplexF64(7.75, -2.25), nE, 3, 3, 3),
            plan_sc,
            [fill(ComplexF64(1.25, 0.5), nE, nc)],
            zeros(ComplexF64, nE, nc),
            zeros(ComplexF64, nE, nc),
            [fill(ComplexF64(0.5, 0.25), nE, 3, 3, 3)],
        )
        acc1 = mk_acc()
        acc2 = mk_acc()

        # (b) reconstruct_integral_symmetry_tensor! rejects short global_coefficients WITHOUT zeroing global_data sentinel
        gd_sentinel = copy(acc1.global_data)
        orig_gc = acc1.global_coefficients
        acc1.global_coefficients = zeros(ComplexF64, nE, nc - 1)
        try
            @test_throws DimensionMismatch RR.reconstruct_integral_symmetry_tensor!(acc1)
            @test acc1.global_data == gd_sentinel
        finally
            acc1.global_coefficients = orig_gc
        end

        # (c) Half-empty states (plan===nothing with cache, or cache===nothing with plan) rejected everywhere
        orig_plan = acc1.tensor_symmetry_plan
        orig_cache = acc1.symmetry_reduction_cache
        acc1.tensor_symmetry_plan = nothing
        try
            @test_throws ArgumentError RR.reconstruct_integral_symmetry_tensor!(acc1)
            @test acc1.global_data == gd_sentinel
            @test_throws ArgumentError RR.accumulate_integral_symmetry_coefficients!([acc1], 1, 1)
            @test_throws ArgumentError RR.prepare_integral_symmetry_scratch!([acc1], 1)
            @test_throws ArgumentError RR.integral_accumulator_target(acc1, 1, 1)
            @test_throws ArgumentError RR.integral_symmetry_component_tuples_3(acc1)
        finally
            acc1.tensor_symmetry_plan = orig_plan
        end
        acc1.symmetry_reduction_cache = nothing
        try
            @test_throws ArgumentError RR.reconstruct_integral_symmetry_tensor!(acc1)
            @test acc1.global_data == gd_sentinel
            @test_throws ArgumentError RR.accumulate_integral_symmetry_coefficients!([acc1], 1, 1)
            @test_throws ArgumentError RR.prepare_integral_symmetry_scratch!([acc1], 1)
            @test_throws ArgumentError RR.integral_accumulator_target(acc1, 1, 1)
            @test_throws ArgumentError RR.integral_symmetry_component_tuples_3(acc1)
        finally
            acc1.symmetry_reduction_cache = orig_cache
        end

        # (d) Two-phase accumulate_integral_symmetry_coefficients!: second task fails -> first task sentinel untouched
        wc1_sentinel = copy(something(acc1.worker_coefficients)[1])
        acc2.symmetry_reduction_cache = nothing
        try
            @test_throws ArgumentError RR.accumulate_integral_symmetry_coefficients!(
                [acc1, acc2],
                1,
                1,
            )
            @test something(acc1.worker_coefficients)[1] == wc1_sentinel
        finally
            acc2.symmetry_reduction_cache = orig_cache
        end
        acc2.worker_coefficients = [zeros(ComplexF64, nE, nc - 1)]
        @test_throws DimensionMismatch RR.accumulate_integral_symmetry_coefficients!(
            [acc1, acc2],
            1,
            1,
        )
        @test something(acc1.worker_coefficients)[1] == wc1_sentinel
    end
end

end
