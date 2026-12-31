module NativeModelSymmetryRegressionsTests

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

@testset "Phase 3 Commit 3.5b adversarial regressions (Precheck P0-N01..03, N01..N07)" begin
    RR = WannierNLQG.WannierNLQGResponses.Runtime
    RSP = WannierNLQG.Responses
    ME = WannierNLQG.MatrixElements
    rng35b = MersenneTwister(0x35b0)

    # 1. P0-N01 & P0-N02: Duplicate/unsorted active pairs & reinterpret local_response/pairs alias
    let
        nb = 2
        ws_sc = RSP.make_shift_current_conventional_workspace(nb, 1, 3, 1)
        kp = ws_sc.data
        for idx in eachindex(kp.internal_connection)
            kp.internal_connection[idx] = complex(randn(rng35b), randn(rng35b))
            kp.gauge_correction[idx] = complex(randn(rng35b), randn(rng35b))
            kp.hamiltonian_derivatives[idx] = complex(randn(rng35b), randn(rng35b))
            kp.berry_connection[idx] = complex(randn(rng35b), randn(rng35b))
        end
        for idx in eachindex(kp.internal_connection_derivatives)
            kp.internal_connection_derivatives[idx] = complex(randn(rng35b), randn(rng35b))
            kp.hamiltonian_second_derivatives[idx] = complex(randn(rng35b), randn(rng35b))
        end
        kp.inverse_energy_differences .= 0.5
        rk = zeros(ComplexF64, nb, nb, 3, 3, 3)
        gd = zeros(ComplexF64, nb, nb, 3, 3)
        dup_pairs = Tuple{Int, Int}[(1, 2), (1, 2)]
        valid_deriv = Tuple{Int, Int}[(1, 2), (2, 1)]
        unsorted_nmajor = Tuple{Int, Int}[(2, 1), (1, 2)]
        unsorted_mmajor = Tuple{Int, Int}[(1, 2), (1, 1)]
        valid_mmajor = Tuple{Int, Int}[(1, 1), (2, 1), (1, 2), (2, 2)]

        # (a) Duplicate active_pairs rejected with and without derivative_pairs
        @test_throws ArgumentError RSP.compute_conventional_shift_current_kernel!(
            rk,
            gd,
            kp,
            1,
            nb,
            nb,
            3;
            active_pairs_nmajor = dup_pairs,
            derivative_required_pairs_nmajor = valid_deriv,
        )
        @test_throws ArgumentError RSP.compute_conventional_shift_current_kernel!(
            rk,
            gd,
            kp,
            1,
            nb,
            nb,
            3;
            active_pairs_nmajor = dup_pairs,
        )
        @test_throws ArgumentError RSP.compute_conventional_shift_current_kernel!(
            rk,
            gd,
            kp,
            1,
            nb,
            nb,
            3;
            active_pairs_nmajor = unsorted_nmajor,
        )
        @test_throws ArgumentError RSP._compute_conventional_shift_current_selected_kernel!(
            rk,
            gd,
            kp,
            1,
            nb,
            nb,
            3,
            NTuple{3, Int}[(1, 1, 1)];
            active_pairs_nmajor = dup_pairs,
            derivative_required_pairs_nmajor = valid_deriv,
        )

        # (b) accumulate_conventional_response! & conventional_component_response reject duplicate/unsorted m-major pairs
        loc = zeros(ComplexF64, 2, 1, 1, 1)
        ker = zeros(ComplexF64, 2, 2, 1, 1, 1)
        ker[1, 2, 1, 1, 1] = 1.0 + 0.0im
        occ = zeros(Float64, 2, 2)
        occ[1, 2] = 1.0
        del = zeros(Float64, 2, 2, 2)
        del[:, 1, 2] .= 1.0
        @test_throws ArgumentError RSP.accumulate_conventional_response!(
            loc,
            ker,
            occ,
            del,
            1.0,
            1,
            2,
            1;
            active_pairs_mmajor = dup_pairs,
        )
        @test all(iszero, loc)
        @test_throws ArgumentError RSP.accumulate_conventional_response!(
            loc,
            ker,
            occ,
            del,
            1.0,
            1,
            2,
            1;
            active_pairs_mmajor = unsorted_mmajor,
        )
        @test_throws ArgumentError RSP.conventional_component_response(
            ker,
            occ,
            del[1, :, :],
            1.0,
            [1, 1, 1],
            1,
            2;
            active_pairs_mmajor = dup_pairs,
        )
        # Valid m-major order succeeds with exact value 1.0 per energy
        RSP.accumulate_conventional_response!(
            loc,
            ker,
            occ,
            del,
            1.0,
            1,
            2,
            1;
            active_pairs_mmajor = valid_mmajor,
        )
        @test loc[1, 1, 1, 1] == 1.0 + 0.0im && loc[2, 1, 1, 1] == 1.0 + 0.0im

        # (c) P0-N02 exact 64-bit reinterpret alias counterexample rejected without mutating out
        out_alias = zeros(ComplexF64, 2, 1, 1, 1)
        pairs_alias = view(reinterpret(NTuple{2, Int}, vec(out_alias)), 1:1)
        pairs_alias[1] = (1, 2)
        out_snap = copy(out_alias)
        @test_throws ArgumentError RSP.accumulate_conventional_response!(
            out_alias,
            ker,
            occ,
            del,
            1.0,
            1,
            2,
            1;
            active_pairs_mmajor = pairs_alias,
        )
        @test out_alias == out_snap

        # (d) N01: Int32 tensor_indices works cleanly without MethodError on both scalar and full_gemm
        rk_i64 = zeros(ComplexF64, nb, nb, 3, 3, 3)
        gd_i64 = zeros(ComplexF64, nb, nb, 3, 3)
        rk_i32 = zeros(ComplexF64, nb, nb, 3, 3, 3)
        gd_i32 = zeros(ComplexF64, nb, nb, 3, 3)
        RSP.compute_conventional_shift_current_kernel!(
            rk_i64,
            gd_i64,
            kp,
            1,
            nb,
            nb,
            3;
            tensor_indices = Int[1, 2, 3],
            _generalized_derivative_strategy = :scalar,
        )
        RSP.compute_conventional_shift_current_kernel!(
            rk_i32,
            gd_i32,
            kp,
            1,
            nb,
            nb,
            3;
            tensor_indices = Int32[1, 2, 3],
            _generalized_derivative_strategy = :scalar,
        )
        @test rk_i32 == rk_i64 && gd_i32 == gd_i64
        scratch_gemm = ws_sc.generalized_derivative_scratch
        rk_g32 = zeros(ComplexF64, nb, nb, 3, 3, 3)
        gd_g32 = zeros(ComplexF64, nb, nb, 3, 3)
        RSP.compute_conventional_shift_current_kernel!(
            rk_g32,
            gd_g32,
            kp,
            1,
            nb,
            nb,
            3;
            tensor_indices = Int32[1, 2, 3],
            _generalized_derivative_scratch = scratch_gemm,
            _generalized_derivative_strategy = :full_gemm,
        )
        @test isapprox(rk_g32, rk_i64; atol = 1e-13, rtol = 1e-13)
    end

    # 2. P0-N03: Exact 3-band virtual-space truncation counterexample rejected across scalar, auto, and GEMM
    let
        ws3 = RSP.make_shift_current_conventional_workspace(3, 1, 3, 1)
        kp3 = ws3.data
        fill!(kp3.internal_connection, 0.0 + 0.0im)
        fill!(kp3.gauge_correction, 0.0 + 0.0im)
        fill!(kp3.hamiltonian_derivatives, 0.0 + 0.0im)
        fill!(kp3.internal_connection_derivatives, 0.0 + 0.0im)
        fill!(kp3.hamiltonian_second_derivatives, 0.0 + 0.0im)
        fill!(kp3.inverse_energy_differences, 0.0)
        fill!(kp3.berry_connection, 0.0 + 0.0im)
        kp3.internal_connection[1, 3, 1] = 1.0
        kp3.internal_connection[3, 1, 1] = 1.0
        kp3.gauge_correction[3, 2, 1] = 1.0im
        kp3.gauge_correction[2, 3, 1] = 1.0im
        kp3.berry_connection[1, 2, 1] = 1.0
        kp3.berry_connection[2, 1, 1] = 1.0
        rk3 = zeros(ComplexF64, 3, 3, 3, 3, 3)
        gd3 = zeros(ComplexF64, 3, 3, 3, 3)
        # Valid full 3-band virtual space gives exact kernel element 2.0 on (1,2,1,1,1)
        RSP.compute_conventional_shift_current_kernel!(
            rk3,
            gd3,
            kp3,
            1,
            2,
            3,
            3;
            _generalized_derivative_strategy = :scalar,
        )
        @test isapprox(rk3[1, 2, 1, 1, 1], 2.0 + 0.0im; atol = 1e-14)
        # Passing num_orbitals=2 on a 3-band KPointMatrixData must throw DimensionMismatch (never silently return 0)
        ws2_sc = RSP.make_shift_current_conventional_workspace(2, 1, 3, 1)
        rk_bad = fill(ComplexF64(9.0, -9.0), 3, 3, 3, 3, 3)
        gd_bad = fill(ComplexF64(8.0, -8.0), 3, 3, 3, 3)
        rk_snap = copy(rk_bad)
        gd_snap = copy(gd_bad)
        for strat in (:scalar, :auto, :full_gemm)
            sc = strat === :full_gemm ? ws2_sc.generalized_derivative_scratch : nothing
            @test_throws DimensionMismatch RSP.compute_conventional_shift_current_kernel!(
                rk_bad,
                gd_bad,
                kp3,
                1,
                2,
                2,
                3;
                _generalized_derivative_scratch = sc,
                _generalized_derivative_strategy = strat,
            )
            @test rk_bad == rk_snap && gd_bad == gd_snap
            @test_throws DimensionMismatch RSP._compute_conventional_shift_current_selected_kernel!(
                rk_bad,
                gd_bad,
                kp3,
                1,
                2,
                2,
                3,
                NTuple{3, Int}[(1, 1, 1)];
                _generalized_derivative_scratch = sc,
                _generalized_derivative_strategy = strat,
            )
            @test rk_bad == rk_snap && gd_bad == gd_snap
        end
    end

    # 3. N02 & N03: Mixed-FFT delayed commit on plan=nothing, destination/staging aliasing, and metadata mutation rules
    let
        lat = Matrix{Float64}(I, 3, 3)
        rv = Int[0 1 0 0; 0 0 1 0; 0 0 0 1]
        hr = zeros(ComplexF64, 2, 2, 4)
        hr[:, :, 1] = ComplexF64[0.2 0.1; 0.1 -0.2]
        hr[:, :, 2] = ComplexF64[0.0 0.3; 0.3 0.0]
        hr[:, :, 3] = ComplexF64[0.05 0.0; 0.0 -0.05]
        hr[:, :, 4] = ComplexF64[0.0 0.02im; -0.02im 0.0]
        rr_pos = zeros(ComplexF64, 2, 2, 3, 4)
        tb = WannierNLQG.Core.TightBindingModel(lat, 2, 4, Int[1, 1, 1, 1], rv, hr, rr_pos)
        plan = ME.compile_matrix_plan(
            ME.MatrixElementRequest(ME.SPECTRUM; spatial_dimension = 3);
            source_gauge_required = false,
        )
        grid, _ = ME.mixed_fourier_grid(tb, (4, 2, 2); nkdiv = (2, 1, 1))
        ws = ME.MatrixElementWorkspace(tb, plan)
        ME.prepare_real_space!(ws, tb)
        prov = ME.enable_mixed_fourier!(ws, tb, grid)
        try
            # Populate block (0,0,0) cleanly
            kA = [0.0, 0.0, 0.0]
            ME.begin_mixed_kpoint!(ws, kA, (0, 0, 0))
            dest = zeros(ComplexF64, 2, 2)
            @test ME._mixed_copy!(dest, ws, tb, :H, kA)
            pk_snap = prov.pack_key
            pf_snap = copy(prov.pack_factors)
            pb_snap = prov.store.phase_builds
            fc_snap = prov.store.fft_calls
            ev_snap = prov.store.evictions
            so_snap = copy(prov.store.seen_offsets)
            keyA = (:H, (0.0, 0.0, 0.0), (0, 0, 0))
            entryA = prov.store.entries[keyA]
            destA_ref = copy(dest)

            # (a) N03: destination aliasing pack_factors rejected EVEN ON CACHE HIT without overwriting pack_factors
            dest_alias_pf = reshape(prov.pack_factors, 2, 2)
            @test_throws ArgumentError ME._mixed_copy!(dest_alias_pf, ws, tb, :H, kA)
            @test prov.pack_factors == pf_snap && prov.pack_key == pk_snap

            # (b) N02: switch to block B with entryA.plan = nothing under reuse_completed_blocks
            # Must reject BEFORE evicting entryA or publishing pack_factors/pack_key/counters
            prov.reuse_completed_blocks = true
            orig_plan = entryA.plan
            entryA.plan = nothing
            kB = [0.25, 0.0, 0.0]
            ME.begin_mixed_kpoint!(ws, kB, (1, 0, 0))
            try
                @test_throws ArgumentError ME._mixed_copy!(dest, ws, tb, :H, kB)
                @test haskey(prov.store.entries, keyA) && prov.store.entries[keyA] === entryA
                @test prov.pack_key == pk_snap
                @test prov.pack_factors == pf_snap
                @test prov.store.phase_builds == pb_snap
                @test prov.store.fft_calls == fc_snap
                @test prov.store.evictions == ev_snap
                @test prov.store.seen_offsets == so_snap
            finally
                entryA.plan = orig_plan
                prov.reuse_completed_blocks = false
            end

            # (c) N03: staging aliasing model.hamiltonian_r rejected without mutating hamiltonian_r
            hr_snap = copy(tb.hamiltonian_r)
            orig_staging = prov.pack_factors_staging
            prov.pack_factors_staging = vec(tb.hamiltonian_r)
            @test Base.mightalias(prov.pack_factors_staging, tb.hamiltonian_r)
            try
                @test_throws ArgumentError ME._mixed_copy!(dest, ws, tb, :H, kB)
                @test tb.hamiltonian_r == hr_snap
                @test prov.pack_key == pk_snap && prov.pack_factors == pf_snap
            finally
                prov.pack_factors_staging = orig_staging
            end

            # (d) N03: mutating r_degeneracies to new valid value invalidates cached block A & recomputes accurately
            ME.begin_mixed_kpoint!(ws, kA, (0, 0, 0))
            tb.r_degeneracies[2] = 2
            dest_mut = zeros(ComplexF64, 2, 2)
            @test ME._mixed_copy!(dest_mut, ws, tb, :H, kA)
            expected_mut = hr[:, :, 1] + hr[:, :, 2] / 2.0 + hr[:, :, 3] + hr[:, :, 4]
            @test isapprox(dest_mut, expected_mut; atol = 1e-14, rtol = 1e-14)
            @test !(dest_mut == destA_ref)

            # (e) N03: mutating frozen r_vectors after enable_mixed_fourier! fails closed
            tb.r_vectors[1, 2] = 2
            @test_throws ArgumentError ME._mixed_copy!(dest_mut, ws, tb, :H, kA)
            tb.r_vectors[1, 2] = 1
        finally
            ME.disable_mixed_fourier!(ws)
        end
    end

    # 4. N04 & N05: Cross-call width change, unguarded 1D pending, control-array aliasing, and target eltype check
    let
        # (a) N04: explicit pending_width rejects width 1 -> width 2 across calls
        pending1d = fill(ComplexF64(-1.0, 0.0), 4)
        pcount = Int[0]
        plane = Int[0]
        pfilled = [falses(2)]
        pwidth = Int[0]
        btargets = Vector{Vector{Int}}([[1, 2]])
        pslots = Dict(101 => 1, 102 => 2)
        b1_len1 = ComplexF64[10.0]
        b2_len1 = ComplexF64[20.0]
        bufs_len1 = Vector{Vector{ComplexF64}}([b1_len1, b2_len1])
        # Unguarded 1D pending without pending_width is rejected immediately for multi-point batches
        @test_throws DimensionMismatch RR._lane_block_record_and_flush!(
            pending1d,
            pcount,
            plane,
            btargets,
            pslots,
            bufs_len1,
            1,
            101,
            1,
            ComplexF64[1.0],
            pfilled,
        )
        @test pcount[1] == 0
        # With pending_width, first write width 1 succeeds and locks pwidth[1] == 1
        RR._lane_block_record_and_flush!(
            pending1d,
            pcount,
            plane,
            btargets,
            pslots,
            bufs_len1,
            1,
            101,
            1,
            ComplexF64[1.0],
            pfilled,
            pwidth,
        )
        @test pcount[1] == 1 && pwidth[1] == 1
        # Expanding buffers and value to width 2 on call 2 is rejected atomically
        b1_len2 = ComplexF64[10.0, 11.0]
        b2_len2 = ComplexF64[20.0, 21.0]
        bufs_len2 = Vector{Vector{ComplexF64}}([b1_len2, b2_len2])
        @test_throws DimensionMismatch RR._lane_block_record_and_flush!(
            pending1d,
            pcount,
            plane,
            btargets,
            pslots,
            bufs_len2,
            1,
            102,
            1,
            ComplexF64[2.0, 3.0],
            pfilled,
            pwidth,
        )
        @test pcount[1] == 1 && pwidth[1] == 1 && b1_len2 == ComplexF64[10.0, 11.0]

        # (b) N05: pending_lane aliasing batch_targets[2] rejected atomically
        shared_arr = Int[1]
        pending2d = fill(ComplexF64(0.0, 0.0), 1, 1)
        pc2 = Int[0]
        bt_alias = Vector{Vector{Int}}([[1], shared_arr])
        ps_single = Dict(1 => 1)
        out_single = Vector{Vector{ComplexF64}}([ComplexF64[5.0]])
        @test_throws ArgumentError RR._lane_block_record_and_flush!(
            pending2d,
            pc2,
            shared_arr,
            bt_alias,
            ps_single,
            out_single,
            1,
            1,
            2,
            ComplexF64[7.0],
        )
        @test shared_arr == Int[1] && pc2[1] == 0 && out_single[1] == ComplexF64[5.0]

        # (c) N05: Float64 second target with ComplexF64 value rejected BEFORE writing first target
        pending_c = fill(ComplexF64(0.0, 0.0), 1, 2)
        pc3 = Int[0]
        pl3 = Int[0]
        pf3 = [falses(2)]
        t_c = ComplexF64[10.0 + 0.0im]
        t_f = Float64[20.0]
        mixed_bufs = AbstractVector[t_c, t_f]
        @test eltype(mixed_bufs[2]) === Float64
        @test_throws ArgumentError RR._lane_block_record_and_flush!(
            pending_c,
            pc3,
            pl3,
            Vector{Vector{Int}}([[1, 2]]),
            Dict(1 => 1, 2 => 2),
            mixed_bufs,
            1,
            1,
            1,
            ComplexF64[1.0 + 2.0im],
            pf3,
        )
        @test pc3[1] == 0 && t_c == ComplexF64[10.0 + 0.0im] && t_f == Float64[20.0]
    end

    # 5. N06 & N07: Symmetry cache compact-basis mutation, accessor plan-swap, scratch/local alias, cross-task scratch alias, nE=0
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
        plan_sc1 = RR._response_tensor_symmetry_plan(
            spec_sc.quantity,
            3,
            [id_op, mz_op];
            numerical_reduction = true,
        )
        plan_sc2 = RR._response_tensor_symmetry_plan(
            spec_sc.quantity,
            3,
            [id_op, mz_op];
            numerical_reduction = true,
        )
        nE = 2
        nc = size(plan_sc1.basis, 2) + size(plan_sc1.imaginary_basis, 2)
        mk_acc() = RR.IntegralTaskAccumulator(
            spec_sc,
            String[],
            [zeros(ComplexF64, nE, 3, 3, 3)],
            fill(ComplexF64(4.0, -1.0), nE, 3, 3, 3),
            fill(ComplexF64(7.0, -2.0), nE, 3, 3, 3),
            plan_sc1,
            [fill(ComplexF64(1.0, 0.5), nE, nc)],
            zeros(ComplexF64, nE, nc),
            zeros(ComplexF64, nE, nc),
            [fill(ComplexF64(0.5, 0.25), nE, 3, 3, 3)],
        )

        # (a) N06: mutating compact cache.real_basis .= 0 rejected across all accessors & runtime entrypoints
        acc = mk_acc()
        cache = something(acc.symmetry_reduction_cache)
        rb_snap = copy(cache.real_basis)
        cache.real_basis .= 0.0
        try
            @test_throws ArgumentError RR.accumulate_integral_symmetry_coefficients!([acc], 1, 1)
            @test_throws ArgumentError RR.prepare_integral_symmetry_scratch!([acc], 1)
            @test_throws ArgumentError RR.reconstruct_integral_symmetry_tensor!(acc)
            @test_throws ArgumentError RR.integral_accumulator_target(acc, 1, 1)
            @test_throws ArgumentError RR.integral_symmetry_component_vectors(acc)
            @test_throws ArgumentError RR.integral_symmetry_component_tuples_3(acc)
        finally
            copyto!(cache.real_basis, rb_snap)
        end

        # (b) N06: swapping tensor_symmetry_plan to distinct identical-shape object rejected by all accessors
        acc.tensor_symmetry_plan = plan_sc2
        try
            @test_throws ArgumentError RR.integral_accumulator_target(acc, 1, 1)
            @test_throws ArgumentError RR.integral_symmetry_component_vectors(acc)
            @test_throws ArgumentError RR.integral_symmetry_component_tuples_3(acc)
        finally
            acc.tensor_symmetry_plan = plan_sc1
        end

        # (c) N07: scratch_data[1] aliasing local_data rejected without clearing local_data
        loc_snap = copy(acc.local_data)
        orig_sd = acc.scratch_data
        acc.scratch_data = [acc.local_data]
        try
            @test_throws ArgumentError RR.prepare_integral_symmetry_scratch!([acc], 1)
            @test acc.local_data == loc_snap
            @test_throws ArgumentError RR.accumulate_integral_symmetry_coefficients!([acc], 1, 1)
        finally
            acc.scratch_data = orig_sd
        end

        # (d) N07: two distinct tasks sharing aliased scratch_data[1] rejected in prepare & accumulate
        acc2 = mk_acc()
        acc2.scratch_data = [something(acc.scratch_data)[1]]
        @test_throws ArgumentError RR.prepare_integral_symmetry_scratch!([acc, acc2], 1)
        @test_throws ArgumentError RR.accumulate_integral_symmetry_coefficients!([acc, acc2], 1, 1)

        # (e) N07: nE == 0 rejected by both 5-arg and 10-arg IntegralTaskAccumulator constructors
        @test_throws DimensionMismatch RR.IntegralTaskAccumulator(
            spec_sc,
            String[],
            [zeros(ComplexF64, 0, 3, 3, 3)],
            zeros(ComplexF64, 0, 3, 3, 3),
            zeros(ComplexF64, 0, 3, 3, 3),
        )
        @test_throws DimensionMismatch RR.IntegralTaskAccumulator(
            spec_sc,
            String[],
            [zeros(ComplexF64, 0, 3, 3, 3)],
            zeros(ComplexF64, 0, 3, 3, 3),
            zeros(ComplexF64, 0, 3, 3, 3),
            plan_sc1,
            [zeros(ComplexF64, 0, nc)],
            zeros(ComplexF64, 0, nc),
            zeros(ComplexF64, 0, nc),
            [zeros(ComplexF64, 0, 3, 3, 3)],
        )
    end
end

@testset "Phase 3 Commit 3.5c Mixed-FFT zero-alloc validation & concrete-typed hot loop" begin
    ME = WannierNLQG.Responses.MatrixElements
    # Helper functions isolate @allocated measurements from test-body global/box noise.
    function _c35c_alloc_validate(prov, model, source, delta)
        return @allocated WannierNLQG.Responses.MatrixElements._mixed_validate_provider_and_metadata(
            prov,
            model,
            source,
            delta,
        )
    end
    function _c35c_alloc_copy_n(dest, ws, model, kpoint, ncalls::Int)
        return @allocated begin
            for _ in 1:ncalls
                WannierNLQG.Responses.MatrixElements._mixed_copy!(dest, ws, model, Val(:H), kpoint)
            end
        end
    end
    function _c35c_make_orth_tb(nr::Int)
        lat = Matrix{Float64}(I, 3, 3)
        rv = zeros(Int, 3, nr)
        for j in 1:nr
            rv[1, j] = mod(j - 1, 7) - 3
            rv[2, j] = mod(div(j - 1, 7), 7) - 3
            rv[3, j] = div(j - 1, 49)
        end
        hr = zeros(ComplexF64, 2, 2, nr)
        hr[:, :, 1] = ComplexF64[0.3 0.1; 0.1 -0.3]
        hr[:, :, 2] = ComplexF64[0.0 0.2; 0.2 0.0]
        rr = zeros(ComplexF64, 2, 2, 3, nr)
        return WannierNLQG.Core.TightBindingModel(lat, 2, nr, ones(Int, nr), rv, hr, rr)
    end

    # 1. Orthogonal TightBindingModel: exact 0-byte validation & nr-independent cache-hit _mixed_copy!
    let
        delta = (0.0, 0.0, 0.0)
        k0 = [0.0, 0.0, 0.0]
        plan = ME.compile_matrix_plan(
            ME.MatrixElementRequest(ME.SPECTRUM, ME.WANNIER_POSITION; spatial_dimension = 3);
            source_gauge_required = false,
        )
        allocs_copy = Int[]
        for nr in (128, 512)
            tb = _c35c_make_orth_tb(nr)
            grid, _ = ME.mixed_fourier_grid(tb, (4, 4, 4); nkdiv = (2, 2, 2))
            ws = ME.MatrixElementWorkspace(tb, plan)
            ME.prepare_real_space!(ws, tb)
            prov = ME.enable_mixed_fourier!(ws, tb, grid)
            try
                ME.begin_mixed_kpoint!(ws, k0, (0, 0, 0))
                dest = zeros(ComplexF64, 2, 2)
                @test ME._mixed_copy!(dest, ws, tb, Val(:H), k0)
                # Warm both validation and cache-hit copy paths before measuring.
                nr_out, pp, md =
                    ME._mixed_validate_provider_and_metadata(prov, tb, tb.hamiltonian_r, delta)
                @test nr_out == nr
                @test pp isa NTuple{3, Float64}
                @test pp == (0.0, 0.0, 0.0)
                @test md === ME._mixed_phase_metadata_digest(tb, prov.pack_bins, nr)
                @test ME._mixed_validate_provider_and_metadata(prov, tb.hamiltonian_r, delta) ==
                      (nr_out, pp, md)
                _c35c_alloc_validate(prov, tb, tb.hamiltonian_r, delta)
                _c35c_alloc_validate(prov, tb, tb.position_r, delta)
                _c35c_alloc_copy_n(dest, ws, tb, k0, 16)

                @test _c35c_alloc_validate(prov, tb, tb.hamiltonian_r, delta) == 0
                @test _c35c_alloc_validate(prov, tb, tb.position_r, delta) == 0
                push!(allocs_copy, _c35c_alloc_copy_n(dest, ws, tb, k0, 16))

                if nr == 128
                    # Concrete model mismatch must still fail closed.
                    tb_other = _c35c_make_orth_tb(nr)
                    @test_throws ErrorException ME._mixed_validate_provider_and_metadata(
                        prov,
                        tb_other,
                        tb.hamiltonian_r,
                        delta,
                    )
                    # Non-finite delta & mutated r_vectors / pack_bins bounds remain strictly enforced.
                    @test_throws ArgumentError ME._mixed_validate_provider_and_metadata(
                        prov,
                        tb,
                        tb.hamiltonian_r,
                        (NaN, 0.0, 0.0),
                    )
                    orig_bin = prov.pack_bins[1]
                    prov.pack_bins[1] = 0
                    try
                        @test_throws BoundsError ME._mixed_validate_provider_and_metadata(
                            prov,
                            tb,
                            tb.hamiltonian_r,
                            delta,
                        )
                    finally
                        prov.pack_bins[1] = orig_bin
                    end
                    orig_r = tb.r_vectors[1, 1]
                    tb.r_vectors[1, 1] = orig_r + 1
                    try
                        @test_throws ArgumentError ME._mixed_validate_provider_and_metadata(
                            prov,
                            tb,
                            tb.hamiltonian_r,
                            delta,
                        )
                    finally
                        tb.r_vectors[1, 1] = orig_r
                    end
                    # Valid degeneracy mutation changes dual-channel meta_digest while preserving geom_digest.
                    tb.r_degeneracies[2] = 3
                    try
                        _, _, md_mut = ME._mixed_validate_provider_and_metadata(
                            prov,
                            tb,
                            tb.hamiltonian_r,
                            delta,
                        )
                        @test md_mut != md
                        @test md_mut === ME._mixed_phase_metadata_digest(tb, prov.pack_bins, nr)
                    finally
                        tb.r_degeneracies[2] = 1
                    end
                    # Zero and negative degeneracies still rejected in fused single-pass loop.
                    for bad_deg in (0, -1)
                        tb.r_degeneracies[2] = bad_deg
                        try
                            @test_throws ArgumentError ME._mixed_validate_provider_and_metadata(
                                prov,
                                tb,
                                tb.hamiltonian_r,
                                delta,
                            )
                        finally
                            tb.r_degeneracies[2] = 1
                        end
                    end
                    # Compound invalid input preserves Commit 3.5b exception priority: bad degeneracy (ArgumentError) beats bad bin (BoundsError).
                    orig_bin2 = prov.pack_bins[1]
                    prov.pack_bins[1] = 0
                    tb.r_degeneracies[2] = 0
                    try
                        @test_throws ArgumentError ME._mixed_validate_provider_and_metadata(
                            prov,
                            tb,
                            tb.hamiltonian_r,
                            delta,
                        )
                    finally
                        prov.pack_bins[1] = orig_bin2
                        tb.r_degeneracies[2] = 1
                    end
                    # P1-01 regression: swapping opposite-sign odd R-vector columns (-3,-3,0) <-> (3,3,0) MUST NOT collide in geom digest or reuse cache!
                    k_p101 = [0.25, 0.0, 0.0]
                    ME.begin_mixed_kpoint!(ws, k_p101, (1, 0, 0))
                    dest_p101 = zeros(ComplexF64, 2, 2)
                    @test ME._mixed_copy!(dest_p101, ws, tb, Val(:H), k_p101)
                    @test tb.r_vectors[:, 1] == Int[-3, -3, 0]
                    @test tb.r_vectors[:, 49] == Int[3, 3, 0]
                    col1 = copy(tb.r_vectors[:, 1])
                    col49 = copy(tb.r_vectors[:, 49])
                    tb.r_vectors[:, 1] .= col49
                    tb.r_vectors[:, 49] .= col1
                    try
                        @test ME._mixed_geometry_metadata_digest(tb, prov.pack_bins, nr) !=
                              prov.geometry_metadata_digest
                        @test_throws ArgumentError ME._mixed_copy!(
                            dest_p101,
                            ws,
                            tb,
                            Val(:H),
                            k_p101,
                        )
                    finally
                        tb.r_vectors[:, 1] .= col1
                        tb.r_vectors[:, 49] .= col49
                    end
                    # Axis swap (r1 <-> r2) at a non-diagonal column also changes geom digest.
                    r1_2, r2_2 = tb.r_vectors[1, 2], tb.r_vectors[2, 2]
                    @test r1_2 != r2_2
                    tb.r_vectors[1, 2], tb.r_vectors[2, 2] = r2_2, r1_2
                    try
                        @test ME._mixed_geometry_metadata_digest(tb, prov.pack_bins, nr) !=
                              prov.geometry_metadata_digest
                        @test_throws ArgumentError ME._mixed_copy!(
                            dest_p101,
                            ws,
                            tb,
                            Val(:H),
                            k_p101,
                        )
                    finally
                        tb.r_vectors[1, 2], tb.r_vectors[2, 2] = r1_2, r2_2
                    end
                    # Non-zero origin, non-identity directions (including (-1, 3, 0) row), and non-zero delta phase_point accuracy check.
                    grid_nz = ME.MixedFourierGrid(
                        (2, 6, 4),
                        (2, 2, 2),
                        (1, 3, 2),
                        :explicit,
                        grid.r_grid,
                        Float64[0.125, -0.25, 0.375],
                        Float64[-1.0 3.0 0.0; 0.25 -0.5 0.75; 0.0 0.5 1.25],
                    )
                    delta_nz = (0.05, -0.1, 0.025)
                    pp_nz = ME._mixed_compute_phase_point(grid_nz, (1, 1, 1), delta_nz)
                    ref_nz =
                        grid_nz.origin .+ grid_nz.directions * Float64[1 / 2, 1 / 6, 1 / 4] .+
                        collect(delta_nz)
                    @test pp_nz isa NTuple{3, Float64}
                    @test isapprox(collect(pp_nz), ref_nz; atol = 1e-15, rtol = 0.0)
                end
            finally
                ME.disable_mixed_fourier!(ws)
            end
        end
        # Cache-hit _mixed_copy! allocations must NOT scale with nr (4x larger nr has identical allocation).
        @test allocs_copy[1] == allocs_copy[2]
    end

    # 2. NonorthogonalLocalizedModel: exact 0-byte validation, digest parity & nr-independent cache-hit copy
    let
        lat = Matrix{Float64}(I, 3, 3)
        delta = (0.0, 0.0, 0.0)
        k0 = [0.0, 0.0, 0.0]
        plan_no = ME.compile_matrix_plan(
            ME.MatrixElementRequest(ME.SPECTRUM, ME.WANNIER_POSITION; spatial_dimension = 3);
            source_gauge_required = false,
        )
        allocs_no_copy = Int[]
        for half in (1, 2)
            nr_no = (2 * half + 1)^3
            rv_no = zeros(Int, 3, nr_no)
            idx = 0
            for ix in (-half):half, iy in (-half):half, iz in (-half):half
                idx += 1
                rv_no[1, idx] = ix
                rv_no[2, idx] = iy
                rv_no[3, idx] = iz
            end
            h_no = zeros(ComplexF64, 2, 2, nr_no)
            s_no = zeros(ComplexF64, 2, 2, nr_no)
            r_no = zeros(ComplexF64, 2, 2, 3, nr_no)
            orig_idx =
                findfirst(j -> rv_no[1, j] == 0 && rv_no[2, j] == 0 && rv_no[3, j] == 0, 1:nr_no)
            h_no[:, :, orig_idx] = ComplexF64[1.0 0.0; 0.0 -1.0]
            s_no[:, :, orig_idx] = ComplexF64[1.0 0.0; 0.0 1.0]
            no = WannierNLQG.Core.NonorthogonalLocalizedModel(;
                lattice = lat,
                r_vectors = rv_no,
                hamiltonian_r = h_no,
                overlap_r = s_no,
                position_r = r_no,
            )
            grid_no, _ = ME.mixed_fourier_grid(no, (4, 4, 4); nkdiv = (2, 2, 2))
            ws_no = ME.MatrixElementWorkspace(no, plan_no)
            ME.prepare_real_space!(ws_no, no)
            prov_no = ME.enable_mixed_fourier!(ws_no, no, grid_no)
            try
                ME.begin_mixed_kpoint!(ws_no, k0, (0, 0, 0))
                dest_no = zeros(ComplexF64, 2, 2)
                src_no = ME._mixed_source(ws_no, no, :H)
                @test ME._mixed_copy!(dest_no, ws_no, no, Val(:H), k0)
                nr_out, pp, md =
                    ME._mixed_validate_provider_and_metadata(prov_no, no, src_no, delta)
                @test nr_out == nr_no
                @test pp isa NTuple{3, Float64}
                @test md === ME._mixed_phase_metadata_digest(no, prov_no.pack_bins, nr_no)
                @test md === ME._mixed_geometry_metadata_digest(no, prov_no.pack_bins, nr_no)
                _c35c_alloc_validate(prov_no, no, src_no, delta)
                _c35c_alloc_copy_n(dest_no, ws_no, no, k0, 16)
                @test _c35c_alloc_validate(prov_no, no, src_no, delta) == 0
                push!(allocs_no_copy, _c35c_alloc_copy_n(dest_no, ws_no, no, k0, 16))
                if half == 2
                    # Verify BoundsError priority on nonorthogonal path too
                    orig_b = prov_no.pack_bins[1]
                    prov_no.pack_bins[1] = 0
                    try
                        @test_throws BoundsError ME._mixed_validate_provider_and_metadata(
                            prov_no,
                            no,
                            src_no,
                            delta,
                        )
                    finally
                        prov_no.pack_bins[1] = orig_b
                    end
                end
            finally
                ME.disable_mixed_fourier!(ws_no)
            end
        end
        # Nonorthogonal cache-hit _mixed_copy! allocations must also be independent of nr (27 vs 125).
        @test allocs_no_copy[1] == allocs_no_copy[2]
    end

    # 3. P1-R2-01 regression: exact frozen geometry & committed degeneracy snapshots defeat crafted 64-bit hash collisions
    let
        lat = Matrix{Float64}(I, 3, 3)
        rv_a = Int[
            0 -5735086743935532394 2 916258234229121184
            0 0 0 0
            0 0 0 0
        ]
        rv_b = Int[
            2 916258234229121184 0 -5735086743935532394
            0 0 0 0
            0 0 0 0
        ]
        hr_c = zeros(ComplexF64, 2, 2, 4)
        hr_c[:, :, 1] = ComplexF64[1.0 0.0; 0.0 -1.0]
        rr_c = zeros(ComplexF64, 2, 2, 3, 4)
        tb_c =
            WannierNLQG.Core.TightBindingModel(lat, 2, 4, Int[1, 1, 1, 1], copy(rv_a), hr_c, rr_c)
        plan_c = ME.compile_matrix_plan(
            ME.MatrixElementRequest(ME.SPECTRUM; spatial_dimension = 3);
            source_gauge_required = false,
        )
        grid_c, _ = ME.mixed_fourier_grid(tb_c, (4, 1, 1); nkdiv = (4, 1, 1))
        ws_c = ME.MatrixElementWorkspace(tb_c, plan_c)
        ME.prepare_real_space!(ws_c, tb_c)
        prov_c = ME.enable_mixed_fourier!(ws_c, tb_c, grid_c)
        try
            k_c = [0.25, 0.0, 0.0]
            ME.begin_mixed_kpoint!(ws_c, k_c, (1, 0, 0))
            dest_c = zeros(ComplexF64, 2, 2)
            @test ME._mixed_copy!(dest_c, ws_c, tb_c, Val(:H), k_c)
            @test isapprox(dest_c[1, 1], 1.0 + 0.0im; atol = 1e-14)
            # Mutate r_vectors to rv_b (which has the EXACT SAME 4-lane SplitMix64 auxiliary digest!)
            tb_c.r_vectors .= rv_b
            @test ME._mixed_geometry_metadata_digest(tb_c, prov_c.pack_bins, 4) ==
                  prov_c.geometry_metadata_digest
            # Exact frozen snapshot check MUST STILL reject the mutation with ArgumentError!
            @test_throws ArgumentError ME._mixed_copy!(dest_c, ws_c, tb_c, Val(:H), k_c)
            tb_c.r_vectors .= rv_a

            # Even if entry.metadata_digest & provider.pack_metadata_digest were collided with a new degeneracy,
            # exact committed_degeneracies / pack_degeneracies comparison MUST STILL invalidate cache & recompute!
            tb_c.r_degeneracies[1] = 2
            key_c = (:H, (0.0, 0.0, 0.0), (1, 0, 0))
            entry_c = prov_c.store.entries[key_c]
            new_md = ME._mixed_phase_metadata_digest(tb_c, prov_c.pack_bins, 4)
            entry_c.metadata_digest = new_md
            prov_c.pack_metadata_digest = new_md
            dest_deg = zeros(ComplexF64, 2, 2)
            @test ME._mixed_copy!(dest_deg, ws_c, tb_c, Val(:H), k_c)
            @test isapprox(dest_deg[1, 1], 0.5 + 0.0im; atol = 1e-14)

            # P1-R3-01 & P1-R4-01 regression: pack_degeneracies / entry.committed_degeneracies aliasing grid.r_grid/bins rejected.
            orig_pd = prov_c.pack_degeneracies
            for aliased_pd in (prov_c.pack_bins, vec(grid_c.r_grid))
                prov_c.pack_degeneracies = aliased_pd
                try
                    @test_throws ArgumentError ME._mixed_validate_provider_and_metadata(
                        prov_c,
                        tb_c,
                        tb_c.hamiltonian_r,
                        (0.0, 0.0, 0.0),
                    )
                finally
                    prov_c.pack_degeneracies = orig_pd
                end
            end
            orig_ed = entry_c.committed_degeneracies
            entry_c.committed_degeneracies = vec(grid_c.r_grid)
            try
                @test_throws ArgumentError ME._mixed_pack_and_fft!(
                    entry_c,
                    prov_c,
                    tb_c,
                    tb_c.hamiltonian_r,
                    ws_c.plan,
                    :H,
                    (0.0, 0.0, 0.0),
                )
            finally
                entry_c.committed_degeneracies = orig_ed
            end

            # P2-R3-01 regression: destination aliasing a recycled entry rolls back key, block, digest, and evictions.
            prov_c.reuse_completed_blocks = true
            ev_before = prov_c.store.evictions
            blk_before = entry_c.block
            dig_before = entry_c.metadata_digest
            k_c2 = [0.5, 0.0, 0.0]
            ME.begin_mixed_kpoint!(ws_c, k_c2, (2, 0, 0))
            dest_alias_entry = reshape(@view(vec(entry_c.buffer)[1:4]), 2, 2)
            try
                @test_throws ArgumentError ME._mixed_copy!(
                    dest_alias_entry,
                    ws_c,
                    tb_c,
                    Val(:H),
                    k_c2,
                )
                @test haskey(prov_c.store.entries, key_c) && prov_c.store.entries[key_c] === entry_c
                @test entry_c.block == blk_before && entry_c.metadata_digest == dig_before
                @test prov_c.store.evictions == ev_before
            finally
                prov_c.reuse_completed_blocks = false
            end

            # P2-R3-02 regression: exact Int64 degeneracy snapshots & digests distinguish 2^53 from 2^53 + 1.
            big_d0 = Int64(1) << 53
            big_d1 = big_d0 + 1
            tb_c.r_degeneracies[1] = big_d0
            md_big0 = ME._mixed_phase_metadata_digest(tb_c, prov_c.pack_bins, 4)
            snap_big = Int[big_d0, 1, 1, 1]
            @test ME._mixed_degeneracies_match(tb_c, snap_big, 4)
            tb_c.r_degeneracies[1] = big_d1
            md_big1 = ME._mixed_phase_metadata_digest(tb_c, prov_c.pack_bins, 4)
            @test md_big1 != md_big0
            @test !ME._mixed_degeneracies_match(tb_c, snap_big, 4)
            tb_c.r_degeneracies[1] = 1
        finally
            ME.disable_mixed_fourier!(ws_c)
        end
    end
end

@testset "Audit #3b Commit 3.5d P0-01 / P1-01 / P1-04 / P1-06 regressions" begin
    ME = WannierNLQG.Responses.MatrixElements
    RESP = WannierNLQG.Responses
    RR = WannierNLQG.WannierNLQGResponses.Runtime

    # 1. P0-01: Frequency-contraction scratch pre-write validation, pairwise self-aliasing, oversized views, and spatial margin fallback.
    let
        F = 200
        N = 16
        sentinel_out = ComplexF64(7.25, -1.5)
        out_init = fill(sentinel_out, F, 3, 3, 3)
        K = zeros(ComplexF64, N, N, 3, 3, 3)
        occ = zeros(Float64, N, N)
        delta = zeros(Float64, F, N, N)
        K[1, 2, 1, 1, 1] = ComplexF64(1.0, 0.25)
        K[1, 2, 2, 1, 2] = ComplexF64(-0.5, 0.75)
        occ[1, 2] = 1.0
        delta[1, 1, 2] = 1.0
        delta[5, 1, 2] = 0.5

        # (a) Audit #3b counterexample #1: every single scratch field with insufficient capacity rejected with zero mutation.
        for bad_field in (
            :weights,
            :complex_weights,
            :kernel,
            :kernel_real,
            :kernel_imag,
            :output,
            :output_real,
            :output_imag,
        )
            out_bad = copy(out_init)
            s_bad = RESP._FrequencyContractionScratch(F, 27; pair_block = 256)
            fill!(s_bad.output, ComplexF64(9.5, -2.5))
            fill!(s_bad.output_real, 9.5)
            fill!(s_bad.output_imag, -2.5)
            bad_mat =
                bad_field in (:complex_weights, :kernel, :output) ? zeros(ComplexF64, 1, 1) :
                zeros(Float64, 1, 1)
            setfield!(s_bad, bad_field, bad_mat)
            @test_throws DimensionMismatch RESP.accumulate_conventional_response!(
                out_bad,
                K,
                occ,
                delta,
                1.0,
                1,
                N,
                3;
                _frequency_contraction_scratch = s_bad,
            )
            @test out_bad == out_init
            if bad_field !== :output
                @test all(==(ComplexF64(9.5, -2.5)), s_bad.output)
            end
            if bad_field !== :output_real
                @test all(==(9.5), s_bad.output_real)
            end
            if bad_field !== :output_imag
                @test all(==(-2.5), s_bad.output_imag)
            end
        end

        # (b) Audit #3b counterexample #2: pairwise internal scratch aliasing (including kernel_imag === kernel_real) rejected atomically.
        for (dst_f, src_f) in (
            (:kernel_imag, :kernel_real),
            (:output_imag, :output_real),
            (:weights, :kernel_real),
            (:complex_weights, :output),
        )
            out_alias = copy(out_init)
            s_alias = RESP._FrequencyContractionScratch(F, 27; pair_block = 256)
            fill!(s_alias.output, ComplexF64(4.0, 1.0))
            fill!(s_alias.output_real, 4.0)
            fill!(s_alias.output_imag, 1.0)
            setfield!(s_alias, dst_f, getfield(s_alias, src_f))
            @test_throws ArgumentError RESP.accumulate_conventional_response!(
                out_alias,
                K,
                occ,
                delta,
                1.0,
                1,
                N,
                3;
                _frequency_contraction_scratch = s_alias,
            )
            @test out_alias == out_init
        end

        # (c) Audit #3b counterexample #3: spatial_dimension=2 with 3x3x3 padded buffers stays in 1:2 and leaves axis 3 untouched.
        K_margin = zeros(ComplexF64, N, N, 3, 3, 3)
        K_margin[1, 2, 3, 1, 1] = ComplexF64(1.0, 0.5)
        K_margin[1, 2, 1, 2, 1] = ComplexF64(2.0, -0.25)
        out_margin_gemm = copy(out_init)
        out_margin_scalar = copy(out_init)
        s_valid = RESP._FrequencyContractionScratch(F, 27; pair_block = 256)
        RESP.accumulate_conventional_response!(
            out_margin_gemm,
            K_margin,
            occ,
            delta,
            1.0,
            1,
            N,
            2;
            _frequency_contraction_scratch = s_valid,
        )
        RESP.accumulate_conventional_response!(
            out_margin_scalar,
            K_margin,
            occ,
            delta,
            1.0,
            1,
            N,
            2,
        )
        @test reinterpret(UInt64, vec(out_margin_gemm)) ==
              reinterpret(UInt64, vec(out_margin_scalar))
        @test out_margin_gemm[1, 3, 1, 1] == sentinel_out
        @test out_margin_gemm[1, 1, 2, 1] == sentinel_out + ComplexF64(2.0, -0.25)

        # (d) Positive controls: exact-size GEMM matches scalar and is zero-alloc after warmup; oversized NaN-tailed scratch stays exact and clean.
        out_gemm = copy(out_init)
        out_ref = copy(out_init)
        RESP.accumulate_conventional_response!(
            out_gemm,
            K,
            occ,
            delta,
            1.0,
            1,
            N,
            3;
            _frequency_contraction_scratch = s_valid,
        )
        RESP.accumulate_conventional_response!(out_ref, K, occ, delta, 1.0, 1, N, 3)
        @test isapprox(out_gemm, out_ref; atol = 1.0e-12, rtol = 1.0e-12)
        _gemm_alloc(o, k, oc, d, n, s) =
            @allocated WannierNLQG.Responses.accumulate_conventional_response!(
                o,
                k,
                oc,
                d,
                1.0,
                1,
                n,
                3;
                _frequency_contraction_scratch = s,
            )
        _gemm_alloc(out_gemm, K, occ, delta, N, s_valid)
        @test _gemm_alloc(out_gemm, K, occ, delta, N, s_valid) == 0

        s_over = RESP._FrequencyContractionScratch(F + 10, 30; pair_block = 256)
        fill!(s_over.weights, NaN)
        fill!(s_over.complex_weights, ComplexF64(NaN, NaN))
        fill!(s_over.kernel, ComplexF64(NaN, NaN))
        fill!(s_over.kernel_real, NaN)
        fill!(s_over.kernel_imag, NaN)
        fill!(s_over.output, ComplexF64(NaN, NaN))
        fill!(s_over.output_real, NaN)
        fill!(s_over.output_imag, NaN)
        out_over = copy(out_init)
        RESP.accumulate_conventional_response!(
            out_over,
            K,
            occ,
            delta,
            1.0,
            1,
            N,
            3;
            _frequency_contraction_scratch = s_over,
        )
        @test isapprox(out_over, out_ref; atol = 1.0e-12, rtol = 1.0e-12)
        @test isnan(s_over.output_real[F + 1, 1]) && isnan(s_over.output_imag[1, 28])

        # (e) Direct prototype rejects invalid pair_order and aliased weights before zeroing scratch.
        out_p = copy(out_init)
        fill!(s_valid.output_real, 3.25)
        @test_throws ArgumentError RESP._accumulate_frequency_contraction_prototype!(
            out_p,
            K,
            occ,
            delta,
            1.0,
            1,
            N,
            1,
            N,
            s_valid;
            strategy = :split_real_gemm,
            pair_order = :invalid_order,
        )
        @test out_p == out_init && all(==(3.25), s_valid.output_real)
        fw_alias = @view s_valid.weights[1:F, 1]
        @test_throws ArgumentError RESP._accumulate_frequency_contraction_prototype!(
            out_p,
            K,
            occ,
            delta,
            1.0,
            1,
            N,
            1,
            N,
            s_valid;
            strategy = :split_real_gemm,
            pair_order = :mmajor,
            frequency_weights = fw_alias,
        )
        @test out_p == out_init && all(==(3.25), s_valid.output_real)

        # (f) Sibling frequency-contraction callers: ShiftSpinCurrent pre-write validation & aliasing, plus padded-axis / AbstractArray guards across all 4 siblings.
        s_spin = RESP._FrequencyContractionScratch(F, 81; pair_block = 256)
        ediff = fill(1.5, N, N)
        K_spin = zeros(ComplexF64, N, N, 3, 3, 3, 3)
        K_spin[1, 2, 1, 2, 1, 1] = 1.25 - 0.5im
        K_spin[1, 2, 3, 1, 1, 1] = 9.0 + 4.0im
        out_spin_init = fill(ComplexF64(1.0, -2.0), F, 3, 3, 3, 3)
        # ShiftSpinCurrent: 1x1 frequency_pair_weights must reject BEFORE @inbounds write.
        fpw_small = fill(-7.0, 1, 1)
        out_spin_bad = copy(out_spin_init)
        @test_throws DimensionMismatch RESP.accumulate_shift_spin_current_response!(
            out_spin_bad,
            K_spin,
            occ,
            delta,
            ediff,
            0.05,
            1.0,
            1,
            N,
            3;
            frequency_pair_weights = fpw_small,
            _frequency_contraction_scratch = s_spin,
        )
        @test fpw_small == fill(-7.0, 1, 1) && out_spin_bad == out_spin_init
        # ShiftSpinCurrent: aliased frequency_pair_weights === ediff must reject BEFORE @inbounds write.
        ediff_copy = copy(ediff)
        @test_throws ArgumentError RESP.accumulate_shift_spin_current_response!(
            out_spin_bad,
            K_spin,
            occ,
            delta,
            ediff,
            0.05,
            1.0,
            1,
            N,
            3;
            frequency_pair_weights = ediff,
            _frequency_contraction_scratch = s_spin,
        )
        @test ediff == ediff_copy && out_spin_bad == out_spin_init
        # ShiftSpinCurrent: short scratch must reject BEFORE mutating valid frequency_pair_weights.
        s_spin_short = RESP._FrequencyContractionScratch(F, 81; pair_block = 256)
        s_spin_short.kernel_imag = zeros(Float64, 1, 1)
        fpw_valid = fill(-3.5, N, N)
        @test_throws DimensionMismatch RESP.accumulate_shift_spin_current_response!(
            out_spin_bad,
            K_spin,
            occ,
            delta,
            ediff,
            0.05,
            1.0,
            1,
            N,
            3;
            frequency_pair_weights = fpw_valid,
            _frequency_contraction_scratch = s_spin_short,
        )
        @test all(==(-3.5), fpw_valid) && out_spin_bad == out_spin_init
        # ShiftSpinCurrent: padded 3x3x3x3 buffers with spatial_dimension=2 must stay on scalar path and leave axis 3 untouched.
        out_ssc_2d = zeros(ComplexF64, F, 3, 3, 3, 3)
        out_ssc_2d_ref = zeros(ComplexF64, F, 3, 3, 3, 3)
        RESP.accumulate_shift_spin_current_response!(
            out_ssc_2d,
            K_spin,
            occ,
            delta,
            ediff,
            0.05,
            1.0,
            1,
            N,
            2;
            frequency_pair_weights = fpw_valid,
            _frequency_contraction_scratch = s_spin,
        )
        RESP.accumulate_shift_spin_current_response!(
            out_ssc_2d_ref,
            K_spin,
            occ,
            delta,
            ediff,
            0.05,
            1.0,
            1,
            N,
            2,
        )
        @test out_ssc_2d == out_ssc_2d_ref && out_ssc_2d[1, 3, 1, 1, 1] == 0.0 + 0.0im
        # ShiftSpinCurrent: valid exact 3D GEMM matches scalar reference within machine precision.
        out_ssc_3d = zeros(ComplexF64, F, 3, 3, 3, 3)
        out_ssc_3d_ref = zeros(ComplexF64, F, 3, 3, 3, 3)
        RESP.accumulate_shift_spin_current_response!(
            out_ssc_3d,
            K_spin,
            occ,
            delta,
            ediff,
            0.05,
            1.0,
            1,
            N,
            3;
            frequency_pair_weights = fpw_valid,
            _frequency_contraction_scratch = s_spin,
        )
        RESP.accumulate_shift_spin_current_response!(
            out_ssc_3d_ref,
            K_spin,
            occ,
            delta,
            ediff,
            0.05,
            1.0,
            1,
            N,
            3,
        )
        @test maximum(abs.(out_ssc_3d .- out_ssc_3d_ref)) <= 1.0e-13

        # InjectionCurrent: padded 3x3x3 buffers with spatial_dimension=2 leave axis 3 untouched; exact 3D GEMM matches scalar.
        out_ic_2d = zeros(ComplexF64, F, 3, 3, 3)
        out_ic_2d_ref = zeros(ComplexF64, F, 3, 3, 3)
        RESP.accumulate_injection_current_response!(
            out_ic_2d,
            K_margin,
            occ,
            delta,
            1.0,
            1,
            N,
            2;
            _frequency_contraction_scratch = s_valid,
        )
        RESP.accumulate_injection_current_response!(
            out_ic_2d_ref,
            K_margin,
            occ,
            delta,
            1.0,
            1,
            N,
            2,
        )
        @test out_ic_2d == out_ic_2d_ref && out_ic_2d[1, 3, 1, 1] == 0.0 + 0.0im
        out_ic_3d = zeros(ComplexF64, F, 3, 3, 3)
        out_ic_3d_ref = zeros(ComplexF64, F, 3, 3, 3)
        RESP.accumulate_injection_current_response!(
            out_ic_3d,
            K_margin,
            occ,
            delta,
            1.0,
            1,
            N,
            3;
            _frequency_contraction_scratch = s_valid,
        )
        RESP.accumulate_injection_current_response!(
            out_ic_3d_ref,
            K_margin,
            occ,
            delta,
            1.0,
            1,
            N,
            3,
        )
        @test maximum(abs.(out_ic_3d .- out_ic_3d_ref)) <= 1.0e-13

        # InjectionSpinCurrent: padded 3x3x3x3 buffers with spatial_dimension=2 leave axis 3 untouched; exact 3D GEMM matches scalar.
        out_isc_2d = zeros(ComplexF64, F, 3, 3, 3, 3)
        out_isc_2d_ref = zeros(ComplexF64, F, 3, 3, 3, 3)
        RESP.accumulate_injection_spin_current_response!(
            out_isc_2d,
            K_spin,
            occ,
            delta,
            1.0,
            1,
            N,
            2;
            _frequency_contraction_scratch = s_spin,
        )
        RESP.accumulate_injection_spin_current_response!(
            out_isc_2d_ref,
            K_spin,
            occ,
            delta,
            1.0,
            1,
            N,
            2,
        )
        @test out_isc_2d == out_isc_2d_ref && out_isc_2d[1, 3, 1, 1, 1] == 0.0 + 0.0im
        out_isc_3d = zeros(ComplexF64, F, 3, 3, 3, 3)
        out_isc_3d_ref = zeros(ComplexF64, F, 3, 3, 3, 3)
        RESP.accumulate_injection_spin_current_response!(
            out_isc_3d,
            K_spin,
            occ,
            delta,
            1.0,
            1,
            N,
            3;
            _frequency_contraction_scratch = s_spin,
        )
        RESP.accumulate_injection_spin_current_response!(
            out_isc_3d_ref,
            K_spin,
            occ,
            delta,
            1.0,
            1,
            N,
            3,
        )
        @test maximum(abs.(out_isc_3d .- out_isc_3d_ref)) <= 1.0e-13

        # PhotonDragInjectionCurrent: padded spatial_dimension=2 leaves axis 3 untouched, SubArray views safely fall back without MethodError, exact 3D GEMM matches scalar.
        fw_pd = fill(0.75, F)
        out_pd_2d = zeros(ComplexF64, F, 3, 3, 3)
        out_pd_2d_ref = zeros(ComplexF64, F, 3, 3, 3)
        RESP.accumulate_photon_drag_injection_current_response!(
            out_pd_2d,
            K_margin,
            occ,
            delta,
            fw_pd,
            1.0,
            1,
            N,
            1,
            N,
            2;
            _frequency_contraction_scratch = s_valid,
        )
        RESP.accumulate_photon_drag_injection_current_response!(
            out_pd_2d_ref,
            K_margin,
            occ,
            delta,
            fw_pd,
            1.0,
            1,
            N,
            1,
            N,
            2,
        )
        @test out_pd_2d == out_pd_2d_ref && out_pd_2d[1, 3, 1, 1] == 0.0 + 0.0im
        out_pd_parent = zeros(ComplexF64, F + 2, 3, 3, 3)
        out_pd_view = @view out_pd_parent[1:F, :, :, :]
        delta_parent = zeros(Float64, F + 2, N, N)
        delta_parent[1:F, :, :] .= delta
        delta_view = @view delta_parent[1:F, :, :]
        out_pd_3d_ref = zeros(ComplexF64, F, 3, 3, 3)
        RESP.accumulate_photon_drag_injection_current_response!(
            out_pd_view,
            K_margin,
            occ,
            delta_view,
            fw_pd,
            1.0,
            1,
            N,
            1,
            N,
            3;
            _frequency_contraction_scratch = s_valid,
        )
        RESP.accumulate_photon_drag_injection_current_response!(
            out_pd_3d_ref,
            K_margin,
            occ,
            delta,
            fw_pd,
            1.0,
            1,
            N,
            1,
            N,
            3,
        )
        @test out_pd_view == out_pd_3d_ref &&
              all(iszero, @view out_pd_parent[(F + 1):(F + 2), :, :, :])
        out_pd_3d = zeros(ComplexF64, F, 3, 3, 3)
        RESP.accumulate_photon_drag_injection_current_response!(
            out_pd_3d,
            K_margin,
            occ,
            delta,
            fw_pd,
            1.0,
            1,
            N,
            1,
            N,
            3;
            _frequency_contraction_scratch = s_valid,
        )
        @test maximum(abs.(out_pd_3d .- out_pd_3d_ref)) <= 1.0e-13

        # (g) Precheck R2 counterexamples #1-#6: short delta/energy_differences/frequency_weights, compact-branch short output, scratch-vs-energy alias, and output-vs-kernel alias on scalar fallback.
        delta_short = ones(Float64, F, N, N - 1)
        @test_throws DimensionMismatch RESP.accumulate_injection_current_response!(
            zeros(ComplexF64, F, 3, 3, 3),
            K_margin,
            occ,
            delta_short,
            1.0,
            1,
            N,
            3;
            _frequency_contraction_scratch = s_valid,
        )
        @test_throws DimensionMismatch RESP.accumulate_injection_spin_current_response!(
            zeros(ComplexF64, F, 3, 3, 3, 3),
            K_spin,
            occ,
            delta_short,
            1.0,
            1,
            N,
            3;
            _frequency_contraction_scratch = s_spin,
        )
        @test_throws DimensionMismatch RESP.accumulate_shift_spin_current_response!(
            zeros(ComplexF64, F, 3, 3, 3, 3),
            K_spin,
            occ,
            delta_short,
            ediff,
            0.05,
            1.0,
            1,
            N,
            3;
            frequency_pair_weights = fpw_valid,
            _frequency_contraction_scratch = s_spin,
        )
        @test_throws DimensionMismatch RESP.accumulate_photon_drag_injection_current_response!(
            zeros(ComplexF64, F, 3, 3, 3),
            K_margin,
            occ,
            delta_short,
            fw_pd,
            1.0,
            1,
            N,
            1,
            N,
            3;
            _frequency_contraction_scratch = s_valid,
        )
        # R2 #2: ShiftSpinCurrent padded 2D fallback with 1x1 energy_differences must reject.
        @test_throws DimensionMismatch RESP.accumulate_shift_spin_current_response!(
            zeros(ComplexF64, F, 3, 3, 3, 3),
            K_spin,
            occ,
            delta,
            ones(Float64, 1, 1),
            0.05,
            1.0,
            1,
            N,
            2;
            frequency_pair_weights = fpw_valid,
            _frequency_contraction_scratch = s_spin,
        )
        # R2 #3: PhotonDrag with SubArray view and short frequency_contraction_weights (199 < 200) must reject.
        @test_throws DimensionMismatch RESP.accumulate_photon_drag_injection_current_response!(
            out_pd_view,
            K_margin,
            occ,
            delta_view,
            ones(Float64, F - 1),
            1.0,
            1,
            N,
            1,
            N,
            3;
            _frequency_contraction_scratch = s_valid,
        )
        # R2 #4: active_pairs_nmajor compact branch with undersized output axis must reject across all 4 siblings.
        @test_throws DimensionMismatch RESP.accumulate_injection_current_response!(
            zeros(ComplexF64, 1, 2, 2, 1),
            ones(ComplexF64, 2, 2, 2, 2, 2),
            ones(Float64, 2, 2),
            ones(Float64, 1, 2, 2),
            1.0,
            1,
            2,
            2;
            active_pairs_nmajor = [(1, 2)],
        )
        @test_throws DimensionMismatch RESP.accumulate_injection_spin_current_response!(
            zeros(ComplexF64, 1, 2, 3, 2, 1),
            ones(ComplexF64, 2, 2, 2, 3, 2, 2),
            ones(Float64, 2, 2),
            ones(Float64, 1, 2, 2),
            1.0,
            1,
            2,
            2;
            active_pairs_nmajor = [(1, 2)],
        )
        @test_throws DimensionMismatch RESP.accumulate_shift_spin_current_response!(
            zeros(ComplexF64, 1, 2, 3, 2, 1),
            ones(ComplexF64, 2, 2, 2, 3, 2, 2),
            ones(Float64, 2, 2),
            ones(Float64, 1, 2, 2),
            ones(Float64, 2, 2),
            0.05,
            1.0,
            1,
            2,
            2;
            active_pairs_nmajor = [(1, 2)],
        )
        @test_throws DimensionMismatch RESP.accumulate_photon_drag_injection_current_response!(
            zeros(ComplexF64, 1, 2, 2, 1),
            ones(ComplexF64, 2, 2, 2, 2, 2),
            ones(Float64, 2, 2),
            ones(Float64, 1, 2, 2),
            ones(Float64, 1),
            1.0,
            1,
            2,
            1,
            2,
            2;
            active_pairs_nmajor = [(1, 2)],
        )
        # R2 #5: ShiftSpinCurrent energy_differences aliasing scratch.kernel_real must reject.
        s_spin_24 = RESP._FrequencyContractionScratch(F, 24; pair_block = 24)
        @test_throws ArgumentError RESP.accumulate_shift_spin_current_response!(
            zeros(ComplexF64, F, 2, 3, 2, 2),
            zeros(ComplexF64, 24, 24, 2, 3, 2, 2),
            ones(Float64, 24, 24),
            ones(Float64, F, 24, 24),
            s_spin_24.kernel_real,
            0.05,
            1.0,
            1,
            24,
            2;
            frequency_pair_weights = zeros(Float64, 24, 24),
            _frequency_contraction_scratch = s_spin_24,
        )
        # R2 #6: InjectionCurrent output aliasing reshaped kernel on padded 2D scalar fallback must reject.
        out_alias_ic = ones(ComplexF64, 256, 3, 3, 3)
        K_alias_ic = reshape(out_alias_ic, 16, 16, 3, 3, 3)
        @test_throws ArgumentError RESP.accumulate_injection_current_response!(
            out_alias_ic,
            K_alias_ic,
            ones(Float64, 16, 16),
            ones(Float64, 256, 16, 16),
            1.0,
            1,
            16,
            2,
        )

        # (h) Precheck R3 counterexamples: Int64 overflow band range, compact active_pairs outside window, and non-injective PhotonDrag output view.
        @test_throws DimensionMismatch RESP.accumulate_injection_current_response!(
            zeros(ComplexF64, 1, 2, 2, 2),
            ones(ComplexF64, 2, 2, 2, 2, 2),
            ones(Float64, 2, 2),
            ones(Float64, 1, 2, 2),
            1.0,
            -16,
            typemax(Int),
            2,
        )
        @test_throws DimensionMismatch RESP.accumulate_injection_spin_current_response!(
            zeros(ComplexF64, 1, 2, 3, 2, 2),
            ones(ComplexF64, 2, 2, 2, 3, 2, 2),
            ones(Float64, 2, 2),
            ones(Float64, 1, 2, 2),
            1.0,
            -16,
            typemax(Int),
            2,
        )
        @test_throws DimensionMismatch RESP.accumulate_shift_spin_current_response!(
            zeros(ComplexF64, 1, 2, 3, 2, 2),
            ones(ComplexF64, 2, 2, 2, 3, 2, 2),
            ones(Float64, 2, 2),
            ones(Float64, 1, 2, 2),
            ones(Float64, 2, 2),
            0.05,
            1.0,
            -16,
            typemax(Int),
            2,
        )
        @test_throws DimensionMismatch RESP.accumulate_photon_drag_injection_current_response!(
            zeros(ComplexF64, 1, 2, 2, 2),
            ones(ComplexF64, 2, 2, 2, 2, 2),
            ones(Float64, 2, 2),
            ones(Float64, 1, 2, 2),
            ones(Float64, 1),
            1.0,
            -16,
            typemax(Int),
            1,
            2,
            2,
        )
        # Active pair outside declared band window 1:2 in 3-band arrays must reject across all 4 siblings.
        @test_throws BoundsError RESP.accumulate_injection_current_response!(
            zeros(ComplexF64, 1, 2, 2, 2),
            ones(ComplexF64, 3, 3, 2, 2, 2),
            ones(Float64, 3, 3),
            ones(Float64, 1, 3, 3),
            1.0,
            1,
            2,
            2;
            active_pairs_nmajor = [(3, 1)],
        )
        @test_throws BoundsError RESP.accumulate_injection_spin_current_response!(
            zeros(ComplexF64, 1, 2, 3, 2, 2),
            ones(ComplexF64, 3, 3, 2, 3, 2, 2),
            ones(Float64, 3, 3),
            ones(Float64, 1, 3, 3),
            1.0,
            1,
            2,
            2;
            active_pairs_nmajor = [(3, 1)],
        )
        @test_throws BoundsError RESP.accumulate_shift_spin_current_response!(
            zeros(ComplexF64, 1, 2, 3, 2, 2),
            ones(ComplexF64, 3, 3, 2, 3, 2, 2),
            ones(Float64, 3, 3),
            ones(Float64, 1, 3, 3),
            ones(Float64, 3, 3),
            0.05,
            1.0,
            1,
            2,
            2;
            active_pairs_nmajor = [(3, 1)],
        )
        @test_throws BoundsError RESP.accumulate_photon_drag_injection_current_response!(
            zeros(ComplexF64, 1, 2, 2, 2),
            ones(ComplexF64, 3, 3, 2, 2, 2),
            ones(Float64, 3, 3),
            ones(Float64, 1, 3, 3),
            ones(Float64, 1),
            1.0,
            1,
            2,
            1,
            2,
            2;
            active_pairs_nmajor = [(3, 1)],
        )
        # Non-injective PhotonDrag output view (repeated frequency index) must reject, while unique Vector{Int} SubArray succeeds.
        pd_dup_view = view(zeros(ComplexF64, 1, 3, 3, 3),fill(1, F),:,:,:)
        @test_throws ArgumentError RESP.accumulate_photon_drag_injection_current_response!(
            pd_dup_view,
            K_margin,
            occ,
            delta,
            fw_pd,
            1.0,
            1,
            N,
            1,
            N,
            3;
            _frequency_contraction_scratch = s_valid,
        )
        pd_vec_parent = zeros(ComplexF64, F + 2, 3, 3, 3)
        pd_vec_view = view(pd_vec_parent,collect(1:F),:,:,:)
        RESP.accumulate_photon_drag_injection_current_response!(
            pd_vec_view,
            K_margin,
            occ,
            delta,
            fw_pd,
            1.0,
            1,
            N,
            1,
            N,
            3;
            _frequency_contraction_scratch = s_valid,
        )
        @test pd_vec_view == out_pd_3d_ref &&
              all(iszero, @view pd_vec_parent[(F + 1):(F + 2), :, :, :])
    end

    # 2. P1-01: Mutating grid.origin or grid.directions after enable_mixed_fourier! must be rejected before cache hit or factor reuse.
    let
        lat = Matrix{Float64}(I, 3, 3)
        rv = Int[1 -1; 0 0; 0 0]
        degs = Int[1, 1]
        H_r = zeros(ComplexF64, 1, 1, 2)
        H_r[1, 1, 1] = 0.5 + 0.0im
        H_r[1, 1, 2] = 0.5 + 0.0im
        pos_r = zeros(ComplexF64, 1, 1, 3, 2)
        pos_r[1, 1, 1, 1] = 0.25 + 0.0im
        pos_r[1, 1, 1, 2] = 0.25 + 0.0im
        tb = WannierNLQG.Core.TightBindingModel(lat, 1, 2, degs, rv, H_r, pos_r)
        plan = ME.compile_matrix_plan(
            ME.MatrixElementRequest(ME.SPECTRUM, ME.WANNIER_POSITION; spatial_dimension = 3);
            source_gauge_required = false,
        )
        ws = ME.MatrixElementWorkspace(tb, plan)
        ME.prepare_real_space!(ws, tb)
        grid, _ = ME.mixed_fourier_grid(tb, (4, 1, 1); nkdiv = (4, 1, 1), nkfft = (1, 1, 1))
        prov = ME.enable_mixed_fourier!(ws, tb, grid)
        try
            dest_h = fill(ComplexF64(99.0, -99.0), 1, 1)
            dest_a = fill(ComplexF64(88.0, -88.0), 1, 1, 3)
            k0 = [0.0, 0.0, 0.0]
            ME.begin_mixed_kpoint!(ws, k0, (0, 0, 0))
            ME._mixed_copy!(dest_h, ws, tb, Val(:H), k0)
            @test isapprox(dest_h[1, 1], 1.0 + 0.0im; atol = 1.0e-14)

            # Audit #3b P1-01 exact counterexample: mutate origin[1]=0.5 and re-query same logical point at k=[0.5,0,0].
            grid.origin[1] = 0.5
            k_shift = [0.5, 0.0, 0.0]
            ME.begin_mixed_kpoint!(ws, k_shift, (0, 0, 0))
            fill!(dest_h, ComplexF64(99.0, -99.0))
            @test_throws ArgumentError ME._mixed_copy!(dest_h, ws, tb, Val(:H), k_shift)
            @test dest_h[1, 1] == ComplexF64(99.0, -99.0)
            # New group (:A) attempting to reuse cached pack_factors must also be rejected.
            @test_throws ArgumentError ME._mixed_copy!(dest_a, ws, tb, Val(:A), k_shift)
            @test all(==(ComplexF64(88.0, -88.0)), dest_a)

            # Mutating grid.directions must likewise be rejected on both cached (:H) and new (:A) groups.
            grid.origin[1] = 0.0
            grid.directions[1, 1] = 2.0
            ME.begin_mixed_kpoint!(ws, k0, (0, 0, 0))
            @test_throws ArgumentError ME._mixed_copy!(dest_h, ws, tb, Val(:H), k0)
            @test dest_h[1, 1] == ComplexF64(99.0, -99.0)
            @test_throws ArgumentError ME._mixed_copy!(dest_a, ws, tb, Val(:A), k0)
            @test all(==(ComplexF64(88.0, -88.0)), dest_a)

            # Restoring original grid recovers exact hit and maintains 0-byte validation allocation.
            grid.directions[1, 1] = 1.0
            ME._mixed_copy!(dest_h, ws, tb, Val(:H), k0)
            @test isapprox(dest_h[1, 1], 1.0 + 0.0im; atol = 1.0e-14)
            _val_alloc(p, m, src) =
                @allocated WannierNLQG.Responses.MatrixElements._mixed_validate_provider_and_metadata(
                    p,
                    m,
                    src,
                    (0.0, 0.0, 0.0),
                )
            _val_alloc(prov, tb, tb.hamiltonian_r)
            @test _val_alloc(prov, tb, tb.hamiltonian_r) == 0
        finally
            ME.disable_mixed_fourier!(ws)
        end
        # Positive control: cleanly rebuilding provider with shifted origin=[0.5,0,0] produces cos(pi) = -1.0.
        grid_shifted = ME.MixedFourierGrid(
            grid.mesh,
            grid.nkdiv,
            grid.nkfft,
            grid.factor_source,
            copy(grid.r_grid),
            [0.5, 0.0, 0.0],
            Matrix{Float64}(I, 3, 3),
        )
        ME.enable_mixed_fourier!(ws, tb, grid_shifted)
        try
            dest_sh = zeros(ComplexF64, 1, 1)
            k_sh = [0.5, 0.0, 0.0]
            ME.begin_mixed_kpoint!(ws, k_sh, (0, 0, 0))
            ME._mixed_copy!(dest_sh, ws, tb, Val(:H), k_sh)
            @test isapprox(dest_sh[1, 1], -1.0 + 0.0im; atol = 1.0e-14)
        finally
            ME.disable_mixed_fourier!(ws)
        end
    end

    # 3. P1-04: Multi-dimensional pending storage always locks leading axes regardless of pending_width, and 1D multi-point rejects omitting pending_width.
    let
        pending2d = fill(ComplexF64(-1.0, 0.0), 2, 2)
        pcount = Int[0]
        plane = Int[0]
        pwidth = Int[0]
        pfilled = [falses(2)]
        btargets = Vector{Vector{Int}}([[1, 2]])
        pslots = Dict(101 => 1, 102 => 2)
        b1_1 = ComplexF64[10.0]
        b2_1 = ComplexF64[20.0]
        bufs_1 = Vector{Vector{ComplexF64}}([b1_1, b2_1])

        # Audit #3b P1-04 exact counterexample: 2x2 pending with width-1 value and explicit pwidth must reject on call 1.
        @test_throws DimensionMismatch RR._lane_block_record_and_flush!(
            pending2d,
            pcount,
            plane,
            btargets,
            pslots,
            bufs_1,
            1,
            101,
            1,
            ComplexF64[1.0],
            pfilled,
            pwidth,
        )
        @test pcount[1] == 0 && pwidth[1] == 0 && all(==(ComplexF64(-1.0, 0.0)), pending2d)
        @test b1_1 == ComplexF64[10.0] && b2_1 == ComplexF64[20.0]

        # Omitted -> explicit AND explicit -> omitted on multi-dim 2x2 pending are both rejected immediately (multi-dim rejects pending_width mode altogether).
        b1_2 = ComplexF64[10.0, 11.0]
        b2_2 = ComplexF64[20.0, 21.0]
        bufs_2 = Vector{Vector{ComplexF64}}([b1_2, b2_2])
        @test_throws DimensionMismatch RR._lane_block_record_and_flush!(
            pending2d,
            pcount,
            plane,
            btargets,
            pslots,
            bufs_2,
            1,
            101,
            1,
            ComplexF64[1.0, 2.0],
            pfilled,
            pwidth,
        )
        @test pcount[1] == 0 && pwidth[1] == 0 && all(==(ComplexF64(-1.0, 0.0)), pending2d)
        @test b1_2 == ComplexF64[10.0, 11.0] && b2_2 == ComplexF64[20.0, 21.0]
        RR._lane_block_record_and_flush!(
            pending2d,
            pcount,
            plane,
            btargets,
            pslots,
            bufs_2,
            1,
            101,
            1,
            ComplexF64[1.0, 2.0],
            pfilled,
        )
        @test pcount[1] == 1 && pwidth[1] == 0
        @test_throws DimensionMismatch RR._lane_block_record_and_flush!(
            pending2d,
            pcount,
            plane,
            btargets,
            pslots,
            bufs_2,
            1,
            102,
            1,
            ComplexF64[3.0, 4.0],
            pfilled,
            pwidth,
        )
        @test pcount[1] == 1 && b1_2 == ComplexF64[10.0, 11.0] && b2_2 == ComplexF64[20.0, 21.0]
        RR._lane_block_record_and_flush!(
            pending2d,
            pcount,
            plane,
            btargets,
            pslots,
            bufs_2,
            1,
            102,
            1,
            ComplexF64[3.0, 4.0],
            pfilled,
        )
        @test pcount[1] == 0 && b1_2 == ComplexF64[11.0, 13.0] && b2_2 == ComplexF64[23.0, 25.0]

        # Explicit -> omitted switch mid-batch on 1D pending is rejected and preserves call 1 state.
        pending1d = fill(ComplexF64(-1.0, 0.0), 4)
        pc1 = Int[0]
        pl1 = Int[0]
        pw1 = Int[0]
        pf1 = [falses(2)]
        b1_s = ComplexF64[10.0]
        b2_s = ComplexF64[20.0]
        bufs_s = Vector{Vector{ComplexF64}}([b1_s, b2_s])
        RR._lane_block_record_and_flush!(
            pending1d,
            pc1,
            pl1,
            btargets,
            pslots,
            bufs_s,
            1,
            101,
            1,
            ComplexF64[1.0],
            pf1,
            pw1,
        )
        @test pc1[1] == 1 && pw1[1] == 1
        @test_throws DimensionMismatch RR._lane_block_record_and_flush!(
            pending1d,
            pc1,
            pl1,
            btargets,
            pslots,
            bufs_2,
            1,
            102,
            1,
            ComplexF64[2.0, 3.0],
            pf1,
        )
        @test pc1[1] == 1 && pw1[1] == 1 && pending1d[1] == ComplexF64(1.0, 0.0)
        RR._lane_block_record_and_flush!(
            pending1d,
            pc1,
            pl1,
            btargets,
            pslots,
            bufs_s,
            1,
            102,
            1,
            ComplexF64[2.0],
            pf1,
            pw1,
        )
        @test pc1[1] == 0 && pw1[1] == 0 && b1_s == ComplexF64[11.0] && b2_s == ComplexF64[22.0]

        # Precheck R2 #7: non-dense / non-injective pending_worker view (duplicate column indices) must reject atomically.
        pending_dup_view = view(zeros(ComplexF64, 1, 1), :, [1, 1])
        pc_v = Int[0]
        pl_v = Int[0]
        pf_v = [falses(2)]
        bv1 = ComplexF64[0.0]
        bv2 = ComplexF64[0.0]
        @test_throws ArgumentError RR._lane_block_record_and_flush!(
            pending_dup_view,
            pc_v,
            pl_v,
            btargets,
            pslots,
            Vector{Vector{ComplexF64}}([bv1, bv2]),
            1,
            101,
            1,
            ComplexF64[1.0],
            pf_v,
        )
        @test pc_v[1] == 0 && bv1 == ComplexF64[0.0] && bv2 == ComplexF64[0.0]
    end

    # 4. P1-06: One-time canonical tensor axis limits and raw_component_indices coverage/support validation at symmetry cache construction.
    let
        I3 = Matrix{Int}(I, 3, 3)
        inv3 = -I3
        mx3 = Diagonal(Int[-1, 1, 1]) |> Matrix
        op_id = WannierNLQG.IO.ResponseSymmetryOperation(I3, zeros(3), Float64.(I3), false)
        op_inv = WannierNLQG.IO.ResponseSymmetryOperation(inv3, zeros(3), Float64.(inv3), false)
        op_mx = WannierNLQG.IO.ResponseSymmetryOperation(mx3, zeros(3), Float64.(mx3), false)
        spec_sc = RR.NormalizedTaskSpec(
            :shift_current,
            :conventional,
            :integral,
            :SC,
            (),
            "Shift_Current",
        )

        # (a) Audit #3b P1-06 counterexample #1: 2D identity dense plan with empty!(plan.raw_component_indices) rejected at construction.
        plan_empty = RR._response_tensor_symmetry_plan(:shift_current, 2, [op_id])
        empty!(plan_empty.raw_component_indices)
        @test_throws ArgumentError RR.IntegralTaskAccumulator(
            spec_sc,
            String[],
            [zeros(ComplexF64, 2, 2, 2, 2)],
            zeros(ComplexF64, 2, 2, 2, 2),
            zeros(ComplexF64, 2, 2, 2, 2),
            plan_empty,
            [zeros(ComplexF64, 2, 16)],
            zeros(ComplexF64, 2, 16),
            zeros(ComplexF64, 2, 16),
            [zeros(ComplexF64, 2, 2, 2, 2)],
        )

        # (b) Audit #3b P1-06 counterexample #2: non-canonical tensor shape (2,2,1,2) rejected at construction, not deferred to reconstruction.
        plan_id = RR._response_tensor_symmetry_plan(:shift_current, 2, [op_id])
        @test_throws DimensionMismatch RR.IntegralTaskAccumulator(
            spec_sc,
            String[],
            [zeros(ComplexF64, 2, 2, 1, 2)],
            zeros(ComplexF64, 2, 2, 1, 2),
            zeros(ComplexF64, 2, 2, 1, 2),
            plan_id,
            [zeros(ComplexF64, 2, 16)],
            zeros(ComplexF64, 2, 16),
            zeros(ComplexF64, 2, 16),
            [zeros(ComplexF64, 2, 2, 1, 2)],
        )

        # (c) Selected-path plan missing a supported component or adding an unsupported component rejected at construction.
        plan_sel_drop = RR._response_tensor_symmetry_plan(:shift_current, 2, [op_id, op_mx])
        @test plan_sel_drop.accumulation_path === :selected_component_kernel_compact_coefficients
        nc_sel = size(plan_sel_drop.basis, 2) + size(plan_sel_drop.imaginary_basis, 2)
        pop!(plan_sel_drop.raw_component_indices)
        @test_throws ArgumentError RR.IntegralTaskAccumulator(
            spec_sc,
            String[],
            [zeros(ComplexF64, 2, 2, 2, 2)],
            zeros(ComplexF64, 2, 2, 2, 2),
            zeros(ComplexF64, 2, 2, 2, 2),
            plan_sel_drop,
            [zeros(ComplexF64, 2, nc_sel)],
            zeros(ComplexF64, 2, nc_sel),
            zeros(ComplexF64, 2, nc_sel),
            [zeros(ComplexF64, 2, 2, 2, 2)],
        )
        plan_sel_extra = RR._response_tensor_symmetry_plan(:shift_current, 2, [op_id, op_mx])
        extra_idx = first(setdiff(1:8, plan_sel_extra.raw_component_indices))
        push!(plan_sel_extra.raw_component_indices, extra_idx)
        @test_throws ArgumentError RR.IntegralTaskAccumulator(
            spec_sc,
            String[],
            [zeros(ComplexF64, 2, 2, 2, 2)],
            zeros(ComplexF64, 2, 2, 2, 2),
            zeros(ComplexF64, 2, 2, 2, 2),
            plan_sel_extra,
            [zeros(ComplexF64, 2, nc_sel)],
            zeros(ComplexF64, 2, nc_sel),
            zeros(ComplexF64, 2, nc_sel),
            [zeros(ComplexF64, 2, 2, 2, 2)],
        )

        # (d) Positive control: legitimate all-forbidden centrosymmetric 2D ShiftCurrent with empty support remains valid.
        plan_forb = RR._response_tensor_symmetry_plan(:shift_current, 2, [op_id, op_inv])
        @test isempty(plan_forb.raw_component_indices)
        @test size(plan_forb.basis, 2) == 0 && size(plan_forb.imaginary_basis, 2) == 0
        acc_forb = RR.IntegralTaskAccumulator(
            spec_sc,
            String[],
            [zeros(ComplexF64, 2, 2, 2, 2)],
            zeros(ComplexF64, 2, 2, 2, 2),
            zeros(ComplexF64, 2, 2, 2, 2),
            plan_forb,
            [zeros(ComplexF64, 2, 0)],
            zeros(ComplexF64, 2, 0),
            zeros(ComplexF64, 2, 0),
            [zeros(ComplexF64, 2, 2, 2, 2)],
        )
        RR.reconstruct_integral_symmetry_tensor!(acc_forb)
        @test all(==(0.0 + 0.0im), acc_forb.global_data)
    end
end

@testset "Stage 11 (3C-P0-01): Injection frequency scratch injectivity guard" begin
    RS = WannierNLQG.Responses
    F = 200
    _alloc_use_scratch(buf, n::Int) =
        @allocated WannierNLQG.Responses._use_injection_frequency_scratch(buf, n)
    _alloc_ic(out, K, occ, delta, pref, pairs, scratch) =
        @allocated WannierNLQG.Responses.accumulate_injection_current_response!(
            out,
            K,
            occ,
            delta,
            pref,
            1,
            2,
            2;
            active_pairs_nmajor = pairs,
            frequency_weight_scratch = scratch,
        )
    # 1. Helper contract: 199/200 boundary, short-length error, DenseVector fast path, injective vs non-injective views.
    @test !RS._use_injection_frequency_scratch(nothing, F)
    @test_throws ArgumentError RS._use_injection_frequency_scratch(zeros(Float64, F - 1), F)
    dense_scratch = zeros(Float64, F)
    @test !RS._use_injection_frequency_scratch(dense_scratch, 199)
    @test RS._use_injection_frequency_scratch(dense_scratch, 200)
    _alloc_use_scratch(dense_scratch, 200)
    @test _alloc_use_scratch(dense_scratch, 200) == 0

    unit_view = view(zeros(Float64, F + 4), 2:(F + 1))
    step_view = view(zeros(Float64, 2 * F), 1:2:(2 * F))
    inc_vec_view = view(zeros(Float64, F + 4), collect(2:(F + 1)))
    rev_vec_view = view(zeros(Float64, F + 4), collect((F + 1):-1:2))
    @test RS._use_injection_frequency_scratch(unit_view, F)
    @test RS._use_injection_frequency_scratch(step_view, F)
    @test RS._use_injection_frequency_scratch(inc_vec_view, F)
    @test RS._use_injection_frequency_scratch(rev_vec_view, F)
    _alloc_use_scratch(unit_view, F)
    @test _alloc_use_scratch(unit_view, F) == 0
    _alloc_use_scratch(inc_vec_view, F)
    @test _alloc_use_scratch(inc_vec_view, F) == 0

    dup_all = view(zeros(Float64, 1), fill(1, F))
    dup_last = view(zeros(Float64, F), vcat(collect(1:(F - 1)), 1))
    dup_nested = view(dup_all, 1:F)
    dup_reshaped = reshape(dup_all, F)
    dup_zero_step = view(zeros(Float64, F), StepRangeLen(1, 0, F))
    @test !RS._use_injection_frequency_scratch(dup_all, F)
    @test !RS._use_injection_frequency_scratch(dup_last, F)
    @test !RS._use_injection_frequency_scratch(dup_nested, F)
    @test !RS._use_injection_frequency_scratch(dup_reshaped, F)
    @test !RS._use_injection_frequency_scratch(dup_zero_step, F)

    # 2. All 3 injection-current families: non-injective scratch matches scratchless reference bit-for-bit and stays untouched.
    pairs = [(1, 2), (2, 1)]
    occ = [0.0 0.75; -0.75 0.0]
    delta = zeros(Float64, F, 2, 2)
    delta[1, 1, 2] = 1.25
    delta[37, 1, 2] = 0.5
    delta[200, 1, 2] = 0.0
    delta[2, 2, 1] = 2.0
    delta[199, 2, 1] = 0.25
    pref = 1.5 + 0.25im
    sentinel = -9876.5

    # (a) ConventionalInjectionCurrent
    K_ic = zeros(ComplexF64, 2, 2, 2, 2, 2)
    K_ic[1, 2, 1, 1, 1] = 1.0 + 0.5im
    K_ic[2, 1, 2, 1, 2] = -0.3 + 0.7im
    out_ic_ref = zeros(ComplexF64, F, 2, 2, 2)
    RS.accumulate_injection_current_response!(
        out_ic_ref,
        K_ic,
        occ,
        delta,
        pref,
        1,
        2,
        2;
        active_pairs_nmajor = pairs,
    )
    @test out_ic_ref[1, 1, 1, 1] != 0.0 + 0.0im

    dup_buf_ic = fill(sentinel, 1)
    dup_slots_ic = view(dup_buf_ic, fill(1, F))
    out_ic_dup = zeros(ComplexF64, F, 2, 2, 2)
    RS.accumulate_injection_current_response!(
        out_ic_dup,
        K_ic,
        occ,
        delta,
        pref,
        1,
        2,
        2;
        active_pairs_nmajor = pairs,
        frequency_weight_scratch = dup_slots_ic,
    )
    @test out_ic_dup == out_ic_ref
    @test dup_buf_ic[1] === sentinel

    uniq_buf_ic = fill(sentinel, F + 2)
    uniq_slots_ic = view(uniq_buf_ic, collect((F + 1):-1:2))
    out_ic_uniq = zeros(ComplexF64, F, 2, 2, 2)
    RS.accumulate_injection_current_response!(
        out_ic_uniq,
        K_ic,
        occ,
        delta,
        pref,
        1,
        2,
        2;
        active_pairs_nmajor = pairs,
        frequency_weight_scratch = uniq_slots_ic,
    )
    @test out_ic_uniq == out_ic_ref
    @test uniq_buf_ic[1] === sentinel && uniq_buf_ic[end] === sentinel
    @test any(!=(sentinel), uniq_slots_ic)

    dense_ic = zeros(Float64, F)
    out_ic_dense = zeros(ComplexF64, F, 2, 2, 2)
    RS.accumulate_injection_current_response!(
        out_ic_dense,
        K_ic,
        occ,
        delta,
        pref,
        1,
        2,
        2;
        active_pairs_nmajor = pairs,
        frequency_weight_scratch = dense_ic,
    )
    @test out_ic_dense == out_ic_ref
    fill!(out_ic_dense, 0.0 + 0.0im)
    _alloc_ic(out_ic_dense, K_ic, occ, delta, pref, pairs, dense_ic)
    fill!(out_ic_dense, 0.0 + 0.0im)
    @test _alloc_ic(out_ic_dense, K_ic, occ, delta, pref, pairs, dense_ic) == 0

    # (b) ConventionalInjectionSpinCurrent
    K_isc = zeros(ComplexF64, 2, 2, 2, 3, 2, 2)
    K_isc[1, 2, 1, 3, 1, 1] = 0.8 - 0.4im
    K_isc[2, 1, 2, 1, 2, 1] = 0.6 + 0.2im
    out_isc_ref = zeros(ComplexF64, F, 2, 3, 2, 2)
    RS.accumulate_injection_spin_current_response!(
        out_isc_ref,
        K_isc,
        occ,
        delta,
        pref,
        1,
        2,
        2;
        active_pairs_nmajor = pairs,
    )
    @test out_isc_ref[1, 1, 3, 1, 1] != 0.0 + 0.0im

    dup_buf_isc = fill(sentinel, 1)
    dup_slots_isc = view(dup_buf_isc, fill(1, F))
    out_isc_dup = zeros(ComplexF64, F, 2, 3, 2, 2)
    RS.accumulate_injection_spin_current_response!(
        out_isc_dup,
        K_isc,
        occ,
        delta,
        pref,
        1,
        2,
        2;
        active_pairs_nmajor = pairs,
        frequency_weight_scratch = dup_slots_isc,
    )
    @test out_isc_dup == out_isc_ref
    @test dup_buf_isc[1] === sentinel

    uniq_buf_isc = fill(sentinel, F + 2)
    uniq_slots_isc = view(uniq_buf_isc, collect(2:(F + 1)))
    out_isc_uniq = zeros(ComplexF64, F, 2, 3, 2, 2)
    RS.accumulate_injection_spin_current_response!(
        out_isc_uniq,
        K_isc,
        occ,
        delta,
        pref,
        1,
        2,
        2;
        active_pairs_nmajor = pairs,
        frequency_weight_scratch = uniq_slots_isc,
    )
    @test out_isc_uniq == out_isc_ref
    @test any(!=(sentinel), uniq_slots_isc)

    # (c) ConventionalPhotonDragInjectionCurrent
    freq_w = collect(range(0.5, 2.5; length = F))
    out_pdic_ref = zeros(ComplexF64, F, 2, 2, 2)
    RS.accumulate_photon_drag_injection_current_response!(
        out_pdic_ref,
        K_ic,
        occ,
        delta,
        freq_w,
        pref,
        1,
        2,
        1,
        2,
        2;
        active_pairs_nmajor = pairs,
    )
    @test out_pdic_ref[1, 1, 1, 1] != 0.0 + 0.0im

    dup_buf_pdic = fill(sentinel, 1)
    dup_slots_pdic = view(dup_buf_pdic, fill(1, F))
    out_pdic_dup = zeros(ComplexF64, F, 2, 2, 2)
    RS.accumulate_photon_drag_injection_current_response!(
        out_pdic_dup,
        K_ic,
        occ,
        delta,
        freq_w,
        pref,
        1,
        2,
        1,
        2,
        2;
        active_pairs_nmajor = pairs,
        frequency_weight_scratch = dup_slots_pdic,
    )
    @test out_pdic_dup == out_pdic_ref
    @test dup_buf_pdic[1] === sentinel

    uniq_buf_pdic = fill(sentinel, F + 2)
    uniq_slots_pdic = view(uniq_buf_pdic, collect((F + 1):-1:2))
    out_pdic_uniq = zeros(ComplexF64, F, 2, 2, 2)
    RS.accumulate_photon_drag_injection_current_response!(
        out_pdic_uniq,
        K_ic,
        occ,
        delta,
        freq_w,
        pref,
        1,
        2,
        1,
        2,
        2;
        active_pairs_nmajor = pairs,
        frequency_weight_scratch = uniq_slots_pdic,
    )
    @test out_pdic_uniq == out_pdic_ref
    @test any(!=(sentinel), uniq_slots_pdic)
end

@testset "Stage 11 (P1-03): Mixed committed_degeneracies byte budget accounting" begin
    ME = WannierNLQG.MatrixElements
    tb_model = WannierNLQG.IO.read_wannier_tb(
        joinpath(@__DIR__, "..", "examples", "fixtures", "synthetic_runtime", "synthetic_tb.dat"),
    )
    plan = ME.compile_matrix_plan(ME.MatrixElementRequest(ME.SPECTRUM; spatial_dimension = 2))
    grid, reason = ME.mixed_fourier_grid(tb_model, (8, 8, 1); nkdiv = (2, 2, 1), nkfft = (4, 4, 1))
    @test isempty(reason)

    deg_bytes = sizeof(Int) * tb_model.num_r_vectors
    @test deg_bytes > 0
    @test ME._mixed_entry_degeneracy_bytes(tb_model) == deg_bytes
    fft_only_bytes =
        sizeof(ComplexF64) * prod(grid.nkfft) * tb_model.num_orbitals * tb_model.num_orbitals * 1
    expected_entry_bytes = fft_only_bytes + deg_bytes
    @test ME._mixed_entry_bytes(grid, tb_model, plan, :H) == expected_entry_bytes

    ws_est = ME.prepare_real_space!(ME.MatrixElementWorkspace(tb_model, plan), tb_model)
    est = ME.mixed_fourier_buffer_estimate(
        grid,
        ws_est,
        tb_model;
        offset_count = 1,
        safety_factor = 1.0,
        memory_limit_bytes = 0,
    )
    @test est.bytes_per_offset == expected_entry_bytes
    @test est.largest_group_bytes == expected_entry_bytes
    @test est.estimated_bytes == expected_entry_bytes

    # Preflight rejects a budget that fits only the ComplexF64 FFT buffer without committed_degeneracies.
    ws_reject = ME.prepare_real_space!(ME.MatrixElementWorkspace(tb_model, plan), tb_model)
    @test_throws ErrorException ME.enable_mixed_fourier!(
        ws_reject,
        tb_model,
        grid;
        memory_limit_bytes = fft_only_bytes,
    )

    # Exact single-entry budget (FFT buffer + committed_degeneracies) succeeds and tracks exact bytes.
    ws_exact = ME.prepare_real_space!(ME.MatrixElementWorkspace(tb_model, plan), tb_model)
    ME.enable_mixed_fourier!(ws_exact, tb_model, grid; memory_limit_bytes = expected_entry_bytes)
    try
        dst = zeros(ComplexF64, tb_model.num_orbitals, tb_model.num_orbitals)
        k1 = [0.0, 0.0, 0.0]
        ME.begin_mixed_kpoint!(ws_exact, k1)
        @test ME._mixed_copy!(dst, ws_exact, tb_model, :H, k1)
        st1 = ME.mixed_fourier_stats(ws_exact)
        @test st1.current_allocated_bytes == expected_entry_bytes
        @test st1.peak_allocated_bytes == expected_entry_bytes
        # Warm metadata validation must remain zero-allocation and cache hit must return cached values cleanly.
        prov_exact = ME._mixed_provider(ws_exact)
        _alloc_mixed_val(p, m, src, dlt) =
            @allocated WannierNLQG.MatrixElements._mixed_validate_provider_and_metadata(
                p,
                m,
                src,
                dlt,
            )
        @test ME._mixed_copy!(dst, ws_exact, tb_model, Val(:H), k1)
        _alloc_mixed_val(prov_exact, tb_model, tb_model.hamiltonian_r, (0.0, 0.0, 0.0))
        @test _alloc_mixed_val(prov_exact, tb_model, tb_model.hamiltonian_r, (0.0, 0.0, 0.0)) == 0
        @test ME.mixed_fourier_stats(ws_exact).cache_hits == 1
    finally
        ME.disable_mixed_fourier!(ws_exact)
    end

    # Tight 2-block budget: fits 2 raw FFT buffers + 1 degeneracy vector, NOT 2 full entries -> must evict!
    tight_two_limit = 2 * fft_only_bytes + deg_bytes
    @test tight_two_limit < 2 * expected_entry_bytes
    ws_tight = ME.prepare_real_space!(ME.MatrixElementWorkspace(tb_model, plan), tb_model)
    ME.enable_mixed_fourier!(ws_tight, tb_model, grid; memory_limit_bytes = tight_two_limit)
    try
        dst = zeros(ComplexF64, tb_model.num_orbitals, tb_model.num_orbitals)
        k1 = [0.0, 0.0, 0.0]
        k2 = [0.125, 0.0, 0.0]
        ME.begin_mixed_kpoint!(ws_tight, k1)
        @test ME._mixed_copy!(dst, ws_tight, tb_model, :H, k1)
        ME.begin_mixed_kpoint!(ws_tight, k2)
        @test ME._mixed_copy!(dst, ws_tight, tb_model, :H, k2)
        st_tight = ME.mixed_fourier_stats(ws_tight)
        @test st_tight.evictions >= 1
        @test st_tight.cache_entries == 1
        @test st_tight.current_allocated_bytes == expected_entry_bytes
        @test st_tight.peak_allocated_bytes <= tight_two_limit
    finally
        ME.disable_mixed_fourier!(ws_tight)
    end

    # NonorthogonalLocalizedModel allocates Int[] for committed_degeneracies (0-byte degeneracy payload).
    no_h = zeros(ComplexF64, 1, 1, 1)
    no_h[1, 1, 1] = 1.0 + 0.0im
    no_s = zeros(ComplexF64, 1, 1, 1)
    no_s[1, 1, 1] = 1.0 + 0.0im
    no_model = WannierNLQG.Core.NonorthogonalLocalizedModel(;
        lattice = Matrix{Float64}(I, 3, 3),
        r_vectors = reshape([0, 0, 0], 3, 1),
        hamiltonian_r = no_h,
        overlap_r = no_s,
        position_r = nothing,
    )
    @test ME._mixed_entry_degeneracy_bytes(no_model) == 0
end

end
