using Test, LinearAlgebra
@testset "Bounded response route preserves canonical lane inputs" begin
    R=WannierNLQG.Runtime;
    M=WannierNLQG.MatrixElements
    for (divs, fft) in [
            ((1, 1, 1), (1, 1, 1)),
            ((1, 1, 1), (3, 3, 3)),
            ((3, 2, 1), (2, 2, 2)),
            ((4, 4, 4), (3, 3, 3)),
        ],
        ranks in (1, 2, 4, 7)

        mesh=divs .* fft;
        points=prod(mesh);
        width=3
        grid=M.MixedFourierGrid(
            mesh,
            divs,
            fft,
            :explicit,
            zeros(Int, 3, 1),
            zeros(3),
            Matrix{Float64}(I, 3, 3),
        )
        routes=[
            R._spectral_block_route_plan(grid, points, width, r, ranks, 10^8) for r in 0:(ranks - 1)
        ]
        @test all(!isnothing, routes)
        @test sort!(
            reduce(vcat, [x.local_indices for x in routes]; init = Int[]),
        )==collect(1:points)
        for src in 1:ranks
            route=routes[src]
            for i in route.local_indices
                value=reshape([sin(i+e/7) for e in 1:width], width, 1, 1, 1)
                R._spectral_route_record!(route, i, value, 1:width, [(1, 1)], (:total,))
            end
            @test all(route.written)
            @test_throws ErrorException R._spectral_route_record!(
                route,
                isempty(route.local_indices) ? 1 : first(route.local_indices),
                zeros(width, 1, 1, 1),
                1:width,
                [(1, 1)],
                (:total,),
            )
        end
        # Independent local transport reference: concatenate each receiver's
        # source segments, preserving actualMPI sender order. No collective here.
        for dst in 1:ranks
            receive=Float64[]
            for src in 1:ranks
                offset=sum(routes[src].sendcounts[1:(dst - 1)])
                n=routes[src].sendcounts[dst]
                @test n==routes[dst].recvcounts[src]
                append!(receive, view(routes[src].sendvalues, (offset + 1):(offset + n)))
            end
            @test length(receive)==length(routes[dst].recvvalues)
            for i in routes[dst].recvpoints, e in 1:width
                @test isequal(receive[(routes[dst].recvslots[i] - 1) * width + e], sin(i+e/7))
            end
            @test isnothing(R._spectral_block_route_plan(grid, points, width, dst-1, ranks, 1))
        end
    end
    ctx=R.MPIExecutionContext(false, false)
    send=Float64[1, -0.0, 3];
    receive=zeros(3)
    @test R.mpi_context_exchange_responses!(ctx, send, [3], receive, [3], nothing)===receive
    @test isequal(send, receive)
    @test isempty(R.mpi_context_exchange_responses!(ctx, Float64[], [0], Float64[], [0], nothing))
    for (sc, rc) in [([2], [3]), ([-1], [3]), ([3], [2]), ([typemax(Int)], [3])]
        saved=copy(receive)
        @test_throws ArgumentError R.mpi_context_exchange_responses!(
            ctx,
            send,
            sc,
            receive,
            rc,
            nothing,
        )
        @test isequal(receive, saved)
    end
    @test_throws ArgumentError R.mpi_context_exchange_responses!(ctx, send, [3], send, [3], nothing)
    @test_throws ArgumentError R.mpi_context_exchange_responses!(
        ctx,
        send,
        [1, 2],
        receive,
        [1, 2],
        nothing,
    )
end

@testset "Commit 2.1 unified drivers: completed_block_reuse positive/negative guards and parity" begin
    R = WannierNLQG.Runtime
    RR = WannierNLQG.WannierNLQGResponses.Runtime
    M = WannierNLQG.MatrixElements
    tb_file =
        joinpath(@__DIR__, "..", "examples", "fixtures", "synthetic_runtime", "synthetic_tb.dat")
    model = WannierNLQG.IO.read_wannier_tb(tb_file)
    read_dat(path) = [
        parse.(Float64, split(line)) for
        line in eachline(path) if !isempty(strip(line)) && !startswith(strip(line), "#")
    ]

    # 1. Negative guards: multi-offset / companion-k / finite-q / revisit / non-block-order MUST forbid completed_block_reuse
    for (task_tuple, extra_kw) in (
        (
            ("PDSC", "Geometric_Loop", "Integral"),
            (; photon_momentum = (0.01, 0.0, 0.0), photon_energies = [0.5]),
        ),
        (
            ("PDIC", "Conventional", "Integral"),
            (; photon_momentum = (0.01, 0.0, 0.0), photon_energies = [0.5]),
        ),
        (("SC", "Projector", "Integral"), (; photon_energies = [0.5])),
        (("SC", "Wilson_Loop", "Integral"), (; photon_energies = [0.5])),
    )
        cfg = R.EffectiveTaskConfig(;
            tasks = [task_tuple],
            k_mesh = (4, 4, 1),
            spatial_dimension = 3,
            fourier_backend = "mixed",
            NKdiv = (2, 2, 1),
            NKFFT = (2, 2, 1),
            tensor_indices = (1, 1, 1),
            extra_kw...,
        )
        specs = R.validate_config(cfg)
        plan = RR.bundle_matrix_element_plan(specs, cfg)
        ws = M.MatrixElementWorkspace(model, plan)
        fourier = RR.build_fourier_execution_plan(
            cfg,
            specs,
            model,
            ws,
            1,
            1,
            RR._driver_mixed_grid_builder(cfg, model, false),
        )
        @test !RR._driver_is_single_central_offset(cfg, fourier)
        @test !RR._mixed_completed_block_reuse_eligible(;
            cfg,
            fourier,
            whole_block_order = true,
            has_revisit = false,
        )
    end
    # Single-offset plan still refuses completed_block_reuse when whole_block_order=false or has_revisit=true
    cfg_shg_ok = R.EffectiveTaskConfig(;
        tasks = [("SHG", "Conventional", "Integral")],
        k_mesh = (4, 4, 1),
        spatial_dimension = 3,
        fourier_backend = "mixed",
        NKdiv = (2, 2, 1),
        NKFFT = (2, 2, 1),
        photon_energies = [0.6],
    )
    specs_shg_ok = R.validate_config(cfg_shg_ok)
    ws_shg_ok =
        M.MatrixElementWorkspace(model, RR.bundle_matrix_element_plan(specs_shg_ok, cfg_shg_ok))
    fourier_shg_ok = RR.build_fourier_execution_plan(
        cfg_shg_ok,
        specs_shg_ok,
        model,
        ws_shg_ok,
        1,
        1,
        RR._driver_mixed_grid_builder(cfg_shg_ok, model, false),
    )
    @test RR._driver_is_single_central_offset(cfg_shg_ok, fourier_shg_ok)
    @test RR._mixed_completed_block_reuse_eligible(;
        cfg = cfg_shg_ok,
        fourier = fourier_shg_ok,
        whole_block_order = true,
        has_revisit = false,
    )
    @test !RR._mixed_completed_block_reuse_eligible(;
        cfg = cfg_shg_ok,
        fourier = fourier_shg_ok,
        whole_block_order = false,
        has_revisit = false,
    )
    @test !RR._mixed_completed_block_reuse_eligible(;
        cfg = cfg_shg_ok,
        fourier = fourier_shg_ok,
        whole_block_order = true,
        has_revisit = true,
    )

    # 2. Positive parity & cache recycling across Spectral (LOR/LT), SHG, and ThirdOrder (THG/JC)
    mktempdir() do tmpdir
        rates = SeparateRelaxation(gamma_intra_ev = 0.04, gamma_inter_ev = 0.05)
        driver_cases = [
            (
                "lor_int",
                TaskSpec(
                    id = "lor",
                    quantity = "LOR",
                    method = "Conventional",
                    physics = LinearOpticalResponseParameters(
                        photon_energies = [0.5, 0.9],
                        fermi_energy = 0.0,
                        temperature = 300.0,
                        relaxation = rates,
                    ),
                ),
                BZMesh(k_mesh = (4, 4, 1), spatial_dimension = 3),
                (2, 2, 1),
                RR.prepare_spectral_response,
            ),
            (
                "lt_int",
                TaskSpec(
                    id = "lt",
                    quantity = "LT",
                    method = "Conventional",
                    physics = LinearTransportParameters(
                        fermi_energies = [-0.2, 0.2],
                        temperature = 300.0,
                        relaxation = rates,
                    ),
                ),
                BZMesh(k_mesh = (4, 4, 1), spatial_dimension = 3),
                (2, 2, 1),
                RR.prepare_spectral_response,
            ),
            (
                "shg_int",
                TaskSpec(
                    id = "shg",
                    quantity = "SHG",
                    method = "Conventional",
                    physics = SHGParameters(
                        photon_energies = [0.6],
                        fermi_energy = 0.0,
                        temperature = 300.0,
                    ),
                ),
                BZMesh(k_mesh = (4, 4, 1), spatial_dimension = 3),
                (2, 2, 1),
                RR.prepare_second_harmonic,
            ),
            (
                "thg_int",
                TaskSpec(
                    id = "thg",
                    quantity = "THG",
                    method = "Conventional",
                    physics = THGParameters(
                        photon_energies = [0.6],
                        fermi_energy = 0.0,
                        temperature = 300.0,
                        formulation = :regrouped,
                    ),
                    observable = TensorComponents(TensorComponent(1, 1, 1, 1)),
                ),
                BZMesh(k_mesh = (4, 4, 1), spatial_dimension = 3),
                (2, 2, 1),
                RR.prepare_third_order,
            ),
            (
                "shg_slice",
                TaskSpec(
                    id = "shgk",
                    quantity = "SHGK",
                    method = "Conventional",
                    physics = SHGParameters(
                        photon_energies = [0.6],
                        fermi_energy = 0.0,
                        temperature = 300.0,
                    ),
                    observable = KSliceSelection(
                        component = TensorComponent(1, 1, 1),
                        bands = BandSelection(),
                    ),
                ),
                KSlice(
                    k_mesh = (4, 4),
                    spatial_dimension = 3,
                    origin = (0.0, 0.0, 0.0),
                    vector_1 = (1.0, 0.0, 0.0),
                    vector_2 = (0.0, 1.0, 0.0),
                ),
                (2, 2),
                RR.prepare_second_harmonic,
            ),
        ]
        for (label, spec_in, sampling, nkfft, prep_fn) in driver_cases
            dir_canon = joinpath(tmpdir, label * "_canon")
            dir_block = joinpath(tmpdir, label * "_block")
            mkpath(dir_canon);
            mkpath(dir_block)
            tc_c = TaskConfig(
                model = ModelInput(model_file = tb_file),
                sampling = sampling,
                tasks = [spec_in],
                execution = ExecutionOptions(fourier_backend = "mixed", NKFFT = nkfft),
                output = OutputOptions(output_root = dir_canon, progress_enabled = false),
            )
            tc_b = TaskConfig(
                model = ModelInput(model_file = tb_file),
                sampling = sampling,
                tasks = [spec_in],
                execution = ExecutionOptions(fourier_backend = "mixed", NKFFT = nkfft),
                output = OutputOptions(output_root = dir_block, progress_enabled = false),
            )
            eff_c = only(R.compile_task_configs(tc_c));
            sp_c = R.validate_config(eff_c)
            ctx_c = RR.prepare_run_context(eff_c, sp_c)
            eff_b = only(R.compile_task_configs(tc_b));
            sp_b = R.validate_config(eff_b)
            ctx_b = RR.prepare_run_context(eff_b, sp_b)
            res_c = prep_fn(eff_c, ctx_c, sp_c; block_local_order = false)
            res_b = prep_fn(eff_b, ctx_b, sp_b; block_local_order = true)
            # Single-pass completed-block reuse recycles 1 block across all 4 nkdiv blocks without extra FFTs
            @test res_b.fourier_summary.fft_calls == res_c.fourier_summary.fft_calls
            @test res_b.fourier_summary.cache_entries == length(res_b.fourier_summary.groups)
            @test res_b.fourier_summary.evictions == 3 * length(res_b.fourier_summary.groups)
            @test res_b.fourier_summary.buffer_allocations == length(res_b.fourier_summary.groups)
            # Exact bit-for-bit parity between canonical and whole-block canonical-replay outputs
            dats_c = sort(filter(p -> endswith(p, ".dat"), res_c.outputs))
            dats_b = sort(filter(p -> endswith(p, ".dat"), res_b.outputs))
            @test basename.(dats_c) == basename.(dats_b)
            for (pc, pb) in zip(dats_c, dats_b)
                @test read_dat(pb) == read_dat(pc)
            end
        end
        # Invalid THG evaluation_policy rejected
        tc_bad = TaskConfig(
            model = ModelInput(model_file = tb_file),
            sampling = BZMesh(k_mesh = (2, 2, 1), spatial_dimension = 3),
            tasks = [
                TaskSpec(
                    id = "thg",
                    quantity = "THG",
                    physics = THGParameters(
                        photon_energies = [0.6],
                        fermi_energy = 0.0,
                        temperature = 300.0,
                    ),
                ),
            ],
            execution = ExecutionOptions(fourier_backend = "direct"),
            output = OutputOptions(
                output_root = joinpath(tmpdir, "bad_pol"),
                progress_enabled = false,
            ),
        )
        eff_bad = only(R.compile_task_configs(tc_bad));
        sp_bad = R.validate_config(eff_bad)
        ctx_bad = RR.prepare_run_context(eff_bad, sp_bad)
        @test_throws ArgumentError RR.prepare_third_order(
            eff_bad,
            ctx_bad,
            sp_bad;
            evaluation_policy = :bogus,
        )
    end
end

struct _ZeroBasedRouteWeights <: AbstractVector{Int}
    data::Vector{Int}
end
Base.size(v::_ZeroBasedRouteWeights) = size(v.data)
Base.axes(v::_ZeroBasedRouteWeights) = (0:(length(v.data) - 1),)
Base.getindex(v::_ZeroBasedRouteWeights, i::Int) = v.data[i + 1]

@testset "Commit 2.2 weighted_block_owners routing parity and load balance" begin
    R = WannierNLQG.Runtime
    RR = WannierNLQG.WannierNLQGResponses.Runtime
    M = WannierNLQG.MatrixElements
    divs = (4, 2, 1)
    fft = (2, 2, 1)
    mesh = divs .* fft
    points = prod(mesh)
    width = 3
    grid = M.MixedFourierGrid(
        mesh,
        divs,
        fft,
        :explicit,
        zeros(Int, 3, 1),
        zeros(3),
        Matrix{Float64}(I, 3, 3),
    )
    nblocks = prod(divs)
    # 1. Default block_weights=nothing reproduces exact round-robin
    for ranks in (1, 2, 4, 7), r in 0:(ranks - 1)
        @test M.mixed_fourier_local_k_indices(grid, r, ranks) ==
              M.mixed_fourier_local_k_indices(grid, r, ranks; block_weights = nothing)
        @test RR.mixed_block_access(grid, r, ranks).indices ==
              RR.mixed_block_access(grid, r, ranks; block_weights = fill(1, nblocks)).indices
        @test RR.response_access_units(points, r, ranks; grid, policy = :whole_blocks) ==
              RR.response_access_units(
            points,
            r,
            ranks;
            grid,
            policy = :whole_blocks,
            block_weights = nothing,
        )
    end
    # 2. Sparse IBZ-like representative counts strictly reduce max rank load and keep exact canonical lane replay
    sparse_reps = Int[]
    # Pick points exclusively from even-indexed blocks (blocks 1, 3, 5, 7 -> all owned by rank 0 in RR with 2 ranks!)
    for idx in 1:points
        z = idx - 1
        i1 = rem(z, mesh[1]);
        t = div(z, mesh[1]);
        i2 = rem(t, mesh[2]);
        i3 = div(t, mesh[2])
        l1 = mod(i1, divs[1]);
        l2 = mod(i2, divs[2]);
        l3 = mod(i3, divs[3])
        b = 1 + l1 + divs[1] * (l2 + divs[2] * l3)
        isodd(b) && push!(sparse_reps, idx)
    end
    weights = RR._mixed_grid_block_weights(grid, sparse_reps)
    @test sum(weights) == length(sparse_reps)
    @test weights == [4, 0, 4, 0, 4, 0, 4, 0]
    owners_2 = RR.weighted_block_owners(weights, 2)
    load_w = [sum(weights[b] for b in 1:nblocks if owners_2[b] == r; init = 0) for r in 0:1]
    load_rr = [sum(weights[b] for b in 1:nblocks if mod(b - 1, 2) == r; init = 0) for r in 0:1]
    @test maximum(load_w) == 8 && maximum(load_rr) == 16
    # Verify exact partition & canonical-lane replay equivalence across ranks=(1,2,4,7) with skewed + zero weights
    skewed = [12, 0, 10, 0, 6, 1, 0, 3]
    for ranks in (1, 2, 4, 7)
        routes_rr = [
            RR.response_block_route_plan(Float64, grid, points, width, r, ranks, 10^8) for
            r in 0:(ranks - 1)
        ]
        routes_wt = [
            RR.response_block_route_plan(
                Float64,
                grid,
                points,
                width,
                r,
                ranks,
                10^8;
                block_weights = skewed,
            ) for r in 0:(ranks - 1)
        ]
        @test all(!isnothing, routes_wt)
        @test sort!(reduce(vcat, [x.local_indices for x in routes_wt]; init = Int[])) == collect(1:points)
        # Replay exact synthetic point values into canonical lanes and assert bit-for-bit equality
        lanes = RR._deterministic_integral_lane_count(points)
        val_of(i) = Float64[sin(0.31 * i + 0.17 * k) for k in 1:width]
        function simulate_lanes(routes)
            all_buffers = [zeros(Float64, width) for _ in 1:lanes]
            for r in 0:(ranks - 1)
                rt = routes[r + 1]
                for idx in rt.local_indices
                    RR.response_route_record!(rt, idx, val_of(idx))
                end
            end
            for dst in 0:(ranks - 1)
                rt_dst = routes[dst + 1]
                recv_offset = 0
                for src in 0:(ranks - 1)
                    rt_src = routes[src + 1]
                    send_offset = sum(rt_src.sendcounts[1:dst]; init = 0)
                    cnt = rt_src.sendcounts[dst + 1]
                    @test cnt == rt_dst.recvcounts[src + 1]
                    for j in 1:cnt
                        rt_dst.recvvalues[recv_offset + j] = rt_src.sendvalues[send_offset + j]
                    end
                    recv_offset += cnt
                end
                for lane in rt_dst.local_lanes
                    target = all_buffers[lane]
                    for idx in RR._deterministic_integral_lane_range(points, lanes, lane)
                        slot = rt_dst.recvslots[idx]
                        for k in 1:width
                            target[k] += rt_dst.recvvalues[(slot - 1) * width + k]
                        end
                    end
                end
            end
            return all_buffers
        end
        @test simulate_lanes(routes_wt) == simulate_lanes(routes_rr)
    end
    # 3. Boundary rejections: wrong length, negative, overflow, non-1-based weights
    @test_throws DimensionMismatch M.mixed_fourier_local_k_indices(
        grid,
        0,
        2;
        block_weights = [1, 2],
    )
    @test_throws DimensionMismatch RR.mixed_block_access(grid, 0, 2; block_weights = [1, 2])
    @test_throws DimensionMismatch RR.response_block_route_plan(
        Float64,
        grid,
        points,
        width,
        0,
        2,
        10^8;
        block_weights = [1, 2],
    )
    @test_throws ArgumentError RR.response_block_route_plan(
        Float64,
        grid,
        points,
        width,
        0,
        2,
        10^8;
        block_weights = _ZeroBasedRouteWeights(ones(Int, nblocks)),
    )
    @test_throws ArgumentError RR.mixed_block_access(
        grid,
        0,
        2;
        block_weights = [-1, 1, 1, 1, 1, 1, 1, 1],
    )
    @test_throws OverflowError RR.mixed_block_access(
        grid,
        0,
        2;
        block_weights = [typemax(Int), 1, 0, 0, 0, 0, 0, 0],
    )
    @test_throws BoundsError RR._mixed_grid_block_weights(grid, [points + 1])
end

@testset "Phase 2.5f-2 / 2.5g-2 IBZ route pre-allocation block-table live-peak accounting and tight-budget fallback parity" begin
    M = WannierNLQG.MatrixElements
    RR = WannierNLQG.WannierNLQGResponses.Runtime
    # Sparse multi-block grid: 64x64x64 = 262,144 blocks
    # (2*8*nblocks = 4 MiB persistent + 3*8*nblocks = 6 MiB weighted_block_owners build peak = 10 MiB live peak)
    # with only 4 sparse IBZ representatives.
    grid_sparse = M.MixedFourierGrid(
        (128, 128, 128),
        (64, 64, 64),
        (2, 2, 2),
        :explicit,
        zeros(Int, 3, 1),
        zeros(3),
        Matrix{Float64}(I, 3, 3),
    )
    nblocks = prod(grid_sparse.nkdiv)
    @test nblocks == 262_144
    reps_sparse = Int[1, 131, 4097, 65537]
    # Tight budget (1,000,000 B) and gap budget (7,000,000 B, below 4-vector lower bound 8,388,608 B
    # and 5-vector live peak 10,485,760 B) MUST both return nothing BEFORE allocating block weights/owners!
    # Warm up first to exclude compilation allocations.
    for budget_tight in (1_000_000, 7_000_000)
        @test RR._ibz_block_route_plan(
            ComplexF64,
            grid_sparse,
            reps_sparse,
            9,
            0,
            2,
            budget_tight,
        ) === nothing
        alloc_rejected = @allocated RR._ibz_block_route_plan(
            ComplexF64,
            grid_sparse,
            reps_sparse,
            9,
            0,
            2,
            budget_tight,
        )
        @test alloc_rejected < 8_192
    end
    # Generous budget (32,000,000 B) MUST succeed and account for >= 5 * sizeof(Int) * nblocks in reserved_bytes!
    route_ok = RR._ibz_block_route_plan(ComplexF64, grid_sparse, reps_sparse, 9, 0, 2, 32_000_000)
    @test route_ok !== nothing
    @test route_ok.reserved_bytes >= 5 * sizeof(Int) * nblocks
    @test length(route_ok.block_weights) == nblocks
    @test sum(route_ok.block_weights) == length(reps_sparse)

    # Real integration tight-budget fallback parity: run a genuine IBZ Mixed LOR task on a 2-band
    # inversion-symmetric model once with a generous budget (policy = ibz_weighted_whole_blocks_canonical_replay)
    # and once with a tight budget forcing _ibz_block_route_plan === nothing (policy = ibz_canonical_lanes),
    # verifying exact bitwise numerical parity (max_abs == 0.0) across all .dat outputs!
    lat_fb = Matrix{Float64}(I, 3, 3) .* 3.0
    rv_fb = Int[0 1 -1 0 0 0 0; 0 0 0 1 -1 0 0; 0 0 0 0 0 1 -1]
    h_fb = zeros(ComplexF64, 2, 2, 7)
    h_fb[:, :, 1] = ComplexF64[-1.25 0.15; 0.15 1.35]
    for (j, t) in ((2, 0.22), (3, 0.22), (4, 0.18), (5, 0.18), (6, 0.14), (7, 0.14))
        h_fb[:, :, j] = ComplexF64[t 0.06; 0.06 -t]
    end
    mod_fb = RealSpaceTBInput(
        lattice = lat_fb,
        r_vectors = rv_fb,
        hamiltonian_r = h_fb,
        orbital_positions = zeros(3, 2),
        position_model = :point_orbitals,
    )
    I3_fb = Matrix{Int}(I, 3, 3)
    U2_fb = Matrix{ComplexF64}(I, 2, 2)
    ops_fb = [
        PointOrbitalSymmetryOperation(
            rotation_fractional = I3_fb,
            antiunitary = false,
            representation = U2_fb,
        ),
        PointOrbitalSymmetryOperation(
            rotation_fractional = -I3_fb,
            antiunitary = false,
            representation = U2_fb,
        ),
    ]
    tmp_fb = mktempdir()
    art_fb = write_native_response_symmetry(joinpath(tmp_fb, "inv_fb.json"), mod_fb, ops_fb)
    spec_fb = TaskSpec(
        id = "fb_lor",
        quantity = "LOR",
        method = "Conventional",
        physics = LinearOpticalResponseParameters(
            photon_energies = collect(range(0.6, 3.6, length = 20)),
            fermi_energy = 0.0,
            temperature = 300.0,
            relaxation = SeparateRelaxation(gamma_intra_ev = 0.1, gamma_inter_ev = 0.1),
        ),
        observable = FullTensor(),
    )
    function _run_fb_budget(budget_bytes::Int, tag::String)
        out_dir = joinpath(tmp_fb, tag)
        res = withenv(
            M._MIXED_MEMORY_ENV => string(budget_bytes),
            "WANNIERNLQG_FOURIER_TIMING" => "1",
        ) do
            WannierNLQG.run(
                TaskConfig(
                    model = mod_fb,
                    sampling = BZMesh(k_mesh = (8, 8, 8), spatial_dimension = 3),
                    tasks = [spec_fb],
                    execution = ExecutionOptions(
                        fourier_backend = "mixed",
                        NKdiv = (4, 4, 4),
                        NKFFT = (2, 2, 2),
                        response_symmetry_file = art_fb,
                        response_symmetry_policy = "strict",
                        response_symmetry_report_enabled = true,
                        response_symmetry_kmesh_mode = "reduced",
                    ),
                    output = OutputOptions(
                        output_root = out_dir,
                        response_output_digits = 16,
                        progress_enabled = false,
                    ),
                ),
            )
        end
        tr = isempty(res.task_results) ? res : only(res.task_results)
        perf_txt = read(joinpath(tr.run_dir, "performance_rank_0.toml"), String)
        dats = sort(
            filter(
                p -> endswith(p, ".dat") && !occursin("residual", p),
                readdir(tr.run_dir; join = true),
            ),
        )
        return (run_dir = tr.run_dir, perf_txt = perf_txt, dats = dats)
    end
    # 64 MB allows whole-block IBZ route (~3 MB); 1,200,000 B (1.2 MB) keeps Mixed FFT provider (<100 KB)
    # and spectral buffers feasible while rejecting _ibz_block_route_plan -> clean fallback to ibz_canonical_lanes!
    r_routed = _run_fb_budget(64_000_000, "routed")
    r_fallback = _run_fb_budget(1_200_000, "fallback")
    @test occursin("policy = \"ibz_weighted_whole_blocks_canonical_replay\"", r_routed.perf_txt)
    @test occursin("whole_block_owner_route = true", r_routed.perf_txt)
    @test occursin("policy = \"ibz_canonical_lanes\"", r_fallback.perf_txt)
    @test occursin("whole_block_owner_route = false", r_fallback.perf_txt)
    @test !isempty(r_routed.dats) && basename.(r_routed.dats) == basename.(r_fallback.dats)
    max_fb_diff = 0.0
    for (pa, pb) in zip(r_routed.dats, r_fallback.dats)
        rows_a = [
            parse.(Float64, split(strip(l))) for
            l in eachline(pa) if !isempty(strip(l)) && !startswith(strip(l), "#")
        ]
        rows_b = [
            parse.(Float64, split(strip(l))) for
            l in eachline(pb) if !isempty(strip(l)) && !startswith(strip(l), "#")
        ]
        @test length(rows_a) == length(rows_b) && !isempty(rows_a)
        for (ra, rb) in zip(rows_a, rows_b)
            @test length(ra) == length(rb)
            max_fb_diff = max(max_fb_diff, maximum(abs, ra .- rb))
        end
    end
    @test max_fb_diff == 0.0
    rm(tmp_fb; recursive = true, force = true)
end
