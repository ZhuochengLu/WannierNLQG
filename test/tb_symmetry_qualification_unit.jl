isdefined(@__MODULE__, :tbq_fixture) ||
    include(joinpath(@__DIR__, "TBSymmetryQualificationTestSupport.jl"))

@testset "Explicit TB symmetry checks preserve scientific oracles without model labels" begin
    parent=first(TBQ_W._load_wannierization_extension!())
    mktempdir() do directory
        fixtures=[
            tbq_fixture(directory),
            tbq_fixture(directory; target_subspace = true),
            tbq_fixture(directory; symmetrized = true),
            tbq_fixture(directory; antiunitary = true),
        ]
        for fixture in fixtures
            before=TBQ_IO.scientific_file_state(fixture.bundle)
            check=TBQ_W.qualify_exported_wannierization_tb(
                fixture.bundle,
                fixture.representation,
                fixture.plan;
                hamiltonian_covariance_threshold = 1.0e-10,
            )
            @test check.overall=="PASS" # Same two-operation physical toy, original thresholds.
            @test check.schema_version==TBQ_W.TB_SYMMETRY_QUALIFICATION_SCHEMA_VERSION
            @test all(m->m.status=="PASS", check.metrics)
            @test !check.global_production_eligible && !check.scoped_production_eligible
            @test TBQ_IO.scientific_file_state(fixture.bundle)==before
            HDF5.h5open(fixture.bundle, "r") do h
                @test !haskey(h, "tb_symmetry_qualification")
            end
            @test_throws ArgumentError TBQ_W.qualify_exported_wannierization_tb(
                fixture.bundle,
                fixture.representation,
                fixture.plan;
                hamiltonian_covariance_threshold = 1.0e-10,
                persist_hdf5 = true,
            )
            @test_throws ArgumentError TBQ_W.qualify_exported_wannierization_tb(
                fixture.bundle,
                fixture.representation,
                fixture.plan;
                hamiltonian_covariance_threshold = 1.0e-10,
                json_file = joinpath(directory, "validation.json"),
            )
        end
        exact=first(fixtures)
        for (kwargs, metric) in (
            ((break_hopping = true,), "hamiltonian_covariance_relative_max"),
            ((break_position = true,), "centerless_position_covariance_relative_max"),
        )
            broken=tbq_fixture(directory; kwargs...)
            check=TBQ_W.qualify_exported_wannierization_tb(
                broken.bundle,
                broken.representation,
                broken.plan;
                hamiltonian_covariance_threshold = 1.0e-10,
            )
            @test check.overall=="FAIL"
            measurements=Dict(m.name=>m for m in check.metrics)
            @test measurements[metric].status=="FAIL"
            @test measurements[metric].value>measurements[metric].threshold
        end
        missing_rep=TBQ_W.qualify_exported_wannierization_tb(
            exact.bundle,
            nothing,
            exact.plan;
            hamiltonian_covariance_threshold = 1.0e-10,
        )
        @test missing_rep.overall=="INCOMPLETE"
        @test only(
            filter(m->m.name=="kstar_spectral_residual_ev", missing_rep.metrics),
        ).status=="NOT_APPLICABLE"
        missing_plan=TBQ_W.qualify_exported_wannierization_tb(
            exact.bundle,
            exact.representation,
            nothing;
            hamiltonian_covariance_threshold = 1.0e-10,
        )
        @test missing_plan.overall=="INCOMPLETE"
        @test any(m->m.reason=="WANNIER_SYMMETRY_PLAN_NOT_AVAILABLE", missing_plan.metrics)
        no_model=TBQ_W.qualify_exported_wannierization_tb(
            joinpath(directory, "absent.h5"),
            nothing,
            nothing;
            hamiltonian_covariance_threshold = 1.0e-10,
        )
        @test no_model.overall=="NOT_RUN"
        @test all(m->m.status=="NOT_RUN", no_model.metrics)
        target=fixtures[2]
        @test_throws ArgumentError TBQ_W.qualify_exported_wannierization_tb(
            target.bundle,
            exact.representation,
            target.plan;
            hamiltonian_covariance_threshold = 1.0e-10,
        )
        for threshold in (NaN, Inf, -1.0)
            @test_throws ArgumentError TBQ_W.qualify_exported_wannierization_tb(
                exact.bundle,
                exact.representation,
                exact.plan;
                hamiltonian_covariance_threshold = threshold,
            )
        end
        # A symmetry-property result cannot turn a nonconverged solver into convergence.
        check=TBQ_W.qualify_exported_wannierization_tb(
            exact.bundle,
            exact.representation,
            exact.plan;
            hamiltonian_covariance_threshold = 1.0e-10,
        )
        result=tbq_result(TBQ_W.MAX_ITERATIONS, check, exact.bundle)
        cfg=TBQ_W.WannierizationConfig(
            input = TBQ_W.WannierizationInputConfig(eig_file = "test.eig", mmn_file = "test.mmn"),
            output = TBQ_W.WannierizationOutputConfig(final_tb_symmetry_report_enabled = true),
        )
        report=Base.invokelatest(
            parent.OperatorExport._wannier_model_report,
            result,
            cfg;
            wall_time = 0.0,
            allocated_bytes = 0,
            gc_time = 0.0,
            peak_rss_bytes = 0,
        )
        @test report["final"]["converged"]===false
        @test report["final"]["solver_status"]=="MAX_ITERATIONS"
        @test any(w->w["code"]=="MAX_ITERATIONS_REACHED", report["validation"]["warnings"])
        for version in ("1.4", "1.6", "1.7")
            @test_throws ArgumentError TBQ_W.TBSymmetryQualification(
                "NOT_RUN",
                "old schema",
                TBQ_W.TBSymmetryMetric[];
                schema_version = version,
            )
        end
    end
end

@testset "Human model summaries preserve full structured validation" begin
    exporter=first(TBQ_W._load_wannierization_extension!()).OperatorExport
    warning=Dict(
        "code"=>"PROJECTION_CENTER_RESIDUAL",
        "message"=>"Recorded center residual exceeds its limit.",
        "context"=>Dict("value"=>"5.936487923463574e-8"),
    )
    report=Dict(
        "validation"=>Dict(
            "checks"=>[
                Dict("name"=>"ISOMETRY", "value"=>1.0e-14, "threshold"=>1.0e-8, "result"=>"PASS"),
                Dict(
                    "name"=>"PROJECTION_CENTER_RESIDUAL",
                    "value"=>5.936487923463574e-8,
                    "threshold"=>1.0e-8,
                    "result"=>"FAIL",
                ),
                Dict(
                    "name"=>"NATIVE_PAW_QUALITY_CHECK",
                    "value"=>"NOT_AVAILABLE",
                    "threshold"=>1.0e-5,
                    "result"=>"NOT_AVAILABLE",
                ),
            ],
            "warnings"=>[warning, deepcopy(warning)],
            "errors"=>[
                Dict(
                    "code"=>"READ_ERROR",
                    "message"=>"Read failed.",
                    "context"=>Dict("detail"=>"first cause\nfull trace"),
                ),
                Dict(
                    "code"=>"READ_ERROR",
                    "message"=>"Read failed.",
                    "context"=>Dict("detail"=>"second cause"),
                ),
            ],
        ),
    )
    before=JSON3.write(report)
    stream=IOBuffer()
    Base.invokelatest(
        exporter._write_model_validation_summary,
        stream,
        report,
        "/tmp/actual-model.json",
    )
    text=String(take!(stream))
    @test JSON3.write(report)==before
    @test occursin("1 PASS; 1 FAIL; 1 NOT_AVAILABLE", text)
    @test occursin("FAIL (1): Projection Center Residual", text)
    @test occursin("NOT_AVAILABLE (1): Native PAW Quality Check", text)
    @test length(findall(warning["message"], text))==1
    @test occursin("WARNING (2)", text)
    @test occursin("first cause", text) && occursin("second cause", text)
    @test occursin("actual-model.json -> validation", text)
    @test all(textwidth(line)<=104 for line in split(text, '\n'))
    empty_report=Dict("validation"=>Dict("checks"=>[], "warnings"=>[], "errors"=>[]))
    stream=IOBuffer()
    Base.invokelatest(exporter._write_model_validation_summary, stream, empty_report, nothing)
    @test occursin("No checks recorded", String(take!(stream)))
    long_key=repeat("long_field_", 15)
    stream=IOBuffer()
    Base.invokelatest(exporter._write_model_report_field, stream, long_key, 42)
    text=String(take!(stream))
    @test all(textwidth(line)<=104 for line in split(text, '\n'))
    @test occursin(long_key*":", replace(text, r"\s+"=>""))
    @test occursin("42", text)
    stream=IOBuffer()
    unicode_text=repeat(String(Char.([0x53c2, 0x6570, 0x6587, 0x4ef6, 0x8def, 0x5f84])), 30)
    Base.invokelatest(exporter._model_write_text, stream, unicode_text)
    text=String(take!(stream))
    @test all(textwidth(line)<=104 for line in split(text, '\n'))
    @test replace(text, r"\s+"=>"")==unicode_text
    @test Base.invokelatest(
        exporter._model_tb_display_reason,
        "FAILED_METRICS:a,b",
    )=="2 symmetry checks exceed their limits; marked FAIL below."
    @test Base.invokelatest(exporter._model_tb_display_reason, "NOT_REQUESTED")=="NOT_REQUESTED"
end

@testset "Compact symmetry rows keep status and numeric columns aligned" begin
    exporter=first(TBQ_W._load_wannierization_extension!()).OperatorExport
    unknown=repeat("unknown_metric_", 8)
    metrics=[
        TBQ_W.TBSymmetryMetric(
            "hamiltonian_covariance_relative_max",
            7.01714999978643e-7,
            1e-8,
            "FAIL",
            "APPLICABLE",
            "EXCEEDS_PREDECLARED_THRESHOLD",
            "relative covariance",
        ),
        TBQ_W.TBSymmetryMetric(
            "centerless_position_projection_idempotence_max_angstrom",
            2.220446049250313e-16,
            1e-9,
            "PASS",
            "APPLICABLE",
            "WITHIN_PREDECLARED_THRESHOLD",
            "projection idempotence",
        ),
        TBQ_W.TBSymmetryMetric(
            "kstar_spectral_residual_ev",
            nothing,
            1e-8,
            "NOT_RUN",
            "NOT_APPLICABLE",
            "NO_DATA",
            "spectral residual",
        ),
        TBQ_W.TBSymmetryMetric(
            unknown,
            2.0,
            1.0,
            "FAIL",
            "APPLICABLE",
            "EXCEEDS_PREDECLARED_THRESHOLD",
            "future metric",
        ),
    ]
    before=JSON3.write(metrics)
    stream=IOBuffer()
    Base.invokelatest(exporter._write_tb_report, stream, (metrics = metrics,); compact = true)
    text=String(take!(stream));
    lines=split(text, '\n')
    @test JSON3.write(metrics)==before
    @test occursin("Projection idempotence", text)
    @test !occursin("centerless_position_projection_idempotence_max_angstrom", text)
    @test occursin("N/A", text) && occursin("NOT_RUN", text)
    @test all(textwidth(line)<=104 for line in lines)
    for (category, status) in
        (("Hamiltonian", "FAIL"), ("Position", "PASS"), ("Spectral", "NOT_RUN"))
        line=only(filter(line->startswith(line, category), lines))
        @test strip(String(collect(line)[70:end]))==status
    end
    continued=filter(
        line->startswith(line, "Other") ||
              (length(line)>=13 && all(isspace, line[1:13]) && !isempty(strip(line))),
        lines,
    )
    @test join(strip(String(collect(line)[14:37])) for line in continued)==unknown
    stream=IOBuffer()
    Base.invokelatest(exporter._write_tb_report, stream, (metrics = metrics[1:2], overall = "FAIL"))
    legacy=String(take!(stream))
    @test occursin("Result: FAIL", legacy) && occursin("Definitions:", legacy)
end

@testset "Commit 3 fast real-space projector parity, blocked k-star, and adapter/link reuse" begin
    sf = WannierNLQG.SymmetryFoundation
    core = WannierNLQG.Core
    ext = first(TBQ_W._load_wannierization_extension!())
    exporter = ext.OperatorExport
    rep_prep = ext.RepresentationPreparation

    # 1. Rank-0 and rank-1 fast projector & covariance match reference closure bit-for-bit,
    #    including inversion (det < 0), antiunitary time reversal, nonzero wannier_shifts, generated R, and cutoff.
    id_op = sf.SymmetryOperation(Matrix{Int}(I, 3, 3), zeros(3), Matrix{Float64}(I, 3, 3), false)
    inv_op = sf.SymmetryOperation(-Matrix{Int}(I, 3, 3), zeros(3), -Matrix{Float64}(I, 3, 3), false)
    tr_op = sf.SymmetryOperation(Matrix{Int}(I, 3, 3), zeros(3), Matrix{Float64}(I, 3, 3), true)
    inv_tr_op =
        sf.SymmetryOperation(-Matrix{Int}(I, 3, 3), zeros(3), -Matrix{Float64}(I, 3, 3), true)
    ops = [id_op, inv_op, tr_op, inv_tr_op]
    rep_mats = zeros(ComplexF64, 2, 2, 4)
    rep_mats[:, :, 1] .= Matrix{ComplexF64}(I, 2, 2)
    rep_mats[:, :, 2] .= ComplexF64[0 1; 1 0]
    rep_mats[:, :, 3] .= ComplexF64[0 1; -1 0]
    rep_mats[:, :, 4] .= ComplexF64[-1 0; 0 1]
    wshifts = zeros(Int, 3, 2, 4)
    wshifts[:, 1, 2] .= [1, 0, 0]
    wshifts[:, 2, 2] .= [-1, 0, 0]
    wshifts[:, 1, 4] .= [1, 0, 0]
    wshifts[:, 2, 4] .= [-1, 0, 0]
    plan = sf.WannierSymmetryPlan(ops, rep_mats, wshifts)
    ctx = sf.RealSpaceProjectionContext(plan)

    rvecs = hcat([0, 0, 0], [1, 0, 0], [0, 1, 0])
    h_data = zeros(ComplexF64, 2, 2, 3)
    h_data[:, :, 1] .= ComplexF64[1.2 0.3+0.1im; 0.3-0.1im -0.7]
    h_data[:, :, 2] .= ComplexF64[0.15-0.05im 0.22+0.08im; -0.09+0.04im 0.31-0.02im]
    h_data[:, :, 3] .= ComplexF64[0.04+0.01im -0.03im; 0.02im -0.05+0.01im]
    h_spec = core.RealSpaceOperatorSymmetrySpec(core.REAL_SPACE_HAMILTONIAN, 0, 1, 1)
    h_op = core.RealSpaceOperator(h_spec, rvecs, h_data)

    r_data = zeros(ComplexF64, 2, 2, 3, 3)
    for idx in 1:3, axis in 1:3, b in 1:2, a in 1:2
        r_data[a, b, axis, idx] =
            ComplexF64(0.1 * a - 0.07 * b + 0.03 * axis * idx, 0.02 * (a - b) * idx)
    end
    r_spec = core.RealSpaceOperatorSymmetrySpec(core.REAL_SPACE_POSITION, 1, -1, 1)
    r_op = core.RealSpaceOperator(r_spec, rvecs, r_data)

    # Brute-force reference implementation matching original RealSpaceSymmetryProjectors.jl lines 280-383.
    function reference_symmetrize(op, c; cutoff = nothing)
        pair_supp, ordered_r = sf._real_space_closure(op, c)
        in_idx = Dict(sf.r_vector_key(op.r_vectors, i) => i for i in axes(op.r_vectors, 2))
        out_idx = Dict(v => i for (i, v) in enumerate(ordered_r))
        out = sf._symmetrized_operator_storage(op, length(ordered_r))
        nw = size(op.data, 1)
        nops = length(c.plan.operation_indices)
        for l in 1:nw, r in 1:nw, rv in pair_supp[(l, r)]
            avg = sf._zero_operator_element(op.spec)
            for oi in c.plan.operation_indices
                mr = sf._map_real_space_vector(rv, c.plan, oi, l, r)
                mi = get(in_idx, mr, 0)
                mi == 0 && continue
                avg += sf._transform_operator_element_to_source_frame(
                    op,
                    c.plan,
                    oi,
                    l,
                    r,
                    mi,
                    c.representation_support[(oi, l)],
                    c.representation_support[(oi, r)],
                )
            end
            avg /= nops
            cutoff !== nothing && sf._maximum_abs_operator_element(avg) <= cutoff && continue
            sf._set_operator_element!(out, avg, op.spec, l, r, out_idx[rv])
        end
        orig = Set(keys(in_idx))
        ret = sf._retained_r_indices(out, ordered_r, orig)
        rv_ret = ordered_r[ret]
        return (
            r_vectors = reduce(hcat, collect.(rv_ret)),
            data = Array(selectdim(out, ndims(out), ret)),
        )
    end
    function reference_cov(op, c)
        in_idx = Dict(sf.r_vector_key(op.r_vectors, i) => i for i in axes(op.r_vectors, 2))
        nw = size(op.data, 1)
        mx = 0.0
        for oi in c.plan.operation_indices, l in 1:nw, r in 1:nw, ri in axes(op.r_vectors, 2)
            rv = sf.r_vector_key(op.r_vectors, ri)
            mr = sf._map_real_space_vector(rv, c.plan, oi, l, r)
            mi = get(in_idx, mr, 0)
            expv =
                mi == 0 ? sf._zero_operator_element(op.spec) :
                sf._transform_operator_element_to_source_frame(
                    op,
                    c.plan,
                    oi,
                    l,
                    r,
                    mi,
                    c.representation_support[(oi, l)],
                    c.representation_support[(oi, r)],
                )
            src = sf._operator_element(op, l, r, ri)
            mx = max(mx, sf._maximum_abs_operator_element(src .- expv))
        end
        return mx
    end

    for op in (h_op, r_op)
        @test sf.maximum_real_space_covariance_error(op, ctx) == reference_cov(op, ctx)
        for cutoff in (nothing, 0.05)
            fast_res = sf.symmetrize_real_space_operator(op, ctx; cutoff)
            ref_res = reference_symmetrize(op, ctx; cutoff)
            @test fast_res.operator.r_vectors == ref_res.r_vectors
            @test maximum(abs, fast_res.operator.data - ref_res.data; init = 0.0) == 0.0
        end
    end

    # 2. Blocked k-star residual matches scalar loop to machine precision.
    mktempdir() do dir
        fx = tbq_fixture(dir; antiunitary = true)
        loaded = TBQ_IO.read_real_space_operator_bundle(fx.bundle)
        ham = exporter._normalized_tb_operator(
            loaded.operators[core.REAL_SPACE_HAMILTONIAN],
            loaded.degeneracies,
        )
        blocked_val =
            exporter._qualification_kstar_residual(ham, loaded.degeneracies, fx.representation)
        nk = size(fx.representation.kpoints_fractional, 1)
        nw = size(ham.data, 1)
        naive_spec = zeros(Float64, nw, nk)
        for k in 1:nk
            M = zeros(ComplexF64, nw, nw)
            for ri in axes(ham.r_vectors, 2)
                ph = cis(
                    2.0pi * dot(fx.representation.kpoints_fractional[k, :], ham.r_vectors[:, ri]),
                )
                M .+= ph .* ham.data[:, :, ri]
            end
            naive_spec[:, k] .= eigvals(Hermitian(0.5 .* (M + M')))
        end
        naive_res = maximum(
            maximum(
                abs,
                naive_spec[:, k] - naive_spec[:, fx.representation.kpoint_map[op, k]];
                init = 0.0,
            ) for op in axes(fx.representation.kpoint_map, 1), k in 1:nk
        )
        @test abs(blocked_val - naive_res) <= 1.0e-14
    end

    # 3. Adapter keeps public result.v_matrix isolated while sharing internal read-only copies,
    #    and precomputed gauge links match recomputed TB build bit-for-bit.
    if !isdefined(@__MODULE__, :synthetic_wannierization_fixture)
        include(joinpath(@__DIR__, "WannierizationFixtureSupport.jl"))
    end
    wf_fx = synthetic_wannierization_fixture()
    solved = TBQ_W._solve_wannierization_config(
        wf_fx.config,
        wf_fx.representation,
        wf_fx.eig,
        wf_fx.mmn,
        wf_fx.plan,
    )
    @test solved.v_matrix !== solved.restart_state.frames
    @test solved.v_matrix !== solved.wannier_chk.v_matrix
    @test solved.restart_state.frames === solved.wannier_chk.v_matrix
    @test solved.restart_state.frames === solved.restart_state.fixed_subspace_frames
    links = Array{ComplexF64, 4}(
        undef,
        size(solved.v_matrix, 2),
        size(solved.v_matrix, 2),
        wf_fx.mmn.num_neighbors,
        size(solved.v_matrix, 3),
    )
    rep_prep.wannier_gauge_link_diagnostics(
        solved.v_matrix,
        wf_fx.mmn,
        solved.restart_state.stencil.weights;
        store_links = links,
    )
    tb_direct = TBQ_W.build_wannier_tight_binding_model(solved, wf_fx.eig, wf_fx.mmn)
    tb_reused = TBQ_W.build_wannier_tight_binding_model(
        solved,
        wf_fx.eig,
        wf_fx.mmn;
        precomputed_links = links,
    )
    @test tb_reused.r_vectors == tb_direct.r_vectors
    @test maximum(abs, tb_reused.hamiltonian_r - tb_direct.hamiltonian_r) == 0.0
    @test maximum(abs, tb_reused.position_r - tb_direct.position_r) == 0.0
end

@testset "Tier-1/Tier-2 pure-input TB symmetry qualification, 5 negative safeguards, and schema 2.0 compatibility" begin
    sf = WannierNLQG.SymmetryFoundation
    ext = first(TBQ_W._load_wannierization_extension!())
    exporter = ext.OperatorExport
    support = ext.WannierizationInternalSupport

    # Construct a 2-band 1D inversion-symmetric toy on 4 k-points (k = 0, 1/4, 1/2, 3/4)
    # where inversion maps k=1/4 <-> k=3/4. DFT star noise and PAW sewing commutator are
    # controlled directly in BandRepresentation without using any solver frame V(k).
    function make_tier2_fixture(
        dir;
        dft_star_noise_ev::Float64 = 0.0,
        paw_comm_ev::Float64 = 0.0,
        tb_extra_kstar_ev::Float64 = 0.0,
        break_hermiticity::Bool = false,
        break_position::Bool = false,
        empty_sewing::Bool = false,
        nan_sewing::Bool = false,
        tag::String = "case",
    )
        lattice = 2.0 .* Matrix{Float64}(I, 3, 3)
        kpts = [0.0 0.0 0.0; 0.25 0.0 0.0; 0.5 0.0 0.0; 0.75 0.0 0.0]
        nk = 4
        nb = 2
        id_op =
            sf.SymmetryOperation(Matrix{Int}(I, 3, 3), zeros(3), Matrix{Float64}(I, 3, 3), false)
        inv_op =
            sf.SymmetryOperation(-Matrix{Int}(I, 3, 3), zeros(3), -Matrix{Float64}(I, 3, 3), false)
        ops = [id_op, inv_op]
        kmap = [1 2 3 4; 1 4 3 2]
        # Exact symmetric base energies E1(k) = -1 - 0.2*cos(2pi*k), E2(k) = 1 + 0.2*cos(2pi*k)
        energies = Matrix{Float64}(undef, nb, nk)
        for k in 1:nk
            c = cos(2.0pi * kpts[k, 1])
            energies[1, k] = -1.0 - 0.2 * c
            energies[2, k] = 1.0 + 0.2 * c
        end
        # Inject controlled antisymmetric star splitting at k=2 (0.25) vs k=4 (0.75).
        energies[1, 2] += 0.5 * dft_star_noise_ev
        energies[1, 4] -= 0.5 * dft_star_noise_ev

        # Build sewing matrices: exact I_2 for op=1; for op=2 at k=2,4 inject small off-diagonal
        # rotation theta so ||diag(E_bar) B - B diag(E_bar)||_2 == paw_comm_ev exactly.
        # At k=2,4: cos(2pi*k) = 0, so E_bar = [-1.0, +1.0], delta_E = 2.0 eV.
        # For B = [cos(theta) -sin(theta); sin(theta) cos(theta)], C = delta_E * sin(theta) * [0 1; 1 0],
        # whose exact spectral norm is delta_E * |sin(theta)| = 2.0 * |sin(theta)|.
        sewing = if empty_sewing
            zeros(ComplexF64, 0, 0, 0, 0)
        else
            s = zeros(ComplexF64, nb, nb, 2, nk)
            for k in 1:nk
                s[:, :, 1, k] .= Matrix{ComplexF64}(I, nb, nb)
                s[:, :, 2, k] .= Matrix{ComplexF64}(I, nb, nb)
            end
            if paw_comm_ev > 0.0
                sin_th = min(paw_comm_ev / 2.0, 0.5)
                cos_th = sqrt(1.0 - sin_th^2)
                rot = ComplexF64[cos_th -sin_th; sin_th cos_th]
                s[:, :, 2, 2] .= rot
                s[:, :, 2, 4] .= rot'
            end
            if nan_sewing
                s[1, 2, 2, 2] = ComplexF64(NaN, 0.0)
            end
            s
        end

        rep = sf.BandRepresentation(
            "1.0",
            :synthetic,
            false,
            lattice,
            2.0pi .* inv(lattice)',
            (4, 1, 1),
            kpts,
            energies,
            ops,
            kmap,
            zeros(Int, 3, 2, nk),
            empty_sewing ? ones(ComplexF64, nb, nb, 2, nk) : sewing,
            ones(Int, nb, nk),
            [1, 2, 3],
            [1, 2, 3, 2],
            [1, 1, 1, 2],
            conventions = Dict(
                "authoritative_hamiltonian" => "native_dft",
                "authoritative_hamiltonian_sha256" => "LEGACY_NATIVE_DFT",
                "qualification_scope" => "full_parent",
            ),
        )
        # Use symmetric R set {-1, 0, 1} for exact Hermiticity (R/-R pairs).
        r_vectors = [-1 0 1; 0 0 0; 0 0 0]
        # Exact Fourier of H(k):
        # H_11(k) = -1 - 0.2*cos(2pi*k) + (0.5*delta)*sin(2pi*k)
        # Since sin(2pi*k) = (e^{i2pik} - e^{-i2pik})/(2i), H_11(R=+1) = -0.1 - 0.25im*delta,
        # H_11(R=-1) = -0.1 + 0.25im*delta (exact Hermitian pair H(-R) = H(R)'!).
        # At k=0.25: sin=+1 -> +0.5*delta; at k=0.75: sin=-1 -> -0.5*delta!
        # Thus k-star residual is EXACTLY |delta| and H_cov_abs = |delta|/2!
        delta_tb = dft_star_noise_ev + tb_extra_kstar_ev
        h_data = zeros(ComplexF64, nb, nb, 3)
        h_data[1, 1, 2] = -1.0
        h_data[2, 2, 2] = 1.0
        h_data[1, 1, 3] = ComplexF64(-0.1, -0.25 * delta_tb)
        h_data[1, 1, 1] = conj(h_data[1, 1, 3])
        h_data[2, 2, 3] = ComplexF64(0.1, 0.0)
        h_data[2, 2, 1] = ComplexF64(0.1, 0.0)
        if break_hermiticity
            h_data[1, 1, 3] += 1.0e-6
        end

        r_data = zeros(ComplexF64, nb, nb, 3, 3)
        if break_position
            r_data[1, 1, 1, 1] = 0.1
            r_data[1, 1, 1, 3] = 0.1
        end
        h_op = TBQ_C.RealSpaceOperator(
            TBQ_C.RealSpaceOperatorSymmetrySpec(TBQ_C.REAL_SPACE_HAMILTONIAN, 0, 1, 1),
            r_vectors,
            h_data,
        )
        r_op = TBQ_C.RealSpaceOperator(
            TBQ_C.RealSpaceOperatorSymmetrySpec(TBQ_C.REAL_SPACE_POSITION, 1, -1, 1),
            r_vectors,
            r_data,
        )
        rep_mats = zeros(ComplexF64, nb, nb, 2)
        rep_mats[:, :, 1] .= Matrix{ComplexF64}(I, nb, nb)
        rep_mats[:, :, 2] .= Matrix{ComplexF64}(I, nb, nb)
        plan = sf.WannierSymmetryPlan(ops, rep_mats, zeros(Int, 3, nb, 2))
        bundle = joinpath(dir, "tier2_$(tag).h5")
        TBQ_IO.write_real_space_operator_bundle(
            bundle,
            lattice,
            ones(Int, 3),
            Dict(TBQ_C.REAL_SPACE_HAMILTONIAN => h_op, TBQ_C.REAL_SPACE_POSITION => r_op);
            overwrite = true,
            provenance = Dict(
                "authoritative_hamiltonian" => "native_dft",
                "authoritative_hamiltonian_policy_definition" => "LEGACY_NATIVE_DFT",
            ),
            geometry = tbq_geometry(lattice, r_op),
        )
        return (; bundle, representation = rep, plan, h_scale = maximum(abs, h_data))
    end

    mktempdir() do dir
        # Positive 1: Clean exact input degrades to Tier-1 (:tier1_strict).
        clean = make_tier2_fixture(dir; tag = "clean")
        q_clean = TBQ_W.qualify_exported_wannierization_tb(
            clean.bundle,
            clean.representation,
            clean.plan;
            hamiltonian_covariance_threshold = 1.0e-8,
        )
        @test q_clean.schema_version == "2.0"
        @test q_clean.overall == "PASS"
        @test q_clean.tb_symmetry_tier == "tier1_strict"
        @test q_clean.tier2_calibrated_overall == "PASS"
        @test q_clean.upstream_dft_star_floor_ev == 0.0
        @test q_clean.upstream_paw_commutator_floor_ev == 0.0
        @test q_clean.tier2_kstar_threshold_ev == 1.0e-8
        @test q_clean.tier2_h_cov_rel_threshold == 1.0e-8

        # Positive 2: Controlled bounded DFT star noise (5e-7 eV) + PAW commutator (1e-6 eV)
        # with passing frame pre-gate -> Tier-1 FAIL (untouched), Tier-2 PASS (:tier2_upstream_calibrated).
        bounded = make_tier2_fixture(
            dir;
            dft_star_noise_ev = 5.0e-7,
            paw_comm_ev = 1.0e-6,
            tag = "bounded",
        )
        q_t2 = TBQ_W.qualify_exported_wannierization_tb(
            bounded.bundle,
            bounded.representation,
            bounded.plan;
            hamiltonian_covariance_threshold = 1.0e-8,
            reference_energy_window_ev = (-2.0, 2.0),
            frame_isometry_residual = 1.0e-12,
            frame_frozen_residual = 1.0e-13,
            frame_covariance_residual = 5.0e-11,
            frame_covariance_tolerance = 1.0e-8,
        )
        @test q_t2.schema_version == "2.0"
        @test q_t2.overall == "FAIL"
        @test !q_t2.scoped_production_eligible && !q_t2.global_production_eligible
        @test q_t2.tb_symmetry_tier == "tier2_upstream_calibrated"
        @test q_t2.tier2_calibrated_overall == "PASS"
        @test q_t2.tier2_frame_pregate_status == "PASS"
        @test q_t2.tier2_reference_window_definition == "explicit_window_ev:[-2.0,2.0]"
        @test q_t2.tier2_reference_band_count_range == "2..2/2"
        @test isapprox(q_t2.upstream_dft_star_floor_ev, 5.0e-7; atol = 1.0e-14)
        @test isapprox(q_t2.upstream_paw_commutator_floor_ev, 1.0e-6; atol = 1.0e-14)
        @test isapprox(q_t2.tier2_kstar_threshold_ev, 1.25 * 5.0e-7 + 0.20 * 1.0e-6; atol = 1.0e-14)
        @test isapprox(
            q_t2.tier2_h_cov_rel_threshold,
            min(5.0e-7, 1.25 * (5.0e-7 + 1.0e-6) / bounded.h_scale);
            atol = 1.0e-14,
        )

        # Independent post-hoc call without frame diagnostics explicitly records NOT_PROVIDED_POSTHOC
        # and refuses to claim full tier2_upstream_calibrated PASS.
        q_posthoc = TBQ_W.qualify_exported_wannierization_tb(
            bounded.bundle,
            bounded.representation,
            bounded.plan;
            hamiltonian_covariance_threshold = 1.0e-8,
        )
        @test q_posthoc.overall == "FAIL"
        @test q_posthoc.tier2_frame_pregate_status == "NOT_PROVIDED_POSTHOC"
        @test q_posthoc.tier2_calibrated_overall == "PASS_FRAME_PREGATE_NOT_PROVIDED"
        @test q_posthoc.tb_symmetry_tier == "tier2_posthoc_frame_unverified"
        @test startswith(q_posthoc.tier2_reference_window_definition, "tb_eigenvalue_envelope_ev:")

        # Negative 1: Over-cap dirty DFT noise (1e-5 eV > 5e-6 eV cap) -> Tier-2 FAIL.
        dirty = make_tier2_fixture(
            dir;
            dft_star_noise_ev = 1.0e-5,
            paw_comm_ev = 1.0e-6,
            tag = "dirty_dft",
        )
        q_dirty = TBQ_W.qualify_exported_wannierization_tb(
            dirty.bundle,
            dirty.representation,
            dirty.plan;
            hamiltonian_covariance_threshold = 1.0e-8,
            frame_isometry_residual = 1.0e-12,
            frame_frozen_residual = 1.0e-13,
            frame_covariance_residual = 5.0e-11,
            frame_covariance_tolerance = 1.0e-8,
        )
        @test q_dirty.overall == "FAIL"
        @test q_dirty.tier2_kstar_threshold_ev == 5.0e-6
        @test q_dirty.tier2_calibrated_overall == "FAIL"
        @test q_dirty.tb_symmetry_tier == "fail"
        @test occursin("EXCEEDS_TIER2_CALIBRATED_BOUNDS", q_dirty.tier2_calibrated_reason)

        # Negative 2a & 2b: Any of the 6 strict Tier-1 metrics failing (H Hermiticity / r covariance) -> Tier-2 FAIL.
        for (kw, tag_name) in
            (((break_hermiticity = true,), "bad_herm"), ((break_position = true,), "bad_pos"))
            broken_strict = make_tier2_fixture(
                dir;
                dft_star_noise_ev = 5.0e-7,
                paw_comm_ev = 1.0e-6,
                tag = tag_name,
                kw...,
            )
            q_strict_fail = TBQ_W.qualify_exported_wannierization_tb(
                broken_strict.bundle,
                broken_strict.representation,
                broken_strict.plan;
                hamiltonian_covariance_threshold = 1.0e-8,
                frame_isometry_residual = 1.0e-12,
                frame_frozen_residual = 1.0e-13,
                frame_covariance_residual = 5.0e-11,
                frame_covariance_tolerance = 1.0e-8,
            )
            @test q_strict_fail.overall == "FAIL"
            @test q_strict_fail.tier2_calibrated_overall == "FAIL"
            @test q_strict_fail.tb_symmetry_tier == "fail"
            @test occursin("STRICT_TIER1_METRICS_FAILED", q_strict_fail.tier2_calibrated_reason)
        end

        # Negative 3: Frame pre-gate failure (cov > 1e-9, cov > cov_tol, or incomplete) -> Tier-2 FAIL.
        q_bad_cov = TBQ_W.qualify_exported_wannierization_tb(
            bounded.bundle,
            bounded.representation,
            bounded.plan;
            hamiltonian_covariance_threshold = 1.0e-8,
            frame_isometry_residual = 1.0e-12,
            frame_frozen_residual = 1.0e-13,
            frame_covariance_residual = 1.0e-8,
            frame_covariance_tolerance = 1.0e-6,
        )
        @test q_bad_cov.tier2_frame_pregate_status == "FAIL"
        @test q_bad_cov.tier2_calibrated_overall == "FAIL"
        @test q_bad_cov.tb_symmetry_tier == "fail"
        @test q_bad_cov.tier2_calibrated_reason == "FRAME_PREGATE_FAILED"

        q_tight_tol_fail = TBQ_W.qualify_exported_wannierization_tb(
            bounded.bundle,
            bounded.representation,
            bounded.plan;
            hamiltonian_covariance_threshold = 1.0e-8,
            frame_isometry_residual = 1.0e-12,
            frame_frozen_residual = 1.0e-13,
            frame_covariance_residual = 5.0e-11,
            frame_covariance_tolerance = 1.0e-11,
        )
        @test q_tight_tol_fail.tier2_frame_pregate_status == "FAIL"
        @test q_tight_tol_fail.tier2_calibrated_overall == "FAIL"

        q_partial_frame = TBQ_W.qualify_exported_wannierization_tb(
            bounded.bundle,
            bounded.representation,
            bounded.plan;
            hamiltonian_covariance_threshold = 1.0e-8,
            frame_isometry_residual = 1.0e-12,
        )
        @test q_partial_frame.tier2_frame_pregate_status == "INCOMPLETE"
        @test q_partial_frame.tier2_calibrated_overall == "FAIL"
        @test q_partial_frame.tier2_calibrated_reason == "FRAME_PREGATE_INCOMPLETE"

        # Negative 4: Clean upstream input + tampered H(R) (bug-masking prevention) -> Tier-2 FAIL;
        # and bounded-noise input + excess anomalous kstar bug (2.0e-6 > 8.25e-7) -> Tier-2 FAIL.
        tampered_clean = make_tier2_fixture(
            dir;
            dft_star_noise_ev = 0.0,
            paw_comm_ev = 0.0,
            tb_extra_kstar_ev = 2.0e-7,
            tag = "tampered_clean",
        )
        q_tamp = TBQ_W.qualify_exported_wannierization_tb(
            tampered_clean.bundle,
            tampered_clean.representation,
            tampered_clean.plan;
            hamiltonian_covariance_threshold = 1.0e-8,
            frame_isometry_residual = 1.0e-12,
            frame_frozen_residual = 1.0e-13,
            frame_covariance_residual = 5.0e-11,
            frame_covariance_tolerance = 1.0e-8,
        )
        @test q_tamp.tier2_kstar_threshold_ev == 1.0e-8
        @test q_tamp.tier2_h_cov_rel_threshold == 1.0e-8
        @test q_tamp.tier2_calibrated_overall == "FAIL"
        @test q_tamp.tb_symmetry_tier == "fail"

        tampered_excess = make_tier2_fixture(
            dir;
            dft_star_noise_ev = 5.0e-7,
            paw_comm_ev = 1.0e-6,
            tb_extra_kstar_ev = 1.5e-6,
            tag = "tampered_excess",
        )
        q_tamp2 = TBQ_W.qualify_exported_wannierization_tb(
            tampered_excess.bundle,
            tampered_excess.representation,
            tampered_excess.plan;
            hamiltonian_covariance_threshold = 1.0e-8,
            frame_isometry_residual = 1.0e-12,
            frame_frozen_residual = 1.0e-13,
            frame_covariance_residual = 5.0e-11,
            frame_covariance_tolerance = 1.0e-8,
        )
        @test q_tamp2.tier2_calibrated_overall == "FAIL"
        @test q_tamp2.tb_symmetry_tier == "fail"
        @test occursin("kstar_spectral_residual_ev", q_tamp2.tier2_calibrated_reason)

        # Negative 5: Missing BandRepresentation or nonfinite upstream sewing forbids Tier-2 activation.
        q_norep_fail = TBQ_W.qualify_exported_wannierization_tb(
            bounded.bundle,
            nothing,
            bounded.plan;
            hamiltonian_covariance_threshold = 1.0e-8,
            frame_isometry_residual = 1.0e-12,
            frame_frozen_residual = 1.0e-13,
            frame_covariance_residual = 5.0e-11,
        )
        @test q_norep_fail.overall == "FAIL"
        @test q_norep_fail.tier2_calibrated_overall == "FAIL"
        @test q_norep_fail.tb_symmetry_tier == "fail"
        @test q_norep_fail.tier2_calibrated_reason == "UPSTREAM_REPRESENTATION_UNAVAILABLE"
        @test q_norep_fail.upstream_dft_star_floor_ev === nothing
        @test q_norep_fail.upstream_paw_commutator_floor_ev === nothing

        q_norep_clean = TBQ_W.qualify_exported_wannierization_tb(
            clean.bundle,
            nothing,
            clean.plan;
            hamiltonian_covariance_threshold = 1.0e-8,
        )
        @test q_norep_clean.overall == "INCOMPLETE"
        @test q_norep_clean.tier2_calibrated_overall == "INCOMPLETE"
        @test q_norep_clean.tb_symmetry_tier == "incomplete"

        nan_rep = deepcopy(bounded.representation)
        nan_rep.sewing_matrices[1, 2, 2, 2] = ComplexF64(NaN, 0.0)
        q_nan = TBQ_W.qualify_exported_wannierization_tb(
            bounded.bundle,
            nan_rep,
            bounded.plan;
            hamiltonian_covariance_threshold = 1.0e-8,
            frame_isometry_residual = 1.0e-12,
            frame_frozen_residual = 1.0e-13,
            frame_covariance_residual = 5.0e-11,
        )
        @test q_nan.tier2_calibrated_overall == "FAIL"
        @test q_nan.tb_symmetry_tier == "fail"
        @test q_nan.tier2_calibrated_reason == "UPSTREAM_SEWING_NONFINITE"

        # Schema 2.0 HDF5 lossless roundtrip AND archived pre-Stage-7 schema 2.0 backward compatibility.
        h5_roundtrip = joinpath(dir, "tier2_roundtrip.h5")
        HDF5.h5open(h5_roundtrip, "w") do handle
            support.write_tb_symmetry_qualification_group(handle, q_t2)
        end
        restored_t2 = HDF5.h5open(h5_roundtrip, "r") do handle
            support.read_tb_symmetry_qualification_group(handle)
        end
        @test TBQ_W.same_tb_symmetry_qualification(q_t2, restored_t2)

        # Strip all Stage-7 optional attributes to emulate a historical schema-2.0 HDF5 fixture.
        HDF5.h5open(h5_roundtrip, "r+") do handle
            grp = handle["tb_symmetry_qualification"]
            for attr_name in (
                "tb_symmetry_tier",
                "tier2_calibrated_overall",
                "tier2_calibrated_reason",
                "tier2_frame_pregate_status",
                "tier2_reference_window_definition",
                "tier2_reference_band_count_range",
                "upstream_dft_star_floor_ev",
                "upstream_dft_star_floor_ev_present",
                "upstream_paw_commutator_floor_ev",
                "upstream_paw_commutator_floor_ev_present",
                "tier2_kstar_threshold_ev",
                "tier2_kstar_threshold_ev_present",
                "tier2_h_cov_rel_threshold",
                "tier2_h_cov_rel_threshold_present",
            )
                HDF5.delete_attribute(grp, attr_name)
            end
        end
        restored_legacy20 = HDF5.h5open(h5_roundtrip, "r") do handle
            support.read_tb_symmetry_qualification_group(handle)
        end
        @test restored_legacy20.schema_version == "2.0"
        @test restored_legacy20.overall == "FAIL"
        @test restored_legacy20.reason == q_t2.reason
        @test length(restored_legacy20.metrics) == 8
        @test restored_legacy20.tb_symmetry_tier == "fail"
        @test restored_legacy20.tier2_calibrated_overall == "FAIL"
        @test restored_legacy20.tier2_frame_pregate_status == "NOT_APPLICABLE"
        @test restored_legacy20.upstream_dft_star_floor_ev === nothing

        # Model report (.out and .json) displays both Tier-1 (FAIL) and Tier-2 (PASS) side by side.
        res_t2 = tbq_result(TBQ_W.COMPLETED, q_t2, bounded.bundle)
        cfg_t2 = TBQ_W.WannierizationConfig(
            input = TBQ_W.WannierizationInputConfig(eig_file = "test.eig", mmn_file = "test.mmn"),
            output = TBQ_W.WannierizationOutputConfig(final_tb_symmetry_report_enabled = true),
        )
        out_path = joinpath(dir, "tier2_report.wannierization.out")
        open(out_path, "w") do io
            Base.invokelatest(
                exporter._write_wannierization_final,
                io,
                res_t2,
                cfg_t2,
                TBQ_W.WannierizationArtifacts(
                    wannierization_log = out_path,
                    packed_hdf5 = bounded.bundle,
                );
                wall_time = 0.0,
                allocated_bytes = 0,
                gc_time = 0,
            )
        end
        out_text = read(out_path, String)
        @test occursin("[TB SYMMETRY]", out_text)
        @test occursin("tier1_strict_status", out_text) && occursin("FAIL", out_text)
        @test occursin("tier2_calibrated_status", out_text) &&
              occursin("tier2_upstream_calibrated", out_text)
        @test occursin("upstream_dft_star_floor_ev", out_text)
        @test occursin("upstream_paw_commutator_floor_ev", out_text)
        @test all(textwidth(line) <= 104 for line in split(out_text, '\n'))
        json_path = out_path[1:(end - 4)] * ".json"
        rpt = JSON3.read(read(json_path, String))
        @test String(rpt.validation.tb_symmetry.tier1_strict_status) == "FAIL"
        @test String(rpt.validation.tb_symmetry.tier) == "tier2_upstream_calibrated"
        @test String(rpt.validation.tb_symmetry.tier2_calibrated_status) == "PASS"
        @test String(rpt.validation.tb_symmetry.tier2_frame_pregate_status) == "PASS"
        @test isapprox(
            Float64(rpt.validation.tb_symmetry.upstream_dft_star_floor_ev),
            5.0e-7;
            atol = 1.0e-14,
        )
        @test isapprox(
            Float64(rpt.validation.tb_symmetry.upstream_paw_commutator_floor_ev),
            1.0e-6;
            atol = 1.0e-14,
        )
    end
end

@testset "Hotfix-0 end-to-end SAWF workflow TB qualification, frame pre-gate, and frozen window guards" begin
    SF = WannierNLQG.SymmetryFoundation
    WP = WannierNLQG.WannierProjection
    ext_parent = first(TBQ_W._load_wannierization_extension!())
    auth_sha = Base.invokelatest(
        ext_parent.PAWMatrixElements.star_authoritative_hamiltonian_definition,
        TBQ_W.NativeDFTHamiltonian(),
    )
    mktempdir() do dir
        # Build a clean 2-band, 4x1x1 inversion-symmetric SAWF workflow fixture where
        # k = 2 (0.25, 0, 0) and k = 4 (0.75, 0, 0) form a non-trivial 2-point star under I.
        real_lattice = Matrix{Float64}(I, 3, 3)
        recip_lattice = 2.0pi .* Matrix{Float64}(I, 3, 3)
        mp_grid = (4, 1, 1)
        kpts = [
            0.0 0.0 0.0
            0.25 0.0 0.0
            0.5 0.0 0.0
            0.75 0.0 0.0
        ]
        nk = 4
        nb = 2
        nw = 1
        op_e = SF.SymmetryOperation(Matrix{Int}(I, 3, 3), zeros(3), Matrix{Float64}(I, 3, 3), false)
        op_i =
            SF.SymmetryOperation(-Matrix{Int}(I, 3, 3), zeros(3), -Matrix{Float64}(I, 3, 3), false)
        operations = [op_e, op_i]
        kmap = [1 2 3 4; 1 4 3 2]
        rshifts = zeros(Int, 3, 2, nk)
        rshifts[1, 2, 2] = -1
        rshifts[1, 2, 3] = -1
        rshifts[1, 2, 4] = -1
        irred = [1, 2, 3]
        full_to_irred = [1, 2, 3, 2]
        full_to_op = [1, 1, 1, 2]

        neighbors = [
            2 3 4 1
            4 1 2 3
            1 2 3 4
            1 2 3 4
            1 2 3 4
            1 2 3 4
        ]
        nshifts = zeros(Int, 3, 6, nk)
        nshifts[1, 1, 4] = 1
        nshifts[1, 2, 1] = -1
        nshifts[2, 3, :] .= 1
        nshifts[2, 4, :] .= -1
        nshifts[3, 5, :] .= 1
        nshifts[3, 6, :] .= -1
        mmn_data = zeros(ComplexF64, nb, nb, 6, nk)
        for k in 1:nk, b_idx in 1:6
            mmn_data[:, :, b_idx, k] .= Matrix{ComplexF64}(I, nb, nb)
        end
        mmn_obj = TBQ_IO.WannierMMN(nb, nk, 6, mmn_data, neighbors, nshifts)

        block_s = WP.WannierProjectionBlock(
            "X",
            "s",
            zeros(3, 1),
            reshape([1], 1, 1),
            reshape(Matrix{Float64}(I, 3, 3), 3, 3, 1),
            false,
        )
        basis_1 = WP.WannierProjectionBasis([block_s], 1, false)

        function run_sawf_workflow(
            subdir;
            amn_band::Int = 1,
            outer_min_ev::Float64 = -2.0,
            outer_max_ev::Float64 = 2.0,
            frozen_min_ev::Float64 = Inf,
            frozen_max_ev::Float64 = -Inf,
            compatibility_policy::Symbol = :strict,
            star_energy_noise::Float64 = 0.0,
            group_law_phase::Float64 = 0.0,
        )
            case_dir = joinpath(dir, subdir)
            mkpath(case_dir)
            energies = [-1.0 -0.8 -0.6 -0.8; 1.0 1.2 1.4 1.2]
            if star_energy_noise != 0.0
                energies[1, 4] += star_energy_noise
            end
            sewing = zeros(ComplexF64, nb, nb, 2, nk)
            for k in 1:nk, op in 1:2
                sewing[:, :, op, k] .= Matrix{ComplexF64}(I, nb, nb)
            end
            if group_law_phase != 0.0
                # Unitary phase defect on op_i at k=4 so B_I(k4)*B_I(k2) = diag(exp(i*phi), 1).
                sewing[1, 1, 2, 4] = cis(group_law_phase)
            end
            rep = SF.BandRepresentation(
                "1.0",
                :synthetic,
                false,
                real_lattice,
                recip_lattice,
                mp_grid,
                kpts,
                energies,
                operations,
                kmap,
                rshifts,
                sewing,
                [1 1 1 1; 2 2 2 2],
                irred,
                full_to_irred,
                full_to_op;
                conventions = Dict(
                    "requested_wannierization_mode" => "symmetry_adapted",
                    "effective_wannierization_mode" => "symmetry_adapted",
                    "representation_source" => "provided",
                    "symmetry_constraints_applied" => "true",
                    "authoritative_hamiltonian" => "native_dft",
                    "authoritative_hamiltonian_sha256" => auth_sha,
                ),
            )
            win_path = joinpath(case_dir, "case.win")
            eig_path = joinpath(case_dir, "case.eig")
            mmn_path = joinpath(case_dir, "case.mmn")
            amn_path = joinpath(case_dir, "case.amn")
            write(
                win_path,
                "num_wann = 1\nmp_grid = 4 1 1\nbegin projections\nX:s\nend projections\n",
            )
            open(eig_path, "w") do io
                for k in 1:nk, b in 1:nb
                    println(io, b, " ", k, " ", energies[b, k])
                end
            end
            TBQ_IO.write_wannier_mmn(mmn_path, mmn_obj)
            amn_data = zeros(ComplexF64, nb, 1, nk)
            for k in 1:nk
                amn_data[amn_band, 1, k] = 1.0
            end
            TBQ_IO.write_wannier_amn(amn_path, TBQ_IO.WannierAMN(nb, nk, 1, amn_data))
            cfg = TBQ_W.WannierizationConfig(
                input = TBQ_W.WannierizationInputConfig(
                    construction_policy = :standard,
                    wannierization_mode = :symmetry_adapted,
                    win_file = win_path,
                    eig_file = eig_path,
                    mmn_file = mmn_path,
                    amn_file = amn_path,
                    projection_basis = basis_1,
                    band_representation = rep,
                    num_wannier = 1,
                    outer_min_ev = outer_min_ev,
                    outer_max_ev = outer_max_ev,
                    frozen_min_ev = frozen_min_ev,
                    frozen_max_ev = frozen_max_ev,
                    compatibility_policy = compatibility_policy,
                    representation_tolerance = 1.0e-8,
                ),
                solver = TBQ_W.WannierizationSolverConfig(
                    initialization = :amn,
                    stage_controls = TBQ_W.WannierizationStageControls(
                        dis_num_iter = 20,
                        num_iter = 20,
                        dis_conv_tol = 1.0e-10,
                        conv_tol = 1.0e-10,
                    ),
                ),
                checkpoint = TBQ_W.WannierizationCheckpointConfig(
                    checkpoint_hdf5 = joinpath(case_dir, "case.wannierization.h5"),
                ),
                output = TBQ_W.WannierizationOutputConfig(
                    write_model_tb = true,
                    tb_output_formats = (:packed_hdf5, :model_tb),
                    final_tb_symmetry_report_enabled = true,
                ),
            )
            return TBQ_W.construct_wannier_functions(cfg)
        end

        # 1. Normal clean SAWF workflow with finite frozen window: must not hit
        #    TB_SYMMETRY_CHECK_FAILED and must produce Tier-1 strict PASS + frame pre-gate PASS.
        res_clean = run_sawf_workflow("clean_finite"; frozen_min_ev = -1.5, frozen_max_ev = -0.5)
        @test res_clean.status == TBQ_W.COMPLETED
        @test !any(d -> d.code == :TB_SYMMETRY_CHECK_FAILED, res_clean.diagnostics)
        q_clean = res_clean.tb_symmetry_qualification
        @test q_clean.overall == "PASS"
        @test q_clean.tb_symmetry_tier == "tier1_strict"
        @test q_clean.tier2_calibrated_overall == "PASS"
        @test q_clean.tier2_frame_pregate_status == "PASS"
        @test q_clean.tier2_reference_window_definition == "explicit_window_ev:[-1.5,-0.5]"

        # 2. Warn-and-continue workflow where real hard_gate_covariance > 1e-9:
        #    (a) With bounded upstream star noise (5e-7 eV -> Tier-1 FAIL), Tier-2 must reject
        #        explicitly via FRAME_PREGATE_FAILED rather than accepting the loose solver tol.
        res_warn_fail = run_sawf_workflow(
            "warn_cov_pregate_fail";
            frozen_min_ev = -1.5,
            frozen_max_ev = -0.5,
            compatibility_policy = :warn,
            star_energy_noise = 5.0e-7,
            group_law_phase = 5.0e-7,
        )
        @test !any(d -> d.code == :TB_SYMMETRY_CHECK_FAILED, res_warn_fail.diagnostics)
        @test parse(Float64, res_warn_fail.input_summary["hard_gate_covariance"]) > 1.0e-9
        q_wf = res_warn_fail.tb_symmetry_qualification
        @test q_wf.overall == "FAIL"
        @test q_wf.tier2_frame_pregate_status == "FAIL"
        @test q_wf.tier2_calibrated_overall == "FAIL"
        @test q_wf.tier2_calibrated_reason == "FRAME_PREGATE_FAILED"

        #    (b) With zero star noise and phase defect only (frame_cov > 1e-9): Tier-1 stays
        #        independent of Tier-2 frame pre-gate while recording frame_pregate == "FAIL".
        res_warn_indep = run_sawf_workflow(
            "warn_tier1_indep";
            frozen_min_ev = -1.5,
            frozen_max_ev = -0.5,
            compatibility_policy = :warn,
            star_energy_noise = 0.0,
            group_law_phase = 5.0e-7,
        )
        @test !any(d -> d.code == :TB_SYMMETRY_CHECK_FAILED, res_warn_indep.diagnostics)
        @test parse(Float64, res_warn_indep.input_summary["hard_gate_covariance"]) > 1.0e-9
        q_wi = res_warn_indep.tb_symmetry_qualification
        @test q_wi.tier2_frame_pregate_status == "FAIL"
        @test q_wi.overall == "PASS"
        @test q_wi.tb_symmetry_tier == "tier1_strict"

        # 3. All 6 frozen-window classes end-to-end through construct_wannier_functions:
        #    disabled windows fall back to tb_eigenvalue_envelope_ev; valid semi-infinite,
        #    equal-endpoint, and finite windows pass through explicitly.
        disabled_windows = (
            ("win_default_disabled", -2.0, 2.0, Inf, -Inf),
            ("win_finite_inverted", -Inf, Inf, 2.0, 1.0),
            ("win_onesided_inv_hi", -2.0, 2.0, 2.0, -Inf),
            ("win_onesided_inv_lo", -2.0, 2.0, Inf, 1.0),
        )
        for (label, olo, ohi, lo, hi) in disabled_windows
            res = run_sawf_workflow(
                label;
                outer_min_ev = olo,
                outer_max_ev = ohi,
                frozen_min_ev = lo,
                frozen_max_ev = hi,
            )
            @test res.status == TBQ_W.COMPLETED
            @test !any(d -> d.code == :TB_SYMMETRY_CHECK_FAILED, res.diagnostics)
            q = res.tb_symmetry_qualification
            @test q.overall == "PASS"
            @test q.tier2_frame_pregate_status == "PASS"
            @test startswith(q.tier2_reference_window_definition, "tb_eigenvalue_envelope_ev:")
        end

        valid_windows = (
            ("win_semi_inf_lo", -Inf, 0.0, 1, "explicit_window_ev:[-Inf,0.0]"),
            ("win_semi_inf_hi", 0.0, Inf, 2, "explicit_window_ev:[0.0,Inf]"),
            ("win_equal_endpoints", -1.0, -1.0, 1, "explicit_window_ev:[-1.0,-1.0]"),
            ("win_normal_finite", -1.5, 0.0, 1, "explicit_window_ev:[-1.5,0.0]"),
        )
        for (label, lo, hi, amn_band, expected_def) in valid_windows
            res = run_sawf_workflow(
                label;
                amn_band = amn_band,
                frozen_min_ev = lo,
                frozen_max_ev = hi,
            )
            @test res.status == TBQ_W.COMPLETED
            @test !any(d -> d.code == :TB_SYMMETRY_CHECK_FAILED, res.diagnostics)
            q = res.tb_symmetry_qualification
            @test q.overall == "PASS"
            @test q.tier2_frame_pregate_status == "PASS"
            @test q.tier2_reference_window_definition == expected_def
        end

        # 4. Direct qualifier still rejects NaN or inverted explicit reference_energy_window_ev.
        fx = tbq_fixture(joinpath(dir, "direct_win_guard"))
        @test_throws ArgumentError TBQ_W.qualify_exported_wannierization_tb(
            fx.bundle,
            fx.representation,
            fx.plan;
            hamiltonian_covariance_threshold = 1.0e-8,
            reference_energy_window_ev = (2.0, 1.0),
        )
        @test_throws ArgumentError TBQ_W.qualify_exported_wannierization_tb(
            fx.bundle,
            fx.representation,
            fx.plan;
            hamiltonian_covariance_threshold = 1.0e-8,
            reference_energy_window_ev = (NaN, 1.0),
        )
    end
end
