using JSON3

const CI_WORKFLOW = joinpath(ROOT, ".github", "workflows", "ci.yml")
const TAG_GATE_WORKFLOW = joinpath(ROOT, ".github", "workflows", "tag-release-gate.yml")
const TAG_GATE_SCRIPT = joinpath(ROOT, "scripts", "check_tag_ci_reuse.py")
const CI_TEST_SHA = repeat("a", 40)

function ci_fixture_run(; sha = CI_TEST_SHA, status = "completed", conclusion = "success")
    return Dict(
        "id" => 101,
        "head_sha" => sha,
        "head_branch" => "main",
        "event" => "push",
        "status" => status,
        "conclusion" => conclusion,
        "created_at" => "2026-09-09T00:00:00Z",
    )
end

function ci_fixture_jobs(; replacement = nothing, drop = nothing, extra = nothing)
    jobs = [
        Dict("name" => name, "status" => "completed", "conclusion" => "success") for
        name in CITestPlan.CI_REQUIRED_JOB_NAMES
    ]
    drop === nothing || filter!(job -> job["name"] != drop, jobs)
    if replacement !== nothing
        name, status, conclusion = replacement
        job = only(filter(job -> job["name"] == name, jobs))
        job["status"] = status
        job["conclusion"] = conclusion
    end
    extra === nothing ||
        push!(jobs, Dict("name" => extra, "status" => "completed", "conclusion" => "success"))
    return Dict("jobs" => jobs)
end

function tag_gate_succeeds(runs, jobs; sha = CI_TEST_SHA, current_run_id = 999)
    mktempdir() do directory
        runs_path = joinpath(directory, "runs.json")
        jobs_path = joinpath(directory, "jobs.json")
        write(runs_path, JSON3.write(Dict("workflow_runs" => runs)))
        write(jobs_path, JSON3.write(jobs))
        command =
            `python3 $(TAG_GATE_SCRIPT) --repository example/WannierNLQG --sha $(sha) --workflow ci.yml --current-run-id $(current_run_id) --runs-json $(runs_path) --jobs-json $(jobs_path)`
        return success(
            Base.run(pipeline(ignorestatus(command); stdout = devnull, stderr = devnull)),
        )
    end
end

@testset "CI mode parser is explicit and fail-closed" begin
    fast = CITestPlan.resolve_test_selection(Dict{String, String}())
    @test fast.mode == "fast"
    @test isnothing(fast.shard)

    full = CITestPlan.resolve_test_selection(
        Dict("WANNIERNLQG_TEST_MODE" => "full-shard", "WANNIERNLQG_TEST_SHARD" => "wannier-core"),
    )
    @test full.mode == "full-shard"
    @test full.shard == "wannier-core"

    mpi = CITestPlan.resolve_test_selection(Dict("WANNIERNLQG_TEST_MODE" => "mpi-only"))
    @test mpi.mode == "mpi-only"
    @test isnothing(mpi.shard)

    @test_throws ErrorException CITestPlan.resolve_test_selection(
        Dict("WANNIERNLQG_TEST_MODE" => "unknown"),
    )
    @test_throws ErrorException CITestPlan.resolve_test_selection(
        Dict("WANNIERNLQG_TEST_MODE" => "full-shard"),
    )
    @test_throws ErrorException CITestPlan.resolve_test_selection(
        Dict("WANNIERNLQG_TEST_MODE" => "full-shard", "WANNIERNLQG_TEST_SHARD" => "unknown"),
    )
    @test_throws ErrorException CITestPlan.resolve_test_selection(
        Dict("WANNIERNLQG_TEST_MODE" => "fast", "WANNIERNLQG_TEST_SHARD" => "wannier-core"),
    )
    @test_throws ErrorException CITestPlan.resolve_test_selection(
        Dict("WANNIERNLQG_TEST_MODE" => "mpi-only", "WANNIERNLQG_TEST_SHARD" => "wannier-core"),
    )
    @test_throws ErrorException CITestPlan.resolve_test_selection(
        Dict("WANNIERNLQG_TEST_LEVEL" => "full"),
    )
    @test_throws ErrorException CITestPlan.resolve_test_selection(
        Dict("WANNIERNLQG_TEST_MPI" => "1"),
    )

    fast_readiness = CITestPlan.resolve_test_selection(
        Dict("WANNIERNLQG_TEST_MODE" => "fast", "WANNIERNLQG_FAST_SHARD" => "readiness"),
    )
    @test fast_readiness.mode == "fast"
    @test fast_readiness.shard == "readiness"

    fast_shard = CITestPlan.resolve_test_selection(
        Dict("WANNIERNLQG_TEST_MODE" => "fast", "WANNIERNLQG_FAST_SHARD" => "2/5"),
    )
    @test fast_shard.mode == "fast"
    @test fast_shard.shard == "2/5"

    for invalid_fast_shard in ("", "0/5", "6/5", "1/0", "unknown", "1/-2")
        @test_throws ErrorException CITestPlan.resolve_test_selection(
            Dict("WANNIERNLQG_TEST_MODE" => "fast", "WANNIERNLQG_FAST_SHARD" => invalid_fast_shard),
        )
    end
    @test_throws ErrorException CITestPlan.resolve_test_selection(
        Dict(
            "WANNIERNLQG_TEST_MODE" => "full-shard",
            "WANNIERNLQG_TEST_SHARD" => "wannier-core",
            "WANNIERNLQG_FAST_SHARD" => "1/4",
        ),
    )
    @test_throws ErrorException CITestPlan.resolve_test_selection(
        Dict("WANNIERNLQG_TEST_MODE" => "mpi-only", "WANNIERNLQG_FAST_SHARD" => "readiness"),
    )
end

@testset "Full shards, Fast shards, and MPI-only retain complete disjoint inventories" begin
    @test CITestPlan.validate_ci_test_plan()
    @test isempty(intersect(Set(CITestPlan.FAST_TEST_FILES), Set(CITestPlan.FULL_ONLY_TEST_FILES)))
    @test CITestPlan.fast_shard_names(6) == ("readiness", "1/5", "2/5", "3/5", "4/5", "5/5")
    @test isempty(CITestPlan.fast_shard_files("readiness"))
    fast_shard_sets = [Set(CITestPlan.fast_shard_files("$(i)/5")) for i in 1:5]
    @test reduce(union, fast_shard_sets) == Set(CITestPlan.FAST_TEST_FILES)
    for left in eachindex(fast_shard_sets), right in (left + 1):length(fast_shard_sets)
        @test isempty(intersect(fast_shard_sets[left], fast_shard_sets[right]))
    end
    for group in CITestPlan.FAST_SHARD_COUPLED_GROUPS
        owners = [i for i in 1:5 if first(group) in fast_shard_sets[i]]
        @test length(owners) == 1
        shard_list = collect(CITestPlan.fast_shard_files("$(only(owners))/5"))
        positions = [findfirst(==(f), shard_list) for f in group]
        @test all(!isnothing, positions) && issorted(positions)
    end
    shard_sets = [Set(CITestPlan.full_shard_files(name)) for name in CITestPlan.full_shard_names()]
    @test reduce(union, shard_sets) == Set(CITestPlan.FULL_ONLY_TEST_FILES)
    for left in eachindex(shard_sets), right in (left + 1):length(shard_sets)
        @test isempty(intersect(shard_sets[left], shard_sets[right]))
    end
    @test length(CITestPlan.MPI_GATE_NAMES) == 3
    @test length(CITestPlan.MPI_TEST_FILES) == 8
    @test CITestPlan.MPI_TEST_FILES == (
        "linear_orbital_parallel_unit.jl",
        "third_order_parallel_unit.jl",
        "mdrs_runtime_mpi_unit.jl",
        "per_task_parallel_unit.jl",
        "band_structure_unit.jl",
        "nonorthogonal_adaptive_mpi_unit.jl",
        "parallelogram_region_mpi_unit.jl",
        "parallelepiped_region_mpi_unit.jl",
    )
    @test intersect(Set(CITestPlan.MPI_TEST_FILES), Set(CITestPlan.FAST_TEST_FILES)) ==
          Set(["band_structure_unit.jl"])
    @test intersect(Set(CITestPlan.MPI_TEST_FILES), Set(CITestPlan.FULL_ONLY_TEST_FILES)) == Set([
        "per_task_parallel_unit.jl",
        "linear_orbital_parallel_unit.jl",
        "third_order_parallel_unit.jl",
    ])
    @test Set(CITestPlan.full_shard_auxiliary_files("scientific-contracts")) ==
          Set(["band_structure_unit.jl", "mpi_runtime_compiled_modules_full_unit.jl"])

    # Reverse orphan guard: every test/*_unit.jl on disk must be declared or explicitly allowlisted.
    declared_top = union(
        Set(CITestPlan.FAST_TEST_FILES),
        Set(CITestPlan.CI_CONTRACT_TEST_FILES),
        Set(CITestPlan.FULL_ONLY_TEST_FILES),
        Set(CITestPlan.MPI_TEST_FILES),
        reduce(
            union,
            (Set(files) for (_, files) in CITestPlan.FULL_AUXILIARY_TESTS);
            init = Set{String}(),
        ),
    )
    disk_units = filter(name -> endswith(name, "_unit.jl"), readdir(@__DIR__))
    @test CITestPlan._validate_disk_unit_test_inventory(disk_units, declared_top)
    @test_throws ErrorException CITestPlan._validate_disk_unit_test_inventory(
        vcat(disk_units, ["unregistered_orphan_unit.jl"]),
        declared_top,
    )
    @test_throws ErrorException CITestPlan._validate_disk_unit_test_inventory(
        filter(!=(first(CITestPlan.STANDALONE_PROBE_UNIT_TEST_FILES)), disk_units),
        declared_top,
    )
end

# Publication tooling belongs only to the shard that renders figures.
function ci_publication_environment_is_scoped(source::AbstractString)
    action = "      - uses: ./.github/actions/publication-environment\n"
    scoped_action = action * "        if: matrix.shard == 'scientific-contracts'\n"
    full_job = match(r"(?ms)^  full-shard:.*?(?=^  [a-z][a-z-]*:|\z)", source)
    return full_job !== nothing &&
           length(findall(action, source)) == 1 &&
           occursin(scoped_action, full_job.match)
end

@testset "publication dependencies are restricted to rendering tests" begin
    ci = read(CI_WORKFLOW, String)
    @test ci_publication_environment_is_scoped(ci)
    condition = "        if: matrix.shard == 'scientific-contracts'\n"
    @test !ci_publication_environment_is_scoped(replace(ci, condition => ""))
    @test !ci_publication_environment_is_scoped(
        replace(ci, condition => "        if: matrix.shard == 'wannier-core'\n"),
    )
    @test !ci_publication_environment_is_scoped(
        ci * "      - uses: ./.github/actions/publication-environment\n",
    )
end

# Match the complete removed YAML environment key, including quoted/flow mappings.
ci_has_legacy_mpi_environment(source) = occursin(r"\bWANNIERNLQG_TEST_MPI[\"']?\s*:", source)

@testset "MPI profile names cannot enable the removed MPI switch" begin
    @test !ci_has_legacy_mpi_environment("WANNIERNLQG_TEST_MPI_PROFILE: ci8")
    @test !ci_has_legacy_mpi_environment("WANNIERNLQG_TEST_MPI_OTHER: 1")
    @test ci_has_legacy_mpi_environment("  WANNIERNLQG_TEST_MPI: '1'")
    @test ci_has_legacy_mpi_environment("  'WANNIERNLQG_TEST_MPI': '1'")
    @test ci_has_legacy_mpi_environment("  \"WANNIERNLQG_TEST_MPI\": '1'")
    @test ci_has_legacy_mpi_environment("env: {WANNIERNLQG_TEST_MPI: '1'}")
end

@testset "branch, PR, manual, and tag workflows have distinct contracts" begin
    ci = read(CI_WORKFLOW, String)
    tag = read(TAG_GATE_WORKFLOW, String)
    @test occursin("pull_request:", ci)
    @test occursin("workflow_dispatch:", ci)
    @test occursin("branches:", ci)
    @test !occursin("tags:", ci)
    @test occursin("cancel-in-progress: \${{ github.event_name != 'workflow_dispatch' }}", ci)
    @test occursin("WANNIERNLQG_TEST_MODE: fast", ci)
    @test occursin("WANNIERNLQG_TEST_MODE: full-shard", ci)
    @test occursin("WANNIERNLQG_TEST_MODE: mpi-only", ci)
    @test !occursin("WANNIERNLQG_TEST_LEVEL", ci)
    @test !ci_has_legacy_mpi_environment(ci)
    @test count("WANNIERNLQG_TEST_MPI_PROFILE:", ci) == 1
    mpi_job = split(split(ci, "\n  mpi-only:\n"; limit = 2)[2], "\n  ci-required:\n"; limit = 2)[1]
    @test occursin("WANNIERNLQG_TEST_MPI_PROFILE: ci8", mpi_job)
    for shard in CITestPlan.full_shard_names()
        @test occursin("- $(shard)", ci)
    end

    @test occursin("tags:", tag)
    @test !occursin("pull_request:", tag)
    @test occursin("actions: read", tag)
    @test occursin("contents: read", tag)
    @test occursin("cancel-in-progress: false", tag)
    @test occursin("check_tag_ci_reuse.py", tag)
    @test occursin("needs: reuse-exact-main-ci", tag)
    @test occursin("generate_release_draft.py", tag)
    @test occursin("contents: write", tag)
end

@testset "tag CI reuse accepts only an exact completed-success main run" begin
    valid_run = ci_fixture_run()
    valid_jobs = ci_fixture_jobs()
    @test tag_gate_succeeds([valid_run], valid_jobs)

    @test !tag_gate_succeeds([ci_fixture_run(; sha = repeat("b", 40))], valid_jobs)
    @test !tag_gate_succeeds(
        [ci_fixture_run(; status = "completed", conclusion = "cancelled")],
        valid_jobs,
    )
    @test !tag_gate_succeeds(
        [valid_run],
        ci_fixture_jobs(; replacement = ("mpi-only", "completed", "cancelled")),
    )
    @test !tag_gate_succeeds(
        [valid_run],
        ci_fixture_jobs(; replacement = ("mpi-only", "completed", "skipped")),
    )
    @test !tag_gate_succeeds(
        [valid_run],
        ci_fixture_jobs(; replacement = ("mpi-only", "completed", "neutral")),
    )
    @test !tag_gate_succeeds([valid_run], ci_fixture_jobs(; drop = "mpi-only"))
    @test !tag_gate_succeeds([valid_run], ci_fixture_jobs(; extra = "unexpected"))
    @test !tag_gate_succeeds([valid_run], valid_jobs; current_run_id = 101)
end

@testset "local suite scheduler preserves failure and resource contracts" begin
    command = `python3 $(joinpath(@__DIR__, "run_tests_unit.py"))`
    @test success(Base.run(ignorestatus(addenv(command, "PYTHONDONTWRITEBYTECODE" => "1"))))
    sharding_cmd = `python3 $(joinpath(@__DIR__, "run_tests_unit.py")) FastShardingTests`
    @test success(Base.run(ignorestatus(addenv(sharding_cmd, "PYTHONDONTWRITEBYTECODE" => "1"))))
end

isdefined(@__MODULE__, :ReadinessGateRunner) ||
    include(joinpath(@__DIR__, "ReadinessGateRunner.jl"))

@testset "readiness pool is bounded and preserves failed gates" begin
    @test ReadinessGateRunner.readiness_jobs(Dict{String, String}()) == 1
    @test ReadinessGateRunner.readiness_jobs(Dict("WANNIERNLQG_READINESS_JOBS" => "2")) == 2
    for invalid in ("0", "3", "", "auto", "1.5")
        @test_throws ErrorException ReadinessGateRunner.readiness_jobs(
            Dict("WANNIERNLQG_READINESS_JOBS" => invalid),
        )
    end
    @test_throws ErrorException ReadinessGateRunner.run_readiness_gates([]; jobs = 3)
    probe = "import time,sys; print(time.monotonic_ns(),flush=True); time.sleep(0.2); print(time.monotonic_ns(),flush=True); sys.exit(int(sys.argv[1]))"
    mktempdir() do directory
        entries = [("gate-$(index)", `python3 -c $(probe) $(index == 2 ? 7 : 0)`) for index in 1:5]
        records =
            ReadinessGateRunner.run_readiness_gates(entries; jobs = 2, output_root = directory)
        @test getproperty.(records, :name) == first.(entries)
        @test getproperty.(records, :exit_code) == [0, 7, 0, 0, 0]
        @test length(unique(getproperty.(records, :log_path))) == 5
        events = Tuple{Int, Int}[]
        for record in records
            times = parse.(Int, split(strip(read(record.log_path, String))))
            @test length(times) == 2
            push!(events, (times[1], 1), (times[2], -1))
        end
        active = 0
        peak = 0
        for (_, change) in sort!(events)
            active += change
            peak = max(peak, active)
        end
        @test active == 0
        @test peak == 2
        @test_throws ErrorException ReadinessGateRunner.run_readiness_gates(
            [entries[1], entries[1]];
            output_root = directory,
        )
        missing = ReadinessGateRunner.run_readiness_gates(
            [("missing", Cmd([joinpath(directory, "missing-executable")])), entries[1]];
            jobs = 1,
            output_root = joinpath(directory, "spawn-failure"),
        )
        @test missing[1].exit_code == -1
        @test missing[2].exit_code == 0
        serial = ReadinessGateRunner.run_readiness_gates(
            entries[[1, 3]];
            jobs = 1,
            output_root = joinpath(directory, "serial"),
        )
        first_times = parse.(Int, split(strip(read(serial[1].log_path, String))))
        second_times = parse.(Int, split(strip(read(serial[2].log_path, String))))
        @test all(record -> record.exit_code == 0, serial)
        @test first_times[2] <= second_times[1]
    end
end

@testset "CI explicit serial GC worker budget" begin
    if get(ENV, "WANNIERNLQG_TEST_SCHEDULER_ACTIVE", "0") == "1"
        @test get(ENV, "JULIA_NUM_GC_THREADS", "") == "1,0"
        @test Threads.ngcthreads() == 1
        @test Int(unsafe_load(cglobal(:jl_n_gcthreads, Cint))) == 0
    end
end
