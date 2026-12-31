using Test

# Custom unit phases belong to registered targeted probes, never a complete suite.
let
    for key in (
        "WANNIERNLQG_SELECTION_TEST_PHASE",
        "WANNIERNLQG_PARAMETER_TEST_PHASE",
        "WANNIERNLQG_JERK_TEST_PHASE",
    )
        isempty(get(ENV, key, "all")) && delete!(ENV, key)
        get(ENV, key, "all") == "all" || error(
            "$key selects targeted unit phases; use the registered targeted adapter instead of a complete suite",
        )
    end
end

const TEST_SUITE_STARTED_NS = time_ns()
using WannierNLQG

# Establish native BLAS state in this actual test process, including cached loads.
import LinearAlgebra
const TEST_BLAS_THREADS_BEFORE = LinearAlgebra.BLAS.get_num_threads()
LinearAlgebra.BLAS.set_num_threads(1)

# Record only declared runtime fields and reject an unexpected BLAS thread state.
function record_test_linear_algebra_state(context)
    blas_threads = LinearAlgebra.BLAS.get_num_threads()
    blas_threads == 1 || error("Package tests require one native BLAS thread")
    println(
        "WANNIERNLQG_TEST_LINEAR_ALGEBRA ",
        (;
            context,
            initial_blas_threads = TEST_BLAS_THREADS_BEFORE,
            blas_threads,
            blas_config = string(LinearAlgebra.BLAS.get_config()),
            julia_version = string(VERSION),
            kernel = string(Sys.KERNEL),
            architecture = string(Sys.ARCH),
            julia_threads = Threads.nthreads(),
        ),
    )
    return nothing
end
record_test_linear_algebra_state("suite-start")

# Python analysis helpers must not leave bytecode in the release tree while the
# release-whitelist gate runs.
ENV["PYTHONDONTWRITEBYTECODE"] = "1"

const ROOT = normpath(joinpath(@__DIR__, ".."))
const SCRIPT_DIR = joinpath(ROOT, "scripts")
const TEST_MODEL_FILE =
    joinpath(ROOT, "examples", "fixtures", "synthetic_runtime", "synthetic_tb.dat")

include(joinpath(SCRIPT_DIR, "ValidationPolicy.jl"))
include(joinpath(SCRIPT_DIR, "FormatterPaths.jl"))
include(joinpath(@__DIR__, "CITestPlan.jl"))
include(joinpath(@__DIR__, "ReadinessGateRunner.jl"))
const READINESS_JOBS = ReadinessGateRunner.readiness_jobs()
using .ValidationPolicy
import .CITestPlan

CITestPlan.validate_ci_test_plan()
const TEST_SELECTION = CITestPlan.resolve_test_selection()
const RUN_FAST_TESTS = TEST_SELECTION.mode == "fast"
const RUN_FULL_SHARD = TEST_SELECTION.mode == "full-shard"
const RUN_MPI_TESTS = TEST_SELECTION.mode == "mpi-only"
const RUN_FAST_READINESS =
    RUN_FAST_TESTS &&
    (TEST_SELECTION.shard === nothing || TEST_SELECTION.shard == CITestPlan.FAST_READINESS_SHARD)
const MPI_APPLICATION = get(ENV, "WANNIERNLQG_MPI_APPLICATION", "")
isempty(MPI_APPLICATION) ||
    (
        MPI_APPLICATION == "nonorthogonal-adaptive" &&
        RUN_MPI_TESTS &&
        get(ENV, "WANNIERNLQG_TEST_MPI_PROFILE", "") == "bounded11"
    ) ||
    error("unsupported or misplaced MPI application selection")
const TEST_COMPLETION_MODE = isempty(MPI_APPLICATION) ? TEST_SELECTION.mode : "mpi-application"
const MPI_EXECUTABLE = if RUN_MPI_TESTS
    @eval import MPI
    MPI.mpiexec()
else
    nothing
end

const FAST_INVENTORY_COUNT = if RUN_FAST_TESTS
    if TEST_SELECTION.shard === nothing
        length(CITestPlan.FAST_TEST_FILES)
    else
        length(CITestPlan.fast_shard_files(something(TEST_SELECTION.shard)))
    end
else
    0
end

println(
    "[test-suite] mode=$(TEST_SELECTION.mode) " *
    "shard=$(something(TEST_SELECTION.shard, "none")) " *
    "fixture=examples/fixtures/synthetic_runtime",
)
println(
    "[test-suite:inventory] fast=$(FAST_INVENTORY_COUNT) " *
    "full=$(RUN_FULL_SHARD ? length(CITestPlan.full_shard_files(something(TEST_SELECTION.shard))) : 0) " *
    "mpi=$(RUN_MPI_TESTS ? length(CITestPlan.MPI_GATE_NAMES) + length(CITestPlan.MPI_TEST_FILES) : 0)",
)

function script_cmd(script::AbstractString)
    project = script == "check_format.jl" ? joinpath(ROOT, "test") : ROOT
    return `$(Base.julia_cmd()) --project=$(project) $(joinpath(SCRIPT_DIR, script))`
end

function run_gate(name::AbstractString, command::Cmd; env = Pair{String, String}[])
    cmd = isempty(env) ? command : addenv(command, Dict(env))
    started_ns = time_ns()
    println("[gate:start] name=$(name)")
    flush(stdout)
    flush(stderr)
    process = Base.run(ignorestatus(cmd))
    elapsed_s = (time_ns() - started_ns) / 1.0e9
    if success(process)
        println("[gate:pass] name=$(name) elapsed_s=$(round(elapsed_s; digits = 3))")
    else
        println(
            stderr,
            "[gate:fail] name=$(name) exit_code=$(process.exitcode) " *
            "elapsed_s=$(round(elapsed_s; digits = 3))",
        )
    end
    flush(stdout)
    flush(stderr)
    return success(process)
end

script_succeeds(script::AbstractString; env = Pair{String, String}[]) =
    run_gate(script, script_cmd(script); env)

function format_succeeds()
    started_ns = time_ns()
    println("[gate:start] name=JuliaFormatter")
    flush(stdout)
    @eval import JuliaFormatter
    ok = Base.invokelatest() do
        all(path -> JuliaFormatter.format(path; overwrite = false, verbose = false), formatter_paths())
    end
    elapsed_s = (time_ns() - started_ns) / 1.0e9
    status = ok ? "pass" : "fail"
    stream = ok ? stdout : stderr
    println(
        stream,
        "[gate:$(status)] name=JuliaFormatter elapsed_s=$(round(elapsed_s; digits = 3))",
    )
    return ok
end

function run_fast_readiness_gates()
    @testset "fast readiness gates" begin
        @test format_succeeds()
        entries = [(script, script_cmd(script)) for script in FAST_READINESS_SCRIPTS]
        output_root = get(ENV, "WANNIERNLQG_TEST_OUTPUT_ROOT", "")
        isempty(output_root) && (output_root = mktempdir())
        records =
            ReadinessGateRunner.run_readiness_gates(entries; jobs = READINESS_JOBS, output_root)
        for record in records
            if record.exit_code != 0
                println("[gate:failure-log] name=$(record.name) log=$(record.log_path)")
                print(read(record.log_path, String))
                flush(stdout)
            end
            @testset "$(record.name)" begin
                @test record.exit_code == 0
            end
        end
    end
    return nothing
end

function include_test_file(name::AbstractString)
    path = joinpath(@__DIR__, name)
    isfile(path) || error("registered test file is missing: $(path)")
    name == "photon_drag_blas_unit.jl" &&
        record_test_linear_algebra_state("before-photon-drag-strict-panels")
    started_ns = time_ns()
    println("[test-file:start] name=$(name)")
    flush(stdout)
    try
        result = include(path)
        elapsed_s = (time_ns() - started_ns) / 1.0e9
        println("[test-file:complete] name=$(name) elapsed_s=$(round(elapsed_s; digits = 3))")
        flush(stdout)
        return result
    catch
        elapsed_s = (time_ns() - started_ns) / 1.0e9
        println(stderr, "[test-file:fail] name=$(name) elapsed_s=$(round(elapsed_s; digits = 3))")
        flush(stderr)
        rethrow()
    end
end

# Shared in-memory helpers used across Fast, Full, and sharded Fast units.
include_test_file("OperatorBundleTestSupport.jl")
include_test_file("WannierizationFixtureSupport.jl")
include_test_file("ResponseTestSupport.jl")
include_test_file("SpectralResponseTestSupport.jl")
include_test_file("DocumentedExampleTestSupport.jl")

if RUN_FAST_TESTS
    if TEST_SELECTION.shard === nothing
        foreach(include_test_file, CITestPlan.FAST_TEST_FILES)
        foreach(include_test_file, CITestPlan.CI_CONTRACT_TEST_FILES)
        run_fast_readiness_gates()
    elseif TEST_SELECTION.shard == CITestPlan.FAST_READINESS_SHARD
        foreach(include_test_file, CITestPlan.CI_CONTRACT_TEST_FILES)
        run_fast_readiness_gates()
    else
        foreach(include_test_file, CITestPlan.fast_shard_files(something(TEST_SELECTION.shard)))
    end
end

if RUN_FULL_SHARD
    shard = something(TEST_SELECTION.shard)
    foreach(include_test_file, CITestPlan.full_shard_files(shard))
    foreach(include_test_file, CITestPlan.full_shard_auxiliary_files(shard))
    if shard == CITestPlan.FULL_VISUALIZATION_SHARD && isdir(joinpath(@__DIR__, "visualization"))
        include_test_file(joinpath("visualization", "runtests.jl"))
    end
    if shard == CITestPlan.FULL_NUMERICAL_SCRIPTS_SHARD
        @testset "full numerical scripts" begin
            serial_env = [
                "OMP_NUM_THREADS" => "1",
                "MKL_NUM_THREADS" => "1",
                "OPENBLAS_NUM_THREADS" => "1",
                "VECLIB_MAXIMUM_THREADS" => "1",
            ]
            for script in FULL_READINESS_SCRIPTS
                @test script_succeeds(script; env = serial_env)
            end
            for script in FULL_NUMERICAL_SCRIPTS
                @test script_succeeds(script)
            end
        end
    end
end

if RUN_MPI_TESTS && isempty(MPI_APPLICATION)
    mpi_env = [
        "WANNIERNLQG_USE_MPI" => "1",
        "JULIA_NUM_THREADS" => "1",
        "OMP_NUM_THREADS" => "1",
        "MKL_NUM_THREADS" => "1",
        "OPENBLAS_NUM_THREADS" => "1",
        "VECLIB_MAXIMUM_THREADS" => "1",
        # Each child is launched with --project=ROOT. Do not override its load
        # path with the separate test environment: mixed root/test MPI ABI
        # packages can pair an OpenMPI launcher with a PMI client.
    ]
    mpi_cmd =
        `$(MPI_EXECUTABLE) -n 2 $(Base.julia_cmd()) --startup-file=no --threads=1 --project=$(ROOT) $(joinpath(SCRIPT_DIR, "check_mpi_smoke.jl"))`
    capture_output = get(ENV, "WANNIERNLQG_MPI_ADMISSION_CAPTURE", "")
    if !isempty(capture_output)
        include(joinpath(@__DIR__, "MPIAdmissionCapture.jl"))
        capture_mpi_admission(mpi_cmd, mpi_env, capture_output)
        println("MPI_ADMISSION_CAPTURE_ONLY_NO_MPI_COMPUTATION")
        # This is a preflight receipt, never a smoke or Full completion marker.
        exit(78) # expected preflight-only terminal; cannot make a Full selection PASS
    end
    @testset "two-rank MPI smoke" begin
        @test run_gate("two-rank MPI smoke", mpi_cmd; env = mpi_env)
    end

    response_script = joinpath(SCRIPT_DIR, "check_response_symmetry_mpi.jl")
    @testset "response symmetry MPI determinism" begin
        # One caller-owned local fixture survives both child processes. Numerical
        # outputs stay in the declared suite output root; source guards stay strict.
        mktempdir() do fixture_root
            fixture_env = [mpi_env; "WANNIERNLQG_RESPONSE_MPI_FIXTURE_ROOT" => fixture_root]
            @test run_gate(
                "response symmetry MPI size 1",
                `$(Base.julia_cmd()) --startup-file=no --threads=1 --project=$(ROOT) $(response_script) 1`;
                env = fixture_env,
            )
            @test run_gate(
                "response symmetry MPI size 2",
                `$(MPI_EXECUTABLE) -n 2 $(Base.julia_cmd()) --startup-file=no --threads=1 --project=$(ROOT) $(response_script) 2`;
                env = fixture_env,
            )
        end
    end

    foreach(include_test_file, CITestPlan.MPI_TEST_FILES)
end

if !isempty(MPI_APPLICATION)
    include_test_file("nonorthogonal_adaptive_mpi_unit.jl")
    println("[mpi-application:complete] application=$(MPI_APPLICATION)")
    flush(stdout)
end

println(
    "[test-suite:complete] mode=$(TEST_COMPLETION_MODE) " *
    "shard=$(something(TEST_SELECTION.shard, "none")) " *
    "elapsed_s=$(round((time_ns() - TEST_SUITE_STARTED_NS) / 1.0e9; digits = 3))",
)
flush(stdout)
