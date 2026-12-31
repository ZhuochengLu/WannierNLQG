using Test

const MPI_ENVIRONMENT_PROBE = raw"""
using Test, WannierNLQG, MPI
R = WannierNLQG.Runtime
mode = ARGS[1]
@test !MPI.Initialized()
@test fieldnames(R.MPIExecutionContext) == (:has_mpi, :started)
if mode == "disabled"
    # Simulate a cache created when a launcher or explicit opt-in was present.
    R.BUNDLE_MPI_CONTEXT.has_mpi = true
    R.bundle_mpi_initialize()
    @test !R.BUNDLE_MPI_CONTEXT.has_mpi
    @test !MPI.Initialized()
elseif mode == "enabled"
    R.BUNDLE_MPI_CONTEXT.has_mpi = false
    R.bundle_mpi_initialize()
    @test R.BUNDLE_MPI_CONTEXT.has_mpi
    @test R.BUNDLE_MPI_CONTEXT.started
    @test MPI.Initialized()
    R.mpi_context_force_finalize!(R.BUNDLE_MPI_CONTEXT)
    @test MPI.Finalized()
    @test_throws ErrorException R.bundle_mpi_initialize()
elseif mode == "external"
    MPI.Init()
    R.BUNDLE_MPI_CONTEXT.has_mpi = false
    R.bundle_mpi_initialize()
    @test R.BUNDLE_MPI_CONTEXT.has_mpi
    @test !R.BUNDLE_MPI_CONTEXT.started
    R.mpi_context_force_finalize!(R.BUNDLE_MPI_CONTEXT)
    @test !MPI.Finalized()
    MPI.Finalize()
end
println("MPI_ENVIRONMENT_PROBE_PASS ", mode)
"""

# Keep this process free of a Main.MPI import: the first binding is created inside the call.
const MPI_FUNCTION_ENTRY_PROBE = raw"""
using Test, WannierNLQG
const R = WannierNLQG.Runtime
@test !isdefined(Main, :MPI)
@test fieldnames(R.MPIExecutionContext) == (:has_mpi, :started)
function function_entry()
    R.bundle_mpi_initialize()
    @test !R.BUNDLE_MPI_CONTEXT.has_mpi && !R.BUNDLE_MPI_CONTEXT.started
    ENV["WANNIERNLQG_USE_MPI"] = "1"
    R.bundle_mpi_initialize()
    @test R.BUNDLE_MPI_CONTEXT.has_mpi && R.BUNDLE_MPI_CONTEXT.started
    available = R._mpi_shared_window_available()
    expected_available = Base.invokelatest() do
        all(
            name -> isdefined(R.MPI, name),
            (:Win_allocate_shared, :Win_lock, :Win_unlock, :Win_sync, :Win_shared_query),
        )
    end
    @test available === expected_available
    @test !isdefined(Main, :MPI)
    comm = R.bundle_mpi_comm_world()
    @test R.bundle_mpi_comm_rank(comm) == 0 && R.bundle_mpi_comm_size(comm) == 1
    @test R.bundle_mpi_reduce_sum([3.0], 0, comm) == [3.0]
    @test R.bundle_mpi_bcast((value = 7,), 0, comm) == (value = 7,)
    @test R.bundle_mpi_barrier(comm) === nothing
    R.mpi_context_force_finalize!(R.BUNDLE_MPI_CONTEXT)
    @test Base.invokelatest(() -> getproperty(R, :MPI).Finalized())
end
function_entry()
println("MPI_ENVIRONMENT_PROBE_PASS function_entry")
"""

@testset "MPI runtime request and lifecycle are independent of cached flags" begin
    request_names = (
        "WANNIERNLQG_USE_MPI",
        "WANNIERNLQG_CONVENTIONAL_USE_MPI",
        "WANNIERNLQG_CONVENTIONAL_GEOMETRY_USE_MPI",
        "WANNIERNLQG_INJECTION_CURRENT_USE_MPI",
        "WANNIERNLQG_PROJECTOR_USE_MPI",
        "WANNIERNLQG_GEOMETRIC_LOOP_USE_MPI",
    )
    environment = Dict{String, Union{Nothing, String}}(name => "0" for name in request_names)
    for name in (WannierNLQG.Runtime.MPI_RANK_ENV_KEYS..., WannierNLQG.Runtime.MPI_SIZE_ENV_KEYS...)
        environment[name] = nothing
    end
    environment["WANNIERNLQG_BENCHMARK_DEFER_MPI_FINALIZE"] = "0"
    for mode in ("disabled", "enabled", "external", "function_entry")
        environment["WANNIERNLQG_USE_MPI"] = mode in ("disabled", "function_entry") ? "0" : "1"
        probe = mode == "function_entry" ? MPI_FUNCTION_ENTRY_PROBE : MPI_ENVIRONMENT_PROBE
        command = `$(Base.julia_cmd()) --startup-file=no --project=$(ROOT) -e $(probe) $(mode)`
        output = read(addenv(command, environment), String)
        @test occursin("MPI_ENVIRONMENT_PROBE_PASS " * mode, output)
    end
end

@testset "Precompilation ignores outer MPI opt-in and launcher variables" begin
    mktempdir() do directory
        write(
            joinpath(directory, "PrecompileMpiGuardProbe.jl"),
            """
            module PrecompileMpiGuardProbe
            import MPI
            import WannierNLQGResponses
            @assert ccall(:jl_generating_output, Cint, ()) == 1
            const PROBE_CTX = WannierNLQGResponses.Runtime.make_mpi_context("WANNIERNLQG_USE_MPI")
            WannierNLQGResponses.Runtime.bundle_mpi_initialize()
            WannierNLQGResponses.Runtime.mpi_context_initialize!(PROBE_CTX)
            @assert !PROBE_CTX.has_mpi && !PROBE_CTX.started
            @assert !WannierNLQGResponses.Runtime.BUNDLE_MPI_CONTEXT.has_mpi
            @assert !WannierNLQGResponses.Runtime.BUNDLE_MPI_CONTEXT.started
            @assert !MPI.Initialized()
            end
            """,
        )
        temp_depot = joinpath(directory, "depot")
        mkpath(temp_depot)
        sep = Sys.iswindows() ? ";" : ":"
        load_entries = String[directory]
        for entry in Base.load_path()
            push!(load_entries, isfile(entry) ? dirname(entry) : entry)
        end
        child_env = Dict{String, Union{Nothing, String}}(
            "JULIA_DEPOT_PATH" => join((temp_depot, Base.DEPOT_PATH...), sep),
            "JULIA_LOAD_PATH" => join(unique(load_entries), sep),
            "JULIA_PROJECT" => nothing,
            "JULIA_PKG_PRECOMPILE_AUTO" => "0",
            "WANNIERNLQG_USE_MPI" => "1",
            "OMPI_COMM_WORLD_RANK" => "0",
            "OMPI_COMM_WORLD_SIZE" => "2",
            "OPENBLAS_NUM_THREADS" => "1",
            "OMP_NUM_THREADS" => "1",
        )
        probe_script =
            "using PrecompileMpiGuardProbe, MPI; " *
            "@assert !MPI.Initialized(); " *
            "println(\"PRECOMPILE_MPI_GUARD_PASS\")"
        cmd = addenv(`$(Base.julia_cmd()) --startup-file=no -e $(probe_script)`, child_env)
        buf = IOBuffer()
        errbuf = IOBuffer()
        proc = Base.run(pipeline(ignorestatus(cmd); stdout = buf, stderr = errbuf))
        stdout_text = String(take!(buf))
        stderr_text = String(take!(errbuf))
        @test success(proc)
        @test occursin("PRECOMPILE_MPI_GUARD_PASS", stdout_text)
        @test !occursin("Evaluation into the closed module", stderr_text)
        compiled_root = joinpath(temp_depot, "compiled")
        @test isdir(compiled_root) && any(
            endswith(name, ".ji") for (_, _, files) in walkdir(compiled_root) for name in files
        )
    end
end
