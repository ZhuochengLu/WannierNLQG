using Test
using HDF5
using JSON3
using WannierNLQG
import WannierNLQGBase
import WannierNLQGResponses

@testset "Precompile contract guards" begin
    repo_root = normpath(joinpath(@__DIR__, ".."))

    @testset "Shared mmap precompile mock matches real HDF5.readmmap concrete types" begin
        fixture_dir = joinpath(repo_root, "examples", "fixtures", "synthetic_runtime")
        h5_path = joinpath(fixture_dir, "synthetic_operators.h5")
        @test isfile(h5_path)

        BaseCore = WannierNLQGBase.Core
        BaseIO = WannierNLQGBase.IO
        RespRT = WannierNLQGResponses.Runtime

        requested = Dict{BaseCore.RealSpaceOperatorKind, Vector{NTuple{2, Int8}}}(
            BaseCore.REAL_SPACE_HAMILTONIAN => [(Int8(0), Int8(0))],
            BaseCore.REAL_SPACE_POSITION => [(Int8(a), Int8(0)) for a in 1:3],
            BaseCore.REAL_SPACE_SPIN => [(Int8(a), Int8(0)) for a in 1:3],
            BaseCore.REAL_SPACE_SPIN_TIMES_HAMILTONIAN => [(Int8(a), Int8(0)) for a in 1:3],
            BaseCore.REAL_SPACE_SPIN_TIMES_POSITION =>
                [(Int8(a), Int8(b)) for a in 1:3 for b in 1:3],
            BaseCore.REAL_SPACE_SPIN_TIMES_HAMILTONIAN_POSITION =>
                [(Int8(a), Int8(b)) for a in 1:3 for b in 1:3],
            BaseCore.REAL_SPACE_DERIVATIVE_OVERLAP_TENSOR =>
                [(Int8(a), Int8(b)) for a in 1:3 for b in 1:3],
        )

        real_load = BaseIO.read_operator_bundle_components(h5_path, requested; prefer_mmap = true)
        @test real_load.read_mode == :mmap
        @test real_load.payload_owner isa
              Base.ReinterpretArray{ComplexF64, 1, UInt8, Vector{UInt8}, false}

        mock_tb = BaseIO.read_wannier_tb(joinpath(fixture_dir, "synthetic_tb.dat"))
        mock_load = WannierNLQGBase._precompile_packed_mmap_components(
            mock_tb,
            joinpath(fixture_dir, "mock_precompile.h5"),
        )
        @test mock_load.read_mode == :mmap
        @test typeof(real_load.payload_owner) === typeof(mock_load.payload_owner)

        for (kind, pairs) in requested
            first_pair = first(pairs)
            real_arr = real_load.components[kind][first_pair]
            mock_arr = mock_load.components[kind][first_pair]
            @test real_arr isa Base.ReshapedArray
            @test mock_arr isa Base.ReshapedArray
            @test typeof(real_arr) === typeof(mock_arr)
        end

        mktempdir() do out_dir
            cfg = TaskConfig(
                model = ModelInput(
                    real_space_operator_bundle_file = h5_path,
                    real_space_replica_policy = "input",
                    wannier_center_convention = "Convention_II",
                ),
                sampling = BZMesh(k_mesh = (1, 1, 1), spatial_dimension = 3),
                tasks = [
                    TaskSpec(
                        id = "shc_guard",
                        quantity = "SHC",
                        physics = SpinHallParameters(fermi_energies = [0.0], temperature = 0.0),
                        observable = FullTensor(),
                    ),
                    TaskSpec(
                        id = "sc_proj_guard",
                        quantity = "SC",
                        method = "Projector",
                        physics = OpticalParameters(
                            photon_energies = [1.0],
                            fermi_energy = 0.0,
                            temperature = 0.0,
                        ),
                        observable = FullTensor(),
                    ),
                ],
                execution = ExecutionOptions(fourier_backend = "direct"),
                output = OutputOptions(
                    output_root = out_dir,
                    system_name = "guard_mmap_types",
                    progress_enabled = false,
                ),
            )
            configs = RespRT.compile_task_configs(cfg)
            identities = RespRT.validate_config.(configs)
            contexts = [RespRT.prepare_run_context(c, s) for (c, s) in zip(configs, identities)]
            ctx = RespRT.context_with_demand(contexts, RespRT.combined_operator_demand(contexts))

            prepared_real = RespRT._prepare_hdf5_component_load(real_load, ctx, first(configs))
            prepared_mock = RespRT._prepare_hdf5_component_load(mock_load, ctx, first(configs))
            real_sources = RespRT._runtime_sources_from_component_load(prepared_real, ctx)
            mock_sources = RespRT._runtime_sources_from_component_load(prepared_mock, ctx)

            @test typeof(real_sources.model) === typeof(mock_sources.model)
            @test typeof(real_sources.model.hamiltonian_r) ===
                  typeof(mock_sources.model.hamiltonian_r)
            @test typeof(real_sources.model.position_r) === typeof(mock_sources.model.position_r)
            @test typeof(real_sources.spin) === typeof(mock_sources.spin)
            @test typeof(real_sources.spin_velocity) === typeof(mock_sources.spin_velocity)
            @test typeof(real_sources.derivative_overlap) ===
                  typeof(mock_sources.derivative_overlap)
        end
    end

    @testset "Public examples/tasks inventory cardinality and layout" begin
        tasks_root = joinpath(repo_root, "examples", "tasks")
        @test isdir(tasks_root)

        disk_examples = String[]
        for (dir, _, files) in walkdir(tasks_root)
            for name in files
                endswith(name, ".jl") || continue
                push!(disk_examples, replace(relpath(joinpath(dir, name), tasks_root), '\\' => '/'))
            end
        end
        sort!(disk_examples)
        @test length(disk_examples) >= 67
        @test length(disk_examples) == length(unique(disk_examples))
        allowed_prefixes = Set(["band", "integral", "kslice"])
        for ex in disk_examples
            @test first(split(ex, '/'; limit = 2)) in allowed_prefixes
        end
    end

    @testset "Precompile workload preference gate and retired stub cleanup" begin
        retired_stubs = (
            "RepresentativeExecutionWorkloads.jl",
            "RepresentativeNativeWorkloads.jl",
            "RepresentativeSetupSerializationWorkload.jl",
            "RepresentativeStaticHallAndMultipoleWorkloads.jl",
            "RepresentativeSymmetryProjectionWorkload.jl",
        )
        for name in retired_stubs
            @test !ispath(joinpath(repo_root, "src", "FirstUse", name))
        end
        for kept in (
            "RepresentativePublicWorkloads.jl",
            "RepresentativeOperatorConfigs.jl",
            "TinyVASPNativeInputs.jl",
        )
            @test isfile(joinpath(repo_root, "src", "FirstUse", kept))
        end

        @test WannierNLQGBase._base_precompile_workload_enabled() === true

        mktempdir() do pref_dir
            write(
                joinpath(pref_dir, "Project.toml"),
                """name = "PrecompilePrefGuardEnv"
[deps]
PrecompileTools = "aea7be01-6a6a-4083-8856-8a6e6704d82a"
""",
            )
            write(
                joinpath(pref_dir, "LocalPreferences.toml"),
                """[PrecompileTools]
precompile_workloads = false
""",
            )
            saved_load_path = copy(LOAD_PATH)
            try
                pushfirst!(LOAD_PATH, pref_dir)
                @test WannierNLQGBase._base_precompile_workload_enabled() === false
            finally
                empty!(LOAD_PATH)
                append!(LOAD_PATH, saved_load_path)
            end
        end
        @test WannierNLQGBase._base_precompile_workload_enabled() === true
    end

    @testset "Inferred-tagging hook version gate and safe symbol probe" begin
        @test WannierNLQGBase._precompile_with_inferred_tagging(() -> :ok) === :ok
        has_hooks = WannierNLQGBase._has_inferred_tagging_hooks()
        @test has_hooks isa Bool
        enable_ptr, disable_ptr = WannierNLQGBase._inferred_tagging_hook_ptrs()
        if VERSION >= v"1.13.0-DEV"
            @test has_hooks === true
            @test enable_ptr != C_NULL
            @test disable_ptr != C_NULL
        elseif VERSION < v"1.12.0-DEV"
            @test has_hooks === false
            @test enable_ptr == C_NULL
            @test disable_ptr == C_NULL
        end
    end

    function _active_guard_project(default_root::AbstractString)
        ci_project = strip(get(ENV, "WANNIERNLQG_CI_PROJECT", ""))
        if !isempty(ci_project) && isfile(joinpath(ci_project, "Project.toml"))
            return ci_project
        end
        active = Base.active_project()
        if active !== nothing
            active_dir = dirname(active)
            if isfile(joinpath(active_dir, "Project.toml"))
                return active_dir
            end
        end
        return default_root
    end

    function _run_guard_probe(
        project::AbstractString,
        probe_code::AbstractString;
        label::AbstractString,
    )
        cmd = `$(Base.julia_cmd()) --startup-file=no --project=$(project) -e $(probe_code)`
        out = IOBuffer()
        err = IOBuffer()
        proc = Base.run(pipeline(ignorestatus(cmd); stdout = out, stderr = err))
        if !success(proc)
            println(
                stderr,
                "[precompile-guard-probe:fail] label=$(label) exit=$(proc.exitcode) project=$(project)",
            )
            out_str = String(take!(out))
            err_str = String(take!(err))
            isempty(out_str) || println(stderr, "--- child stdout ---\n", out_str)
            isempty(err_str) || println(stderr, "--- child stderr ---\n", err_str)
            flush(stderr)
            return false
        end
        return true
    end

    @testset "Lazy HDF5 precompile extensions zero eager load and automatic activation" begin
        probe = raw"""
        using WannierNLQG
        for name in (
            "HDF5",
            "JSON3",
            "WannierNLQGWannier",
            "WannierNLQGOperatorBundlePrecompileExt",
            "WannierNLQGOperatorBundleWsvecPrecompileExt",
        )
            @assert !any(p.name == name for p in keys(Base.loaded_modules)) "Unexpected eager load: $(name)"
        end
        for ext_sym in (
            :WannierNLQGOperatorBundlePrecompileExt,
            :WannierNLQGOperatorBundleWsvecPrecompileExt,
        )
            @assert Base.get_extension(WannierNLQG, ext_sym) === nothing "Extension loaded eagerly: $(ext_sym)"
        end
        invalidations = ccall(:jl_debug_method_invalidation, Any, (Cint,), 1)
        WannierNLQG.IO._load_operator_bundle_extension!()
        ccall(:jl_debug_method_invalidation, Any, (Cint,), 0)
        for ext_sym in (
            :WannierNLQGOperatorBundlePrecompileExt,
            :WannierNLQGOperatorBundleWsvecPrecompileExt,
        )
            @assert Base.get_extension(WannierNLQG, ext_sym) !== nothing "Extension failed to auto-activate: $(ext_sym)"
        end
        wn_triggers = [
            string(x) for x in invalidations if
            x isa Method && occursin("WannierNLQG", string(x.module))
        ]
        @assert isempty(wn_triggers) "Lazy HDF5 extension activation had WannierNLQG trigger methods: $(first(wn_triggers, min(length(wn_triggers), 5)))"
        if VERSION >= v"1.12.0-DEV"
            wn_inv = [
                string(x) for x in invalidations if
                x isa Core.MethodInstance && occursin("WannierNLQG", string(x))
            ]
            @assert isempty(wn_inv) "Lazy HDF5 extension activation invalidated WannierNLQG methods: $(first(wn_inv, min(length(wn_inv), 5)))"
        end
        """
        @test _run_guard_probe(
            _active_guard_project(repo_root),
            probe;
            label = "lazy_hdf5_extensions",
        )
    end

    @testset "4-trigger Wannierization and Symmetrization extensions remain Spglib-isolated" begin
        for (label, loader_expr, expected_ext) in (
            (
                "symmetrization",
                "WannierNLQG.Symmetrization._load_symmetrization_extension!()",
                :WannierNLQGSymmetrizationExt,
            ),
            (
                "wannierization",
                "WannierNLQG.Wannierization._load_wannierization_extension!()",
                :WannierNLQGWannierizationExt,
            ),
        )
            probe = """
            using WannierNLQG
            ext, _ = $(loader_expr)
            @assert nameof(ext) === $(QuoteNode(expected_ext)) "Unexpected extension: \$(nameof(ext))"
            @assert !any(p.name == "Spglib" for p in keys(Base.loaded_modules)) "$(label) activation loaded Spglib"
            @assert Base.get_extension(WannierNLQG, :WannierNLQGSymmetryFoundationExt) === nothing "$(label) activation loaded WannierNLQGSymmetryFoundationExt"
            @assert Base.get_extension(WannierNLQG, :WannierNLQGWannierizationPrecompileExt) === nothing "$(label) activation loaded WannierNLQGWannierizationPrecompileExt"
            pkg_id = Base.PkgId(ext)
            checked_ji = String[]
            origin = get(Base.pkgorigins, pkg_id, nothing)
            if origin !== nothing && hasproperty(origin, :cachepath)
                cp = getproperty(origin, :cachepath)
                if cp isa AbstractString && isfile(cp)
                    push!(checked_ji, String(cp))
                end
            end
            for cp in Base.find_all_in_cache_path(pkg_id)
                isfile(cp) && !(cp in checked_ji) && push!(checked_ji, String(cp))
            end
            for ji_path in checked_ji
                hdr = Base.parse_cache_header(ji_path)
                @assert !occursin("Spglib", string(hdr)) "Compiled cache \$(ji_path) for \$(pkg_id.name) recorded Spglib dependency"
            end
            """
            @test _run_guard_probe(
                _active_guard_project(repo_root),
                probe;
                label = "spglib_isolation_$(label)",
            )
        end
    end
end
