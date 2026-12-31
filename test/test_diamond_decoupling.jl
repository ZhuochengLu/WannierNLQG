using Test

# Each new process observes package activation without contamination by earlier imports.
function diamond_process(project, source)
    command = `$(Base.julia_cmd()) --startup-file=no --project=$project -e $source`
    out = IOBuffer()
    err = IOBuffer()
    process = Base.run(pipeline(ignorestatus(command); stdout = out, stderr = err))
    if !success(process)
        println(stderr, "[diamond_process:fail] exit=$(process.exitcode) project=$(project)")
        out_str = String(take!(out))
        err_str = String(take!(err))
        isempty(out_str) || println(stderr, "--- child stdout ---\n", out_str)
        isempty(err_str) || println(stderr, "--- child stderr ---\n", err_str)
        flush(stderr)
        return false
    end
    return true
end

function diamond_root_project(default_root::AbstractString)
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

@testset "A2 independent package loading" begin
    root = dirname(@__DIR__)
    @test diamond_process(
        joinpath(root, "lib", "WannierNLQGBase"),
        raw"""
    using WannierNLQGBase
    forbidden = ("WannierNLQG", "WannierNLQGWannier", "WannierNLQGResponses", "ForwardDiff", "HCubature", "Spglib", "Brillouin", "FFTW", "HDF5", "JSON3", "MPI", "EzXML")
    @assert !any(p.name in forbidden for p in keys(Base.loaded_modules))
    @assert all(name -> !isdefined(WannierNLQGBase, name), (:Responses, :MatrixElements, :Runtime))
""",
    )
    @test diamond_process(
        joinpath(root, "lib", "WannierNLQGWannier"),
        raw"""
    using WannierNLQGWannier
    forbidden = ("WannierNLQG", "WannierNLQGResponses", "FFTW", "MPI", "EzXML", "ForwardDiff", "HCubature", "Spglib", "Brillouin")
    @assert !any(p.name in forbidden for p in keys(Base.loaded_modules))
    @assert !WannierNLQGWannier._fast_mpi_initialized()
    @assert !isdefined(WannierNLQGWannier, :Responses)
""",
    )
    @test diamond_process(
        joinpath(root, "lib", "WannierNLQGResponses"),
        raw"""
    using WannierNLQGResponses
    r = WannierNLQGResponses.Runtime
    forbidden = ("WannierNLQG", "WannierNLQGWannier", "Spglib", "EzXML", "Brillouin", "HDF5", "JSON3")
    @assert !any(p.name in forbidden for p in keys(Base.loaded_modules))
    @assert r._PRODUCER_PACKAGE[] === WannierNLQGResponses
    @assert r._WORKFLOW_INPUT_RESOLVER[] === nothing
    @assert r._WORKFLOW_TEMPLATE_WRITER[] === nothing
    for workflow in ("wannierization", "symmetrization", "mesh_screening")
        try
            r.resolve_task_input(Dict("workflow" => workflow))
            error("standalone workflow was accepted")
        catch exception
            @assert exception isa ArgumentError
            @assert exception.msg == "workflow inputs require top-level WannierNLQG"
        end
        try
            r.write_task_input_template("unused.toml"; workflow)
            error("standalone workflow template was accepted")
        catch exception
            @assert exception isa ArgumentError
            @assert exception.msg == "workflow template '$(workflow)' requires top-level WannierNLQG"
        end
    end
""",
    )
    @test diamond_process(
        diamond_root_project(root),
        raw"""
    using WannierNLQG
    import WannierNLQGResponses
    @assert WannierNLQG.MatrixElements === WannierNLQGResponses.MatrixElements
    @assert WannierNLQG.Responses === WannierNLQGResponses.Responses
    @assert WannierNLQGResponses.Runtime._PRODUCER_PACKAGE[] === WannierNLQG
    @assert WannierNLQGResponses.Runtime._WORKFLOW_INPUT_RESOLVER[] === WannierNLQG.Runtime.resolve_workflow_input
    @assert WannierNLQGResponses.Runtime._WORKFLOW_TEMPLATE_WRITER[] === WannierNLQG.Runtime.write_workflow_input_template
    forbidden = ("WannierNLQGWannier", "HDF5", "JSON3", "EzXML", "Spglib", "Brillouin", "WannierNLQGWannierizationExt")
    @assert !any(p.name in forbidden for p in keys(Base.loaded_modules))
    @assert getfield(WannierNLQG.SymmetryFoundation, :_SYMMETRY_FOUNDATION_EXT_HOST)[] === WannierNLQG
    for ext_name in (
        "WannierNLQGOperatorBundlePrecompileExt",
        "WannierNLQGOperatorBundleWsvecPrecompileExt",
    )
        @assert !any(p.name == ext_name for p in keys(Base.loaded_modules))
        @assert Base.get_extension(WannierNLQG, Symbol(ext_name)) === nothing
    end
""",
    )
end

using WannierNLQG
using WannierNLQGBase
using WannierNLQGWannier
import WannierNLQGResponses
using LinearAlgebra, DelimitedFiles

# Compare bytes, including signed zeros, rather than a tolerance-based norm.
diamond_same_bytes(left, right) = reinterpret(UInt8, vec(left)) == reinterpret(UInt8, vec(right))

@testset "A2 shared identity and exact facade result" begin
    for name in (:Core, :IO, :SymmetryFoundation, :WannierProjection)
        @test getproperty(WannierNLQG, name) === getproperty(WannierNLQGBase, name)
        @test getproperty(WannierNLQGWannier, name) === getproperty(WannierNLQGBase, name)
        @test getproperty(WannierNLQGResponses, name) === getproperty(WannierNLQGBase, name)
    end
    @test setdiff(names(WannierNLQGResponses), [:WannierNLQGResponses]) ==
          setdiff(names(WannierNLQG), [:WannierNLQG])
    @test WannierNLQG.Wannierization.WannierizationStatus ===
          WannierNLQGBase.WannierContracts.WannierizationStatus
    mktempdir() do directory
        win, eig, mmn, amn =
            (joinpath(directory, "one." * suffix) for suffix in ("win", "eig", "mmn", "amn"))
        write(
            win,
            "num_bands = 1\nnum_wann = 1\nmp_grid = 1 1 1\nnum_iter = 0\ndis_num_iter = 0\nbegin unit_cell_cart\nangstrom\n3 0 0\n0 3 0\n0 0 3\nend unit_cell_cart\nbegin kpoints\n0 0 0\nend kpoints\n",
        )
        write(eig, "1 1 2.0\n")
        write(amn, "one orbital\n1 1 1\n1 1 1 1.0 0.0\n")
        open(mmn, "w") do stream
            println(stream, "periodic identity\n1 1 6")
            for shift in ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1))
                println(stream, "1 1 ", join(shift, ' '), "\n1.0 0.0")
            end
        end
        paths = (; win_file = win, eig_file = eig, mmn_file = mmn, amn_file = amn)
        standalone = WannierNLQGWannier.construct_wannier_functions_fast(;
            paths...,
            output_dir = joinpath(directory, "standalone"),
        )
        facade = WannierNLQG.Wannierization.construct_wannier_functions_fast(;
            paths...,
            output_dir = joinpath(directory, "facade"),
        )
        for name in (:v_matrix, :centers, :spreads, :r_vectors, :hamiltonian_r, :position_r)
            @test diamond_same_bytes(getproperty(standalone, name), getproperty(facade, name))
        end
        @test standalone.status === facade.status
        @test standalone.stop == facade.stop
        @test diamond_process(
            diamond_root_project(dirname(@__DIR__)),
            """
            using WannierNLQG
            WannierNLQG.Wannierization.construct_wannier_functions_fast(
                win_file = $(repr(win)),
                eig_file = $(repr(eig)),
                mmn_file = $(repr(mmn)),
                amn_file = $(repr(amn)),
                output_dir = $(repr(joinpath(directory, "fresh_facade"))),
            )
            import WannierNLQGWannier
            @assert Base.get_extension(WannierNLQG, :WannierNLQGWannierizationExt) === nothing
            @assert !WannierNLQGWannier._fast_mpi_initialized()
            """,
        )
        extension = Base.get_extension(WannierNLQGBase, :WannierNLQGBaseOperatorBundleExt)
        @test extension !== nothing
        @test which(
            WannierNLQGBase.IO._ext_write_real_space_operator_bundle,
            (
                String,
                Matrix{Float64},
                Vector{Int},
                Dict{
                    WannierNLQGBase.Core.RealSpaceOperatorKind,
                    WannierNLQGBase.Core.RealSpaceOperator,
                },
            ),
        ).module === extension
        loaded = WannierNLQGBase.IO.read_real_space_operator_bundle(standalone.model_h5_path)
        @test diamond_same_bytes(
            loaded.operators[WannierNLQGBase.Core.REAL_SPACE_HAMILTONIAN].data,
            standalone.hamiltonian_r,
        )
        @test diamond_same_bytes(
            loaded.operators[WannierNLQGBase.Core.REAL_SPACE_POSITION].data,
            standalone.position_r,
        )
        # The shared in-memory model and schema-3.0 file feed both public response facades.
        model = WannierNLQG.Core.TightBindingModel(
            loaded.lattice,
            1,
            size(standalone.r_vectors, 2),
            loaded.degeneracies,
            standalone.r_vectors,
            standalone.hamiltonian_r,
            standalone.position_r,
        )
        memory_input = RealSpaceTBInput(
            lattice = model.lattice,
            r_vectors = model.r_vectors,
            hamiltonian_r = model.hamiltonian_r,
            orbital_positions = reshape(standalone.centers, 3, 1),
        )
        @test diamond_same_bytes(memory_input.model.hamiltonian_r, model.hamiltonian_r)
        @test diamond_same_bytes(memory_input.model.position_r, model.position_r)
        file_input = ModelInput(real_space_operator_bundle_file = standalone.model_h5_path)
        tables = Matrix{Float64}[]
        for (index, input) in enumerate((file_input, memory_input)),
            (label, package) in (("response", WannierNLQGResponses), ("facade", WannierNLQG))

            config = TaskConfig(
                model = input,
                sampling = KPath(
                    nodes = [("G", (0.0, 0.0, 0.0)), ("X", (0.5, 0.0, 0.0))],
                    kpoints_per_segment = [3],
                ),
                execution = ExecutionOptions(fourier_backend = "direct"),
                output = OutputOptions(
                    output_root = joinpath(directory, "bands-$(index)-$(label)"),
                    progress_enabled = false,
                ),
                tasks = [
                    TaskSpec(
                        id = "bands",
                        quantity = "Band_Structure",
                        physics = BandParameters(fermi_energy = 0.0),
                    ),
                ],
            )
            result = package.run(config)
            output = only(filter(path -> endswith(path, ".dat"), only(result.task_results).outputs))
            push!(tables, readdlm(output, Float64; comments = true, comment_char = '#'))
        end
        @test all(table -> diamond_same_bytes(table, first(tables)), tables)
        @test all(table -> maximum(abs, table - first(tables)) == 0.0, tables)
        @test all(==(2.0), first(tables)[:, 5])
        @test_throws ArgumentError(
            "qualification checkpoint requires checkpoint_writer (or invoke via WannierNLQG.Wannierization.construct_wannier_functions_fast)",
        ) WannierNLQGWannier.construct_wannier_functions_fast(;
            paths...,
            output_dir = joinpath(directory, "qualification"),
            purpose = :qualification,
        )
        @test !ispath(joinpath(directory, "qualification"))
    end
end

@testset "Phase 3 Commit 3.2: HDF5 lazy-load zero invalidation and call2 compile guard" begin
    root = dirname(@__DIR__)
    h5_fixture =
        joinpath(root, "examples", "fixtures", "synthetic_runtime", "synthetic_operators.h5")
    @test diamond_process(
        diamond_root_project(root),
        """
        using WannierNLQG
        using LinearAlgebra, FFTW
        LinearAlgebra.BLAS.set_num_threads(1)
        FFTW.set_num_threads(1)
        @assert !any(p.name == "HDF5" for p in keys(Base.loaded_modules))
        for ext_sym in (
            :WannierNLQGOperatorBundlePrecompileExt,
            :WannierNLQGOperatorBundleWsvecPrecompileExt,
        )
            @assert Base.get_extension(WannierNLQG, ext_sym) === nothing
        end

        invalidations = ccall(:jl_debug_method_invalidation, Any, (Cint,), 1)
        WannierNLQG.IO._load_operator_bundle_extension!()
        ccall(:jl_debug_method_invalidation, Any, (Cint,), 0)
        for ext_sym in (
            :WannierNLQGOperatorBundlePrecompileExt,
            :WannierNLQGOperatorBundleWsvecPrecompileExt,
        )
            @assert Base.get_extension(WannierNLQG, ext_sym) !== nothing
        end
        wn_triggers = [
            string(x) for x in invalidations if
            x isa Method && occursin("WannierNLQG", string(x.module))
        ]
        @assert isempty(wn_triggers) "Lazy HDF5 load had WannierNLQG trigger methods: \$(first(wn_triggers, min(length(wn_triggers), 5)))"
        if VERSION >= v"1.12.0-DEV"
            wn_invalidated = String[]
            for x in invalidations
                if x isa Core.MethodInstance
                    s = string(x)
                    occursin("WannierNLQG", s) && push!(wn_invalidated, s)
                end
            end
            @assert isempty(wn_invalidated) "Lazy HDF5 load invalidated WannierNLQG MethodInstances: \$(first(wn_invalidated, min(length(wn_invalidated), 5)))"
        end

        mktempdir() do d
            make_cfg(sub) = TaskConfig(
                model = ModelInput(
                    real_space_operator_bundle_file = $(repr(h5_fixture)),
                    wannier_center_convention = "Convention_II",
                ),
                sampling = BZMesh(k_mesh = (2, 2, 1), spatial_dimension = 3),
                tasks = [
                    TaskSpec(
                        id = "sc",
                        quantity = "Shift_Current",
                        method = "Conventional",
                        physics = OpticalParameters(
                            fermi_energy = 0.0,
                            temperature = 0.0,
                            photon_energies = [0.5, 1.0, 1.5],
                        ),
                        numerics = Numerics(
                            broadening = 0.06,
                            broadening_type = "Gaussian",
                            denominator_regularization = 0.001,
                        ),
                        observable = FullTensor(),
                    ),
                ],
                execution = ExecutionOptions(fourier_backend = "mixed", NKdiv = (1, 1, 1), NKFFT = (2, 2, 1)),
                output = OutputOptions(output_root = joinpath(d, sub), progress_enabled = false),
            )
            r1 = @timed WannierNLQG.run(make_cfg("c1"))
            r2 = @timed WannierNLQG.run(make_cfg("c2"))
            if hasproperty(r2, :recompile_time) && hasproperty(r2, :compile_time)
                @assert r2.recompile_time < 0.15 "call2 recompile regression: \$(r2.recompile_time)s"
                @assert r2.compile_time < 0.25 "call2 compile regression: \$(r2.compile_time)s"
            else
                @assert r2.time < 0.5 "call2 wall-time regression on Julia \$(VERSION): \$(r2.time)s"
            end
        end
        """,
    )
end
