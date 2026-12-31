using Test, MPI, HDF5, LinearAlgebra, SHA, JSON3

"""Create an owned QE source with the same two-band spinor data used for full-operator export."""
function native_full_operator_owned_fixture(root)
    w = WannierNLQG.Wannierization
    r = WannierNLQG.Runtime
    directory = joinpath(root, "owned-full-posthoc")
    mkpath(directory)
    fixture = NativeReuseSupport.QEPAWMatrixElementsTestSupport.write_qe_paw_fixture(
        directory;
        spinor = true,
    )
    xml = joinpath(fixture.save_directory, "data-file-schema.xml")
    write(
        xml,
        replace(
            read(xml, String),
            "<nbnd>1</nbnd>" => "<nbnd>2</nbnd>",
            "<eigenvalues>-0.25</eigenvalues>" => "<eigenvalues>-0.25 -0.15</eigenvalues>",
        ),
    )
    g = hcat([Int[x, y, z] for x in -2:2 for y in -2:2 for z in -2:2]...)
    coefficients = exp.(-0.5 .* vec(sum(abs2, g; dims = 1)))
    coefficients ./= norm(coefficients)
    HDF5.h5open(joinpath(fixture.save_directory, "wfc1.hdf5"), "w") do h
        attrs = HDF5.attributes(h)
        attrs["igwx"] = length(coefficients)
        attrs["nbnd"] = 2
        attrs["npol"] = 2
        attrs["xk"] = [0.0, 0.0, 0.0]
        attrs["scale_factor"] = 1.0
        h["MillerIndices"] = g
        ma = HDF5.attributes(h["MillerIndices"])
        for i in 1:3
            ma["bg$i"] = Matrix{Float64}(I, 3, 3)[i, :]
        end
        spinors = zeros(ComplexF64, 2length(coefficients), 2)
        spinors[1:length(coefficients), 1] .= coefficients
        spinors[(length(coefficients) + 1):end, 2] .= coefficients
        isapprox(spinors' * spinors, Matrix{Float64}(I, 2, 2)) ||
            error("owned spinor fixture is not orthonormal")
        packed = zeros(4length(coefficients), 2)
        packed[1:2:end, :] .= real.(spinors)
        h["evc"] = packed
    end
    rm(fixture.nnkp_file)
    baseline_model = joinpath(directory, "baseline", "model.h5")
    baseline_checkpoint = joinpath(directory, "baseline", "state.wannierization.h5")
    mkpath(dirname(baseline_model))
    doc = Dict{String, Any}(
        "workflow" => "wannierization",
        "mode" => "ordinary",
        "source" => Dict(
            "kind" => "qe",
            "save_directory" => fixture.save_directory,
            "include_time_reversal" => false,
        ),
        "kmesh" => Dict("dimensions" => [1, 1, 1]),
        "basis" => Dict("projections" => ["X:s"], "spinor" => true),
        "solver" => Dict("initialization" => "amn", "dis_num_iter" => 0, "num_iter" => 0),
        "output" => Dict(
            "profile" => "hamiltonian_position",
            "model_file" => baseline_model,
            "checkpoint_hdf5" => baseline_checkpoint,
            "num_print_cycles" => 0,
            "num_dump_cycles" => 0,
        ),
    )
    config = r.resolve_workflow_input(doc; base_dir = directory).config
    w.uses_generated_native_eigenvalues(config.input) ||
        error("full-operator fixture must use owned topology and generated EIG")
    return (;
        directory,
        config,
        baseline_model,
        baseline_checkpoint,
        save_directory = fixture.save_directory,
    )
end

function native_full_operator_posthoc_cases(root; parallel = :serial)
    w = WannierNLQG.Wannierization
    r = WannierNLQG.Runtime
    f = native_full_operator_owned_fixture(root)
    return @testset "Owned QE full-profile multi-operator export via promoted engine" begin
        baseline = w.construct_wannier_functions(f.config)
        @test baseline.restart_state !== nothing
        @test baseline.status in (w.COMPLETED, w.COMPLETED_WITH_WARNINGS, w.MAX_ITERATIONS)
        @test baseline.input_summary["engine"] == "fast_wannier_engine_v1"
        @test baseline.input_summary["restart_eligible"] == "false"

        # MPI Wannierization and mid-iteration restart are explicitly rejected.
        mpi_cfg = w._replace_wannierization_config(f.config; solver = (; parallel = :mpi))
        @test_throws ArgumentError w.construct_wannier_functions(mpi_cfg)
        restart_cfg = w._replace_wannierization_config(
            f.config;
            solver = (; initialization = :restart),
            checkpoint = (; restart_hdf5 = f.baseline_checkpoint),
        )
        @test_throws ArgumentError w.construct_wannier_functions(restart_cfg)

        # Direct full-profile (spin/uIu/uHu/sHu/sIu + H/r) multi-operator export succeeds
        # through promoted construct_wannier_functions without touching the original DFT source.
        source_dir = f.save_directory
        before_source = NativeReuseSupport.inventory(source_dir)
        output_dir = joinpath(f.directory, "fresh-full")
        model = joinpath(output_dir, "model.h5")
        checkpoint = joinpath(output_dir, "state.wannierization.h5")
        mkpath(output_dir)
        full_doc = Dict{String, Any}(
            "workflow" => "wannierization",
            "mode" => "ordinary",
            "source" => Dict(
                "kind" => "qe",
                "save_directory" => source_dir,
                "include_time_reversal" => false,
            ),
            "kmesh" => Dict("dimensions" => [1, 1, 1]),
            "basis" => Dict("projections" => ["X:s"], "spinor" => true),
            "solver" => Dict("initialization" => "amn", "dis_num_iter" => 0, "num_iter" => 0),
            "output" => Dict(
                "profile" => "full",
                "model_file" => model,
                "checkpoint_hdf5" => checkpoint,
                "native_matrix_directory" => joinpath(output_dir, "native-matrices"),
                "tb_output_formats" => ["packed_hdf5", "model_tb"],
                "write_model_tb" => true,
                "num_print_cycles" => 0,
                "num_dump_cycles" => 0,
            ),
        )
        full_cfg = r.resolve_workflow_input(full_doc; base_dir = output_dir).config
        expected = w.native_operator_artifact_paths(full_cfg.input, :full, ())
        @test w.uses_generated_native_eigenvalues(full_cfg.input)
        @test length(expected) == 10
        result = w.construct_wannier_functions(full_cfg)
        @test result.status in (w.COMPLETED, w.COMPLETED_WITH_WARNINGS, w.MAX_ITERATIONS)
        @test result.input_summary["engine"] == "fast_wannier_engine_v1"
        @test isequal(result.v_matrix, baseline.v_matrix)
        @test !any(d -> d.code == :TB_EXPORT_FAILED, result.diagnostics)
        @test all(isfile, values(expected))
        @test isfile(model)
        @test isfile(checkpoint)
        @test result.artifacts.model_tb !== nothing && isfile(result.artifacts.model_tb)
        bundle = WannierNLQG.IO.read_real_space_operator_bundle(model)
        @test length(bundle.operators) >= 8
        @test NativeReuseSupport.inventory(source_dir) == before_source
    end
end
