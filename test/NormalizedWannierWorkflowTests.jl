using Test, LinearAlgebra, TOML
include(
    joinpath(
        @__DIR__,
        "..",
        "ext",
        "WannierNLQGWannierizationExt",
        "PrecompileSupport",
        "TinyWannierWorkflowInputs.jl",
    ),
)

@testset "Normalized TOML actual solve and checkpoint" begin
    w = WannierNLQG.Wannierization
    r = WannierNLQG.Runtime
    mktempdir() do dir
        inputs = tiny_wannier_workflow(dir)
        rm(inputs.solve.input.win_file)
        amn = joinpath(dir, "tiny.amn")
        WannierNLQG.IO.write_wannier_amn(
            amn,
            WannierNLQG.IO.WannierAMN(2, 2, 1, reshape(ComplexF64[1, 0, 1, 0], 2, 1, 2)),
        )
        base = Dict{String, Any}(
            "workflow"=>"wannierization",
            "mode"=>"ordinary",
            "structure"=>Dict(
                "lattice_angstrom"=>[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
                "species"=>["X"],
                "positions_fractional"=>[[0.0, 0.0, 0.0]],
            ),
            "kmesh"=>Dict(
                "dimensions"=>[2, 1, 1],
                "points_fractional"=>[[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]],
            ),
            "basis"=>Dict("projections"=>["X:s"]),
            "matrices"=>Dict(
                "eig_file"=>"tiny.eig",
                "mmn_file"=>"tiny.mmn",
                "amn_file"=>"tiny.amn",
            ),
            "windows"=>Dict("outer_min_ev"=>-2.0, "outer_max_ev"=>2.0),
        )
        results = Dict{Tuple{Int, Int}, Any}()
        for (z, u) in ((2, 2),)
            doc = deepcopy(base)
            doc["solver"] =
                Dict("initialization"=>"amn", "dis_num_iter"=>z, "num_iter"=>u, "conv_window"=>0)
            doc["output"] = Dict(
                "model_file"=>"result_$(z)_$(u).h5",
                "checkpoint_hdf5"=>"result_$(z)_$(u).wannierization.h5",
                "num_print_cycles"=>0,
                "num_dump_cycles"=>0,
            )
            filename = joinpath(dir, "input_$(z)_$(u).toml")
            open(io -> TOML.print(io, doc), filename, "w")
            input = r.read_task_input(filename)
            @test input.config.input.win_file === nothing
            @test input.config.solver.stage_controls.num_iter == u
            @test occursin("NOT_ESTABLISHED", r.explain_task_input(input))
            actual = r.run_task_input(input; record_directory = joinpath(dir, "records_$(z)_$(u)"))
            @test actual.status ∉ (w.INVALID_INPUT, w.IO_FAILURE, w.LOCALIZATION_FAILED)
            @test !isempty(actual.v_matrix)
            @test isfile(input.config.checkpoint.checkpoint_hdf5)
            @test actual.restart_state !== nothing
            effective_path = joinpath(dir, "records_$(z)_$(u)", "effective_config.toml")
            @test isfile(effective_path)
            replay = r.read_task_input(effective_path)
            @test replay.config.input.geometry.kpoints_fractional ==
                  input.config.input.geometry.kpoints_fractional
            @test replay.config.input.eig_file == input.config.input.eig_file
            @test replay.config.solver.stage_controls == input.config.solver.stage_controls
            if actual.restart_state !== nothing
                @test actual.restart_state.optimizer_state.z_steps <= z
                @test actual.restart_state.optimizer_state.u_steps <= u
            end
            if z == 0 && u == 0
                @test isempty(actual.history)
                @test actual.input_summary["disentanglement_convergence"] == "SKIPPED_ZERO_STEPS"
                @test actual.input_summary["localization_convergence"] == "SKIPPED_ZERO_STEPS"
            end
            @test actual.input_summary["engine"] == "fast_wannier_engine_v1"
            @test actual.input_summary["restart_eligible"] == "false"
            restored =
                w.read_wannierization_checkpoint_hdf5(input.config.checkpoint.checkpoint_hdf5)
            @test isequal(restored.v_matrix, actual.v_matrix)
            @test !isfile(inputs.solve.input.win_file)
            results[(z, u)] = actual
        end
        # Mid-iteration restart continuation and MPI Wannierization are explicitly retired
        # in the promoted WannierNLQGWannier engine; terminal HDF5 snapshots are inspect/export only.
        resumed_doc = deepcopy(base)
        resumed_doc["solver"] = Dict(
            "initialization"=>"restart",
            "dis_num_iter"=>0,
            "num_iter"=>0,
            "dis_conv_tol"=>1e-8,
            "conv_tol"=>1e-8,
        )
        resumed_doc["checkpoint"] = Dict("restart_hdf5"=>"result_2_2.wannierization.h5")
        resumed_doc["output"] = Dict(
            "model_file"=>"export.h5",
            "checkpoint_hdf5"=>"export.wannierization.h5",
            "num_print_cycles"=>0,
            "num_dump_cycles"=>0,
        )
        resumed_input = r.resolve_workflow_input(resumed_doc; base_dir = dir)
        restart_err = try
            r.run_task_input(resumed_input; record_directory = joinpath(dir, "resume_records"))
            nothing
        catch e
            e
        end
        @test restart_err isa ArgumentError
        @test occursin("WANNIERIZATION_RESTART_RETIRED", sprint(showerror, restart_err))
        @test !isfile(joinpath(dir, "export.wannierization.h5"))
        mpi_cfg = w._replace_wannierization_config(
            r.resolve_workflow_input(
                merge(
                    deepcopy(base),
                    Dict(
                        "solver"=>Dict("initialization"=>"amn", "dis_num_iter"=>1, "num_iter"=>1),
                        "output"=>Dict(
                            "model_file"=>"mpi_rejected.h5",
                            "checkpoint_hdf5"=>"mpi_rejected.wannierization.h5",
                        ),
                    ),
                );
                base_dir = dir,
            ).config;
            solver = (; parallel = :mpi),
        )
        mpi_err = try
            w.construct_wannier_functions(mpi_cfg)
            nothing
        catch e
            e
        end
        @test mpi_err isa ArgumentError
        @test occursin("WANNIERIZATION_MPI_UNSUPPORTED", sprint(showerror, mpi_err))
        @test !isfile(joinpath(dir, "mpi_rejected.wannierization.h5"))
        for change in (
            Dict("schema_version"=>1),
            Dict("solver"=>Dict("max_iterations"=>10)),
            Dict("solver"=>Dict("initialization"=>"fixed_subspace")),
            Dict("mode"=>"symmetry_adapted"),
        )
            doc = merge(deepcopy(base), change)
            @test_throws ArgumentError r.resolve_workflow_input(doc; base_dir = dir)
        end
    end
end
