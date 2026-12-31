using Test, LinearAlgebra, TOML, HDF5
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

@testset "Promoted engine terminal HDF5 snapshot and retired restart contract" begin
    w = WannierNLQG.Wannierization
    r = WannierNLQG.Runtime
    input_io = WannierNLQG.IO
    mktempdir() do dir
        inputs = tiny_wannier_workflow(dir)
        rm(inputs.solve.input.win_file)
        amn = joinpath(dir, "tiny.amn")
        input_io.write_wannier_amn(
            amn,
            input_io.WannierAMN(2, 2, 1, reshape(ComplexF64[1, 0, 1, 0], 2, 1, 2)),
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

        function configured(name; window = 0, restart = nothing, z = 2, u = 1)
            doc = deepcopy(base)
            doc["solver"] = Dict(
                "initialization"=>(restart === nothing ? "amn" : "restart"),
                "dis_num_iter"=>z,
                "num_iter"=>u,
                "conv_window"=>window,
            )
            doc["output"] = Dict(
                "checkpoint_hdf5"=>name * ".wannierization.h5",
                "model_file"=>name * ".model.h5",
                "num_print_cycles"=>0,
                "num_dump_cycles"=>0,
                "tb_output_formats"=>["packed_hdf5", "model_tb"],
                "write_model_tb"=>true,
            )
            restart === nothing || (doc["checkpoint"] = Dict("restart_hdf5"=>restart))
            return r.resolve_workflow_input(doc; base_dir = dir)
        end

        reference_input = configured("reference")
        reference = w.construct_wannier_functions(reference_input.config)
        @test reference.status in (w.COMPLETED, w.COMPLETED_WITH_WARNINGS, w.MAX_ITERATIONS)
        @test reference.restart_state !== nothing
        @test reference.restart_state.optimizer_state.z_steps == 2
        @test reference.restart_state.optimizer_state.u_steps <= 1
        @test reference.input_summary["engine"] == "fast_wannier_engine_v1"
        @test reference.input_summary["restart_eligible"] == "false"

        ckpt = reference.artifacts.checkpoint_hdf5
        @test isfile(ckpt)
        HDF5.h5open(ckpt, "r") do handle
            @test read(HDF5.attributes(handle)["schema_version"]) == "3.0"
            optimizer = handle["restart_state/optimizer"]
            for name in (
                "anderson_z_history",
                "anderson_residual_history",
                "u_lbfgs_s_history",
                "u_lbfgs_y_history",
                "u_lbfgs_rho_history",
            )
                @test !haskey(optimizer, name)
            end
        end
        restored = w.read_wannierization_checkpoint_hdf5(ckpt)
        @test isequal(restored.v_matrix, reference.v_matrix)
        @test isequal(restored.spreads_angstrom2, reference.spreads_angstrom2)
        @test isequal(restored.wannier_centers_cartesian, reference.wannier_centers_cartesian)
        @test restored.input_summary["restart_eligible"] == "false"

        # Packed HDF5 and _tb.dat text export must agree to writer precision.
        bundle = input_io.read_real_space_operator_bundle(reference.artifacts.packed_hdf5)
        tb = input_io.read_wannier_tb(reference.artifacts.model_tb)
        @test bundle.manifest.r_vectors == tb.r_vectors
        @test bundle.manifest.degeneracies == tb.r_degeneracies
        H = bundle.operators[input_io.REAL_SPACE_HAMILTONIAN].data
        position = bundle.operators[input_io.REAL_SPACE_POSITION].data
        function written_component_equal(x, y)
            isfinite(x) && isfinite(y) || return false
            iszero(x) && return iszero(y)
            return abs(x - y) <= 0.51 * 10.0^(floor(log10(abs(x))) - 14) + 8 * eps(abs(x))
        end
        written_equal(x, y) =
            written_component_equal(real(x), real(y)) && written_component_equal(imag(x), imag(y))
        @test size(H) == size(tb.hamiltonian_r) &&
              all(pair -> written_equal(pair...), zip(H, tb.hamiltonian_r))
        @test size(position) == size(tb.position_r) &&
              all(pair -> written_equal(pair...), zip(position, tb.position_r))

        # Mid-iteration restart continuation and MPI Wannierization are explicitly rejected.
        resume_err = try
            w.construct_wannier_functions(configured("resume"; restart = ckpt).config)
            nothing
        catch e
            e
        end
        @test resume_err isa ArgumentError
        @test occursin("WANNIERIZATION_RESTART_RETIRED", sprint(showerror, resume_err))

        mpi_cfg = w._replace_wannierization_config(
            configured("mpi_refused").config;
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

        # Archived checkpoint readback/adoption remains functional for inspection.
        archive = joinpath(
            @__DIR__,
            "fixtures",
            "current_checkpoint_workload",
            "synthetic.wannierization.h5",
        )
        archived = w.adopt_wannierization_checkpoint_hdf5(
            archive;
            receipt_path = joinpath(dir, "archive.commit.toml"),
        )
        @test archived.input_summary["checkpoint_schema_version"] == "3.0"
    end
end
