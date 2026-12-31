isdefined(@__MODULE__, :InternalSolverFixture) ||
    include(joinpath(@__DIR__, "support", "InternalSolverFixture.jl"))
if !isdefined(@__MODULE__, :WANNIERIZATION_FIXTURE_SUPPORT_LOADED)
    include(joinpath(@__DIR__, "WannierizationFixtureSupport.jl"))
end

@testset "Wannier AMN public formatted I/O" begin
    values = reshape(
        ComplexF64[
            0.12345678901234566 + 0.25im,
            -0.75 + 0.33333333333333331im,
            1.25 - 2.5im,
            -3.75 + 4.125im,
        ],
        2,
        1,
        2,
    )
    amn = WANNIER_IO.WannierAMN(2, 2, 1, values)
    mktempdir() do directory
        path = joinpath(directory, "synthetic.amn")
        @test WANNIER_IO.write_wannier_amn(path, amn) == abspath(path)
        restored = WANNIER_IO.read_wannier_amn(path)
        @test restored.num_bands == 2
        @test restored.num_kpts == 2
        @test restored.num_wannier == 1
        @test restored.data == values
        rows = readlines(path)
        push!(rows, rows[3])
        duplicate = joinpath(directory, "duplicate.amn")
        open(duplicate, "w") do io
            for row in rows
                println(io, row)
            end
        end
        @test_throws ArgumentError WANNIER_IO.read_wannier_amn(duplicate)
    end
end

@testset "Wannierization configuration and deterministic primitives" begin
    fixture = synthetic_wannierization_fixture()
    @test WANNIERIZATION._validate_wannierization_config(fixture.config) === nothing
    @test WANNIERIZATION._validate_wannierization_config(
        modified_wannierization_config(fixture.config; parallel = :mpi),
    ) === nothing
    @test fixture.config.runtime.num_print_cycles == 1
    @test fixture.config.checkpoint.num_dump_cycles == 0
    @test fixture.config.input.target_center_matching_tolerance == 1.0e-8
    @test fixture.config.output.tb_output_formats == (:packed_hdf5,)
    @test fixture.config.solver.acceleration == WANNIERIZATION.WannierizationAccelerationConfig(
        disentanglement_max_steps = fixture.config.solver.stage_controls.dis_num_iter,
        localization_max_steps = fixture.config.solver.stage_controls.num_iter,
        disentanglement_objective_tolerance = fixture.config.solver.stage_controls.dis_conv_tol,
        z_stability_window = fixture.config.solver.stage_controls.dis_conv_window,
    )
    no_symmetry_auto = modified_wannierization_config(
        fixture.config;
        wannierization_mode = :ordinary,
        band_representation = nothing,
        band_representation_hdf5 = "identity.schema-1.4.h5",
    )
    ordinary_default = WANNIERIZATION._effective_wannierization_algorithms(no_symmetry_auto)
    @test ordinary_default.profile == :smv_fletcher_reeves_two_stage
    @test ordinary_default.disentanglement == :smv_fletcher_reeves_two_stage
    @test ordinary_default.localization == :smv_fletcher_reeves_two_stage
    @test ordinary_default.default_selection_reason == "UNCONDITIONAL_ORDINARY_DEFAULT"
    @test WANNIERIZATION._validate_wannierization_config(no_symmetry_auto) === nothing
    @test_throws ArgumentError modified_wannierization_config(
        no_symmetry_auto;
        algorithm_profile = :custom,
    )
    for selector in (:smv_fletcher_reeves_two_stage, :unsupported_localization_profile)
        @test_throws ArgumentError WANNIERIZATION.WannierizationAccelerationConfig(
            localization_algorithm = selector,
        )
    end
    symmetry_auto = WANNIERIZATION._effective_wannierization_algorithms(fixture.config)
    @test symmetry_auto.profile == :symmetry_projected_smv_fletcher_reeves_two_stage
    @test symmetry_auto.disentanglement == :symmetry_projected_smv_fletcher_reeves_two_stage
    @test symmetry_auto.localization == :symmetry_projected_smv_fletcher_reeves_two_stage
    @test symmetry_auto.default_selection_reason == "UNCONDITIONAL_SYMMETRY_PROJECTED_DEFAULT"
    stencil = WANNIERIZATION._finite_difference_weights(fixture.representation, fixture.mmn)
    @test stencil.target_moment == Matrix{Float64}(I, 3, 3)
    @test stencil.completeness_residual <= 1.0e-10
    @test rank(stencil.vectors_cartesian) == 3
    incomplete_mmn = WANNIER_IO.WannierMMN(
        2,
        2,
        2,
        fixture.mmn.data[:, :, 1:2, :],
        fixture.mmn.neighbors[1:2, :],
        fixture.mmn.reciprocal_shifts[:, 1:2, :],
    )
    @test_throws ArgumentError WANNIERIZATION._finite_difference_weights(
        fixture.representation,
        incomplete_mmn,
    )
    identity_operation = fixture.representation.operations[1]
    nonorthogonal_reciprocal = [1.0 0.0 0.0; -0.5 sqrt(3.0) / 2 0.0; 0.0 0.0 2.0]
    nonorthogonal_representation = WannierNLQG.SymmetryFoundation.BandRepresentation(
        "1.0",
        :synthetic,
        false,
        Matrix{Float64}(I, 3, 3),
        nonorthogonal_reciprocal,
        (1, 1, 1),
        zeros(1, 3),
        zeros(1, 1),
        [identity_operation],
        ones(Int, 1, 1),
        zeros(Int, 3, 1, 1),
        ones(ComplexF64, 1, 1, 1, 1),
        ones(Int, 1, 1),
        [1],
        [1],
        [1],
    )
    shifts = [
        1 -1 0 0 1 -1 0 0
        0 0 1 -1 1 -1 0 0
        0 0 0 0 0 0 1 -1
    ]
    nonorthogonal_mmn = WANNIER_IO.WannierMMN(
        1,
        1,
        8,
        ones(ComplexF64, 1, 1, 8, 1),
        ones(Int, 8, 1),
        reshape(shifts, 3, 8, 1),
    )
    nonorthogonal_stencil =
        WANNIERIZATION._finite_difference_weights(nonorthogonal_representation, nonorthogonal_mmn)
    moment = zeros(3, 3)
    for neighbor in 1:8
        vector = @view nonorthogonal_stencil.vectors_cartesian[neighbor, :]
        moment .+= nonorthogonal_stencil.weights[neighbor] .* vector * vector'
    end
    @test moment ≈ Matrix{Float64}(I, 3, 3) atol = 1.0e-10 rtol = 0.0
    @test WANNIERIZATION._validate_wannierization_config(
        modified_wannierization_config(
            fixture.config;
            num_print_cycles = 0,
            num_dump_cycles = 0,
            tb_output_formats = (),
        ),
    ) === nothing
    @test_throws ArgumentError WANNIERIZATION._validate_wannierization_config(
        modified_wannierization_config(fixture.config; num_print_cycles = -1),
    )
    @test_throws ArgumentError WANNIERIZATION._validate_wannierization_config(
        modified_wannierization_config(fixture.config; num_dump_cycles = -1),
    )
    @test_throws ArgumentError WANNIERIZATION._validate_wannierization_config(
        modified_wannierization_config(fixture.config; num_dump_cycles = 1),
    )
    @test_throws ArgumentError WANNIERIZATION._validate_wannierization_config(
        modified_wannierization_config(fixture.config; iteration_observer = (args...) -> nothing),
    )
    @test_throws ArgumentError WANNIERIZATION._validate_wannierization_config(
        modified_wannierization_config(fixture.config; target_center_matching_tolerance = 0.0),
    )
    for invalid_tolerance in (0.0, -1.0e-5, NaN, Inf)
        @test_throws ArgumentError WANNIERIZATION._validate_wannierization_config(
            modified_wannierization_config(fixture.config; symmetry_tolerance = invalid_tolerance),
        )
    end
    @test_throws ArgumentError WANNIERIZATION._validate_wannierization_config(
        modified_wannierization_config(fixture.config; tb_output_formats = (:npz,)),
    )
    @test_throws ArgumentError WANNIERIZATION.WannierizationConfig(
        input = WANNIERIZATION.WannierizationInputConfig(
            wannierization_mode = :symmetry_adapted,
            win_file = "x",
            eig_file = "x",
            mmn_file = "x",
            band_representation = fixture.representation,
            projection_basis = fixture.basis,
            num_wannier = 1,
        ),
        solver = InternalSolverFixture.solver_config(z_mix_ratio = 1.1),
        checkpoint = WANNIERIZATION.WannierizationCheckpointConfig(),
        runtime = WANNIERIZATION.WannierizationRuntimeConfig(),
        output = WANNIERIZATION.WannierizationOutputConfig(),
    ) |> WANNIERIZATION._validate_wannierization_config
    @test_throws ArgumentError WANNIERIZATION.WannierizationConfig(
        input = WANNIERIZATION.WannierizationInputConfig(
            wannierization_mode = :symmetry_adapted,
            win_file = "x",
            eig_file = "x",
            mmn_file = "x",
            band_representation = fixture.representation,
            projection_basis = fixture.basis,
            num_wannier = 1,
        ),
        solver = InternalSolverFixture.solver_config(),
        checkpoint = WANNIERIZATION.WannierizationCheckpointConfig(),
        runtime = WANNIERIZATION.WannierizationRuntimeConfig(),
        output = WANNIERIZATION.WannierizationOutputConfig(
            tb_output_formats = (:packed_hdf5, :packed_hdf5),
        ),
    ) |> WANNIERIZATION._validate_wannierization_config

    @test WANNIERIZATION._complete_window_indices([-1.0, 0.0, 2.0], [1, 1, 2], -0.5, 0.5) == [1, 2]
end
