@testset "Symmetry-free full-BZ Wannierization contracts" begin
    fixture = synthetic_wannierization_fixture()
    no_symmetry_config = modified_wannierization_config(
        fixture.config;
        wannierization_mode = :ordinary,
        band_representation = nothing,
        initialization = :random,
        symmetrize_z = true,
    )
    @test WANNIERIZATION._validate_wannierization_config(no_symmetry_config) === nothing
    explicit_ordinary_config =
        modified_wannierization_config(no_symmetry_config; wannierization_mode = :ordinary)
    @test WANNIERIZATION._validate_wannierization_config(explicit_ordinary_config) === nothing
    @test WANNIERIZATION._effective_wannierization_mode(explicit_ordinary_config) == :ordinary
    @test !WANNIERIZATION._symmetry_constraints_applied(explicit_ordinary_config)
    @test_throws ArgumentError WANNIERIZATION._validate_wannierization_config(
        modified_wannierization_config(fixture.config; wannierization_mode = :ordinary),
    )
    @test_throws ArgumentError WANNIERIZATION._validate_wannierization_config(
        modified_wannierization_config(no_symmetry_config; wannierization_mode = :symmetry_adapted),
    )
    augmentation_ordinary_config = modified_wannierization_config(
        explicit_ordinary_config;
        sewing_backend = WANNIERIZATION.AugmentationAwareSewing(),
    )
    @test WANNIERIZATION._validate_wannierization_config(augmentation_ordinary_config) === nothing
    @test WANNIERIZATION._validate_wannierization_config(
        modified_wannierization_config(
            no_symmetry_config;
            band_representation_hdf5 = "identity.schema-1.4.h5",
        ),
    ) === nothing
    @test_throws UndefKeywordError WANNIERIZATION.WannierizationConfig(
        symmetry_mode = :none,
        win_file = "x.win",
        eig_file = "x.eig",
        mmn_file = "x.mmn",
    )
    @test_throws ArgumentError WANNIERIZATION._validate_wannierization_config(
        modified_wannierization_config(
            no_symmetry_config;
            wannierization_mode = :ordinary_no_symmetry,
        ),
    )
    @test_throws ArgumentError WANNIERIZATION.WannierizationAccelerationConfig(
        disentanglement_algorithm = :recursive_localization,
        localization_algorithm = :recursive_localization,
    )
    @test_throws ArgumentError WANNIERIZATION._validate_wannierization_config(
        modified_wannierization_config(
            no_symmetry_config;
            band_representation = fixture.representation,
        ),
    )
    @test_throws ArgumentError WANNIERIZATION._validate_wannierization_config(
        modified_wannierization_config(
            fixture.config;
            wannierization_mode = :symmetry_adapted,
            band_representation = nothing,
        ),
    )

    extension, _ = WANNIERIZATION._load_wannierization_extension!()
    mktempdir() do directory
        win_file = joinpath(directory, "full-bz.win")
        write(
            win_file,
            """
            mp_grid = 2 1 1
            begin unit_cell_cart
            bohr
            2.0d0 0.0 0.0
            0.0 2.0d0 0.0
            0.0 0.0 2.0d0
            end unit_cell_cart
            begin kpoints
            0.0 0.0 0.0
            0.5 0.0 0.0
            end kpoints
            """,
        )
        mesh = extension.RepresentationPreparation._read_wannierization_win_mesh(win_file)
        @test mesh.mp_grid == (2, 1, 1)
        @test mesh.kpoints_fractional == [0.0 0.0 0.0; 0.5 0.0 0.0]
        @test mesh.lattice ≈ 2.0 * 0.529177210903 .* Matrix{Float64}(I, 3, 3)

        identity_config = modified_wannierization_config(no_symmetry_config; win_file)
        identity_representation = extension.RepresentationPreparation.identity_band_representation(
            identity_config,
            fixture.basis,
            fixture.eig,
        )
        @test length(identity_representation.operations) == 1
        @test !only(identity_representation.operations).antiunitary
        @test identity_representation.irreducible_indices == [1, 2]
        @test identity_representation.full_to_irreducible == [1, 2]
        @test identity_representation.kpoint_map == reshape([1, 2], 1, 2)
        @test all(iszero, identity_representation.reciprocal_shifts)
        @test identity_representation.band_block_labels == [1 1; 2 2]
        @test all(
            kpoint ->
                identity_representation.sewing_matrices[:, :, 1, kpoint] ≈
                Matrix{ComplexF64}(I, 2, 2),
            1:2,
        )
        augmentation_identity_representation =
            extension.RepresentationPreparation.identity_band_representation(
                modified_wannierization_config(
                    identity_config;
                    wannierization_mode = :ordinary,
                    sewing_backend = WANNIERIZATION.AugmentationAwareSewing(),
                ),
                fixture.basis,
                fixture.eig,
            )
        @test augmentation_identity_representation.conventions["sewing_backend"] ==
              "augmentation_aware_paw_q0"
        @test augmentation_identity_representation.conventions["sewing_role"] ==
              "identity_only_no_symmetry"
        @test augmentation_identity_representation.conventions["augmentation_metric_role"] ==
              "ordinary_wannierization_input_metric"

        contract = extension.RepresentationPreparation.no_symmetry_compatibility_contract(
            identity_representation,
            1.0e-8,
        )
        @test contract.passed
        @test contract.metadata_origin == :not_applicable
        @test only(contract.diagnostics).code == :SYMMETRY_CONSTRAINTS_DISABLED

        solver_config = modified_wannierization_config(
            no_symmetry_config;
            frozen_states = [(1, 1), (2, 1)],
            stage_controls = WANNIERIZATION.WannierizationStageControls(
                dis_num_iter = 3,
                num_iter = 0,
                dis_conv_tol = 1.0e-10,
                dis_conv_window = 10,
                conv_tol = 1.0e-10,
                conv_window = 10,
            ),
        )
        identity_plan = extension.RepresentationPreparation.identity_wannier_plan(
            1,
            only(fixture.representation.operations),
        )
        solver_contract = extension.RepresentationPreparation.no_symmetry_compatibility_contract(
            fixture.representation,
            1.0e-8,
        )
        no_symmetry_result = WANNIERIZATION._solve_wannierization_config(
            solver_config,
            fixture.representation,
            fixture.eig,
            fixture.mmn,
            identity_plan;
            compatibility_report = solver_contract,
        )
        @test no_symmetry_result.status in (WANNIERIZATION.COMPLETED, WANNIERIZATION.MAX_ITERATIONS)
        @test no_symmetry_result.input_summary["localization_convergence"] == "SKIPPED_ZERO_STEPS"
        @test no_symmetry_result.restart_state.optimizer_state.u_steps == 0
        @test no_symmetry_result.input_summary["requested_wannierization_mode"] == "ordinary"
        @test no_symmetry_result.input_summary["effective_wannierization_mode"] == "ordinary"
        @test no_symmetry_result.input_summary["representation_source"] == "identity"
        @test no_symmetry_result.input_summary["symmetry_constraints_applied"] == "false"
        @test no_symmetry_result.input_summary["covariance_applicability"] == "NOT_APPLICABLE"
        @test parse(Float64, no_symmetry_result.input_summary["hard_gate_frozen"]) <= 1.0e-10
        @test all(entry -> iszero(entry.maximum_covariance_error), no_symmetry_result.history)

        first_amn = zeros(ComplexF64, 2, 1, 2)
        first_amn[1, 1, :] .= 1.0
        identity_ordinary_solver = modified_wannierization_config(
            solver_config;
            initialization = :amn,
            amn_file = "identity-seed.amn",
            stage_controls = WANNIERIZATION.WannierizationStageControls(
                dis_num_iter = 8,
                num_iter = 0,
                dis_conv_tol = 1.0e-10,
                dis_conv_window = 1,
                conv_tol = 1.0e-10,
                conv_window = 1,
            ),
        )
        symmetry_identity_seed = modified_wannierization_config(
            fixture.config;
            win_file,
            band_representation = identity_representation,
            frozen_states = [(1, 1), (2, 1)],
            initialization = :amn,
            amn_file = "identity-seed.amn",
            stage_controls = WANNIERIZATION.WannierizationStageControls(
                dis_num_iter = 8,
                num_iter = 0,
                dis_conv_tol = 1.0e-10,
                dis_conv_window = 1,
                conv_tol = 1.0e-10,
                conv_window = 1,
            ),
        )
        symmetry_identity_representation = Base.invokelatest(
            extension.WorkflowOrchestration._representation_with_mode_contract,
            identity_representation,
            symmetry_identity_seed,
        )
        symmetry_identity_config = modified_wannierization_config(
            symmetry_identity_seed;
            band_representation = symmetry_identity_representation,
        )
        identity_algorithms =
            WANNIERIZATION._effective_wannierization_algorithms(symmetry_identity_config)
        @test identity_algorithms.profile == :symmetry_projected_smv_fletcher_reeves_two_stage
        @test identity_algorithms.default_selection_reason ==
              "IDENTITY_GROUP_EXACT_ORDINARY_FAST_PATH"
        @test !WANNIERIZATION._symmetry_constraints_applied(symmetry_identity_config)
        @test symmetry_identity_representation.conventions["symmetry_constraints_applied"] ==
              "false"
        @test WANNIERIZATION._validate_wannierization_config(symmetry_identity_config) === nothing
        ordinary_identity_result = WANNIERIZATION._solve_wannierization_config(
            identity_ordinary_solver,
            symmetry_identity_representation,
            fixture.eig,
            fixture.mmn,
            identity_plan;
            amn = first_amn,
            compatibility_report = solver_contract,
        )
        symmetry_identity_result = WANNIERIZATION._solve_wannierization_config(
            symmetry_identity_config,
            symmetry_identity_representation,
            fixture.eig,
            fixture.mmn,
            identity_plan;
            amn = first_amn,
            compatibility_report = solver_contract,
        )
        @test ordinary_identity_result.wannier_chk !== nothing
        @test symmetry_identity_result.wannier_chk !== nothing
        @test maximum(abs, symmetry_identity_result.v_matrix - ordinary_identity_result.v_matrix) <=
              1.0e-12
        @test symmetry_identity_result.spreads_angstrom2 ≈
              ordinary_identity_result.spreads_angstrom2 atol = 1.0e-12
        ordinary_identity_tb = WANNIERIZATION.build_wannier_tight_binding_model(
            ordinary_identity_result,
            fixture.eig,
            fixture.mmn,
        )
        symmetry_identity_tb = WANNIERIZATION.build_wannier_tight_binding_model(
            symmetry_identity_result,
            fixture.eig,
            fixture.mmn,
        )
        @test symmetry_identity_tb.r_vectors == ordinary_identity_tb.r_vectors
        @test symmetry_identity_tb.r_degeneracies == ordinary_identity_tb.r_degeneracies
        @test maximum(
            abs,
            symmetry_identity_tb.hamiltonian_r - ordinary_identity_tb.hamiltonian_r;
            init = 0.0,
        ) <= 1.0e-12
    end
end

@testset "Ordinary zero-U projected AMN gauge" begin
    fixture = synthetic_wannierization_fixture()
    extension = WANNIERIZATION_IMPLEMENTATION
    plan = extension.RepresentationPreparation.identity_wannier_plan(
        1,
        only(fixture.representation.operations),
    )
    compatibility = extension.RepresentationPreparation.no_symmetry_compatibility_contract(
        fixture.representation,
        1.0e-8,
    )
    amn = reshape(ComplexF64[0.6 + 0.2im, 0.8 - 0.1im, 0.3 - 0.5im, 0.7 + 0.4im], 2, 1, 2)
    original_amn = copy(amn)
    config = modified_wannierization_config(
        fixture.config;
        wannierization_mode = :ordinary,
        band_representation = nothing,
        initialization = :amn,
        amn_file = "synthetic.amn",
        frozen_min_ev = Inf,
        frozen_max_ev = -Inf,
        stage_controls = WANNIERIZATION.WannierizationStageControls(
            dis_num_iter = 3,
            num_iter = 0,
            dis_conv_tol = 1.0e-10,
            dis_conv_window = 20,
            conv_tol = 1.0e-10,
            conv_window = 20,
        ),
    )
    result = WANNIERIZATION._solve_wannierization_config(
        config,
        fixture.representation,
        fixture.eig,
        fixture.mmn,
        plan;
        amn,
        compatibility_report = compatibility,
    )
    @test result.status in (WANNIERIZATION.COMPLETED, WANNIERIZATION.MAX_ITERATIONS)
    @test result.restart_state.optimizer_state.u_steps == 0
    @test result.input_summary["localization_convergence"] == "SKIPPED_ZERO_STEPS"
    @test amn == original_amn
    for kpoint in 1:2
        frame = result.v_matrix[:, :, kpoint]
        @test frame' * frame ≈ Matrix{ComplexF64}(I, 1, 1) atol = 1.0e-12
    end
end

@testset "Wannierization output intervals do not alter numerics" begin
    fixture = synthetic_wannierization_fixture()
    default_result = WANNIERIZATION._solve_wannierization_config(
        fixture.config,
        fixture.representation,
        fixture.eig,
        fixture.mmn,
        fixture.plan,
    )
    interval_result = WANNIERIZATION._solve_wannierization_config(
        modified_wannierization_config(fixture.config; num_print_cycles = 50, num_dump_cycles = 0),
        fixture.representation,
        fixture.eig,
        fixture.mmn,
        fixture.plan,
    )
    @test interval_result.v_matrix == default_result.v_matrix
    @test interval_result.wannier_centers_cartesian == default_result.wannier_centers_cartesian
    @test interval_result.spreads_angstrom2 == default_result.spreads_angstrom2
    @test interval_result.history == default_result.history
    # Expert config solver rejects unsupported MPI, restart, periodic dumps, and observers.
    for (kw, expected_code) in (
        ((; parallel = :mpi), "WANNIERIZATION_MPI_UNSUPPORTED"),
        (
            (; initialization = :restart, restart_hdf5 = "old.wannierization.h5"),
            "WANNIERIZATION_RESTART_RETIRED",
        ),
        ((; restart_hdf5 = "old.wannierization.h5"), "WANNIERIZATION_RESTART_RETIRED"),
        ((; num_dump_cycles = 1), "WANNIERIZATION_PERIODIC_DUMP_UNSUPPORTED"),
        (
            (; iteration_observer = (args...) -> nothing),
            "WANNIERIZATION_ITERATION_OBSERVER_UNSUPPORTED",
        ),
    )
        err = try
            WANNIERIZATION._solve_wannierization_config(
                modified_wannierization_config(fixture.config; kw...),
                fixture.representation,
                fixture.eig,
                fixture.mmn,
                fixture.plan,
            )
            nothing
        catch exception
            exception
        end
        @test err isa ArgumentError
        @test occursin(expected_code, sprint(showerror, err))
    end
end
