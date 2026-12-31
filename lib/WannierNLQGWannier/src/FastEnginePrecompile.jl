# Tiny native-gauge fixtures stay in memory; disk helpers below are inferred only.
@setup_workload let
    grid = (2, 2, 2)
    nk, nn = 8, 6
    lattice = 3.0 * Matrix{Float64}(I, 3, 3)
    reciprocal = (2pi / 3.0) * Matrix{Float64}(I, 3, 3)
    indices = vec([(i, j, k) for i in 0:1, j in 0:1, k in 0:1])
    points = [index[axis] / 2 for index in indices, axis in 1:3]
    directions = ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1))
    neighbors = zeros(Int, nn, nk)
    shifts = zeros(Int, 3, nn, nk)
    for k in 1:nk, (neighbor, direction) in enumerate(directions)
        offset = ntuple(axis -> indices[k][axis] + direction[axis], 3)
        target = ntuple(axis -> mod(offset[axis], 2), 3)
        neighbors[neighbor, k] = only(findall(==(target), indices))
        shifts[:, neighbor, k] .= ntuple(axis -> div(offset[axis] - target[axis], 2), 3)
    end
    inputs = [
        FastWannierInput(
            nb,
            2,
            grid,
            false,
            2,
            1e-12,
            3,
            nb == 4 ? 2 : 0,
            1e-12,
            3,
            -10.0,
            10.0,
            -2.0,
            -1.0,
            0.5,
            lattice,
            reciprocal,
            points,
        ) for nb in (2, 4)
    ]
    energies = [
        IO.WannierEIG(
            nb,
            nk,
            [band - 2.5 + 0.1cos(2pi * points[k, 1]) for band in 1:nb, k in 1:nk],
        ) for nb in (2, 4)
    ]
    overlaps = IO.WannierMMN[]
    projections = IO.WannierAMN[]
    for nb in (2, 4)
        gauge = zeros(ComplexF64, nb, nb, nk)
        amn = zeros(ComplexF64, nb, 2, nk)
        for k in 1:nk
            theta = 0.12cos(2pi * points[k, 1]) + 0.07cos(2pi * points[k, 2])
            gauge[:, :, k] .= Matrix{ComplexF64}(I, nb, nb)
            gauge[1:2, 1:2, k] .= [cos(theta) -sin(theta); sin(theta) cos(theta)]
            trial = Matrix{ComplexF64}(I, nb, 2)
            delta = 0.05cos(2pi * points[k, 3])
            trial[1:2, :] .= [cos(delta) -sin(delta); sin(delta) cos(delta)]
            if nb == 4
                trial[3, 1] = 0.15
                trial[4, 2] = 0.1
            end
            amn[:, :, k] .= gauge[:, :, k] * trial
        end
        mmn = zeros(ComplexF64, nb, nb, nn, nk)
        for k in 1:nk, neighbor in 1:nn
            target = neighbors[neighbor, k]
            mmn[:, :, neighbor, k] .= gauge[:, :, k] * gauge[:, :, target]'
        end
        push!(overlaps, IO.WannierMMN(nb, nk, nn, mmn, neighbors, shifts))
        push!(projections, IO.WannierAMN(nb, nk, 2, amn))
    end

    # Inversion fixes all eight mesh points modulo G. Distinct s centers avoid
    # ambiguous center matching, and atomic-gauge sewing includes each G phase.
    identity = Matrix{Int}(I, 3, 3)
    operations = [
        SymmetryFoundation.SymmetryOperation(identity, zeros(3), Float64.(identity)),
        SymmetryFoundation.SymmetryOperation(-identity, zeros(3), -Float64.(identity)),
    ]
    basis = WannierProjection.WannierProjectionBasis(
        [
            WannierProjection.WannierProjectionBlock(
                "X",
                "s",
                [0.0 0.5; 0.0 0.5; 0.0 0.5],
                reshape([1, 2], 1, 2),
                repeat(Matrix{Float64}(I, 3, 3), 1, 1, 2),
                false,
            ),
        ],
        2,
        false,
    )
    mapping = repeat(reshape(collect(1:nk), 1, nk), 2, 1)
    representation_shifts = zeros(Int, 3, 2, nk)
    sewing = zeros(ComplexF64, 2, 2, 2, nk)
    sawf_mmn = zeros(ComplexF64, 2, 2, nn, nk)
    sawf_amn = zeros(ComplexF64, 2, 2, nk)
    for k in 1:nk
        representation_shifts[:, 2, k] .= round.(Int, -2 .* points[k, :])
        sewing[:, :, 1, k] .= Matrix{ComplexF64}(I, 2, 2)
        sewing[1, 1, 2, k] = 1
        sewing[2, 2, 2, k] = cis(2pi * sum(points[k, :]))
        sawf_amn[:, :, k] .= Matrix{ComplexF64}(I, 2, 2)
        for (neighbor, direction) in enumerate(directions)
            sawf_mmn[1, 1, neighbor, k] = 1
            sawf_mmn[2, 2, neighbor, k] = cis(-pi * sum(direction) / 2)
        end
    end
    representation = SymmetryFoundation.BandRepresentation(
        "1.0",
        :synthetic,
        false,
        lattice,
        reciprocal,
        grid,
        points,
        energies[1].data,
        operations,
        mapping,
        representation_shifts,
        sewing,
        ones(Int, 2, nk),
        collect(1:nk),
        collect(1:nk),
        ones(Int, nk),
    )
    mmn_sawf = IO.WannierMMN(2, nk, nn, sawf_mmn, neighbors, shifts)
    amn_sawf = IO.WannierAMN(2, nk, 2, sawf_amn)
    ascii = collect(codeunits("TOKEN -2 1.25D-1\n"))
    cursor = FastAsciiCursor([ascii; 0x00], 1, length(ascii), Ref(Ptr{UInt8}(0)))
    timings = (;
        read_ms = 0.0,
        init_ms = 0.0,
        disentangle_ms = 0.0,
        solve_ms = 0.0,
        tb_ms = 0.0,
        h5_ms = 0.0,
        summary_ms = 0.0,
        qualification_ms = 0.0,
        pure_compute_ms = 0.0,
        total_ms = 0.0,
    )
    summary = Dict{String, Any}(
        "case" => "precompile",
        "purpose" => "performance",
        "status" => "COMPLETED",
        "stop" => "STATIONARY_GRADIENT",
        "Z_steps" => 0,
        "z_steps" => 0,
        "disentangle_ms" => 0.0,
        "pure_compute_ms" => 0.0,
        "U_steps" => 0,
        "trials" => 0,
        "failed_trials" => 0,
        "initial_objective" => 0.0,
        "spreads" => zeros(2),
        "centers" => zeros(6),
        "final_omega_total_A2" => 0.0,
        "Julia_threads" => 1,
        "BLAS_threads" => 1,
        "MPI_initialized" => false,
        "engine" => "fast_wannier_engine_v1",
        "timings_ms" => timings,
    )

    @compile_workload begin
        @assert !_fast_mpi_initialized()
        first, last = _ascii_token!(cursor)
        @assert _ascii_equals(cursor.data, first, last, "token")
        @assert _parse_ascii_int(cursor) == -2
        @assert _parse_ascii_float(cursor) == 0.125
        _ascii_finish!(cursor)

        # Exercise the real WIN scanner in memory, including runtime keyword closures.
        win_text =
            "num_bands = 2\nnum_wann = 2\nmp_grid = 2 2 2\nsite_symmetry = .false.\nnum_iter = 2\nconv_tol = 1e-12\nconv_window = 3\ndis_num_iter = 0\ndis_conv_tol = 1e-12\ndis_conv_window = 3\ndis_win_min = -10\ndis_win_max = 10\ndis_froz_min = -2\ndis_froz_max = -1\ndis_mix_ratio = 0.5\nbegin unit_cell_cart\nangstrom\n3 0 0\n0 3 0\n0 0 3\nend unit_cell_cart\nbegin kpoints\n" *
            join((join(points[k, :], ' ') for k in 1:nk), '\n') *
            "\nend kpoints\n"
        win_bytes = collect(codeunits(win_text))
        win_cursor = FastAsciiCursor([win_bytes; 0x00], 1, length(win_bytes), Ref(Ptr{UInt8}(0)))
        parsed_input = Base.invokelatest(_fast_read_win, win_cursor)
        @assert parsed_input.mp_grid == grid

        input, eig, mmn, amn = inputs[1], energies[1], overlaps[1], projections[1]
        stencil = _fast_stencil(input, mmn)
        # Runtime dispatch also records closure specializations hidden by workload inference.
        Base.invokelatest(_fast_stencil, input, mmn)
        w = _fast_workspace(_fast_initial_frames(amn), nn)
        _fast_localize!(w, mmn, stencil, 2, 1e-12, 3)
        _fast_direction_spectrum!(w)
        _fast_rotations!(w, 0.0)
        _fast_trial_diagonals!(w, mmn)
        _fast_objective_diagonals!(w, w.trial_diag, stencil)
        _fast_commit_trial_links!(w, mmn)
        tb_full = _fast_tight_binding(input, w, eig, stencil, 1e-5, 2)

        input_dis, eig_dis = inputs[2], energies[2]
        mmn_dis, amn_dis = overlaps[2], projections[2]
        stencil_dis = _fast_stencil(input_dis, mmn_dis)
        # Cover both frozen and empty-frozen SMV branches and both damping regimes.
        for frozen_max in (-1.0, -3.0)
            windows = _fast_window_masks(eig_dis, 2, -10.0, 10.0, -2.0, frozen_max)
            dw = _fast_disentanglement_workspace(
                _fast_initial_disentanglement_frames(amn_dis, windows),
                windows,
                mmn_dis,
                stencil_dis,
            )
            _fast_disentangle!(dw, mmn_dis, stencil_dis, 2, 1e-12, 3, 1.0)
            _fast_disentangle!(dw, mmn_dis, stencil_dis, 2, 1e-12, 3, 0.5)
            _fast_extract_and_align_subspace!(dw.frames, eig_dis, amn_dis, windows)
            w_dis = _fast_workspace(dw.frames, nn)
            _fast_localize!(
                w_dis,
                mmn_dis,
                stencil_dis,
                2,
                1e-12,
                3;
                outer_indices = windows.outer,
                frozen_indices = windows.frozen,
            )
            _fast_tight_binding(input_dis, w_dis, eig_dis, stencil_dis, 1e-5, 2)
        end

        plan = WannierProjection.build_wannier_symmetry_plan(basis, operations)
        sym = _fast_unitary_star_gauge(input, representation, plan)
        w_sawf = _fast_workspace(_fast_initial_sawf_frames(amn_sawf, sym), nn)
        init_c = _fast_initial_sawf_centers(basis, representation)
        stencil_sawf = _fast_stencil(input, mmn_sawf)
        _fast_localize!(
            w_sawf,
            mmn_sawf,
            stencil_sawf,
            2,
            1e-12,
            3;
            symmetry = sym,
            initial_centers = init_c,
        )
        _fast_direction_spectrum!(w_sawf, sym)
        _fast_rotations!(w_sawf, 0.0, sym)
        _fast_trial_diagonals!(w_sawf, mmn_sawf)
        _fast_objective_diagonals!(w_sawf, w_sawf.trial_diag, stencil_sawf, sym)
        _fast_commit_trial_links!(w_sawf, mmn_sawf)
        _fast_tight_binding(input, w_sawf, eig, stencil_sawf, 1e-5, 2)

        # Two copies of the second target channel allow genuine 4 -> 2 SAWF SMV.
        sewing_dis = zeros(ComplexF64, 4, 4, 2, nk)
        sawf_dis_amn = zeros(ComplexF64, 4, 2, nk)
        sawf_dis_mmn = zeros(ComplexF64, 4, 4, nn, nk)
        for k in 1:nk
            sawf_dis_amn[1, 1, k] = 1.0
            sawf_dis_amn[2, 2, k] = 1.0
            sawf_dis_amn[3, 2, k] = 0.15
            for op in 1:2
                sewing_dis[1, 1, op, k] = sewing[1, 1, op, k]
                sewing_dis[2, 2, op, k] = sewing[2, 2, op, k]
                sewing_dis[3, 3, op, k] = sewing[2, 2, op, k]
                sewing_dis[4, 4, op, k] = 1.0
            end
            for n in 1:nn
                sawf_dis_mmn[1, 1, n, k] = sawf_mmn[1, 1, n, k]
                sawf_dis_mmn[2, 2, n, k] = sawf_mmn[2, 2, n, k]
                sawf_dis_mmn[3, 3, n, k] = sawf_mmn[2, 2, n, k]
                sawf_dis_mmn[4, 4, n, k] = 1.0
            end
        end
        representation_dis = SymmetryFoundation.BandRepresentation(
            "1.0",
            :synthetic,
            false,
            lattice,
            reciprocal,
            grid,
            points,
            eig_dis.data,
            operations,
            mapping,
            representation_shifts,
            sewing_dis,
            ones(Int, 4, nk),
            collect(1:nk),
            collect(1:nk),
            ones(Int, nk),
        )
        sym_dis = _fast_unitary_star_gauge(input_dis, representation_dis, plan)
        mmn_dis_sawf = IO.WannierMMN(4, nk, nn, sawf_dis_mmn, neighbors, shifts)
        amn_dis_sawf = IO.WannierAMN(4, nk, 2, sawf_dis_amn)
        for frozen_max in (-3.0, -1.0)
            windows = _fast_window_masks(eig_dis, 2, -10.0, 1.0, -2.0, frozen_max)
            initialized = _fast_initial_sawf_disentanglement_frames(amn_dis_sawf, windows, sym_dis)
            sw = _fast_sawf_disentanglement_workspace(
                initialized.z_frames,
                windows,
                mmn_dis_sawf,
                stencil_dis,
                sym_dis,
            )
            for ratio in (1.0, 0.5)
                _fast_sawf_disentangle!(sw, mmn_dis_sawf, stencil_dis, sym_dis, 2, 1e-12, 3, ratio)
            end
            _fast_extract_and_align_sawf_subspace!(
                sw.dw.frames,
                amn_dis_sawf,
                windows,
                sym_dis;
                reference_frames = initialized.frames,
            )
            w_dis_sawf = _fast_workspace(sw.dw.frames, nn)
            _fast_localize!(
                w_dis_sawf,
                mmn_dis_sawf,
                stencil_dis,
                2,
                1e-12,
                3;
                symmetry = sym_dis,
                initial_centers = init_c,
                outer_indices = windows.outer,
                frozen_indices = windows.frozen,
            )
        end

        # Grey spinor corepresentations exercise full-band and both frozen SMV branches.
        theta = ComplexF64[0 1; -1 0]
        magnetic_operations = [
            SymmetryFoundation.SymmetryOperation(identity, zeros(3), Float64.(identity)),
            SymmetryFoundation.SymmetryOperation(identity, zeros(3), Float64.(identity), true),
        ]
        for (nb, nw, nf) in ((2, 2, 0), (4, 2, 0), (6, 4, 2))
            magnetic_input = FastWannierInput(
                nb,
                nw,
                grid,
                true,
                2,
                1e-12,
                3,
                2,
                1e-12,
                3,
                -10.0,
                10.0,
                -10.0,
                -1.0,
                0.5,
                lattice,
                reciprocal,
                points,
            )
            targets = zeros(ComplexF64, nw, nw, 2)
            targets[:, :, 1] = Matrix{ComplexF64}(I, nw, nw)
            for first in 1:2:nw
                targets[first:(first + 1), first:(first + 1), 2] = theta
            end
            magnetic_plan = SymmetryFoundation.WannierSymmetryPlan(
                magnetic_operations,
                targets,
                zeros(Int, 3, nw, 2),
            )
            sewing_magnetic = zeros(ComplexF64, nb, nb, 2, nk)
            amn_magnetic = zeros(ComplexF64, nb, nw, nk)
            mmn_magnetic = zeros(ComplexF64, nb, nb, nn, nk)
            for k in 1:nk
                sewing_magnetic[:, :, 1, k] = Matrix{ComplexF64}(I, nb, nb)
                for first in 1:2:nb
                    sewing_magnetic[first:(first + 1), first:(first + 1), 2, k] = theta
                end
                amn_magnetic[1:nw, :, k] = Matrix{ComplexF64}(I, nw, nw)
                for n in 1:nn
                    mmn_magnetic[:, :, n, k] = Matrix{ComplexF64}(I, nb, nb)
                end
            end
            magnetic_rep = SymmetryFoundation.BandRepresentation(
                "1.0",
                :synthetic,
                true,
                lattice,
                reciprocal,
                grid,
                points,
                zeros(nb, nk),
                magnetic_operations,
                mapping,
                zeros(Int, 3, 2, nk),
                sewing_magnetic,
                ones(Int, nb, nk),
                collect(1:nk),
                collect(1:nk),
                ones(Int, nk),
            )
            magnetic_sym = _fast_star_gauge(magnetic_input, magnetic_rep, magnetic_plan)
            magnetic_amn = IO.WannierAMN(nb, nk, nw, amn_magnetic)
            magnetic_mmn = IO.WannierMMN(nb, nk, nn, mmn_magnetic, neighbors, shifts)
            magnetic_stencil = _fast_stencil(magnetic_input, magnetic_mmn)
            if nb == nw
                magnetic_frames = _fast_initial_sawf_frames(magnetic_amn, magnetic_sym)
            else
                magnetic_windows = (;
                    outer = [collect(1:nb) for k in 1:nk],
                    frozen = [collect(1:nf) for k in 1:nk],
                    free = [collect((nf + 1):nb) for k in 1:nk],
                )
                initialized = _fast_initial_sawf_disentanglement_frames(
                    magnetic_amn,
                    magnetic_windows,
                    magnetic_sym,
                )
                magnetic_sw = _fast_sawf_disentanglement_workspace(
                    initialized.z_frames,
                    magnetic_windows,
                    magnetic_mmn,
                    magnetic_stencil,
                    magnetic_sym,
                )
                _fast_sawf_disentangle!(
                    magnetic_sw,
                    magnetic_mmn,
                    magnetic_stencil,
                    magnetic_sym,
                    2,
                    1e-12,
                    3,
                    0.5,
                )
                magnetic_frames = magnetic_sw.dw.frames
                _fast_extract_and_align_sawf_subspace!(
                    magnetic_frames,
                    magnetic_amn,
                    magnetic_windows,
                    magnetic_sym;
                    reference_frames = initialized.frames,
                )
            end
            magnetic_w = _fast_workspace(magnetic_frames, nn)
            _fast_localize!(
                magnetic_w,
                magnetic_mmn,
                magnetic_stencil,
                2,
                1e-12,
                3;
                symmetry = magnetic_sym,
            )
            _fast_direction_spectrum!(magnetic_w, magnetic_sym)
            _fast_rotations!(magnetic_w, 0.125, magnetic_sym)
        end

        operators = Dict{Core.RealSpaceOperatorKind, Core.RealSpaceOperator}(
            Core.REAL_SPACE_HAMILTONIAN => Core.RealSpaceOperator(
                Core.RealSpaceOperatorSymmetrySpec(Core.REAL_SPACE_HAMILTONIAN, 0, 1, 1),
                tb_full.r_vectors,
                tb_full.hamiltonian_r,
            ),
            Core.REAL_SPACE_POSITION => Core.RealSpaceOperator(
                Core.RealSpaceOperatorSymmetrySpec(Core.REAL_SPACE_POSITION, 1, -1, 1),
                tb_full.r_vectors,
                tb_full.position_r,
            ),
        )
        fractional = w.centers * inv(input.real_lattice)
        geometry = Dict{String, Any}(
            "wannier_center_policy" => "validate",
            "real_space_replica_policy" => "minimum_distance",
            "minimum_distance_materialized" => true,
            "mp_grid" => collect(input.mp_grid),
            "wigner_seitz_tolerance" => 1e-5,
            "wigner_seitz_search_size" => 2,
            "raw_wannier_centers_cartesian" => w.centers,
            "raw_wannier_centers_fractional" => fractional,
            "final_wannier_centers_cartesian" => w.centers,
            "final_wannier_centers_fractional" => fractional,
            "center_alignment_lattice_shifts" => zeros(Int, size(w.centers)),
            "replica_mapping_reference" => "embedded-materialized-r-vectors/no-content-authentication",
        )
        JSON3.write(IOBuffer(), summary)

        # Inference requests never invoke parsers or the atomic disk writers.
        precompile(_fast_read_win, (String,))
        precompile(_fast_read_eig, (String, Int, Int))
        precompile(_fast_read_mmn, (String,))
        precompile(_fast_read_amn, (String,))
        precompile(
            _fast_write_model,
            (String, FastWannierInput, FastGaugeWorkspace, typeof(tb_full), Float64, Int),
        )
        precompile(_fast_write_summary, (String, Dict{String, Any}))
        precompile(JSON3.write, (IOStream, Dict{String, Any}))
        # Core here names the project operator layer, so qualify Julia's kwcall.
        precompile(
            Tuple{
                typeof(Base.Core.kwcall),
                NamedTuple{
                    (:overwrite, :content_authentication, :geometry, :provenance, :eligibility),
                    Tuple{Bool, Bool, typeof(geometry), Dict{String, Any}, Dict{String, Any}},
                },
                typeof(IO.write_real_space_operator_bundle),
                String,
                Matrix{Float64},
                Vector{Int},
                typeof(operators),
            },
        )
        # Infer public keyword entrypoints; no parser, directory or disk writer runs here.
        minimal = (; win_file = "", eig_file = "", mmn_file = "", amn_file = "", output_dir = "")
        ordinary = (; minimal..., case_name = "case", purpose = :performance)
        sawf_basis = (; ordinary..., band_representation = representation, projection_basis = basis)
        sawf_plan = (; ordinary..., band_representation = representation, symmetry_plan = plan)
        defaults = (;
            band_representation = nothing,
            symmetry_plan = nothing,
            projection_basis = nothing,
            num_iter = nothing,
            conv_tol = nothing,
            conv_window = nothing,
            dis_num_iter = nothing,
            dis_conv_tol = nothing,
            dis_conv_window = nothing,
            dis_win_min = nothing,
            dis_win_max = nothing,
            dis_froz_min = nothing,
            dis_froz_max = nothing,
            dis_mix_ratio = nothing,
            symmetry_tolerance = 1e-8,
            covariance_tolerance = 1e-9,
            wigner_seitz_tolerance = 1e-5,
            wigner_seitz_search_size = 3,
            write_model_h5 = true,
            write_summary_json = true,
            checkpoint_writer = nothing,
        )
        full = (; ordinary..., defaults...)
        for keywords in (
            minimal,
            ordinary,
            (; ordinary..., conv_window = 3),
            sawf_basis,
            sawf_plan,
            (; sawf_plan..., covariance_tolerance = 1e-9),
            full,
            (; full..., conv_window = 3),
            (; full..., band_representation = representation, projection_basis = basis),
            (; full..., band_representation = representation, symmetry_plan = plan),
        )
            precompile(
                Tuple{
                    typeof(Base.Core.kwcall),
                    typeof(keywords),
                    typeof(construct_wannier_functions_fast),
                },
            )
        end
        precompile(
            Tuple{
                typeof(Base.Core.kwcall),
                NamedTuple{
                    (
                        :overwrite,
                        :content_authentication,
                        :paired_tb_file,
                        :paired_tb_expected_state,
                        :paired_tb_writer,
                        :return_receipt,
                        :provenance,
                        :geometry,
                        :eligibility,
                    ),
                    Tuple{
                        Bool,
                        Bool,
                        Nothing,
                        Nothing,
                        Nothing,
                        Bool,
                        Dict{String, Any},
                        typeof(geometry),
                        Dict{String, Any},
                    },
                },
                typeof(IO._ext_write_real_space_operator_bundle),
                String,
                Matrix{Float64},
                Vector{Int},
                typeof(operators),
            },
        )
        @assert !_fast_mpi_initialized()
    end
end
