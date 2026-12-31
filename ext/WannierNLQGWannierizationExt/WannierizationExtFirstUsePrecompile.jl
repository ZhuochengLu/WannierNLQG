using PrecompileTools: @compile_workload
import WannierNLQG
import HDF5
import LinearAlgebra
import MPI

# Compile expert entry signatures without executing file writes or MPI initialization.
@compile_workload begin
    if WannierizationInternalSupport.WannierNLQG.FIRST_USE_WORKLOAD_ENABLED
        # Infer public dispatch and the latest-world driver without invoking I/O.
        fast_keyword_names = (
            :win_file,
            :eig_file,
            :mmn_file,
            :amn_file,
            :output_dir,
            :case_name,
            :purpose,
            :band_representation,
            :symmetry_plan,
            :projection_basis,
            :num_iter,
            :conv_tol,
            :conv_window,
            :dis_num_iter,
            :dis_conv_tol,
            :dis_conv_window,
            :dis_win_min,
            :dis_win_max,
            :dis_froz_min,
            :dis_froz_max,
            :dis_mix_ratio,
            :symmetry_tolerance,
            :covariance_tolerance,
            :wigner_seitz_tolerance,
            :wigner_seitz_search_size,
            :write_model_h5,
            :write_summary_json,
        )
        for symmetry_types in (
            (Nothing, Nothing, Nothing),
            (
                WannierNLQG.SymmetryFoundation.BandRepresentation,
                Nothing,
                WannierNLQG.WannierProjection.WannierProjectionBasis,
            ),
            (
                WannierNLQG.SymmetryFoundation.BandRepresentation,
                WannierNLQG.SymmetryFoundation.WannierSymmetryPlan,
                Nothing,
            ),
        )
            keyword_type = NamedTuple{
                fast_keyword_names,
                Tuple{
                    String,
                    String,
                    String,
                    String,
                    String,
                    String,
                    Symbol,
                    symmetry_types...,
                    Nothing,
                    Nothing,
                    Nothing,
                    Nothing,
                    Nothing,
                    Nothing,
                    Nothing,
                    Nothing,
                    Nothing,
                    Nothing,
                    Nothing,
                    Float64,
                    Float64,
                    Float64,
                    Int,
                    Bool,
                    Bool,
                },
            }
            precompile(
                Tuple{
                    typeof(Core.kwcall),
                    keyword_type,
                    typeof(FastWannierEngine.construct_wannier_functions_fast),
                },
            )
            precompile(
                Tuple{
                    typeof(Core.kwcall),
                    keyword_type,
                    typeof(Base.invokelatest),
                    typeof(FastWannierEngine.construct_wannier_functions_fast),
                },
            )
            precompile(
                Tuple{
                    typeof(Core.kwcall),
                    keyword_type,
                    typeof(WannierNLQG.Wannierization.construct_wannier_functions_fast),
                },
            )
        end
        for keyword_type in (
            NamedTuple{
                (:win_file, :eig_file, :mmn_file, :amn_file, :output_dir),
                Tuple{String, String, String, String, String},
            },
            NamedTuple{
                (:win_file, :eig_file, :mmn_file, :amn_file, :output_dir, :case_name, :purpose),
                Tuple{String, String, String, String, String, String, Symbol},
            },
            NamedTuple{
                (
                    :win_file,
                    :eig_file,
                    :mmn_file,
                    :amn_file,
                    :output_dir,
                    :case_name,
                    :purpose,
                    :band_representation,
                    :projection_basis,
                ),
                Tuple{
                    String,
                    String,
                    String,
                    String,
                    String,
                    String,
                    Symbol,
                    WannierNLQG.SymmetryFoundation.BandRepresentation,
                    WannierNLQG.WannierProjection.WannierProjectionBasis,
                },
            },
            NamedTuple{
                (
                    :win_file,
                    :eig_file,
                    :mmn_file,
                    :amn_file,
                    :output_dir,
                    :case_name,
                    :purpose,
                    :band_representation,
                    :symmetry_plan,
                ),
                Tuple{
                    String,
                    String,
                    String,
                    String,
                    String,
                    String,
                    Symbol,
                    WannierNLQG.SymmetryFoundation.BandRepresentation,
                    WannierNLQG.SymmetryFoundation.WannierSymmetryPlan,
                },
            },
        )
            precompile(
                Tuple{
                    typeof(Core.kwcall),
                    keyword_type,
                    typeof(WannierNLQG.Wannierization.construct_wannier_functions_fast),
                },
            )
        end
        # Four-trigger WannierNLQGWannierizationExt (MPI, HDF5, JSON3, EzXML)
        # must remain strictly Spglib-free during precompilation and runtime
        # activation. The Spglib-free ordinary/PDWF solver, fast-engine, and
        # tight-binding export workload below exercises FastWannierEngine and
        # OperatorExport directly with an identity BandRepresentation (never
        # invoking SymmetryFoundation's Spglib-backed contract validator).
        # First successful expert calls in the frozen two-k-point fixtures:
        # generate_qe_paw_spn and prepare_full_uiu_derivative_operator_bundle.
        # Compile only; neither native operator nor provenance file is written.
        # Public QE kwcall is covered by the actual two-k-point workload.
        precompile(
            Tuple{
                typeof(Core.kwcall),
                NamedTuple{
                    (
                        :output_spn_file,
                        :provenance_json,
                        :oracle_spn_file,
                        :thresholds,
                        :require_oracle,
                        :formatted,
                        :overwrite,
                        :max_cached_wavefunction_kpoints,
                        :execution,
                    ),
                    Tuple{
                        String,
                        String,
                        Nothing,
                        WannierNLQG.Wannierization.VASPPAWSPNThresholds,
                        Bool,
                        Bool,
                        Bool,
                        Int64,
                        WannierNLQG.Wannierization.WavefunctionPreparationExecutionConfig,
                    },
                },
                typeof(PAWMatrixElements.generate_qe_paw_spn),
                WannierNLQG.SymmetryFoundation.QuantumEspressoWavefunctionSource,
                String,
            },
        )
        precompile(
            WannierNLQG.Wannierization.prepare_full_uiu_derivative_operator_bundle,
            (WannierNLQG.Wannierization.FullUIUDerivativeOperatorBundleConfig,),
        )
        precompile(
            OperatorExport.prepare_full_uiu_derivative_operator_bundle,
            (WannierNLQG.Wannierization.FullUIUDerivativeOperatorBundleConfig,),
        )
    end
end

# Write a minimal 4-band -> 2-Wannier 2x2x2 external fixture and run Spglib-free
# ordinary + PDWF solver, fast-engine, and tight-binding export workloads.
function _precompile_external_wannier_and_pdwf_workload()
    WannierNLQG._first_use_require_serial()
    w = WannierNLQG.Wannierization
    wp = WannierNLQG.WannierProjection
    wio = WannierNLQG.IO
    root = mktempdir()
    try
        nx, ny, nz = 2, 2, 2
        nk = nx * ny * nz
        nb, nw, nn = 4, 2, 6
        kpoints = Matrix{Float64}(undef, nk, 3)
        k_index = Dict{NTuple{3, Int}, Int}()
        idx = 0
        for ix in 0:(nx - 1), iy in 0:(ny - 1), iz in 0:(nz - 1)
            idx += 1
            kpoints[idx, 1] = ix / nx
            kpoints[idx, 2] = iy / ny
            kpoints[idx, 3] = iz / nz
            k_index[(ix, iy, iz)] = idx
        end
        energies = Matrix{Float64}(undef, nb, nk)
        eigvecs = Array{ComplexF64, 3}(undef, nb, nb, nk)
        raw_amn = zeros(ComplexF64, nb, nw, nk)
        for k in 1:nk
            kx, ky, kz = 2.0 * pi .* (kpoints[k, 1], kpoints[k, 2], kpoints[k, 3])
            c = cos(kx) + cos(ky) + cos(kz)
            s = sin(kx) + 0.5 * sin(ky)
            v23 = 0.35 + 0.25 * (1.0 - cos(kx)) + 0.15im * s
            h = ComplexF64[
                (-3.0 - 0.45 * c) 0.05 0.0 0.04
                0.05 (-0.5 + 0.35 * c) v23 0.0
                0.0 conj(v23) (1.6 - 0.30 * c) 0.02
                0.04 0.0 0.02 (5.5 + 0.25 * c)
            ]
            fact = LinearAlgebra.eigen(LinearAlgebra.Hermitian(h))
            energies[:, k] .= fact.values
            eigvecs[:, :, k] .= fact.vectors
            for n in 1:nb, j in 1:nw
                raw_amn[n, j, k] = conj(fact.vectors[j, n]) * 0.98
            end
        end
        b_dirs = ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1))
        neighbors = Matrix{Int}(undef, nn, nk)
        rec_shifts = zeros(Int, 3, nn, nk)
        mmn_data = Array{ComplexF64, 4}(undef, nb, nb, nn, nk)
        idx = 0
        for ix in 0:(nx - 1), iy in 0:(ny - 1), iz in 0:(nz - 1)
            idx += 1
            for (nb_i, (dx, dy, dz)) in enumerate(b_dirs)
                tgt = k_index[(mod(ix + dx, nx), mod(iy + dy, ny), mod(iz + dz, nz))]
                neighbors[nb_i, idx] = tgt
                rec_shifts[1, nb_i, idx] = fld(ix + dx, nx)
                rec_shifts[2, nb_i, idx] = fld(iy + dy, ny)
                rec_shifts[3, nb_i, idx] = fld(iz + dz, nz)
                mmn_data[:, :, nb_i, idx] .= eigvecs[:, :, idx]' * eigvecs[:, :, tgt]
            end
        end
        win_file = joinpath(root, "case.win")
        eig_file = joinpath(root, "case.eig")
        mmn_file = joinpath(root, "case.mmn")
        amn_file = joinpath(root, "case.amn")
        open(win_file, "w") do io
            println(io, "num_bands = 4\nnum_wann = 2\nmp_grid = 2 2 2")
            println(
                io,
                "begin unit_cell_cart\nang\n4.0 0.0 0.0\n0.0 4.0 0.0\n0.0 0.0 4.0\nend unit_cell_cart",
            )
            println(io, "begin atoms_frac\nX 0.0 0.0 0.0\nend atoms_frac")
            println(io, "begin projections\nX:s\nX:pz\nend projections")
            println(io, "begin kpoints")
            for k in 1:nk
                println(io, kpoints[k, 1], " ", kpoints[k, 2], " ", kpoints[k, 3])
            end
            println(io, "end kpoints")
        end
        open(eig_file, "w") do io
            for k in 1:nk, b in 1:nb
                println(io, b, " ", k, " ", repr(energies[b, k]))
            end
        end
        wio.write_wannier_mmn(mmn_file, wio.WannierMMN(nb, nk, nn, mmn_data, neighbors, rec_shifts))
        open(amn_file, "w") do io
            println(io, "precompile raw amn\n$(nb) $(nk) $(nw)")
            for k in 1:nk, j in 1:nw, b in 1:nb
                v = raw_amn[b, j, k]
                println(io, b, " ", j, " ", k, " ", repr(real(v)), " ", repr(imag(v)))
            end
        end

        eig = wio.read_wannier_eig(eig_file)
        mmn = wio.read_wannier_mmn(mmn_file)
        amn_obj = wio.read_wannier_amn(amn_file)
        proj = wp.build_wannier_projection_basis(win_file)
        controls = w.WannierizationStageControls(
            dis_num_iter = 2,
            num_iter = 2,
            dis_conv_tol = 0.0,
            conv_tol = 0.0,
            dis_conv_window = 3,
            conv_window = 0,
        )
        runtime_cfg =
            w.WannierizationRuntimeConfig(num_print_cycles = 100, detailed_progress = false)
        ckpt_cfg = w.WannierizationCheckpointConfig(checkpoint_hdf5 = nothing, num_dump_cycles = 0)

        # 1. Ordinary external Wannierization via Spglib-free identity representation + FastWannierEngine.
        ordinary_cfg = w.WannierizationConfig(
            input = w.WannierizationInputConfig(
                wannierization_mode = :ordinary,
                win_file = win_file,
                eig_file = eig_file,
                mmn_file = mmn_file,
                amn_file = amn_file,
                projection_basis = proj,
                num_wannier = nw,
                outer_min_ev = -5.0,
                outer_max_ev = 4.0,
                frozen_min_ev = -5.0,
                frozen_max_ev = -0.2,
                degeneracy_tolerance_ev = 0.005,
            ),
            solver = w.WannierizationSolverConfig(
                initialization = :amn,
                parallel = :serial,
                z_mix_ratio = 0.5,
                stage_controls = controls,
            ),
            runtime = runtime_cfg,
            checkpoint = ckpt_cfg,
            output = w.WannierizationOutputConfig(
                model_file = joinpath(root, "ordinary.h5"),
                write_model_tb = false,
                tb_output_formats = (),
            ),
        )
        rep = RepresentationPreparation.identity_band_representation(ordinary_cfg, proj, eig)
        plan = RepresentationPreparation.identity_wannier_plan(nw, only(rep.operations))
        res_ord = FastWannierEngine.solve_wannierization_config(
            ordinary_cfg,
            rep,
            eig,
            mmn,
            plan;
            amn = amn_obj,
        )
        @assert all(isfinite, res_ord.spreads_angstrom2)
        tb_model = OperatorExport.build_wannier_tight_binding_model(res_ord, eig, mmn)
        @assert all(isfinite, tb_model.hamiltonian_r)

        # 2. PDWF automatic projectability disentanglement via Spglib-free FastWannierEngine.
        pdwf_cfg = w.WannierizationConfig(
            input = w.WannierizationInputConfig(
                wannierization_mode = :ordinary,
                win_file = win_file,
                eig_file = eig_file,
                mmn_file = mmn_file,
                amn_file = amn_file,
                projection_basis = proj,
                num_wannier = nw,
                dis_proj_auto = true,
            ),
            solver = w.WannierizationSolverConfig(
                initialization = :amn,
                initialization_backend = w.ProjectabilityDisentanglementInitialization(),
                parallel = :serial,
                z_mix_ratio = 0.5,
                stage_controls = controls,
            ),
            runtime = runtime_cfg,
            checkpoint = ckpt_cfg,
            output = w.WannierizationOutputConfig(
                model_file = nothing,
                write_model_tb = false,
                tb_output_formats = (),
            ),
        )
        res_pdwf = FastWannierEngine.solve_wannierization_config(
            pdwf_cfg,
            rep,
            eig,
            mmn,
            plan;
            amn = amn_obj,
            raw_amn = amn_obj,
        )
        @assert all(isfinite, res_pdwf.spreads_angstrom2)

        # 3. Direct fast-engine public API (including Packed HDF5 & JSON summary export).
        fast_dir = mkpath(joinpath(root, "fast_out"))
        fast_res = FastWannierEngine.construct_wannier_functions_fast(;
            win_file = win_file,
            eig_file = eig_file,
            mmn_file = mmn_file,
            amn_file = amn_file,
            output_dir = fast_dir,
            case_name = "precompile_fast",
            purpose = :performance,
            dis_win_min = -5.0,
            dis_win_max = 4.0,
            dis_froz_min = -5.0,
            dis_froz_max = -0.2,
            dis_mix_ratio = 0.5,
            dis_num_iter = 2,
            num_iter = 2,
            dis_conv_tol = 0.0,
            conv_tol = 0.0,
            dis_conv_window = 3,
            conv_window = -1,
            write_model_h5 = true,
            write_summary_json = true,
        )
        @assert all(isfinite, fast_res.spreads)
        @assert !MPI.Initialized()
        @assert WannierNLQG.Runtime.ACTIVE_PROGRESS[] === nothing
        @assert !any(k -> k.name == "Spglib", keys(Base.loaded_modules)) "4-trigger Wannierization precompile must not load Spglib"
    finally
        rm(root; recursive = true, force = true)
    end
    return nothing
end

if WannierizationInternalSupport.WannierNLQG.FIRST_USE_WORKLOAD_ENABLED
    WannierNLQG._first_use_with_inferred_tagging() do
        @compile_workload begin
            precompile(_precompile_external_wannier_and_pdwf_workload, ())
            redirect_stdout(devnull) do
                redirect_stderr(devnull) do
                    _precompile_external_wannier_and_pdwf_workload()
                end
            end
        end
    end
end

# Portable signatures above use the current public interfaces.
# Historical compiler captures below await same-source 1.2 qualification.
