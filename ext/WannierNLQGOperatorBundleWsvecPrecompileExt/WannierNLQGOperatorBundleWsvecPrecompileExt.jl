# Lazy paired-wsvec HDF5 operator-bundle precompile extension (Unit 3B of 4).
# Triggered automatically alongside `WannierNLQGOperatorBundlePrecompileExt` when
# `HDF5` and `JSON3` load on first operator-bundle access; never eagerly loaded by
# `using WannierNLQG`.
# Compiles paired `wsvec` + `policy="minimum_distance"` Packed HDF5 workloads across
# all four operator-demand closures (covering all 46 HDF5 `examples/tasks/*.jl`
# scripts) via public `WannierNLQG.run(cfg)` in a separate compilation process from
# standalone `policy="input"` (`MMAP3`) runs so every unit stays <= 4.5 GiB RSS.
module WannierNLQGOperatorBundleWsvecPrecompileExt

import WannierNLQGBase
import WannierNLQGResponses
import MPI
import HDF5
import JSON3
using WannierNLQG
using PrecompileTools: @setup_workload, @compile_workload

# Run paired wsvec + Packed HDF5 (`policy="minimum_distance"`) representative workloads
# covering all four operator-demand closures via public `WannierNLQG.run(cfg)`.
function _operator_bundle_wsvec_precompile_workload()
    WannierNLQG._first_use_require_serial()
    pkg_root = normpath(joinpath(@__DIR__, "..", ".."))
    fixture_dir = joinpath(pkg_root, "examples", "fixtures", "synthetic_runtime")
    h5_path = joinpath(fixture_dir, "synthetic_operators.h5")
    tb_path = joinpath(fixture_dir, "synthetic_tb.dat")
    wsvec_path = joinpath(fixture_dir, "synthetic_wsvec.dat")
    root = mktempdir()
    try
        op_cfgs = WannierNLQG._first_use_operator_configs(
            joinpath(root, "wsvec_closures");
            operator_bundle_files = (ordinary = h5_path, zeeman = h5_path),
        )
        wsvec_model = op_cfgs.optical.model
        wsvec_mesh = BZMesh(k_mesh = (1, 1), spatial_dimension = 2)
        wsvec_slice = KSlice(
            k_mesh = (2, 2),
            spatial_dimension = 2,
            origin = (0.137, 0.079, 0.0),
            vector_1 = (1.0, 0.0, 0.0),
            vector_2 = (0.0, 1.0, 0.0),
        )

        # Extend spin-velocity wsvec closures to cover v1.3.0 SHC/ACSHC/SHCK/ACSHCK.
        wsvec_shc_tasks = TaskSpec[
            op_cfgs.spin.tasks...,
            TaskSpec(
                id = "ws_shc",
                quantity = "SHC",
                method = "Conventional",
                physics = SpinHallParameters(
                    fermi_energies = Float64[-0.5, 0.0],
                    temperature = 0.0,
                    broadening_ev = 0.02,
                    input_semantics = :complete_spin_velocity,
                ),
                numerics = Numerics(denominator_regularization = 0.001),
                observable = FullTensor(),
            ),
            TaskSpec(
                id = "ws_acshc",
                quantity = "ACSHC",
                method = "Conventional",
                physics = ACSpinHallParameters(
                    photon_energies = Float64[0.5, 1.5],
                    fermi_energy = 0.0,
                    temperature = 0.0,
                    broadening_ev = 0.05,
                    input_semantics = :complete_spin_velocity,
                ),
                numerics = Numerics(denominator_regularization = 0.001),
                observable = FullTensor(),
            ),
        ]
        wsvec_spin_full = TaskConfig(
            model = wsvec_model,
            sampling = wsvec_mesh,
            tasks = wsvec_shc_tasks,
            execution = ExecutionOptions(fourier_backend = "direct"),
            output = OutputOptions(
                output_root = joinpath(root, "ws_spin_full"),
                system_name = "precompile",
                progress_enabled = false,
                response_output_digits = 17,
            ),
        )
        wsvec_shck_tasks = TaskSpec[
            op_cfgs.spin_slice.tasks...,
            TaskSpec(
                id = "ws_shck",
                quantity = "SHCK",
                method = "Conventional",
                physics = SpinHallParameters(
                    fermi_energies = Float64[0.0],
                    temperature = 0.0,
                    broadening_ev = 0.02,
                    input_semantics = :complete_spin_velocity,
                ),
                numerics = Numerics(denominator_regularization = 0.001),
                observable = KSliceSelection(component = TensorComponent(1, 2, 3)),
            ),
            TaskSpec(
                id = "ws_acshck",
                quantity = "ACSHCK",
                method = "Conventional",
                physics = ACSpinHallParameters(
                    photon_energies = Float64[0.5],
                    fermi_energy = 0.0,
                    temperature = 0.0,
                    broadening_ev = 0.05,
                    input_semantics = :complete_spin_velocity,
                ),
                numerics = Numerics(denominator_regularization = 0.001),
                observable = KSliceSelection(component = TensorComponent(1, 2, 3)),
            ),
        ]
        wsvec_spin_slice_full = TaskConfig(
            model = wsvec_model,
            sampling = wsvec_slice,
            tasks = wsvec_shck_tasks,
            execution = ExecutionOptions(fourier_backend = "direct"),
            output = OutputOptions(
                output_root = joinpath(root, "ws_spin_slice_full"),
                system_name = "precompile",
                progress_enabled = false,
                response_output_digits = 17,
            ),
        )

        # Single-task wsvec Gaussian SC direct & mixed (matches examples/tasks & mixed wsvec).
        wsvec_sc_gauss = TaskSpec(
            id = "ws_sc_gauss",
            quantity = "SC",
            method = "Conventional",
            physics = OpticalParameters(
                photon_energies = [0.5, 1.5],
                fermi_energy = 0.0,
                temperature = 0.0,
            ),
            numerics = Numerics(
                broadening = 0.06,
                broadening_type = "Gaussian",
                transition_window_factor = 5.0,
                denominator_regularization = 0.001,
                band_window_size = -1,
            ),
            observable = FullTensor(),
        )
        wsvec_sc_direct = TaskConfig(
            model = ModelInput(
                case_root = pkg_root,
                model_file = tb_path,
                real_space_operator_bundle_file = h5_path,
                real_space_replica_policy = "minimum_distance",
                wsvec_file = wsvec_path,
                mp_grid = (2, 1, 1),
                wannier_center_convention = "Convention_II",
            ),
            sampling = wsvec_mesh,
            tasks = [wsvec_sc_gauss],
            execution = ExecutionOptions(fourier_backend = "direct"),
            output = OutputOptions(
                output_root = joinpath(root, "ws_sc_gauss_dir"),
                system_name = "precompile",
                progress_enabled = true,
                progress_percent_interval = 100,
                progress_verbosity = "quiet",
                response_output_digits = 17,
            ),
        )
        wsvec_sc_mixed = TaskConfig(
            model = wsvec_model,
            sampling = BZMesh(k_mesh = (4, 4, 1), spatial_dimension = 3),
            tasks = [wsvec_sc_gauss],
            execution = ExecutionOptions(
                fourier_backend = "mixed",
                NKdiv = (2, 2, 1),
                NKFFT = (2, 2, 1),
            ),
            output = OutputOptions(
                output_root = joinpath(root, "ws_sc_gauss_mix"),
                system_name = "precompile",
                progress_enabled = false,
                response_output_digits = 17,
            ),
        )

        # Combine KSlice tasks that share an identical operator-demand closure to avoid
        # redundant driver specializations while exercising every kernel and rank.
        wsvec_kslice_hr = TaskConfig(
            model = wsvec_model,
            sampling = op_cfgs.optical_slice.sampling,
            tasks = TaskSpec[op_cfgs.optical_slice.tasks..., op_cfgs.geometry.tasks...],
            execution = ExecutionOptions(fourier_backend = "direct"),
            output = OutputOptions(
                output_root = joinpath(root, "ws_kslice_hr"),
                system_name = "precompile",
                progress_enabled = false,
                response_output_digits = 17,
            ),
        )
        wsvec_kslice_uiu_tasks = TaskSpec[
            op_cfgs.projector_slice.tasks...,
            TaskSpec[
                TaskSpec(
                    id = t.id,
                    quantity = t.quantity,
                    method = t.method,
                    physics = t.physics,
                    numerics = Numerics(denominator_regularization = 0.001),
                    observable = t.observable,
                ) for t in op_cfgs.full_geometry.tasks
            ]...,
        ]
        wsvec_kslice_uiu = TaskConfig(
            model = wsvec_model,
            sampling = wsvec_slice,
            tasks = wsvec_kslice_uiu_tasks,
            execution = ExecutionOptions(fourier_backend = "direct"),
            output = OutputOptions(
                output_root = joinpath(root, "ws_kslice_uiu"),
                system_name = "precompile",
                progress_enabled = false,
                response_output_digits = 17,
            ),
        )

        wsvec_kslice_qmk_conv = TaskConfig(
            model = wsvec_model,
            sampling = wsvec_slice,
            tasks = [
                TaskSpec(
                    id = "ws_qmk_conv",
                    quantity = "QMK",
                    method = "Conventional",
                    physics = GeometryParameters(),
                    numerics = Numerics(denominator_regularization = 0.001),
                    observable = KSliceSelection(
                        component = TensorComponent(2, 2),
                        bands = BandSelection(groups = [[1, 2]]),
                    ),
                ),
            ],
            execution = ExecutionOptions(fourier_backend = "direct"),
            output = OutputOptions(
                output_root = joinpath(root, "ws_kslice_qmk_conv"),
                system_name = "precompile",
                progress_enabled = false,
                response_output_digits = 17,
            ),
        )

        for cfg in
            (wsvec_sc_direct, wsvec_sc_mixed, op_cfgs.optical, wsvec_spin_full, op_cfgs.projector)
            res = WannierNLQG.run(cfg)
            @assert !isempty(res.outputs)
        end
        GC.gc()

        for cfg in (
            wsvec_kslice_hr,
            wsvec_kslice_qmk_conv,
            wsvec_spin_slice_full,
            wsvec_kslice_uiu,
            op_cfgs.zeeman,
        )
            res = WannierNLQG.run(cfg)
            @assert !isempty(res.outputs)
        end

        @assert !MPI.Initialized()
        @assert WannierNLQG.Runtime.ACTIVE_PROGRESS[] === nothing
    finally
        rm(root; recursive = true, force = true)
    end
    return nothing
end

@setup_workload let
    if WannierNLQG.FIRST_USE_WORKLOAD_ENABLED
        WannierNLQGBase._precompile_with_inferred_tagging() do
            @compile_workload begin
                precompile(_operator_bundle_wsvec_precompile_workload, ())
                redirect_stdout(devnull) do
                    _operator_bundle_wsvec_precompile_workload()
                end
            end
        end
    end
end

end
