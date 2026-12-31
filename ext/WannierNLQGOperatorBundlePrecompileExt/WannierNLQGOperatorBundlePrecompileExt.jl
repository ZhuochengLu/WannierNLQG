# Lazy standalone-HDF5 operator-bundle precompile extension (Unit 3A of 4).
# Triggered automatically when WannierNLQG's operator-bundle HDF5/JSON3 backend
# activates at runtime; never eagerly loaded by `using WannierNLQG`.
# Compiles standalone `policy="input"` Packed HDF5 (`HDF5.readmmap` `MMAP3`)
# workloads through public `WannierNLQG.run(cfg)` while paired `wsvec`
# `policy="minimum_distance"` workloads live in the companion extension
# `WannierNLQGOperatorBundleWsvecPrecompileExt` so every compilation unit stays
# well below the 4.5 GiB single-process peak RSS cap.
module WannierNLQGOperatorBundlePrecompileExt

import WannierNLQGBase
import MPI
import HDF5
import JSON3
using WannierNLQG
using PrecompileTools: @setup_workload, @compile_workload

# Build compact public standalone-HDF5 TaskConfig instances for production hotspots
# (LOR, SC, THG, HCTK, QCSK, SHC, ACSHC, SHCK, ACSHCK across direct & mixed).
function _operator_bundle_standalone_configs(h5_path::String, root::String)
    model_input = ModelInput(
        real_space_operator_bundle_file = h5_path,
        wannier_center_convention = "Convention_II",
        real_space_replica_policy = "input",
    )
    mesh1 = BZMesh(k_mesh = (1, 1, 1), spatial_dimension = 3)
    mesh_lanes = BZMesh(k_mesh = (4, 4, 1), spatial_dimension = 3)
    kslice_dir = KSlice(
        k_mesh = (2, 2),
        spatial_dimension = 3,
        origin = (0.017, 0.023, 0.137),
        vector_1 = (1.0, 0.0, 0.0),
        vector_2 = (0.0, 1.0, 0.0),
    )
    kslice_mix = KSlice(
        k_mesh = (4, 4),
        spatial_dimension = 3,
        origin = (0.017, 0.023, 0.137),
        vector_1 = (1.0, 0.0, 0.0),
        vector_2 = (0.0, 1.0, 0.0),
    )
    direct_exec = ExecutionOptions(fourier_backend = "direct")
    mixed_lanes_exec =
        ExecutionOptions(fourier_backend = "mixed", NKdiv = (2, 2, 1), NKFFT = (2, 2, 1))
    mixed_slice_exec = ExecutionOptions(fourier_backend = "mixed", NKdiv = (2, 2), NKFFT = (2, 2))

    make_out(tag::String; progress::Bool = false) = OutputOptions(
        output_root = joinpath(root, tag),
        system_name = "precompile",
        response_output_digits = 17,
        progress_enabled = progress,
        progress_percent_interval = 100,
        progress_verbosity = "quiet",
    )

    rates = SeparateRelaxation(gamma_intra_ev = 0.05, gamma_inter_ev = 0.05)
    lor_task = TaskSpec(
        id = "h5_lor",
        quantity = "linear_optical_response",
        method = "Conventional",
        physics = LinearOpticalResponseParameters(
            fermi_energy = 0.0,
            temperature = 300.0,
            relaxation = rates,
            photon_energies = [0.5, 1.5],
        ),
        numerics = Numerics(gap_tolerance = 0.0, denominator_regularization = 1.0e-3),
        observable = FullTensor(),
    )
    sc_task = TaskSpec(
        id = "h5_sc",
        quantity = "SC",
        method = "Conventional",
        physics = OpticalParameters(photon_energies = [1.5], fermi_energy = 0.0, temperature = 0.0),
        numerics = Numerics(
            broadening = 0.06,
            broadening_type = "Gaussian",
            transition_window_factor = 5.0,
            denominator_regularization = 0.001,
            band_window_size = -1,
        ),
        observable = FullTensor(),
    )
    thg_task = TaskSpec(
        id = "h5_thg",
        quantity = "THG",
        method = "Conventional",
        physics = THGParameters(photon_energies = [1.5], fermi_energy = 0.0, temperature = 0.0),
        numerics = Numerics(broadening = 0.05),
        observable = FullTensor(),
    )
    hctk_task = TaskSpec(
        id = "h5_hctk",
        quantity = "HCTK",
        method = "Conventional",
        physics = GeometryParameters(),
        numerics = Numerics(denominator_regularization = 0.001),
        observable = KSliceSelection(
            component = TensorComponent(1, 2, 1, 2),
            bands = BandSelection(groups = [[3, 4], [1, 2]]),
        ),
    )
    qcsk_task = TaskSpec(
        id = "h5_qcsk",
        quantity = "QCSK",
        method = "Conventional",
        physics = GeometryParameters(),
        numerics = Numerics(denominator_regularization = 0.001),
        observable = KSliceSelection(
            component = TensorComponent(1, 1, 1),
            bands = BandSelection(groups = [[1, 2]]),
        ),
    )
    shc_task = TaskSpec(
        id = "h5_shc",
        quantity = "SHC",
        method = "Conventional",
        physics = SpinHallParameters(
            fermi_energies = [-0.2, 0.0],
            temperature = 0.0,
            broadening_ev = 0.02,
            input_semantics = :complete_spin_velocity,
        ),
        numerics = Numerics(denominator_regularization = 0.001),
        observable = FullTensor(),
    )
    acshc_task = TaskSpec(
        id = "h5_acshc",
        quantity = "ACSHC",
        method = "Conventional",
        physics = ACSpinHallParameters(
            photon_energies = [0.5, 1.5],
            fermi_energy = 0.0,
            temperature = 0.0,
            broadening_ev = 0.05,
            input_semantics = :complete_spin_velocity,
        ),
        numerics = Numerics(denominator_regularization = 0.001),
        observable = FullTensor(),
    )
    shck_task = TaskSpec(
        id = "h5_shck",
        quantity = "SHCK",
        method = "Conventional",
        physics = SpinHallParameters(
            fermi_energies = [0.0],
            temperature = 0.0,
            broadening_ev = 0.02,
            input_semantics = :complete_spin_velocity,
        ),
        numerics = Numerics(denominator_regularization = 0.001),
        observable = KSliceSelection(component = TensorComponent(1, 2, 3)),
    )
    acshck_task = TaskSpec(
        id = "h5_acshck",
        quantity = "ACSHCK",
        method = "Conventional",
        physics = ACSpinHallParameters(
            photon_energies = [0.5],
            fermi_energy = 0.0,
            temperature = 0.0,
            broadening_ev = 0.05,
            input_semantics = :complete_spin_velocity,
        ),
        numerics = Numerics(denominator_regularization = 0.001),
        observable = KSliceSelection(component = TensorComponent(1, 2, 3)),
    )

    return TaskConfig[
        TaskConfig(
            model = model_input,
            sampling = mesh1,
            tasks = [lor_task],
            execution = direct_exec,
            output = make_out("h5_lor_dir"; progress = true),
        ),
        TaskConfig(
            model = model_input,
            sampling = mesh_lanes,
            tasks = [lor_task],
            execution = mixed_lanes_exec,
            output = make_out("h5_lor_mix"),
        ),
        TaskConfig(
            model = model_input,
            sampling = mesh1,
            tasks = [sc_task],
            execution = direct_exec,
            output = make_out("h5_sc_dir"),
        ),
        TaskConfig(
            model = model_input,
            sampling = mesh_lanes,
            tasks = [sc_task],
            execution = mixed_lanes_exec,
            output = make_out("h5_sc_mix"),
        ),
        TaskConfig(
            model = model_input,
            sampling = mesh_lanes,
            tasks = [thg_task],
            execution = mixed_lanes_exec,
            output = make_out("h5_thg_mix"; progress = true),
        ),
        TaskConfig(
            model = model_input,
            sampling = kslice_mix,
            tasks = [hctk_task],
            execution = mixed_slice_exec,
            output = make_out("h5_hctk_mix"; progress = true),
        ),
        TaskConfig(
            model = model_input,
            sampling = kslice_dir,
            tasks = [qcsk_task],
            execution = direct_exec,
            output = make_out("h5_qcsk_dir"; progress = true),
        ),
        TaskConfig(
            model = model_input,
            sampling = mesh1,
            tasks = [shc_task, acshc_task],
            execution = direct_exec,
            output = make_out("h5_shc_acshc_dir"; progress = true),
        ),
        TaskConfig(
            model = model_input,
            sampling = mesh_lanes,
            tasks = [shc_task],
            execution = mixed_lanes_exec,
            output = make_out("h5_shc_mix"),
        ),
        TaskConfig(
            model = model_input,
            sampling = mesh_lanes,
            tasks = [acshc_task],
            execution = mixed_lanes_exec,
            output = make_out("h5_acshc_mix"),
        ),
        TaskConfig(
            model = model_input,
            sampling = kslice_dir,
            tasks = [shck_task],
            execution = direct_exec,
            output = make_out("h5_shck_dir"; progress = true),
        ),
        TaskConfig(
            model = model_input,
            sampling = kslice_mix,
            tasks = [acshck_task],
            execution = mixed_slice_exec,
            output = make_out("h5_acshck_mix"),
        ),
    ]
end

# Run standalone Packed HDF5 (`policy="input"`, `HDF5.readmmap`) workloads via public `WannierNLQG.run`.
function _operator_bundle_precompile_workload()
    WannierNLQG._first_use_require_serial()
    pkg_root = normpath(joinpath(@__DIR__, "..", ".."))
    h5_path =
        joinpath(pkg_root, "examples", "fixtures", "synthetic_runtime", "synthetic_operators.h5")
    root = mktempdir()
    try
        for cfg in _operator_bundle_standalone_configs(h5_path, root)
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
                precompile(_operator_bundle_precompile_workload, ())
                redirect_stdout(devnull) do
                    _operator_bundle_precompile_workload()
                end
            end
        end
    end
end

end
