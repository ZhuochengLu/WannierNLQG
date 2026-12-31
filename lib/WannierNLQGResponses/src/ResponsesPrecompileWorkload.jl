# Package-owned PrecompileTools workload for WannierNLQGResponses (Unit 1 of 3).
# Compiles pure non-HDF5 text-TB (.dat) BZMesh response kernels, direct and
# block-local mixed Fourier execution, magnetic-group symmetry projectors, task
# registry queries, and MPI serialization directly into WannierNLQGResponses via
# public run(cfg) without loading HDF5 or JSON3.
# Companion units:
#   - Unit 2 (root WannierNLQG): non-HDF5 KSlice, Band KPath, ABACUS/OpenMX, TOML/CLI.
#   - Unit 3 (WannierNLQGOperatorBundlePrecompileExt): lazy real-HDF5 standalone & wsvec runs.

import MPI
import Serialization
using PrecompileTools: @setup_workload, @compile_workload, workload_enabled

# Verify serial, MPI-free execution during package precompilation.
function _responses_precompile_require_serial()
    @assert !MPI.Initialized()
    ccall(:jl_generating_output, Cint, ()) == 1 && return nothing
    Runtime.mpi_launcher_requested() &&
        error("WannierNLQGResponses precompilation requires a serial environment")
    Runtime.mpi_env_truthy(
        "WANNIERNLQG_USE_MPI",
        "WANNIERNLQG_CONVENTIONAL_USE_MPI",
        "WANNIERNLQG_CONVENTIONAL_GEOMETRY_USE_MPI",
        "WANNIERNLQG_INJECTION_CURRENT_USE_MPI",
        "WANNIERNLQG_PROJECTOR_USE_MPI",
        "WANNIERNLQG_GEOMETRIC_LOOP_USE_MPI",
    ) && error("WannierNLQGResponses precompilation requires MPI requests to be disabled")
    return nothing
end

# Build a compact 4-band orthogonal tight-binding model with non-zero 3D hopping and centers.
function _responses_precompile_orthogonal_tb()
    n, nr = 4, 7
    lattice = Float64[3.5 0.0 0.0; 0.0 3.5 0.0; 0.0 0.0 3.5]
    r_vectors = Int[0 1 -1 0 0 0 0; 0 0 0 1 -1 0 0; 0 0 0 0 0 1 -1]
    degeneracies = ones(Int, nr)
    h = zeros(ComplexF64, n, n, nr)
    p = zeros(ComplexF64, n, n, 3, nr)
    onsite = (-1.6, -0.7, 0.8, 1.7)
    for i in 1:n
        h[i, i, 1] = onsite[i]
    end
    h[1, 2, 1] = 0.14 + 0.03im
    h[2, 1, 1] = conj(h[1, 2, 1])
    h[3, 4, 1] = 0.11 - 0.02im
    h[4, 3, 1] = conj(h[3, 4, 1])
    h[2, 3, 1] = 0.09 + 0.04im
    h[3, 2, 1] = conj(h[2, 3, 1])
    for (pair_idx, hop_scale) in ((2, 1.0), (4, 0.85), (6, 0.7))
        for i in 1:n
            v = (isodd(i) ? 0.18 : -0.15) * hop_scale
            h[i, i, pair_idx] = v
            h[i, i, pair_idx + 1] = conj(v)
        end
        h[1, 3, pair_idx] = 0.08 * hop_scale + 0.02im * hop_scale
        h[3, 1, pair_idx + 1] = conj(h[1, 3, pair_idx])
        h[2, 4, pair_idx] = 0.07 * hop_scale - 0.03im * hop_scale
        h[4, 2, pair_idx + 1] = conj(h[2, 4, pair_idx])
    end
    centers = (0.0, 0.25, 0.5, 0.75)
    for i in 1:n
        p[i, i, 1, 1] = centers[i]
        p[i, i, 2, 1] = 0.1 * (i - 1)
        p[i, i, 3, 1] = 0.05 * (i - 1)
    end
    return Core.TightBindingModel(lattice, n, nr, degeneracies, r_vectors, h, p; copy_data = false)
end

# Build representative non-HDF5 BZMesh TaskSpec instances matching public text-TB runs.
function _responses_precompile_dat_tasks()
    rates = SeparateRelaxation(gamma_intra_ev = 0.04, gamma_inter_ev = 0.05)
    lor_phys = LinearOpticalResponseParameters(
        fermi_energy = 0.0,
        temperature = 300.0,
        relaxation = rates,
        photon_energies = [0.0, 0.5, 1.5],
    )
    lt_phys = LinearTransportParameters(
        fermi_energies = Float64[0.0],
        temperature = 300.0,
        relaxation = rates,
    )
    ahc_phys = IntrinsicHallParameters(fermi_energies = Float64[0.0], temperature = 0.0)
    om_phys = OrbitalMagnetizationParameters(
        fermi_energies = Float64[0.0],
        temperature = 300.0,
        input_semantics = :defined_finite_model,
    )
    multipole_phys = BerryMultipoleParameters(
        fermi_energies = Float64[0.0],
        temperature = 300.0,
        relaxation_time_fs = 7.0,
        integral_form = :fermi_surface,
    )
    optical_phys = OpticalParameters(photon_energies = [1.5], fermi_energy = 0.0, temperature = 0.0)

    lor_conv = TaskSpec(
        id = "dat_lor_conv",
        quantity = "linear_optical_response",
        method = "Conventional",
        physics = lor_phys,
        observable = FullTensor(),
    )
    spectral_and_multipole_bundle = TaskSpec[
        TaskSpec(
            id = "dat_lor_proj",
            quantity = "linear_optical_response",
            method = "Projector",
            physics = lor_phys,
            observable = FullTensor(),
        ),
        TaskSpec(
            id = "dat_lt_conv",
            quantity = "linear_transport",
            method = "Conventional",
            physics = lt_phys,
            observable = FullTensor(),
        ),
        TaskSpec(
            id = "dat_lt_proj",
            quantity = "linear_transport",
            method = "Projector",
            physics = lt_phys,
            observable = FullTensor(),
        ),
        TaskSpec(
            id = "dat_ahc_conv",
            quantity = "intrinsic_ahc",
            method = "Conventional",
            physics = ahc_phys,
            observable = FullTensor(),
        ),
        TaskSpec(
            id = "dat_ahc_proj",
            quantity = "intrinsic_ahc",
            method = "Projector",
            physics = ahc_phys,
            observable = FullTensor(),
        ),
        TaskSpec(
            id = "dat_om_conv",
            quantity = "orbital_magnetization",
            method = "Conventional",
            physics = om_phys,
            observable = FullTensor(),
        ),
        TaskSpec(
            id = "dat_om_proj",
            quantity = "orbital_magnetization",
            method = "Projector",
            physics = om_phys,
            observable = FullTensor(),
        ),
        TaskSpec(
            id = "dat_bcdc_conv",
            quantity = "berry_curvature_dipole_conductivity",
            method = "Conventional",
            physics = multipole_phys,
            observable = FullTensor(),
        ),
        TaskSpec(
            id = "dat_bcqc_conv",
            quantity = "berry_curvature_quadrupole_conductivity",
            method = "Conventional",
            physics = multipole_phys,
            observable = FullTensor(),
        ),
    ]
    sc_gauss = TaskSpec(
        id = "dat_sc_gauss",
        quantity = "SC",
        method = "Conventional",
        physics = optical_phys,
        numerics = Numerics(
            broadening = 0.06,
            broadening_type = "Gaussian",
            transition_window_factor = 5.0,
            denominator_regularization = 0.001,
            band_window_size = -1,
        ),
        observable = FullTensor(),
    )
    sc_lorentz = TaskSpec(
        id = "dat_sc_lorentz",
        quantity = "SC",
        method = "Conventional",
        physics = optical_phys,
        numerics = Numerics(
            broadening = 0.4,
            broadening_type = "Lorentzian",
            transition_window_factor = 5.0,
            denominator_regularization = 0.001,
            band_window_size = -1,
        ),
        observable = FullTensor(),
    )
    return (
        lor_conv = lor_conv,
        spectral_and_multipole_bundle = spectral_and_multipole_bundle,
        sc_gauss = sc_gauss,
        sc_lorentz = sc_lorentz,
    )
end

# Run the pure non-HDF5 text-TB BZMesh precompile workloads owned by WannierNLQGResponses.
function _responses_precompile_workload()
    _responses_precompile_require_serial()
    root = mktempdir()
    try
        tb = _responses_precompile_orthogonal_tb()
        tb_path = joinpath(root, "precompile_tb.dat")
        IO.write_wannier_tb(tb_path, tb)

        ts = _responses_precompile_dat_tasks()
        model_input = ModelInput(
            model_file = tb_path,
            wannier_center_convention = "Convention_II",
            real_space_replica_policy = "input",
        )
        mesh_3d = BZMesh(k_mesh = (2, 2, 2), spatial_dimension = 3)
        mesh_2t = BZMesh(k_mesh = (2, 2), spatial_dimension = 3)
        mesh_lanes = BZMesh(k_mesh = (4, 4, 1), spatial_dimension = 3)
        direct_exec = ExecutionOptions(fourier_backend = "direct")
        mixed_lanes_exec =
            ExecutionOptions(fourier_backend = "mixed", NKdiv = (2, 2, 1), NKFFT = (2, 2, 1))

        make_out(tag::String; progress::Bool = true) = OutputOptions(
            output_root = joinpath(root, tag),
            system_name = "precompile",
            response_output_digits = 17,
            progress_enabled = progress,
            progress_percent_interval = 100,
            progress_verbosity = "quiet",
        )

        # Group 1A: All 10 non-HDF5 text-TB BZMesh families (LOR, LT, AHC, OM Conv/Proj + BCDC/BCQC).
        for (tag, sampling, exec_opts, tasks, prog) in (
            ("dat_lor_single", mesh_3d, direct_exec, [ts.lor_conv], true),
            ("dat_spectral_bundle", mesh_2t, direct_exec, ts.spectral_and_multipole_bundle, false),
            # Group 1B: Single-task text-TB SC direct & block-local mixed (Lorentzian + Gaussian).
            ("dat_sc_dir_gauss", mesh_2t, direct_exec, [ts.sc_gauss], true),
            ("dat_sc_mix_lorentz", mesh_lanes, mixed_lanes_exec, [ts.sc_lorentz], true),
            ("dat_sc_mix_gauss", mesh_lanes, mixed_lanes_exec, [ts.sc_gauss], false),
        )
            res = run(
                TaskConfig(
                    model = model_input,
                    sampling = sampling,
                    tasks = tasks,
                    execution = exec_opts,
                    output = make_out(tag; progress = prog),
                ),
            )
            @assert !isempty(res.outputs)
        end
        GC.gc()

        # Group 1C: Magnetic-group symmetry projectors, weighted scheduling, task registry, and MPI codec.
        id_rot = Float64[1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0]
        sym_ops_cart = [(id_rot, false), (-id_rot, false), (id_rot, true), (-id_rot, true)]
        for quantity in (
            :linear_optical_response,
            :shift_current,
            :spin_hall_conductivity,
            :ac_spin_hall_conductivity,
        )
            proj = Responses.response_symmetry_projector(quantity, 3, sym_ops_cart)
            basis = Responses.response_symmetry_basis(proj)
            @assert size(proj, 1) == size(proj, 2) > 0
            @assert size(basis, 1) == size(proj, 1)
        end
        owners = Core.ESKernel.WorkspacePlanning.weighted_block_owners(Int[4, 2, 1, 1], 2)
        @assert length(owners) == 4 && all(r -> 0 <= r < 2, owners)
        @assert !isempty(list_tasks())

        for value in (
            nothing,
            (ok = true, value = nothing, error = ""),
            (ok = true, value = 0, error = ""),
            (ok = true, value = "", error = ""),
        )
            buffer = Base.IOBuffer()
            Serialization.serialize(buffer, value)
            bytes = Base.take!(buffer)
            @assert !isempty(bytes)
            decoded = Serialization.deserialize(Base.IOBuffer(bytes))
            @assert isequal(decoded, value)
        end

        @assert !MPI.Initialized()
        @assert Runtime.ACTIVE_PROGRESS[] === nothing
        @assert !any(
            pkg.name in ("HDF5", "JSON3", "WannierNLQGWannier") for pkg in keys(Base.loaded_modules)
        )
    finally
        rm(root; recursive = true, force = true)
    end
    return nothing
end

@setup_workload let
    _responses_precompile_require_serial()
    if workload_enabled(@__MODULE__)
        WannierNLQGBase._precompile_with_inferred_tagging() do
            @compile_workload begin
                precompile(run, (TaskConfig,))
                precompile(
                    Runtime.run_validated_tasks,
                    (
                        TaskConfig,
                        Vector{Runtime.EffectiveTaskConfig},
                        Vector{Vector{Runtime.NormalizedTaskSpec}},
                    ),
                )
                precompile(_responses_precompile_workload, ())
                redirect_stdout(devnull) do
                    _responses_precompile_workload()
                end
            end
        end
    end
end
