# Workload builders use the supported public configuration API. The independent
# path registry specifies acceptance coverage; it is not a list of workloads.
_first_use_fixture(family, name) =
    normpath(joinpath(@__DIR__, "..", "..", "examples", "fixtures", family, name))

# Forward the pure-stdlib Julia 1.11+ inferred-MethodInstance tagging helper to
# root WannierNLQG and downstream extensions without adding extra imports.
_first_use_with_inferred_tagging(f::F) where {F} =
    WannierNLQGBase._precompile_with_inferred_tagging(f)

# Reject MPI initialization requests during the serial package workload.
function _first_use_require_serial()
    @assert !MPI.Initialized()
    ccall(:jl_generating_output, Cint, ()) == 1 && return nothing
    Runtime.mpi_launcher_requested() &&
        error("Representative package precompilation requires a serial launcher environment")
    Runtime.mpi_env_truthy(
        "WANNIERNLQG_USE_MPI",
        "WANNIERNLQG_CONVENTIONAL_USE_MPI",
        "WANNIERNLQG_CONVENTIONAL_GEOMETRY_USE_MPI",
        "WANNIERNLQG_INJECTION_CURRENT_USE_MPI",
        "WANNIERNLQG_PROJECTOR_USE_MPI",
        "WANNIERNLQG_GEOMETRIC_LOOP_USE_MPI",
    ) && error("Representative package precompilation requires MPI requests to be disabled")
    return nothing
end

# Use the public configuration constructor with temporary output and quiet progress.
function _first_use_config(model, sampling, tasks, destination; backend = "direct")
    return TaskConfig(
        model = model,
        sampling = sampling,
        tasks = tasks,
        execution = ExecutionOptions(fourier_backend = backend),
        output = OutputOptions(
            output_root = destination,
            system_name = "precompile_micro",
            progress_enabled = false,
            response_output_digits = 17,
        ),
    )
end

# Explicit ordinary controls have different public Numerics NamedTuple types
# from omitted defaults. Actual cold inference found their configuration merges
# outside the old tiny workload. Cover these input shapes through the same public
# calculations, without adding internal signatures or one workload per path.
function _first_use_optical_numerics(quantity, method; broadening_type = "Lorentzian")
    common = (
        broadening = 0.4,
        broadening_type = broadening_type,
        transition_window_factor = 5.0,
        denominator_regularization = 0.001,
    )
    controls = if method != "Conventional" || quantity in ("PDIC", "PDSC")
        merge(common, (degeneracy_threshold = 0.002, band_window_size = -1))
    else
        merge(common, (band_window_size = -1,))
    end
    if method != "Conventional"
        controls = merge(controls, (finite_difference_step = 0.0001,))
    end
    return Numerics(; controls...)
end

# Group small optical computations with distinct response and finite-q call trees.
function _first_use_optical_tasks()
    optical = OpticalParameters(photon_energies = [2.5], fermi_energy = 0.0, temperature = 0.0)
    tasks = TaskSpec[
        TaskSpec(
            id = "shift_$(method)",
            quantity = "SC",
            method = method,
            physics = optical,
            numerics = _first_use_optical_numerics("SC", method),
            observable = FullTensor(),
        ) for method in ("Conventional", "Geometric_Loop", "Wilson_Loop")
    ]
    push!(
        tasks,
        TaskSpec(
            id = "injection",
            quantity = "IC",
            method = "Conventional",
            physics = optical,
            numerics = _first_use_optical_numerics("IC", "Conventional"),
            observable = FullTensor(),
        ),
    )
    finite_q = FiniteQOpticalParameters(
        photon_energies = [2.5],
        fermi_energy = 0.0,
        temperature = 0.0,
        photon_momentum = (0.01, 0.0, 0.0),
    )
    for (quantity, method) in (("PDIC", "Conventional"), ("PDSC", "Geometric_Loop"))
        push!(
            tasks,
            TaskSpec(
                id = lowercase(quantity),
                quantity = quantity,
                method = method,
                physics = finite_q,
                numerics = _first_use_optical_numerics(quantity, method),
                observable = FullTensor(),
            ),
        )
    end
    for (quantity, physics) in (
        ("SHG", SHGParameters(photon_energies = [2.5], fermi_energy = 0.0, temperature = 0.0)),
        ("JC", JerkParameters(photon_energies = [2.5], fermi_energy = 0.0, temperature = 0.0)),
        ("THG", THGParameters(photon_energies = [2.5], fermi_energy = 0.0, temperature = 0.0)),
    )
        push!(
            tasks,
            TaskSpec(
                id = lowercase(quantity),
                quantity = quantity,
                method = "Conventional",
                physics = physics,
                observable = FullTensor(),
            ),
        )
    end
    return tasks
end

# Reuse optical tasks through real slice selectors and their extra output rank.
function _first_use_optical_slice_tasks(tasks)
    return TaskSpec[
        TaskSpec(
            id = task.id,
            quantity = task.quantity * "K",
            method = task.method,
            physics = task.physics,
            numerics = task.numerics,
            observable = KSliceSelection(
                component = task.quantity in ("ISC", "SSC", "JC", "THG") ?
                            TensorComponent(2, 2, 2, 2) : TensorComponent(2, 2, 2),
                bands = task.quantity in ("SHG", "JC", "THG", "PDIC", "PDSC") ? BandSelection() :
                        BandSelection(groups = [[1, 2], [3, 4]]),
            ),
        ) for task in tasks
    ]
end

# Cover geometric kernels and selector ranks using a single tiny slice model.
function _first_use_geometry_tasks()
    tasks = TaskSpec[]
    for method in ("Conventional", "Wilson_Loop")
        push!(
            tasks,
            TaskSpec(
                id = "connection_$(method)",
                quantity = "QHCK",
                method = method,
                physics = GeometryParameters(),
                observable = KSliceSelection(
                    component = TensorComponent(1, 1, 1),
                    bands = BandSelection(groups = [[3, 4], [1, 2]]),
                ),
            ),
        )
    end
    # Distinct selector and output ranks; related quantities share these drivers.
    for (quantity, component, bands) in (
        ("HCTK", (2, 2, 1, 2), BandSelection(groups = [[3, 4], [1, 2]])),
        ("IBCK", (1, 2), BandSelection(groups = [[3, 4], [1, 2]])),
        ("BCK", (1, 2), BandSelection(groups = [[1, 2]])),
        ("BCDK", (1, 2, 1), BandSelection(groups = [[1, 2]])),
        ("BCQK", (1, 2, 1, 1), BandSelection(groups = [[1, 2]])),
        ("IQMK", (1, 1), BandSelection(groups = [[3, 4], [1, 2]])),
        ("TPPK", (1, 1, 1), BandSelection(groups = [[3], [4], [1, 2]])),
    )
        push!(
            tasks,
            TaskSpec(
                id = lowercase(quantity),
                quantity = quantity,
                method = "Conventional",
                physics = GeometryParameters(),
                numerics = Numerics(denominator_regularization = 0.001),
                observable = KSliceSelection(
                    component = TensorComponent(component...),
                    bands = bands,
                ),
            ),
        )
    end
    # Cold residuals enter different geometric/Wilson shift-vector kernels.
    # They share the existing no-optional-source closure and slice driver.
    for method in ("Geometric_Loop", "Wilson_Loop")
        push!(
            tasks,
            TaskSpec(
                id = "shift_vector_$(method)",
                quantity = "SVK",
                method = method,
                physics = GeometryParameters(),
                numerics = Numerics(
                    denominator_regularization = 0.001,
                    degeneracy_threshold = 0.002,
                    finite_difference_step = 0.0001,
                ),
                observable = KSliceSelection(
                    component = TensorComponent(2, 2, 2),
                    bands = BandSelection(groups = [[3, 4], [1, 2]]),
                ),
            ),
        )
    end
    return tasks
end

include("RepresentativeOperatorConfigs.jl")

# One zipped public text workload captures row views, bounded endpoint reuse and
# the axis writer/reader for both existing finite-q response families.
function _first_use_paired_photon_input(root)
    path = joinpath(root, "paired_photons.toml")
    write(
        path,
        """[model]
source = "wannier"
model_file = $(repr(_first_use_fixture("synthetic_runtime", "synthetic_tb.dat")))
[response]
fermi_energy_ev = 0.1
temperature_k = 125.0
photon_energies_ev = [2.5, 2.5, 2.5, 2.5]
photon_momenta_A_inverse = [[0.01, 0.0, 0.0], [-0.01, 0.0, -0.0], [0.01, 0.0, 0.0], [0.0, 0.0, 0.0]]
[response.sampling]
kind = "bz_mesh"
k_mesh = [1, 1, 1]
spatial_dimension = 3
[response.execution]
fourier_backend = "direct"
[response.tasks.paired_injection]
kind = "photon_drag_injection_current"
[response.tasks.paired_injection.numerics]
broadening = 0.4
denominator_regularization = 0.001
[response.tasks.paired_shift]
kind = "photon_drag_shift_current"
method = "geometric_loop"
[response.tasks.paired_shift.numerics]
broadening = 0.4
denominator_regularization = 0.001
[output]
output_root = $(repr(joinpath(root, "paired_response")))
progress_enabled = false
response_output_digits = 17
""",
    )
    return path
end

# Build representative non-HDF5 text-TB KSlice tasks (all 10 closed_tb.dat KSlice examples).
function _first_use_dat_kslice_tasks()
    rates = SeparateRelaxation(gamma_intra_ev = 0.04, gamma_inter_ev = 0.05)
    lor_phys = LinearOpticalResponseParameters(
        fermi_energy = 0.13,
        temperature = 300.0,
        relaxation = rates,
        photon_energies = [0.43],
    )
    lt_phys = LinearTransportParameters(
        fermi_energies = Float64[0.13],
        temperature = 300.0,
        relaxation = rates,
    )
    ahc_phys = IntrinsicHallParameters(fermi_energies = Float64[0.13], temperature = 0.0)
    om_phys = OrbitalMagnetizationParameters(
        fermi_energies = Float64[0.13],
        temperature = 300.0,
        input_semantics = :defined_finite_model,
    )
    multipole_phys = BerryMultipoleParameters(
        fermi_energies = Float64[0.13],
        temperature = 300.0,
        relaxation_time_fs = 7.0,
        integral_form = :fermi_surface,
    )
    lor_conv = TaskSpec(
        id = "kslice_lor_conv",
        quantity = "linear_optical_response",
        method = "Conventional",
        physics = lor_phys,
        observable = KSliceSelection(component = TensorComponent(1, 2), bands = BandSelection()),
    )
    bundle = TaskSpec[
        TaskSpec(
            id = "kslice_lor_proj",
            quantity = "linear_optical_response",
            method = "Projector",
            physics = lor_phys,
            observable = KSliceSelection(
                component = TensorComponent(1, 2),
                bands = BandSelection(),
            ),
        ),
        TaskSpec(
            id = "kslice_lt_conv",
            quantity = "linear_transport",
            method = "Conventional",
            physics = lt_phys,
            observable = KSliceSelection(
                component = TensorComponent(1, 1),
                bands = BandSelection(),
            ),
        ),
        TaskSpec(
            id = "kslice_lt_proj",
            quantity = "linear_transport",
            method = "Projector",
            physics = lt_phys,
            observable = KSliceSelection(
                component = TensorComponent(1, 1),
                bands = BandSelection(),
            ),
        ),
        TaskSpec(
            id = "kslice_ahc_conv",
            quantity = "intrinsic_ahc",
            method = "Conventional",
            physics = ahc_phys,
            observable = KSliceSelection(
                component = TensorComponent(1, 2),
                bands = BandSelection(),
            ),
        ),
        TaskSpec(
            id = "kslice_ahc_proj",
            quantity = "intrinsic_ahc",
            method = "Projector",
            physics = ahc_phys,
            observable = KSliceSelection(
                component = TensorComponent(1, 2),
                bands = BandSelection(),
            ),
        ),
        TaskSpec(
            id = "kslice_om_conv",
            quantity = "orbital_magnetization",
            method = "Conventional",
            physics = om_phys,
            observable = KSliceSelection(component = TensorComponent(3), bands = BandSelection()),
        ),
        TaskSpec(
            id = "kslice_om_proj",
            quantity = "orbital_magnetization",
            method = "Projector",
            physics = om_phys,
            observable = KSliceSelection(component = TensorComponent(3), bands = BandSelection()),
        ),
        TaskSpec(
            id = "kslice_bcdc_conv",
            quantity = "berry_curvature_dipole_conductivity",
            method = "Conventional",
            physics = multipole_phys,
            observable = KSliceSelection(
                component = TensorComponent(2, 1, 1),
                bands = BandSelection(),
            ),
        ),
        TaskSpec(
            id = "kslice_bcqc_conv",
            quantity = "berry_curvature_quadrupole_conductivity",
            method = "Conventional",
            physics = multipole_phys,
            observable = KSliceSelection(
                component = TensorComponent(2, 1, 1, 1),
                bands = BandSelection(),
            ),
        ),
    ]
    return (lor_conv = lor_conv, bundle = bundle)
end

# Write minimal pure-stdlib ABACUS CSR and OpenMX v3 fixtures and run public TOML Band/LOR paths.
function _first_use_nonorthogonal_toml_workload(root::String)
    # 1. Minimal ABACUS CSR nspin=1 fixture (2 orbitals).
    ab_dir = joinpath(root, "abacus_pc")
    ab_out = joinpath(ab_dir, "OUT.pc")
    mkpath(ab_out)
    write(joinpath(ab_dir, "X.orb"), "Element X\nLmax 0\nNumber of Sorbital--> 2\nSUMMARY END\n")
    write(
        joinpath(ab_dir, "STRU"),
        "ATOMIC_SPECIES\nX 1.0 X.upf\n\nNUMERICAL_ORBITAL\nX.orb\n\n" *
        "LATTICE_CONSTANT\n6.0\n\nLATTICE_VECTORS\n1.0 0.0 0.0\n0.0 1.0 0.0\n0.0 0.0 1.0\n\n" *
        "ATOMIC_POSITIONS\nDirect\nX\n0.0\n1\n0.0 0.0 0.0 0 0 0\n",
    )
    write(
        joinpath(ab_out, "data-HR-sparse_SPIN0.csr"),
        "STEP: 0\nMatrix Dimension of H(R): 2\nMatrix number of H(R): 1\n" *
        "0 0 0 4\n-0.5 0.1 0.1 0.5\n0 1 0 1\n0 2 4\n",
    )
    write(
        joinpath(ab_out, "data-SR-sparse_SPIN0.csr"),
        "STEP: 0\nMatrix Dimension of S(R): 2\nMatrix number of S(R): 1\n" *
        "0 0 0 4\n1.0 0.05 0.05 1.0\n0 1 0 1\n0 2 4\n",
    )
    write(
        joinpath(ab_out, "data-rR-sparse.csr"),
        "STEP: 0\nMatrix Dimension of r(R): 2\nMatrix number of r(R): 1\n" *
        "0 0 0\n2\n0.1 0.1\n1 0\n0 1 2\n0\n0\n",
    )

    ab_band_toml = joinpath(root, "abacus_band.toml")
    write(
        ab_band_toml,
        """[model]
source = "abacus"
model_dir = $(repr(ab_dir))
nspin = 1
magnetic_state = "nonmagnetic"
spin_orbit_coupling = false
[response]
fermi_energy_ev = 0.0
[response.sampling]
kind = "k_path"
spatial_dimension = 3
kpoints_per_segment = 3
[response.sampling.nodes]
label = ["G", "X"]
fractional_coordinates = [[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]]
[response.execution]
fourier_backend = "direct"
[response.tasks.bands]
kind = "Band"
[output]
output_root = $(repr(joinpath(root, "out_abacus_band")))
progress_enabled = false
""",
    )
    ab_band_res = read_task_input(ab_band_toml)
    @assert !isempty(explain_task_input(ab_band_res))
    run_task_input(ab_band_res; record_directory = joinpath(root, "rec_abacus_band"))

    ab_lor_toml = joinpath(root, "abacus_lor.toml")
    write(
        ab_lor_toml,
        """[model]
source = "abacus"
model_dir = $(repr(ab_dir))
nspin = 1
magnetic_state = "nonmagnetic"
spin_orbit_coupling = false
[response]
fermi_energy_ev = 0.0
temperature_k = 300.0
photon_energies_ev = [0.5, 1.5]
[response.sampling]
kind = "bz_mesh"
k_mesh = [2, 2, 1]
spatial_dimension = 3
[response.execution]
fourier_backend = "direct"
[response.tasks.lor]
kind = "linear_optical_response"
[response.tasks.lor.relaxation]
gamma_intra_ev = 0.05
gamma_inter_ev = 0.05
[output]
output_root = $(repr(joinpath(root, "out_abacus_lor")))
progress_enabled = false
""",
    )
    run_task_input(
        read_task_input(ab_lor_toml);
        record_directory = joinpath(root, "rec_abacus_lor"),
    )

    ab_lor_mix_toml = joinpath(root, "abacus_lor_mix.toml")
    write(
        ab_lor_mix_toml,
        """[model]
source = "abacus"
model_dir = $(repr(ab_dir))
nspin = 1
magnetic_state = "nonmagnetic"
spin_orbit_coupling = false
[response]
fermi_energy_ev = 0.0
temperature_k = 300.0
photon_energies_ev = [0.5, 1.5]
[response.sampling]
kind = "bz_mesh"
k_mesh = [4, 4, 1]
spatial_dimension = 3
[response.execution]
fourier_backend = "mixed"
nkdiv = [2, 2, 1]
nkfft = [2, 2, 1]
[response.tasks.lor]
kind = "linear_optical_response"
[response.tasks.lor.relaxation]
gamma_intra_ev = 0.05
gamma_inter_ev = 0.05
[output]
output_root = $(repr(joinpath(root, "out_abacus_lor_mix")))
progress_enabled = false
""",
    )
    run_task_input(
        read_task_input(ab_lor_mix_toml);
        record_directory = joinpath(root, "rec_abacus_lor_mix"),
    )

    # 2. Minimal OpenMX binary version 3 .scfout fixture.
    omx_path = joinpath(root, "precompile_v3.scfout")
    lat_omx = Float64[2.0 0.0 0.0; 0.0 3.0 0.0; 0.0 0.0 4.0]
    inv_lat_omx = 2.0 * pi .* inv(lat_omx)
    open(omx_path, "w") do io
        write(io, Int32[1, 12, 0, 0, 0, 0, 1])
        write(io, zeros(Float64, 4))
        write(io, zeros(Int32, 4))
        write(io, Int32[2, 0, 1, 0])
        write(io, vcat(zeros(1, 3), lat_omx))
        write(io, vcat(zeros(1, 3), inv_lat_omx))
        write(io, vcat(0.0, [0.1, 0.2, 0.3]))
        write(io, Float64[0.02 0.01; 0.01 -0.03])
        write(io, Float64[1.0 0.1; 0.1 1.2])
        write(io, Float64[0.05 0.0; 0.0 0.1])
        write(io, zeros(Float64, 2, 2))
        write(io, zeros(Float64, 2, 2))
        for _ in 1:6
            write(io, zeros(Float64, 2, 2))
        end
        write(io, Int32[2])
        write(io, Float64[-0.25, 300.0])
        write(io, zeros(Float64, 8))
        write(io, Int32[1])
        write(io, zeros(UInt8, 256))
    end

    omx_band_toml = joinpath(root, "openmx_band.toml")
    write(
        omx_band_toml,
        """[model]
source = "openmx"
model_file = $(repr(omx_path))
format_version = "scfout_v3"
byte_order = "little"
[response]
fermi_energy_ev = 0.0
[response.sampling]
kind = "k_path"
spatial_dimension = 3
kpoints_per_segment = 3
[response.sampling.nodes]
label = ["G", "X"]
fractional_coordinates = [[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]]
[response.execution]
fourier_backend = "direct"
[response.tasks.bands]
kind = "Band"
[output]
output_root = $(repr(joinpath(root, "out_openmx_band")))
progress_enabled = false
""",
    )
    run_task_input(
        read_task_input(omx_band_toml);
        record_directory = joinpath(root, "rec_openmx_band"),
    )

    omx_lor_toml = joinpath(root, "openmx_lor.toml")
    write(
        omx_lor_toml,
        """[model]
source = "openmx"
model_file = $(repr(omx_path))
format_version = "scfout_v3"
byte_order = "little"
[response]
fermi_energy_ev = 0.0
temperature_k = 300.0
photon_energies_ev = [0.5, 1.5]
[response.sampling]
kind = "bz_mesh"
k_mesh = [2, 2, 1]
spatial_dimension = 3
[response.execution]
fourier_backend = "direct"
[response.tasks.lor]
kind = "linear_optical_response"
[response.tasks.lor.relaxation]
gamma_intra_ev = 0.05
gamma_inter_ev = 0.05
[output]
output_root = $(repr(joinpath(root, "out_openmx_lor")))
progress_enabled = false
""",
    )
    run_task_input(
        read_task_input(omx_lor_toml);
        record_directory = joinpath(root, "rec_openmx_lor"),
    )
    return nothing
end

# Root-facade precompile workload (Unit 2 of 3).
# Runs non-HDF5 public workloads in root WannierNLQG's own precompile process so
# single-process peak RSS stays <= 4.5 GiB while caching non-HDF5 KSlice, Band KPath,
# ABACUS/OpenMX nonorthogonal NAO DFT, and TOML/CLI paths with zero HDF5 eager loading.
function _first_use_facade_coordination_workload()
    _first_use_require_serial()
    root = mktempdir()
    try
        closed_tb = _first_use_fixture("spectral_response", "closed_tb.dat")
        syn_tb = _first_use_fixture("synthetic_runtime", "synthetic_tb.dat")
        syn_wsvec = _first_use_fixture("synthetic_runtime", "synthetic_wsvec.dat")

        # Group 2A: All 10 non-HDF5 text-TB KSlice examples (LOR/LT/AHC/OM Conv/Proj + BCD/BCQ).
        kslice_ts = _first_use_dat_kslice_tasks()
        kslice_sampling = KSlice(
            k_mesh = (2, 2),
            spatial_dimension = 3,
            origin = (0.0, 0.0, 0.0),
            vector_1 = (1.0, 0.0, 0.0),
            vector_2 = (0.0, 1.0, 0.0),
        )
        closed_model = ModelInput(model_file = closed_tb)
        run(
            TaskConfig(
                model = closed_model,
                sampling = kslice_sampling,
                tasks = [kslice_ts.lor_conv],
                execution = ExecutionOptions(fourier_backend = "direct"),
                output = OutputOptions(
                    output_root = joinpath(root, "kslice_lor_single"),
                    system_name = "precompile",
                    progress_enabled = true,
                    progress_percent_interval = 100,
                    progress_verbosity = "quiet",
                    response_output_digits = 17,
                ),
            ),
        )
        run(
            TaskConfig(
                model = closed_model,
                sampling = kslice_sampling,
                tasks = kslice_ts.bundle,
                execution = ExecutionOptions(fourier_backend = "direct"),
                output = OutputOptions(
                    output_root = joinpath(root, "kslice_dat_bundle"),
                    system_name = "precompile",
                    progress_enabled = false,
                    response_output_digits = 17,
                ),
            ),
        )
        GC.gc()

        # Group 2B: Text-TB + wsvec KPath Band structure (matches examples/tasks/band/band_structure.jl)
        # plus pure H+r optical & geometry physics kernels on text-TB (zero HDF5) so Unit 3
        # (WannierNLQGOperatorBundlePrecompileExt) inherits compiled inner physics kernels and
        # stays well below the 4.5 GiB single-process RSS cap.
        wsvec_dat_model = ModelInput(
            case_root = normpath(joinpath(@__DIR__, "..", "..")),
            model_file = syn_tb,
            real_space_replica_policy = "auto",
            wsvec_file = syn_wsvec,
            mp_grid = (2, 1, 1),
            wigner_seitz_tolerance = 1.0e-5,
            wigner_seitz_search_size = 3,
            wannier_center_convention = "Convention_II",
        )
        run(
            TaskConfig(
                model = wsvec_dat_model,
                sampling = KPath(
                    nodes = [("Γ", (0.0, 0.0, 0.0)), ("X", (0.5, 0.0, 0.0))],
                    kpoints_per_segment = [3],
                    spatial_dimension = 2,
                ),
                tasks = [
                    TaskSpec(
                        id = "band_structure",
                        quantity = "Band",
                        physics = BandParameters(fermi_energy = 0.0),
                        numerics = Numerics(hermiticity_tolerance = 1.0e-10),
                    ),
                ],
                execution = ExecutionOptions(fourier_backend = "direct"),
                output = OutputOptions(
                    output_root = joinpath(root, "band_wsvec"),
                    system_name = "precompile",
                    progress_enabled = true,
                    progress_percent_interval = 100,
                    progress_verbosity = "quiet",
                    response_output_digits = 17,
                ),
            ),
        )
        # Keep only Conventional optical/geometry kernels in pre-HDF5 Unit 2 so
        # GeometricLoopMatrixData (shared by Geometric_Loop and Wilson_Loop) stays
        # solely in Unit 3B (post-HDF5) and preserves wn_invalidated == 0 on lazy HDF5 load.
        optical_tasks = filter(t -> t.method == "Conventional", _first_use_optical_tasks())
        optical_slice_tasks = _first_use_optical_slice_tasks(optical_tasks)
        geometry_tasks = filter(t -> t.method == "Conventional", _first_use_geometry_tasks())
        syn_tb_model = ModelInput(model_file = syn_tb)
        run(
            _first_use_config(
                syn_tb_model,
                BZMesh(k_mesh = (2, 2), spatial_dimension = 3),
                optical_tasks,
                joinpath(root, "dat_optical_kernels"),
            ),
        )
        run(
            _first_use_config(
                syn_tb_model,
                KSlice(
                    k_mesh = (2, 2),
                    spatial_dimension = 3,
                    origin = (0.137, 0.079, 0.0),
                    vector_1 = (1.0, 0.0, 0.0),
                    vector_2 = (0.0, 1.0, 0.0),
                ),
                TaskSpec[optical_slice_tasks..., geometry_tasks...],
                joinpath(root, "dat_optical_geometry_kslice_kernels"),
            ),
        )
        GC.gc()

        # Group 2C: Wave 2 nonorthogonal NAO DFT public TOML paths (ABACUS CSR + OpenMX v3).
        _first_use_nonorthogonal_toml_workload(root)
        GC.gc()

        # Group 2D: Wave 1 public TOML / CLI templates, text input parsing, and config validation.
        @assert !isempty(list_tasks())
        init_toml = joinpath(root, "init_lor.toml")
        init_template(init_toml; tasks = ["LOR"], from_model = closed_tb)
        @assert isfile(init_toml)

        wannier_lor_toml = joinpath(root, "wannier_lor.toml")
        write(
            wannier_lor_toml,
            """[model]
source = "wannier"
model_file = $(repr(closed_tb))
[response]
fermi_energy_ev = 0.13
temperature_k = 300.0
photon_energies_ev = [0.2, 0.43]
[response.sampling]
kind = "bz_mesh"
k_mesh = [2, 2, 2]
spatial_dimension = 3
[response.execution]
fourier_backend = "direct"
[response.tasks.lor]
kind = "linear_optical_response"
[response.tasks.lor.relaxation]
gamma_intra_ev = 0.04
gamma_inter_ev = 0.05
[output]
output_root = $(repr(joinpath(root, "out_wannier_lor_toml")))
progress_enabled = false
""",
        )
        res_toml = read_task_input(wannier_lor_toml)
        @assert !isempty(explain_task_input(res_toml))
        run_task_input(res_toml; record_directory = joinpath(root, "rec_wannier_lor"))

        paired_toml = _first_use_paired_photon_input(root)
        paired_res = read_task_input(paired_toml)
        @assert !isempty(explain_task_input(paired_res))

        template_path = joinpath(root, "workflow_template.toml")
        Runtime.write_workflow_input_template(template_path, "wannierization", "ordinary")
        @assert isfile(template_path)

        operator_configs = _first_use_operator_configs(root)
        for cfg in (operator_configs.optical, operator_configs.paired_injection)
            for effective in Runtime.compile_task_configs(cfg)
                Runtime.validate_config(effective)
            end
        end

        @assert !MPI.Initialized()
        @assert Runtime.ACTIVE_PROGRESS[] === nothing
        @assert !any(
            pkg.name in (
                "HDF5",
                "JSON3",
                "WannierNLQGWannier",
                "WannierNLQGOperatorBundlePrecompileExt",
                "WannierNLQGOperatorBundleWsvecPrecompileExt",
            ) for pkg in keys(Base.loaded_modules)
        )
    finally
        rm(root; recursive = true, force = true)
    end
    return nothing
end

@setup_workload let
    _first_use_require_serial()
    if FIRST_USE_WORKLOAD_ENABLED
        _first_use_with_inferred_tagging() do
            @compile_workload begin
                precompile(_first_use_facade_coordination_workload, ())
                redirect_stdout(devnull) do
                    _first_use_facade_coordination_workload()
                end
            end
        end
    end
end
