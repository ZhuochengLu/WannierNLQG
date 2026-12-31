using WannierNLQG, MPI, LinearAlgebra, JSON3, Test, SHA

BLAS.set_num_threads(1)
MPI.Initialized() || MPI.Init()
include(joinpath(@__DIR__, "support", "FullMPIRankProfile.jl"))
const COMM = MPI.COMM_WORLD
const RANK = MPI.Comm_rank(COMM)
const RANKS = MPI.Comm_size(COMM)
const RUNTIME = WannierNLQG.Runtime
const CORE = WannierNLQG.Core
const OUTPUT_ROOT = abspath(only(ARGS))
RUNTIME.bundle_mpi_initialize()
@test RANKS in FullMPIRankProfile.adaptive_ranks()
@test realpath(dirname(pathof(WannierNLQG))) == joinpath(realpath(dirname(@__DIR__)), "src")

function decode_fixture_array(raw; complex_values = true)
    values =
        complex_values ? ComplexF64[complex(value...) for value in raw.values] :
        Float64.(raw.values)
    return reshape(values, Tuple(Int.(raw.shape)))
end

raw = JSON3.read(
    read(joinpath(@__DIR__, "fixtures", "nonorthogonal_adaptive_mpi_model.json"), String),
).model
model = CORE.NonorthogonalLocalizedModel(
    lattice = decode_fixture_array(raw.lattice_angstrom; complex_values = false),
    r_vectors = Int.(decode_fixture_array(raw.r_vectors; complex_values = false)),
    hamiltonian_r = decode_fixture_array(raw.raw_hamiltonian_r),
    overlap_r = decode_fixture_array(raw.raw_overlap_r),
    position_r = decode_fixture_array(raw.raw_position_r),
    spin_representation = Symbol(raw.spin_representation),
    magnetic_state = Symbol(raw.magnetic_state),
    spin_orbit_coupling = Bool(raw.spin_orbit_coupling),
    spin_ordering = Symbol(raw.spin_ordering),
    orbital_centers_cartesian = decode_fixture_array(
        raw.orbital_centers_cartesian;
        complex_values = false,
    ),
)

function numerical_tables(result)
    tables = Dict{String, Any}()
    for path in result.outputs
        endswith(path, ".dat") || continue
        rows = [
            parse.(Float64, split(line)) for
            line in eachline(path) if !isempty(strip(line)) && !startswith(strip(line), "#")
        ]
        @test !haskey(tables, basename(path))
        @test all(isfinite, (value for row in rows for value in row))
        tables[basename(path)] = rows
    end
    @test !isempty(tables)
    return tables
end

function numerical_diagnostics(directory)
    paths = [
        joinpath(root, file) for (root, _, files) in walkdir(directory) for
        file in files if file == "integration_diagnostics.txt"
    ]
    @test length(paths) == 1
    records = Dict(Pair(split(line, '='; limit = 2)...) for line in eachline(only(paths)))
    # Rank count is execution metadata. All algorithm controls and numerical results compare exactly.
    delete!(records, "execution_parallelism")
    for key in ("embedded_estimate", "evaluations", "termination", "estimate_converged")
        @test haskey(records, key)
    end
    return records
end

payload = Dict{String, Any}()
@testset "Synthetic nonorthogonal public adaptive responses, conventions I/II, dimensions 1/2/3" begin
    for convention in ("Convention_I", "Convention_II"),
        dimension in 1:3,
        quantity in ("SC", "IC", "SHG")

        id = "$(convention)-$(dimension)D-$(quantity)"
        directory = joinpath(OUTPUT_ROOT, id)
        physics =
            quantity == "SHG" ?
            SHGParameters(
                photon_energies = [0.8, 1.5, 2.1],
                fermi_energy = 0.4,
                temperature = 300.0,
                output = :both,
                response = :both,
            ) :
            OpticalParameters(
                photon_energies = [0.8, 1.5, 2.1],
                fermi_energy = 0.4,
                temperature = 300.0,
            )
        numerics =
            quantity == "SHG" ?
            Numerics(denominator_regularization = 0.001, broadening = 0.2, eta_correction = false) :
            Numerics(denominator_regularization = 0.001, broadening = 0.2)
        task = TaskSpec(
            id = lowercase(quantity),
            quantity = quantity,
            method = "Conventional",
            physics = physics,
            numerics = numerics,
            observable = FullTensor(),
        )
        lower = (0.65, 0.3, 0.4)
        upper = (0.95, 0.58, 0.69)
        cfg = TaskConfig(
            model = CORE.NonorthogonalLocalizedInput(model; wannier_center_convention = convention),
            sampling = KRegion(
                lower = lower[1:dimension],
                upper = upper[1:dimension],
                k_mesh = ntuple(_ -> 2, dimension),
            ),
            tasks = [task],
            execution = ExecutionOptions(
                fourier_backend = "direct",
                integration_algorithm = HAdaptiveCubature(
                    atol = 1e-12,
                    rtol = 1e-6,
                    max_evaluations = 2000,
                ),
            ),
            output = OutputOptions(
                output_root = directory,
                progress_enabled = false,
                response_output_digits = 17,
            ),
        )
        result = WannierNLQG.run(cfg)
        if RANK == 0
            payload[id] = Dict(
                "tables" => numerical_tables(result),
                "diagnostics" => numerical_diagnostics(directory),
            )
        end
    end
end

local_nodes = Vector{Vector{Float64}}()
@testset "Analytic SC/IC/THG complete one collective diagnostic finalization" begin
    lattice = 2Matrix{Float64}(I, 3, 3)
    hamiltonian = ComplexF64[-1 0.4; 0.4 1]
    input = AnalyticKInput(
        hamiltonian = (k, p) ->
            hamiltonian +
            k[1] * [0.1 0.3+0.2im; 0.3-0.2im -0.1] +
            k[1]^2 * [0.2 -0.1im; 0.1im -0.2],
        num_orbitals = 2,
        periodic = false,
        lattice = lattice,
        orbital_positions = [0.0 0.3; 0.0 0.2; 0.0 0.1],
        source_file = @__FILE__
    )
    for quantity in ("SC", "IC", "THG")
        directory = joinpath(OUTPUT_ROOT, "analytic-" * lowercase(quantity))
        physics =
            quantity == "THG" ?
            THGParameters(
                photon_energies = [0.8, 1.5],
                fermi_energy = 0.0,
                temperature = 300.0,
                output = :both,
                response = :both,
            ) :
            OpticalParameters(photon_energies = [0.8, 1.5], fermi_energy = 0.0, temperature = 300.0)
        task = TaskSpec(
            id = lowercase(quantity),
            quantity = quantity,
            method = "Conventional",
            physics = physics,
            observable = quantity == "THG" ? TensorComponents(TensorComponent(1, 1, 1, 1)) :
                         FullTensor(),
        )
        config = TaskConfig(
            model = input,
            sampling = KRegion(lower = (0.2,), upper = (0.3,), k_mesh = (1,)),
            tasks = [task],
            execution = ExecutionOptions(
                fourier_backend = "direct",
                integration_algorithm = HAdaptiveCubature(
                    atol = 1e-12,
                    rtol = 1e-6,
                    max_evaluations = 15,
                ),
            ),
            output = OutputOptions(
                output_root = directory,
                progress_enabled = false,
                response_output_digits = 17,
            ),
        )
        if quantity in ("SC", "IC")
            failed_config = TaskConfig(
                model = config.model,
                sampling = config.sampling,
                tasks = config.tasks,
                execution = config.execution,
                output = OutputOptions(
                    output_root = directory * "-failed-output",
                    system_name = "bad/name",
                    progress_enabled = false,
                ),
            )
            failure_message = ""
            failed = try
                WannierNLQG.run(failed_config)
                false
            catch exception
                failure_message = sprint(showerror, exception)
                true
            end
            @test failed
            @test occursin("opening file", failure_message)
            @test occursin("bad/name", failure_message)
            @test RANKS == 1 || occursin("adaptive collective completion failed", failure_message)
            @test MPI.Allreduce(Int(failed), +, COMM) == RANKS
        end
        result = WannierNLQG.run(config)
        if RANK == 0
            diagnostics = [
                joinpath(root, name) for (root, _, files) in walkdir(directory) for
                name in files if name == "native_derivatives.tsv"
            ]
            @test length(diagnostics) == 1
            payload["analytic-" * quantity] = Dict(
                "tables" => numerical_tables(result),
                "diagnostics" => numerical_diagnostics(directory),
            )
        end
    end
end

RANK == 0 && println("ADAPTIVE_FINISH_FAILURE_RECOVERY_COMPLETED")

@testset "Concurrent rule values preserve exact serial fields and collective recovery" begin
    @test_throws (RANKS == 1 ? ArgumentError : ErrorException) RUNTIME.bundle_mpi_collective_call(
        () -> RANK == 0 ? throw(ArgumentError("controlled completion failure")) : RANK;
        enabled = true,
    )
    @test RUNTIME.bundle_mpi_collective_call(() -> RANK; enabled = true) == RANK
    for dimension in 1:3
        domain = RUNTIME.IntegrationDomain{dimension}()
        rule_nodes = (15, 17, 33)[dimension]
        algorithm = HAdaptiveCubature(atol = 0.0, rtol = 1e-12, max_evaluations = rule_nodes + 1)
        evaluator = node -> ComplexF64[exp(3sum(node)) + im * sin(5node[1]), 1e-9 * cos(sum(node))]
        serial = RUNTIME.integrate_response(evaluator, domain, algorithm)
        actual = RUNTIME.integrate_response_mpi(evaluator, domain, algorithm)
        for field in fieldnames(typeof(serial))
            @test getfield(actual, field) == getfield(serial, field)
        end
    end
    domain = RUNTIME.IntegrationDomain{3}()
    algorithm = HAdaptiveCubature(max_evaluations = 33)
    # Complex scalar values need 64 estimated packet bytes. This cap forces several
    # packets within one rule while retaining exactly the reference arithmetic.
    bounded_value = node -> exp(sum(node)) + im*cos(node[1])
    bounded_serial = RUNTIME.integrate_response(bounded_value, domain, algorithm)
    bounded = RUNTIME.integrate_response_mpi(
        bounded_value,
        domain,
        algorithm;
        pending_memory_limit_bytes = 128,
    )
    for field in fieldnames(typeof(bounded_serial))
        @test getfield(bounded, field) == getfield(bounded_serial, field)
    end
    # FFT cache controls do not constrain Direct cubature transport. The same
    # established default1GiB packet cap and explicit pending-memory overrides apply.
    withenv("WANNIERNLQG_MIXED_MEMORY_LIMIT_BYTES" => "1") do
        uncached = RUNTIME.integrate_response_mpi(bounded_value, domain, algorithm)
        for field in fieldnames(typeof(bounded_serial))
            @test getfield(uncached, field) == getfield(bounded_serial, field)
        end
    end
    calls = Ref(0)
    rendezvoused = Ref(false)
    simultaneous = node -> begin
        calls[] += 1
        # The first root-only physical node establishes result storage. During
        # the following rule batch every rank has work and must enter this
        # rendezvous before any can return, proving simultaneous evaluator entry.
        if RANKS > 1 && !(RANK == 0 && calls[] == 1) && !rendezvoused[]
            @test MPI.Allreduce(1, +, COMM) == RANKS
            rendezvoused[] = true
        end
        2.0
    end
    @test RUNTIME.integrate_response_mpi(simultaneous, domain, algorithm).value ≈ 2.0
    @test RANKS == 1 || rendezvoused[]
    RANK == 0 && RANKS > 1 && println("ADAPTIVE_CONCURRENT_RULE_RENDEZVOUS ranks=", RANKS)
    @test_throws (RANKS == 1 ? ArgumentError : ErrorException) RUNTIME.integrate_response_mpi(
        node -> RANK == RANKS - 1 ? NaN : 1.0,
        domain,
        algorithm,
    )
    shape_calls = Ref(0)
    changing_shape =
        node -> begin
            shape_calls[] += 1
            RANKS == 1 ? ones(shape_calls[] == 1 ? 1 : 2) : (RANK == 0 ? [1.0] : [1.0, 2.0])
        end
    @test_throws (RANKS == 1 ? DimensionMismatch : ErrorException) RUNTIME.integrate_response_mpi(
        changing_shape,
        domain,
        algorithm,
    )
    if RANKS > 1
        @test_throws ErrorException RUNTIME.integrate_response_mpi(
            node -> 2.0,
            domain,
            algorithm;
            pending_memory_limit_bytes = 1,
        )
        @test_throws ArgumentError RUNTIME.integrate_response_mpi(
            node -> 2.0,
            domain,
            algorithm;
            pending_memory_limit_bytes = RANK + 1,
        )
    end
    @test RUNTIME.integrate_response_mpi(node -> 2.0, domain, algorithm).value ≈ 2.0
    RANK == 0 && println("ADAPTIVE_RULE_FAILURE_RECOVERY_COMPLETED")
end

# This fixture consumes the unchanged bounded-packet integrator. It observes
# evaluator ownership, not the private per-rank shape reference or whole-rule idleness.
packet_fixture_receipt = Ref{Any}(nothing)
if FullMPIRankProfile.adaptive_packet_fixture()
    @testset "Short scalar/tensor packets retain idle owners and recover collectively" begin
        domain = RUNTIME.IntegrationDomain{3}()
        algorithm = HAdaptiveCubature(max_evaluations = 33)
        serial_nodes = Vector{Vector{Float64}}()
        scalar_value = node -> exp(sum(node)) + im * cos(node[1])
        scalar_serial = RUNTIME.integrate_response(
            node -> (push!(serial_nodes, collect(node)); scalar_value(node)),
            domain,
            algorithm,
        )
        @test length(serial_nodes) == 33
        ordinals = Dict(Tuple(node) => ordinal for (ordinal, node) in enumerate(serial_nodes))
        @test length(ordinals) == 33
        prefix_nodes = min(3, max(1, RANKS - 1))
        scalar_trace = Int[]
        for tensor in (false, true)
            value_at =
                tensor ? (node -> ComplexF64[scalar_value(node) 0; 0 1e-9 * sin(sum(node))]) :
                scalar_value
            sample = value_at(first(serial_nodes))
            bytes_per_value = 4 * Base.summarysize(sample)
            limit = tensor ? 2 * bytes_per_value : 128
            capacity = CORE.ESKernel.WorkspacePlanning.batch_capacity(33, bytes_per_value, 0, limit)
            @test capacity == 2
            # Only this rank's nodes have usable values. Looking up an unowned
            # value is poison; the production ownership branch must skip it.
            owned_values = Dict(
                ordinal => value_at(node) for
                (ordinal, node) in enumerate(serial_nodes) if mod(ordinal - 1, RANKS) == RANK
            )
            trace = Int[]
            evaluator =
                node -> begin
                    ordinal = ordinals[Tuple(node)]
                    haskey(owned_values, ordinal) ||
                        error("unowned packet evaluator was called")
                    push!(trace, ordinal)
                    owned_values[ordinal]
                end
            reference =
                tensor ? RUNTIME.integrate_response(value_at, domain, algorithm) : scalar_serial
            actual = RUNTIME.integrate_response_mpi(
                evaluator,
                domain,
                algorithm;
                pending_memory_limit_bytes = limit,
            )
            @test trace == collect((RANK + 1):RANKS:33)
            @test isempty(filter(ordinal -> ordinal <= prefix_nodes, trace)) ==
                  (RANK >= prefix_nodes)
            for field in fieldnames(typeof(reference))
                @test getfield(actual, field) == getfield(reference, field)
            end
            tensor || append!(scalar_trace, trace)
        end
        # Failure after the root-only first packet reaches the existing terminal
        # broadcast. Every rank must return and reuse this same communicator.
        failure_sequence = min(3, RANKS)
        @test_throws ErrorException RUNTIME.integrate_response_mpi(
            node -> begin
                ordinal = ordinals[Tuple(node)]
                mod(ordinal - 1, RANKS) == RANK ||
                    error("unowned failure evaluator was called")
                ordinal == failure_sequence && error("controlled short-packet owner failure")
                scalar_value(node)
            end,
            domain,
            algorithm;
            pending_memory_limit_bytes = 128,
        )
        recovered = RUNTIME.integrate_response_mpi(
            scalar_value,
            domain,
            algorithm;
            pending_memory_limit_bytes = 128,
        )
        for field in fieldnames(typeof(scalar_serial))
            @test getfield(recovered, field) == getfield(scalar_serial, field)
        end
        packet_fixture_receipt[] = Dict(
            "capacity" => 2,
            "rule_nodes" => 33,
            "local_ordinals" => scalar_trace,
            "prefix_nodes" => prefix_nodes,
            "empty_prefix_owner" => (RANK >= prefix_nodes),
            "scalar_tensor_exact" => true,
            "failure_recovery" => true,
            "internal_shape_state_observed" => false,
        )
        RANK == 0 && println("ADAPTIVE_SHORT_PACKET_EMPTY_OWNERS_PASS ranks=", RANKS)
    end
end

@testset "Round-robin owner distribution and collective error recovery" begin
    domain = RUNTIME.IntegrationDomain(lower = [0.0], upper = [1.0], coordinates = :cartesian)
    algorithm = HAdaptiveCubature(atol = 1e-12, rtol = 1e-6, max_evaluations = 2000)
    serial_nodes = Vector{Vector{Float64}}()
    serial = RUNTIME.integrate_response(
        node -> (push!(serial_nodes, collect(node)); 2.0),
        domain,
        algorithm,
    )
    actual = RUNTIME.integrate_response_mpi(
        node -> (push!(local_nodes, collect(node)); 2.0),
        domain,
        algorithm,
    )
    @test serial.evaluations == 15
    @test local_nodes == serial_nodes[(RANK + 1):RANKS:end]
    for field in fieldnames(typeof(serial))
        @test getfield(actual, field) == getfield(serial, field)
    end
    @test isempty(local_nodes) == (RANK >= min(RANKS, serial.evaluations))
    error_domain =
        RUNTIME.IntegrationDomain(lower = zeros(3), upper = ones(3), coordinates = :cartesian)
    @test_throws ErrorException RUNTIME.integrate_response_mpi(
        node -> (RANK == RANKS-1 ? error("controlled final owner failure") : 1.0),
        error_domain,
        algorithm,
    )
    @test_throws ErrorException RUNTIME.integrate_response_mpi(
        node -> error("controlled root first-node failure; peers own no node"),
        domain,
        algorithm,
    )
    @test RUNTIME.integrate_response_mpi(node -> 2.0, domain, algorithm).value == 2.0
end

# External caller-owned MPI.COMM_WORLD lifecycle and compact retain_raw=false MPI regression
# (executed directly under the catalogued NonorthogonalAdaptiveMpiProbe.jl process on ranks >= 2).
if RANKS >= 2
    @testset "External caller-owned MPI.COMM_WORLD lifecycle and compact retain_raw=false" begin
        ext_root = joinpath(OUTPUT_ROOT, "external_mpi_ownership")
        function _ext_probe_model(
            shift::Float64;
            raw_defect::Float64 = 0.0,
            retain_raw::Bool = true,
        )
            lat = Matrix{Float64}(I, 3, 3)
            rv = Int[0 1 -1; 0 0 0; 0 0 0]
            hr = zeros(ComplexF64, 2, 2, 3)
            sr = zeros(ComplexF64, 2, 2, 3)
            pr = zeros(ComplexF64, 2, 2, 3, 3)
            hr[:, :, 1] .= ComplexF64[0.4 + shift 0.8; 0.8 -0.4]
            hr[1, 2, 1] += raw_defect
            hr[2, 1, 1] -= raw_defect
            hr[:, :, 2] .= ComplexF64[0.0 0.5; 0.0 0.0]
            hr[:, :, 3] .= ComplexF64[0.0 0.0; 0.5 0.0]
            sr[:, :, 1] .= Matrix{ComplexF64}(I, 2, 2)
            pr[1, 1, 1, 1] = 0.1
            pr[2, 2, 1, 1] = 0.35
            return CORE.NonorthogonalLocalizedModel(
                lattice = lat,
                r_vectors = rv,
                hamiltonian_r = hr,
                overlap_r = sr,
                position_r = pr,
                retain_raw = retain_raw,
            )
        end

        shared_input = CORE.NonorthogonalLocalizedInput(
            _ext_probe_model(0.0);
            parameters = (case = "external_mpi_probe",),
            copy_data = false,
        )
        lor_task = TaskSpec(
            id = "ext_mpi_lor",
            quantity = "LOR",
            method = "Conventional",
            physics = LinearOpticalResponseParameters(
                photon_energies = [0.7, 1.4],
                fermi_energy = 0.0,
                temperature = 300.0,
                relaxation = SeparateRelaxation(gamma_intra_ev = 0.05, gamma_inter_ev = 0.05),
            ),
            numerics = nothing,
            observable = FullTensor(),
        )

        # 1. Two consecutive normal runs sharing one NonorthogonalLocalizedInput under caller MPI.
        for (idx, mesh) in ((1, (2, 1)), (2, (3, 1)))
            cfg = TaskConfig(
                model = shared_input,
                sampling = BZMesh(k_mesh = mesh, spatial_dimension = 3),
                tasks = [lor_task],
                execution = ExecutionOptions(fourier_backend = "direct"),
                output = OutputOptions(
                    output_root = joinpath(ext_root, "normal_$(idx)"),
                    progress_enabled = false,
                ),
            )
            @test cfg.model === shared_input
            res = WannierNLQG.run(cfg)
            @test MPI.Initialized() && !MPI.Finalized() && !RUNTIME.MPI_BUNDLE_ACTIVE[]
            RANK == 0 && @test !isempty(res.outputs)
        end

        # 2. Coordinated collective admission failure across all ranks.
        bad_input =
            RANK == 1 ?
            CORE.NonorthogonalLocalizedInput(_ext_probe_model(0.25); copy_data = false) :
            shared_input
        caught_bad = false
        try
            WannierNLQG.run(
                TaskConfig(
                    model = bad_input,
                    sampling = BZMesh(k_mesh = (2, 1), spatial_dimension = 3),
                    tasks = [lor_task],
                    execution = ExecutionOptions(fourier_backend = "direct"),
                    output = OutputOptions(
                        output_root = joinpath(ext_root, "coordinated_fail"),
                        progress_enabled = false,
                    ),
                ),
            )
        catch
            caught_bad = true
        end
        @test caught_bad
        @test MPI.Initialized() && !MPI.Finalized() && !RUNTIME.MPI_BUNDLE_ACTIVE[]

        # 3. Caller communicator remains healthy across Allreduce and Barrier.
        @test MPI.Allreduce(RANK + 1, +, COMM) == (RANKS * (RANKS + 1)) ÷ 2
        MPI.Barrier(COMM)

        # 4. Third run with 1 k-point exercises empty-work ranks (rank >= 1) and succeeds.
        res3 = WannierNLQG.run(
            TaskConfig(
                model = shared_input,
                sampling = BZMesh(k_mesh = (1, 1), spatial_dimension = 3),
                tasks = [lor_task],
                execution = ExecutionOptions(fourier_backend = "direct"),
                output = OutputOptions(
                    output_root = joinpath(ext_root, "empty_work_rank"),
                    progress_enabled = false,
                ),
            ),
        )
        @test MPI.Initialized() && !MPI.Finalized() && !RUNTIME.MPI_BUNDLE_ACTIVE[]
        RANK == 0 && @test !isempty(res3.outputs)

        # 5. Compact retain_raw=false with 1 k-point (empty-work rank >= 1) emits null JSON diagnostics.
        compact_input = CORE.NonorthogonalLocalizedInput(
            _ext_probe_model(0.0; raw_defect = 1e-12, retain_raw = false);
            parameters = (case = "external_mpi_compact",),
            copy_data = false,
        )
        compact_dir = joinpath(ext_root, "compact_empty_rank")
        res4 = WannierNLQG.run(
            TaskConfig(
                model = compact_input,
                sampling = BZMesh(k_mesh = (1, 1), spatial_dimension = 3),
                tasks = [lor_task],
                execution = ExecutionOptions(fourier_backend = "direct"),
                output = OutputOptions(output_root = compact_dir, progress_enabled = true),
            ),
        )
        @test MPI.Initialized() && !MPI.Finalized() && !RUNTIME.MPI_BUNDLE_ACTIVE[]
        if RANK == 0
            @test !isempty(res4.outputs)
            jsonl_paths = [
                joinpath(root, name) for (root, _, files) in walkdir(compact_dir) for
                name in files if name == "progress.jsonl"
            ]
            @test !isempty(jsonl_paths)
            jsonl = join(read.(jsonl_paths, String), "\n")
            @test occursin("\"raw_diagnostics_status\":\"not_evaluated_raw_not_retained\"", jsonl)
            @test occursin("\"original_normalized_eigen_residual\":null", jsonl)
        end

        # 6. Cross-rank compact mismatch ("same effective, different raw") is rejected collectively.
        mismatch_raw_input =
            RANK == 1 ?
            CORE.NonorthogonalLocalizedInput(
                _ext_probe_model(0.0; raw_defect = -1e-12, retain_raw = false);
                parameters = (case = "external_mpi_compact",),
                copy_data = false,
            ) : compact_input
        caught_compact = false
        try
            WannierNLQG.run(
                TaskConfig(
                    model = mismatch_raw_input,
                    sampling = BZMesh(k_mesh = (2, 1), spatial_dimension = 3),
                    tasks = [lor_task],
                    execution = ExecutionOptions(fourier_backend = "direct"),
                    output = OutputOptions(
                        output_root = joinpath(ext_root, "compact_mismatch"),
                        progress_enabled = false,
                    ),
                ),
            )
        catch
            caught_compact = true
        end
        @test caught_compact
        @test MPI.Initialized() && !MPI.Finalized() && !RUNTIME.MPI_BUNDLE_ACTIVE[]
        MPI.Barrier(COMM)

        # 7. Root-I/O failure on native model path (output_root points to an existing regular file):
        #    both ranks must throw synchronously without deadlocking, preserving caller MPI.
        blocked_native_root = joinpath(ext_root, "blocked_native_root.file")
        if RANK == 0
            write(blocked_native_root, "regular file blocking mkpath\n")
        end
        MPI.Barrier(COMM)
        caught_native_io = false
        native_io_error = ""
        try
            WannierNLQG.run(
                TaskConfig(
                    model = shared_input,
                    sampling = BZMesh(k_mesh = (2, 1), spatial_dimension = 3),
                    tasks = [lor_task],
                    execution = ExecutionOptions(fourier_backend = "direct"),
                    output = OutputOptions(
                        output_root = blocked_native_root,
                        progress_enabled = false,
                    ),
                ),
            )
        catch exception
            caught_native_io = true
            native_io_error = sprint(showerror, exception)
        end
        @test caught_native_io
        @test occursin("global root setup failed", native_io_error)
        @test MPI.Initialized() && !MPI.Finalized() && !RUNTIME.MPI_BUNDLE_ACTIVE[]
        @test MPI.Allreduce(RANK + 1, +, COMM) == (RANKS * (RANKS + 1)) ÷ 2
        MPI.Barrier(COMM)

        # 8. Root-I/O failure on file/HDF5 ModelInput path (output_root points to an existing regular file):
        #    both ranks must throw synchronously without deadlocking, preserving caller MPI.
        bundle_path = joinpath(ext_root, "minimal_bundle.h5")
        blocked_file_root = joinpath(ext_root, "blocked_file_root.file")
        if RANK == 0
            write(blocked_file_root, "regular file blocking mkpath\n")
            lat_b = 2.0 .* Matrix{Float64}(I, 3, 3)
            rvec_b = [-1 0 1; 0 0 0; 0 0 0]
            h_b = zeros(ComplexF64, 2, 2, 3)
            h_b[:, :, 2] .= ComplexF64[-0.5 0.0; 0.0 0.7]
            h_b[:, :, 1] .= ComplexF64[0.1 0.05; 0.05 -0.1]
            h_b[:, :, 3] .= h_b[:, :, 1]'
            r_b = zeros(ComplexF64, 2, 2, 3, 3)
            r_b[1, 2, 1, 2] = 0.2
            r_b[2, 1, 1, 2] = 0.2
            centers_b = zeros(Float64, 2, 3)
            WannierNLQG.IO.write_real_space_operator_bundle(
                bundle_path,
                lat_b,
                ones(Int, 3),
                Dict(
                    CORE.REAL_SPACE_HAMILTONIAN => CORE.RealSpaceOperator(
                        CORE.RealSpaceOperatorSymmetrySpec(CORE.REAL_SPACE_HAMILTONIAN, 0, 1, 1),
                        rvec_b,
                        h_b,
                    ),
                    CORE.REAL_SPACE_POSITION => CORE.RealSpaceOperator(
                        CORE.RealSpaceOperatorSymmetrySpec(CORE.REAL_SPACE_POSITION, 1, -1, 1),
                        rvec_b,
                        r_b,
                    ),
                );
                overwrite = true,
                geometry = Dict(
                    "wannier_center_policy" => "symmetrize",
                    "real_space_replica_policy" => "input",
                    "production_eligible" => true,
                    "minimum_distance_materialized" => false,
                    "mp_grid" => [2, 1, 1],
                    "wannier_center_tolerance" => 1.0e-8,
                    "wigner_seitz_tolerance" => 1.0e-5,
                    "wigner_seitz_search_size" => 3,
                    "raw_wannier_centers_cartesian" => centers_b,
                    "raw_wannier_centers_fractional" => centers_b * inv(lat_b),
                    "final_wannier_centers_cartesian" => centers_b,
                    "final_wannier_centers_fractional" => centers_b * inv(lat_b),
                    "center_alignment_lattice_shifts" => zeros(Int, 2, 3),
                    "replica_mapping_reference" => repeat("0", 64),
                ),
            )
        end
        MPI.Barrier(COMM)
        caught_file_io = false
        file_io_error = ""
        try
            WannierNLQG.run(
                TaskConfig(
                    model = ModelInput(real_space_operator_bundle_file = bundle_path),
                    sampling = BZMesh(k_mesh = (2, 1, 1)),
                    tasks = [lor_task],
                    execution = ExecutionOptions(fourier_backend = "direct"),
                    output = OutputOptions(
                        output_root = blocked_file_root,
                        progress_enabled = false,
                    ),
                ),
            )
        catch exception
            caught_file_io = true
            file_io_error = sprint(showerror, exception)
        end
        @test caught_file_io
        @test occursin("global root setup failed", file_io_error)
        @test MPI.Initialized() && !MPI.Finalized() && !RUNTIME.MPI_BUNDLE_ACTIVE[]
        @test MPI.Allreduce(RANK + 1, +, COMM) == (RANKS * (RANKS + 1)) ÷ 2
        MPI.Barrier(COMM)

        # Follow-up normal ModelInput run confirms caller communicator remains fully usable.
        res_file_ok = WannierNLQG.run(
            TaskConfig(
                model = ModelInput(real_space_operator_bundle_file = bundle_path),
                sampling = BZMesh(k_mesh = (2, 1, 1)),
                tasks = [lor_task],
                execution = ExecutionOptions(fourier_backend = "direct"),
                output = OutputOptions(
                    output_root = joinpath(ext_root, "file_model_ok"),
                    progress_enabled = false,
                ),
            ),
        )
        @test MPI.Initialized() && !MPI.Finalized() && !RUNTIME.MPI_BUNDLE_ACTIVE[]
        RANK == 0 && @test !isempty(res_file_ok.outputs)
        MPI.Barrier(COMM)
        RANK == 0 && println("MPI_ROOT_IO_FAILURE_SYNC_PASS")
        RANK == 0 && println("EXTERNAL_MPI_OWNERSHIP_PROBE_PASS")
    end
end

write(
    joinpath(OUTPUT_ROOT, "rank-$(RANK).json"),
    JSON3.write(
        Dict(
            "rank" => RANK,
            "ranks" => RANKS,
            "pid" => getpid(),
            "source" => realpath(dirname(@__DIR__)),
            "probe_sha256" => bytes2hex(sha256(read(@__FILE__))),
            "normal_constant_local_nodes" => length(local_nodes),
            "normal_empty_owner_boundary_exercised" => RANKS > 15,
            "mpi_profile" => get(ENV, "WANNIERNLQG_TEST_MPI_PROFILE", "legacy16"),
            "mpi_library_version" => MPI.Get_library_version(),
            "short_packet_fixture" => packet_fixture_receipt[],
        ),
    ),
)
if RANK == 0
    @test length(payload) == 21
    write(joinpath(OUTPUT_ROOT, "numerical.json"), JSON3.write(payload))
    println("NONORTHOGONAL_ADAPTIVE_MPI_PROBE_PASS")
end
MPI.Finalized() || MPI.Finalize()
