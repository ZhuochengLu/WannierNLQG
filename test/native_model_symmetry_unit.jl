module NativeModelSymmetryTests

using WannierNLQG, LinearAlgebra, Random, Test, JSON3, SHA, Printf

include(joinpath(@__DIR__, "support", "NativeModelSymmetryTestSupport.jl"))
using .NativeModelSymmetryTestSupport:
    _build_mm2prime_test_model,
    _build_pt_afm_test_model,
    _build_centrosym_nonmag_test_model,
    _read_dat_matrix,
    _read_sym_summary

const R = WannierNLQG.Runtime
const RR = WannierNLQG.WannierNLQGResponses.Runtime
const C = WannierNLQG.Core
const ROOT = dirname(dirname(pathof(WannierNLQG)))

Random.seed!(971)
lat=Matrix{Float64}(I, 3, 3)*3
rv=[0 1 -1 0 0 0 0; 0 0 0 1 -1 0 0; 0 0 0 0 0 1 -1]
h=zeros(ComplexF64, 4, 4, 7);
h[:, :, 1]=Diagonal([-1.4, -0.8, 0.9, 1.6])
for j in (2, 4, 6)
    ;
    h[:, :, j].=0.08randn(ComplexF64, 4, 4);
    h[:, :, j + 1].=h[:, :, j]';
end
tau=repeat(rand(3, 2)*0.4; inner = (1, 2))
spin=zeros(ComplexF64, 4, 4, 3)
spin[:, :, 1]=[0 1 0 0; 1 0 0 0; 0 0 0 1; 0 0 1 0]
spin[:, :, 2]=[0 -im 0 0; im 0 0 0; 0 0 0 -im; 0 0 im 0]
spin[:, :, 3]=Diagonal([1, -1, 1, -1])
time_reversal=kron(Matrix{ComplexF64}(I, 2, 2), ComplexF64[0 1; -1 0])
for r in axes(h, 3)
    h[:, :, r].=(h[:, :, r]+time_reversal*conj.(h[:, :, r])*time_reversal')/2
end
params=(lattice = lat, rv = rv, h = h, spin = spin)
function hj(k, p, order)
    out=zeros(promote_type(ComplexF64, eltype(k)), 4, 4, ntuple(_->3, order)...)
    for r in axes(p.rv, 2)
        v=transpose(p.lattice)*p.rv[:, r];
        phase=exp(im*sum(v .* k))
        for ix in CartesianIndices(ntuple(_->3, order))
            factor=phase*prod((im*v[a] for a in Tuple(ix)); init = 1.0+0im)
            view(out,:,:,(Tuple(ix)...)).+=factor .* p.h[:, :, r]
        end
    end
    return out
end
ham(k, p)=hj(k, p, 0)
d1(k, p)=hj(k, p, 1)
d2(k, p)=hj(k, p, 2)
d3(k, p)=hj(k, p, 3)
sp(k, p)=p.spin
native=RealSpaceTBInput(
    lattice = lat,
    r_vectors = rv,
    hamiltonian_r = h,
    orbital_positions = tau,
    position_model = :point_orbitals,
    operators = (spin = spin,),
)
analytic=AnalyticKInput(
    hamiltonian = ham,
    derivatives = (d1, d2, d3),
    num_orbitals = 4,
    lattice = lat,
    orbital_positions = tau,
    operators = (spin = spin,),
    parameters = params,
    source_file = @__FILE__
)
function numbers(path)
    reduce(
        vcat,
        [
            parse.(Float64, split(line)) for
            line in eachline(path) if !isempty(strip(line)) && !startswith(strip(line), "#")
        ];
        init = Float64[],
    )
end
operations=[
    PointOrbitalSymmetryOperation(
        rotation_fractional = Matrix{Int}(I, 3, 3),
        representation = Matrix{ComplexF64}(I, 4, 4),
    ),
    PointOrbitalSymmetryOperation(
        rotation_fractional = Matrix{Int}(I, 3, 3),
        antiunitary = true,
        representation = time_reversal,
    ),
]
outroot=mktempdir()
println("SYMMETRY_ROOT ", outroot)
@test length(R.RESPONSE_SYMMETRY_SUPPORTED_TASKS) == 66
failures=String[]
for (index, t) in enumerate(R.TASK_DEFINITIONS)
    q=R.quantity_symbol(t.quantity);
    m=R.method_symbol(t.method);
    calc=R.calculation_symbol(t.calculation)
    q in RR._LEGACY_PHOTOGALVANIC_SYMMETRY_QUANTITIES || continue
    (q, m, calc) in R.RESPONSE_SYMMETRY_SUPPORTED_TASKS || continue
    label=string(q, "/", m, "/", calc)
    mod=Module(gensym(:SymmetryExample));
    Core.eval(mod, :(include(path)=Base.include(@__MODULE__, path)))
    Base.include(mod, joinpath(ROOT, "examples/tasks", string(calc), string(q, "_", m, ".jl")))
    template=Base.invokelatest(
        mod.build_config;
        k_mesh = (3, 3),
        output_root = mktempdir(),
        progress_enabled = false,
    )
    for (name, model) in (("tb", native), ("analytic", analytic))
        try
            artifact=write_native_response_symmetry(
                joinpath(outroot, string(index, "-", name, ".json")),
                model,
                operations,
            )
            outputs=[]
            for mode in ("full", "reduced")
                cfg=TaskConfig(
                    model = model,
                    sampling = template.sampling,
                    tasks = template.tasks,
                    execution = ExecutionOptions(
                        fourier_backend = "direct",
                        response_symmetry_file = artifact,
                        response_symmetry_report_enabled = true,
                        response_symmetry_kmesh_mode = mode,
                    ),
                    output = OutputOptions(
                        output_root = joinpath(outroot, string(index), name, mode),
                        response_output_digits = 16,
                        progress_enabled = false,
                    ),
                )
                result=Base.invokelatest(WannierNLQG.run, cfg)
                leaves=isempty(result.task_results) ? (result,) : result.task_results
                for leaf in leaves
                    summary=JSON3.read(
                        read(joinpath(leaf.run_dir, "response_symmetry_summary.json"), String),
                    )
                    @test summary.status == "COMPUTATION_READY"
                    @test summary.schema == "wanniernlqg.response-symmetry-summary/2.0"
                    @test summary.model_binding == "complete_definition_byte_comparison/1"
                    @test !haskey(summary, :artifact_sha256) && !haskey(summary, :model_sha256)
                    @test !summary.production_eligible
                    @test !("FINITE_MODEL_NOT_MATERIAL_QUALIFIED" in summary.warnings)
                end
                push!(outputs, filter(p->endswith(p, ".dat"), result.outputs))
            end
            @test length(outputs[1])==length(outputs[2])>0
            for (a, b) in zip(outputs...)
                @test numbers(a) ≈ numbers(b) atol=1e-10 rtol=1e-8
            end
            println("PASS_SYMMETRY ", name, " ", label)
        catch exception
            push!(failures, name*"/"*label)
            println("FAIL_SYMMETRY ", name, " ", label, " ", sprint(showerror, exception))
        end
        flush(stdout)
    end
end
println("SYMMETRY_DONE ", failures)
isempty(failures)||error("symmetry comparisons failed")
@testset "Native symmetry rejects invalid qualification" begin
    fixture=Module(gensym(:SymmetryNegative));
    Core.eval(fixture, :(include(path)=Base.include(@__MODULE__, path)))
    Base.include(fixture, joinpath(ROOT, "examples/tasks/integral/shift_current_conventional.jl"))
    template=Base.invokelatest(
        fixture.build_config;
        k_mesh = (3, 3),
        output_root = mktempdir(),
        progress_enabled = false,
    )
    function configured(model, artifact)
        TaskConfig(
            model = model,
            sampling = template.sampling,
            tasks = template.tasks,
            execution = ExecutionOptions(
                fourier_backend = "direct",
                response_symmetry_file = artifact,
                response_symmetry_report_enabled = true,
                response_symmetry_kmesh_mode = "reduced",
            ),
            output = OutputOptions(output_root = mktempdir(), progress_enabled = false),
        )
    end
    function rejection(config)
        try
            Base.invokelatest(WannierNLQG.run, config)
            return "NOT_REJECTED"
        catch exception
            return sprint(showerror, exception)
        end
    end
    artifact=write_native_response_symmetry(
        joinpath(outroot, "negative-model.json"),
        native,
        operations,
    )
    @test occursin(
        "NATIVE_SYMMETRY_MODEL_DEFINITION_MISMATCH",
        rejection(configured(analytic, artifact)),
    )
    false_time_reversal=PointOrbitalSymmetryOperation(
        rotation_fractional = Matrix{Int}(I, 3, 3),
        antiunitary = true,
        representation = Matrix{ComplexF64}(I, 4, 4),
    )
    bad=write_native_response_symmetry(
        joinpath(outroot, "negative-operation.json"),
        native,
        [first(operations), false_time_reversal],
    )
    @test occursin("covariance", rejection(configured(native, bad)))
    bounded=AnalyticKInput(
        hamiltonian = ham,
        num_orbitals = 4,
        lattice = lat,
        orbital_positions = tau,
        operators = (spin = spin,),
        parameters = params,
        periodic = false,
        source_file = @__FILE__
    )
    @test_throws ArgumentError write_native_response_symmetry(
        joinpath(outroot, "bounded.json"),
        bounded,
        operations,
    )
    @test_throws ArgumentError PointOrbitalSymmetryOperation(
        rotation_fractional = Matrix{Int}(I, 3, 3),
        representation = 2Matrix{ComplexF64}(I, 4, 4),
    )
    # A square-lattice rotation is valid for the model, but not for a 3 x 4 mesh.
    square_model=RealSpaceTBInput(
        lattice = lat,
        r_vectors = zeros(Int, 3, 1),
        hamiltonian_r = reshape(Matrix(Diagonal([-1.4, -0.8, 0.9, 1.6])), 4, 4, 1),
        orbital_positions = zeros(3, 4),
    )
    quarter=[0 -1 0; 1 0 0; 0 0 1]
    square_operations=[
        PointOrbitalSymmetryOperation(
            rotation_fractional = quarter^j,
            representation = Matrix{ComplexF64}(I, 4, 4),
        ) for j in 0:3
    ]
    square_artifact=write_native_response_symmetry(
        joinpath(outroot, "nonclosed-grid.json"),
        square_model,
        square_operations,
    )
    nonclosed=TaskConfig(
        model = square_model,
        sampling = BZMesh(k_mesh = (3, 4), spatial_dimension = 2),
        tasks = template.tasks,
        execution = ExecutionOptions(
            fourier_backend = "direct",
            response_symmetry_file = square_artifact,
            response_symmetry_kmesh_mode = "reduced",
        ),
        output = OutputOptions(output_root = mktempdir(), progress_enabled = false),
    )
    @test occursin("mesh", lowercase(rejection(nonclosed)))
    # This perturbation and its first two jets vanish on a 3-point mesh,
    # but break time reversal at the Projector stencil offsets.
    perturbation=kron(Matrix{ComplexF64}(I, 2, 2), ComplexF64[1 0; 0 -1])
    offset_hamiltonian(k, p)=ham(k, p)+1e12*(1-cos(9k[1]))^2*perturbation
    offset_model=AnalyticKInput(
        hamiltonian = offset_hamiltonian,
        num_orbitals = 4,
        lattice = lat,
        orbital_positions = tau,
        operators = (spin = spin,),
        parameters = params,
        source_file = @__FILE__
    )
    offset_artifact=write_native_response_symmetry(
        joinpath(outroot, "offset-broken.json"),
        offset_model,
        operations,
    )
    projector_fixture=Module(gensym(:OffsetNegative));
    Core.eval(projector_fixture, :(include(path)=Base.include(@__MODULE__, path)))
    Base.include(
        projector_fixture,
        joinpath(ROOT, "examples/tasks/integral/shift_current_projector.jl"),
    )
    projector_template=Base.invokelatest(
        projector_fixture.build_config;
        k_mesh = (3, 3),
        output_root = mktempdir(),
        progress_enabled = false,
    )
    offset_cfg=TaskConfig(
        model = offset_model,
        sampling = projector_template.sampling,
        tasks = projector_template.tasks,
        execution = ExecutionOptions(
            fourier_backend = "direct",
            response_symmetry_file = offset_artifact,
            response_symmetry_report_enabled = true,
            response_symmetry_kmesh_mode = "reduced",
        ),
        output = OutputOptions(output_root = mktempdir(), progress_enabled = false),
    )
    @test occursin("covariance", rejection(offset_cfg))
end

@testset "Nontrivial unitary reduction with nonzero allowed response" begin
    for name in ("real_space_tb", "periodic_analytic")
        tutorial=Module(gensym(:UnitaryTutorial));
        Core.eval(tutorial, :(include(path)=Base.include(@__MODULE__, path)))
        Base.include(tutorial, joinpath(ROOT, "examples/native_models", name*".jl"))
        model=Base.invokelatest(tutorial.build_model)
        operations2=[
            PointOrbitalSymmetryOperation(
                rotation_fractional = Matrix{Int}(I, 3, 3),
                representation = Matrix{ComplexF64}(I, 2, 2),
            ),
            PointOrbitalSymmetryOperation(
                rotation_fractional = diagm([1, -1, 1]),
                representation = Matrix{ComplexF64}(I, 2, 2),
            ),
        ]
        artifact=write_native_response_symmetry(
            joinpath(outroot, "mirror-"*name*".json"),
            model,
            operations2,
        )
        template=Base.invokelatest(
            tutorial.shift_config,
            model,
            BZMesh(k_mesh = (3, 3), spatial_dimension = 2),
            mktempdir(),
        )
        tables=[]
        for mode in ("full", "reduced")
            cfg=TaskConfig(
                model = model,
                sampling = template.sampling,
                tasks = template.tasks,
                execution = ExecutionOptions(
                    fourier_backend = "direct",
                    response_symmetry_file = artifact,
                    response_symmetry_report_enabled = true,
                    response_symmetry_kmesh_mode = mode,
                ),
                output = OutputOptions(
                    output_root = mktempdir(),
                    progress_enabled = false,
                    response_output_digits = 16,
                ),
            )
            result=Base.invokelatest(WannierNLQG.run, cfg)
            file=only(filter(path->endswith(path, ".dat"), result.outputs))
            rows=[
                parse.(Float64, split(line)) for
                line in eachline(file) if !isempty(strip(line)) && !startswith(strip(line), "#")
            ]
            @test maximum(abs(row[3]) for row in rows)>1e-12
            @test maximum(maximum(abs, row[5:end]) for row in rows)<1e-10
            push!(tables, reduce(vcat, rows))
        end
        @test tables[1] ≈ tables[2] atol=1e-10 rtol=1e-8
    end
end

@testset "Native symmetry adopts complete definitions without certificates" begin
    io_layer = WannierNLQG.IO
    directory = mktempdir()
    path = joinpath(directory, "symmetry.json")
    write_native_response_symmetry(path, native, operations)
    payload = JSON3.read(read(path, String), Dict{String, Any})
    @test payload["schema"] == io_layer.NATIVE_RESPONSE_SYMMETRY_SCHEMA
    @test !haskey(payload, "model_sha256")
    first_definition = joinpath(directory, payload["model_definition"]["file"])
    artifact = io_layer.read_native_response_symmetry(path)
    @test io_layer.validate_native_response_symmetry_model(artifact, native) === nothing
    @test io_layer.validate_native_response_symmetry_model(artifact, deepcopy(native)) === nothing
    changed = copy(h)
    changed[1, 1, 1] = nextfloat(real(changed[1, 1, 1]))
    one_ulp = RealSpaceTBInput(;
        lattice = lat,
        r_vectors = rv,
        hamiltonian_r = changed,
        orbital_positions = tau,
        position_model = :point_orbitals,
        operators = (spin = spin,),
    )
    @test_throws ArgumentError io_layer.validate_native_response_symmetry_model(artifact, one_ulp)
    retired = deepcopy(native)
    C.invalidate_scientific_data!(retired)
    @test_throws ArgumentError io_layer.validate_native_response_symmetry_model(artifact, retired)
    copied_directory = mktempdir()
    copied_path = joinpath(copied_directory, "copied.json")
    cp(path, copied_path)
    cp(first_definition, joinpath(copied_directory, basename(first_definition)))
    @test io_layer.validate_native_response_symmetry_model(
        io_layer.read_native_response_symmetry(copied_path),
        native,
    ) === nothing
    # Select a body byte after the version and backend lines. A hardcoded offset
    # can instead damage the version header when its encoding revision changes.
    definition_bytes = read(first_definition)
    version_end = findfirst(==(UInt8('\n')), definition_bytes)
    backend_end = findnext(==(UInt8('\n')), definition_bytes, version_end + 1)
    @assert backend_end !== nothing && backend_end < length(definition_bytes)
    body_offset = backend_end # seek uses zero-based offsets: first byte after newline.
    open(first_definition, "r+") do stream
        seek(stream, body_offset)
        original = read(stream, UInt8)
        seek(stream, body_offset)
        write(stream, xor(original, UInt8(1)))
    end
    @test_throws ArgumentError io_layer.validate_native_response_symmetry_source(artifact)
    changed_artifact = io_layer.read_native_response_symmetry(path)
    @test_throws ArgumentError io_layer.validate_native_response_symmetry_model(
        changed_artifact,
        native,
    )
    # Header corruption is a separate, deliberately early reader rejection.
    bad_header_file = joinpath(directory, "bad-header.definition")
    cp(first_definition, bad_header_file)
    open(bad_header_file, "r+") do stream
        original = read(stream, UInt8)
        seekstart(stream)
        write(stream, xor(original, UInt8(1)))
    end
    bad_header_payload = deepcopy(payload)
    bad_header_payload["model_definition"]["file"] = basename(bad_header_file)
    bad_header_path = joinpath(directory, "bad-header.json")
    write(bad_header_path, JSON3.write(bad_header_payload))
    @test_throws ArgumentError io_layer.read_native_response_symmetry(bad_header_path)
    write_native_response_symmetry(path, native, operations)
    fresh = JSON3.read(read(path, String), Dict{String, Any})
    @test fresh["model_definition"]["file"] != payload["model_definition"]["file"]
    @test isfile(first_definition)
    @test_throws ArgumentError io_layer.validate_native_response_symmetry_source(changed_artifact)
    old_schema = deepcopy(fresh)
    old_schema["schema"] = "wanniernlqg.point-orbital-response-symmetry/1.0"
    write(path, JSON3.write(old_schema))
    @test_throws ArgumentError io_layer.read_native_response_symmetry(path)
    invalid = deepcopy(fresh)
    invalid["model_definition"]["file"] = "../outside"
    write(path, JSON3.write(invalid))
    @test_throws ArgumentError io_layer.read_native_response_symmetry(path)
    invalid = deepcopy(fresh)
    invalid["model_definition"]["bytes"] += 1
    write(path, JSON3.write(invalid))
    @test_throws ArgumentError io_layer.read_native_response_symmetry(path)
    invalid = deepcopy(fresh)
    invalid["model_sha256"] = repeat("a", 64)
    write(path, JSON3.write(invalid))
    @test_throws ArgumentError io_layer.read_native_response_symmetry(path)
    write(path, JSON3.write(fresh))
    symlink(
        joinpath(directory, fresh["model_definition"]["file"]),
        joinpath(directory, "linked-definition"),
    )
    invalid = deepcopy(fresh)
    invalid["model_definition"]["file"] = "linked-definition"
    write(path, JSON3.write(invalid))
    @test_throws ArgumentError io_layer.read_native_response_symmetry(path)
    write(path, JSON3.write(fresh))
    artifact = io_layer.read_native_response_symmetry(path)
    open(artifact.definition_path, "a") do stream
        write(stream, UInt8(0))
    end
    @test_throws ArgumentError io_layer.validate_native_response_symmetry_source(artifact)
    @test_throws ArgumentError io_layer.read_native_response_symmetry(path)
end

@testset "Phase 2 Commit 2.3: 30-quantity algebraic symmetry & SHG 7-term covariance" begin
    mm2_model, mm2_ops, mm2_rops = _build_mm2prime_test_model()
    for q in WannierNLQG.Responses.RESPONSE_SYMMETRY_QUANTITIES
        for op in mm2_rops, part in (:real, :imaginary)
            D = WannierNLQG.Responses.response_symmetry_action_matrix(
                q,
                3,
                op.rotation_cartesian,
                op.antiunitary;
                component_part = part,
            )
            @test maximum(abs, D' * D - Matrix{Float64}(I, size(D)...)) < 1e-13
        end
        tp = RR._response_tensor_symmetry_plan(q, 3, mm2_rops; numerical_reduction = true)
        @test tp.projector_idempotence_residual < 1e-12
        @test tp.imaginary_projector_idempotence_residual < 1e-12
        @test !isempty(RR._response_symmetry_tensor_symbol(q))
        @test RR._response_time_reversal_channel_table(q) isa NamedTuple
        @test length(RR._response_ordered_slot_report(tp)) == length(tp.component_labels)
    end

    # Gate 0 Decision 1: validate_response_integrand_covariance for ALL 7 SHG terms
    # in BOTH chi^(2) and sigma^(2), for BOTH i-type (T-even) and c-type (T-odd)!
    tb_model = mm2_model.model
    shg_plan = WannierNLQG.MatrixElements.compile_matrix_plan(
        WannierNLQG.MatrixElements.MatrixElementRequest(
            WannierNLQG.MatrixElements.HAMILTONIAN_DERIVATIVES,
            WannierNLQG.MatrixElements.INTERNAL_CONNECTION,
            WannierNLQG.MatrixElements.INTERNAL_CONNECTION_DERIVATIVES,
            WannierNLQG.MatrixElements.HAMILTONIAN_SECOND_DERIVATIVES;
            spatial_dimension = 3,
        ),
    )
    ws = WannierNLQG.MatrixElements.MatrixElementWorkspace(tb_model, shg_plan)
    WannierNLQG.MatrixElements.prepare_real_space!(ws, tb_model)
    shg_freqs = [0.65, 1.35]
    shg_comps = WannierNLQG.Responses.SECOND_HARMONIC_COMPONENTS
    full_shg = WannierNLQG.Responses.response_component_tuples(:second_harmonic_generation, 3)
    full_shg_idx = Dict(c => i for (i, c) in enumerate(full_shg))
    shg_buf = zeros(ComplexF64, length(shg_freqs), length(shg_comps), 7, 4)
    k_cache = Dict{Int, Array{ComplexF64, 4}}()
    function eval_shg_point(idx, kpt)
        return get!(k_cache, idx) do
            data = WannierNLQG.MatrixElements.compute_kpoint!(ws, tb_model, collect(Float64, kpt))
            WannierNLQG.Responses.second_harmonic_response!(
                shg_buf,
                data,
                shg_freqs,
                shg_comps;
                fermi_energy = -0.25,
                temperature = 600.0,
                broadening = 0.08,
                low_frequency_broadening = 0.08,
                gaussian = false,
                intermediate_regularization = 0.02,
                eta_correction = false,
                degeneracy_threshold = 1e-4,
                split_time_reversal = true,
            )
            copy(shg_buf)
        end
    end
    for term in 1:7
        for (slot, part, label) in (
            (1, :real, "chi_i"),
            (2, :imaginary, "chi_c"),
            (3, :real, "sigma_i"),
            (4, :imaginary, "sigma_c"),
        )
            res = R.validate_response_integrand_covariance(
                (idx, kpt) -> begin
                    arr = eval_shg_point(idx, kpt)
                    mat = zeros(ComplexF64, 27, length(shg_freqs))
                    for (ci, (a, b, c)) in enumerate(shg_comps), f in eachindex(shg_freqs)
                        v = arr[f, ci, term, slot]
                        mat[full_shg_idx[(a, b, c)], f] = v
                        mat[full_shg_idx[(a, c, b)], f] = v
                    end
                    mat
                end,
                (3, 3, 3),
                mm2_rops;
                quantity = :second_harmonic_generation,
                spatial_dimension = 3,
                photon_energies = shg_freqs,
                component_part = part,
            )
            @test res["pass"]
            @test res["nonfinite_count"] == 0
        end
    end
    # Verify BOTH i-type and c-type SHG sums over the mesh are genuinely nonzero.
    total_chi_i = sum(abs, sum(v[:, :, :, 1] for v in values(k_cache)))
    total_chi_c = sum(abs, sum(v[:, :, :, 2] for v in values(k_cache)))
    total_sig_i = sum(abs, sum(v[:, :, :, 3] for v in values(k_cache)))
    total_sig_c = sum(abs, sum(v[:, :, :, 4] for v in values(k_cache)))
    @test total_chi_i > 1e-4 && total_chi_c > 1e-4
    @test total_sig_i > 1e-4 && total_sig_c > 1e-4
end

@testset "Phase 2 Commit 2.3: 10 expanded electronic responses full vs reduced + forbidden zeros" begin
    mm2_model, mm2_ops, _ = _build_mm2prime_test_model()
    pt_model, pt_ops, _ = _build_pt_afm_test_model()
    cs_model, cs_ops = _build_centrosym_nonmag_test_model()
    sym_root = mktempdir()
    mm2_art = write_native_response_symmetry(joinpath(sym_root, "mm2.json"), mm2_model, mm2_ops)
    pt_art = write_native_response_symmetry(joinpath(sym_root, "pt.json"), pt_model, pt_ops)
    cs_art = write_native_response_symmetry(joinpath(sym_root, "cs.json"), cs_model, cs_ops)

    function run_pair(model, art, sampling, tasks; backend = "direct")
        nkfft =
            backend == "mixed" ? (all(iseven, sampling.k_mesh) ? (2, 2, 2) : sampling.k_mesh) :
            nothing
        res_full = WannierNLQG.run(
            TaskConfig(
                model = model,
                sampling = sampling,
                tasks = tasks,
                execution = ExecutionOptions(
                    fourier_backend = backend,
                    NKFFT = nkfft,
                    response_symmetry_file = art,
                    response_symmetry_report_enabled = true,
                    response_symmetry_kmesh_mode = "full",
                ),
                output = OutputOptions(
                    output_root = mktempdir(),
                    progress_enabled = false,
                    response_output_digits = 16,
                ),
            ),
        )
        res_red = WannierNLQG.run(
            TaskConfig(
                model = model,
                sampling = sampling,
                tasks = tasks,
                execution = ExecutionOptions(
                    fourier_backend = backend,
                    NKFFT = nkfft,
                    response_symmetry_file = art,
                    response_symmetry_report_enabled = true,
                    response_symmetry_kmesh_mode = "reduced",
                ),
                output = OutputOptions(
                    output_root = mktempdir(),
                    progress_enabled = false,
                    response_output_digits = 16,
                ),
            ),
        )
        f_dats = sort(
            filter(
                p -> endswith(p, ".dat") && basename(p) != "thg_formulation_residual.dat",
                res_full.outputs,
            ),
        )
        r_dats = sort(
            filter(
                p -> endswith(p, ".dat") && basename(p) != "thg_formulation_residual.dat",
                res_red.outputs,
            ),
        )
        @test length(f_dats) == length(r_dats) > 0
        f_mats = [_read_dat_matrix(fa) for fa in f_dats]
        r_mats = [_read_dat_matrix(rb) for rb in r_dats]
        tensor_scale =
            maximum(m -> isempty(m) ? 0.0 : maximum(abs, @view m[:, 2:end]), f_mats; init = 0.0)
        eff_atol = max(1e-10, 1e-11 * tensor_scale)
        for (fa, rb, ma, mb) in zip(f_dats, r_dats, f_mats, r_mats)
            @test basename(fa) == basename(rb)
            @test size(ma) == size(mb)
            @test all(isfinite, mb)
            @test isapprox(ma, mb; atol = eff_atol, rtol = 1e-8)
        end
        return res_full, res_red, f_dats, r_dats
    end

    mesh4 = BZMesh(k_mesh = (4, 4, 4), spatial_dimension = 3)
    mesh3 = BZMesh(k_mesh = (3, 3, 3), spatial_dimension = 3)

    # 1. LinearOpticalResponse (Conventional & Projector, Direct & Mixed)
    for (meth, backend) in (("Conventional", "mixed"), ("Projector", "direct"))
        _, res_red, _, r_dats = run_pair(
            mm2_model,
            mm2_art,
            mesh4,
            [
                TaskSpec(
                    id = "lor_" * lowercase(meth),
                    quantity = "LOR",
                    method = meth,
                    physics = LinearOpticalResponseParameters(
                        photon_energies = [0.8, 1.5],
                        fermi_energy = -0.25,
                        temperature = 300.0,
                        relaxation = SeparateRelaxation(
                            gamma_intra_ev = 0.05,
                            gamma_inter_ev = 0.05,
                        ),
                    ),
                    observable = FullTensor(),
                ),
            ];
            backend,
        )
        @test _read_sym_summary(res_red).k_mesh.representative_count < 64
        # Check forbidden off-diagonal xy(2), yx(4), yz(6), zy(8) are exact 0.0 in total conductivity!
        tot_file = only(filter(p -> basename(p) == "linear_optical_response_total.dat", r_dats))
        mat = _read_dat_matrix(tot_file)
        for forb_c in (2, 4, 6, 8)
            @test all(==(0.0), mat[:, 2 * forb_c])
            @test all(==(0.0), mat[:, 2 * forb_c + 1])
        end
        @test maximum(abs, mat[:, 2]) > 1e-3
    end

    # 2. LinearTransport (Conventional Mixed + Projector Direct)
    for (meth, backend) in (("Conventional", "mixed"), ("Projector", "direct"))
        _, _, _, r_dats = run_pair(
            mm2_model,
            mm2_art,
            mesh4,
            [
                TaskSpec(
                    id = "lt_" * lowercase(meth),
                    quantity = "LT",
                    method = meth,
                    physics = LinearTransportParameters(
                        fermi_energies = [-0.25, 0.1],
                        temperature = 300.0,
                        relaxation = SeparateRelaxation(
                            gamma_intra_ev = 0.05,
                            gamma_inter_ev = 0.05,
                        ),
                    ),
                    observable = FullTensor(),
                ),
            ];
            backend,
        )
        tot_file = only(filter(p -> basename(p) == "linear_transport_total.dat", r_dats))
        mat = _read_dat_matrix(tot_file)
        for forb_c in (2, 4, 6, 8)
            @test all(==(0.0), mat[:, 2 * forb_c])
            @test all(==(0.0), mat[:, 2 * forb_c + 1])
        end
    end

    # 3. IntrinsicHall (Conventional Mixed + Projector Direct)
    for (meth, backend) in (("Conventional", "mixed"), ("Projector", "direct"))
        _, _, _, r_dats = run_pair(
            mm2_model,
            mm2_art,
            mesh4,
            [
                TaskSpec(
                    id = "ahc_" * lowercase(meth),
                    quantity = "Intrinsic_AHC",
                    method = meth,
                    physics = IntrinsicHallParameters(
                        fermi_energies = [-0.25, 0.1],
                        temperature = 0.0,
                    ),
                    observable = FullTensor(),
                ),
            ];
            backend,
        )
        mat = _read_dat_matrix(only(r_dats))
        # Only xz(3) and zx(7) allowed; xx(1), xy(2), yx(4), yy(5), yz(6), zy(8), zz(9) exact 0.0!
        for forb_c in (1, 2, 4, 5, 6, 8, 9)
            @test all(==(0.0), mat[:, 2 * forb_c])
            @test all(==(0.0), mat[:, 2 * forb_c + 1])
        end
        @test maximum(abs, mat[:, 2 * 3]) > 1e-6
    end

    # 4. OrbitalMagnetization (Conventional & Projector)
    for meth in ("Conventional", "Projector")
        _, _, _, r_dats = run_pair(
            mm2_model,
            mm2_art,
            mesh4,
            [
                TaskSpec(
                    id = "om_" * lowercase(meth),
                    quantity = "OM",
                    method = meth,
                    physics = OrbitalMagnetizationParameters(
                        fermi_energies = [-0.25, 0.1],
                        temperature = 300.0,
                        input_semantics = :defined_finite_model,
                    ),
                    numerics = Numerics(denominator_regularization = 0.01),
                    observable = FullTensor(),
                ),
            ];
            backend = "direct",
        )
        for dat in r_dats
            mat = _read_dat_matrix(dat)
            # Only My (cols 4,5) allowed; Mx (cols 2,3) and Mz (cols 6,7) exact 0.0!
            @test all(==(0.0), mat[:, 2:3])
            @test all(==(0.0), mat[:, 6:7])
        end
    end

    # 5. SecondHarmonicGeneration (Direct & Mixed, T=600K all 7 terms, both chi and sigma)
    for backend in ("direct", "mixed")
        _, res_red, _, r_dats = run_pair(
            mm2_model,
            mm2_art,
            mesh4,
            [
                TaskSpec(
                    id = "shg_" * backend,
                    quantity = "SHG",
                    method = "Conventional",
                    physics = SHGParameters(
                        photon_energies = [0.7, 1.3],
                        fermi_energy = -0.25,
                        temperature = 600.0,
                        response = :both,
                        output = :both,
                    ),
                    numerics = Numerics(
                        broadening = 0.08,
                        low_frequency_broadening = 0.08,
                        intermediate_regularization = 0.02,
                    ),
                    observable = FullTensor(),
                ),
            ];
            backend,
        )
        @test _read_sym_summary(res_red).k_mesh.representative_count < 64
        # Every odd-y component must be exact 0.0 across all 7 terms & total in BOTH chi and sigma!
        for dat in r_dats
            bn = basename(dat)
            label = split(splitext(bn)[1], "_")[end]
            mat = _read_dat_matrix(dat)
            if isodd(count(==('y'), label))
                @test all(==(0.0), mat[:, 2:end])
            end
        end
        # Both c-type (xxx) and i-type (zzz) are nonzero!
        chi_xxx = _read_dat_matrix(only(filter(p -> basename(p) == "shg_chi_xxx.dat", r_dats)))
        chi_zzz = _read_dat_matrix(only(filter(p -> basename(p) == "shg_chi_zzz.dat", r_dats)))
        @test maximum(abs, chi_xxx[:, 2:3]) > 1e-6
        @test maximum(abs, chi_zzz[:, 2:3]) > 1e-6
    end

    # 6. ThirdHarmonicGeneration (unitary subgroup H = {E, m_y}, Direct & Mixed)
    for backend in ("direct", "mixed")
        _, res_red, _, r_dats = run_pair(
            mm2_model,
            mm2_art,
            mesh3,
            [
                TaskSpec(
                    id = "thg_" * backend,
                    quantity = "THG",
                    method = "Conventional",
                    physics = THGParameters(
                        photon_energies = [0.45],
                        fermi_energy = -0.25,
                        temperature = 300.0,
                        formulation = :both,
                        response = :both,
                        output = :total,
                    ),
                    numerics = Numerics(broadening = 0.1),
                    observable = FullTensor(),
                ),
            ];
            backend,
        )
        # Under H = {E, m_y}, (3,3,3) mesh reduces 27 -> 18 representatives.
        @test _read_sym_summary(res_red).k_mesh.representative_count == 18
        for dat in r_dats
            bn = basename(dat)
            occursin("residual", bn) && continue
            label = split(splitext(bn)[1], "_")[end]
            if isodd(count(==('y'), label))
                mat = _read_dat_matrix(dat)
                @test all(==(0.0), mat[:, 2:end])
            end
        end
    end

    # 7. JerkCurrent (:ordered, :symmetric, :antisymmetric)
    for proj in (:ordered, :symmetric, :antisymmetric)
        _, _, _, r_dats = run_pair(
            mm2_model,
            mm2_art,
            mesh3,
            [
                TaskSpec(
                    id = "jc_" * string(proj),
                    quantity = "JC",
                    method = "Conventional",
                    physics = JerkParameters(
                        photon_energies = [1.55],
                        fermi_energy = -0.25,
                        temperature = 300.0,
                        projection = proj,
                    ),
                    numerics = Numerics(broadening = 0.12, denominator_regularization = 0.02),
                    observable = FullTensor(),
                ),
            ];
            backend = "direct",
        )
        for dat in r_dats
            label = split(splitext(basename(dat))[1], "_")[end]
            mat = _read_dat_matrix(dat)
            if isodd(count(==('y'), label))
                @test all(==(0.0), mat[:, 2:end])
            end
            if proj == :symmetric
                @test all(==(0.0), mat[:, 3])
            elseif proj == :antisymmetric
                @test all(==(0.0), mat[:, 2])
            end
        end
    end

    # 8A. QuantumGeometry BZ-integrated BCDC & BCQC (fermi_surface & fermi_sea)
    for (qty, form) in (
        ("BCDC", :fermi_surface),
        ("BCDC", :fermi_sea),
        ("BCQC", :fermi_surface),
        ("BCQC", :fermi_sea),
    )
        _, res_red, _, _ = run_pair(
            mm2_model,
            mm2_art,
            mesh3,
            [
                TaskSpec(
                    id = lowercase(qty) * "_" * string(form),
                    quantity = qty,
                    method = "Conventional",
                    physics = BerryMultipoleParameters(
                        fermi_energies = [-0.25],
                        temperature = 300.0,
                        relaxation_time_fs = 10.0,
                        integral_form = form,
                    ),
                    observable = FullTensor(),
                ),
            ];
            backend = "direct",
        )
        @test _read_sym_summary(res_red).k_mesh.representative_count < 27
    end

    # 8B. QuantumGeometry KSlice explanation_only reporting
    for (qty, meth, tidx, bsel) in (
        ("BCK", "Conventional", (1, 2), BandSelection(groups = [[1]])),
        ("QMK", "Conventional", (1, 1), BandSelection(groups = [[1]])),
        ("IBCK", "Conventional", (1, 2), BandSelection(groups = [[1], [3]])),
        ("IQMK", "Conventional", (1, 1), BandSelection(groups = [[1], [3]])),
        ("BCDK", "Conventional", (1, 2, 3), BandSelection(groups = [[1]])),
        ("BCQK", "Conventional", (1, 2, 1, 3), BandSelection(groups = [[1]])),
        ("QMDK", "Conventional", (1, 1, 3), BandSelection(groups = [[1]])),
        ("QMQK", "Conventional", (1, 1, 1, 3), BandSelection(groups = [[1]])),
        ("QCSK", "Conventional", (1, 1, 3), BandSelection(groups = [[1]])),
        ("QHCK", "Conventional", (1, 1, 3), BandSelection(groups = [[1], [3]])),
        ("HCTK", "Conventional", (1, 2, 1, 2), BandSelection(groups = [[1], [3]])),
        ("TPPK", "Conventional", (1, 2, 3), BandSelection(groups = [[1], [2], [3]])),
        ("SVK", "Geometric_Loop", (1, 2, 3), BandSelection(groups = [[1], [3]])),
    )
        res_ks = WannierNLQG.run(
            TaskConfig(
                model = mm2_model,
                sampling = KSlice(
                    k_mesh = (2, 2),
                    spatial_dimension = 3,
                    origin = (0.0, 0.0, 0.0),
                    vector_1 = (1.0, 0.0, 0.0),
                    vector_2 = (0.0, 1.0, 0.0),
                ),
                tasks = [
                    TaskSpec(
                        id = "ks_" * lowercase(qty),
                        quantity = qty,
                        method = meth,
                        physics = GeometryParameters(),
                        numerics = Numerics(denominator_regularization = 0.02),
                        observable = KSliceSelection(
                            component = TensorComponent(tidx...),
                            bands = bsel,
                        ),
                    ),
                ],
                execution = ExecutionOptions(
                    fourier_backend = "direct",
                    response_symmetry_file = mm2_art,
                    response_symmetry_report_enabled = true,
                    response_symmetry_kmesh_mode = "reduced",
                ),
                output = OutputOptions(output_root = mktempdir(), progress_enabled = false),
            ),
        )
        @test _read_sym_summary(res_ks).explanation_only
    end

    # 9 & 10. PhotonDragShiftCurrent (PDSC) & PhotonDragInjectionCurrent (PDIC)
    # 9a/10a: single q along x -> full m'm2' cogroup (order 4)
    for (qty, meth) in (("PDSC", "Geometric_Loop"), ("PDIC", "Conventional"))
        _, res_red, _, _ = run_pair(
            mm2_model,
            mm2_art,
            mesh3,
            [
                TaskSpec(
                    id = lowercase(qty) * "_q",
                    quantity = qty,
                    method = meth,
                    physics = FiniteQOpticalParameters(
                        photon_energies = [1.55],
                        photon_momentum = (0.08, 0.0, 0.0),
                        fermi_energy = -0.25,
                        temperature = 300.0,
                    ),
                    numerics = Numerics(broadening = 0.12, denominator_regularization = 0.02),
                    observable = FullTensor(),
                ),
            ];
            backend = "direct",
        )
        @test _read_sym_summary(res_red).k_mesh.representative_count < 27
    end
    # 9b/10b: paired multi-q path -> intersection cogroup {E, m_y} (order 2)
    _, res_pair_red, _, _ = run_pair(
        mm2_model,
        mm2_art,
        mesh3,
        [
            TaskSpec(
                id = "pdic_paired",
                quantity = "PDIC",
                method = "Conventional",
                physics = FiniteQOpticalParameters(
                    photon_energies = [1.55, 1.65],
                    photon_momenta = [(0.08, 0.0, 0.0), (0.0, 0.0, 0.08)],
                    fermi_energy = -0.25,
                    temperature = 300.0,
                ),
                numerics = Numerics(broadening = 0.12, denominator_regularization = 0.02),
                observable = FullTensor(),
            ),
        ];
        backend = "direct",
    )
    @test _read_sym_summary(res_pair_red).k_mesh.representative_count == 18

    # PT-symmetric antiferromagnet: P*T in M(q) for arbitrary q!
    # PDSC: Re exact 0.0 (PT-forbidden), Im nonzero (PT-allowed)
    # PDIC: Re nonzero (PT-allowed), Im exact 0.0 (PT-forbidden)
    _, _, _, pdsc_pt_dats = run_pair(
        pt_model,
        pt_art,
        mesh3,
        [
            TaskSpec(
                id = "pdsc_pt",
                quantity = "PDSC",
                method = "Geometric_Loop",
                physics = FiniteQOpticalParameters(
                    photon_energies = [2.4],
                    photon_momentum = (0.08, 0.05, 0.03),
                    fermi_energy = 0.0,
                    temperature = 300.0,
                ),
                numerics = Numerics(broadening = 0.2, denominator_regularization = 0.02),
                observable = FullTensor(),
            ),
        ];
        backend = "direct",
    )
    pdsc_pt_mat = _read_dat_matrix(only(pdsc_pt_dats))
    for c in 1:27
        @test all(==(0.0), pdsc_pt_mat[:, 2 * c + 1])
    end
    @test maximum(abs, pdsc_pt_mat[:, 4:2:end]) > 1e-8

    _, _, _, pdic_pt_dats = run_pair(
        pt_model,
        pt_art,
        mesh3,
        [
            TaskSpec(
                id = "pdic_pt",
                quantity = "PDIC",
                method = "Conventional",
                physics = FiniteQOpticalParameters(
                    photon_energies = [2.4],
                    photon_momentum = (0.08, 0.05, 0.03),
                    fermi_energy = 0.0,
                    temperature = 300.0,
                ),
                numerics = Numerics(broadening = 0.2, denominator_regularization = 0.02),
                observable = FullTensor(),
            ),
        ];
        backend = "direct",
    )
    pdic_pt_mat = _read_dat_matrix(only(pdic_pt_dats))
    for c in 1:27
        @test all(==(0.0), pdic_pt_mat[:, 2 * c + 2])
    end
    @test maximum(abs, pdic_pt_mat[:, 3:2:end]) > 1e-8

    # Centrosymmetric nonmagnetic model: sym_all_forbidden short-circuit exact 0.0!
    for (qty, phys) in (
        ("Intrinsic_AHC", IntrinsicHallParameters(fermi_energies = [0.0], temperature = 0.0)),
        (
            "OM",
            OrbitalMagnetizationParameters(
                fermi_energies = [0.0],
                temperature = 300.0,
                input_semantics = :defined_finite_model,
            ),
        ),
        ("SHG", SHGParameters(photon_energies = [1.0], fermi_energy = 0.0, temperature = 300.0)),
        (
            "BCDC",
            BerryMultipoleParameters(
                fermi_energies = [0.0],
                temperature = 300.0,
                relaxation_time_fs = 10.0,
                integral_form = :fermi_sea,
            ),
        ),
        (
            "BCQC",
            BerryMultipoleParameters(
                fermi_energies = [0.0],
                temperature = 300.0,
                relaxation_time_fs = 10.0,
                integral_form = :fermi_sea,
            ),
        ),
    )
        _, _, _, cs_dats = run_pair(
            cs_model,
            cs_art,
            mesh3,
            [
                TaskSpec(
                    id = "cs_" * lowercase(qty),
                    quantity = qty,
                    method = "Conventional",
                    physics = phys,
                    observable = FullTensor(),
                ),
            ];
            backend = "direct",
        )
        for dat in cs_dats
            mat = _read_dat_matrix(dat)
            if qty in ("BCDC", "BCQC")
                @test all(==(0.0), mat[:, end])
            else
                @test all(==(0.0), mat[:, 2:end])
            end
        end
    end

    # HAdaptiveCubature tensor-only symmetry reduction (LOR, OM, SHG, BCDC)
    adaptive_alg = HAdaptiveCubature(rtol = 1e-2, atol = 1e-4, max_evaluations = 120)
    adaptive_mesh = BZMesh(k_mesh = (2, 2, 2), spatial_dimension = 3)
    for (qty, phys) in (
        (
            "LOR",
            LinearOpticalResponseParameters(
                photon_energies = [1.0],
                fermi_energy = -0.25,
                temperature = 300.0,
                relaxation = SeparateRelaxation(gamma_intra_ev = 0.08, gamma_inter_ev = 0.08),
            ),
        ),
        (
            "OM",
            OrbitalMagnetizationParameters(
                fermi_energies = [-0.25],
                temperature = 300.0,
                input_semantics = :defined_finite_model,
            ),
        ),
        ("SHG", SHGParameters(photon_energies = [1.0], fermi_energy = -0.25, temperature = 300.0)),
        (
            "BCDC",
            BerryMultipoleParameters(
                fermi_energies = [-0.25],
                temperature = 300.0,
                relaxation_time_fs = 10.0,
                integral_form = :fermi_sea,
            ),
        ),
    )
        res_ad = WannierNLQG.run(
            TaskConfig(
                model = mm2_model,
                sampling = adaptive_mesh,
                tasks = [
                    TaskSpec(
                        id = "ad_" * lowercase(qty),
                        quantity = qty,
                        method = "Conventional",
                        physics = phys,
                        observable = FullTensor(),
                    ),
                ],
                execution = ExecutionOptions(
                    fourier_backend = "direct",
                    integration_algorithm = adaptive_alg,
                    response_symmetry_file = mm2_art,
                    response_symmetry_report_enabled = true,
                    response_symmetry_kmesh_mode = "reduced",
                ),
                output = OutputOptions(output_root = mktempdir(), progress_enabled = false),
            ),
        )
        ad_sum = _read_sym_summary(res_ad)
        @test !ad_sum.explanation_only
        @test ad_sum.numerical_tensor_projection_applied
        if qty == "OM"
            for dat in filter(p -> endswith(p, ".dat"), res_ad.outputs)
                mat = _read_dat_matrix(dat)
                @test all(==(0.0), mat[:, 2:3])
                @test all(==(0.0), mat[:, 6:7])
            end
        end
    end

    # Negative boundary 1: Finite KRegion MUST force explanation_only=true (no IBZ/projection)
    kreg = KRegion(lower = (0.0, 0.0, 0.0), upper = (0.4, 0.3, 0.5), k_mesh = (2, 2, 2))
    res_reg = WannierNLQG.run(
        TaskConfig(
            model = mm2_model,
            sampling = kreg,
            tasks = [
                TaskSpec(
                    id = "kreg_bcdc",
                    quantity = "BCDC",
                    method = "Conventional",
                    physics = BerryMultipoleParameters(
                        fermi_energies = [-0.25],
                        temperature = 300.0,
                        relaxation_time_fs = 10.0,
                        integral_form = :fermi_sea,
                    ),
                    observable = FullTensor(),
                ),
            ],
            execution = ExecutionOptions(
                fourier_backend = "direct",
                response_symmetry_file = mm2_art,
                response_symmetry_report_enabled = true,
                response_symmetry_kmesh_mode = "reduced",
            ),
            output = OutputOptions(output_root = mktempdir(), progress_enabled = false),
        ),
    )
    reg_sum = _read_sym_summary(res_reg)
    @test reg_sum.explanation_only
    @test !reg_sum.numerical_tensor_projection_applied

    # Negative boundary 2: band_selection != -1 rejected in reduced mode for AHC/OM, allowed in full
    for (qty, phys) in (
        ("Intrinsic_AHC", IntrinsicHallParameters(fermi_energies = [-0.25], temperature = 0.0)),
        (
            "OM",
            OrbitalMagnetizationParameters(
                fermi_energies = [-0.25],
                temperature = 300.0,
                input_semantics = :defined_finite_model,
            ),
        ),
    )
        @test_throws ArgumentError WannierNLQG.run(
            TaskConfig(
                model = mm2_model,
                sampling = mesh3,
                tasks = [
                    TaskSpec(
                        id = "bs_red_" * lowercase(qty),
                        quantity = qty,
                        method = "Conventional",
                        physics = phys,
                        observable = FullTensor(bands = BandSelection(groups = [[1]])),
                    ),
                ],
                execution = ExecutionOptions(
                    fourier_backend = "direct",
                    response_symmetry_file = mm2_art,
                    response_symmetry_report_enabled = true,
                    response_symmetry_kmesh_mode = "reduced",
                ),
                output = OutputOptions(output_root = mktempdir(), progress_enabled = false),
            ),
        )
        res_full_bs = WannierNLQG.run(
            TaskConfig(
                model = mm2_model,
                sampling = mesh3,
                tasks = [
                    TaskSpec(
                        id = "bs_full_" * lowercase(qty),
                        quantity = qty,
                        method = "Conventional",
                        physics = phys,
                        observable = FullTensor(bands = BandSelection(groups = [[1]])),
                    ),
                ],
                execution = ExecutionOptions(
                    fourier_backend = "direct",
                    response_symmetry_file = mm2_art,
                    response_symmetry_report_enabled = true,
                    response_symmetry_kmesh_mode = "full",
                ),
                output = OutputOptions(output_root = mktempdir(), progress_enabled = false),
            ),
        )
        @test _read_sym_summary(res_full_bs).explanation_only
    end

    # Negative boundary 3: NonorthogonalLocalizedInput rejected with response_symmetry_file
    nonorth = WannierNLQG.Core.NonorthogonalLocalizedInput(
        WannierNLQG.Core.NonorthogonalLocalizedModel(
            lattice = Matrix{Float64}(I, 3, 3) * 3.0,
            r_vectors = zeros(Int, 3, 1),
            hamiltonian_r = reshape(ComplexF64[-1.0 0.1; 0.1 1.0], 2, 2, 1),
            overlap_r = reshape(Matrix{ComplexF64}(I, 2, 2), 2, 2, 1),
            position_r = zeros(ComplexF64, 2, 2, 3, 1),
            spin_representation = :spinless,
        ),
    )
    nonorth_err = try
        WannierNLQG.run(
            TaskConfig(
                model = nonorth,
                sampling = mesh3,
                tasks = [
                    TaskSpec(
                        id = "nonorth_lor",
                        quantity = "LOR",
                        method = "Conventional",
                        physics = LinearOpticalResponseParameters(
                            photon_energies = [1.0],
                            fermi_energy = 0.0,
                            temperature = 300.0,
                            relaxation = SeparateRelaxation(
                                gamma_intra_ev = 0.05,
                                gamma_inter_ev = 0.05,
                            ),
                        ),
                        observable = FullTensor(),
                    ),
                ],
                execution = ExecutionOptions(
                    fourier_backend = "direct",
                    response_symmetry_file = mm2_art,
                    response_symmetry_report_enabled = true,
                    response_symmetry_kmesh_mode = "reduced",
                ),
                output = OutputOptions(output_root = mktempdir(), progress_enabled = false),
            ),
        )
        nothing
    catch e
        e
    end
    @test nonorth_err isa ErrorException
    @test occursin("nonorthogonal", lowercase(sprint(showerror, nonorth_err)))

    # Negative boundary 4: strict rejects FAIL covariance on expanded responses; diagnostic warns & falls back to full mesh
    tb_file = joinpath(ROOT, "examples", "fixtures", "synthetic_runtime", "synthetic_tb.dat")
    tb_sha = open(tb_file, "r") do io
        bytes2hex(SHA.sha256(io))
    end
    fail_art = joinpath(sym_root, "fail_cov.json")
    write(
        fail_art,
        """
        {
          "schema": "wanniernlqg.response-symmetry/1.0",
          "provenance": {
            "model": {"sha256": "$(tb_sha)"},
            "structure": {"sha256": "$(repeat("0", 64))"}
          },
          "symmetry": {
            "point_group_operations": [{
              "rotation_fractional": [[1,0,0],[0,1,0],[0,0,1]],
              "translation_fractional": [0,0,0],
              "rotation_cartesian": [[1,0,0],[0,1,0],[0,0,1]],
              "antiunitary": false
            }],
            "checks": {
              "identity": true,
              "inverse": true,
              "closure": true,
              "atom_mapping": {"pass": true}
            }
          },
          "qualification": {
            "integrand_covariance": {
              "status": "FAIL",
              "maximum_relative_residual": 0.05,
              "tolerance": 1.0e-8
            }
          }
        }
        """,
    )
    strict_err = try
        WannierNLQG.run(
            TaskConfig(
                model = ModelInput(model_file = tb_file),
                sampling = BZMesh(k_mesh = (2, 2, 2), spatial_dimension = 3),
                tasks = [
                    TaskSpec(
                        id = "strict_fail_lor",
                        quantity = "LOR",
                        method = "Conventional",
                        physics = LinearOpticalResponseParameters(
                            photon_energies = [1.0],
                            fermi_energy = 0.0,
                            temperature = 300.0,
                            relaxation = SeparateRelaxation(
                                gamma_intra_ev = 0.05,
                                gamma_inter_ev = 0.05,
                            ),
                        ),
                        observable = FullTensor(),
                    ),
                ],
                execution = ExecutionOptions(
                    fourier_backend = "direct",
                    response_symmetry_file = fail_art,
                    response_symmetry_policy = "strict",
                    response_symmetry_kmesh_mode = "reduced",
                ),
                output = OutputOptions(output_root = mktempdir(), progress_enabled = false),
            ),
        )
        nothing
    catch e
        e
    end
    @test strict_err isa ErrorException
    @test occursin("RESPONSE_SYMMETRY_COVARIANCE_REJECTED", sprint(showerror, strict_err))
    res_diag_fb = WannierNLQG.run(
        TaskConfig(
            model = ModelInput(model_file = tb_file),
            sampling = BZMesh(k_mesh = (2, 2, 2), spatial_dimension = 3),
            tasks = [
                TaskSpec(
                    id = "diag_fail_lor",
                    quantity = "LOR",
                    method = "Conventional",
                    physics = LinearOpticalResponseParameters(
                        photon_energies = [1.0],
                        fermi_energy = 0.0,
                        temperature = 300.0,
                        relaxation = SeparateRelaxation(
                            gamma_intra_ev = 0.05,
                            gamma_inter_ev = 0.05,
                        ),
                    ),
                    observable = FullTensor(),
                ),
            ],
            execution = ExecutionOptions(
                fourier_backend = "direct",
                response_symmetry_file = fail_art,
                response_symmetry_policy = "diagnostic",
                response_symmetry_kmesh_mode = "reduced",
            ),
            output = OutputOptions(output_root = mktempdir(), progress_enabled = false),
        ),
    )
    diag_sum = _read_sym_summary(res_diag_fb)
    @test diag_sum.explanation_only
    @test !diag_sum.numerical_tensor_projection_applied
end

end
