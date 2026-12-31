isdefined(@__MODULE__, :InternalSolverFixture) ||
    include(joinpath(@__DIR__, "support", "InternalSolverFixture.jl"))
using HDF5
using EzXML
using LinearAlgebra
using Test

const MAGNETIC_FOUNDATION = WannierNLQG.SymmetryFoundation
const MAGNETIC_WANNIERIZATION_API = WannierNLQG.Wannierization
const MAGNETIC_EXTENSION = first(WannierNLQG.Wannierization._load_wannierization_extension!())
const MAGNETIC_REPRESENTATION = MAGNETIC_EXTENSION.RepresentationPreparation

# Construct a Gamma-only exact (co)representation from the shared spin actions.
function magnetic_gamma_fixture(inventory; corrupt_operation::Union{Nothing, Int} = nothing)
    operations = inventory.operations
    num_operations = length(operations)
    sewing = zeros(ComplexF64, 2, 2, num_operations, 1)
    target_matrices = zeros(ComplexF64, 2, 2, num_operations)
    for operation_index in eachindex(operations)
        action = MAGNETIC_FOUNDATION.spin_action_matrix(operations[operation_index], true)
        sewing[:, :, operation_index, 1] .= action
        target_matrices[:, :, operation_index] .= action
    end
    corrupt_operation === nothing || (sewing[1, 1, something(corrupt_operation), 1] += 0.25)
    representation = WannierNLQG.SymmetryFoundation.BandRepresentation(
        "1.2",
        :synthetic,
        true,
        Matrix{Float64}(I, 3, 3),
        2.0pi .* Matrix{Float64}(I, 3, 3),
        (1, 1, 1),
        zeros(1, 3),
        zeros(2, 1),
        operations,
        ones(Int, num_operations, 1),
        zeros(Int, 3, num_operations, 1),
        sewing,
        ones(Int, 2, 1),
        [1],
        [1],
        [1];
        conventions = Dict("msg_type" => string(inventory.msg_type)),
        input_sha256 = Dict("fixture" => repeat("a", 64)),
    )
    plan = WannierNLQG.SymmetryFoundation.WannierSymmetryPlan(
        operations,
        target_matrices,
        zeros(Int, 3, 2, num_operations),
    )
    return (; representation, plan)
end

# Construct the minimal Type-IV half-translation algebra on k=(1/4,3/4).
function type4_half_translation_fixture(; omit_half_translation_phase::Bool = false)
    identity_operation = WannierNLQG.SymmetryFoundation.SymmetryOperation(
        Matrix{Int}(I, 3, 3),
        zeros(3),
        Matrix{Float64}(I, 3, 3),
    )
    antiunitary_half_translation = WannierNLQG.SymmetryFoundation.SymmetryOperation(
        Matrix{Int}(I, 3, 3),
        [0.5, 0.0, 0.0],
        Matrix{Float64}(I, 3, 3),
        true,
    )
    sewing = ones(ComplexF64, 1, 1, 2, 2)
    if !omit_half_translation_phase
        sewing[1, 1, 2, 1] = 1.0
        sewing[1, 1, 2, 2] = -im
    end
    reciprocal_shifts = zeros(Int, 3, 2, 2)
    reciprocal_shifts[1, 2, :] .= -1
    return WannierNLQG.SymmetryFoundation.BandRepresentation(
        "1.2",
        :synthetic,
        false,
        Matrix{Float64}(I, 3, 3),
        2.0pi .* Matrix{Float64}(I, 3, 3),
        (2, 1, 1),
        [0.25 0.0 0.0; 0.75 0.0 0.0],
        zeros(1, 2),
        [identity_operation, antiunitary_half_translation],
        [1 2; 2 1],
        reciprocal_shifts,
        sewing,
        ones(Int, 1, 2),
        [1],
        [1, 1],
        [1, 2];
        input_sha256 = Dict("fixture" => repeat("b", 64)),
    )
end

@testset "Type-I--IV magnetic symmetry classification" begin
    triclinic = WannierNLQG.SymmetryFoundation.CrystalStructure(
        [1.0 0.0 0.0; 0.2 1.3 0.0; 0.1 0.3 1.7],
        ["X"],
        zeros(3, 1);
        magnetic_moments_cartesian = reshape([0.31, 0.47, 0.83], 3, 1),
    )
    type1 = WannierNLQG.SymmetryFoundation.detect_magnetic_symmetry_inventory(triclinic)
    @test type1.msg_type == 1
    @test type1.antiunitary_operation_count == 0

    gaas = WannierNLQG.SymmetryFoundation.CrystalStructure(
        5.65 / 2 .* [0.0 1 1; 1 0 1; 1 1 0],
        ["Ga", "As"],
        [0.0 0.25; 0.0 0.25; 0.0 0.25],
    )
    type2 = WannierNLQG.SymmetryFoundation.detect_magnetic_symmetry_inventory(gaas)
    @test type2.msg_type == 2
    @test type2.unitary_operation_count == type2.antiunitary_operation_count

    fe = WannierNLQG.SymmetryFoundation.CrystalStructure(
        2.87 / 2 .* [-1.0 1 1; 1 -1 1; 1 1 -1],
        ["Fe"],
        zeros(3, 1);
        magnetic_moments_cartesian = reshape([0.0, 0.0, 1.0], 3, 1),
    )
    type3 = WannierNLQG.SymmetryFoundation.detect_magnetic_symmetry_inventory(fe)
    @test type3.msg_type == 3
    @test type3.uni_number == 1197
    @test length(type3.operations) == 16
    @test type3.antiunitary_operation_count == 8

    nio = WannierNLQG.SymmetryFoundation.CrystalStructure(
        4.2 .* [1.0 0.5 0.5; 0.5 1 0.5; 0.5 0.5 1],
        ["Ni", "Ni", "O", "O"],
        [0.0 0.5 0.25 0.75; 0.0 0.5 0.25 0.75; 0.0 0.5 0.25 0.75];
        magnetic_moments_cartesian = [0.0 0 0 0; 0 0 0 0; 1 -1 0 0],
    )
    type4 = WannierNLQG.SymmetryFoundation.detect_magnetic_symmetry_inventory(nio)
    @test type4.msg_type == 4
    @test type4.uni_number == 97
    @test length(type4.operations) == 8
    @test type4.antiunitary_operation_count == 4
end

@testset "Fe magnetic projection contract preserves individual d orbitals" begin
    structure = WannierNLQG.SymmetryFoundation.CrystalStructure(
        2.87 / 2 .* [-1.0 1 1; 1 -1 1; 1 1 -1],
        ["Fe"],
        zeros(3, 1),
    )
    parsed = WannierNLQG.WannierProjection.parse_projection_line("Fe: sp3d2;dxy;dxz;dyz")
    @test parsed[2] == ["sp3d2", "t2g_dxy_first"]
    basis = WannierNLQG.WannierProjection.WannierProjectionBasis(
        [WannierNLQG.WannierProjection.ProjectionSpec(selector = "Fe", orbital_sets = parsed[2])];
        structure,
        spinor = true,
        num_wannier = 18,
    )
    @test basis.num_wannier == 18
    @test [block.orbital_set for block in basis.blocks] == ["sp3d2", "t2g_dxy_first"]
end

@testset "General magnetic corepresentation and negative controls" begin
    fe = WannierNLQG.SymmetryFoundation.CrystalStructure(
        2.87 / 2 .* [-1.0 1 1; 1 -1 1; 1 1 -1],
        ["Fe"],
        zeros(3, 1);
        magnetic_moments_cartesian = reshape([0.0, 0.0, 1.0], 3, 1),
    )
    inventory = WannierNLQG.SymmetryFoundation.detect_magnetic_symmetry_inventory(fe)
    fixture = magnetic_gamma_fixture(inventory)
    report = MAGNETIC_REPRESENTATION.validate_band_representation_compatibility(
        fixture.representation,
        fixture.plan;
        outer_mask = [trues(2)],
        frozen_mask = [trues(2)],
        tolerance = 1.0e-10,
    )
    @test report.supported_contract
    @test report.passed
    @test maximum(report.maximum_group_law_residuals) <= 1.0e-10

    antiunitary_index = findfirst(operation -> operation.antiunitary, inventory.operations)
    missing_antiunitary = deleteat!(copy(inventory.operations), antiunitary_index)
    missing_error = try
        MAGNETIC_REPRESENTATION._build_representation_product_table(
            missing_antiunitary,
            true;
            tolerance = 1.0e-10,
        )
        nothing
    catch exception
        exception
    end
    @test missing_error isa ArgumentError
    @test occursin("operation product", sprint(showerror, missing_error))

    corrupted = magnetic_gamma_fixture(inventory; corrupt_operation = antiunitary_index)
    corrupted_report = MAGNETIC_REPRESENTATION.validate_band_representation_compatibility(
        corrupted.representation,
        corrupted.plan;
        outer_mask = [trues(2)],
        tolerance = 1.0e-10,
    )
    @test !corrupted_report.passed
    @test any(
        diagnostic ->
            diagnostic.code in (:ANTIUNITARY_GROUP_LAW_FAILED, :REQUIRED_BLOCK_UNITARITY_FAILED),
        corrupted_report.diagnostics,
    )

    complex_antiunitary_index = argmax([
        operation.antiunitary ?
        maximum(
            abs,
            MAGNETIC_FOUNDATION.spin_action_matrix(operation, true) .-
            conj(MAGNETIC_FOUNDATION.spin_action_matrix(operation, true)),
        ) : -1.0 for operation in inventory.operations
    ])
    wrong_conjugation = magnetic_gamma_fixture(inventory)
    wrong_conjugation.representation.sewing_matrices[:, :, complex_antiunitary_index, 1] .=
        conj.(wrong_conjugation.representation.sewing_matrices[:, :, complex_antiunitary_index, 1])
    wrong_conjugation_report = MAGNETIC_REPRESENTATION.validate_band_representation_compatibility(
        wrong_conjugation.representation,
        wrong_conjugation.plan;
        outer_mask = [trues(2)],
        tolerance = 1.0e-10,
    )
    @test !wrong_conjugation_report.passed
    @test any(
        diagnostic -> diagnostic.code == :ANTIUNITARY_GROUP_LAW_FAILED,
        wrong_conjugation_report.diagnostics,
    )

    wrong_double_group_sign = magnetic_gamma_fixture(inventory)
    wrong_double_group_sign.representation.sewing_matrices[:, :, antiunitary_index, 1] .*= -1
    wrong_double_group_sign_report =
        MAGNETIC_REPRESENTATION.validate_band_representation_compatibility(
            wrong_double_group_sign.representation,
            wrong_double_group_sign.plan;
            outer_mask = [trues(2)],
            tolerance = 1.0e-10,
        )
    @test !wrong_double_group_sign_report.passed
    @test any(
        diagnostic -> diagnostic.code == :ANTIUNITARY_GROUP_LAW_FAILED,
        wrong_double_group_sign_report.diagnostics,
    )

    type4 = type4_half_translation_fixture()
    type4_report = MAGNETIC_REPRESENTATION.validate_band_representation_compatibility(
        type4;
        outer_mask = [trues(1), trues(1)],
        tolerance = 1.0e-10,
    )
    @test type4_report.passed
    truncated = MAGNETIC_REPRESENTATION.validate_band_representation_compatibility(
        type4;
        outer_mask = [trues(1), trues(1)],
        frozen_mask = [trues(1), falses(1)],
        tolerance = 1.0e-10,
    )
    @test !truncated.passed
    @test any(
        diagnostic -> diagnostic.code == :COREPRESENTATION_BLOCK_NOT_CLOSED,
        truncated.diagnostics,
    )
    missing_phase = type4_half_translation_fixture(; omit_half_translation_phase = true)
    missing_phase_report = MAGNETIC_REPRESENTATION.validate_band_representation_compatibility(
        missing_phase;
        outer_mask = [trues(1), trues(1)],
        tolerance = 1.0e-10,
    )
    @test !missing_phase_report.passed
    @test any(
        diagnostic -> diagnostic.code == :ANTIUNITARY_GROUP_LAW_FAILED,
        missing_phase_report.diagnostics,
    )

    identity_operation = WannierNLQG.SymmetryFoundation.SymmetryOperation(
        Matrix{Int}(I, 3, 3),
        zeros(3),
        Matrix{Float64}(I, 3, 3),
    )
    inversion_operation = WannierNLQG.SymmetryFoundation.SymmetryOperation(
        -Matrix{Int}(I, 3, 3),
        zeros(3),
        -Matrix{Float64}(I, 3, 3),
    )
    multiplicity_sewing = zeros(ComplexF64, 2, 2, 2, 1)
    multiplicity_sewing[:, :, 1, 1] .= Matrix{ComplexF64}(I, 2, 2)
    multiplicity_sewing[:, :, 2, 1] .= Diagonal(ComplexF64[1.0, -1.0])
    multiplicity_representation = WannierNLQG.SymmetryFoundation.BandRepresentation(
        "1.2",
        :synthetic,
        false,
        Matrix{Float64}(I, 3, 3),
        2.0pi .* Matrix{Float64}(I, 3, 3),
        (1, 1, 1),
        zeros(1, 3),
        zeros(2, 1),
        [identity_operation, inversion_operation],
        ones(Int, 2, 1),
        zeros(Int, 3, 2, 1),
        multiplicity_sewing,
        ones(Int, 2, 1),
        [1],
        [1],
        [1];
        input_sha256 = Dict("fixture" => repeat("c", 64)),
    )
    trivial_target = repeat(ones(ComplexF64, 2, 2), 1, 1, 2)
    trivial_target[:, :, 1] .= Matrix{ComplexF64}(I, 2, 2)
    trivial_target[:, :, 2] .= Matrix{ComplexF64}(I, 2, 2)
    multiplicity_plan = WannierNLQG.SymmetryFoundation.WannierSymmetryPlan(
        [identity_operation, inversion_operation],
        trivial_target,
        zeros(Int, 3, 2, 2),
    )
    multiplicity_report = MAGNETIC_REPRESENTATION.validate_band_representation_compatibility(
        multiplicity_representation,
        multiplicity_plan;
        outer_mask = [trues(2)],
        tolerance = 1.0e-10,
    )
    @test !multiplicity_report.passed
    @test any(
        diagnostic -> diagnostic.code == :TARGET_COREPRESENTATION_MULTIPLICITY_MISMATCH,
        multiplicity_report.diagnostics,
    )
end

@testset "QE atomic-type labels use UPF chemical elements" begin
    extension = Base.get_extension(WannierNLQG, :WannierNLQGWannierizationExt)
    extension === nothing && WannierNLQG.Wannierization._load_wannierization_extension!()
    mktempdir() do directory
        write(joinpath(directory, "Ni.upf"), "<UPF><PP_HEADER element=\"Ni\"/></UPF>")
        xml = EzXML.parsexml(
            "<input><atomic_species><species name=\"Ni1\"><pseudo_file>Ni.upf</pseudo_file></species>" *
            "<species name=\"Ni2\"><pseudo_file>Ni.upf</pseudo_file></species></atomic_species></input>",
        )
        mapping, files = Base.invokelatest(
            MAGNETIC_REPRESENTATION._qe_atomic_type_elements,
            EzXML.root(xml),
            directory,
        )
        @test mapping == Dict("Ni1" => "Ni", "Ni2" => "Ni")
        @test all(isfile, values(files))
        write(joinpath(directory, "Co.upf"), "<UPF><PP_HEADER element=\"Co\"/></UPF>")
        conflicting_xml = EzXML.parsexml(
            "<input><atomic_species><species name=\"Ni1\"><pseudo_file>Co.upf</pseudo_file>" *
            "</species></atomic_species></input>",
        )
        conflict = try
            Base.invokelatest(
                MAGNETIC_REPRESENTATION._qe_atomic_type_elements,
                EzXML.root(conflicting_xml),
                directory,
            )
            nothing
        catch exception
            exception
        end
        @test conflict isa ArgumentError
        @test occursin("conflicts with UPF PP_HEADER element", sprint(showerror, conflict))
        write(joinpath(directory, "bad.upf"), "<UPF><PP_HEADER/></UPF>")
        @test_throws ArgumentError Base.invokelatest(
            MAGNETIC_REPRESENTATION._qe_upf_element,
            joinpath(directory, "bad.upf"),
        )

        wavefunction = joinpath(directory, "wfc1.hdf5")
        HDF5.h5open(wavefunction, "w") do handle
            root_attributes = HDF5.attributes(handle)
            root_attributes["igwx"] = 2
            root_attributes["nbnd"] = 1
            root_attributes["npol"] = 2
            root_attributes["xk"] = zeros(3)
            root_attributes["scale_factor"] = 1.0
            handle["MillerIndices"] = [0 1; 0 0; 0 0]
            miller_attributes = HDF5.attributes(handle["MillerIndices"])
            miller_attributes["bg1"] = [1.0, 0.0, 0.0]
            miller_attributes["bg2"] = [0.0, 1.0, 0.0]
            miller_attributes["bg3"] = [0.0, 0.0, 1.0]
            handle["evc"] = reshape([1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0], 8, 1)
        end
        point = Base.invokelatest(
            MAGNETIC_REPRESENTATION._read_qe_hdf5_kpoint,
            wavefunction,
            1:1,
            [0.5],
            2,
            1.0e6,
            2.0pi .* Matrix{Float64}(I, 3, 3),
            true,
        )
        @test size(point.coefficients) == (1, 2, 2)
        @test point.energies_ev == [0.5]
        @test sum(abs2, point.coefficients) == 1.0
    end
end

@testset "single collinear channel cannot represent antiunitary exchange" begin
    lattice = Matrix{Float64}(I, 3, 3)
    structure = WannierNLQG.SymmetryFoundation.CrystalStructure(lattice, ["Fe"], zeros(3, 1))
    point = WannierNLQG.SymmetryFoundation.PlaneWaveKPoint(
        zeros(3),
        zeros(Int, 1, 3),
        ones(ComplexF64, 1, 1, 1),
        [0.0],
    )
    native = WannierNLQG.SymmetryFoundation.NativeWavefunctionData(
        :qe,
        structure,
        2pi .* lattice,
        (1, 1, 1),
        false,
        [point],
        Dict("fixture" => repeat("d", 64)),
        Dict("spin_mode" => "collinear_single_channel", "spin_channel" => "up"),
    )
    identity_operation =
        WannierNLQG.SymmetryFoundation.SymmetryOperation(Matrix{Int}(I, 3, 3), zeros(3), lattice)
    time_reversal = WannierNLQG.SymmetryFoundation.SymmetryOperation(
        Matrix{Int}(I, 3, 3),
        zeros(3),
        lattice,
        true,
    )
    error = try
        Base.invokelatest(
            MAGNETIC_FOUNDATION.validate_canonical_antiunitary_channel,
            native,
            [identity_operation, time_reversal],
        )
        nothing
    catch exception
        exception
    end
    @test error isa ArgumentError
    @test occursin("ANTIUNITARY_CHANNEL_MIXING_UNSUPPORTED", sprint(showerror, error))
    @test isnothing(
        Base.invokelatest(
            MAGNETIC_FOUNDATION.validate_canonical_antiunitary_channel,
            native,
            [identity_operation],
        ),
    )
end
