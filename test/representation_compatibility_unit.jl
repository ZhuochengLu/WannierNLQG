
# Actual reference values replace the retired digest-only oracle receipt.
function actual_oracle_record(representation, residuals)
    definition = WannierNLQG.SymmetryFoundation.band_representation_input_definition(representation)
    return (
        representation_definition = definition,
        oracle_definition = definition,
        oracle_excess_group_law_residuals = Tuple(Float64.(residuals)),
    )
end
using HDF5
using LinearAlgebra
using Test

isdefined(@__MODULE__, :BandPublicSchemaTestSupport) || include("BandPublicSchemaTestSupport.jl")

const REPRESENTATION_WANNIERIZATION = WannierNLQG.Wannierization
const REPRESENTATION_SYMMETRIZATION = WannierNLQG.Symmetrization

function time_reversal_representation_fixture(; trim::Bool = false, corrupt_second::Bool = false)
    identity_operation = WannierNLQG.SymmetryFoundation.SymmetryOperation(
        Matrix{Int}(I, 3, 3),
        zeros(3),
        Matrix{Float64}(I, 3, 3),
    )
    theta_operation = WannierNLQG.SymmetryFoundation.SymmetryOperation(
        Matrix{Int}(I, 3, 3),
        zeros(3),
        Matrix{Float64}(I, 3, 3),
        true,
    )
    kpoints = trim ? zeros(1, 3) : [0.25 0.0 0.0; 0.75 0.0 0.0]
    num_kpoints = size(kpoints, 1)
    kpoint_map = trim ? ones(Int, 2, 1) : [1 2; 2 1]
    shifts = zeros(Int, 3, 2, num_kpoints)
    trim || (shifts[1, 2, :] .= -1)
    theta = ComplexF64[0 1; -1 0]
    sewing = zeros(ComplexF64, 2, 2, 2, num_kpoints)
    for kpoint in 1:num_kpoints
        sewing[:, :, 1, kpoint] .= Matrix{ComplexF64}(I, 2, 2)
        sewing[:, :, 2, kpoint] .= theta
    end
    corrupt_second && num_kpoints == 2 && (sewing[:, :, 2, 2] .*= -1)
    representation = WannierNLQG.SymmetryFoundation.BandRepresentation(
        "1.1",
        :synthetic,
        true,
        Matrix{Float64}(I, 3, 3),
        2.0pi .* Matrix{Float64}(I, 3, 3),
        trim ? (1, 1, 1) : (2, 1, 1),
        kpoints,
        zeros(2, num_kpoints),
        [identity_operation, theta_operation],
        kpoint_map,
        shifts,
        sewing,
        ones(Int, 2, num_kpoints),
        [1],
        ones(Int, num_kpoints),
        trim ? [1] : [1, 2];
        conventions = Dict(
            "sewing" => "rows target bands, columns source bands",
            "antiunitary_gauge_transform" => "B'=U_target'*B*conj(U_source)",
        ),
        input_sha256 = Dict("fixture" => repeat("1", 64)),
    )
    shuffled_operations = [theta_operation, identity_operation]
    target_matrices = zeros(ComplexF64, 2, 2, 2)
    target_matrices[:, :, 1] .= theta
    target_matrices[:, :, 2] .= Matrix{ComplexF64}(I, 2, 2)
    plan = WannierNLQG.SymmetryFoundation.WannierSymmetryPlan(
        shuffled_operations,
        target_matrices,
        zeros(Int, 3, 2, 2),
    )
    return (; representation, plan, identity_operation, theta_operation)
end

@testset "public VASP SAXIS configuration contract" begin
    mktempdir() do directory
        incar = joinpath(directory, "INCAR")
        open(incar, "w") do io
            write(io, "LNONCOLLINEAR = .TRUE.\nSAXIS = 1 0 0 ! non-z test\n")
        end
        source = WannierNLQG.SymmetryFoundation.VASPWavefunctionSource(
            "POSCAR",
            "WAVECAR";
            incar_file = incar,
            spinor = true,
        )
        @test source.incar_file == incar
        @test source.spinor
        config = WannierNLQG.SymmetryFoundation.VASPBandRepresentationConfig(
            poscar_file = "POSCAR",
            wavecar_file = "WAVECAR",
            incar_file = incar,
            spin_basis_saxis = (1.0, 0.0, 0.0),
            eig_file = "wannier.eig",
            output_hdf5_file = "representation.h5",
        )
        @test config.incar_file == incar
        @test config.spin_basis_saxis == (1.0, 0.0, 0.0)
        missing = WannierNLQG.SymmetryFoundation.VASPWavefunctionSource(
            "POSCAR",
            "WAVECAR";
            incar_file = joinpath(directory, "missing.INCAR"),
            spinor = true,
        )
        @test missing.incar_file == joinpath(directory, "missing.INCAR")
    end
end

@testset "QE generalized-overlap augmentation contract" begin
    WannierNLQG.Wannierization._load_wannierization_extension!()
    extension = Base.get_extension(WannierNLQG, :WannierNLQGWannierizationExt)
    extension === nothing && error("Wannierization extension did not load")
    preparation = extension.RepresentationPreparation
    coefficients = ComplexF64[sqrt(0.75) 0; 0 sqrt(0.75)]
    beta = ComplexF64[1 0; 0 1]
    augmentation = ComplexF64[0.25 0; 0 0.25]
    overlap = Base.invokelatest(
        preparation._qe_generalized_overlap,
        coefficients,
        coefficients,
        beta,
        beta,
        augmentation,
    )
    @test maximum(abs, overlap - Matrix{ComplexF64}(I, 2, 2)) ≤ 1.0e-14
    overlap_without_augmentation = coefficients * coefficients'
    @test maximum(abs, overlap_without_augmentation - Matrix{ComplexF64}(I, 2, 2)) > 1.0e-2

    mktempdir() do directory
        paw = joinpath(directory, "PAW.UPF")
        nc = joinpath(directory, "NC.UPF")
        open(paw, "w") do io
            write(io, "<UPF><PP_HEADER element=\"Ni\" is_paw=\"true\"/></UPF>")
        end
        open(nc, "w") do io
            write(io, "<UPF><PP_HEADER element=\"Fe\" is_paw=\"false\"/></UPF>")
        end
        @test Base.invokelatest(preparation._qe_upf_metric_kind, paw) == :paw
        @test Base.invokelatest(preparation._qe_upf_metric_kind, nc) == :norm_conserving
    end
end

function with_representation_source(representation, source_code::Symbol)
    return WannierNLQG.SymmetryFoundation.BandRepresentation(
        representation.schema_version,
        source_code,
        representation.spinor,
        representation.real_lattice,
        representation.reciprocal_lattice,
        representation.mp_grid,
        representation.kpoints_fractional,
        representation.energies_ev,
        representation.operations,
        representation.kpoint_map,
        representation.reciprocal_shifts,
        representation.sewing_matrices,
        representation.band_block_labels,
        representation.irreducible_indices,
        representation.full_to_irreducible,
        representation.full_to_operation;
        conventions = representation.conventions,
        input_sha256 = representation.input_sha256,
    )
end

function nonsymmorphic_representation_fixture()
    identity_operation = WannierNLQG.SymmetryFoundation.SymmetryOperation(
        Matrix{Int}(I, 3, 3),
        zeros(3),
        Matrix{Float64}(I, 3, 3),
    )
    half_translation = WannierNLQG.SymmetryFoundation.SymmetryOperation(
        Matrix{Int}(I, 3, 3),
        [0.5, 0.0, 0.0],
        Matrix{Float64}(I, 3, 3),
    )
    kpoint = 0.25
    sewing = ones(ComplexF64, 1, 1, 2, 1)
    sewing[1, 1, 2, 1] = cis(-pi * kpoint)
    return WannierNLQG.SymmetryFoundation.BandRepresentation(
        "1.1",
        :synthetic,
        false,
        Matrix{Float64}(I, 3, 3),
        2.0pi .* Matrix{Float64}(I, 3, 3),
        (1, 1, 1),
        reshape([kpoint, 0.0, 0.0], 1, 3),
        zeros(1, 1),
        [identity_operation, half_translation],
        ones(Int, 2, 1),
        zeros(Int, 3, 2, 1),
        sewing,
        ones(Int, 1, 1),
        [1],
        [1],
        [1];
        conventions = Dict("sewing" => "rows target bands, columns source bands"),
        input_sha256 = Dict("fixture" => repeat("2", 64)),
    )
end

function write_legacy_v10_representation(filename::AbstractString, representation)
    HDF5.h5open(filename, "w") do handle
        root_attributes = HDF5.attributes(handle)
        root_attributes["schema"] = "WannierNLQG.band_representation"
        root_attributes["schema_version"] = "1.0"
        root_attributes["source_code"] = String(representation.source_code)
        root_attributes["spinor"] = representation.spinor
        geometry = HDF5.create_group(handle, "geometry")
        geometry["real_lattice"] = representation.real_lattice
        geometry["reciprocal_lattice"] = representation.reciprocal_lattice
        geometry["mp_grid"] = collect(representation.mp_grid)
        geometry["kpoints_fractional"] = representation.kpoints_fractional
        bands = HDF5.create_group(handle, "bands")
        bands["energies_ev"] = representation.energies_ev
        bands["block_labels"] = representation.band_block_labels
        operations = HDF5.create_group(handle, "operations")
        operation_count = length(representation.operations)
        fractional = zeros(Int, 3, 3, operation_count)
        translations = zeros(Float64, 3, operation_count)
        cartesian = zeros(Float64, 3, 3, operation_count)
        antiunitary = zeros(UInt8, operation_count)
        for operation_index in 1:operation_count
            operation = representation.operations[operation_index]
            fractional[:, :, operation_index] .= operation.rotation_fractional
            translations[:, operation_index] .= operation.translation_fractional
            cartesian[:, :, operation_index] .= operation.rotation_cartesian
            antiunitary[operation_index] = operation.antiunitary
        end
        operations["rotation_fractional"] = fractional
        operations["translation_fractional"] = translations
        operations["rotation_cartesian"] = cartesian
        operations["antiunitary"] = antiunitary
        action = HDF5.create_group(handle, "action")
        action["kpoint_map"] = representation.kpoint_map
        action["reciprocal_shifts"] = representation.reciprocal_shifts
        action["sewing_matrices"] = representation.sewing_matrices
        stars = HDF5.create_group(handle, "stars")
        stars["irreducible_indices"] = representation.irreducible_indices
        stars["full_to_irreducible"] = representation.full_to_irreducible
        stars["full_to_operation"] = representation.full_to_operation
        conventions = HDF5.create_group(handle, "conventions")
        for (key, value) in representation.conventions
            HDF5.attributes(conventions)[key] = value
        end
        hashes = HDF5.create_group(handle, "input_sha256")
        for (key, value) in representation.input_sha256
            HDF5.attributes(hashes)[key] = value
        end
    end
    return filename
end

@testset "Representation group law, time reversal, and Kramers closure" begin
    fixture = time_reversal_representation_fixture()
    report = REPRESENTATION_WANNIERIZATION.validate_band_representation_compatibility(
        fixture.representation,
        fixture.plan;
        outer_mask = [trues(2), trues(2)],
        frozen_mask = [trues(2), trues(2)],
        tolerance = 1.0e-12,
    )
    @test report.schema_version == "1.3"
    @test report.maximum_group_law_residuals ==
          max.(report.band_group_law_residuals, report.target_group_law_residuals)
    @test length(report.band_group_law_worst_cases) == 4
    @test length(report.target_group_law_worst_cases) == 4
    @test report.supported_contract
    @test report.passed
    @test report.gate_definition_status == REPRESENTATION_WANNIERIZATION.GATE_VALID
    @test report.assessment_status == REPRESENTATION_WANNIERIZATION.REPRESENTATION_COMPATIBLE
    @test report.product_table.theta_index == 2
    @test report.product_table.spinor_factors[2, 2] == -1
    @test maximum(report.maximum_group_law_residuals) <= 1.0e-12
    @test report.theta_squared_residual <= 1.0e-12
    @test isempty(report.diagnostics)

    trim_fixture = time_reversal_representation_fixture(; trim = true)
    trim_report = REPRESENTATION_WANNIERIZATION.validate_band_representation_compatibility(
        trim_fixture.representation,
        trim_fixture.plan;
        outer_mask = [trues(2)],
        frozen_mask = [trues(2)],
        tolerance = 1.0e-12,
    )
    @test trim_report.passed
    @test trim_report.maximum_kramers_residual <= 1.0e-12
    odd_selected_report = REPRESENTATION_WANNIERIZATION.validate_band_representation_compatibility(
        trim_fixture.representation,
        trim_fixture.plan;
        outer_mask = [trues(2)],
        frozen_mask = [trues(2)],
        selected_projectors = [reshape(ComplexF64[1, 0], 2, 1)],
        tolerance = 1.0e-12,
    )
    @test !odd_selected_report.passed
    @test any(
        diagnostic -> diagnostic.code == :KRAMERS_BLOCK_NOT_CLOSED,
        odd_selected_report.diagnostics,
    )

    corrupted = time_reversal_representation_fixture(; corrupt_second = true)
    corrupted_report = REPRESENTATION_WANNIERIZATION.validate_band_representation_compatibility(
        corrupted.representation,
        corrupted.plan;
        outer_mask = [trues(2), trues(2)],
        frozen_mask = [trues(2), trues(2)],
        tolerance = 1.0e-12,
    )
    @test !corrupted_report.passed
    @test any(
        diagnostic -> diagnostic.code in
        (:ANTIUNITARY_GROUP_LAW_FAILED, :THETA_SQUARED_FAILED, :KRAMERS_BLOCK_NOT_CLOSED),
        corrupted_report.diagnostics,
    )

    nonsymmorphic = nonsymmorphic_representation_fixture()
    nonsymmorphic_report = REPRESENTATION_WANNIERIZATION.validate_band_representation_compatibility(
        nonsymmorphic;
        outer_mask = [trues(1)],
        tolerance = 1.0e-12,
    )
    @test nonsymmorphic_report.passed
    @test nonsymmorphic_report.product_table.translation_differences[:, 2, 2] == [1, 0, 0]
    @test maximum(nonsymmorphic_report.maximum_group_law_residuals) <= 1.0e-12

    bad_action = deepcopy(fixture.representation)
    bad_action.reciprocal_shifts[1, 2, 1] = 0
    bad_action_report = REPRESENTATION_WANNIERIZATION.validate_band_representation_compatibility(
        bad_action;
        outer_mask = [trues(2), trues(2)],
        tolerance = 1.0e-12,
    )
    @test !bad_action_report.passed
    @test any(
        diagnostic -> diagnostic.code == :RECIPROCAL_ACTION_INCONSISTENT,
        bad_action_report.diagnostics,
    )

    missing_identity = WannierNLQG.SymmetryFoundation.BandRepresentation(
        "1.1",
        :synthetic,
        true,
        fixture.representation.real_lattice,
        fixture.representation.reciprocal_lattice,
        fixture.representation.mp_grid,
        fixture.representation.kpoints_fractional,
        fixture.representation.energies_ev,
        [fixture.theta_operation],
        reshape([2, 1], 1, 2),
        reshape([-1, 0, 0, -1, 0, 0], 3, 1, 2),
        reshape(fixture.representation.sewing_matrices[:, :, 2, :], 2, 2, 1, 2),
        fixture.representation.band_block_labels,
        [1],
        [1, 1],
        [1, 1],
    )
    missing_identity_report =
        REPRESENTATION_WANNIERIZATION.validate_band_representation_compatibility(
            missing_identity;
            outer_mask = [trues(2), trues(2)],
            tolerance = 1.0e-12,
        )
    @test !missing_identity_report.passed
    @test any(
        diagnostic -> diagnostic.code == :OPERATION_GROUP_NOT_CLOSED,
        missing_identity_report.diagnostics,
    )

    empirical = with_representation_source(fixture.representation, :vasp)
    internally_qualified = REPRESENTATION_WANNIERIZATION.validate_band_representation_compatibility(
        empirical,
        fixture.plan;
        outer_mask = [trues(2), trues(2)],
        tolerance = 1.0e-12,
    )
    @test internally_qualified.passed
    @test internally_qualified.gate_definition_status == REPRESENTATION_WANNIERIZATION.GATE_VALID
    @test internally_qualified.assessment_status ==
          REPRESENTATION_WANNIERIZATION.REPRESENTATION_COMPATIBLE
    @test any(
        diagnostic ->
            diagnostic.code == :ORACLE_REFERENCE_UNAVAILABLE && diagnostic.severity == :info,
        internally_qualified.diagnostics,
    )
    corrupted_empirical = with_representation_source(
        time_reversal_representation_fixture(; corrupt_second = true).representation,
        :vasp,
    )
    vacuous_budget = REPRESENTATION_WANNIERIZATION.validate_band_representation_compatibility(
        corrupted_empirical,
        fixture.plan;
        outer_mask = [trues(2), trues(2)],
        tolerance = 1.0e-12,
    )
    @test !vacuous_budget.passed
    @test any(
        diagnostic -> diagnostic.code == :EMPIRICAL_COVARIANCE_BUDGET_VACUOUS,
        vacuous_budget.diagnostics,
    )
    qualified = REPRESENTATION_WANNIERIZATION.validate_band_representation_compatibility(
        empirical,
        fixture.plan;
        outer_mask = [trues(2), trues(2)],
        tolerance = 1.0e-12,
        oracle_excess_group_law_residuals = zeros(4),
        qualification_record = actual_oracle_record(empirical, zeros(4)),
    )
    @test qualified.passed
    @test qualified.assessment_status == REPRESENTATION_WANNIERIZATION.REPRESENTATION_COMPATIBLE
    reference_difference = REPRESENTATION_WANNIERIZATION.validate_band_representation_compatibility(
        empirical,
        fixture.plan;
        outer_mask = [trues(2), trues(2)],
        tolerance = 1.0e-12,
        oracle_excess_group_law_residuals = fill(1.0e-6, 4),
        qualification_record = actual_oracle_record(empirical, fill(1.0e-6, 4)),
    )
    @test reference_difference.passed
    @test any(
        diagnostic ->
            diagnostic.code == :ORACLE_REFERENCE_DIFFERENCE && diagnostic.severity == :warning,
        reference_difference.diagnostics,
    )
end

@testset "Sewing operation matching and exact block alignment" begin
    fixture = time_reversal_representation_fixture()
    matching = REPRESENTATION_WANNIERIZATION._match_symmetry_operations(
        fixture.representation.operations,
        reverse(fixture.representation.operations);
        spinor = true,
        tolerance = 1.0e-12,
    )
    @test matching.candidate_to_reference == [2, 1]
    @test matching.spin_lift_factors == [1, 1]
    @test isempty(matching.diagnostics)

    blocks = REPRESENTATION_WANNIERIZATION._common_degeneracy_blocks([1, 1, 2, 3], [1, 2, 2, 3])
    @test blocks == [1:3, 4:4]
    phase_alignment = REPRESENTATION_WANNIERIZATION._block_alignment_unitary(
        reshape([cis(0.3)], 1, 1);
        tolerance = 1.0e-12,
    )
    @test phase_alignment.passed
    @test phase_alignment.phase_only
    rotation = ComplexF64[0 1; -1 0]
    unitary_alignment =
        REPRESENTATION_WANNIERIZATION._block_alignment_unitary(rotation; tolerance = 1.0e-12)
    @test unitary_alignment.passed
    @test unitary_alignment.unitary ≈ rotation atol = 1.0e-12 rtol = 0.0
    rank_deficient = REPRESENTATION_WANNIERIZATION._block_alignment_unitary(
        ComplexF64[1 0; 0 0];
        tolerance = 1.0e-12,
    )
    @test !rank_deficient.passed

    reference_coefficients = ComplexF64[1 0 0; 0 1 0]
    nonorthogonal_same_subspace = ComplexF64[1 1.0e-4 0; 0 1 0]
    stable_self = REPRESENTATION_WANNIERIZATION._stable_subspace_alignment(
        nonorthogonal_same_subspace,
        nonorthogonal_same_subspace;
        tolerance = 64eps(Float64),
    )
    @test stable_self.passed
    @test stable_self.principal_angle_distance <= 64eps(Float64)
    @test stable_self.projector_matrix_max_abs <= 64eps(Float64)
    stable_equal = REPRESENTATION_WANNIERIZATION._stable_subspace_alignment(
        nonorthogonal_same_subspace,
        reference_coefficients;
        tolerance = 64eps(Float64),
    )
    @test stable_equal.passed
    angle = 2.0e-4
    rotated_subspace = ComplexF64[1 0 0; 0 cos(angle) sin(angle)]
    known_angle = REPRESENTATION_WANNIERIZATION._stable_subspace_alignment(
        rotated_subspace,
        reference_coefficients;
        tolerance = 1.0e-3,
    )
    @test known_angle.principal_angle_distance ≈ sin(angle) atol = 1.0e-14 rtol = 1.0e-10
    @test_throws ArgumentError REPRESENTATION_WANNIERIZATION._stable_subspace_alignment(
        ComplexF64[1 0 0; 1 0 0],
        reference_coefficients,
    )

    common_residual = 8.0e-6 .* Matrix{ComplexF64}(I, 2, 2)
    paired_residual = REPRESENTATION_WANNIERIZATION._paired_matrix_residual_metrics(
        common_residual,
        copy(common_residual),
    )
    @test paired_residual.candidate_absolute == 8.0e-6
    @test paired_residual.reference_absolute == 8.0e-6
    @test paired_residual.paired_excess == 0.0

    raw_f32 = reshape(ComplexF32[3 + 4im, 0, 1 - 2im, 2 + 0im], 2, 2, 1)
    normalized = WannierNLQG.SymmetryFoundation.normalize_plane_wave_coefficients(raw_f32)
    @test eltype(normalized) == ComplexF64
    @test all(
        band -> isapprox(norm(@view(normalized[band, :, :])), 1.0; atol = eps(Float64), rtol = 0.0),
        axes(normalized, 1),
    )

    sewing = ComplexF64[1 2im; 3 4]
    target_gauge = ComplexF64[0 1; -1 0]
    source_gauge = Diagonal(cis.([0.2, -0.4])) |> Matrix
    transformed = REPRESENTATION_WANNIERIZATION._gauge_transform_sewing(
        sewing,
        target_gauge,
        source_gauge;
        antiunitary = true,
    )
    @test transformed ≈ target_gauge' * sewing * conj(source_gauge)
    @test !(transformed ≈ target_gauge' * sewing * source_gauge)
end

@testset "Band-representation public HDF5 schema 1.0 contracts" begin
    mktempdir() do directory
        raw_fixture = time_reversal_representation_fixture()
        prepared = BandPublicSchemaTestSupport.prepare_public_band_fixture(
            raw_fixture.representation;
            directory = joinpath(directory, "prepare"),
            projection_basis = BandPublicSchemaTestSupport.single_site_s_basis(spinor = true),
        )
        fixture = merge(raw_fixture, (; representation = prepared.representation))
        scope = prepared.qualification_scope
        @test scope.outer_mask == trues(2, 2)
        @test scope.frozen_mask == falses(2, 2)
        # These are the real preparation-selected masks, not a synthetic receipt.
        outer = [BitVector(scope.outer_mask[:, k]) for k in axes(scope.outer_mask, 2)]
        frozen = [BitVector(scope.frozen_mask[:, k]) for k in axes(scope.frozen_mask, 2)]
        read_math(path) = WannierNLQG.SymmetryFoundation.read_band_representation_hdf5(
            path;
            content_authentication = false,
        )
        write_math(path, representation, validation) =
            WannierNLQG.SymmetryFoundation.write_band_representation_hdf5(
                path,
                representation,
                validation;
                content_authentication = false,
                qualification_scope = scope,
            )
        function reject_math(path, expected_reason)
            exception = try
                read_math(path)
                nothing
            catch error
                error
            end
            @test exception isa ArgumentError
            @test exception isa ArgumentError &&
                  occursin(expected_reason, sprint(showerror, exception))
        end
        report = REPRESENTATION_WANNIERIZATION.validate_band_representation_compatibility(
            fixture.representation,
            fixture.plan;
            outer_mask = outer,
            frozen_mask = frozen,
            tolerance = 1.0e-12,
        )
        filename = joinpath(directory, "representation.h5")
        # Explicit expert authentication must still reject an unbound report.
        authenticated = joinpath(directory, "unbound-authenticated.h5")
        @test_throws ArgumentError WannierNLQG.SymmetryFoundation.write_band_representation_hdf5(
            authenticated,
            fixture.representation,
            report,
        )
        @test !isfile(authenticated)
        output = write_math(filename, fixture.representation, report)
        @test_throws ArgumentError WannierNLQG.SymmetryFoundation.read_band_representation_hdf5(
            filename,
        )
        @test output == abspath(filename)
        HDF5.h5open(filename, "r") do handle
            @test read(HDF5.attributes(handle)["schema_version"]) == "1.0"
            @test !haskey(HDF5.attributes(handle), "preparation_digest")
            @test read(HDF5.attributes(handle["compatibility"])["content_authentication"]) ==
                  "NOT_PERFORMED"
            @test all(
                name -> haskey(handle, name),
                ("inventory", "qualification_scope", "raw_diagnostics", "compatibility_policy"),
            )
            @test haskey(handle, "wavefunction_gauge")
            @test read(
                HDF5.attributes(handle["wavefunction_gauge"])["wavefunction_gauge_backend"],
            ) == "native_eigenstate"
            @test haskey(handle, "compatibility/band_group_law_residual")
            @test haskey(handle, "compatibility/target_group_law_residual")
            @test haskey(handle, "compatibility/worst_cases/band/UU")
            @test haskey(handle, "compatibility/worst_cases/target/AA")
            @test read(HDF5.attributes(handle["action/kpoint_map"])["axis_order"]) ==
                  "kpoint,operation"
            @test read(HDF5.attributes(handle["action/sewing_matrices"])["axis_order"]) ==
                  "kpoint,operation,target_band,source_band"
            @test read(HDF5.attributes(handle["compatibility"])["status"]) == "COMPATIBLE"
            @test read(HDF5.attributes(handle["compatibility"])["gate_definition_status"]) ==
                  "GATE_VALID"
        end
        restored = read_math(filename)
        @test restored.schema_version == "1.0"
        @test restored.kpoints_fractional == fixture.representation.kpoints_fractional
        @test restored.sewing_matrices == fixture.representation.sewing_matrices
        @test restored.real_lattice == fixture.representation.real_lattice
        # SymmetryOperation contains newly allocated arrays and has no value ==.
        # Compare every mathematical field rather than object identity.
        @test length(restored.operations) == length(fixture.representation.operations)
        for (actual, expected) in zip(restored.operations, fixture.representation.operations)
            @test actual.rotation_fractional == expected.rotation_fractional
            @test actual.translation_fractional == expected.translation_fractional
            @test actual.rotation_cartesian == expected.rotation_cartesian
            @test actual.antiunitary === expected.antiunitary
        end

        second = joinpath(directory, "representation-second.h5")
        write_math(second, restored, report)
        second_restored = read_math(second)
        @test second_restored.sewing_matrices == restored.sewing_matrices
        @test REPRESENTATION_WANNIERIZATION._representation_static_definition(second_restored) ==
              REPRESENTATION_WANNIERIZATION._representation_static_definition(restored)

        legacy = joinpath(directory, "legacy-v1.0.h5")
        write_legacy_v10_representation(legacy, fixture.representation)
        reject_math(legacy, "public band representation is missing products")

        legacy_v11 = joinpath(directory, "legacy-v1.1.h5")
        cp(filename, legacy_v11)
        chmod(legacy_v11, 0o600)
        HDF5.h5open(legacy_v11, "r+") do handle
            @test read(HDF5.attributes(handle)["schema_version"]) == "1.0"
            BandPublicSchemaTestSupport.replace_band_attribute!(handle, "schema_version", "1.1")
        end
        HDF5.h5open(legacy_v11, "r") do handle
            @test read(HDF5.attributes(handle)["schema_version"]) == "1.1"
        end
        reject_math(legacy_v11, "unsupported band-representation schema 1.1")
        extension = Base.get_extension(WannierNLQG, :WannierNLQGSymmetryFoundationExt)
        @test extension !== nothing
        @test_throws ArgumentError Base.invokelatest(
            extension._read_band_representation_qualification_hdf5,
            legacy_v11;
            content_authentication = false,
        )

        incompatible_changes = (
            passed = false,
            assessment_status = REPRESENTATION_WANNIERIZATION.REPRESENTATION_INCOMPATIBLE_ASSESSMENT,
            diagnostics = [
                REPRESENTATION_WANNIERIZATION.WannierizationDiagnostic(
                    :THETA_SQUARED_FAILED,
                    :error,
                    "synthetic failure",
                ),
            ],
            metadata_origin = :computed,
        )
        incompatible_report = REPRESENTATION_WANNIERIZATION.RepresentationCompatibilityReport(
            (
                haskey(incompatible_changes, name) ? getproperty(incompatible_changes, name) :
                getfield(report, name) for name in fieldnames(typeof(report))
            )...,
        )
        incompatible = write_math(
            joinpath(directory, "failed.h5"),
            fixture.representation,
            incompatible_report,
        )
        @test endswith(incompatible, ".incompatible.h5")
        @test isfile(incompatible)

        empirical = with_representation_source(fixture.representation, :vasp)
        qualified = REPRESENTATION_WANNIERIZATION.validate_band_representation_compatibility(
            empirical,
            fixture.plan;
            outer_mask = outer,
            tolerance = 1.0e-12,
            oracle_excess_group_law_residuals = zeros(4),
            qualification_record = actual_oracle_record(empirical, zeros(4)),
        )
        qualified_file = write_math(joinpath(directory, "qualified.h5"), empirical, qualified)
        qualification = Base.invokelatest(
            extension._read_band_representation_qualification_hdf5,
            qualified_file;
            content_authentication = false,
        )
        @test qualification.qualification_record == actual_oracle_record(empirical, zeros(4))
        @test qualification.oracle_excess_group_law_residuals == (0.0, 0.0, 0.0, 0.0)

        tampered = joinpath(directory, "tampered.h5")
        cp(filename, tampered)
        chmod(tampered, 0o600)
        HDF5.h5open(tampered, "r+") do handle
            @test handle["products/product_index"][1, 1] == 1
            handle["products/product_index"][1, 1] = 2
        end
        HDF5.h5open(tampered, "r") do handle
            @test handle["products/product_index"][1, 1] == 2
        end
        reject_math(tampered, "product table contradicts operation metadata")

        bad_axes = joinpath(directory, "bad-axes.h5")
        cp(filename, bad_axes)
        chmod(bad_axes, 0o600)
        HDF5.h5open(bad_axes, "r+") do handle
            @test read(HDF5.attributes(handle["action/sewing_matrices"])["axis_order"]) ==
                  "kpoint,operation,target_band,source_band"
            BandPublicSchemaTestSupport.replace_band_attribute!(
                handle["action/sewing_matrices"],
                "axis_order",
                "kpoint,operation,source_band,target_band",
            )
        end
        HDF5.h5open(bad_axes, "r") do handle
            @test read(HDF5.attributes(handle["action/sewing_matrices"])["axis_order"]) ==
                  "kpoint,operation,source_band,target_band"
        end
        reject_math(bad_axes, "HDF5 axis_order")

        bad_gate = joinpath(directory, "bad-gate.h5")
        cp(filename, bad_gate)
        chmod(bad_gate, 0o600)
        HDF5.h5open(bad_gate, "r+") do handle
            @test read(HDF5.attributes(handle["compatibility"])["gate_definition_status"]) ==
                  "GATE_VALID"
            BandPublicSchemaTestSupport.replace_band_attribute!(
                handle["compatibility"],
                "gate_definition_status",
                "GATE_DEFINITION_INVALID",
            )
        end
        HDF5.h5open(bad_gate, "r") do handle
            @test read(HDF5.attributes(handle["compatibility"])["gate_definition_status"]) ==
                  "GATE_DEFINITION_INVALID"
        end
        reject_math(bad_gate, "compatible result has an invalid gate")

        future = joinpath(directory, "future.h5")
        cp(filename, future)
        chmod(future, 0o600)
        HDF5.h5open(future, "r+") do handle
            @test read(HDF5.attributes(handle)["schema_version"]) == "1.0"
            BandPublicSchemaTestSupport.replace_band_attribute!(handle, "schema_version", "2.0")
        end
        HDF5.h5open(future, "r") do handle
            @test read(HDF5.attributes(handle)["schema_version"]) == "2.0"
        end
        reject_math(future, "unsupported band-representation schema 2.0")
    end
end

@testset "Commit 2 representation array reuse, raw diagnostics reuse, and scratch compatibility parity" begin
    WannierNLQG.Wannierization._load_wannierization_extension!()
    ext = Base.get_extension(WannierNLQG, :WannierNLQGWannierizationExt)
    rep_prep = ext.RepresentationPreparation
    wf = ext.WorkflowOrchestration
    sf = WannierNLQG.SymmetryFoundation

    fixture = time_reversal_representation_fixture(; trim = false)
    base_rep = fixture.representation
    base_sewing = copy(base_rep.sewing_matrices)

    # 1. Default copy_arrays=true isolates arrays; copy_arrays=false reuses exact array refs while copying dicts.
    isolated = sf.BandRepresentation(
        (getfield(base_rep, f) for f in fieldnames(sf.BandRepresentation)[1:16])...;
        conventions = base_rep.conventions,
        input_sha256 = base_rep.input_sha256,
        input_definitions = base_rep.input_definitions,
    )
    @test isolated.sewing_matrices !== base_rep.sewing_matrices
    @test isolated.sewing_matrices == base_rep.sewing_matrices

    shared = sf.BandRepresentation(
        (getfield(base_rep, f) for f in fieldnames(sf.BandRepresentation)[1:16])...;
        conventions = base_rep.conventions,
        input_sha256 = base_rep.input_sha256,
        input_definitions = base_rep.input_definitions,
        copy_arrays = false,
    )
    @test shared.sewing_matrices === base_rep.sewing_matrices
    @test shared.conventions !== base_rep.conventions
    shared.conventions["probe_tag"] = "isolated"
    @test !haskey(base_rep.conventions, "probe_tag")

    # 2. _mapped_representation_raw_diagnostics reproduces exact per-scope metrics with identical-block reuse.
    outer_full = [trues(2), trues(2)]
    frozen_empty = [falses(2), falses(2)]
    raw_full = wf._mapped_representation_raw_diagnostics(base_rep, outer_full, frozen_empty)
    @test length(raw_full) == 4 * length(base_rep.operations) * size(base_rep.energies_ev, 2)
    for k in 1:2, op in 1:2
        d_full = only(
            filter(
                d -> d.scope == :full && d.source_kpoint == k && d.operation_index == op,
                raw_full,
            ),
        )
        d_outer = only(
            filter(
                d -> d.scope == :outer && d.source_kpoint == k && d.operation_index == op,
                raw_full,
            ),
        )
        d_frozen = only(
            filter(
                d -> d.scope == :frozen && d.source_kpoint == k && d.operation_index == op,
                raw_full,
            ),
        )
        d_out = only(
            filter(
                d -> d.scope == :outside && d.source_kpoint == k && d.operation_index == op,
                raw_full,
            ),
        )
        @test d_outer.numerical_rank == d_full.numerical_rank == 2
        @test d_outer.minimum_singular_value == d_full.minimum_singular_value
        @test d_outer.maximum_singular_value == d_full.maximum_singular_value
        @test d_outer.left_unitarity_residual == d_full.left_unitarity_residual
        @test d_outer.right_unitarity_residual == d_full.right_unitarity_residual
        @test d_frozen.status == :EMPTY_SCOPE
        @test d_out.status == :EMPTY_SCOPE
    end

    # 3. Subset mask & non-zero wannier_shifts center-phase parity against exact dense formulas.
    shifts = zeros(Int, 3, 2, 2)
    shifts[:, 1, 1] .= [1, 0, 0]
    shifts[:, 2, 1] .= [-1, 0, 0]
    shifted_plan = sf.WannierSymmetryPlan(
        fixture.plan.operations,
        fixture.plan.representation_matrices,
        shifts,
    )
    report_full = REPRESENTATION_WANNIERIZATION.validate_band_representation_compatibility(
        base_rep,
        shifted_plan;
        outer_mask = outer_full,
        frozen_mask = frozen_empty,
    )
    @test report_full.passed == false || maximum(report_full.target_group_law_residuals) >= 0.0
    # Verify target group law residual matches brute-force target_representation multiplication.
    pt = rep_prep._build_representation_product_table(base_rep.operations, base_rep.spinor)
    op_map, _ = rep_prep._validate_target_operation_inventory(base_rep, shifted_plan, 1.0e-8)
    oracle_target_res = zeros(Float64, 4)
    for sk in 1:2, l in 1:2, r in 1:2
        p = pt.product_indices[l, r]
        ik = base_rep.kpoint_map[r, sk]
        pk = base_rep.kpoint_map[p, sk]
        L = sf.target_representation(shifted_plan, base_rep, l, ik, op_map[l])
        R = sf.target_representation(shifted_plan, base_rep, r, sk, op_map[r])
        base_rep.operations[l].antiunitary && (R = conj(R))
        P = sf.target_representation(shifted_plan, base_rep, p, sk, op_map[p])
        phase = cis(
            -2.0 *
            pi *
            dot(base_rep.kpoints_fractional[pk, :], pt.translation_differences[:, l, r]),
        )
        fac = pt.spinor_factors[l, r] * phase
        c = rep_prep._group_law_combination_index(
            base_rep.operations[l].antiunitary,
            base_rep.operations[r].antiunitary,
        )
        oracle_target_res[c] = max(oracle_target_res[c], maximum(abs, L * R - fac .* P))
    end
    @test maximum(abs, collect(report_full.target_group_law_residuals) .- oracle_target_res) <=
          1.0e-14

    # 4. NaN propagation helpers never swallow NaN.
    @test rep_prep._rep_strict_exceeds(NaN, 0.0)
    @test !rep_prep._rep_strict_exceeds(1.0, NaN)
    @test isnan(rep_prep._rep_strict_max(0.0, NaN))
    @test isnan(rep_prep._rep_max_abs_diff_identity(ComplexF64[1.0 NaN; 0.0 1.0]))
    @test isnan(wf._workflow_max_abs_diff_identity(ComplexF64[1.0 NaN; 0.0 1.0]))

    # 5. In-place HDF5 sewing readback preserves non-symmetric complex entries bit-for-bit.
    mktempdir() do dir
        h5_path = joinpath(dir, "nonsym_rep.h5")
        asym = copy(base_sewing)
        theta_rot = ComplexF64[0.0 cis(0.4); -cis(0.4) 0.0]
        asym[:, :, 2, 1] .= theta_rot
        asym[:, :, 2, 2] .= theta_rot
        asym_rep = sf.BandRepresentation(
            "1.0",
            :synthetic,
            base_rep.spinor,
            base_rep.real_lattice,
            base_rep.reciprocal_lattice,
            base_rep.mp_grid,
            base_rep.kpoints_fractional,
            base_rep.energies_ev,
            base_rep.operations,
            base_rep.kpoint_map,
            base_rep.reciprocal_shifts,
            asym,
            base_rep.band_block_labels,
            base_rep.irreducible_indices,
            base_rep.full_to_irreducible,
            base_rep.full_to_operation;
            conventions = merge(
                base_rep.conventions,
                Dict(
                    "requested_wannierization_mode" => "symmetry_adapted",
                    "effective_wannierization_mode" => "symmetry_adapted",
                    "representation_source" => "provided",
                    "symmetry_constraints_applied" => "true",
                    "authoritative_hamiltonian" => "native_dft",
                    "authoritative_hamiltonian_sha256" => "LEGACY_NATIVE_DFT",
                    "wavefunction_gauge_backend" => "native_eigenstate",
                    "wavefunction_gauge_definition" => "NOT_APPLICABLE",
                    "sewing_backend" => "coefficient_mapping",
                    "content_authentication" => "NOT_PERFORMED",
                    "global_production_eligible" => "false",
                ),
            ),
        )
        compat = REPRESENTATION_WANNIERIZATION.validate_band_representation_compatibility(asym_rep)
        @test compat.passed
        written_path = sf.write_band_representation_hdf5(
            h5_path,
            asym_rep,
            compat;
            content_authentication = false,
        )
        loaded = sf.read_band_representation_hdf5(written_path; content_authentication = false)
        @test loaded.sewing_matrices == asym
        @test reinterpret(UInt64, vec(loaded.sewing_matrices)) == reinterpret(UInt64, vec(asym))
    end
end
