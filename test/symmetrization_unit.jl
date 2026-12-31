using LinearAlgebra
using HDF5
using JSON3
using Test
using WannierNLQG

const SymmetryCore = WannierNLQG.Core
const SymmetryModule = WannierNLQG.Symmetrization

const EXPECTED_MATRIX_ELEMENTS_INTEGRATION_API = Set((
    :intrinsic_hall_position_between_occupations,
    # Approved analytic geometry cross-layer contracts: keep this independent
    # literal snapshot exact; never derive its expected values from the provider.
    :regularized_orbital_geometry,
    :validate_orthogonal_band_derivatives,
    :OrthogonalGeometryJets,
    :OrthogonalBandDerivativeWorkspace,
    :geometry_derivative_order,
    :geometry_hamiltonian_derivative_source,
    :geometry_position_derivative_source,
    :geometry_isolated_spectrum_minimum_gap,
    :ScientificDomainDegeneracyError,
    :geometry_position_channel,
    :orthogonal_band_first_derivative!,
    :orthogonal_band_second_derivative!,
    :orthogonal_band_third_derivative!,
    :orthogonal_geometry_storage_bytes,
    :prepare_orthogonal_band_derivatives!,
    :prepare_orthogonal_geometry_jets!,
    :wannier_pair_wigner_seitz_plan_from_images,
    :has_mixed_fourier_provider,
    :ActiveVelocityInsertionWorkspace,
    :supports_active_velocity_insertions,
    :active_velocity_gradient,
    :active_velocity_insertions!,
    :active_velocity_paired_insertions!,
    :spectral_subspace_blocks,
    :mark_wilson_response_groups!,
    :mark_response_degeneracy_groups!,
    :REAL_SPACE_REPLICA_MAP_REFERENCE_SCHEMA,
    :MatrixElementDirectionRequirements,
    :RealSpaceReplicaMap,
    :RawReplicaValues,
    :SharedInterpolationCache,
    :begin_shared_interpolation!,
    :with_shared_interpolation,
    :shared_interpolation_stats,
    :apply_wannier_center_phases!,
    :compute_spin_velocity_real_space_streaming_with_transform,
    :compute_spin_velocity_real_space_with_transform,
    :compute_loop_overlap!,
    :compute_optical_momentum_overlap!,
    :derive_axial_and_symmetric_derivative_overlaps,
    :hermitianize_real_space_pairs,
    :input_real_space_replica_map,
    :input_real_space_support_definition,
    :matrix_element_axis_required,
    :matrix_element_pair_required,
    :materialize_replica_component,
    :materialize_replica_components,
    :reuse_completed_mixed_blocks!,
    :minimum_distance_real_space_replica_map,
    :mp_residue_grid,
    :projector_block_velocity,
    :projector_block_curvature,
    :real_space_replica_map_from_wsvec,
    :require_matrix_element_axes,
    :require_matrix_element_pairs,
    :extend_matrix_element_directions,
    :transform_pair_wigner_seitz_spin_q_to_r,
    :unit_degeneracy_roundtrip_error,
    :wannier_centers_fractional,
    :wannier_q_to_pair_wigner_seitz,
))

# Detect qualified or explicitly imported MatrixElements private names in one source string.
function matrix_elements_private_references(source::AbstractString)
    references = String[]
    for match in
        eachmatch(r"\b(?:WannierNLQG\.)?MatrixElements\s*\.\s*(_[A-Za-z][A-Za-z0-9_!]*)", source)
        push!(references, match.captures[1])
    end
    import_pattern =
        r"(?ms)^\s*(?:using|import)\s+(?:WannierNLQG\.|\.\.)MatrixElements\s*:\s*(.*?)(?=^\S|\z)"
    for import_match in eachmatch(import_pattern, source)
        for name in eachmatch(r"\b_[A-Za-z][A-Za-z0-9_!]*\b", import_match.captures[1])
            push!(references, name.match)
        end
    end
    return sort!(unique!(references))
end

# Return the activated implementation module for internal adapter characterization tests.
function symmetrization_extension()
    extension, _ = WannierNLQG.Symmetrization._load_symmetrization_extension!()
    return extension
end

# Return the Wannierization-owned implementation for exact uIu characterization.
function exact_wannierization_extension()
    extension, _ = WannierNLQG.Wannierization._load_wannierization_extension!()
    return extension.OperatorExport
end

function identity_symmetry_plan(; antiunitary = false)
    identity_rotation = Matrix{Int}(I, 3, 3)
    operations = [
        WannierNLQG.SymmetryFoundation.SymmetryOperation(
            identity_rotation,
            zeros(3),
            Matrix{Float64}(I, 3, 3),
            false,
        ),
    ]
    antiunitary && push!(
        operations,
        WannierNLQG.SymmetryFoundation.SymmetryOperation(
            identity_rotation,
            zeros(3),
            Matrix{Float64}(I, 3, 3),
            true,
        ),
    )
    representations = ones(ComplexF64, 1, 1, length(operations))
    shifts = zeros(Int, 3, 1, length(operations))
    return WannierNLQG.SymmetryFoundation.WannierSymmetryPlan(operations, representations, shifts)
end

function symmetry_write_fortran_record(io, values)
    bytes =
        values isa AbstractString ? Vector{UInt8}(codeunits(values)) :
        collect(reinterpret(UInt8, vec(values)))
    marker = UInt32(length(bytes))
    write(io, marker)
    write(io, bytes)
    write(io, marker)
    return nothing
end

function symmetry_replace_manifest(manifest; replacements...)
    fields = fieldnames(typeof(manifest))
    values = map(fields) do field
        haskey(replacements, field) ? replacements[field] : getfield(manifest, field)
    end
    return typeof(manifest)(values...)
end

@testset "named project ports retain exact callable identity" begin
    extension = symmetrization_extension()
    @test extension.validate_scientific_source_state ===
          WannierNLQG.IO.validate_scientific_source_state
    @test extension.projection_basis_input_values ===
          WannierNLQG.WannierProjection.projection_basis_input_values
end

@testset "MatrixElements Symmetrization integration boundary" begin
    matrix_elements = WannierNLQG.MatrixElements
    @test matrix_elements.mark_response_degeneracy_groups! ===
          matrix_elements._mark_response_degeneracy_groups!
    @test Set(matrix_elements.MATRIX_ELEMENTS_INTEGRATION_API) ==
          EXPECTED_MATRIX_ELEMENTS_INTEGRATION_API
    for name in matrix_elements.MATRIX_ELEMENTS_INTEGRATION_API
        @test isdefined(matrix_elements, name)
        @test !startswith(String(name), "_")
        @test name ∉ names(matrix_elements; all = false, imported = false)
    end
    @test Set(matrix_elements.MATRIX_ELEMENTS_TEST_API) == Set((:_axis_channel,))
    @test isempty(
        intersect(
            Set(matrix_elements.MATRIX_ELEMENTS_INTEGRATION_API),
            Set(matrix_elements.MATRIX_ELEMENTS_TEST_API),
        ),
    )
    for name in matrix_elements.MATRIX_ELEMENTS_TEST_API
        @test isdefined(matrix_elements, name)
        @test startswith(String(name), "_")
    end

    consumer_roots = (
        joinpath(@__DIR__, "..", "ext", "WannierNLQGSymmetrizationExt"),
        joinpath(@__DIR__, "..", "ext", "WannierNLQGWannierizationExt"),
        joinpath(@__DIR__, "..", "src", "Runtime"),
        joinpath(@__DIR__, "..", "lib", "WannierNLQGResponses", "src", "Runtime"),
    )
    for consumer_root in consumer_roots
        for (root, _, files) in walkdir(consumer_root), filename in sort(files)
            endswith(filename, ".jl") || continue
            path = joinpath(root, filename)
            @test isempty(matrix_elements_private_references(read(path, String)))
        end
    end
    @test matrix_elements_private_references(
        "value = WannierNLQG.MatrixElements._hidden_transform(input)\n",
    ) == ["_hidden_transform"]
    @test matrix_elements_private_references(
        "import WannierNLQG.MatrixElements: allowed_port, _hidden_transform\n",
    ) == ["_hidden_transform"]
    @test matrix_elements_private_references(
        "import ..MatrixElements: allowed_port, _hidden_transform\n",
    ) == ["_hidden_transform"]
end

@testset "typed operator validation summary" begin
    validation = Dict(
        SymmetryModule.REAL_SPACE_HAMILTONIAN =>
            (covariance_error = 1.25e-12, idempotence_error = 2.5e-13),
    )
    result = SymmetryModule.SymmetrizationResult(
        "out_tb.dat",
        "operators.h5",
        "report.json",
        :hamiltonian,
        [SymmetryModule.REAL_SPACE_HAMILTONIAN],
        validation,
    )
    @test fieldtype(SymmetryModule.SymmetrizationResult, :validation) ==
          Dict{SymmetryModule.RealSpaceOperatorKind, SymmetryModule.OperatorValidationSummary}
    @test result.validation[SymmetryModule.REAL_SPACE_HAMILTONIAN].covariance_error == 1.25e-12
    json_validation = symmetrization_extension()._json_validation(result.validation)
    restored = JSON3.read(JSON3.write(json_validation))
    @test restored.hamiltonian.covariance_error == 1.25e-12
    @test restored.hamiltonian.idempotence_error == 2.5e-13
    mktempdir() do directory
        config = SymmetryModule.SymmetrizationConfig(
            win_file = "unused.win",
            tb_file = "unused.dat",
            output_tb_file = "unused-output.dat",
            output_real_space_operator_bundle_file = "unused.h5",
        )
        report = joinpath(directory, "report.json")
        symmetrization_extension()._write_symmetrization_report(
            config,
            report,
            Dict("validation" => json_validation),
        )
        report_payload = JSON3.read(read(report, String))
        @test report_payload.schema_version == "1.0"
        @test report_payload.validation.hamiltonian.covariance_error == 1.25e-12
    end
end

@testset "real-space symmetry projection" begin
    r_origin = zeros(Int, 3, 1)
    complex_scalar = reshape(ComplexF64[2.0 + 3.0im], 1, 1, 1)
    time_even = SymmetryModule.RealSpaceOperator(
        SymmetryModule.RealSpaceOperatorSymmetrySpec(
            SymmetryModule.REAL_SPACE_HAMILTONIAN,
            0,
            1,
            1,
        ),
        r_origin,
        complex_scalar,
    )
    grey_plan = identity_symmetry_plan(; antiunitary = true)
    projected_even =
        WannierNLQG.SymmetryFoundation.symmetrize_real_space_operator(time_even, grey_plan)
    @test projected_even.operator.data[1, 1, 1] == 2.0 + 0.0im
    @test WannierNLQG.SymmetryFoundation.maximum_real_space_covariance_error(
        projected_even.operator,
        grey_plan,
    ) == 0.0
    repeated_even = WannierNLQG.SymmetryFoundation.symmetrize_real_space_operator(
        projected_even.operator,
        grey_plan,
    )
    @test repeated_even.operator.r_vectors == projected_even.operator.r_vectors
    @test repeated_even.operator.data == projected_even.operator.data
    projection_context = WannierNLQG.SymmetryFoundation.RealSpaceProjectionContext(grey_plan)
    @test length(projection_context.representation_support) == 2
    context_result =
        WannierNLQG.SymmetryFoundation.symmetrize_real_space_operator(time_even, projection_context)
    @test context_result.operator.data == projected_even.operator.data
    @test WannierNLQG.SymmetryFoundation.maximum_real_space_covariance_error(
        context_result.operator,
        projection_context,
    ) == 0.0

    time_odd = SymmetryModule.RealSpaceOperator(
        SymmetryModule.RealSpaceOperatorSymmetrySpec(SymmetryModule.REAL_SPACE_SPIN, 0, 1, -1),
        r_origin,
        complex_scalar,
    )
    projected_odd =
        WannierNLQG.SymmetryFoundation.symmetrize_real_space_operator(time_odd, grey_plan)
    @test projected_odd.operator.data[1, 1, 1] == 0.0 + 3.0im

    inversion = WannierNLQG.SymmetryFoundation.SymmetryOperation(
        -Matrix{Int}(I, 3, 3),
        zeros(3),
        -Matrix{Float64}(I, 3, 3),
        false,
    )
    identity = WannierNLQG.SymmetryFoundation.SymmetryOperation(
        Matrix{Int}(I, 3, 3),
        zeros(3),
        Matrix{Float64}(I, 3, 3),
        false,
    )
    inversion_plan = WannierNLQG.SymmetryFoundation.WannierSymmetryPlan(
        [identity, inversion],
        ones(ComplexF64, 1, 1, 2),
        zeros(Int, 3, 1, 2),
    )
    one_sided = SymmetryModule.RealSpaceOperator(
        SymmetryModule.RealSpaceOperatorSymmetrySpec(
            SymmetryModule.REAL_SPACE_HAMILTONIAN,
            0,
            1,
            1,
        ),
        reshape(Int[1, 0, 0], 3, 1),
        reshape(ComplexF64[4.0], 1, 1, 1),
    )
    inversion_result =
        WannierNLQG.SymmetryFoundation.symmetrize_real_space_operator(one_sided, inversion_plan)
    @test Set(
        Tuple(inversion_result.operator.r_vectors[:, index]) for
        index in axes(inversion_result.operator.r_vectors, 2)
    ) == Set([(1, 0, 0), (-1, 0, 0)])
    @test all(==(2.0 + 0.0im), inversion_result.operator.data)
    @test WannierNLQG.SymmetryFoundation.maximum_real_space_covariance_error(
        inversion_result.operator,
        inversion_plan,
    ) == 0.0
end

@testset "pair-dependent Wannier WS transform plan reuse" begin
    chk = WannierNLQG.IO.WannierCHK(
        1,
        1,
        1,
        (1, 1, 1),
        zeros(1, 3),
        Matrix{Float64}(I, 3, 3),
        2.0pi * Matrix{Float64}(I, 3, 3),
        zeros(1, 3),
        ones(ComplexF64, 1, 1, 1),
    )
    target_r_vectors = zeros(Int, 3, 1)
    transform_plan = WannierNLQG.MatrixElements.WannierPairWignerSeitzTransformPlan(
        chk,
        target_r_vectors;
        wigner_seitz_tolerance = 1.0e-5,
        search_size = 1,
    )
    vector_values = reshape(ComplexF64[1, 2, 3], 1, 1, 3, 1)
    tensor_values = reshape(ComplexF64.(1:9), 1, 1, 3, 3, 1)
    vector_output = WannierNLQG.MatrixElements.wannier_q_to_pair_wigner_seitz(
        vector_values,
        chk,
        transform_plan;
        support_tolerance = 0.0,
        label = "vector",
    )
    tensor_output = WannierNLQG.MatrixElements.wannier_q_to_pair_wigner_seitz(
        tensor_values,
        chk,
        transform_plan;
        support_tolerance = 0.0,
        label = "tensor",
    )
    @test vector_output == vector_values
    @test tensor_output == tensor_values
    @test transform_plan.wigner_seitz_images[1, 1, 1] == [(0, 0, 0)]
    @test transform_plan.retained_target_indices[1, 1, 1] == [1]
end

@testset "Wannier get_FF_R uIu construction oracle" begin
    wannierization_extension = exact_wannierization_extension()
    chk = WannierNLQG.IO.WannierCHK(
        2,
        2,
        1,
        (1, 1, 1),
        zeros(1, 3),
        Matrix{Float64}(I, 3, 3),
        2.0pi * Matrix{Float64}(I, 3, 3),
        zeros(2, 3),
        reshape(Matrix{ComplexF64}(I, 2, 2), 2, 2, 1),
    )
    weights = [0.75, 1.25]
    displacements = [1.0 0.0 0.0; 0.0 -2.0 0.5]
    stencil = WannierNLQG.MatrixElements.FiniteDifferenceStencil(
        weights,
        round.(Int, displacements),
        displacements,
        ones(Int, 2, 1),
        zeros(Int, 3, 2, 1),
        reshape([1, 2], 2, 1),
    )
    direct = Dict{Tuple{Int, Int}, Matrix{ComplexF64}}(
        (1, 1) => ComplexF64[1.0 0.3-0.1im; 0.3+0.1im 0.7],
        (2, 2) => ComplexF64[0.8 -0.4+0.05im; -0.4-0.05im 1.2],
    )
    direct[(1, 2)] = ComplexF64[0.2+0.3im -0.7+0.1im; 0.4-0.2im 0.6+0.05im]
    direct[(2, 1)] = direct[(1, 2)]'
    mktempdir() do directory
        path = joinpath(directory, "get-FF-R-oracle.uIu")
        open(path, "w") do io
            symmetry_write_fortran_record(io, rpad("get_FF_R oracle", 60))
            symmetry_write_fortran_record(io, Int32[2, 1, 2])
            for second in 1:2, first in 1:2
                # The standard file stores the pre-get_FF_R-transpose matrix.
                symmetry_write_fortran_record(io, transpose(direct[(second, first)]))
            end
        end
        actual = wannierization_extension._construct_full_uiu_derivative_overlap_tensor_q(
            chk,
            stencil,
            chk.wannier_centers_cart,
            path,
        )
        expected = zeros(ComplexF64, 2, 2, 3, 3, 1)
        for second in 1:2, first in 1:2, beta in 1:3, alpha in 1:beta
            expected[:, :, alpha, beta, 1] .+=
                weights[first] *
                weights[second] *
                displacements[first, alpha] *
                displacements[second, beta] .* direct[(second, first)]
        end
        for beta in 1:3, alpha in 1:beta
            expected[:, :, beta, alpha, 1] .= copy(adjoint(expected[:, :, alpha, beta, 1]))
        end
        @test actual ≈ expected atol = 1.0e-14 rtol = 1.0e-14
        for alpha in 1:3, beta in 1:3
            @test actual[:, :, alpha, beta, 1]' ≈ actual[:, :, beta, alpha, 1] atol = 1.0e-14 rtol =
                1.0e-14
        end
    end
end

@testset "pair-dependent spin WS image assignment" begin
    kpoints = [0.0 0.0 0.0; 0.5 0.0 0.0]
    centers = [0.0 0.0 0.0; 0.4 0.0 0.0]
    v_matrix = zeros(ComplexF64, 2, 2, 2)
    for kpoint in 1:2
        v_matrix[:, :, kpoint] .= Matrix{ComplexF64}(I, 2, 2)
    end
    chk = WannierNLQG.IO.WannierCHK(
        2,
        2,
        2,
        (2, 1, 1),
        kpoints,
        Matrix{Float64}(I, 3, 3),
        2.0pi * Matrix{Float64}(I, 3, 3),
        centers,
        v_matrix,
    )
    target_r_vectors = [
        -1 0 1
        0 0 0
        0 0 0
    ]
    plan = WannierNLQG.MatrixElements.WannierPairWignerSeitzTransformPlan(
        chk,
        target_r_vectors;
        wigner_seitz_tolerance = 1.0e-5,
        search_size = 1,
    )
    @test plan.wigner_seitz_images[1, 2, 2] == [(-1, 0, 0)]
    @test plan.wigner_seitz_images[2, 1, 2] == [(1, 0, 0)]
    @test plan.wigner_seitz_images[1, 1, 2] == [(-1, 0, 0), (1, 0, 0)]

    spin_q = zeros(ComplexF64, 2, 2, 3, 2)
    spin_q[1, 2, 1, :] .= (1.0, -1.0)
    spin_q[2, 1, 1, :] .= (2.0, -2.0)
    spin_q[1, 1, 1, :] .= (3.0, -3.0)
    transform =
        WannierNLQG.MatrixElements.PairWignerSeitzSpinQToRTransform(chk, plan, 0.0, 1.0e-12, true)
    spin_result =
        WannierNLQG.MatrixElements.transform_pair_wigner_seitz_spin_q_to_r(transform, spin_q, "SS")
    spin_r = spin_result.real_space_values
    @test spin_r[1, 2, 1, :] ≈ ComplexF64[1.0, 0.0, 0.0] atol = 1.0e-15
    @test spin_r[2, 1, 1, :] ≈ ComplexF64[0.0, 0.0, 2.0] atol = 1.0e-15
    @test spin_r[1, 1, 1, :] ≈ ComplexF64[1.5, 0.0, 1.5] atol = 1.0e-15
    @test sum(spin_r[1, 1, 1, :]) ≈ 3.0 + 0.0im atol = 1.0e-15
    @test spin_result.diagnostics.max_roundtrip_error <= 1.0e-12

    tensor_q = zeros(ComplexF64, 2, 2, 3, 3, 2)
    tensor_q[1, 2, 2, 3, :] .= (4.0, -4.0)
    tensor_result = WannierNLQG.MatrixElements.transform_pair_wigner_seitz_spin_q_to_r(
        transform,
        tensor_q,
        "SR",
    )
    @test tensor_result.real_space_values[1, 2, 2, 3, :] ≈ ComplexF64[4.0, 0.0, 0.0] atol = 1.0e-15
    @test tensor_result.diagnostics.max_roundtrip_error <= 1.0e-12

    missing_plan = WannierNLQG.MatrixElements.WannierPairWignerSeitzTransformPlan(
        chk,
        zeros(Int, 3, 1);
        wigner_seitz_tolerance = 1.0e-5,
        search_size = 1,
    )
    @test_throws ArgumentError WannierNLQG.MatrixElements.wannier_q_to_pair_wigner_seitz(
        spin_q,
        chk,
        missing_plan;
        support_tolerance = 0.0,
        label = "SS",
    )
end

@testset "nonsymmorphic Wannier translation mapping" begin
    identity = WannierNLQG.SymmetryFoundation.SymmetryOperation(
        Matrix{Int}(I, 3, 3),
        zeros(3),
        Matrix{Float64}(I, 3, 3),
        false,
    )
    half_translation = WannierNLQG.SymmetryFoundation.SymmetryOperation(
        Matrix{Int}(I, 3, 3),
        [0.5, 0.0, 0.0],
        Matrix{Float64}(I, 3, 3),
        false,
    )
    representations = zeros(ComplexF64, 2, 2, 2)
    representations[:, :, 1] .= Matrix{ComplexF64}(I, 2, 2)
    representations[:, :, 2] .= ComplexF64[0 1; 1 0]
    shifts = zeros(Int, 3, 2, 2)
    shifts[1, 2, 2] = 1
    plan = WannierNLQG.SymmetryFoundation.WannierSymmetryPlan(
        [identity, half_translation],
        representations,
        shifts,
    )
    values = zeros(ComplexF64, 2, 2, 1)
    values[1, 2, 1] = 1.0
    input = SymmetryModule.RealSpaceOperator(
        SymmetryModule.RealSpaceOperatorSymmetrySpec(
            SymmetryModule.REAL_SPACE_HAMILTONIAN,
            0,
            1,
            1,
        ),
        zeros(Int, 3, 1),
        values,
    )
    result = WannierNLQG.SymmetryFoundation.symmetrize_real_space_operator(input, plan)
    @test WannierNLQG.SymmetryFoundation.maximum_real_space_covariance_error(
        result.operator,
        plan,
    ) <= 1.0e-14
    @test size(result.generated_r_vectors, 2) > 0
end

@testset "Wannier center-major multi-set projection ordering" begin
    input = WannierNLQG.WannierProjection.WannierWinData(
        "synthetic.win",
        16,
        16,
        true,
        (1, 1, 1),
        Matrix{Float64}(I, 3, 3),
        ["X", "X"],
        [0.25 0.75; 0.0 0.5; 0.0 0.0],
        ["X:l=0;l=1"],
    )
    basis = WannierNLQG.WannierProjection.build_wannier_projection_basis(input)
    @test length(basis.blocks) == 2
    @test basis.blocks[1].orbital_set == "s"
    @test basis.blocks[1].indices == [1 9; 2 10]
    @test basis.blocks[2].orbital_set == "p"
    @test basis.blocks[2].indices == [3 11; 4 12; 5 13; 6 14; 7 15; 8 16]
    @test sort(reduce(vcat, vec(block.indices) for block in basis.blocks)) == collect(1:16)

    structure = WannierNLQG.SymmetryFoundation.CrystalStructure(
        Matrix{Float64}(I, 3, 3),
        ["X", "X"],
        input.positions_fractional,
    )
    spec = WannierNLQG.WannierProjection.ProjectionSpec(; selector = "X", orbital_sets = ("s", "p"))
    public_basis = WannierNLQG.WannierProjection.WannierProjectionBasis(
        [spec];
        structure,
        spinor = true,
        num_wannier = 16,
    )
    @test public_basis.radial_transform.method == :gauss_laguerre_high_precision
    @test public_basis.radial_transform.gauss_laguerre_order == 64
    @test getfield.(public_basis.blocks, :orbital_set) == getfield.(basis.blocks, :orbital_set)
    @test getfield.(public_basis.blocks, :indices) == getfield.(basis.blocks, :indices)
    @test getfield.(public_basis.blocks, :positions_fractional) ==
          getfield.(basis.blocks, :positions_fractional)
    @test getfield.(public_basis.blocks, :local_bases) == getfield.(basis.blocks, :local_bases)
    test_momentum = [1.0, 2.0, 0.5]
    compatibility_transform =
        WannierNLQG.WannierProjection.ProjectionRadialTransformConfig(; method = :mixed_grid_cubic)
    @test WannierNLQG.WannierProjection.projection_orbital_values(
        basis.blocks[1],
        test_momentum;
        radial_transform = compatibility_transform,
    ) ≈ ComplexF64[0.8945817582555411] atol = 5.0e-14 rtol = 0.0
    @test WannierNLQG.WannierProjection.projection_orbital_values(
        basis.blocks[2],
        test_momentum;
        radial_transform = compatibility_transform,
    ) ≈ ComplexF64[-0.4099697643513522im, -0.8199395287027045im, -1.6398790574054087im] atol =
        5.0e-14 rtol = 0.0
    high_precision_transform = WannierNLQG.WannierProjection.ProjectionRadialTransformConfig(;
        method = :gauss_laguerre_high_precision,
        gauss_laguerre_order = 64,
    )
    compatibility_basis = WannierNLQG.WannierProjection.WannierProjectionBasis(
        [spec];
        structure,
        spinor = true,
        num_wannier = 16,
        radial_transform = compatibility_transform,
    )
    high_precision_s = only(
        WannierNLQG.WannierProjection.projection_orbital_values(
            public_basis.blocks[1],
            test_momentum;
            radial_transform = high_precision_transform,
        ),
    )
    bohr_radius = 0.529177210903
    scaled_momentum = norm(test_momentum) * bohr_radius
    analytic_s = 4.0pi * bohr_radius^(3 / 2) * 4.0 / (1.0 + scaled_momentum^2)^2 / (2.0 * sqrt(pi))
    @test high_precision_s ≈ analytic_s atol = 2.0e-13 rtol = 0.0
    @test abs(high_precision_s - 0.8945817582555411) > 5.0e-8
    @test WannierNLQG.Wannierization._projection_basis_definition(public_basis) !=
          WannierNLQG.Wannierization._projection_basis_definition(compatibility_basis)
    @test_throws ArgumentError WannierNLQG.WannierProjection.ProjectionRadialTransformConfig(;
        method = :bad,
    )
    @test_throws ArgumentError WannierNLQG.WannierProjection.ProjectionRadialTransformConfig(;
        method = :gauss_laguerre_high_precision,
        gauss_laguerre_order = 4,
    )

    rotated = [0.0 -1.0 0.0; 1.0 0.0 0.0; 0.0 0.0 1.0]
    local_bases = cat(Matrix{Float64}(I, 3, 3), rotated; dims = 3)
    explicit_indices = reshape(reverse(1:16), 8, 2)
    explicit = WannierNLQG.WannierProjection.ProjectionSpec(;
        selector = "manual",
        orbital_sets = ("s", "p"),
        positions = input.positions_fractional,
        local_bases,
        indices = explicit_indices,
    )
    explicit_basis = WannierNLQG.WannierProjection.WannierProjectionBasis(
        [explicit];
        spinor = true,
        num_wannier = 16,
    )
    @test reduce(vcat, (block.indices for block in explicit_basis.blocks)) == explicit_indices
    @test explicit_basis.blocks[1].local_bases == local_bases
    @test_throws ArgumentError WannierNLQG.WannierProjection.WannierProjectionBasis(
        [spec];
        spinor = true,
    )
    bad_indices = copy(explicit_indices)
    bad_indices[1] = bad_indices[2]
    @test_throws ArgumentError WannierNLQG.WannierProjection.WannierProjectionBasis(
        [
            WannierNLQG.WannierProjection.ProjectionSpec(;
                selector = "manual",
                orbital_sets = ("s", "p"),
                positions = input.positions_fractional,
                indices = bad_indices,
            ),
        ];
        spinor = true,
        num_wannier = 16,
    )
end

@testset "magnetic providers ignore QE K_POINTS" begin
    extension = symmetrization_extension()
    input = WannierNLQG.WannierProjection.WannierWinData(
        "synthetic.win",
        2,
        2,
        false,
        (2, 2, 1),
        Matrix{Float64}(I, 3, 3),
        ["X", "Y"],
        [0.0 0.5; 0.0 0.0; 0.0 0.0],
        ["X:s", "Y:s"],
    )
    mktempdir() do directory
        qe_prefix = """
        &SYSTEM
          noncolin = .false.,
          starting_magnetization(1) = 1.0,
          starting_magnetization(2) = 0.0,
        /
        ATOMIC_SPECIES
        X 1.0 X.upf
        Y 2.0 Y.upf
        ATOMIC_POSITIONS {crystal}
        X 0.0 0.0 0.0
        Y 0.5 0.0 0.0
        """
        qe_first = joinpath(directory, "first.in")
        qe_second = joinpath(directory, "second.in")
        write(qe_first, qe_prefix * "K_POINTS automatic\n2 2 1 0 0 0\n")
        write(qe_second, qe_prefix * "K_POINTS automatic\n17 19 1 1 1 0\n")
        first_moments = extension.read_qe_magnetic_moments(
            qe_first,
            input;
            collinear_axis_cartesian = [1.0, 0.0, 0.0],
        )
        second_moments = extension.read_qe_magnetic_moments(
            qe_second,
            input;
            collinear_axis_cartesian = [1.0, 0.0, 0.0],
        )
        @test first_moments == second_moments == [1.0 0.0; 0.0 0.0; 0.0 0.0]

        incar = joinpath(directory, "INCAR")
        write(incar, "LNONCOLLINEAR = T\nLSORBIT = T\nSAXIS = 1 0 0\nMAGMOM = 2*0 1 3*0\n")
        vasp_moments = extension.read_vasp_magnetic_moments(incar, input)
        config_moments = extension.read_config_magnetic_moments([1.0 0.0; 0.0 0.0; 0.0 0.0], input)
        @test vasp_moments ≈ config_moments atol = 1.0e-14
        @test_throws ArgumentError extension.read_qe_magnetic_moments(qe_first, input)
    end
end

@testset "QE K_POINTS do not change symmetrized TB bytes" begin
    mktempdir() do directory
        win_path = joinpath(directory, "model.win")
        write(
            win_path,
            """
            num_wann = 1
            mp_grid = 2 2 1
            begin unit_cell_cart
            1.0 0.0 0.0
            0.2 1.3 0.0
            0.1 0.3 1.7
            end unit_cell_cart
            begin atoms_frac
            X 0.0 0.0 0.0
            end atoms_frac
            begin projections
            X:s
            end projections
            """,
        )
        model = SymmetryCore.TightBindingModel(
            [1.0 0.0 0.0; 0.2 1.3 0.0; 0.1 0.3 1.7],
            1,
            1,
            [1],
            zeros(Int, 3, 1),
            reshape(ComplexF64[1.25], 1, 1, 1),
            zeros(ComplexF64, 1, 1, 3, 1),
        )
        tb_path = joinpath(directory, "model_tb.dat")
        WannierNLQG.IO.write_wannier_tb(tb_path, model)
        qe_prefix = """
        &SYSTEM
          noncolin = .false.,
          starting_magnetization(1) = 1.0,
        /
        ATOMIC_SPECIES
        X 1.0 X.upf
        ATOMIC_POSITIONS {crystal}
        X 0.0 0.0 0.0
        """
        for (label, mesh) in (("first", "2 2 1 0 0 0"), ("second", "17 19 1 1 1 0"))
            output_directory = joinpath(directory, label)
            mkpath(output_directory)
            qe_path = joinpath(directory, "$(label).in")
            write(qe_path, qe_prefix * "K_POINTS automatic\n$(mesh)\n")
            config = SymmetryModule.SymmetrizationConfig(
                win_file = win_path,
                tb_file = tb_path,
                magnetic = SymmetryModule.MagneticMomentConfig(
                    source = :qe,
                    file = qe_path,
                    collinear_axis_cartesian = (0.0, 0.0, 1.0),
                ),
                include_time_reversal = false,
                output_tb_file = joinpath(output_directory, "symmetrized_tb.dat"),
                output_real_space_operator_bundle_file = joinpath(
                    output_directory,
                    "wannierNLQG_tb.h5",
                ),
            )
            SymmetryModule.symmetrize_wannier_operators(config)
        end
        @test read(joinpath(directory, "first", "symmetrized_tb.dat")) ==
              read(joinpath(directory, "second", "symmetrized_tb.dat"))
    end
end

@testset "WIN mesh authority and legacy SCF rejection" begin
    mktempdir() do directory
        win_path = joinpath(directory, "model.win")
        write(
            win_path,
            """
            num_wann = 1
            mp_grid = 2 2 2
            begin unit_cell_cart
            1 0 0
            0 1 0
            0 0 1
            end unit_cell_cart
            begin atoms_frac
            X 0 0 0
            end atoms_frac
            begin projections
            X:s
            end projections
            begin kpoints
            0.123 0.234 0.345
            end kpoints
            """,
        )
        config = SymmetryModule.MeshScreenConfig(
            win_file = win_path,
            include_time_reversal = false,
            density_target = 2.0,
            search_radius = 1,
        )
        result = SymmetryModule.screen_wannier_mesh(config)
        @test result.original_mp_grid == (2, 2, 2)
        @test result.original_grid_is_symmetry_closed
        @test result.recommended_grid == (1, 1, 1)
        @test result.selected_operation_count == length(result.operation_indices)
        @test !hasmethod(SymmetryModule.screen_wannier_mesh, Tuple{String})
        @test_throws MethodError SymmetryModule.screen_wannier_mesh("legacy.toml")
    end
end

@testset "v2 input-driven symmetrization preflight" begin
    extension = symmetrization_extension()
    @test_throws MethodError SymmetryModule.symmetrize_wannier_operators("legacy.toml")
    @test !hasfield(SymmetryModule.SymmetrizationConfig, :operators_to_symmetrize)
    @test !hasfield(SymmetryModule.SymmetrizationConfig, :output_spin_cache_file)
    @test !hasfield(SymmetryModule.SymmetrizationConfig, :output_spin_velocity_cache_file)

    mktempdir() do directory
        input_paths = Dict(
            name => joinpath(directory, "input.$(name)") for
            name in ("win", "tb", "chk", "eig", "mmn", "spn")
        )
        for path in values(input_paths)
            write(path, "fixture")
        end
        function validation_config(; kwargs...)
            output_directory = joinpath(directory, string(gensym(:profile)))
            defaults = (
                win_file = input_paths["win"],
                tb_file = input_paths["tb"],
                output_tb_file = joinpath(output_directory, "symmetrized_tb.dat"),
                output_real_space_operator_bundle_file = joinpath(
                    output_directory,
                    "wannierNLQG_tb.h5",
                ),
            )
            return SymmetryModule.SymmetrizationConfig(; merge(defaults, (; kwargs...))...)
        end

        base = extension._validate_symmetrization_config(validation_config())
        @test base.families.profile == :hamiltonian_position
        @test base.families.selected_operator_kinds ==
              collect(WannierNLQG.IO.OPERATOR_PROFILE_INVENTORIES[:hamiltonian_position])
        spin = extension._validate_symmetrization_config(
            validation_config(chk_file = input_paths["chk"], spn_file = input_paths["spn"]),
        )
        @test spin.families.profile == :hamiltonian_position_spin
        derivative = extension._validate_symmetrization_config(
            validation_config(
                chk_file = input_paths["chk"],
                eig_file = input_paths["eig"],
                mmn_file = input_paths["mmn"],
            ),
        )
        @test derivative.families.profile == :derivative
        full_error = try
            extension._validate_symmetrization_config(
                validation_config(
                    chk_file = input_paths["chk"],
                    eig_file = input_paths["eig"],
                    mmn_file = input_paths["mmn"],
                    spn_file = input_paths["spn"],
                ),
            )
            nothing
        catch caught
            caught
        end
        @test full_error isa ArgumentError
        @test occursin("LEGACY_FULL_PROFILE_REMOVED", sprint(showerror, full_error))

        @test_throws ArgumentError extension._configured_operator_families(
            validation_config(chk_file = input_paths["chk"]),
        )
        @test_throws ArgumentError extension._configured_operator_families(
            validation_config(eig_file = input_paths["eig"]),
        )
        @test_throws ArgumentError extension._configured_operator_families(
            validation_config(chk_file = input_paths["chk"], eig_file = input_paths["eig"]),
        )
        @test_throws ArgumentError extension._configured_operator_families(
            validation_config(spn_file = input_paths["spn"]),
        )
        @test_throws ArgumentError extension._validate_symmetrization_config(
            validation_config(symmetry_tolerance = 0.0),
        )
        @test_throws ArgumentError extension._validate_symmetrization_config(
            validation_config(wannier_center_policy = :unsupported),
        )
        @test_throws ArgumentError extension._validate_symmetrization_config(
            validation_config(wannier_center_tolerance = 0.0),
        )
        @test_throws ArgumentError extension._validate_symmetrization_config(
            validation_config(real_space_replica_policy = :unsupported),
        )
        missing = validation_config(tb_file = joinpath(directory, "absent_tb.dat"))
        @test_throws ArgumentError extension._validate_symmetrization_config(missing)
    end
end

@testset "task TOML parser is centralized in IO" begin
    package_root = normpath(joinpath(@__DIR__, ".."))
    project_text = read(joinpath(package_root, "Project.toml"), String)
    @test occursin(r"(?m)^TOML\s*=\s*\"fa267f1f-6049-4f14-aa54-33bafae1ed76\"$", project_text)
    for directory in ("src", "ext", "lib")
        for (root, _, files) in walkdir(joinpath(package_root, directory))
            for file in files
                endswith(file, ".jl") || continue
                source = read(joinpath(root, file), String)
                @test !occursin("TOML.parsefile", source)
                if normpath(joinpath(root, file)) ==
                   joinpath(package_root, "lib", "WannierNLQGBase", "src", "IO", "IO.jl")
                    @test occursin(r"(?m)^using TOML$", source)
                else
                    @test !occursin(r"(?m)^using TOML$", source)
                end
            end
        end
    end
    example_files = sort(
        filter(
            name -> endswith(name, ".jl"),
            readdir(joinpath(package_root, "examples", "symmetrization")),
        ),
    )
    @test example_files == [
        "SymmetrizationExampleSupport.jl",
        "mesh.jl",
        "run_all.jl",
        "symmetrize_combined.jl",
        "symmetrize_derivatives.jl",
        "symmetrize_spin_only.jl",
        "symmetrize_spin_velocity.jl",
        "symmetrize_tb.jl",
    ]
end

@testset "real-space operator HDF5 round-trip" begin
    r_vectors = [0 1; 0 0; 0 0]
    hamiltonian = reshape(ComplexF64.(1:8), 2, 2, 2)
    position = reshape(ComplexF64.(1:24), 2, 2, 3, 2)
    operators = Dict{SymmetryModule.RealSpaceOperatorKind, SymmetryModule.RealSpaceOperator}(
        SymmetryModule.REAL_SPACE_HAMILTONIAN => SymmetryModule.RealSpaceOperator(
            SymmetryModule.RealSpaceOperatorSymmetrySpec(
                SymmetryModule.REAL_SPACE_HAMILTONIAN,
                0,
                1,
                1,
            ),
            r_vectors,
            hamiltonian,
        ),
        SymmetryModule.REAL_SPACE_POSITION => SymmetryModule.RealSpaceOperator(
            SymmetryModule.RealSpaceOperatorSymmetrySpec(
                SymmetryModule.REAL_SPACE_POSITION,
                1,
                -1,
                1,
            ),
            r_vectors,
            position,
        ),
    )
    mktempdir() do directory
        path = joinpath(directory, "operators.h5")
        WannierNLQG.IO.write_real_space_operator_bundle(
            path,
            Matrix{Float64}(I, 3, 3),
            [1, 1],
            operators;
            geometry = test_operator_bundle_geometry(Matrix{Float64}(I, 3, 3), [1, 1], operators),
        )
        roundtrip = WannierNLQG.IO.read_real_space_operator_bundle(path)
        @test roundtrip.manifest.profile == :hamiltonian_position
        @test roundtrip.operators[SymmetryModule.REAL_SPACE_HAMILTONIAN].data == hamiltonian
        @test roundtrip.operators[SymmetryModule.REAL_SPACE_POSITION].data == position

        # The current mathematical format retains the tensor and its algorithm
        # definition; an obsolete content digest is neither persisted nor a gate.
        tensor_kind = SymmetryModule.REAL_SPACE_DERIVATIVE_OVERLAP_TENSOR
        tensor = reshape(ComplexF64.(1:72), 2, 2, 3, 3, 2)
        full_operators = copy(operators)
        full_operators[tensor_kind] = SymmetryModule.RealSpaceOperator(
            SymmetryModule.RealSpaceOperatorSymmetrySpec(tensor_kind, 2, 1, 1),
            r_vectors,
            tensor,
        )
        definition = Dict(
            "derivative_overlap_source" => "neighbor_pair_overlap",
            "derivative_overlap_completeness" => "full_hilbert_space",
            "derivative_overlap_algorithm_version" =>
                WannierNLQG.IO.FULL_DERIVATIVE_OVERLAP_ALGORITHM_VERSION,
        )
        exact_metadata_path = joinpath(directory, "operators-exact-uIu-definition.h5")
        WannierNLQG.IO.write_real_space_operator_bundle(
            exact_metadata_path,
            Matrix{Float64}(I, 3, 3),
            [1, 1],
            full_operators;
            provenance = definition,
            geometry = test_operator_bundle_geometry(Matrix{Float64}(I, 3, 3), [1, 1], operators),
        )
        loaded_exact = WannierNLQG.IO.read_real_space_operator_bundle(exact_metadata_path)
        exact_manifest = loaded_exact.manifest
        @test exact_manifest.schema_version == "3.0"
        @test exact_manifest.derivative_overlap_source == definition["derivative_overlap_source"]
        @test exact_manifest.derivative_overlap_completeness ==
              definition["derivative_overlap_completeness"]
        @test exact_manifest.derivative_overlap_algorithm_version ==
              definition["derivative_overlap_algorithm_version"]
        @test exact_manifest.derivative_overlap_source_sha256 === nothing
        @test loaded_exact.operators[tensor_kind].data == tensor
        @test loaded_exact.operators[SymmetryModule.REAL_SPACE_HAMILTONIAN].data == hamiltonian
        @test loaded_exact.operators[SymmetryModule.REAL_SPACE_POSITION].data == position
        HDF5.h5open(exact_metadata_path, "r") do handle
            @test !haskey(HDF5.attributes(handle), "derivative_overlap_source_sha256")
        end

        projector_cfg = WannierNLQG.Runtime.EffectiveTaskConfig(
            tasks = [("SCK", "Projector", "K-slice")],
            fourier_backend = "Direct",
            tensor_indices = (2, 1, 2),
        )
        projector_demand = WannierNLQG.Runtime.operator_demand_plan(
            WannierNLQG.Runtime.normalize_task_specs(projector_cfg),
            projector_cfg,
        )
        @test WannierNLQG.Runtime.validate_operator_demand(exact_manifest, projector_demand) ===
              exact_manifest
        # Mathematical definition errors remain rejected at their actual consumer.
        for (replacement, expected_text) in (
            (
                (; derivative_overlap_source = "unknown_source"),
                "source must be neighbor_pair_overlap",
            ),
            ((; derivative_overlap_completeness = "partial"), "not full_hilbert_space"),
            (
                (; derivative_overlap_algorithm_version = "unknown-get-FF-R"),
                "unsupported derivative-overlap algorithm",
            ),
        )
            bad_manifest = symmetry_replace_manifest(exact_manifest; replacement...)
            @test any(
                getfield(bad_manifest, key) != getfield(exact_manifest, key) for
                key in keys(replacement)
            )
            caught = try
                WannierNLQG.Runtime.validate_operator_demand(bad_manifest, projector_demand)
                nothing
            catch exception
                exception
            end
            @test caught isa ArgumentError
            @test occursin(expected_text, sprint(showerror, caught))
        end
        # Correct definitions cannot substitute for the actual missing tensor.
        incomplete = symmetry_replace_manifest(
            WannierNLQG.IO.read_real_space_operator_bundle_manifest(path);
            derivative_overlap_source = definition["derivative_overlap_source"],
            derivative_overlap_completeness = definition["derivative_overlap_completeness"],
            derivative_overlap_algorithm_version = definition["derivative_overlap_algorithm_version"],
        )
        @test tensor_kind ∉ incomplete.inventory
        caught = try
            WannierNLQG.Runtime.validate_operator_demand(incomplete, projector_demand)
            nothing
        catch exception
            exception
        end
        @test caught isa ArgumentError
        @test occursin(
            "Current task requires: derivative_overlap_tensor",
            sprint(showerror, caught),
        )
        # This is a real archived payload, not a current writer relabelled old.
        legacy_path = joinpath(@__DIR__, "fixtures", "schema_compatibility", "packed_6_3.h5")
        original_legacy_bytes = read(legacy_path)
        migration_error = try
            WannierNLQG.IO.read_real_space_operator_bundle_manifest(legacy_path)
            nothing
        catch err
            err
        end
        @test migration_error isa ArgumentError
        @test occursin("MODEL_SCHEMA_UNSUPPORTED", sprint(showerror, migration_error))
        @test read(legacy_path) == original_legacy_bytes
        @test_throws ArgumentError WannierNLQG.IO.write_real_space_operator_bundle(
            path,
            Matrix{Float64}(I, 3, 3),
            [1, 1],
            operators;
            geometry = test_operator_bundle_geometry(Matrix{Float64}(I, 3, 3), [1, 1], operators),
        )

        legacy_path = joinpath(directory, "legacy-v1.h5")
        HDF5.h5open(legacy_path, "w") do handle
            HDF5.attributes(handle)["schema"] = "wanniernlqg.real-space-operators"
            HDF5.attributes(handle)["schema_version"] = "1.0"
        end
        @test_throws ArgumentError WannierNLQG.IO.read_real_space_operator_bundle(legacy_path)
    end
end

@testset "Symmetrization production naming gate" begin
    package_root = normpath(joinpath(@__DIR__, ".."))
    roots = (
        joinpath(package_root, "src", "Symmetrization"),
        joinpath(package_root, "ext", "WannierNLQGSymmetrizationExt"),
    )
    forbidden = (
        r"\bMatrixSymmetrySpec\b",
        r"\bSymmetrizeTBConfig\b",
        r"\bSymmetrizeSpinConfig\b",
        r"\bsymmetrize_tb\b",
        r"\bsymmetrize_spin_operators\b",
        r"\bWannierInputData\b",
        r"\bread_wannier_input\b",
        r"\bOrbitalOperatorSet\b",
        r"\bconstruct_orbital_operators\b",
        r"\brequested_operators\b",
        r"\boutput_operators_hdf5_file\b",
        r"\breal_space_covariance_error\b",
        r"\b_rotate_cartesian_backwards\b",
        r"\b_backward_operator_element\b",
        r"\b_operator_element_norm\b",
        r"\b_hermitianize_standard\b",
        r"\b_apply_center_phases!\b",
        r"\b_orbital_centers_fractional\b",
        r"\b_nearest_center_images\b",
        r"\b_density_centered_mesh\b",
        r"\b_make_projection_basis\b",
        r"\b_hybrid_basis_data\b",
        r"\btargets\b",
        r"\boperation_count\b",
        r"\bsymprec\b",
        r"\b[A-Za-z0-9_]+_cart\b",
        r"\bSymWann\b",
        r"\bcollinear_axis_cart\b",
        r"\b(BB|CC|FF|OO|GG|UIU|UHU|SS|SH|SR|SHR|AA)\b",
    )
    # This exact ISO timestamp type tag belongs to Julia's Dates.DateFormat,
    # including in compiler-only declarations; SS here denotes seconds.
    # Keep every physical/API identifier and every other type tag in the audit.
    timestamp_type_tag = r"(Dates\.DateFormat\{\s*):var\"yyyy-mm-ddTHH:MM:SS\"(?=\s*,)"
    audit_type_tags(source) = replace(source, timestamp_type_tag => s"\1:iso8601_timestamp")
    physical_short_names = r"\b(BB|CC|FF|OO|GG|UIU|UHU|SS|SH|SR|SHR|AA)\b"
    timestamp_declaration = "Dates.DateFormat{ :var\"yyyy-mm-ddTHH:MM:SS\", Tuple{Dates.DatePart}}"
    @test !occursin(physical_short_names, audit_type_tags(timestamp_declaration))
    for short_name in ("BB", "CC", "FF", "OO", "GG", "UIU", "UHU", "SS", "SH", "SR", "SHR", "AA")
        @test occursin(
            physical_short_names,
            audit_type_tags(timestamp_declaration * "; const " * short_name * " = 1"),
        )
    end
    @test occursin(physical_short_names, audit_type_tags("Dates.DateFormat{:SS, Tuple{}}"))
    @test occursin(
        physical_short_names,
        audit_type_tags("OtherType{ :var\"yyyy-mm-ddTHH:MM:SS\", Tuple{}}"),
    )
    @test occursin(physical_short_names, audit_type_tags("const SS = :var\"yyyy-mm-ddTHH:MM:SS\""))
    for root in roots, (directory, _, files) in walkdir(root), file in files
        endswith(file, ".jl") || continue
        source = read(joinpath(directory, file), String)
        for pattern in forbidden
            audited_source = if pattern == r"\b[A-Za-z0-9_]+_cart\b"
                replace(source, r"\b(wannier_centers_cart|unit_cell_cart|atoms_cart)\b" => "")
            elseif pattern == physical_short_names
                audit_type_tags(source)
            else
                source
            end
            @test !occursin(pattern, audited_source)
        end
    end
end

@testset "Spin-velocity stencil accepts complete Gamma and shifted MP meshes" begin
    matrix_elements = WannierNLQG.MatrixElements
    function two_point_chk(offset)
        WannierNLQG.IO.WannierCHK(
            1,
            1,
            2,
            (2, 1, 1),
            [offset 0.0 0.0; offset + 0.5 0.0 0.0],
            Matrix{Float64}(I, 3, 3),
            2.0pi .* Matrix{Float64}(I, 3, 3),
            zeros(1, 3),
            ones(ComplexF64, 1, 1, 2),
        )
    end
    gamma = matrix_elements.build_finite_difference_stencil(two_point_chk(0.0))
    shifted = matrix_elements.build_finite_difference_stencil(two_point_chk(0.25))
    @test gamma.displacement_grid == shifted.displacement_grid
    @test gamma.neighbors == shifted.neighbors
    @test gamma.reciprocal_shifts == shifted.reciprocal_shifts
    @test length(gamma.weights) == 8
end

@testset "Stage 12: official wannier_representation production and rank-2 fast projection" begin
    sf = WannierNLQG.SymmetryFoundation
    wp = WannierNLQG.WannierProjection
    io_mod = WannierNLQG.IO
    core_mod = WannierNLQG.Core

    # 1) RealSpaceProjectionContext caches fast tables, matches independent reference path bit-for-bit
    #    with genuinely non-zero inter-orbital Wannier shifts (T_right - T_left != 0), and isolates
    #    both caller-plan mutations and direct in-place ctx.plan tampering (P1-10, P1-11).
    id3 = Matrix{Int}(I, 3, 3)
    c4z = [0 -1 0; 1 0 0; 0 0 1]
    c2z = [-1 0 0; 0 -1 0; 0 0 1]
    c4zi = [0 1 0; -1 0 0; 0 0 1]
    inv3 = -id3
    # Closed 16-element magnetic point group 4/m 1' acting on a 3-orbital basis:
    # orbital 1 at q1 = [0, 0, 0] (zero shifts) and a complex non-diagonal doublet (orbitals 2, 3)
    # at the body center q2 = [0.5, 0.5, 0.5], where W*q2 - q2 yields exact non-zero integer shifts
    # in {-1, 0}^3 and strictly non-zero inter-orbital differences T_right - T_left != 0.
    base_rots = (id3, c4z, c2z, c4zi, inv3, -c4z, -c2z, -c4zi)
    d_std_map = Dict(
        id3 => Float64[1 0; 0 1],
        c4z => Float64[0 -1; 1 0],
        c2z => Float64[-1 0; 0 -1],
        c4zi => Float64[0 1; -1 0],
        inv3 => Float64[-1 0; 0 -1],
        -c4z => Float64[0 1; -1 0],
        -c2z => Float64[1 0; 0 1],
        -c4zi => Float64[0 -1; 1 0],
    )
    q_origin = [0.0, 0.0, 0.0]
    q_body = [0.5, 0.5, 0.5]
    U_mix = ComplexF64[cos(0.37) -im*sin(0.37); -im*sin(0.37) cos(0.37)]
    ops = sf.SymmetryOperation[]
    reps = zeros(ComplexF64, 3, 3, 16)
    shifts = zeros(Int, 3, 3, 16)
    op_counter = 0
    for anti in (false, true), W in base_rots
        op_counter += 1
        push!(ops, sf.SymmetryOperation(W, zeros(3), Float64.(W), anti))
        d_std = d_std_map[W]
        reps[1, 1, op_counter] = ComplexF64(1.0, 0.0)
        reps[2:3, 2:3, op_counter] .=
            anti ? (U_mix * d_std * transpose(U_mix)) : (U_mix * d_std * U_mix')
        origin_diff = W * q_origin .- q_origin
        body_diff = W * q_body .- q_body
        @test maximum(abs, body_diff .- round.(Int, body_diff)) == 0.0
        shifts[:, 1, op_counter] .= round.(Int, origin_diff)
        shifts[:, 2, op_counter] .= round.(Int, body_diff)
        shifts[:, 3, op_counter] .= round.(Int, body_diff)
    end
    @test any(op_i -> any(l -> any(r -> shifts[:, r, op_i] != shifts[:, l, op_i], 1:3), 1:3), 1:16)
    plan = sf.WannierSymmetryPlan(ops, reps, shifts)
    ctx = sf.RealSpaceProjectionContext(plan)
    @test sf._build_real_space_fast_cache(ctx) === ctx.fast_cache

    r_list = [(0, 0, 0), (1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
    r_vecs = reduce(hcat, collect.(r_list))
    r_list_p1 = vcat(r_list, [(1, 1, 0)])
    r_vecs_p1 = reduce(hcat, collect.(r_list_p1))
    data2 = zeros(ComplexF64, 3, 3, 3, 3, length(r_list_p1))
    for ir in eachindex(r_list_p1), c in 1:3, r in 1:3, j in 1:3, i in 1:3
        data2[i, j, r, c, ir] = ComplexF64(
            0.11 * i - 0.07 * j + 0.03 * r + 0.02 * c + 0.05 * ir,
            0.04 * (i - j) + 0.01 * r * c - 0.02 * ir,
        )
    end
    for (spec2, cut) in (
        (
            core_mod.RealSpaceOperatorSymmetrySpec(
                core_mod.REAL_SPACE_DERIVATIVE_OVERLAP_TENSOR,
                2,
                1,
                1,
            ),
            nothing,
        ),
        (
            core_mod.RealSpaceOperatorSymmetrySpec(
                core_mod.REAL_SPACE_SPIN_TIMES_POSITION,
                2,
                -1,
                -1,
            ),
            0.05,
        ),
    )
        op2 = core_mod.RealSpaceOperator(spec2, r_vecs_p1, data2)
        fast_res = sf.symmetrize_real_space_operator(op2, ctx; cutoff = cut)
        ref_res = sf._symmetrize_real_space_operator_reference(op2, ctx, cut)
        @test fast_res.operator.r_vectors == ref_res.operator.r_vectors
        @test fast_res.generated_r_vectors == ref_res.generated_r_vectors
        @test size(fast_res.generated_r_vectors, 2) > 0
        @test maximum(abs, fast_res.operator.data .- ref_res.operator.data; init = 0.0) == 0.0
        fast_cov_in = sf.maximum_real_space_covariance_error(op2, ctx)
        ref_cov_in = sf._maximum_real_space_covariance_error_reference(op2, ctx)
        @test fast_cov_in == ref_cov_in
        fast_cov_out = sf.maximum_real_space_covariance_error(fast_res.operator, ctx)
        ref_cov_out = sf._maximum_real_space_covariance_error_reference(fast_res.operator, ctx)
        @test fast_cov_out == ref_cov_out
        cut === nothing && @test fast_cov_out <= 1.0e-13
    end

    # P1-11: mutating caller plan after RealSpaceProjectionContext construction cannot corrupt cached context.
    spec2_base = core_mod.RealSpaceOperatorSymmetrySpec(
        core_mod.REAL_SPACE_DERIVATIVE_OVERLAP_TENSOR,
        2,
        1,
        1,
    )
    op2_base = core_mod.RealSpaceOperator(spec2_base, r_vecs_p1, data2)
    baseline_proj = sf.symmetrize_real_space_operator(op2_base, ctx)
    baseline_cov = sf.maximum_real_space_covariance_error(op2_base, ctx)
    reverse!(plan.operation_indices)
    plan.representation_matrices .= 0
    plan.wannier_shifts .= 99
    plan.operations[2].rotation_fractional .= 0
    after_mut_proj = sf.symmetrize_real_space_operator(op2_base, ctx)
    after_mut_cov = sf.maximum_real_space_covariance_error(op2_base, ctx)
    @test after_mut_proj.operator.r_vectors == baseline_proj.operator.r_vectors
    @test maximum(abs, after_mut_proj.operator.data .- baseline_proj.operator.data; init = 0.0) ==
          0.0
    @test after_mut_cov == baseline_cov
    # Direct in-place tampering of any field of ctx.plan fails closed via full-plan SHA-256 fingerprint.
    op2_small = core_mod.RealSpaceOperator(spec2_base, r_vecs_p1, data2[1:2, 1:2, :, :, :])
    for tamper! in (
        c -> reverse!(c.plan.operation_indices),
        c -> (c.plan.representation_matrices .= 0),
        c -> (c.plan.wannier_shifts[1, 2, 2] += 1),
        c -> (c.plan.operations[2].rotation_cartesian .= 0),
        c -> pop!(c.plan.operations),
    )
        ctx_tampered = sf.RealSpaceProjectionContext(
            sf.WannierSymmetryPlan(
                [
                    sf.SymmetryOperation(id3, zeros(3), Float64.(id3), false),
                    sf.SymmetryOperation(inv3, zeros(3), Float64.(inv3), false),
                ],
                cat(Matrix{ComplexF64}(I, 2, 2), Diagonal(ComplexF64[1.0, -1.0]); dims = 3),
                zeros(Int, 3, 2, 2),
            ),
        )
        tamper!(ctx_tampered)
        @test_throws ArgumentError sf.symmetrize_real_space_operator(op2_small, ctx_tampered)
        @test_throws ArgumentError sf.maximum_real_space_covariance_error(op2_small, ctx_tampered)
    end
    # P1-16: mismatched fast_cache across valid subgroups or in-place fast_cache mutation must fail closed.
    mx3 = [-1 0 0; 0 1 0; 0 0 1]
    my3 = [1 0 0; 0 -1 0; 0 0 1]
    ops_sub = [
        sf.SymmetryOperation(id3, zeros(3), Float64.(id3), false),
        sf.SymmetryOperation(mx3, zeros(3), Float64.(mx3), false),
        sf.SymmetryOperation(my3, zeros(3), Float64.(my3), false),
    ]
    reps_sub = cat(
        Matrix{ComplexF64}(I, 2, 2),
        Diagonal(ComplexF64[1.0, -1.0]),
        Matrix{ComplexF64}(I, 2, 2);
        dims = 3,
    )
    shifts_sub = zeros(Int, 3, 2, 3)
    ctx_sub_a = sf.RealSpaceProjectionContext(
        sf.WannierSymmetryPlan(ops_sub, reps_sub, shifts_sub; operation_indices = [1, 2]),
    )
    ctx_sub_b = sf.RealSpaceProjectionContext(
        sf.WannierSymmetryPlan(ops_sub, reps_sub, shifts_sub; operation_indices = [1, 3]),
    )
    @test_throws ArgumentError sf.RealSpaceProjectionContext(
        ctx_sub_b.plan,
        ctx_sub_b.representation_support,
        ctx_sub_a.fast_cache,
    )
    ctx_sub_mut = sf.RealSpaceProjectionContext(
        sf.WannierSymmetryPlan(ops_sub, reps_sub, shifts_sub; operation_indices = [1, 2]),
    )
    ctx_sub_mut.fast_cache.ops[2] = 1
    @test_throws ArgumentError sf.symmetrize_real_space_operator(op2_small, ctx_sub_mut)
    @test_throws ArgumentError sf.maximum_real_space_covariance_error(op2_small, ctx_sub_mut)

    # 2) Official symmetrize_wannier_operators + write_response_symmetry_artifact end-to-end Path A closure.
    mktempdir() do dir
        win_path = joinpath(dir, "tetragonal_polar.win")
        write(
            win_path,
            """
            num_wann = 2
            num_bands = 2
            mp_grid = 2 2 2
            begin unit_cell_cart
            ang
              3.50000000  0.00000000  0.00000000
              0.00000000  3.50000000  0.00000000
              0.00000000  0.00000000  4.20000000
            end unit_cell_cart
            begin atoms_frac
            Si 0.00000000 0.00000000 0.00000000
            Ge 0.00000000 0.00000000 0.25000000
            end atoms_frac
            begin projections
            Si:s
            Ge:s
            end projections
            """,
        )
        raw_tb_path = joinpath(dir, "raw_tb.dat")
        lat_t = Diagonal([3.5, 3.5, 4.2]) |> Matrix
        h_raw = zeros(ComplexF64, 2, 2, length(r_list))
        h_raw[:, :, 1] .= ComplexF64[-1.4 0.12; 0.12 1.35]
        for (ir, rv) in enumerate(r_list)
            ir == 1 && continue
            h_raw[:, :, ir] .= ComplexF64[
                0.15 + 0.01 * rv[1] 0.09 + 0.02 * rv[3]
                0.09 - 0.02 * rv[3] -0.14 - 0.01 * rv[2]
            ]
        end
        # Ensure exact Hermiticity of input TB before symmetrization
        r_idx_map = Dict(rv => i for (i, rv) in enumerate(r_list))
        for (ir, rv) in enumerate(r_list)
            neg = r_idx_map[(-rv[1], -rv[2], -rv[3])]
            if ir < neg
                avg = 0.5 .* (h_raw[:, :, ir] .+ h_raw[:, :, neg]')
                h_raw[:, :, ir] .= avg
                h_raw[:, :, neg] .= avg'
            elseif ir == neg
                h_raw[:, :, ir] .= 0.5 .* (h_raw[:, :, ir] .+ h_raw[:, :, ir]')
            end
        end
        r_raw = zeros(ComplexF64, 2, 2, 3, length(r_list))
        r_raw[1, 1, :, 1] .= [0.0, 0.0, 0.0]
        r_raw[2, 2, :, 1] .= [0.0, 0.0, 1.05]
        raw_model = core_mod.TightBindingModel(
            lat_t,
            2,
            length(r_list),
            ones(Int, length(r_list)),
            r_vecs,
            h_raw,
            r_raw,
        )
        io_mod.write_wannier_tb(raw_tb_path, raw_model; overwrite = true)

        sym_tb = joinpath(dir, "sym_tb.dat")
        sym_h5 = joinpath(dir, "sym.model.h5")
        sym_art_inline = joinpath(dir, "response_symmetry_inline.json")
        sym_res = SymmetryModule.symmetrize_wannier_operators(
            SymmetryModule.SymmetrizationConfig(
                win_file = win_path,
                tb_file = raw_tb_path,
                output_tb_file = sym_tb,
                output_real_space_operator_bundle_file = sym_h5,
                response_symmetry_file = sym_art_inline,
                response_symmetry_representation_storage = :inline,
                overwrite = true,
            ),
        )
        @test isfile(sym_art_inline)
        inline_json = JSON3.read(read(sym_art_inline, String), Dict{String, Any})
        @test haskey(inline_json["symmetry"], "wannier_representation")
        @test inline_json["symmetry"]["wannier_representation"]["schema"] ==
              "wanniernlqg.wannier-representation/1.0"
        @test inline_json["symmetry"]["wannier_representation"]["format"] == "sparse_triplets_v1"
        @test inline_json["symmetry"]["wannier_representation"]["num_orbitals"] == 2
        @test inline_json["qualification"]["seal"]["sealed"] === false
        @test inline_json["qualification"]["production_eligible"] === false

        # Backward compatibility: default write_response_symmetry_artifact omits wannier_representation.
        legacy_art = joinpath(dir, "response_symmetry_plain.json")
        SymmetryModule.write_response_symmetry_artifact(
            legacy_art;
            structure_file = win_path,
            model_file = sym_h5,
            overwrite = true,
        )
        plain_json = JSON3.read(read(legacy_art, String), Dict{String, Any})
        @test !haskey(plain_json["symmetry"], "wannier_representation")

        # Standalone sidecar + dense modes and argument validation.
        sidecar_art = joinpath(dir, "response_symmetry_sidecar.json")
        sidecar_rep = joinpath(dir, "custom_rep.json")
        SymmetryModule.write_response_symmetry_artifact(
            sidecar_art;
            structure_file = win_path,
            model_file = sym_h5,
            include_wannier_representation = true,
            wannier_representation_storage = :sidecar,
            wannier_representation_file = sidecar_rep,
            wannier_representation_format = :dense_real_imag_v1,
            overwrite = true,
        )
        @test isfile(sidecar_rep)
        sidecar_json = JSON3.read(read(sidecar_art, String), Dict{String, Any})
        @test sidecar_json["symmetry"]["wannier_representation"]["file"] == "custom_rep.json"
        @test length(sidecar_json["symmetry"]["wannier_representation"]["sha256"]) == 64

        @test_throws ArgumentError SymmetryModule.write_response_symmetry_artifact(
            joinpath(dir, "bad_conflict.json");
            structure_file = win_path,
            model_file = sym_h5,
            wannier_symmetry_plan = plan,
            wannier_representation_win_file = win_path,
            overwrite = true,
        )

        # Drive Stage 10 expanded responses (LOR, LT, AHC, OM, SHG, THG, Jerk, QG) via official Path A artifacts.
        tasks_e2e = [
            TaskSpec(
                id = "lor",
                quantity = "LOR",
                method = "Conventional",
                physics = LinearOpticalResponseParameters(
                    photon_energies = [1.5, 2.5],
                    fermi_energy = 0.0,
                    temperature = 300.0,
                    relaxation = SeparateRelaxation(gamma_intra_ev = 0.1, gamma_inter_ev = 0.1),
                ),
                observable = FullTensor(),
            ),
            TaskSpec(
                id = "lt",
                quantity = "LT",
                method = "Conventional",
                physics = LinearTransportParameters(
                    fermi_energies = [0.0],
                    temperature = 300.0,
                    relaxation = SeparateRelaxation(gamma_intra_ev = 0.1, gamma_inter_ev = 0.1),
                ),
                observable = FullTensor(),
            ),
            TaskSpec(
                id = "ahc",
                quantity = "AHC",
                method = "Conventional",
                physics = IntrinsicHallParameters(fermi_energies = [0.0], temperature = 0.0),
                observable = FullTensor(),
            ),
            TaskSpec(
                id = "om",
                quantity = "OM",
                method = "Conventional",
                physics = OrbitalMagnetizationParameters(
                    fermi_energies = [0.0],
                    temperature = 0.0,
                    input_semantics = :defined_finite_model,
                ),
                observable = FullTensor(),
            ),
            TaskSpec(
                id = "shg",
                quantity = "SHG",
                method = "Conventional",
                physics = SHGParameters(
                    photon_energies = [1.2],
                    fermi_energy = 0.0,
                    temperature = 0.0,
                ),
                numerics = Numerics(broadening = 0.1),
                observable = FullTensor(),
            ),
            TaskSpec(
                id = "thg",
                quantity = "THG",
                method = "Conventional",
                physics = THGParameters(
                    photon_energies = [1.0],
                    fermi_energy = 0.0,
                    temperature = 0.0,
                ),
                numerics = Numerics(broadening = 0.1),
                observable = FullTensor(),
            ),
            TaskSpec(
                id = "jc",
                quantity = "JC",
                method = "Conventional",
                physics = JerkParameters(
                    photon_energies = [1.5],
                    fermi_energy = 0.0,
                    temperature = 0.0,
                ),
                numerics = Numerics(broadening = 0.1),
                observable = FullTensor(),
            ),
            TaskSpec(
                id = "bcdc",
                quantity = "BCDC",
                method = "Conventional",
                physics = BerryMultipoleParameters(
                    fermi_energies = [0.0],
                    temperature = 300.0,
                    relaxation_time_fs = 10.0,
                    integral_form = :fermi_sea,
                ),
                observable = FullTensor(),
            ),
            TaskSpec(
                id = "bcqc",
                quantity = "BCQC",
                method = "Conventional",
                physics = BerryMultipoleParameters(
                    fermi_energies = [0.0],
                    temperature = 300.0,
                    relaxation_time_fs = 10.0,
                    integral_form = :fermi_sea,
                ),
                observable = FullTensor(),
            ),
        ]
        _read_dat_e2e(path) = reduce(
            vcat,
            (
                permutedims(parse.(Float64, split(strip(line)))) for
                line in eachline(path) if !isempty(strip(line)) && !startswith(strip(line), "#")
            ),
        )
        res_full = WannierNLQG.run(
            TaskConfig(
                model = ModelInput(real_space_operator_bundle_file = sym_h5),
                sampling = BZMesh(k_mesh = (3, 3, 2), spatial_dimension = 3),
                tasks = tasks_e2e,
                execution = ExecutionOptions(fourier_backend = "direct"),
                output = OutputOptions(
                    output_root = joinpath(dir, "run_full"),
                    response_output_digits = 16,
                    progress_enabled = false,
                ),
            ),
        )
        for (tag, art_path, active_tasks) in (
            ("inline", sym_art_inline, tasks_e2e),
            ("sidecar", sidecar_art, [tasks_e2e[1], tasks_e2e[5]]),
        )
            res_red = WannierNLQG.run(
                TaskConfig(
                    model = ModelInput(real_space_operator_bundle_file = sym_h5),
                    sampling = BZMesh(k_mesh = (3, 3, 2), spatial_dimension = 3),
                    tasks = active_tasks,
                    execution = ExecutionOptions(
                        fourier_backend = "direct",
                        response_symmetry_file = art_path,
                        response_symmetry_policy = "strict",
                        response_symmetry_kmesh_mode = "reduced",
                    ),
                    output = OutputOptions(
                        output_root = joinpath(dir, "run_red_" * tag),
                        response_output_digits = 16,
                        progress_enabled = false,
                    ),
                ),
            )
            full_by_base = Dict(basename(p) => p for p in res_full.outputs if endswith(p, ".dat"))
            red_dats = sort(filter(p -> endswith(p, ".dat"), res_red.outputs))
            @test !isempty(red_dats)
            for rf in red_dats
                ff = full_by_base[basename(rf)]
                @test isapprox(_read_dat_e2e(ff), _read_dat_e2e(rf); atol = 1.0e-10, rtol = 1.0e-8)
            end
            for (task_id, tr_leaf) in zip(res_red.task_ids, res_red.task_results)
                sum_json = JSON3.read(
                    read(joinpath(tr_leaf.run_dir, "response_symmetry_summary.json"), String),
                    Dict{String, Any},
                )
                @test sum_json["whole_domain_coverage_certified"] === true
                @test sum_json["numerical_tensor_projection_applied"] === true
                @test sum_json["artifact_sealed"] === false
                @test sum_json["production_eligible"] === false
                @test sum_json["k_mesh"]["representative_count"] <
                      sum_json["k_mesh"]["full_kpoint_count"]
                if task_id in ("ahc", "om")
                    for leaf_dat in filter(p -> endswith(p, ".dat"), tr_leaf.outputs)
                        vals = _read_dat_e2e(leaf_dat)
                        @test maximum(abs, vals[:, 2:end]; init = 0.0) == 0.0
                    end
                end
            end
        end

        # Tampering with the SHA-256-bound sidecar must hard-fail in strict mode.
        write(sidecar_rep, read(sidecar_rep, String) * " ")
        @test_throws ErrorException WannierNLQG.run(
            TaskConfig(
                model = ModelInput(real_space_operator_bundle_file = sym_h5),
                sampling = BZMesh(k_mesh = (3, 3, 2), spatial_dimension = 3),
                tasks = [tasks_e2e[1]],
                execution = ExecutionOptions(
                    fourier_backend = "direct",
                    response_symmetry_file = sidecar_art,
                    response_symmetry_policy = "strict",
                    response_symmetry_kmesh_mode = "reduced",
                ),
                output = OutputOptions(
                    output_root = joinpath(dir, "run_tampered"),
                    progress_enabled = false,
                ),
            ),
        )

        # Subgroup operation_indices alignment in symmetrize_wannier_operators and write_response_symmetry_artifact.
        win_data = wp.read_wannier_win(win_path)
        win_struct = wp.crystal_structure(win_data)
        full_ops =
            sf.detect_tb_compatibility_symmetry_operations(win_struct; include_time_reversal = true)
        id_rot = Matrix{Int}(I, 3, 3)
        identity_idx = only([
            idx for (idx, op) in enumerate(full_ops) if !op.antiunitary &&
            op.rotation_fractional == id_rot &&
            maximum(abs, op.translation_fractional) < 1.0e-6
        ])
        tr_idx = only([
            idx for (idx, op) in enumerate(full_ops) if op.antiunitary &&
            op.rotation_fractional == id_rot &&
            maximum(abs, op.translation_fractional) < 1.0e-6
        ])
        subgroup_indices = [identity_idx, tr_idx]
        sub_tb = joinpath(dir, "sub_tb.dat")
        sub_h5 = joinpath(dir, "sub.model.h5")
        sub_art = joinpath(dir, "response_symmetry_subgroup.json")
        SymmetryModule.symmetrize_wannier_operators(
            SymmetryModule.SymmetrizationConfig(
                win_file = win_path,
                tb_file = raw_tb_path,
                output_tb_file = sub_tb,
                output_real_space_operator_bundle_file = sub_h5,
                report_json_file = joinpath(dir, "sub_report.json"),
                response_symmetry_file = sub_art,
                response_symmetry_representation_storage = :sidecar,
                operation_indices = subgroup_indices,
                overwrite = true,
            ),
        )
        @test isfile(sub_art)
        sub_json = JSON3.read(read(sub_art, String), Dict{String, Any})
        @test sub_json["symmetry"]["subgroup_selected"] === true
        @test length(sub_json["symmetry"]["space_group_operations"]) == 2
        @test length(sub_json["symmetry"]["point_group_operations"]) == 2
        @test sub_json["symmetry"]["unitary_operation_count"] == 1
        @test sub_json["symmetry"]["antiunitary_operation_count"] == 1
        @test sub_json["symmetry"]["checks"]["tolerance_stability"]["subgroup_scoped"] === true
        @test sub_json["symmetry"]["checks"]["tolerance_stability"]["pass"] === true
        sub_sidecar = joinpath(dir, sub_json["symmetry"]["wannier_representation"]["file"])
        @test isfile(sub_sidecar)
        sub_rep_json = JSON3.read(read(sub_sidecar, String), Dict{String, Any})
        @test length(sub_rep_json["operations"]) == 2

        res_sub_full = WannierNLQG.run(
            TaskConfig(
                model = ModelInput(real_space_operator_bundle_file = sub_h5),
                sampling = BZMesh(k_mesh = (3, 3, 2), spatial_dimension = 3),
                tasks = [tasks_e2e[1]],
                execution = ExecutionOptions(fourier_backend = "direct"),
                output = OutputOptions(
                    output_root = joinpath(dir, "run_sub_full"),
                    response_output_digits = 16,
                    progress_enabled = false,
                ),
            ),
        )
        res_sub_red = WannierNLQG.run(
            TaskConfig(
                model = ModelInput(real_space_operator_bundle_file = sub_h5),
                sampling = BZMesh(k_mesh = (3, 3, 2), spatial_dimension = 3),
                tasks = [tasks_e2e[1]],
                execution = ExecutionOptions(
                    fourier_backend = "direct",
                    response_symmetry_file = sub_art,
                    response_symmetry_policy = "strict",
                    response_symmetry_kmesh_mode = "reduced",
                ),
                output = OutputOptions(
                    output_root = joinpath(dir, "run_sub_red"),
                    response_output_digits = 16,
                    progress_enabled = false,
                ),
            ),
        )
        sub_full_by_base =
            Dict(basename(p) => p for p in res_sub_full.outputs if endswith(p, ".dat"))
        sub_red_dats = sort(filter(p -> endswith(p, ".dat"), res_sub_red.outputs))
        @test !isempty(sub_red_dats)
        for rf in sub_red_dats
            ff = sub_full_by_base[basename(rf)]
            @test isapprox(_read_dat_e2e(ff), _read_dat_e2e(rf); atol = 1.0e-10, rtol = 1.0e-8)
        end

        # Direct write_response_symmetry_artifact with a subgroup WannierSymmetryPlan aligns operations.
        sub_plan = wp.build_wannier_symmetry_plan(
            wp.build_wannier_projection_basis(win_data),
            full_ops;
            operation_indices = subgroup_indices,
        )
        direct_sub_art = joinpath(dir, "direct_subgroup_artifact.json")
        SymmetryModule.write_response_symmetry_artifact(
            direct_sub_art;
            structure_file = win_path,
            model_file = sub_h5,
            wannier_symmetry_plan = sub_plan,
            overwrite = true,
        )
        direct_sub_json = JSON3.read(read(direct_sub_art, String), Dict{String, Any})
        @test direct_sub_json["symmetry"]["subgroup_selected"] === true
        @test length(direct_sub_json["symmetry"]["point_group_operations"]) == 2
        @test length(direct_sub_json["symmetry"]["wannier_representation"]["operations"]) == 2

        # Non-closed subgroup fails closed before writing output_tb / bundle / artifact.
        order4_idx = first([
            idx for (idx, op) in enumerate(full_ops) if !op.antiunitary &&
            op.rotation_fractional != id_rot &&
            op.rotation_fractional * op.rotation_fractional != id_rot
        ])
        bad_sub_tb = joinpath(dir, "bad_sub_tb.dat")
        bad_sub_h5 = joinpath(dir, "bad_sub.model.h5")
        bad_sub_art = joinpath(dir, "bad_sub_art.json")
        @test_throws ArgumentError SymmetryModule.symmetrize_wannier_operators(
            SymmetryModule.SymmetrizationConfig(
                win_file = win_path,
                tb_file = raw_tb_path,
                output_tb_file = bad_sub_tb,
                output_real_space_operator_bundle_file = bad_sub_h5,
                report_json_file = joinpath(dir, "bad_sub_report.json"),
                response_symmetry_file = bad_sub_art,
                operation_indices = [identity_idx, order4_idx],
                overwrite = true,
            ),
        )
        @test !isfile(bad_sub_tb)
        @test !isfile(bad_sub_h5)
        @test !isfile(bad_sub_art)

        # Atomic sidecar rollback when main JSON write fails (e.g. target path is an existing directory).
        blocked_main_dir = joinpath(dir, "blocked_main_artifact.json")
        mkpath(blocked_main_dir)
        fresh_rollback_sidecar = joinpath(dir, "rollback_fresh_sidecar.json")
        @test_throws Exception SymmetryModule.write_response_symmetry_artifact(
            blocked_main_dir;
            structure_file = win_path,
            model_file = sym_h5,
            include_wannier_representation = true,
            wannier_representation_storage = :sidecar,
            wannier_representation_file = fresh_rollback_sidecar,
            overwrite = true,
        )
        @test !ispath(fresh_rollback_sidecar)

        existing_rollback_sidecar = joinpath(dir, "rollback_existing_sidecar.json")
        sentinel_bytes = "{\"sentinel\": \"preserved\"}\n"
        write(existing_rollback_sidecar, sentinel_bytes)
        @test_throws Exception SymmetryModule.write_response_symmetry_artifact(
            blocked_main_dir;
            structure_file = win_path,
            model_file = sym_h5,
            include_wannier_representation = true,
            wannier_representation_storage = :sidecar,
            wannier_representation_file = existing_rollback_sidecar,
            overwrite = true,
        )
        @test isfile(existing_rollback_sidecar)
        @test read(existing_rollback_sidecar, String) == sentinel_bytes

        # P1-03 & P2-10: standalone write_response_symmetry_artifact refuses to overwrite scientific inputs
        # (including via sidecar path, symlink alias, or hardlink alias) even with overwrite = true,
        # verified by both real SHA-256 byte digest and file metadata identity.
        alias_model_link = joinpath(dir, "alias_model_link.h5")
        symlink(sym_h5, alias_model_link)
        hardlink_model = joinpath(dir, "hardlink_model.h5")
        hardlink(sym_h5, hardlink_model)
        model_sha_before = bytes2hex(sf.SHA.sha256(read(sym_h5)))
        model_id_before = io_mod.scientific_file_identity(sym_h5)
        win_sha_before = bytes2hex(sf.SHA.sha256(read(win_path)))
        win_id_before = io_mod.scientific_file_identity(win_path)
        @test_throws ArgumentError SymmetryModule.write_response_symmetry_artifact(
            joinpath(dir, "input_overwrite_attempt_1.json");
            structure_file = win_path,
            model_file = sym_h5,
            include_wannier_representation = true,
            wannier_representation_storage = :sidecar,
            wannier_representation_file = sym_h5,
            overwrite = true,
        )
        @test bytes2hex(sf.SHA.sha256(read(sym_h5))) == model_sha_before
        @test io_mod.scientific_file_identity(sym_h5) == model_id_before
        @test_throws ArgumentError SymmetryModule.write_response_symmetry_artifact(
            joinpath(dir, "input_overwrite_attempt_2.json");
            structure_file = win_path,
            model_file = sym_h5,
            include_wannier_representation = true,
            wannier_representation_storage = :sidecar,
            wannier_representation_file = alias_model_link,
            overwrite = true,
        )
        @test bytes2hex(sf.SHA.sha256(read(sym_h5))) == model_sha_before
        @test io_mod.scientific_file_identity(sym_h5) == model_id_before
        @test_throws ArgumentError SymmetryModule.write_response_symmetry_artifact(
            joinpath(dir, "input_overwrite_attempt_3.json");
            structure_file = win_path,
            model_file = sym_h5,
            include_wannier_representation = true,
            wannier_representation_storage = :sidecar,
            wannier_representation_file = hardlink_model,
            overwrite = true,
        )
        @test bytes2hex(sf.SHA.sha256(read(sym_h5))) == model_sha_before
        @test io_mod.scientific_file_identity(sym_h5) == model_id_before
        @test_throws ArgumentError SymmetryModule.write_response_symmetry_artifact(
            win_path;
            structure_file = win_path,
            model_file = sym_h5,
            overwrite = true,
        )
        @test bytes2hex(sf.SHA.sha256(read(win_path))) == win_sha_before
        @test io_mod.scientific_file_identity(win_path) == win_id_before

        # P1-04: Path A unsealed runtime admission rejects tampered Cartesian, structural/integrand gates,
        # forged top-level PASS bypasses, and duplicated integrand_covariance field drift.
        valid_art_dict = JSON3.read(read(sym_art_inline, String), Dict{String, Any})
        for (label, mutator) in (
            (
                "empty_cartesian",
                d -> (d["symmetry"]["checks"]["cartesian_rotation"] = Dict{String, Any}()),
            ),
            (
                "failed_structure_gate",
                d ->
                    (d["qualification"]["gates"]["structure_magnetic_symmetry"]["status"] = "FAIL"),
            ),
            (
                "mismatched_integrand_gate",
                d -> (d["qualification"]["gates"]["integrand_covariance"]["status"] = "FAIL"),
            ),
            ("failed_qual_status", d -> (d["qualification"]["status"] = "STRUCTURE_FAIL")),
            (
                "unsealed_forged_pass_bypass",
                d -> begin
                    d["qualification"]["integrand_covariance"]["status"] = "PASS"
                    d["qualification"]["integrand_covariance"]["maximum_relative_residual"] =
                        0.0
                    d["qualification"]["gates"]["structure_magnetic_symmetry"]["status"] = "FAIL"
                end,
            ),
            (
                "mismatched_integrand_reason",
                d -> (
                    d["qualification"]["gates"]["integrand_covariance"]["reason"] = "TAMPERED_REASON"
                ),
            ),
            (
                "mismatched_integrand_contract",
                d -> (
                    d["qualification"]["gates"]["integrand_covariance"]["contract"] = "tampered_contract"
                ),
            ),
            (
                "gate_missing_fields_pass",
                d -> begin
                    d["qualification"]["integrand_covariance"] = Dict{String, Any}(
                        "status" => "PASS",
                        "maximum_relative_residual" => 0.0,
                        "tolerance" => 1.0e-8,
                    )
                    d["qualification"]["gates"]["integrand_covariance"] =
                        Dict{String, Any}("status" => "PASS")
                end,
            ),
            (
                "mismatched_integrand_input_sha256",
                d -> begin
                    base_cov = Dict{String, Any}(
                        "status" => "PASS",
                        "pass" => true,
                        "maximum_relative_residual" => 0.0,
                        "tolerance" => 1.0e-8,
                        "input_sha256" => repeat("a", 64),
                    )
                    d["qualification"]["integrand_covariance"] = copy(base_cov)
                    gate_cov = copy(base_cov)
                    gate_cov["input_sha256"] = repeat("b", 64)
                    d["qualification"]["gates"]["integrand_covariance"] = gate_cov
                end,
            ),
            (
                "mismatched_integrand_pass_bool",
                d -> begin
                    base_cov = Dict{String, Any}(
                        "status" => "PASS",
                        "pass" => true,
                        "maximum_relative_residual" => 0.0,
                        "tolerance" => 1.0e-8,
                    )
                    d["qualification"]["integrand_covariance"] = copy(base_cov)
                    gate_cov = copy(base_cov)
                    gate_cov["pass"] = false
                    d["qualification"]["gates"]["integrand_covariance"] = gate_cov
                end,
            ),
            (
                "legacy_structure_fail",
                d -> begin
                    sym_old = d["symmetry"]
                    prov_old = d["provenance"]
                    empty!(d)
                    d["schema"] = "wanniernlqg.response-symmetry/1.0"
                    d["provenance"] = Dict{String, Any}(
                        "model" => Dict{String, Any}("sha256" => prov_old["model"]["sha256"]),
                        "structure" =>
                            Dict{String, Any}("sha256" => prov_old["structure"]["sha256"]),
                    )
                    d["symmetry"] = Dict{String, Any}(
                        "point_group_operations" => sym_old["point_group_operations"],
                        "wannier_representation" => sym_old["wannier_representation"],
                        "checks" => Dict{String, Any}(
                            "identity" => true,
                            "inverse" => true,
                            "closure" => true,
                            "atom_mapping" => Dict{String, Any}("pass" => true),
                        ),
                    )
                    d["qualification"] = Dict{String, Any}(
                        "status" => "STRUCTURE_FAIL",
                        "integrand_covariance" => Dict{String, Any}(
                            "status" => "PASS",
                            "maximum_relative_residual" => 0.0,
                            "tolerance" => 1.0e-8,
                        ),
                    )
                end,
            ),
        )
            tampered_dict = deepcopy(valid_art_dict)
            mutator(tampered_dict)
            tampered_path = joinpath(dir, "tampered_$(label).json")
            open(tampered_path, "w") do io
                JSON3.pretty(io, tampered_dict)
                write(io, '\n')
            end
            @test_throws (label == "legacy_structure_fail" ? ArgumentError : ErrorException) WannierNLQG.run(
                TaskConfig(
                    model = ModelInput(real_space_operator_bundle_file = sym_h5),
                    sampling = BZMesh(k_mesh = (3, 3, 2), spatial_dimension = 3),
                    tasks = [tasks_e2e[1]],
                    execution = ExecutionOptions(
                        fourier_backend = "direct",
                        response_symmetry_file = tampered_path,
                        response_symmetry_policy = "strict",
                        response_symmetry_kmesh_mode = "reduced",
                    ),
                    output = OutputOptions(
                        output_root = joinpath(dir, "out_$(label)"),
                        progress_enabled = false,
                    ),
                ),
            )
        end
        # Direct in-memory check that legacy_raw_unspecified artifacts with explicit STRUCTURE_FAIL fail closed.
        base_art = io_mod.read_response_symmetry_artifact(sym_art_inline)
        legacy_fail_payload = Dict{String, Any}(
            "schema" => "wanniernlqg.response-symmetry/1.0",
            "symmetry" => Dict{String, Any}(
                "checks" => Dict{String, Any}(
                    "identity" => true,
                    "inverse" => true,
                    "closure" => true,
                    "atom_mapping" => Dict{String, Any}("pass" => true),
                ),
            ),
            "qualification" => Dict{String, Any}(
                "status" => "STRUCTURE_FAIL",
                "integrand_covariance" => Dict{String, Any}(
                    "status" => "PASS",
                    "maximum_relative_residual" => 0.0,
                    "tolerance" => 1.0e-8,
                ),
            ),
        )
        legacy_fail_art = io_mod.ResponseSymmetryArtifact(
            base_art.source_path,
            base_art.artifact_sha256,
            base_art.model_sha256,
            base_art.structure_sha256,
            base_art.operations,
            "PASS",
            0.0,
            1.0e-8,
            legacy_fail_payload,
            "wanniernlqg.response-symmetry/1.0",
            false,
            false,
            false,
            "legacy_raw_unspecified",
        )
        legacy_reasons =
            WannierNLQG.WannierNLQGResponses.Runtime._runtime_symmetry_declared_failures(
                legacy_fail_art,
                String[],
                1.0e-6,
            )
        @test any(r -> occursin("STRUCTURE_FAIL", r), legacy_reasons)
    end
end

@testset "Format-1 stability baseline omission (P2-06) and cross-directory qualification sidecar/input protection (P2-04, P1-03)" begin
    io_mod = WannierNLQG.IO
    sf = WannierNLQG.SymmetryFoundation
    group18 = joinpath(@__DIR__, "fixtures", "first_use_portable", "assets", "group_18")
    mktempdir() do dir
        src_dir = joinpath(dir, "source_dir")
        out_dir = joinpath(dir, "nested_out", "qualified")
        unrelated_dir = joinpath(dir, "unrelated_existing_dir")
        mkpath(src_dir)
        mkpath(unrelated_dir)
        unrelated_sentinel = joinpath(unrelated_dir, "keep.txt")
        write(unrelated_sentinel, "do not delete\n")
        win_path = joinpath(src_dir, "tiny.win")
        amn_path = joinpath(src_dir, "tiny.amn")
        chk_path = joinpath(src_dir, "tiny.chk")
        mmn_path = joinpath(src_dir, "tiny.mmn")
        tb_path = joinpath(src_dir, "tiny_tb.dat")
        for (src_name, dst) in (
            ("tiny.win", win_path),
            ("tiny.amn", amn_path),
            ("tiny.chk", chk_path),
            ("tiny.mmn", mmn_path),
            ("tiny_tb.dat", tb_path),
        )
            cp(joinpath(group18, src_name), dst)
        end

        # P2-06 + P1-10: Compare actual raw Format-1 output bytes directly against the independent
        # frozen pre-Stage-12 (68ffdbd) legacy baseline, normalizing ONLY generated_at_utc on the
        # raw file text (keeping structure/model SHA-256, numerical values, key ordering, formatting,
        # and omitted "subgroup_scoped" verbatim), and also verify full recursive schema/value
        # compatibility against group_18/response_symmetry.json.
        baseline_dir = joinpath(@__DIR__, "fixtures", "response_symmetry")
        baseline_poscar = joinpath(baseline_dir, "historical_format1_baseline_POSCAR")
        baseline_frozen_path = joinpath(baseline_dir, "historical_format1_baseline_1_0.json")
        plain_art = joinpath(src_dir, "plain_format1.json")
        SymmetryModule.write_response_symmetry_artifact(
            plain_art;
            structure_file = baseline_poscar,
            model_file = tb_path,
            include_time_reversal = false,
            overwrite = true,
        )
        actual_raw = read(plain_art, String)
        frozen_raw = read(baseline_frozen_path, String)
        plain_dict = JSON3.read(actual_raw, Dict{String, Any})
        @test !haskey(plain_dict["symmetry"], "subgroup_selected")
        @test !haskey(plain_dict["symmetry"], "wannier_representation")
        @test !haskey(plain_dict["symmetry"]["checks"]["tolerance_stability"], "subgroup_scoped")
        @test Set(keys(plain_dict["symmetry"]["checks"]["tolerance_stability"])) == Set([
            "pass",
            "status",
            "central_spglib_symprec_angstrom",
            "operation_identity",
            "samples",
        ])

        ts_regex =
            r"\"generated_at_utc\": \"[0-9]{4}-[0-9]{2}-[0-9]{2}T[0-9]{2}:[0-9]{2}:[0-9]{2}Z\""
        @test length(collect(eachmatch(ts_regex, actual_raw))) == 1
        @test length(collect(eachmatch(ts_regex, frozen_raw))) == 1
        normalized_actual = replace(actual_raw, ts_regex => "\"generated_at_utc\": \"<FIXED_UTC>\"")
        normalized_frozen = replace(frozen_raw, ts_regex => "\"generated_at_utc\": \"<FIXED_UTC>\"")
        function _assert_json_tree_strict_equal(a, b, path::String)
            @test typeof(a) === typeof(b)
            if a isa AbstractDict && b isa AbstractDict
                @test Set(keys(a)) == Set(keys(b))
                for key in sort!(collect(keys(a)))
                    haskey(b, key) &&
                        _assert_json_tree_strict_equal(a[key], b[key], "$(path).$(key)")
                end
            elseif a isa AbstractVector && b isa AbstractVector
                @test length(a) == length(b)
                for idx in eachindex(a, b)
                    _assert_json_tree_strict_equal(a[idx], b[idx], "$(path)[$(idx)]")
                end
            else
                @test isequal(a, b)
            end
        end
        _assert_json_tree_strict_equal(
            JSON3.read(normalized_actual, Dict{String, Any}),
            JSON3.read(normalized_frozen, Dict{String, Any}),
            "root",
        )
        actual_lines = split(normalized_actual, '\n')
        frozen_lines = split(normalized_frozen, '\n')
        @test sizeof(normalized_actual) == sizeof(normalized_frozen)
        @test length(actual_lines) == length(frozen_lines)
        @test sort(rstrip.(actual_lines, ',')) == sort(rstrip.(frozen_lines, ','))
        if (VERSION.major, VERSION.minor) == (1, 13)
            @test Vector{UInt8}(normalized_actual) == Vector{UInt8}(normalized_frozen)
        end

        # Also cross-check full keyset & numerical equivalence against frozen group_18/response_symmetry.json.
        group18_poscar = joinpath(src_dir, "POSCAR")
        write(
            group18_poscar,
            """group_18 structure
1.0
1.31 0.0 0.0
0.19 1.17 0.0
0.11 0.27 1.43
X Y
1 1
Direct
0.13 0.27 0.39
0.22 0.41 0.58
""",
        )
        group18_actual_path = joinpath(src_dir, "group18_actual.json")
        SymmetryModule.write_response_symmetry_artifact(
            group18_actual_path;
            structure_file = group18_poscar,
            model_file = tb_path,
            include_time_reversal = false,
            overwrite = true,
        )
        group18_actual = JSON3.read(read(group18_actual_path, String), Dict{String, Any})
        legacy_ref =
            JSON3.read(read(joinpath(group18, "response_symmetry.json"), String), Dict{String, Any})
        @test group18_actual["provenance"]["model"]["sha256"] ==
              legacy_ref["provenance"]["model"]["sha256"]
        function _assert_format1_tree_equiv(a, b, path::String)
            if a isa AbstractDict && b isa AbstractDict
                @test Set(keys(a)) == Set(keys(b))
                for k in keys(a)
                    child = "$(path).$(k)"
                    child in (".generated_at_utc", ".provenance.structure.sha256") && continue
                    _assert_format1_tree_equiv(a[k], b[k], child)
                end
            elseif a isa AbstractVector && b isa AbstractVector
                @test length(a) == length(b)
                for idx in eachindex(a, b)
                    _assert_format1_tree_equiv(a[idx], b[idx], "$(path)[$(idx)]")
                end
            elseif a isa Real && b isa Real && !(a isa Bool) && !(b isa Bool)
                @test isapprox(Float64(a), Float64(b); atol = 1.0e-15, rtol = 1.0e-14)
            else
                @test a == b
            end
        end
        _assert_format1_tree_equiv(group18_actual, legacy_ref, "")

        # Write a sidecar-backed Format-1 artifact in src_dir for qualification tests.
        sidecar_art = joinpath(src_dir, "response_symmetry_sidecar.json")
        SymmetryModule.write_response_symmetry_artifact(
            sidecar_art;
            structure_file = win_path,
            model_file = tb_path,
            include_wannier_representation = true,
            wannier_representation_storage = :sidecar,
            overwrite = true,
        )
        sidecar_meta = JSON3.read(read(sidecar_art, String), Dict{String, Any})
        orig_rel_sidecar = sidecar_meta["symmetry"]["wannier_representation"]["file"]
        @test !isabspath(orig_rel_sidecar)
        orig_sidecar_abs = normpath(joinpath(src_dir, orig_rel_sidecar))
        @test isfile(orig_sidecar_abs)

        art_bytes = read(sidecar_art)
        sidecar_bytes = read(orig_sidecar_abs)
        tb_bytes = read(tb_path)
        art_symlink = joinpath(dir, "symlink_to_art.json")
        symlink(sidecar_art, art_symlink)
        art_hardlink = joinpath(dir, "hardlink_to_art.json")
        hardlink(sidecar_art, art_hardlink)
        sidecar_symlink = joinpath(dir, "symlink_to_sidecar.json")
        symlink(orig_sidecar_abs, sidecar_symlink)

        # P0-1: Reject existing input directories and unrelated existing directories even with overwrite=true.
        for bad_dir in (src_dir, unrelated_dir)
            @test_throws ArgumentError SymmetryModule.qualify_response_symmetry_wannier_frame(
                sidecar_art;
                win_file = win_path,
                amn_file = amn_path,
                chk_file = chk_path,
                mmn_file = mmn_path,
                tb_file = tb_path,
                output_file = bad_dir,
                overwrite = true,
            )
            @test_throws ArgumentError SymmetryModule.qualify_response_symmetry_wannier_frame(
                sidecar_art;
                win_file = win_path,
                amn_file = amn_path,
                chk_file = chk_path,
                mmn_file = mmn_path,
                tb_file = tb_path,
                qualified_artifact_file = bad_dir,
                overwrite = true,
            )
        end
        @test isdir(src_dir) && read(sidecar_art) == art_bytes && read(tb_path) == tb_bytes
        @test isdir(unrelated_dir) && read(unrelated_sentinel, String) == "do not delete\n"

        # P1-03: Unconditional anti-overwrite protection before any write (report-only, overwrite=true,
        # symlink alias, hardlink alias, sidecar alias, input alias, and dual-output self-collision).
        @test_throws ArgumentError SymmetryModule.qualify_response_symmetry_wannier_frame(
            sidecar_art;
            win_file = win_path,
            amn_file = amn_path,
            chk_file = chk_path,
            mmn_file = mmn_path,
            tb_file = tb_path,
            output_file = sidecar_art,
            overwrite = true,
        )
        @test read(sidecar_art) == art_bytes

        @test_throws ArgumentError SymmetryModule.qualify_response_symmetry_wannier_frame(
            sidecar_art;
            win_file = win_path,
            amn_file = amn_path,
            chk_file = chk_path,
            mmn_file = mmn_path,
            tb_file = tb_path,
            output_file = art_symlink,
            overwrite = true,
        )
        @test read(sidecar_art) == art_bytes

        @test_throws ArgumentError SymmetryModule.qualify_response_symmetry_wannier_frame(
            sidecar_art;
            win_file = win_path,
            amn_file = amn_path,
            chk_file = chk_path,
            mmn_file = mmn_path,
            tb_file = tb_path,
            output_file = art_hardlink,
            overwrite = true,
        )
        @test read(sidecar_art) == art_bytes

        @test_throws ArgumentError SymmetryModule.qualify_response_symmetry_wannier_frame(
            sidecar_art;
            win_file = win_path,
            amn_file = amn_path,
            chk_file = chk_path,
            mmn_file = mmn_path,
            tb_file = tb_path,
            output_file = sidecar_symlink,
            overwrite = true,
        )
        @test read(orig_sidecar_abs) == sidecar_bytes

        @test_throws ArgumentError SymmetryModule.qualify_response_symmetry_wannier_frame(
            sidecar_art;
            win_file = win_path,
            amn_file = amn_path,
            chk_file = chk_path,
            mmn_file = mmn_path,
            tb_file = tb_path,
            output_file = tb_path,
            overwrite = true,
        )
        @test read(tb_path) == tb_bytes

        @test_throws ArgumentError SymmetryModule.qualify_response_symmetry_wannier_frame(
            sidecar_art;
            win_file = win_path,
            amn_file = amn_path,
            chk_file = chk_path,
            mmn_file = mmn_path,
            tb_file = tb_path,
            qualified_artifact_file = sidecar_art,
            overwrite = true,
        )
        @test read(sidecar_art) == art_bytes

        colliding_out = joinpath(dir, "colliding_out.json")
        @test_throws ArgumentError SymmetryModule.qualify_response_symmetry_wannier_frame(
            sidecar_art;
            win_file = win_path,
            amn_file = amn_path,
            chk_file = chk_path,
            mmn_file = mmn_path,
            tb_file = tb_path,
            output_file = colliding_out,
            qualified_artifact_file = colliding_out,
            overwrite = true,
        )
        @test !ispath(colliding_out)

        # P1-2: Reject prospective ancestor/descendant output pairs and (on case-insensitive volumes)
        # absent case-only output pairs before creating any directory or file.
        prospective_parent = joinpath(dir, "new_nest", "slot")
        prospective_child = joinpath(prospective_parent, "qualified.json")
        @test_throws ArgumentError SymmetryModule.qualify_response_symmetry_wannier_frame(
            sidecar_art;
            win_file = win_path,
            amn_file = amn_path,
            chk_file = chk_path,
            mmn_file = mmn_path,
            tb_file = tb_path,
            output_file = prospective_parent,
            qualified_artifact_file = prospective_child,
            overwrite = true,
        )
        @test !ispath(joinpath(dir, "new_nest"))

        if ispath(joinpath(dir, "SOURCE_DIR")) &&
           Base.Filesystem.samefile(src_dir, joinpath(dir, "SOURCE_DIR"))
            ci_lower = joinpath(dir, "ci_new_dir", "report.json")
            ci_upper = joinpath(dir, "CI_NEW_DIR", "REPORT.JSON")
            @test_throws ArgumentError SymmetryModule.qualify_response_symmetry_wannier_frame(
                sidecar_art;
                win_file = win_path,
                amn_file = amn_path,
                chk_file = chk_path,
                mmn_file = mmn_path,
                tb_file = tb_path,
                output_file = ci_lower,
                qualified_artifact_file = ci_upper,
                overwrite = true,
            )
            @test !ispath(joinpath(dir, "ci_new_dir"))

            # P1-06: Unicode compatibility/case-folding equivalent absent names (e.g. "fixtures.json" vs "ﬁxtures.json").
            uni_a = joinpath(dir, "uni_ci_dir", "fixtures.json")
            uni_b = joinpath(dir, "uni_ci_dir", "\ufb01xtures.json")
            @test_throws ArgumentError SymmetryModule.qualify_response_symmetry_wannier_frame(
                sidecar_art;
                win_file = win_path,
                amn_file = amn_path,
                chk_file = chk_path,
                mmn_file = mmn_path,
                tb_file = tb_path,
                output_file = uni_b,
                qualified_artifact_file = uni_a,
                overwrite = true,
            )
            @test !ispath(joinpath(dir, "uni_ci_dir"))
        end

        # P1-05: Initial sidecar writer under a symlinked parent with a nonadjacent explicit sidecar
        # uses canonical physical-parent relative paths so both lexical and physical readbacks PASS.
        p105_root = joinpath(dir, "p105_writer_symlink")
        p105_work_reps = joinpath(p105_root, "work", "reps")
        p105_runs_case = joinpath(p105_root, "runs", "case")
        mkpath(p105_work_reps)
        mkpath(p105_runs_case)
        p105_out_link = joinpath(p105_root, "work", "out")
        symlink(p105_runs_case, p105_out_link)
        p105_art_link = joinpath(p105_out_link, "a.json")
        p105_art_phys = joinpath(p105_runs_case, "a.json")
        p105_sidecar = joinpath(p105_work_reps, "r.json")
        SymmetryModule.write_response_symmetry_artifact(
            p105_art_link;
            structure_file = win_path,
            model_file = tb_path,
            include_wannier_representation = true,
            wannier_representation_storage = :sidecar,
            wannier_representation_file = p105_sidecar,
            overwrite = true,
        )
        @test isfile(p105_art_phys) && isfile(p105_sidecar)
        num_orb_p105 = io_mod.read_wannier_tb(tb_path).num_orbitals
        for opened_p105 in (p105_art_link, p105_art_phys)
            loaded_p105 = io_mod.read_response_symmetry_artifact(opened_p105)
            parsed_p105 =
                WannierNLQG.WannierNLQGResponses.Runtime._parse_artifact_wannier_representation(
                    loaded_p105,
                    num_orb_p105,
                )
            @test parsed_p105.present === true
            @test parsed_p105.valid === true
            @test !isempty(parsed_p105.ops)
        end
        p105_qual_report = joinpath(p105_root, "p105_qual_report.json")
        SymmetryModule.qualify_response_symmetry_wannier_frame(
            p105_art_link;
            win_file = win_path,
            amn_file = amn_path,
            chk_file = chk_path,
            mmn_file = mmn_path,
            tb_file = tb_path,
            output_file = p105_qual_report,
            overwrite = true,
        )
        @test isfile(p105_qual_report)

        # P2-04 + P1-4: Cross-directory qualification (including via a symlinked parent directory)
        # rewrites relative sidecar paths canonically and preserves readback from both physical
        # and symlinked paths.
        mkpath(out_dir)
        out_dir_link = joinpath(dir, "out_dir_link")
        symlink(out_dir, out_dir_link)
        report_out = joinpath(out_dir_link, "sub_run", "qualification_report.json")
        qual_art_out = joinpath(out_dir_link, "sub_run", "qualified_response_symmetry.json")
        qual_res = SymmetryModule.qualify_response_symmetry_wannier_frame(
            sidecar_art;
            win_file = win_path,
            amn_file = amn_path,
            chk_file = chk_path,
            mmn_file = mmn_path,
            tb_file = tb_path,
            output_file = report_out,
            qualified_artifact_file = qual_art_out,
            overwrite = false,
        )
        physical_qual_art = joinpath(out_dir, "sub_run", "qualified_response_symmetry.json")
        @test isfile(report_out) && isfile(qual_art_out) && isfile(physical_qual_art)
        @test qual_res["qualified_artifact"]["path"] == basename(qual_art_out)
        qual_json = JSON3.read(read(physical_qual_art, String), Dict{String, Any})
        rewritten_rel = qual_json["symmetry"]["wannier_representation"]["file"]
        @test !occursin('\\', rewritten_rel)
        @test normpath(joinpath(dirname(realpath(physical_qual_art)), rewritten_rel)) ==
              realpath(orig_sidecar_abs)
        num_orb = io_mod.read_wannier_tb(tb_path).num_orbitals
        for opened_path in (physical_qual_art, qual_art_out)
            loaded_qual = io_mod.read_response_symmetry_artifact(opened_path)
            parsed_rep =
                WannierNLQG.WannierNLQGResponses.Runtime._parse_artifact_wannier_representation(
                    loaded_qual,
                    num_orb,
                )
            @test parsed_rep.present === true
            @test parsed_rep.valid === true
            @test !isempty(parsed_rep.ops)
        end

        # P2-04 + P1-5 negative: tampered, missing, or malformed sidecar fails fast BEFORE writing
        # or overwriting either a qualified artifact OR a report-only output_file.
        tampered_dir = joinpath(dir, "tampered_case")
        mkpath(tampered_dir)
        tampered_art = joinpath(tampered_dir, "art.json")
        tampered_sidecar = joinpath(tampered_dir, orig_rel_sidecar)
        cp(sidecar_art, tampered_art)
        write(tampered_sidecar, read(orig_sidecar_abs, String) * " ")
        existing_report = joinpath(out_dir, "existing_report.json")
        existing_report_bytes = Vector{UInt8}("{\"preserved\": true}\n")
        write(existing_report, existing_report_bytes)
        bad_qual = joinpath(out_dir, "should_not_exist_tampered_qual.json")
        @test_throws ArgumentError SymmetryModule.qualify_response_symmetry_wannier_frame(
            tampered_art;
            win_file = win_path,
            amn_file = amn_path,
            chk_file = chk_path,
            mmn_file = mmn_path,
            tb_file = tb_path,
            output_file = existing_report,
            qualified_artifact_file = bad_qual,
            overwrite = true,
        )
        @test read(existing_report) == existing_report_bytes
        @test !ispath(bad_qual)

        # Report-only tampered sidecar must also fail fast without overwriting existing_report.
        @test_throws ArgumentError SymmetryModule.qualify_response_symmetry_wannier_frame(
            tampered_art;
            win_file = win_path,
            amn_file = amn_path,
            chk_file = chk_path,
            mmn_file = mmn_path,
            tb_file = tb_path,
            output_file = existing_report,
            overwrite = true,
        )
        @test read(existing_report) == existing_report_bytes

        # Report-only missing sidecar must fail fast without overwriting existing_report.
        rm(tampered_sidecar)
        @test_throws ArgumentError SymmetryModule.qualify_response_symmetry_wannier_frame(
            tampered_art;
            win_file = win_path,
            amn_file = amn_path,
            chk_file = chk_path,
            mmn_file = mmn_path,
            tb_file = tb_path,
            output_file = existing_report,
            overwrite = true,
        )
        @test read(existing_report) == existing_report_bytes

        # Report-only malformed/missing sidecar digest must fail fast without overwriting existing_report.
        malformed_art = joinpath(tampered_dir, "malformed_digest_art.json")
        malformed_payload = JSON3.read(read(sidecar_art, String), Dict{String, Any})
        malformed_payload["symmetry"]["wannier_representation"]["sha256"] = "not-a-sha256"
        cp(orig_sidecar_abs, tampered_sidecar)
        open(malformed_art, "w") do io
            JSON3.pretty(io, malformed_payload)
            write(io, '\n')
        end
        @test_throws ArgumentError SymmetryModule.qualify_response_symmetry_wannier_frame(
            malformed_art;
            win_file = win_path,
            amn_file = amn_path,
            chk_file = chk_path,
            mmn_file = mmn_path,
            tb_file = tb_path,
            output_file = existing_report,
            overwrite = true,
        )
        @test read(existing_report) == existing_report_bytes
    end
end
