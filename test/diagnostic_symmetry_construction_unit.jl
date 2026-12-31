isdefined(@__MODULE__, :InternalSolverFixture) ||
    include(joinpath(@__DIR__, "support", "InternalSolverFixture.jl"))
using Test
using LinearAlgebra
using HDF5
using WannierNLQG

@testset "standard projection centers preserve discrete symmetry" begin
    projection = WannierNLQG.WannierProjection
    operation_type = WannierNLQG.SymmetryFoundation.SymmetryOperation
    identity_rotation = Matrix{Int}(I, 3, 3)
    operations = [
        operation_type(identity_rotation, zeros(3), Float64.(identity_rotation)),
        operation_type(-identity_rotation, zeros(3), -Float64.(identity_rotation)),
    ]
    exact = [0.2 0.8; 0.0 0.0; 0.0 0.0]
    perturbed = copy(exact)
    perturbed[1, 2] += 1.0e-7
    frozen = copy(perturbed)
    records = NamedTuple[]
    @test_throws ArgumentError projection._map_projection_centers(
        perturbed,
        operations,
        1.0e-8;
        construction_policy = :strict,
    )
    indices, shifts = projection._map_projection_centers(
        perturbed,
        operations,
        1.0e-8;
        construction_policy = :standard,
        mapping_diagnostics = records,
    )
    @test indices == [1 2; 2 1]
    @test shifts[:, :, 2] == [-1 -1; 0 0; 0 0]
    @test perturbed == frozen
    @test_throws ArgumentError projection._map_projection_centers(
        reshape([0.25, 0.0, 0.0], 3, 1),
        operations,
        1.0e-8;
        construction_policy = :standard,
    )
    singleton_records = NamedTuple[]
    projection._map_projection_centers(
        zeros(3, 1),
        operations,
        1.0e-8;
        construction_policy = :standard,
        mapping_diagnostics = singleton_records,
    )
    @test all(record -> record.margin === nothing, singleton_records)
    @test count(record -> record.result == "FAIL", records) == 2
    @test all(record -> record.threshold == 1.0e-8, records)
    @test all(record -> record.margin > 0.0, records)
    @test any(record -> record.action == "CONTINUE_STANDARD", records)
    @test projection._map_projection_centers(
        exact,
        operations,
        1.0e-8;
        construction_policy = :standard,
    ) == (indices, shifts)
    ambiguous = [0.0 0.5; 0.0 0.0; 0.0 0.0]
    quarter = [operation_type(identity_rotation, [0.25, 0.0, 0.0], Float64.(identity_rotation))]
    @test_throws ArgumentError projection._map_projection_centers(
        ambiguous,
        quarter,
        1.0e-8;
        construction_policy = :standard,
    )
    @test_throws ArgumentError projection._map_projection_centers(
        fill(NaN, 3, 1),
        operations,
        1.0e-8;
        construction_policy = :standard,
    )
    invalid_shifts = copy(shifts)
    invalid_shifts[1, 1, 2] += 1
    @test_throws ArgumentError projection._validate_projection_center_group_mapping(
        operations,
        indices,
        invalid_shifts,
        1.0e-8,
    )
end

isdefined(Main, :QEPAWMatrixElementsTestSupport) ||
    include(joinpath(@__DIR__, "QEPAWMatrixElementsTestSupport.jl"))
using .QEPAWMatrixElementsTestSupport

@testset "standard orbital and plan quality retain finite full-rank maps" begin
    P = WannierNLQG.WannierProjection
    S = WannierNLQG.SymmetryFoundation
    identity_rotation = Matrix{Float64}(I, 3, 3)
    near_rotation = copy(identity_rotation)
    near_rotation[1, 1] += 1.0e-6
    records = NamedTuple[]
    @test_throws ArgumentError P._base_orbital_rotation(
        "d",
        near_rotation;
        construction_policy = :strict,
    )
    orbital = P._base_orbital_rotation(
        "d",
        near_rotation;
        construction_policy = :standard,
        mapping_diagnostics = records,
    )
    @test size(orbital) == (5, 5)
    @test all(isfinite, orbital)
    @test minimum(svdvals(orbital)) > 0.0
    @test any(record -> record.result == "FAIL", records)
    @test_throws ArgumentError P._orbital_rotation(
        "sp3",
        near_rotation,
        identity_rotation,
        identity_rotation;
        construction_policy = :strict,
    )
    hybrid = P._orbital_rotation(
        "sp3",
        near_rotation,
        identity_rotation,
        identity_rotation;
        construction_policy = :standard,
        mapping_diagnostics = records,
    )
    @test size(hybrid) == (4, 4)
    @test any(
        record -> record.code == "ORBITAL_SUBSPACE_UNITARITY_RESIDUAL" && record.result == "FAIL",
        records,
    )
    @test P._base_orbital_rotation("d", identity_rotation) ==
          P._base_orbital_rotation("d", identity_rotation; construction_policy = :standard)

    operations = [S.SymmetryOperation(Matrix{Int}(I, 3, 3), zeros(3), identity_rotation)]
    matrices = reshape(copy(hybrid), 4, 4, 1)
    shifts = zeros(Int, 3, 4, 1)
    @test_throws ArgumentError S.WannierSymmetryPlan(
        operations,
        matrices,
        shifts;
        construction_policy = :strict,
    )
    plan = S.WannierSymmetryPlan(
        operations,
        matrices,
        shifts;
        construction_policy = :standard,
        diagnostics = records,
    )
    @test plan.representation_matrices == matrices
    @test any(
        record ->
            record.code == "WANNIER_REPRESENTATION_UNITARITY_RESIDUAL" && record.result == "FAIL",
        records,
    )
    matrices[:, 1, 1] .= 0.0
    @test_throws ArgumentError S.WannierSymmetryPlan(
        operations,
        matrices,
        shifts;
        construction_policy = :standard,
    )
    matrices[1, 1, 1] = NaN
    @test_throws ArgumentError S.WannierSymmetryPlan(
        operations,
        matrices,
        shifts;
        construction_policy = :standard,
    )
end
@testset "native VASP full d-shell projection contract" begin
    W = WannierNLQG.Wannierization
    P = WannierNLQG.WannierProjection
    paw = first(W._load_wannierization_extension!()).PAWMatrixElements
    scale = inv(paw.VASP_PROJECTION_BOHR_ANGSTROM)
    @test [paw._vasp_projection_shell_indices("d", i) for i in 1:5] == [(2, i) for i in 1:5]
    @test_throws ArgumentError paw._vasp_projection_shell_indices("d", 6)
    @test_throws ArgumentError paw._vasp_projection_shell_indices("f", 1)
    @test_throws ArgumentError paw._build_vasp_projection_radial_spline(2, 2, scale, 400.0)
    radial = paw._build_vasp_projection_radial_spline(2, 1, scale, 400.0)
    @test radial(0.0) == 0.0
    for q in (0.5, 1.0, 3.0)
        # Exact Laplace integral of r^2 exp(-a*r) j_2(q*r), independent of quadrature.
        exact =
            8pi *
            scale^(3/2) *
            (3atan(q/scale)/q^3 - 3scale/(q^2*(scale^2+q^2)) - 2scale/(scale^2+q^2)^2)
        @test isapprox(radial(q), exact; rtol = 3e-6, atol = 1e-9)
    end
    for (shell, l, dim) in (("s", 0, 1), ("p", 1, 3), ("d", 2, 5))
        block = P.WannierProjectionBlock(
            "X",
            shell,
            zeros(3, 1),
            reshape(collect(1:dim), dim, 1),
            reshape(Matrix{Float64}(I, 3, 3), 3, 3, 1),
            false,
        )
        entry = paw.VASPProjectionEntry(
            1,
            l,
            1,
            scale,
            (0.0, 0.0, 0.0),
            (0, 0, 0),
            (1.0, 0.0, 0.0),
            (0.0, 0.0, 1.0),
            1,
            (0.0, 0.0, 1.0),
            1,
        )
        contract = paw.VASPProjectionContract(v"6.4.3", 400.0, :vasp_log_simpson_spline, [entry])
        q = [0.3, 0.4, 0.5]
        r = paw._vasp_projection_radial_spline(l, 1, scale, 400.0)(norm(q))
        values = paw._vasp_projection_orbital_values(block, q, contract, entry)
        if shell == "s"
            @test values == ComplexF64[r / sqrt(4pi)]
        elseif shell == "p"
            x, y, z = q ./ norm(q)
            @test values == ComplexF64.((-im) .* r .* (sqrt(3/(4pi)) .* [z, x, y]))
        else
            @test all(isreal, values)
            @test values == paw._vasp_projection_orbital_values(block, -q, contract, entry)
            @test isapprox(sum(abs2, values), r^2*5/(4pi); rtol = 1e-14)
            axial = paw._vasp_projection_orbital_values(block, [0.0, 0.0, 1.0], contract, entry)
            @test real(axial[1]) < 0.0
            @test axial[2:5] == zeros(ComplexF64, 4)
            @test paw._vasp_projection_orbital_values(block, zeros(3), contract, entry) ==
                  zeros(ComplexF64, 5)
            rows = paw._vasp_projection_basis_rows(P.WannierProjectionBasis([block], dim, false))
            @test getproperty.(rows, :magnetic_index) == collect(1:5)
            @test all(row->row.angular_momentum==2, rows)
        end
    end
end
@testset "native PAW metric validity is separate from residual quality" begin
    W = WannierNLQG.Wannierization
    WI = WannierNLQG.IO
    ext = first(W._load_wannierization_extension!())
    paw = ext.PAWMatrixElements
    workflow = ext.WorkflowOrchestration
    metric = ComplexF64[1.001 0.0; 0.0 0.999]
    retained = copy(metric)
    @test paw._paw_require_positive_band_metric(metric) === nothing
    @test metric == retained
    @test_throws ArgumentError paw._paw_require_positive_band_metric(ComplexF64[1 2; 2 1])
    @test_throws ArgumentError paw._paw_require_positive_band_metric(ComplexF64[1 0; 0 0])
    @test_throws ArgumentError paw._paw_require_positive_band_metric(ComplexF64[NaN 0; 0 1])
    @test_throws ArgumentError paw._paw_require_positive_band_metric(ComplexF64[Inf 0; 0 1])
    thresholds = W.VASPPAWParityThresholds()
    residual, _ = paw._paw_scoped_identity_residual(metric, trues(2))
    @test residual > thresholds.generalized_norm_max_absolute
    mmn = WI.WannierMMN(
        2,
        1,
        1,
        reshape(Matrix{ComplexF64}(I, 2, 2), 2, 2, 1, 1),
        ones(Int, 1, 1),
        zeros(Int, 3, 1, 1),
    )
    amn = WI.WannierAMN(2, 1, 2, reshape(Matrix{ComplexF64}(I, 2, 2), 2, 2, 1))
    for diagnostics in (
        ["VASP_PAW_GENERALIZED_NORM_QUALITY_FAILED: generalized norm gate failed"],
        ["VASP_PAW_RADIAL_Q_QUALITY_FAILED: radial Q gate failed"],
    )
        result=W.VASPPAWMatrixElementResult(
            mmn,
            amn,
            amn,
            nothing,
            nothing,
            nothing,
            0.0,
            0.0,
            1e-3,
            residual,
            false,
            diagnostics,
            Dict{String, String}(),
            Dict{String, String}(),
        )
        @test Base.invokelatest(
            workflow._require_native_vasp_paw_qualification,
            result,
            thresholds;
            construction_policy = :standard,
        ) === nothing
        @test_throws ArgumentError Base.invokelatest(
            workflow._require_native_vasp_paw_qualification,
            result,
            thresholds;
            construction_policy = :strict,
        )
        rows = Base.invokelatest(workflow._native_vasp_paw_gate_diagnostics, result, thresholds)
        @test length(rows) == 10
        bymetric = Dict(row.context["metric"] => row.context for row in rows)
        @test bymetric["radial_q_max_absolute"]["gate_result"] == "FAIL"
        @test bymetric["generalized_norm_max_absolute"]["gate_result"] == "FAIL"
        @test parse(Float64, bymetric["generalized_norm_max_absolute"]["threshold"]) ==
              thresholds.generalized_norm_max_absolute
        @test all(
            bymetric[key]["gate_result"] == "NOT_AVAILABLE" for
            key in ("mmn_max_absolute", "amn_max_absolute", "amn_max_principal_angle_rad")
        )
    end
end
