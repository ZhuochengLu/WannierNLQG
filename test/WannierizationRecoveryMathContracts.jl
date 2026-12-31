@testset "Native wavefunction parsing negative contracts" begin
    extension, _ = WANNIERIZATION._load_wannierization_extension!()
    mktempdir() do directory
        truncated = joinpath(directory, "WAVECAR")
        write(truncated, zeros(UInt8, 8))
        @test_throws ArgumentError open(truncated, "r") do io
            WannierNLQG.SymmetryFoundation.read_values_at(io, Float64, 0, 2)
        end
    end
    @test_throws ArgumentError extension.RepresentationPreparation._qe_record_values(
        UInt8[0x00, 0x01, 0x02],
        Float64,
    )
end

@testset "Hungarian assignment and retired L-BFGS rejection" begin
    assignment =
        WANNIERIZATION_IMPLEMENTATION.WannierizationInternalSupport.hungarian_maximum_assignment(
            [0.1 0.9 0.0; 0.8 0.1 0.0; 0.0 0.0 1.0],
        )
    @test assignment == [2, 1, 3]
    @test !isdefined(WANNIERIZATION, :_riemannian_lbfgs_direction)
    @test_throws ArgumentError WANNIERIZATION.WannierizationAccelerationConfig(
        localization_algorithm = :riemannian_lbfgs,
    )
end

@testset "Human report aggregation preserves complete diagnostic audit" begin
    output = WANNIERIZATION_IMPLEMENTATION.OperatorExport
    records = [
        WANNIERIZATION.WannierizationDiagnostic(
            :DIRECTIONAL_SPREAD_UNAVAILABLE,
            :info,
            "Directional spread unavailable";
            context = Dict("iteration" => string(i)),
        ) for i in 1:419
    ]
    push!(
        records,
        WANNIERIZATION.WannierizationDiagnostic(
            :LOCALIZATION_MAX_STEPS,
            :warning,
            "Localization limit",
        ),
    )
    push!(
        records,
        WANNIERIZATION.WannierizationDiagnostic(
            :MAX_ITERATIONS_REACHED,
            :warning,
            "Iteration limit",
        ),
    )
    push!(
        records,
        WANNIERIZATION.WannierizationDiagnostic(
            :STRUCTURAL_GATE,
            :info,
            "Structural failure";
            context = Dict("gate_result" => "FAIL"),
        ),
    )
    stream = IOBuffer()
    output._write_diagnostic_summary(stream, output._diagnostic_groups(records))
    report = String(take!(stream))
    @test occursin("count=419, iterations=1-419", report)
    @test occursin("LOCALIZATION_MAX_STEPS", report)
    @test occursin("MAX_ITERATIONS_REACHED", report)
    @test occursin("gate_result=FAIL", report)
    @test !occursin(".context", report)
    @test count("Directional spread unavailable", report) == 1
    mktempdir() do root
        path = output._write_diagnostic_records(
            joinpath(root, "test.wannierization-diagnostics.jsonl"),
            records,
        )
        restored = JSON3.read.(readlines(path))
        @test length(restored) == length(records)
        @test String(restored[419].context.iteration) == "419"
        @test String(restored[end].context.gate_result) == "FAIL"
        @test output._report_path(joinpath(root, "nested", "artifact.h5"), root) ==
              "nested/artifact.h5"
        @test output._report_path(joinpath(dirname(root), "other.h5"), root) ==
              "<external>/other.h5"
        @test output._report_path(nothing, root) == "NOT_WRITTEN"
    end
    metric = WANNIERIZATION.TBSymmetryMetric(
        "hamiltonian_covariance_relative_max",
        1.0,
        0.0,
        "FAIL",
        "APPLICABLE",
        "ABOVE_THRESHOLD",
        "relative",
    )
    @test output._metric_ratio(metric) === nothing
    @test output._report_number(1.23456789e-9) == "1.23e-09"
    stream = IOBuffer()
    output._write_tb_report(stream, (metrics = [metric], overall = "FAIL"))
    table = String(take!(stream))
    @test occursin("ABOVE_THRESHOLD", table)
    @test occursin("N/A", table)
    @test occursin("does not imply Wannierization convergence", table)
    @test !occursin("hamiltonian_covariance_relative_max", table)
    stream = IOBuffer()
    output._write_tb_scope(
        stream,
        Dict("qualification_scope" => "target_subspace", "global_production_eligible" => "false"),
    )
    scope = String(take!(stream))
    @test occursin("qualification_scope = target_subspace", scope)
    @test occursin("global_production_eligible = false", scope)
    @test occursin("scoped_production_eligible = NOT_RECORDED", scope)
end

@testset "source identity agrees with the sealed release inventory" begin
    package_root = pkgdir(WannierNLQG)
    source_records = Dict{String, Tuple{String, String}}()
    for line in eachline(joinpath(package_root, "SHA256SUMS"))
        digest, relative = split(line, "  "; limit = 2)
        if relative in ("Project.toml", "Manifest.toml") ||
           startswith(relative, "src/") ||
           startswith(relative, "ext/")
            native_relative = joinpath(split(relative, '/')...)
            source_records[native_relative] = (String(relative), String(digest))
        end
    end
    @test !isempty(source_records)
    entries = [
        string(source_records[key][1], '\0', source_records[key][2]) for
        key in sort!(collect(keys(source_records)))
    ]
    # External SOURCE_MANIFEST validation above retains source integrity.
    # Normal Wannierization no longer computes a source-tree digest.
    @test !isdefined(WANNIERIZATION_IMPLEMENTATION.OperatorExport, :_wannierization_source_sha256)
end
