module AcceptedStepReportChecks
using Test, WannierNLQG, JSON3
const W=WannierNLQG.Wannierization
ext=first(W._load_wannierization_extension!());
writer=ext.OperatorExport
root=mktempdir()
cfg=W.WannierizationConfig(
    input = W.WannierizationInputConfig(
        win_file = "fixture.win",
        eig_file = "fixture.eig",
        mmn_file = "fixture.mmn",
        num_wannier = 2,
    ),
    output = W.WannierizationOutputConfig(model_file = joinpath(root, "model.h5")),
    runtime = W.WannierizationRuntimeConfig(num_print_cycles = 1),
    checkpoint = W.WannierizationCheckpointConfig(num_dump_cycles = 0),
)
file=joinpath(root, "model.out");
io=open(file, "w")
@testset "Terminal snapshot report and JSON output" begin
    result=W.WannierizationResult(
        W.MAX_ITERATIONS,
        zeros(ComplexF64, 2, 2, 1),
        [0.25 0 0; 0 0.5 0],
        [0.1, 0.2],
        [W.WannierizationIteration(1, 1.0, 0.1, 0.0), W.WannierizationIteration(2, 1.1, 0.01, 0.0)],
        [
            W.WannierizationDiagnostic(
                :MAX_ITERATIONS_REACHED,
                :warning,
                "Localization reached its maximum accepted-step count without convergence.",
            ),
        ],
        Dict("stopping_reason"=>"MAX_ITERATIONS", "num_wannier"=>"2"),
        nothing,
        nothing,
    )
    artifacts=W.WannierizationArtifacts(wannierization_log = file)
    writer.write_wannierization_final(
        io,
        result,
        cfg,
        artifacts;
        wall_time = 0.5,
        allocated_bytes = 10,
        gc_time = 0.0,
        peak_rss_bytes = 100,
    )
    text=read(file, String);
    data=JSON3.read(read(joinpath(root, "model.json"), String))
    @test !occursin("[FILES]", text)
    @test !occursin("PHYSICS_HOLD", text) && !occursin("DIAGNOSTIC_ONLY", text)
    @test length(data.history)==2
    @test data.final.centers_cartesian_angstrom[1][1]==0.25
    @test data.final.spreads_angstrom2==[0.1, 0.2]
    @test data.validation.tb_symmetry.requested==false
    @test all(isascii, text)
    @test maximum(length, split(text, '\n'))<=104
end
close(io)
println("MODEL_REPORT_TESTS_COMPLETE")

end
