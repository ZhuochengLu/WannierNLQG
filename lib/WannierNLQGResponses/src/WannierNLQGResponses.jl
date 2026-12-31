module WannierNLQGResponses

import WannierNLQGBase

const FIRST_USE_TRACE_COMPATIBLE = false
const Core = WannierNLQGBase.Core
const IO = WannierNLQGBase.IO
const SymmetryFoundation = WannierNLQGBase.SymmetryFoundation
const WannierProjection = WannierNLQGBase.WannierProjection

include(joinpath(@__DIR__, "MatrixElements", "MatrixElementsModule.jl"))
include(joinpath(@__DIR__, "Responses", "Responses.jl"))
include(joinpath(@__DIR__, "Runtime", "Runtime.jl"))

using .IO: read_linear_transport_result, read_orbital_magnetization_result, read_spin_hall_result

using .Runtime:
    TaskInputResolution,
    read_task_input,
    resolve_task_input,
    explain_task_input,
    write_task_input_template,
    init_template,
    list_tasks,
    write_task_input_resolution,
    run_task_input,
    TaskConfig,
    TaskSpec,
    Numerics,
    JerkParameters,
    THGParameters,
    TensorComponents,
    RunResult,
    ResponseQualificationResult,
    run,
    ModelInput,
    RealSpaceTBInput,
    AnalyticKInput,
    PointOrbitalSymmetryOperation,
    write_native_response_symmetry,
    BZMesh,
    KRegion,
    KSlice,
    KPath,
    automatic_kpath,
    UniformIntegration,
    HAdaptiveCubature,
    IntegrationDomain,
    IntegrationDomain2D,
    integrate_response,
    ExecutionOptions,
    OutputOptions,
    OpticalParameters,
    SeparateRelaxation,
    IntrinsicHallParameters,
    BerryMultipoleParameters,
    SpinHallParameters,
    ACSpinHallParameters,
    LinearTransportParameters,
    LinearOpticalResponseParameters,
    OrbitalMagnetizationParameters,
    SHGParameters,
    FiniteQOpticalParameters,
    GeometryParameters,
    BandParameters,
    BandSelection,
    TensorComponent,
    FullTensor,
    KSliceSelection

export TaskConfig,
    TaskInputResolution,
    read_task_input,
    resolve_task_input,
    explain_task_input,
    write_task_input_template,
    init_template,
    list_tasks,
    write_task_input_resolution,
    run_task_input,
    TaskSpec,
    Numerics,
    JerkParameters,
    THGParameters,
    TensorComponents,
    RunResult,
    ResponseQualificationResult,
    run,
    ModelInput,
    RealSpaceTBInput,
    AnalyticKInput,
    PointOrbitalSymmetryOperation,
    write_native_response_symmetry,
    BZMesh,
    KRegion,
    KSlice,
    KPath,
    automatic_kpath,
    UniformIntegration,
    HAdaptiveCubature,
    IntegrationDomain,
    IntegrationDomain2D,
    integrate_response,
    ExecutionOptions,
    OutputOptions,
    OpticalParameters,
    SeparateRelaxation,
    IntrinsicHallParameters,
    BerryMultipoleParameters,
    SpinHallParameters,
    ACSpinHallParameters,
    LinearTransportParameters,
    LinearOpticalResponseParameters,
    OrbitalMagnetizationParameters,
    SHGParameters,
    FiniteQOpticalParameters,
    GeometryParameters,
    BandParameters,
    BandSelection,
    TensorComponent,
    FullTensor,
    KSliceSelection
export read_linear_transport_result, read_orbital_magnetization_result, read_spin_hall_result

# Register the one-time MPI root MethodError diagnostic hint during single-threaded package initialization.
function __init__()
    Runtime._register_mpi_root_method_error_hint!()
    return nothing
end

include("ResponsesPrecompileWorkload.jl")

end
