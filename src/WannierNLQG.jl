module WannierNLQG

# Captured compiler signatures and anonymous bindings belong to the 1.1.1 trace.
# The merged 1.2.0 semantic/API layout requires a fresh capture before activation.
# Other supported Julia versions retain portable bounded workloads and normal JIT.
const FIRST_USE_TRACE_COMPATIBLE = VERSION == v"1.11.2" && Base.pkgversion(@__MODULE__) == v"1.1.1"
const FIRST_USE_WORKLOAD_ARCHITECTURE = :public_representative

import WannierNLQGBase
import WannierNLQGResponses

const Core = WannierNLQGBase.Core
const IO = WannierNLQGBase.IO
const SymmetryFoundation = WannierNLQGBase.SymmetryFoundation
const WannierProjection = WannierNLQGBase.WannierProjection

const MatrixElements = WannierNLQGResponses.MatrixElements
const Responses = WannierNLQGResponses.Responses
include(joinpath(@__DIR__, "Symmetrization", "Symmetrization.jl"))
include(joinpath(@__DIR__, "Wannierization", "Wannierization.jl"))
include(joinpath(@__DIR__, "Runtime", "WorkflowRuntime.jl"))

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

SymmetryFoundation._set_symmetry_foundation_ext_host!(@__MODULE__)
WannierNLQGResponses.Runtime._set_producer_package!(@__MODULE__)
WannierNLQGResponses.Runtime._set_mpi_loaded_hook!(Runtime._sync_runtime_mpi_binding!)
if isdefined(WannierNLQGResponses.Runtime, :MPI)
    Runtime._sync_runtime_mpi_binding!(getproperty(WannierNLQGResponses.Runtime, :MPI))
end
WannierNLQGResponses.Runtime._set_workflow_input_handlers!(
    Runtime.resolve_workflow_input,
    Runtime.write_workflow_input_template,
)

# Restore host ports after deserializing the independent package images.
function __init__()
    SymmetryFoundation._set_symmetry_foundation_ext_host!(@__MODULE__)
    WannierNLQGResponses.Runtime._set_producer_package!(@__MODULE__)
    WannierNLQGResponses.Runtime._set_mpi_loaded_hook!(Runtime._sync_runtime_mpi_binding!)
    if isdefined(WannierNLQGResponses.Runtime, :MPI)
        Runtime._sync_runtime_mpi_binding!(getproperty(WannierNLQGResponses.Runtime, :MPI))
    end
    WannierNLQGResponses.Runtime._set_workflow_input_handlers!(
        Runtime.resolve_workflow_input,
        Runtime.write_workflow_input_template,
    )
end

include("FirstUsePrecompileWorkload.jl")

end
