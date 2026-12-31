using PrecompileTools: @setup_workload, @compile_workload, workload_enabled
import MPI, LinearAlgebra, Serialization

const FIRST_USE_WORKLOAD_ENABLED = workload_enabled(@__MODULE__)

# Real calculations describe the ordinary call trees. The independent path
# registry and cold qualification remain broader than this implementation.
include("FirstUse/TinyVASPNativeInputs.jl")
include("FirstUse/RepresentativePublicWorkloads.jl")
include("ProjectionConfigurationFirstUseWorkload.jl")

# Checkpoint facade declaration ablation: the real owner reader workload is
# independently qualified through this same canonical public facade.
