"""Shared mathematical objects, source I/O, symmetry and Wannier projection contracts."""
module WannierNLQGBase

include("Core/Core.jl")
include("IO/IO.jl")
include("SymmetryFoundation/SymmetryFoundation.jl")
include("WannierProjection/WannierProjection.jl")
include("WannierContracts.jl")
include("BasePrecompileWorkload.jl")

end
