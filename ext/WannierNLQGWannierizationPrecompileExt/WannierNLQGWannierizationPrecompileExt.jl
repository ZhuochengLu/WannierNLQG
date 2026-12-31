module WannierNLQGWannierizationPrecompileExt

# Five-trigger (MPI+HDF5+JSON3+EzXML+Spglib) cross-sibling sysimage capture
# definitions ONLY (invoked explicitly via SystemImageWorkload.jl).
# Julia isolates sibling extensions of the same parent package during
# Pkg.precompile(), so Spglib-free ordinary/PDWF solver precompilation lives in
# 4-trigger WannierNLQGWannierizationExt
# (ext/WannierNLQGWannierizationExt/WannierizationExtFirstUsePrecompile.jl).
using WannierNLQG, MPI, HDF5, JSON3, EzXML, Spglib, LinearAlgebra
include("RepresentativeWannierWorkflowWorkload.jl")
include("RepresentativeSymmetrizationWorkloads.jl")

end
