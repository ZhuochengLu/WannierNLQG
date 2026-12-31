"""Standalone opt-in ordinary and magnetic SAWF Wannier construction."""
module WannierNLQGWannier

import JSON3
import HDF5
import LinearAlgebra
import LinearAlgebra: I, mul!, norm, svd
import PrecompileTools: @setup_workload, @compile_workload
import WannierNLQGBase

const Core = WannierNLQGBase.Core
const IO = WannierNLQGBase.IO
const SymmetryFoundation = WannierNLQGBase.SymmetryFoundation
const WannierProjection = WannierNLQGBase.WannierProjection
const WannierContracts = WannierNLQGBase.WannierContracts
import WannierNLQGBase.SymmetryFoundation: target_representation

export construct_wannier_functions_fast,
    solve_wannier_functions_fast,
    FastWannierInput,
    FastStarGauge,
    FastUnitaryStarGauge,
    PDWFThresholdResolution,
    compute_band_projectabilities,
    solve_multi_otsu_projectability_thresholds,
    resolve_pdwf_windows

include("FastEngineTypes.jl")
include("FastEngineInputs.jl")
include("FastProjectability.jl")
include("FastSymmetry.jl")
include("FastFullBandLocalization.jl")
include("FastDisentanglement.jl")
include("FastTightBindingExport.jl")
include("FastEngineDriver.jl")
include("FastEnginePrecompile.jl")

end
