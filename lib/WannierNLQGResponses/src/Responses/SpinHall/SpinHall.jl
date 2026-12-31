module SpinHall

using LinearAlgebra
using ...MatrixElements
using ..Responses: RESPONSE_CHARGE_C, RESPONSE_HBAR_JS, response_occupation

include("SpinHallKernels.jl")

export SPIN_HALL_KPOINT_PREFACTOR_SI,
    SPIN_HALL_HBAR_OVER_E_OHM_CM_TO_HBAR_OVER_2E_S_M,
    SPIN_HALL_QUANTUM_2D_HBAR_OVER_2E_S,
    SpinHallWorkerWorkspace,
    make_spin_hall_worker_workspace,
    dc_spin_hall_kpoint!,
    ac_spin_hall_kpoint!,
    dc_spin_hall_conductivity_kpoint!,
    ac_spin_hall_conductivity_kpoint!

end
