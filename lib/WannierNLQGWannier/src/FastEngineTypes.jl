"""Parsed ordinary input geometry and solver controls; lattice rows are in Angstrom."""
struct FastWannierInput
    num_bands::Int
    num_wann::Int
    mp_grid::NTuple{3, Int}
    site_symmetry::Bool
    num_iter::Int
    conv_tol::Float64
    conv_window::Int
    dis_num_iter::Int
    dis_conv_tol::Float64
    dis_conv_window::Int
    dis_win_min::Float64
    dis_win_max::Float64
    dis_froz_min::Float64
    dis_froz_max::Float64
    dis_mix_ratio::Float64
    real_lattice::Matrix{Float64}
    reciprocal_lattice::Matrix{Float64}
    kpoints::Matrix{Float64}
end

"""Byte cursor with one reusable libc end pointer and an explicit readable bound."""
mutable struct FastAsciiCursor
    data::Vector{UInt8}
    position::Int
    limit::Int
    end_pointer::Base.RefValue{Ptr{UInt8}}
end

"""Geometry-only stencil plan shared by initialization, localization and export."""
struct FastStencilPlan
    b_cartesian::Array{Float64, 3}
    weights::Vector{Float64}
    shell_ids::Vector{Int}
    completeness_residual::Float64
end

"""Abstract gauge constraint policy dispatched in the localization kernel."""
abstract type AbstractFastGaugeSymmetry end

"""Unconstrained full-BZ localization gauge with zero symmetry overhead."""
struct FastUnconstrainedGauge <: AbstractFastGaugeSymmetry end

"""Precomputed magnetic k-star conjugators, stabilizers and affine center/spread maps."""
struct FastStarGauge <: AbstractFastGaugeSymmetry
    representation::SymmetryFoundation.BandRepresentation
    plan::SymmetryFoundation.WannierSymmetryPlan
    representatives::Vector{Int}
    representative_for::Vector{Int}
    counts::Vector{Int}
    conjugator::Array{ComplexF64, 3}
    stabilizers::Vector{Array{ComplexF64, 3}}
    center_linear::Matrix{Float64}
    center_offset::Vector{Float64}
    spread_linear::Matrix{Float64}
    symmetry_tolerance::Float64
    covariance_tolerance::Float64
    has_antiunitary::Bool
    star_antiunitary::BitVector
    stab_antiunitary::Vector{BitVector}
    stab_unitary_indices::Vector{Vector{Int}}
end

"""Compatibility name for the generalized magnetic star gauge."""
const FastUnitaryStarGauge = FastStarGauge

"""Owned gauge workspace; all line-search matrix and phase storage is allocated once."""
struct FastGaugeWorkspace
    frames::Array{ComplexF64, 3}
    trial_frames::Array{ComplexF64, 3}
    links::Array{ComplexF64, 4}
    trial_links::Array{ComplexF64, 4}
    left_batch::Matrix{ComplexF64}
    trial_diag::Array{ComplexF64, 3}
    grad_conj::Vector{ComplexF64}
    grad_inv_phase::Vector{ComplexF64}
    rotation::Array{ComplexF64, 3}
    gradient::Array{ComplexF64, 3}
    direction::Array{ComplexF64, 3}
    previous_direction::Array{ComplexF64, 3}
    eig_vals::Matrix{Float64}
    eig_vecs::Array{ComplexF64, 3}
    heev_work::Vector{ComplexF64}
    heev_rwork::Vector{Float64}
    heev_lwork::Int
    heev_info::Base.RefValue{LinearAlgebra.BlasInt}
    left::Matrix{ComplexF64}
    right::Matrix{ComplexF64}
    star_sum::Array{ComplexF64, 3}
    raw_left::Matrix{ComplexF64}
    cr::Matrix{ComplexF64}
    ct::Matrix{ComplexF64}
    phase::Array{Float64, 3}
    ref_phase::Array{ComplexF64, 3}
    centers::Matrix{Float64}
    center_raw::Matrix{Float64}
    center_delta::Matrix{Float64}
    phase_reference::Matrix{Float64}
    spreads::Vector{Float64}
    spread_raw::Vector{Float64}
end

"""Owned SMV frames, Z fields and prequeried Hermitian eigensolver scratch."""
struct FastDisentanglementWorkspace
    frames::Array{ComplexF64, 3}
    trial_frames::Array{ComplexF64, 3}
    m_free_free::Matrix{Matrix{ComplexF64}}
    z_const::Vector{Matrix{ComplexF64}}
    w_in::Vector{Matrix{ComplexF64}}
    const_frozen_omega::Float64
    has_frozen::Bool
    f_free::Vector{Matrix{ComplexF64}}
    z_curr::Vector{Matrix{ComplexF64}}
    z_prev::Vector{Matrix{ComplexF64}}
    neighbor_buf::Matrix{ComplexF64}
    zf_buf::Matrix{ComplexF64}
    eig_buf::Matrix{ComplexF64}
    eig_vals::Vector{Float64}
    heev_work::Vector{ComplexF64}
    heev_rwork::Vector{Float64}
    heev_lwork::Int
    heev_info::Base.RefValue{LinearAlgebra.BlasInt}
    outer::Vector{Vector{Int}}
    frozen::Vector{Vector{Int}}
    free::Vector{Vector{Int}}
end

"""Owned IBZ free-band Z fields and representation certificates for magnetic SAWF SMV."""
struct FastSawfDisentanglementWorkspace
    dw::FastDisentanglementWorkspace
    star_free::Vector{Matrix{ComplexF64}}
    stab_free::Vector{Array{ComplexF64, 3}}
    stab_antiunitary::Vector{BitVector}
    stab_unitary_indices::Vector{Vector{Int}}
    target_free_chars::Vector{Vector{ComplexF64}}
    z_star::Vector{Matrix{ComplexF64}}
    z_sym::Vector{Matrix{ComplexF64}}
    z_prev_ibz::Vector{Matrix{ComplexF64}}
    z_scratch1::Matrix{ComplexF64}
    z_scratch2::Matrix{ComplexF64}
    char_left::Matrix{ComplexF64}
    char_mat::Matrix{ComplexF64}
    cand_conj::Matrix{ComplexF64}
    symmetry_tolerance::Float64
    invariance_tolerance::Float64
    character_tolerance::Float64
end
