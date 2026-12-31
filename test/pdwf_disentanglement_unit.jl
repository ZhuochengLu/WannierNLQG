using HDF5
using JSON3
using LinearAlgebra
using Random
using Test
using TOML
using WannierNLQG
import WannierNLQGWannier

isdefined(@__MODULE__, :WannierizationFixtureSupportLoaded) || begin
    isdefined(@__MODULE__, :synthetic_wannierization_fixture) ||
        include(joinpath(@__DIR__, "WannierizationFixtureSupport.jl"))
end
isdefined(@__MODULE__, :QEPAWMatrixElementsTestSupport) ||
    include(joinpath(@__DIR__, "QEPAWMatrixElementsTestSupport.jl"))
isdefined(@__MODULE__, :write_bounded_vasp_fixture) ||
    include(joinpath(@__DIR__, "VASPNativeTestSupport.jl"))

# Minimal pure-stdlib zero-based 3D array wrapper for one-based indexing guard checks.
struct PDWFZeroBasedArray3{T} <: AbstractArray{T, 3}
    data::Array{T, 3}
end
Base.size(a::PDWFZeroBasedArray3) = size(a.data)
Base.axes(a::PDWFZeroBasedArray3) = (
    Base.IdentityUnitRange(0:(size(a.data, 1) - 1)),
    Base.IdentityUnitRange(0:(size(a.data, 2) - 1)),
    Base.IdentityUnitRange(0:(size(a.data, 3) - 1)),
)
Base.getindex(a::PDWFZeroBasedArray3, i::Int, j::Int, k::Int) = a.data[i + 1, j + 1, k + 1]

# Build a periodic 4-band tight-binding Bloch crystal (2 target s/p-like bands,
# 1 entangled hybrid band, 1 weakly projected intruder band) on an nk x nk x nk mesh.
function _pdwf_entangled_crystal_fixture(grid::NTuple{3, Int} = (2, 2, 2))
    W = WannierNLQG.Wannierization
    WIO = WannierNLQG.IO
    SF = WannierNLQG.SymmetryFoundation
    WP = WannierNLQG.WannierProjection

    a = 4.0
    real_lattice = Matrix{Float64}(a * I, 3, 3)
    recip_lattice = 2.0 * pi * inv(transpose(real_lattice))
    nx, ny, nz = grid
    nk = nx * ny * nz
    kpoints = Matrix{Float64}(undef, nk, 3)
    k_index = Dict{NTuple{3, Int}, Int}()
    idx = 0
    for ix in 0:(nx - 1), iy in 0:(ny - 1), iz in 0:(nz - 1)
        idx += 1
        kpoints[idx, 1] = ix / nx
        kpoints[idx, 2] = iy / ny
        kpoints[idx, 3] = iz / nz
        k_index[(ix, iy, iz)] = idx
    end

    nb = 4
    nw = 2
    energies = Matrix{Float64}(undef, nb, nk)
    eigvecs = Array{ComplexF64, 3}(undef, nb, nb, nk)
    raw_amn = zeros(ComplexF64, nb, nw, nk)

    # Smooth periodic 4-band model with a k-dependent entanglement region and an
    # unprojected high-energy intruder band (band 4).
    for k in 1:nk
        kx, ky, kz = 2.0 * pi .* (kpoints[k, 1], kpoints[k, 2], kpoints[k, 3])
        c = cos(kx) + cos(ky) + cos(kz)
        s = sin(kx) + 0.5 * sin(ky)
        # Orbital 1 & 2 form the 2D target subspace; orbital 3 hybridizes with
        # orbital 2 smoothly across the BZ; orbital 4 is an unprojected intruder.
        e1 = -3.0 - 0.45 * c
        e2 = -0.5 + 0.35 * c
        e3 = 1.6 - 0.30 * c
        e4 = 5.5 + 0.25 * c
        v23 = 0.35 + 0.25 * (1.0 - cos(kx)) + 0.15im * s
        v14 = 0.04
        H = ComplexF64[
            e1 0.05 0.0 v14
            0.05 e2 v23 0.0
            0.0 conj(v23) e3 0.02
            v14 0.0 0.02 e4
        ]
        F = eigen(Hermitian(H))
        energies[:, k] .= F.values
        eigvecs[:, :, k] .= F.vectors
        # Project Bloch states onto the raw non-Lowdin atomic trial orbitals
        # (columns 1 and 2 of the orbital basis) with realistic normalization <= 1.
        for n in 1:nb, j in 1:nw
            raw_amn[n, j, k] = conj(F.vectors[j, n]) * 0.98
        end
    end

    # Build canonical 6-neighbor cubic finite-difference stencil and exact MMN overlaps.
    b_dirs = ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1))
    nn = 6
    neighbors = Matrix{Int}(undef, nn, nk)
    rec_shifts = zeros(Int, 3, nn, nk)
    mmn_data = Array{ComplexF64, 4}(undef, nb, nb, nn, nk)
    idx = 0
    for ix in 0:(nx - 1), iy in 0:(ny - 1), iz in 0:(nz - 1)
        idx += 1
        for (nb_i, (dx, dy, dz)) in enumerate(b_dirs)
            tx = mod(ix + dx, nx)
            ty = mod(iy + dy, ny)
            tz = mod(iz + dz, nz)
            sx = fld(ix + dx, nx)
            sy = fld(iy + dy, ny)
            sz = fld(iz + dz, nz)
            tgt = k_index[(tx, ty, tz)]
            neighbors[nb_i, idx] = tgt
            rec_shifts[1, nb_i, idx] = sx
            rec_shifts[2, nb_i, idx] = sy
            rec_shifts[3, nb_i, idx] = sz
            mmn_data[:, :, nb_i, idx] .= eigvecs[:, :, idx]' * eigvecs[:, :, tgt]
        end
    end

    structure = SF.CrystalStructure(real_lattice, ["X"], zeros(3, 1))
    geometry = W.WannierizationGeometry(structure, grid, kpoints)
    block = WP.WannierProjectionBlock(
        "X",
        "s",
        zeros(3, 1),
        reshape([1], 1, 1),
        reshape(Matrix{Float64}(I, 3, 3), 3, 3, 1),
        false,
    )
    block2 = WP.WannierProjectionBlock(
        "X",
        "pz",
        zeros(3, 1),
        reshape([2], 1, 1),
        reshape(Matrix{Float64}(I, 3, 3), 3, 3, 1),
        false,
    )
    basis = WP.WannierProjectionBasis([block, block2], nw, false)
    eig = WIO.WannierEIG(nb, nk, energies)
    mmn = WIO.WannierMMN(nb, nk, nn, mmn_data, neighbors, rec_shifts)
    amn = WIO.WannierAMN(nb, nk, nw, raw_amn)
    return (; structure, geometry, basis, eig, mmn, amn, real_lattice, recip_lattice, kpoints, grid)
end

# Write external EIG/MMN/AMN files from a synthetic fixture into dir.
function _write_pdwf_external_files(dir::AbstractString, fx)
    WIO = WannierNLQG.IO
    eig_file = joinpath(dir, "case.eig")
    mmn_file = joinpath(dir, "case.mmn")
    amn_file = joinpath(dir, "case.amn")
    nb, nk = size(fx.eig.data)
    open(eig_file, "w") do io
        for k in 1:nk, b in 1:nb
            println(io, b, " ", k, " ", repr(fx.eig.data[b, k]))
        end
    end
    WIO.write_wannier_mmn(mmn_file, fx.mmn)
    open(amn_file, "w") do io
        println(io, "synthetic pdwf raw amn")
        println(io, nb, " ", nk, " ", fx.amn.num_wannier)
        for k in 1:nk, j in 1:fx.amn.num_wannier, b in 1:nb
            val = fx.amn.data[b, j, k]
            println(io, b, " ", j, " ", k, " ", repr(real(val)), " ", repr(imag(val)))
        end
    end
    return (; eig_file, mmn_file, amn_file)
end

# Build an inversion-symmetric 4-band -> 2-Wannier SAWF fixture with a 2-fold
# degenerate multiplet (bands 1 and 2 share block_label=1 and have off-diagonal
# unitary mixing under inversion).
function _pdwf_sawf_multiplet_fixture(; split_multiplet::Bool)
    W = WannierNLQG.Wannierization
    WIO = WannierNLQG.IO
    SF = WannierNLQG.SymmetryFoundation
    WP = WannierNLQG.WannierProjection

    a = 4.0
    real_lattice = Matrix{Float64}(a * I, 3, 3)
    recip_lattice = 2.0 * pi * inv(transpose(real_lattice))
    grid = (2, 1, 1)
    kpoints = [0.0 0.0 0.0; 0.5 0.0 0.0]
    nk = 2
    nb = 4
    nw = 2

    op_id = SF.SymmetryOperation(Matrix{Int}(I, 3, 3), zeros(3), Matrix{Float64}(I, 3, 3))
    op_inv = SF.SymmetryOperation(-Matrix{Int}(I, 3, 3), zeros(3), -Matrix{Float64}(I, 3, 3))
    ops = [op_id, op_inv]

    # Bands 1 & 2 are exactly degenerate at -1.0 eV; bands 3 & 4 are distinct at +1.0 and +3.0 eV.
    energies = Float64[
        -1.0 -1.0
        -1.0 -1.0
        1.0 1.0
        3.0 3.0
    ]
    block_labels = Int[
        1 1
        1 1
        2 2
        3 3
    ]

    # Under inversion, bands (1, 2) mix via sigma_x = [0 1; 1 0], so any single-band
    # selection from {1, 2} breaks corepresentation closure unless BOTH 1 and 2 are chosen!
    B_inv = ComplexF64[
        0 1 0 0
        1 0 0 0
        0 0 1 0
        0 0 0 -1
    ]
    sewing = zeros(ComplexF64, nb, nb, 2, nk)
    for k in 1:nk
        sewing[:, :, 1, k] .= Matrix{ComplexF64}(I, nb, nb)
        sewing[:, :, 2, k] .= B_inv
    end
    kpoint_map = Int[1 2; 1 2]
    rec_shifts_rep = zeros(Int, 3, 2, nk)
    rec_shifts_rep[1, 2, 2] = -1

    representation = SF.BandRepresentation(
        "1.0",
        :synthetic,
        false,
        real_lattice,
        recip_lattice,
        grid,
        kpoints,
        energies,
        ops,
        kpoint_map,
        rec_shifts_rep,
        sewing,
        block_labels,
        [1, 2],
        [1, 2],
        [1, 1];
        conventions = Dict(
            "fourier" => "H(k)=sum_R exp(+2pi*i*k.R) H(R)",
            "requested_wannierization_mode" => "symmetry_adapted",
            "effective_wannierization_mode" => "symmetry_adapted",
            "representation_source" => "provided",
            "symmetry_constraints_applied" => "true",
        ),
        input_sha256 = Dict("fixture" => repeat("0", 64)),
    )

    # Two inversion-partner s-like orbitals at y = 0.25 and y = 0.75 so inversion swaps
    # the two sites with R_shift = (0, -1, 0) (phase = 1 on kx-only mesh), matching B_inv = sigma_x.
    sites = [
        0.0 0.0
        0.25 0.75
        0.0 0.0
    ]
    structure = SF.CrystalStructure(real_lattice, ["X", "X"], sites)
    block = WP.WannierProjectionBlock(
        "X",
        "s",
        sites,
        reshape([1, 2], 1, 2),
        cat(Matrix{Float64}(I, 3, 3), Matrix{Float64}(I, 3, 3); dims = 3),
        false,
    )
    basis = WP.WannierProjectionBasis([block], nw, false)
    plan = WP.build_wannier_symmetry_plan(basis, ops)

    # Build trivial 6-neighbor stencil on (2, 1, 1) mesh (matching synthetic_wannierization_fixture).
    mmn_data = zeros(ComplexF64, nb, nb, 6, nk)
    for k in 1:nk, n_idx in 1:6
        mmn_data[:, :, n_idx, k] .= Matrix{ComplexF64}(I, nb, nb)
    end
    neighbors = Int[2 1; 2 1; 1 2; 1 2; 1 2; 1 2]
    rec_shifts_mmn = zeros(Int, 3, 6, nk)
    rec_shifts_mmn[1, 2, 1] = -1
    rec_shifts_mmn[1, 1, 2] = 1
    rec_shifts_mmn[2, 3, :] .= 1
    rec_shifts_mmn[2, 4, :] .= -1
    rec_shifts_mmn[3, 5, :] .= 1
    rec_shifts_mmn[3, 6, :] .= -1

    eig = WIO.WannierEIG(nb, nk, energies)
    mmn = WIO.WannierMMN(nb, nk, 6, mmn_data, neighbors, rec_shifts_mmn)

    # Construct raw AMN:
    # - When split_multiplet=true: band 1 has p=0.96 (frozen/outer), band 2 has p=0.04 (excluded!),
    #   band 3 has p=0.50 (outer), band 4 has p=0.02 (excluded) -> O_k={1,3}, F_k={1} splits (1,2)!
    # - When split_multiplet=false: bands 1 & 2 both have p=0.96 (frozen & closed under B_inv),
    #   band 3 has p=0.49 (outer & closed), band 4 has p=0.01 (excluded & closed)!
    raw_amn = zeros(ComplexF64, nb, nw, nk)
    for k in 1:nk
        if split_multiplet
            raw_amn[1, 1, k] = sqrt(0.96)
            raw_amn[2, 1, k] = sqrt(0.04)
            raw_amn[3, 2, k] = sqrt(0.50)
            raw_amn[4, 2, k] = sqrt(0.02)
        else
            raw_amn[1, 1, k] = sqrt(0.96)
            raw_amn[2, 2, k] = sqrt(0.96)
            raw_amn[3, 1, k] = sqrt(0.245)
            raw_amn[3, 2, k] = sqrt(0.245)
            raw_amn[4, 1, k] = sqrt(0.005)
            raw_amn[4, 2, k] = -sqrt(0.005)
        end
    end
    amn = WIO.WannierAMN(nb, nk, nw, raw_amn)
    geometry = W.WannierizationGeometry(structure, grid, kpoints)
    return (; representation, basis, plan, eig, mmn, amn, geometry)
end

@testset "PDWF raw pre-Lowdin projectability and physical bounds" begin
    # Verify exact p_{n,k} = sum_j |A_{n,j}^{(k)}|^2 on raw pre-Lowdin A (not polar/Lowdin U).
    raw = zeros(ComplexF64, 4, 2, 2)
    raw[:, :, 1] = ComplexF64[
        0.90 0.20im
        0.30 0.40
        0.10 0.05
        0.00 0.01
    ]
    raw[:, :, 2] = ComplexF64[
        0.70 0.70
        0.50 -0.50im
        0.02 0.00
        0.00 0.00
    ]
    p = WannierNLQGWannier.compute_band_projectabilities(raw)
    @test size(p) == (4, 2)
    @test p[1, 1] ≈ 0.90^2 + 0.20^2 atol = 1e-15
    @test p[2, 1] ≈ 0.30^2 + 0.40^2 atol = 1e-15
    @test p[3, 1] ≈ 0.10^2 + 0.05^2 atol = 1e-15
    @test p[4, 1] ≈ 0.01^2 atol = 1e-15
    @test p[1, 2] ≈ 0.98 atol = 1e-15
    @test p[2, 2] ≈ 0.50 atol = 1e-15

    # Confirm Lowdin orthogonalization A * (A'A)^(-1/2) distorts projectability distribution.
    F = svd(raw[:, :, 1])
    lowdin = F.U * F.Vt
    p_lowdin = vec(sum(abs2, lowdin; dims = 2))
    @test maximum(abs, p[:, 1] .- p_lowdin) > 0.1

    # Physical inter-site orbital overlap can yield p_nk > 1.0 while each |A_{nj}|^2 <= 1.0.
    overlap_raw = zeros(ComplexF64, 3, 2, 1)
    overlap_raw[1, 1, 1] = 0.80
    overlap_raw[1, 2, 1] = 0.80 # p = 1.28 > 1.0, each |A|^2 = 0.64 <= 1.0
    overlap_raw[2, 1, 1] = 0.50
    overlap_raw[3, 2, 1] = 0.10
    p_ov = WannierNLQGWannier.compute_band_projectabilities(overlap_raw)
    @test p_ov[1, 1] ≈ 1.28 atol = 1e-15

    # Reject non-finite AMN, unnormalized |A|^2 > 1.01, invalid shape, and 0-based arrays.
    bad_nan = copy(raw);
    bad_nan[1, 1, 1] = NaN
    err_nan = try
        WannierNLQGWannier.compute_band_projectabilities(bad_nan)
        nothing
    catch e
        e
    end
    @test err_nan isa ArgumentError && occursin("PDWF_NONFINITE_AMN", sprint(showerror, err_nan))

    bad_unnorm = copy(raw);
    bad_unnorm[1, 1, 1] = 1.2
    err_unnorm = try
        WannierNLQGWannier.compute_band_projectabilities(bad_unnorm)
        nothing
    catch e
        e
    end
    @test err_unnorm isa ArgumentError &&
          occursin("PDWF_UNNORMALIZED_PROJECTION", sprint(showerror, err_unnorm))

    @test_throws ArgumentError WannierNLQGWannier.compute_band_projectabilities(
        zeros(ComplexF64, 1, 2, 1),
    )
    @test_throws ArgumentError WannierNLQGWannier.compute_band_projectabilities(
        PDWFZeroBasedArray3(raw),
    )
end

@testset "PDWF pure-Julia deterministic multi-Otsu threshold selection" begin
    # 1. Clean trimodal distribution around {0.05, 0.50, 0.95}
    trimodal = vcat(fill(0.05, 30), fill(0.50, 30), fill(0.95, 30))
    res1 = WannierNLQGWannier.solve_multi_otsu_projectability_thresholds(trimodal)
    @test res1.otsu_class_mode == :three_class
    @test res1.otsu_num_bins == 256
    @test res1.otsu_occupied_bins == 3
    @test 0.05 < res1.dis_proj_min < 0.50
    @test 0.50 < res1.dis_proj_max < 0.95
    @test abs(res1.dis_proj_min - 0.275) < 0.01
    @test abs(res1.dis_proj_max - 0.725) < 0.01
    @test res1.otsu_between_class_variance > 0.1

    # Bit-exact determinism across repeated runs and arbitrary input permutations.
    rng = MersenneTwister(20261225)
    shuffled = trimodal[randperm(rng, length(trimodal))]
    res2 = WannierNLQGWannier.solve_multi_otsu_projectability_thresholds(shuffled)
    @test res1.dis_proj_min === res2.dis_proj_min
    @test res1.dis_proj_max === res2.dis_proj_max
    @test res1.otsu_between_class_variance === res2.otsu_between_class_variance

    # 2. Sharp bimodal distribution {0.05, 0.95} -> exact 2-class bimodal fallback
    bimodal = vcat(fill(0.05, 40), fill(0.95, 40))
    res_bi = WannierNLQGWannier.solve_multi_otsu_projectability_thresholds(bimodal)
    @test res_bi.otsu_class_mode == :two_class_bimodal
    @test res_bi.dis_proj_min === res_bi.dis_proj_max
    @test 0.05 < res_bi.dis_proj_min < 0.95
    @test abs(res_bi.dis_proj_min - 0.50) < 0.01

    # 3. Values > 1.0 (inter-site atomic overlap) map cleanly to top bin
    over_one = vcat(fill(0.02, 20), fill(0.48, 20), fill(1.18, 20))
    res_ov = WannierNLQGWannier.solve_multi_otsu_projectability_thresholds(over_one)
    @test res_ov.otsu_class_mode == :three_class
    @test 0.02 < res_ov.dis_proj_min < 0.48
    @test 0.48 < res_ov.dis_proj_max < 1.0

    # 4. Degenerate single-bin distribution fails fast
    err_deg = try
        WannierNLQGWannier.solve_multi_otsu_projectability_thresholds(fill(0.5, 12))
        nothing
    catch e
        e
    end
    @test err_deg isa ArgumentError &&
          occursin("PDWF_OTSU_DEGENERATE_DISTRIBUTION", sprint(showerror, err_deg))
end

@testset "PDWF exact window set algebra and fail-fast boundary guards" begin
    WIO = WannierNLQG.IO
    # 5 bands, 2 k-points, nw = 2
    energies = Float64[
        -4.0 -4.0   # band 1: energy frozen & high p
        -1.0 -1.0   # band 2: in E_out, medium p
        0.5 0.5   # band 3: in E_out, high p (frozen by P_froz)
        2.0 2.0   # band 4: in E_out, very low p (excluded by P_out)
        8.0 8.0   # band 5: outside E_out, low p (excluded by both)
    ]
    eig = WIO.WannierEIG(5, 2, energies)
    raw = zeros(ComplexF64, 5, 2, 2)
    for k in 1:2
        raw[1, 1, k] = sqrt(0.95)
        raw[2, 2, k] = sqrt(0.40)
        raw[3, 1, k] = sqrt(0.92)
        raw[4, 2, k] = sqrt(0.02)
        raw[5, 1, k] = sqrt(0.01)
    end

    # Exact set algebra: E_out = {1,2,3,4}, P_out(>=0.1) = {1,2,3} -> O = {1,2,3}
    # E_froz([-5,-3]) = {1}, X_froz = {(1,2)}, P_froz(>=0.9) = {1,3}
    # At k=1: F = {1,2,3} -> |F_1| = 3 > nw=2 -> MUST fail with PDWF_FROZEN_WINDOW_OVERFLOW!
    err_ovf = try
        WannierNLQGWannier.resolve_pdwf_windows(
            eig,
            2,
            -5.0,
            5.0,
            -5.0,
            -3.0,
            raw;
            frozen_states = [(1, 2)],
            dis_proj_min = 0.1,
            dis_proj_max = 0.9,
        )
        nothing
    catch e
        e
    end
    @test err_ovf isa ArgumentError &&
          occursin("PDWF_FROZEN_WINDOW_OVERFLOW", sprint(showerror, err_ovf))

    # Valid combination: E_out={1,2,3,4}, P_out={1,2,3} -> O={1,2,3};
    # E_froz={1}, P_froz(>=0.94)={1}, X_froz=[(2, 3)] -> F_1={1}, F_2={1,3}, both <= nw=2 and ⊆ O!
    resolved = WannierNLQGWannier.resolve_pdwf_windows(
        eig,
        2,
        -5.0,
        5.0,
        -5.0,
        -3.0,
        raw;
        frozen_states = [(2, 3)],
        dis_proj_min = 0.1,
        dis_proj_max = 0.94,
    )
    @test resolved.windows.outer == [[1, 2, 3], [1, 2, 3]]
    @test resolved.windows.frozen == [[1], [1, 3]]
    @test resolved.windows.free == [[2, 3], [2]]
    @test resolved.diagnostics["band_block_label_expansion_disabled"] == true
    @test resolved.diagnostics["excluded_sources"]["projectability_only"] == 2
    @test resolved.diagnostics["excluded_sources"]["energy_and_projectability"] == 2
    @test resolved.diagnostics["frozen_sources"]["multi_source"] == 2
    @test resolved.diagnostics["frozen_sources"]["explicit_states_only"] == 1

    # F_k ⊄ O_k: explicit frozen_state (1, 4) has p=0.02 < dis_proj_min=0.1 -> PDWF_WINDOW_CONTAINMENT_VIOLATION
    err_cont = try
        WannierNLQGWannier.resolve_pdwf_windows(
            eig,
            2,
            -5.0,
            5.0,
            Inf,
            -Inf,
            raw;
            frozen_states = [(1, 4)],
            dis_proj_min = 0.1,
            dis_proj_max = 0.94,
        )
        nothing
    catch e
        e
    end
    @test err_cont isa ArgumentError &&
          occursin("PDWF_WINDOW_CONTAINMENT_VIOLATION", sprint(showerror, err_cont))

    # F_k ⊄ O_k via P_froz outside E_out (manual dis_proj_max only, band 1 outside E_out)
    err_cont2 = try
        WannierNLQGWannier.resolve_pdwf_windows(eig, 2, -2.0, 5.0, Inf, -Inf, raw; dis_proj_max = 0.94)
        nothing
    catch e
        e
    end
    @test err_cont2 isa ArgumentError &&
          occursin("PDWF_WINDOW_CONTAINMENT_VIOLATION", sprint(showerror, err_cont2))

    # |O_k| < nw: dis_proj_min = 0.94 leaves only 1 band (< nw=2) -> PDWF_OUTER_WINDOW_UNDERFLOW
    err_und = try
        WannierNLQGWannier.resolve_pdwf_windows(eig, 2, -5.0, 5.0, Inf, -Inf, raw; dis_proj_min = 0.94)
        nothing
    catch e
        e
    end
    @test err_und isa ArgumentError &&
          occursin("PDWF_OUTER_WINDOW_UNDERFLOW", sprint(showerror, err_und))

    # Mutual exclusivity & bounds validation
    err_conf = try
        WannierNLQGWannier.resolve_pdwf_windows(
            eig,
            2,
            -5.0,
            5.0,
            Inf,
            -Inf,
            raw;
            dis_proj_min = 0.1,
            dis_proj_auto = true,
        )
        nothing
    catch e
        e
    end
    @test err_conf isa ArgumentError &&
          occursin("PDWF_THRESHOLD_CONFLICT", sprint(showerror, err_conf))

    err_order = try
        WannierNLQGWannier.resolve_pdwf_windows(
            eig,
            2,
            -5.0,
            5.0,
            Inf,
            -Inf,
            raw;
            dis_proj_min = 0.8,
            dis_proj_max = 0.2,
        )
        nothing
    catch e
        e
    end
    @test err_order isa ArgumentError &&
          occursin("PDWF_THRESHOLD_INVALID", sprint(showerror, err_order))
end

@testset "PDWF config validation across external and native QE/VASP routes" begin
    W = WannierNLQG.Wannierization
    SF = WannierNLQG.SymmetryFoundation
    fx = _pdwf_entangled_crystal_fixture((2, 2, 2))

    base_input = W.WannierizationInputConfig(
        wannierization_mode = :ordinary,
        geometry = fx.geometry,
        projection_basis = fx.basis,
        eig_file = "case.eig",
        mmn_file = "case.mmn",
        amn_file = "case.amn",
        num_wannier = 2,
    )

    # ProjectabilityDisentanglementInitialization requires auto or manual threshold
    missing_thr = W.WannierizationConfig(
        input = base_input,
        solver = W.WannierizationSolverConfig(
            initialization = :amn,
            initialization_backend = W.ProjectabilityDisentanglementInitialization(),
        ),
    )
    e1 = try
        W._validate_wannierization_config(missing_thr)
        nothing
    catch e
        e
    end
    @test e1 isa ArgumentError && occursin("PDWF_THRESHOLDS_REQUIRED", sprint(showerror, e1))

    # PAWSCDMInitialization + PDWF conflict
    scdm_conf = W.WannierizationConfig(
        input = W.replace_wannierization_input(base_input, (dis_proj_auto = true,)),
        solver = W.WannierizationSolverConfig(
            initialization = :amn,
            initialization_backend = W.PAWSCDMInitialization(),
            paw_scdm_input_hdf5 = "scdm.h5",
        ),
    )
    e2 = try
        W._validate_wannierization_config(scdm_conf)
        nothing
    catch e
        e
    end
    @test e2 isa ArgumentError && occursin("PDWF_BACKEND_CONFLICT", sprint(showerror, e2))

    # initialization=:random + PDWF rejected
    rand_conf = W.WannierizationConfig(
        input = W.replace_wannierization_input(base_input, (dis_proj_min = 0.1,)),
        solver = W.WannierizationSolverConfig(initialization = :random),
    )
    e3 = try
        W._validate_wannierization_config(rand_conf)
        nothing
    catch e
        e
    end
    @test e3 isa ArgumentError &&
          occursin("PROJECTABILITY_INPUT_PRECONDITION", sprint(showerror, e3))

    # Native wavefunction source admitted without amn_file
    qe_src = SF.QuantumEspressoWavefunctionSource("fake.save"; include_time_reversal = false)
    qe_cfg = W.WannierizationConfig(
        input = W.WannierizationInputConfig(
            wannierization_mode = :ordinary,
            geometry = fx.geometry,
            projection_basis = fx.basis,
            source = qe_src,
            eig_file = "case.eig",
            mmn_file = "case.mmn",
            amn_file = nothing,
            num_wannier = 2,
            dis_proj_auto = true,
        ),
        solver = W.WannierizationSolverConfig(
            initialization = :amn,
            initialization_backend = W.ProjectabilityDisentanglementInitialization(),
        ),
    )
    @test W._validate_wannierization_config(qe_cfg) === nothing

    # Native PAW source admitted without amn_file
    vasp_src = SF.VASPWavefunctionSource(
        "POSCAR",
        "WAVECAR";
        potcar_file = "POTCAR",
        outcar_file = "OUTCAR",
        include_time_reversal = false,
    )
    vasp_cfg = W.WannierizationConfig(
        input = W.WannierizationInputConfig(
            wannierization_mode = :ordinary,
            geometry = fx.geometry,
            projection_basis = fx.basis,
            source = vasp_src,
            matrix_elements = W.NativeVASPPAWMatrices(
                "topology.mmn";
                artifact_dir = "artifacts",
                require_oracle = false,
            ),
            eig_file = "case.eig",
            mmn_file = "case.mmn",
            amn_file = nothing,
            num_wannier = 2,
            dis_proj_min = 0.05,
            dis_proj_max = 0.90,
        ),
        solver = W.WannierizationSolverConfig(
            initialization = :amn,
            initialization_backend = W.ProjectabilityDisentanglementInitialization(),
        ),
    )
    @test W._validate_wannierization_config(vasp_cfg) === nothing
end

@testset "PDWF external EIG/MMN/AMN disentanglement, determinism, and 0.0 checkpoint/TOML roundtrip" begin
    W = WannierNLQG.Wannierization
    RT = WannierNLQG.Runtime
    fx = _pdwf_entangled_crystal_fixture((2, 2, 2))
    mktempdir() do dir
        files = _write_pdwf_external_files(dir, fx)

        # Class 1: non-PDWF baseline determinism (0.0 bit-for-bit)
        base_cfg(out_sub) = W.WannierizationConfig(
            input = W.WannierizationInputConfig(
                wannierization_mode = :ordinary,
                geometry = fx.geometry,
                projection_basis = fx.basis,
                eig_file = files.eig_file,
                mmn_file = files.mmn_file,
                amn_file = files.amn_file,
                num_wannier = 2,
                outer_min_ev = -10.0,
                outer_max_ev = 3.5,
                frozen_min_ev = -10.0,
                frozen_max_ev = -2.0,
            ),
            solver = W.WannierizationSolverConfig(
                initialization = :amn,
                stage_controls = W.WannierizationStageControls(
                    dis_num_iter = 80,
                    num_iter = 100,
                    dis_conv_tol = 1e-10,
                    conv_tol = 1e-10,
                ),
            ),
            output = W.WannierizationOutputConfig(model_file = joinpath(dir, out_sub, "model.h5")),
        )
        r_base1 = W.construct_wannier_functions(base_cfg("base1"))
        r_base2 = W.construct_wannier_functions(base_cfg("base2"))
        @test r_base1.status in (W.COMPLETED, W.MAX_ITERATIONS)
        @test r_base1.status == r_base2.status
        @test parse(Float64, r_base1.input_summary["hard_gate_isometry"]) < 1e-12
        @test maximum(abs, r_base1.v_matrix .- r_base2.v_matrix) == 0.0
        @test maximum(
            abs,
            r_base1.wannier_centers_cartesian .- r_base2.wannier_centers_cartesian,
        ) == 0.0
        @test maximum(abs, r_base1.spreads_angstrom2 .- r_base2.spreads_angstrom2) == 0.0
        @test !haskey(r_base1.input_summary, "pdwf_enabled")

        # Class 2 & 3: PDWF automatic multi-Otsu through construct_wannier_functions + checkpoint 0.0 readback
        ckpt_path = joinpath(dir, "pdwf_auto", "case.wannierization.h5")
        auto_cfg = W.WannierizationConfig(
            input = W.WannierizationInputConfig(
                wannierization_mode = :ordinary,
                geometry = fx.geometry,
                projection_basis = fx.basis,
                eig_file = files.eig_file,
                mmn_file = files.mmn_file,
                amn_file = files.amn_file,
                num_wannier = 2,
                dis_proj_auto = true,
            ),
            solver = W.WannierizationSolverConfig(
                initialization = :amn,
                initialization_backend = W.ProjectabilityDisentanglementInitialization(),
                stage_controls = W.WannierizationStageControls(
                    dis_num_iter = 80,
                    num_iter = 100,
                    dis_conv_tol = 1e-10,
                    conv_tol = 1e-10,
                ),
            ),
            checkpoint = W.WannierizationCheckpointConfig(checkpoint_hdf5 = ckpt_path),
            output = W.WannierizationOutputConfig(
                model_file = joinpath(dir, "pdwf_auto", "model.h5"),
            ),
        )
        r_auto = W.construct_wannier_functions(auto_cfg)
        @test r_auto.status == W.COMPLETED
        @test r_auto.input_summary["pdwf_enabled"] == "true"
        @test r_auto.input_summary["pdwf_threshold_mode"] == "auto_multi_otsu"
        @test r_auto.input_summary["pdwf_band_block_label_expansion_disabled"] == "true"
        p_min_auto = parse(Float64, r_auto.input_summary["pdwf_dis_proj_min"])
        p_max_auto = parse(Float64, r_auto.input_summary["pdwf_dis_proj_max"])
        @test 0.0 < p_min_auto <= p_max_auto < 1.0
        auto_log_path = r_auto.artifacts.wannierization_log
        @test auto_log_path !== nothing && isfile(auto_log_path)
        auto_log_text = read(auto_log_path, String)
        @test occursin("frozen_window_ev", auto_log_text)
        @test !occursin("(Inf, -Inf)", auto_log_text)
        @test occursin("$(p_min_auto) (auto)", auto_log_text)
        @test occursin("$(p_max_auto) (auto)", auto_log_text)
        auto_json_path = auto_log_path[1:(end - 4)] * ".json"
        @test isfile(auto_json_path)
        auto_json_obj = JSON3.read(read(auto_json_path, String))
        @test String(auto_json_obj.solver_configuration.initialization_backend.kind) ==
              "projectability_disentanglement"
        @test parse(Float64, r_auto.input_summary["hard_gate_isometry"]) < 1e-12
        @test parse(Float64, r_auto.input_summary["hard_gate_frozen"]) < 1e-12
        # Band 4 is the low-projectability intruder and must have zero weight in v_matrix.
        @test maximum(abs, r_auto.v_matrix[4, :, :]) == 0.0
        @test !any(r_auto.restart_state.included_bands[4, :])
        # Frozen band 1 eigenvalues must be reproduced by V_k' diag(E_k) V_k to < 1e-10 eV.
        for k in 1:size(fx.eig.data, 2)
            v = r_auto.v_matrix[:, :, k]
            h_eff = Hermitian(v' * Diagonal(fx.eig.data[:, k]) * v)
            evals = eigvals(h_eff)
            @test minimum(abs.(evals .- fx.eig.data[1, k])) < 1e-10
        end

        # Verify single finalized mask set consistency across diagnostics, summary, and checkpoint
        diag_obj = JSON3.read(r_auto.input_summary["pdwf_diagnostics_json"])
        @test diag_obj["threshold_mode"] == "auto_multi_otsu"
        @test diag_obj["excluded_sources"]["projectability_only"] ==
              count(!, r_auto.restart_state.included_bands)
        @test diag_obj["excluded_sources"]["projectability_only"] >= size(fx.eig.data, 2)
        @test diag_obj["excluded_sources"]["energy_only"] == 0
        @test diag_obj["excluded_sources"]["energy_and_projectability"] == 0
        expected_outer_def = WannierNLQG.SymmetryFoundation.qualification_mask_definition(
            r_auto.restart_state.included_bands,
        )
        @test r_auto.input_summary["disentanglement_outer_mask_definition"] == expected_outer_def

        # Checkpoint 0.0 lossless readback (value + exact IEEE-754 bytes)
        ckpt_loaded = W.read_wannierization_checkpoint_hdf5(ckpt_path)
        @test maximum(abs, ckpt_loaded.v_matrix .- r_auto.v_matrix) == 0.0
        @test reinterpret(UInt8, vec(ckpt_loaded.v_matrix)) ==
              reinterpret(UInt8, vec(r_auto.v_matrix))
        @test maximum(
            abs,
            ckpt_loaded.wannier_centers_cartesian .- r_auto.wannier_centers_cartesian,
        ) == 0.0
        @test reinterpret(UInt8, vec(ckpt_loaded.wannier_centers_cartesian)) ==
              reinterpret(UInt8, vec(r_auto.wannier_centers_cartesian))
        @test maximum(abs, ckpt_loaded.spreads_angstrom2 .- r_auto.spreads_angstrom2) == 0.0
        @test reinterpret(UInt8, vec(ckpt_loaded.spreads_angstrom2)) ==
              reinterpret(UInt8, vec(r_auto.spreads_angstrom2))
        @test ckpt_loaded.restart_state.included_bands == r_auto.restart_state.included_bands
        @test ckpt_loaded.input_summary["pdwf_dis_proj_min"] ==
              r_auto.input_summary["pdwf_dis_proj_min"]
        @test ckpt_loaded.input_summary["pdwf_dis_proj_max"] ==
              r_auto.input_summary["pdwf_dis_proj_max"]
        @test ckpt_loaded.input_summary["pdwf_diagnostics_json"] ==
              r_auto.input_summary["pdwf_diagnostics_json"]

        # TOML [windows] dis_proj_auto = true -> runtime effective_config.toml -> 0.0 bit-exact replay
        toml_path = joinpath(dir, "pdwf_auto.toml")
        rec1 = joinpath(dir, "records_auto")
        rec2 = joinpath(dir, "records_replay")
        open(toml_path, "w") do io
            TOML.print(
                io,
                Dict(
                    "workflow" => "wannierization",
                    "mode" => "ordinary",
                    "structure" => Dict(
                        "lattice_angstrom" =>
                            [collect(row) for row in eachrow(fx.real_lattice)],
                        "species" => ["X"],
                        "positions_fractional" => [[0.0, 0.0, 0.0]],
                    ),
                    "kmesh" => Dict(
                        "dimensions" => collect(fx.grid),
                        "points_fractional" => [collect(row) for row in eachrow(fx.kpoints)],
                    ),
                    "basis" => Dict("projections" => ["X:s", "X:pz"], "num_wannier" => 2),
                    "matrices" => Dict(
                        "eig_file" => "case.eig",
                        "mmn_file" => "case.mmn",
                        "amn_file" => "case.amn",
                    ),
                    "windows" => Dict("dis_proj_auto" => true),
                    "solver" => Dict(
                        "initialization" => "amn",
                        "initialization_backend" =>
                            Dict("kind" => "projectability_disentanglement"),
                        "dis_num_iter" => 80,
                        "num_iter" => 100,
                        "dis_conv_tol" => 1e-10,
                        "conv_tol" => 1e-10,
                    ),
                    "output" => Dict(
                        "model_file" => "toml_run1/model.h5",
                        "checkpoint_hdf5" => "toml_run1/case.wannierization.h5",
                    ),
                ),
            )
        end
        parsed_auto = RT.read_task_input(toml_path)
        @test parsed_auto.metadata["runtime_pending"] ==
              ["windows.dis_proj_min", "windows.dis_proj_max"]
        res_toml1 = RT.run_task_input(parsed_auto; record_directory = rec1)
        @test res_toml1.status == W.COMPLETED
        eff_toml_path = joinpath(rec1, "effective_config.toml")
        @test isfile(eff_toml_path)
        eff_doc = TOML.parsefile(eff_toml_path)
        @test !haskey(eff_doc["windows"], "dis_proj_auto")
        @test eff_doc["windows"]["dis_proj_min"] === p_min_auto
        @test eff_doc["windows"]["dis_proj_max"] === p_max_auto

        # Replay effective_config.toml to a fresh model path and verify 0.0 bit-for-bit equality
        eff_doc["output"]["model_file"] = joinpath(dir, "toml_replay", "model.h5")
        eff_doc["output"]["checkpoint_hdf5"] =
            joinpath(dir, "toml_replay", "case.wannierization.h5")
        replay_toml = joinpath(dir, "replay_effective.toml")
        open(replay_toml, "w") do io
            TOML.print(io, eff_doc)
        end
        parsed_replay = RT.read_task_input(replay_toml)
        @test isempty(get(parsed_replay.metadata, "runtime_pending", String[]))
        @test parsed_replay.config.input.dis_proj_min === p_min_auto
        @test parsed_replay.config.input.dis_proj_max === p_max_auto
        res_toml2 = RT.run_task_input(parsed_replay; record_directory = rec2)
        @test res_toml2.status == W.COMPLETED
        @test maximum(abs, res_toml1.v_matrix .- res_toml2.v_matrix) == 0.0
        @test reinterpret(UInt8, vec(res_toml1.v_matrix)) ==
              reinterpret(UInt8, vec(res_toml2.v_matrix))
        @test maximum(
            abs,
            res_toml1.wannier_centers_cartesian .- res_toml2.wannier_centers_cartesian,
        ) == 0.0
        @test reinterpret(UInt8, vec(res_toml1.wannier_centers_cartesian)) ==
              reinterpret(UInt8, vec(res_toml2.wannier_centers_cartesian))
        @test maximum(abs, res_toml1.spreads_angstrom2 .- res_toml2.spreads_angstrom2) == 0.0
        @test reinterpret(UInt8, vec(res_toml1.spreads_angstrom2)) ==
              reinterpret(UInt8, vec(res_toml2.spreads_angstrom2))
    end
end

@testset "PDWF SAWF representation closure guard (explicit :symmetry_adapted and :auto)" begin
    W = WannierNLQG.Wannierization
    ext = first(W._load_wannierization_extension!())
    fast_mod = ext.FastWannierEngine

    # 1. Split degenerate multiplet -> band_block_labels auto-expansion MUST stay disabled,
    #    and BOTH :symmetry_adapted and :auto MUST fail-fast with REPRESENTATION_INCOMPATIBLE
    #    even when compatibility_policy == :warn or :off!
    fx_split = _pdwf_sawf_multiplet_fixture(; split_multiplet = true)
    for req_mode in (:symmetry_adapted, :auto), pol in (:warn, :off, :strict)
        cfg = W.WannierizationConfig(
            input = W.WannierizationInputConfig(
                wannierization_mode = req_mode,
                geometry = fx_split.geometry,
                projection_basis = fx_split.basis,
                band_representation = fx_split.representation,
                eig_file = "split.eig",
                mmn_file = "split.mmn",
                amn_file = "split.amn",
                num_wannier = 2,
                compatibility_policy = pol,
                dis_proj_min = 0.2,
                dis_proj_max = 0.8,
            ),
            solver = W.WannierizationSolverConfig(
                initialization = :amn,
                initialization_backend = W.ProjectabilityDisentanglementInitialization(),
                stage_controls = W.WannierizationStageControls(dis_num_iter = 5, num_iter = 5),
            ),
        )
        res = fast_mod.solve_wannierization_config(
            cfg,
            fx_split.representation,
            fx_split.eig,
            fx_split.mmn,
            fx_split.plan;
            amn = fx_split.amn.data,
        )
        @test res.status == W.REPRESENTATION_INCOMPATIBLE
        @test res.input_summary["pdwf_sawf_closure_status"] == "FAILED"
        @test res.input_summary["pdwf_band_block_label_expansion_disabled"] == "true"
        @test any(d -> d.code == :PDWF_SAWF_CLOSURE_FAILED, res.diagnostics)
    end

    # Also verify full workflow entry (construct_wannier_functions) fails closed for split multiplet
    mktempdir() do dir
        files = _write_pdwf_external_files(dir, fx_split)
        for req_mode in (:symmetry_adapted, :auto)
            cfg = W.WannierizationConfig(
                input = W.WannierizationInputConfig(
                    wannierization_mode = req_mode,
                    geometry = fx_split.geometry,
                    projection_basis = fx_split.basis,
                    band_representation = fx_split.representation,
                    eig_file = files.eig_file,
                    mmn_file = files.mmn_file,
                    amn_file = files.amn_file,
                    num_wannier = 2,
                    compatibility_policy = :warn,
                    dis_proj_min = 0.2,
                    dis_proj_max = 0.8,
                ),
                solver = W.WannierizationSolverConfig(
                    initialization = :amn,
                    initialization_backend = W.ProjectabilityDisentanglementInitialization(),
                    stage_controls = W.WannierizationStageControls(dis_num_iter = 5, num_iter = 5),
                ),
                output = W.WannierizationOutputConfig(
                    model_file = joinpath(dir, string(req_mode), "model.h5"),
                ),
            )
            res = W.construct_wannier_functions(cfg)
            @test res.status == W.REPRESENTATION_INCOMPATIBLE
            @test res.input_summary["pdwf_sawf_closure_status"] == "FAILED"
            @test any(d -> d.code == :PDWF_SAWF_CLOSURE_FAILED, res.diagnostics)
        end
    end

    # 2. Closed multiplet & star-constant PDWF mask -> BOTH :symmetry_adapted and :auto PASS
    fx_closed = _pdwf_sawf_multiplet_fixture(; split_multiplet = false)
    mktempdir() do dir
        files = _write_pdwf_external_files(dir, fx_closed)
        for req_mode in (:symmetry_adapted, :auto)
            ckpt = joinpath(dir, string(req_mode) * ".wannierization.h5")
            cfg = W.WannierizationConfig(
                input = W.WannierizationInputConfig(
                    wannierization_mode = req_mode,
                    geometry = fx_closed.geometry,
                    projection_basis = fx_closed.basis,
                    band_representation = fx_closed.representation,
                    eig_file = files.eig_file,
                    mmn_file = files.mmn_file,
                    amn_file = files.amn_file,
                    num_wannier = 2,
                    compatibility_policy = :warn,
                    dis_proj_min = 0.2,
                    dis_proj_max = 0.8,
                ),
                solver = W.WannierizationSolverConfig(
                    initialization = :amn,
                    initialization_backend = W.ProjectabilityDisentanglementInitialization(),
                    stage_controls = W.WannierizationStageControls(
                        dis_num_iter = 10,
                        num_iter = 10,
                    ),
                ),
                checkpoint = W.WannierizationCheckpointConfig(checkpoint_hdf5 = ckpt),
                output = W.WannierizationOutputConfig(
                    model_file = joinpath(dir, string(req_mode), "model.h5"),
                ),
            )
            res = W.construct_wannier_functions(cfg)
            @test res.status == W.COMPLETED
            @test res.input_summary["pdwf_sawf_closure_status"] == "PASSED"
            @test parse(Float64, res.input_summary["hard_gate_isometry"]) < 1e-12
            @test parse(Float64, res.input_summary["hard_gate_frozen"]) < 1e-12
            @test parse(Float64, res.input_summary["hard_gate_covariance"]) < 1e-10
            @test maximum(abs, res.v_matrix[4, :, :]) == 0.0
            @test !any(res.restart_state.included_bands[4, :])
            loaded = W.read_wannierization_checkpoint_hdf5(ckpt)
            @test loaded.input_summary["disentanglement_outer_mask_definition"] ==
                  res.input_summary["disentanglement_outer_mask_definition"]
            @test loaded.input_summary["disentanglement_frozen_mask_definition"] ==
                  res.input_summary["disentanglement_frozen_mask_definition"]
        end
    end
end

@testset "PDWF native QE and native VASP projection generation routes" begin
    W = WannierNLQG.Wannierization
    WIO = WannierNLQG.IO
    SF = WannierNLQG.SymmetryFoundation
    RT = WannierNLQG.Runtime

    # 1. Native PAW/USPP wavefunction route (both manual and multi-Otsu auto PDWF)
    mktempdir() do dir
        f = QEPAWMatrixElementsTestSupport.write_qe_paw_fixture(
            dir;
            metric_kind = :norm_conserving,
            spinor = false,
            spinorbit = false,
        )
        # Upgrade synthetic wavefunction fixture to 3 bands (band 1 high-p s-like, band 2 medium-p,
        # band 3 zero-p intruder) with a valid 6-neighbor cubic stencil.
        shifts = Int[1 -1 0 0 0 0; 0 0 1 -1 0 0; 0 0 0 0 1 -1]
        h5open(joinpath(f.save_directory, "wfc1.hdf5"), "w") do h
            attributes(h)["ik"] = 1
            attributes(h)["xk"] = zeros(3)
            attributes(h)["ispin"] = 1
            attributes(h)["gamma_only"] = ".FALSE."
            attributes(h)["scale_factor"] = 1.0
            attributes(h)["ngw"] = 7
            attributes(h)["igwx"] = 7
            attributes(h)["npol"] = 1
            attributes(h)["nbnd"] = 3
            h["MillerIndices"] = hcat(zeros(Int, 3), shifts)
            miller_attributes = HDF5.attributes(h["MillerIndices"])
            miller_attributes["bg1"] = [1.0, 0.0, 0.0]
            miller_attributes["bg2"] = [0.0, 1.0, 0.0]
            miller_attributes["bg3"] = [0.0, 0.0, 1.0]
            # 3 orthonormal bands over 7 G-vectors:
            # band 1: localized s-like state across G=0 and G=+-e_i (high s-projectability,
            #         nonzero finite-b overlap M_{11} for localization),
            # band 2: orthogonal radial s-like state (moderate projectability),
            # band 3: antisymmetric dipole mode (exact zero s-orbital overlap -> p=0).
            evc = zeros(Float64, 14, 3)
            evc[1, 1] = 0.85
            c1_shell = sqrt(1.0 - 0.85^2) / sqrt(6.0)
            evc[1, 2] = sqrt(1.0 - 0.85^2)
            c2_shell = -0.85 / sqrt(6.0)
            for g in 2:7
                evc[2 * g - 1, 1] = c1_shell
                evc[2 * g - 1, 2] = c2_shell
            end
            evc[3, 3] = 1.0 / sqrt(2.0)
            evc[5, 3] = -1.0 / sqrt(2.0)
            h["evc"] = evc
        end
        xml_path = joinpath(f.save_directory, "data-file-schema.xml")
        xml_txt = read(xml_path, String)
        xml_txt = replace(xml_txt, "<nbnd>1</nbnd>" => "<nbnd>3</nbnd>")
        xml_txt = replace(
            xml_txt,
            r"<eigenvalues[^>]*>.*?</eigenvalues>"s => "<eigenvalues size=\"3\">-0.25 0.05 0.35</eigenvalues>",
        )
        write(xml_path, xml_txt)

        nnkp = read(f.nnkp_file, String)
        rows = join(["1 1 " * join(shifts[:, j], " ") for j in 1:6], "\n")
        nnkp = replace(
            nnkp,
            r"begin nnkpts.*?end nnkpts"s => "begin nnkpts\n6\n" * rows * "\nend nnkpts",
        )
        write(f.nnkp_file, nnkp)

        a = 2.0 * SF.BOHR_TO_ANGSTROM
        win = joinpath(dir, "qe_pdwf.win")
        eig = joinpath(dir, "qe_pdwf.eig")
        write(
            win,
            "num_wann=1\nmp_grid=1 1 1\nbegin unit_cell_cart\n$(a) 0 0\n0 $(a) 0\n0 0 $(a)\nend unit_cell_cart\nbegin kpoints\n0 0 0\nend kpoints\nbegin atoms_frac\nX 0 0 0\nend atoms_frac\nbegin projections\nX:s\nend projections\n",
        )
        write(
            eig,
            "1 1 $(-0.25 * SF.HARTREE_TO_EV)\n2 1 $(0.05 * SF.HARTREE_TO_EV)\n3 1 $(0.35 * SF.HARTREE_TO_EV)\n",
        )
        source =
            SF.QuantumEspressoWavefunctionSource(f.save_directory; include_time_reversal = false)
        qe_cfg = W.WannierizationConfig(
            input = W.WannierizationInputConfig(
                wannierization_mode = :ordinary,
                win_file = win,
                eig_file = eig,
                mmn_file = joinpath(dir, "qe_mats", "native_qe_paw.mmn"),
                source = source,
                matrix_elements = W.NativeQEPAWMatrices(
                    f.nnkp_file;
                    artifact_dir = joinpath(dir, "qe_mats"),
                    require_oracle = false,
                ),
                num_wannier = 1,
                dis_proj_auto = true,
            ),
            solver = W.WannierizationSolverConfig(
                initialization = :amn,
                initialization_backend = W.ProjectabilityDisentanglementInitialization(),
                stage_controls = W.WannierizationStageControls(dis_num_iter = 5, num_iter = 5),
            ),
            output = W.WannierizationOutputConfig(model_file = joinpath(dir, "qe_out", "model.h5")),
        )
        qe_res = W.construct_wannier_functions(qe_cfg)
        @test qe_res.status == W.COMPLETED
        @test qe_res.input_summary["pdwf_enabled"] == "true"
        @test qe_res.input_summary["pdwf_threshold_mode"] == "auto_multi_otsu"
        @test qe_res.input_summary["matrix_element_source"] == "native_qe_paw"
        # Band 3 has zero s-projection and must be excluded by PDWF.
        @test !qe_res.restart_state.included_bands[3, 1]
        @test abs(qe_res.v_matrix[3, 1, 1]) == 0.0

        # P1-01: Native PAW/USPP provenance HDF5 must record the exact same finalized PDWF masks.
        qe_prov = joinpath(dir, "qe_mats", "native_qe_paw.provenance.h5")
        @test isfile(qe_prov)
        h5open(qe_prov, "r") do h
            @test haskey(h, "qualification_scope")
            qs = h["qualification_scope"]
            @test String(read(attributes(qs)["outer_mask_definition"])) ==
                  qe_res.input_summary["disentanglement_outer_mask_definition"]
            @test String(read(attributes(qs)["frozen_mask_definition"])) ==
                  qe_res.input_summary["disentanglement_frozen_mask_definition"]
            @test BitMatrix(read(qs["outer_mask"]) .!= 0) == qe_res.restart_state.included_bands
            @test !Bool(read(qs["outer_mask"])[3, 1])
        end

        # P1-04: File-topology native wavefunction PDWF must reject mismatched external EIG.
        bad_qe_eig = joinpath(dir, "qe_pdwf_mismatch.eig")
        write(bad_qe_eig, "1 1 -10.0\n2 1 0.05\n3 1 9.0\n")
        bad_qe_cfg = W.WannierizationConfig(
            input = W.WannierizationInputConfig(
                wannierization_mode = :ordinary,
                win_file = win,
                eig_file = bad_qe_eig,
                mmn_file = joinpath(dir, "qe_mats_bad", "native_qe_paw.mmn"),
                source = source,
                matrix_elements = W.NativeQEPAWMatrices(
                    f.nnkp_file;
                    artifact_dir = joinpath(dir, "qe_mats_bad"),
                    require_oracle = false,
                ),
                num_wannier = 1,
                dis_proj_auto = true,
            ),
            solver = W.WannierizationSolverConfig(
                initialization = :amn,
                initialization_backend = W.ProjectabilityDisentanglementInitialization(),
                stage_controls = W.WannierizationStageControls(dis_num_iter = 2, num_iter = 2),
            ),
            output = W.WannierizationOutputConfig(
                model_file = joinpath(dir, "qe_bad_out", "model.h5"),
            ),
        )
        bad_qe_res = W.construct_wannier_functions(bad_qe_cfg)
        @test bad_qe_res.status == W.INVALID_INPUT
        @test any(d -> occursin("NATIVE_QE_EIG_SOURCE_MISMATCH", d.message), bad_qe_res.diagnostics)

        # Also exercise normalized native wavefunction TOML entry with [windows] dis_proj_auto = true
        qe_toml = joinpath(dir, "native_qe_pdwf.toml")
        open(qe_toml, "w") do io
            TOML.print(
                io,
                Dict(
                    "workflow" => "wannierization",
                    "mode" => "ordinary",
                    "source" => Dict(
                        "kind" => "qe",
                        "save_directory" => basename(f.save_directory),
                        "include_time_reversal" => false,
                    ),
                    "kmesh" => Dict("dimensions" => [1, 1, 1]),
                    "basis" => Dict("projections" => ["X:s"], "num_wannier" => 1),
                    "windows" => Dict("dis_proj_auto" => true),
                    "solver" => Dict(
                        "initialization" => "amn",
                        "initialization_backend" =>
                            Dict("kind" => "projectability_disentanglement"),
                        "dis_num_iter" => 5,
                        "num_iter" => 5,
                    ),
                    "output" => Dict("model_file" => "qe_toml_out/model.h5"),
                ),
            )
        end
        qe_parsed = RT.read_task_input(qe_toml)
        @test qe_parsed.config.input.dis_proj_auto === true
        @test qe_parsed.metadata["runtime_pending"] ==
              ["windows.dis_proj_min", "windows.dis_proj_max"]
        qe_rec = joinpath(dir, "qe_toml_rec")
        qe_toml_res = RT.run_task_input(qe_parsed; record_directory = qe_rec)
        @test qe_toml_res.status == W.COMPLETED
        @test isfile(joinpath(qe_rec, "effective_config.toml"))
        qe_eff = TOML.parsefile(joinpath(qe_rec, "effective_config.toml"))
        @test haskey(qe_eff["windows"], "dis_proj_min")
        @test haskey(qe_eff["windows"], "dis_proj_max")
        @test !haskey(qe_eff["windows"], "dis_proj_auto")

        # P1-02: pdwf_sawf TOML with [symmetry] symmetry_tolerance & operation_indices must produce
        # a directly re-readable and bit-exact replayable effective_config.toml without duplicate keys.
        sawf_toml = joinpath(dir, "native_qe_pdwf_sawf.toml")
        open(sawf_toml, "w") do io
            TOML.print(
                io,
                Dict(
                    "workflow" => "wannierization",
                    "mode" => "symmetry_adapted",
                    "source" => Dict(
                        "kind" => "qe",
                        "save_directory" => basename(f.save_directory),
                        "include_time_reversal" => false,
                    ),
                    "kmesh" => Dict("dimensions" => [1, 1, 1]),
                    "basis" => Dict("projections" => ["X:s"], "num_wannier" => 1),
                    "symmetry" => Dict("symmetry_tolerance" => 1.0e-5, "operation_indices" => [1]),
                    "windows" => Dict("dis_proj_auto" => true),
                    "solver" => Dict(
                        "initialization" => "amn",
                        "initialization_backend" =>
                            Dict("kind" => "projectability_disentanglement"),
                        "dis_num_iter" => 5,
                        "num_iter" => 5,
                    ),
                    "output" => Dict("model_file" => "qe_sawf_out1/model.h5"),
                ),
            )
        end
        sawf_parsed = RT.read_task_input(sawf_toml)
        sawf_rec1 = joinpath(dir, "qe_sawf_rec1")
        sawf_res1 = RT.run_task_input(sawf_parsed; record_directory = sawf_rec1)
        @test sawf_res1.status == W.COMPLETED
        sawf_eff_path = joinpath(sawf_rec1, "effective_config.toml")
        @test isfile(sawf_eff_path)
        sawf_eff_doc = TOML.parsefile(sawf_eff_path)
        @test haskey(sawf_eff_doc["symmetry"], "symmetry_tolerance")
        @test haskey(sawf_eff_doc["symmetry"], "operation_indices")
        @test !haskey(sawf_eff_doc["input"], "symmetry_tolerance")
        @test !haskey(sawf_eff_doc["input"], "operation_indices")
        # Direct read_task_input on the emitted effective_config.toml must succeed cleanly.
        sawf_eff_read = RT.read_task_input(sawf_eff_path)
        @test isempty(get(sawf_eff_read.metadata, "runtime_pending", String[]))
        @test sawf_eff_read.config.input.symmetry_tolerance == 1.0e-5
        @test sawf_eff_read.config.input.operation_indices == [1]
        # Replay effective_config.toml into a fresh output directory and verify 0.0 bit-exactness.
        sawf_eff_doc["output"]["model_file"] = joinpath(dir, "qe_sawf_out2", "model.h5")
        delete!(sawf_eff_doc["output"], "native_matrix_directory")
        sawf_replay_path = joinpath(dir, "native_qe_pdwf_sawf_replay.toml")
        open(sawf_replay_path, "w") do io
            TOML.print(io, sawf_eff_doc)
        end
        sawf_replay_parsed = RT.read_task_input(sawf_replay_path)
        sawf_rec2 = joinpath(dir, "qe_sawf_rec2")
        sawf_res2 = RT.run_task_input(sawf_replay_parsed; record_directory = sawf_rec2)
        @test sawf_res2.status == W.COMPLETED
        @test maximum(abs, sawf_res1.v_matrix .- sawf_res2.v_matrix) == 0.0
        @test reinterpret(UInt8, vec(sawf_res1.v_matrix)) ==
              reinterpret(UInt8, vec(sawf_res2.v_matrix))
        @test maximum(
            abs,
            sawf_res1.wannier_centers_cartesian .- sawf_res2.wannier_centers_cartesian,
        ) == 0.0
        @test reinterpret(UInt8, vec(sawf_res1.wannier_centers_cartesian)) ==
              reinterpret(UInt8, vec(sawf_res2.wannier_centers_cartesian))
        @test maximum(abs, sawf_res1.spreads_angstrom2 .- sawf_res2.spreads_angstrom2) == 0.0
        @test reinterpret(UInt8, vec(sawf_res1.spreads_angstrom2)) ==
              reinterpret(UInt8, vec(sawf_res2.spreads_angstrom2))
    end

    # 2. Native PAW plane-wave route exercising raw pre-canonicalization AMN -> multi-Otsu PDWF -> solver
    mktempdir() do dir
        poscar = joinpath(dir, "POSCAR")
        wavecar = joinpath(dir, "WAVECAR")
        write(poscar, "pdwf vasp fixture\n1.0\n5 0 0\n0 5 0\n0 0 5\nX\n1\nDirect\n0 0 0\n")
        # At a = 5 A, ENCUT = 8.0 eV selects exactly 7 G-vectors at Gamma:
        # G = (0,0,0) [1], (1,0,0) [2], (-1,0,0) [3], (0,1,0) [4], (0,-1,0) [5],
        # (0,0,1) [6], (0,0,-1) [7].
        recl = 512
        open(wavecar, "w+") do io
            write(io, zeros(UInt8, 6 * recl))
            seek(io, 0)
            write(io, Float64[recl, 1, 45210]) # 1 spin channel, ComplexF64
            seek(io, recl)
            write(io, Float64[1, 3, 8.0, 5, 0, 0, 0, 5, 0, 0, 0, 5, 0])
            # k=1 header: ng=7, k=(0,0,0), 3 bands with eigenvalues (-2.0, 0.5, 3.0)
            seek(io, 2 * recl)
            write(io, Float64[7, 0.0, 0.0, 0.0, -2.0, 0.0, 1.0, 0.5, 0.0, 1.0, 3.0, 0.0, 0.0])
            c1 = sqrt(1.0 - 0.85^2) / sqrt(6.0)
            c2 = -0.85 / sqrt(6.0)
            band_coeffs = (
                ComplexF64[0.85, c1, c1, c1, c1, c1, c1],
                ComplexF64[sqrt(1.0 - 0.85^2), c2, c2, c2, c2, c2, c2],
                ComplexF64[0.0, 1.0 / sqrt(2.0), -1.0 / sqrt(2.0), 0.0, 0.0, 0.0, 0.0],
            )
            for (b, coeffs) in enumerate(band_coeffs)
                seek(io, (2 + b) * recl)
                write(io, coeffs)
            end
        end
        potcar = joinpath(dir, "POTCAR")
        write(
            potcar,
            replace(synthetic_potcar_block("X"; q0 = 0.0), "0.12 0.22 0.32" => "0.10 0.20 0.30"),
        )
        outcar = joinpath(dir, "OUTCAR")
        write(
            outcar,
            """
 vasp.6.3.0 synthetic
 NKPTS = 1 k-points in BZ NBANDS= 3
 ENCUT = 8.000 eV
 direct lattice vectors                 reciprocal lattice vectors
 5.0 0.0 0.0 0.2 0.0 0.0
 0.0 5.0 0.0 0.0 0.2 0.0
 0.0 0.0 5.0 0.0 0.0 0.2
 LOCPROJ orbitals
 1 0 1 1.890 0 0 0 1 0 0 0 0 1 1 0 0 1
 Computing AMN
""",
        )
        source = SF.VASPWavefunctionSource(
            poscar,
            wavecar;
            potcar_file = potcar,
            outcar_file = outcar,
            band_range = 1:3,
            spinor = false,
            include_time_reversal = false,
        )
        # Complete 6-neighbor cubic stencil at Gamma (1, 1, 1) mesh
        neighbors = ones(Int, 6, 1)
        rec_shifts = reshape(Int[1 -1 0 0 0 0; 0 0 1 -1 0 0; 0 0 0 0 1 -1], 3, 6, 1)
        topology = joinpath(dir, "topology.mmn")
        WIO.write_wannier_mmn(
            topology,
            WIO.WannierMMN(3, 1, 6, zeros(ComplexF64, 3, 3, 6, 1), neighbors, rec_shifts),
        )
        win = joinpath(dir, "vasp_pdwf.win")
        write(
            win,
            "num_wann=1\nmp_grid=1 1 1\nbegin unit_cell_cart\n5 0 0\n0 5 0\n0 0 5\nend unit_cell_cart\nbegin kpoints\n0 0 0\nend kpoints\nbegin atoms_frac\nX 0 0 0\nend atoms_frac\nbegin projections\nX:s\nend projections\n",
        )
        eig = joinpath(dir, "vasp_pdwf.eig")
        write(eig, "1 1 -2.0\n2 1 0.5\n3 1 3.0\n")
        vasp_cfg = W.WannierizationConfig(
            input = W.WannierizationInputConfig(
                wannierization_mode = :ordinary,
                win_file = win,
                eig_file = eig,
                mmn_file = topology,
                source = source,
                matrix_elements = W.NativeVASPPAWMatrices(
                    topology;
                    artifact_dir = joinpath(dir, "vasp_mats"),
                    require_oracle = false,
                ),
                num_wannier = 1,
                dis_proj_auto = true,
            ),
            solver = W.WannierizationSolverConfig(
                initialization = :amn,
                initialization_backend = W.ProjectabilityDisentanglementInitialization(),
                stage_controls = W.WannierizationStageControls(dis_num_iter = 5, num_iter = 5),
            ),
            output = W.WannierizationOutputConfig(
                model_file = joinpath(dir, "vasp_out", "model.h5"),
            ),
        )
        vasp_res = W.construct_wannier_functions(vasp_cfg)
        @test vasp_res.status == W.COMPLETED
        @test vasp_res.input_summary["pdwf_enabled"] == "true"
        @test vasp_res.input_summary["pdwf_threshold_mode"] == "auto_multi_otsu"
        @test vasp_res.input_summary["matrix_element_source"] == "native_vasp_paw"
        @test parse(Float64, vasp_res.input_summary["hard_gate_isometry"]) < 1e-12
        # Band 3 has exact zero s-projectability and must be excluded by PDWF.
        @test !vasp_res.restart_state.included_bands[3, 1]
        @test abs(vasp_res.v_matrix[3, 1, 1]) == 0.0

        # P1-01: Native PAW plane-wave provenance HDF5 must record the exact same finalized PDWF masks
        # (band 3 excluded, window_closure = projectability_disentanglement_no_block_expansion).
        vasp_prov = joinpath(dir, "vasp_mats", "native_paw.provenance.h5")
        @test isfile(vasp_prov)
        h5open(vasp_prov, "r") do h
            qs = h["qualification_scope"]
            @test String(read(attributes(qs)["outer_mask_definition"])) ==
                  vasp_res.input_summary["disentanglement_outer_mask_definition"]
            @test String(read(attributes(qs)["frozen_mask_definition"])) ==
                  vasp_res.input_summary["disentanglement_frozen_mask_definition"]
            @test String(read(attributes(qs)["window_closure"])) ==
                  "projectability_disentanglement_no_block_expansion"
            @test BitMatrix(read(qs["outer_mask"]) .!= 0) == vasp_res.restart_state.included_bands
            @test !Bool(read(qs["outer_mask"])[3, 1])
        end

        # P1-04: File-topology native PAW plane-wave PDWF must reject mismatched external EIG even when
        # no extra native operator outputs are requested.
        bad_vasp_eig = joinpath(dir, "vasp_pdwf_mismatch.eig")
        write(bad_vasp_eig, "1 1 -9.5\n2 1 0.5\n3 1 3.0\n")
        bad_vasp_cfg = W.WannierizationConfig(
            input = W.WannierizationInputConfig(
                wannierization_mode = :ordinary,
                win_file = win,
                eig_file = bad_vasp_eig,
                mmn_file = topology,
                source = source,
                matrix_elements = W.NativeVASPPAWMatrices(
                    topology;
                    artifact_dir = joinpath(dir, "vasp_mats_bad"),
                    require_oracle = false,
                ),
                num_wannier = 1,
                dis_proj_auto = true,
            ),
            solver = W.WannierizationSolverConfig(
                initialization = :amn,
                initialization_backend = W.ProjectabilityDisentanglementInitialization(),
                stage_controls = W.WannierizationStageControls(dis_num_iter = 2, num_iter = 2),
            ),
            output = W.WannierizationOutputConfig(
                model_file = joinpath(dir, "vasp_bad_out", "model.h5"),
            ),
        )
        bad_vasp_res = W.construct_wannier_functions(bad_vasp_cfg)
        @test bad_vasp_res.status == W.INVALID_INPUT
        @test any(
            d -> occursin("NATIVE_OPERATOR_VASP_EIG_SOURCE_MISMATCH", d.message),
            bad_vasp_res.diagnostics,
        )
    end
end

@testset "PDWF Round 1 hardening: input binding, nonfinite EIG, >64KiB HDF5, PAW augmentation, Fast checkpoint & runtime states" begin
    W = WannierNLQG.Wannierization
    WIO = WannierNLQG.IO
    SF = WannierNLQG.SymmetryFoundation
    RT = WannierNLQG.Runtime
    ext = first(W._load_wannierization_extension!())
    fast_mod = ext.FastWannierEngine
    wf_mod = ext.WorkflowOrchestration

    # P1-04: direct PDWF resolver rejects NaN / Inf in EIG.
    nan_eig = WIO.WannierEIG(2, 1, reshape(Float64[0.0, NaN], 2, 1))
    valid_amn = reshape(ComplexF64[0.95, 0.20], 2, 1, 1)
    @test_throws ArgumentError WannierNLQGWannier.resolve_pdwf_windows(
        nan_eig,
        1,
        -5.0,
        5.0,
        -Inf,
        Inf,
        valid_amn;
        dis_proj_min = 0.1,
    )
    nan_err = try
        WannierNLQGWannier.resolve_pdwf_windows(
            nan_eig,
            1,
            -5.0,
            5.0,
            -Inf,
            Inf,
            valid_amn;
            dis_proj_min = 0.1,
        )
        nothing
    catch e
        e
    end
    @test nan_err isa ArgumentError
    @test occursin("PDWF_NONFINITE_ENERGIES", sprint(showerror, nan_err))

    # P1-03: precomputed pdwf_resolved & compatibility_report binding + non-:full subgroup guard.
    fx_closed = _pdwf_sawf_multiplet_fixture(; split_multiplet = false)
    cfg_08 = W.WannierizationConfig(
        input = W.WannierizationInputConfig(
            wannierization_mode = :symmetry_adapted,
            geometry = fx_closed.geometry,
            projection_basis = fx_closed.basis,
            band_representation = fx_closed.representation,
            eig_file = "c.eig",
            mmn_file = "c.mmn",
            amn_file = "c.amn",
            num_wannier = 2,
            dis_proj_min = 0.2,
            dis_proj_max = 0.8,
        ),
        solver = W.WannierizationSolverConfig(
            initialization = :amn,
            initialization_backend = W.ProjectabilityDisentanglementInitialization(),
            stage_controls = W.WannierizationStageControls(dis_num_iter = 2, num_iter = 2),
        ),
    )
    resolved_08 = fast_mod.resolve_pdwf_config_windows(cfg_08, fx_closed.eig, fx_closed.amn)
    cfg_03 = W.reconfigure_wannierization(cfg_08; input = (dis_proj_max = 0.3,))
    stale_err = try
        fast_mod.solve_wannierization_config(
            cfg_03,
            fx_closed.representation,
            fx_closed.eig,
            fx_closed.mmn,
            fx_closed.plan;
            amn = fx_closed.amn.data,
            pdwf_resolved = resolved_08,
        )
        nothing
    catch e
        e
    end
    @test stale_err isa ArgumentError
    @test occursin("PDWF_PRECOMPUTED_INPUT_MISMATCH", sprint(showerror, stale_err))

    # Modified EIG with stale pdwf_resolved must also fail.
    mut_eig =
        WIO.WannierEIG(fx_closed.eig.num_bands, fx_closed.eig.num_kpts, fx_closed.eig.data .+ 0.01)
    @test_throws ArgumentError fast_mod.solve_wannierization_config(
        cfg_08,
        fx_closed.representation,
        mut_eig,
        fx_closed.mmn,
        fx_closed.plan;
        amn = fx_closed.amn.data,
        pdwf_resolved = resolved_08,
    )

    # Stale passed=true compatibility_report from closed masks cannot bypass live SAWF closure on split multiplet.
    fx_split = _pdwf_sawf_multiplet_fixture(; split_multiplet = true)
    stale_passing_report = ext.RepresentationPreparation.validate_band_representation_compatibility(
        fx_closed.representation,
        fx_closed.plan;
        outer_mask = resolved_08.outer_masks,
        frozen_mask = resolved_08.frozen_masks,
    )
    @test stale_passing_report.passed === true
    cfg_split = W.WannierizationConfig(
        input = W.WannierizationInputConfig(
            wannierization_mode = :symmetry_adapted,
            geometry = fx_split.geometry,
            projection_basis = fx_split.basis,
            band_representation = fx_split.representation,
            eig_file = "s.eig",
            mmn_file = "s.mmn",
            amn_file = "s.amn",
            num_wannier = 2,
            compatibility_policy = :warn,
            dis_proj_min = 0.2,
            dis_proj_max = 0.8,
        ),
        solver = W.WannierizationSolverConfig(
            initialization = :amn,
            initialization_backend = W.ProjectabilityDisentanglementInitialization(),
            stage_controls = W.WannierizationStageControls(dis_num_iter = 2, num_iter = 2),
        ),
    )
    res_forged = fast_mod.solve_wannierization_config(
        cfg_split,
        fx_split.representation,
        fx_split.eig,
        fx_split.mmn,
        fx_split.plan;
        amn = fx_split.amn.data,
        compatibility_report = stale_passing_report,
    )
    @test res_forged.status == W.REPRESENTATION_INCOMPATIBLE
    @test any(d -> d.code == :PDWF_SAWF_CLOSURE_FAILED, res_forged.diagnostics)

    # Non-:full subgroup (:identity) cannot bypass parent-group PDWF+SAWF closure failure in workflow.
    mktempdir() do dir
        files = _write_pdwf_external_files(dir, fx_split)
        cfg_sub = W.WannierizationConfig(
            input = W.WannierizationInputConfig(
                wannierization_mode = :symmetry_adapted,
                geometry = fx_split.geometry,
                projection_basis = fx_split.basis,
                band_representation = fx_split.representation,
                eig_file = files.eig_file,
                mmn_file = files.mmn_file,
                amn_file = files.amn_file,
                num_wannier = 2,
                compatibility_policy = :warn,
                dis_proj_min = 0.2,
                dis_proj_max = 0.8,
            ),
            solver = let base_s = W.WannierizationSolverConfig(
                    initialization = :amn,
                    initialization_backend = W.ProjectabilityDisentanglementInitialization(),
                    stage_controls = W.WannierizationStageControls(dis_num_iter = 2, num_iter = 2),
                )
                acc = W.WannierizationAccelerationConfig(constraint_operation_scope = :identity)
                W.WannierizationSolverConfig(
                    (
                        n === :acceleration ? acc : getfield(base_s, n) for
                        n in fieldnames(W.WannierizationSolverConfig)
                    )...,
                )
            end,
            output = W.WannierizationOutputConfig(model_file = joinpath(dir, "sub", "model.h5")),
        )
        res_sub = W.construct_wannier_functions(cfg_sub)
        @test res_sub.status == W.REPRESENTATION_INCOMPATIBLE
        @test res_sub.input_summary["pdwf_sawf_closure_status"] == "FAILED"
        @test any(d -> d.code == :PDWF_SAWF_CLOSURE_FAILED, res_sub.diagnostics)
    end

    # P1-05: >64 KiB dual PDWF masks (64 bands x 64 k-points -> >80 KiB per attribute) must roundtrip
    # cleanly through write_wannierization_checkpoint_hdf5 and read_wannierization_checkpoint_hdf5.
    mktempdir() do dir
        outer_64 = trues(64, 64)
        outer_64[60:64, :] .= false
        frozen_64 = falses(64, 64)
        frozen_64[1:12, :] .= true
        outer_def_64 = SF.qualification_mask_definition(outer_64)
        frozen_def_64 = SF.qualification_mask_definition(frozen_64)
        @test sizeof(outer_def_64) > 65536
        @test sizeof(frozen_def_64) > 65536
        summary_64 = Dict{String, String}(
            "engine" => "fast_wannier_engine_v1",
            "pdwf_enabled" => "true",
            "pdwf_threshold_mode" => "manual",
            "pdwf_dis_proj_min" => "0.1",
            "pdwf_dis_proj_max" => "0.85",
            "disentanglement_outer_mask_definition" => outer_def_64,
            "disentanglement_frozen_mask_definition" => frozen_def_64,
            "model_availability" => "CONVERGED",
            "tb_export_status" => "NOT_EXPORTED",
            "numerical_quality" => "CONVERGED_EXPORT_PATH",
            "model_qualification" => "COMPUTATION_READY",
            "construction_policy" => "standard",
            "ordinary_calculation_policy_version" => "1.0",
            "quality_review_recommended" => "false",
            "construction_quality_failed" => "false",
            "has_accepted_state" => "true",
        )
        big_res = W.WannierizationResult(
            W.COMPLETED,
            zeros(ComplexF64, 2, 1, 1),
            zeros(Float64, 1, 3),
            Float64[0.5],
            W.WannierizationIteration[],
            W.WannierizationDiagnostic[],
            summary_64,
            nothing,
            nothing,
            nothing,
            W.WannierizationArtifacts(),
            nothing,
        )
        big_ckpt = joinpath(dir, "big64x64.wannierization.h5")
        W.write_wannierization_checkpoint_hdf5(big_ckpt, big_res)
        loaded_64 = W.read_wannierization_checkpoint_hdf5(big_ckpt)
        @test loaded_64.input_summary["disentanglement_outer_mask_definition"] == outer_def_64
        @test loaded_64.input_summary["disentanglement_frozen_mask_definition"] == frozen_def_64
        h5open(big_ckpt, "r") do h
            @test String(
                WIO.read_hdf5_attribute_value(
                    attributes(h)["disentanglement_outer_mask_definition"],
                    HDF5,
                ),
            ) == outer_def_64
            @test String(
                WIO.read_hdf5_attribute_value(
                    attributes(h)["disentanglement_frozen_mask_definition"],
                    HDF5,
                ),
            ) == frozen_def_64
        end
    end

    # P2-01 & P2-02: Standalone Fast facade PDWF kwargs & qualification checkpoint persistence,
    # plus non-PDWF Fast NamedTuple and native-acceptance-input/2 backward compatibility.
    fx_ext = _pdwf_entangled_crystal_fixture((2, 2, 2))
    mktempdir() do dir
        files = _write_pdwf_external_files(dir, fx_ext)
        win_file = joinpath(dir, "case.win")
        open(win_file, "w") do io
            println(io, "num_wann = 2")
            println(io, "num_bands = 4")
            println(io, "mp_grid = 2 2 2")
            println(io, "begin unit_cell_cart")
            for row in eachrow(fx_ext.real_lattice)
                println(io, join(row, " "))
            end
            println(io, "end unit_cell_cart")
            println(io, "begin atoms_frac")
            println(io, "X 0.0 0.0 0.0")
            println(io, "end atoms_frac")
            println(io, "begin projections")
            println(io, "X:s")
            println(io, "X:pz")
            println(io, "end projections")
            println(io, "begin kpoints")
            for row in eachrow(fx_ext.kpoints)
                println(io, join(row, " "))
            end
            println(io, "end kpoints")
        end
        # Non-PDWF fast result omits PDWF NamedTuple keys (P2-02).
        fast_non = W.construct_wannier_functions_fast(;
            win_file,
            eig_file = files.eig_file,
            mmn_file = files.mmn_file,
            amn_file = files.amn_file,
            output_dir = joinpath(dir, "fast_non"),
            purpose = :performance,
            dis_num_iter = 2,
            num_iter = 2,
            write_model_h5 = false,
            write_summary_json = false,
        )
        @test !hasproperty(fast_non, :pdwf_resolution)
        @test !hasproperty(fast_non, :pdwf_diagnostics)

        # Two qualification runs with identical dis_proj_min but different dis_proj_max must
        # seal distinct disentanglement_frozen_mask_definition in their checkpoints (P2-01).
        fast_q1 = W.construct_wannier_functions_fast(;
            win_file,
            eig_file = files.eig_file,
            mmn_file = files.mmn_file,
            amn_file = files.amn_file,
            output_dir = joinpath(dir, "fast_q1"),
            purpose = :qualification,
            dis_proj_min = 0.05,
            dis_proj_max = 0.90,
            dis_num_iter = 5,
            num_iter = 5,
            write_model_h5 = false,
            write_summary_json = true,
        )
        fast_q2 = W.construct_wannier_functions_fast(;
            win_file,
            eig_file = files.eig_file,
            mmn_file = files.mmn_file,
            amn_file = files.amn_file,
            output_dir = joinpath(dir, "fast_q2"),
            purpose = :qualification,
            dis_proj_min = 0.05,
            dis_proj_max = 0.999,
            dis_num_iter = 5,
            num_iter = 5,
            write_model_h5 = false,
            write_summary_json = true,
        )
        ck1 = W.read_wannierization_checkpoint_hdf5(fast_q1.checkpoint_h5_path)
        ck2 = W.read_wannierization_checkpoint_hdf5(fast_q2.checkpoint_h5_path)
        @test ck1.input_summary["pdwf_enabled"] == "true"
        @test ck1.input_summary["pdwf_dis_proj_max"] == "0.9"
        @test ck2.input_summary["pdwf_dis_proj_max"] == "0.999"
        @test ck1.input_summary["disentanglement_outer_mask_definition"] != "NOT_SEALED"
        @test ck1.input_summary["disentanglement_frozen_mask_definition"] != "NOT_SEALED"
        @test ck1.input_summary["disentanglement_outer_mask_definition"] ==
              ck2.input_summary["disentanglement_outer_mask_definition"]
        @test ck1.input_summary["disentanglement_frozen_mask_definition"] !=
              ck2.input_summary["disentanglement_frozen_mask_definition"]

        # P2-02: non-PDWF native-acceptance-input/2 stream omits PDWF fields, matching 3311655.
        non_pdwf_cfg = W.WannierizationConfig(
            input = W.WannierizationInputConfig(
                wannierization_mode = :ordinary,
                geometry = fx_ext.geometry,
                projection_basis = fx_ext.basis,
                eig_file = files.eig_file,
                mmn_file = files.mmn_file,
                amn_file = files.amn_file,
                num_wannier = 2,
            ),
        )
        pdwf_cfg = W.reconfigure_wannierization(non_pdwf_cfg; input = (dis_proj_min = 0.1,))
        b_non = IOBuffer()
        b_pdwf = IOBuffer()
        wf_mod._write_native_acceptance_inputs(b_non, non_pdwf_cfg, fx_ext.basis, String[])
        wf_mod._write_native_acceptance_inputs(b_pdwf, pdwf_cfg, fx_ext.basis, String[])
        s_non = String(take!(b_non))
        s_pdwf = String(take!(b_pdwf))
        @test !occursin("dis_proj_min", s_non)
        @test !occursin("dis_proj_auto", s_non)
        @test occursin("dis_proj_min", s_pdwf)
        @test occursin("dis_proj_auto", s_pdwf)

        # P2-03: WorkflowTaskInput actual_state distinguishes FAILED vs COMPLETED_UNCONVERGED.
        # (a) Degenerate single-bin AMN -> workflow returns INVALID_INPUT -> actual_state = FAILED
        const_amn = joinpath(dir, "const.amn")
        open(const_amn, "w") do io
            println(io, "constant projectability amn")
            println(io, "4 8 2")
            for k in 1:8, j in 1:2, b in 1:4
                println(io, b, " ", j, " ", k, " ", repr(0.5), " 0.0")
            end
        end
        fail_toml = joinpath(dir, "pdwf_fail_auto.toml")
        open(fail_toml, "w") do io
            TOML.print(
                io,
                Dict(
                    "workflow" => "wannierization",
                    "mode" => "ordinary",
                    "structure" => Dict(
                        "lattice_angstrom" =>
                            [collect(row) for row in eachrow(fx_ext.real_lattice)],
                        "species" => ["X"],
                        "positions_fractional" => [[0.0, 0.0, 0.0]],
                    ),
                    "kmesh" => Dict(
                        "dimensions" => collect(fx_ext.grid),
                        "points_fractional" =>
                            [collect(row) for row in eachrow(fx_ext.kpoints)],
                    ),
                    "basis" => Dict("projections" => ["X:s", "X:pz"], "num_wannier" => 2),
                    "matrices" => Dict(
                        "eig_file" => "case.eig",
                        "mmn_file" => "case.mmn",
                        "amn_file" => "const.amn",
                    ),
                    "windows" => Dict("dis_proj_auto" => true),
                    "solver" => Dict(
                        "initialization" => "amn",
                        "initialization_backend" =>
                            Dict("kind" => "projectability_disentanglement"),
                        "dis_num_iter" => 5,
                        "num_iter" => 5,
                    ),
                    "output" => Dict("model_file" => "fail_auto/model.h5"),
                ),
            )
        end
        fail_rec = joinpath(dir, "fail_auto_rec")
        fail_res = RT.run_task_input(RT.read_task_input(fail_toml); record_directory = fail_rec)
        @test fail_res.status == W.INVALID_INPUT
        @test !isfile(joinpath(fail_rec, "effective_config.toml"))
        fail_prov = TOML.parsefile(joinpath(fail_rec, "run_provenance.toml"))
        @test fail_prov["actual"]["workflow_status"] == "INVALID_INPUT"
        @test fail_prov["actual"]["thresholds_resolved"] === false
        fail_res_toml = TOML.parsefile(joinpath(fail_rec, "config_resolution.toml"))
        @test fail_res_toml["metadata"]["actual_state"] == "FAILED"

        # (b) Unconverged MAX_ITERATIONS -> actual_state = COMPLETED_UNCONVERGED, thresholds resolved
        unconv_toml = joinpath(dir, "pdwf_unconv_auto.toml")
        open(unconv_toml, "w") do io
            TOML.print(
                io,
                Dict(
                    "workflow" => "wannierization",
                    "mode" => "ordinary",
                    "structure" => Dict(
                        "lattice_angstrom" =>
                            [collect(row) for row in eachrow(fx_ext.real_lattice)],
                        "species" => ["X"],
                        "positions_fractional" => [[0.0, 0.0, 0.0]],
                    ),
                    "kmesh" => Dict(
                        "dimensions" => collect(fx_ext.grid),
                        "points_fractional" =>
                            [collect(row) for row in eachrow(fx_ext.kpoints)],
                    ),
                    "basis" => Dict("projections" => ["X:s", "X:pz"], "num_wannier" => 2),
                    "matrices" => Dict(
                        "eig_file" => "case.eig",
                        "mmn_file" => "case.mmn",
                        "amn_file" => "case.amn",
                    ),
                    "windows" => Dict("dis_proj_auto" => true),
                    "solver" => Dict(
                        "initialization" => "amn",
                        "initialization_backend" =>
                            Dict("kind" => "projectability_disentanglement"),
                        "dis_num_iter" => 1,
                        "num_iter" => 1,
                        "dis_conv_tol" => 1e-15,
                        "conv_tol" => 1e-15,
                    ),
                    "output" => Dict("model_file" => "unconv_auto/model.h5"),
                ),
            )
        end
        unconv_rec = joinpath(dir, "unconv_auto_rec")
        unconv_res =
            RT.run_task_input(RT.read_task_input(unconv_toml); record_directory = unconv_rec)
        @test unconv_res.status == W.MAX_ITERATIONS
        @test isfile(joinpath(unconv_rec, "effective_config.toml"))
        unconv_res_toml = TOML.parsefile(joinpath(unconv_rec, "config_resolution.toml"))
        @test unconv_res_toml["metadata"]["actual_state"] == "COMPLETED_UNCONVERGED"
        unconv_prov = TOML.parsefile(joinpath(unconv_rec, "run_provenance.toml"))
        @test unconv_prov["actual"]["converged"] === false
        @test unconv_prov["actual"]["thresholds_resolved"] === true
    end

    # P2-05: Non-zero PAW augmentation contribution to per-trial PAW-metric normalization.
    mktempdir() do dir
        f = QEPAWMatrixElementsTestSupport.write_qe_paw_fixture(
            dir;
            metric_kind = :paw,
            spinor = false,
            spinorbit = false,
        )
        # Inject non-zero PP_BETA and non-zero PP_Q so augmentation metric strictly changes ||g||_S.
        upf_path = joinpath(f.save_directory, "X.UPF")
        upf_txt = read(upf_path, String)
        upf_txt = replace(upf_txt, ">0.0 0.0 0.0</PP_BETA.1>" => ">0.0 0.8 0.0</PP_BETA.1>")
        upf_txt = replace(upf_txt, "<PP_Q>0.0</PP_Q>" => "<PP_Q>0.35</PP_Q>")
        upf_txt = replace(
            upf_txt,
            "<PP_QIJL.1.1.0>0.0 0.0 0.0</PP_QIJL.1.1.0>" => "<PP_QIJL.1.1.0>0.0 0.35 0.0</PP_QIJL.1.1.0>",
        )
        write(upf_path, upf_txt)

        # Build a 1-band orthonormal state under the PAW metric S = I + |beta> Q <beta|.
        source_paw =
            SF.QuantumEspressoWavefunctionSource(f.save_directory; include_time_reversal = false)
        paw_mod = ext.PAWMatrixElements
        metadata = paw_mod.read_qe_xml(source_paw)
        raw_native = paw_mod.read_qe_raw_wavefunctions(source_paw, metadata)
        upf_data =
            Dict(label => paw_mod.read_qe_upf_data(path) for (label, path) in metadata.upf_files)
        plan = paw_mod.build_qe_projector_plan(metadata, upf_data)
        overlaps, bases = paw_mod._qe_beta_overlaps(raw_native, upf_data, plan)
        nnkp = WIO.read_wannier_nnkp(f.nnkp_file; content_authentication = false)
        trials = paw_mod._qe_trial_matrix(
            raw_native.kpoints[1],
            raw_native,
            nnkp,
            Dict{Tuple{Int, UInt64, Int, UInt64}, Float64}(),
        )
        trial_overlaps = zeros(ComplexF64, 1, plan.num_channels, 1)
        trial_overlaps[:, :, 1] .= transpose(@view(trials[:, :, 1])) * conj(bases[1])
        metric_cache = Dict{Tuple{String, NTuple{3, Float64}, Int, Bool}, Array{ComplexF64, 4}}()
        trial_aug = paw_mod._qe_augmentation_block(
            trial_overlaps,
            trial_overlaps,
            upf_data,
            plan,
            zeros(3),
            zeros(3),
            false,
            metric_cache,
        )
        pseudo_norm_sq = sum(abs2, @view(trials[:, 1, :]))
        aug_norm_sq = real(trial_aug[1, 1])
        @test aug_norm_sq > 1e-3 # Strictly non-zero PAW augmentation!

        # Rescale single-G wavefunction coefficient so <psi|S|psi> == 1 exactly.
        psi_aug = paw_mod._qe_augmentation_block(
            overlaps[1],
            overlaps[1],
            upf_data,
            plan,
            zeros(3),
            zeros(3),
            false,
            metric_cache,
        )
        psi_norm = sqrt(1.0 + real(psi_aug[1, 1]))
        h5open(joinpath(f.save_directory, "wfc1.hdf5"), "r+") do h
            h["evc"][1, 1] = 1.0 / psi_norm
        end

        pdwf_amn_path = joinpath(dir, "paw_out", "native_qe_paw.pdwf.amn")
        paw_res = paw_mod.generate_qe_paw_matrix_elements(
            source_paw,
            f.nnkp_file;
            artifact_dir = joinpath(dir, "paw_out"),
            require_oracle = false,
            pdwf_amn_path = pdwf_amn_path,
        )
        @test paw_res.passed
        pdwf_amn = WIO.read_wannier_amn(pdwf_amn_path)
        expected_paw_normed = paw_res.amn.data[1, 1, 1] / sqrt(pseudo_norm_sq + aug_norm_sq)
        wrong_pseudo_only = paw_res.amn.data[1, 1, 1] / sqrt(pseudo_norm_sq)
        @test isapprox(pdwf_amn.data[1, 1, 1], expected_paw_normed; atol = 1e-12, rtol = 0.0)
        @test abs(pdwf_amn.data[1, 1, 1] - wrong_pseudo_only) > 1e-3
        @test abs2(pdwf_amn.data[1, 1, 1]) <= 1.0 + 1e-12
    end
end

@testset "PDWF template CLI, init_template generation, and brand-free public text" begin
    mktempdir() do dir
        forbidden_brands =
            (string("Wannier", "90"), string("wannier", "90"), string("Quantum ", "ESPRESSO"))
        for mode in ("pdwf", "pdwf_sawf")
            path = joinpath(dir, "$(mode).toml")
            created = WannierNLQG.init_template(path; workflow = "wannierization", mode)
            @test isfile(created)
            text = read(created, String)
            @test occursin("dis_proj_auto = true", text)
            @test occursin("projectability_disentanglement", text)
            for brand in forbidden_brands
                @test !occursin(brand, text)
            end
            doc = TOML.parse(text)
            @test doc["workflow"] == "wannierization"
            @test doc["windows"]["dis_proj_auto"] === true
            @test doc["solver"]["initialization_backend"]["kind"] ==
                  "projectability_disentanglement"
        end
        # P2-04: verify new PDWF section in docs/WANNIERIZATION.md and Wave 3A comments are brand-free.
        wan_doc = read(joinpath(dirname(@__DIR__), "docs", "WANNIERIZATION.md"), String)
        pdwf_start = findfirst("## Projectability-disentangled", wan_doc)
        pdwf_end = findfirst("## Solver and accepted state", wan_doc)
        @test pdwf_start !== nothing && pdwf_end !== nothing
        pdwf_prose = wan_doc[first(pdwf_start):(first(pdwf_end) - 1)]
        for brand in (forbidden_brands..., string("Q", "E"), string("VA", "SP"))
            @test !occursin(brand, pdwf_prose)
        end
        for relpath in (
            joinpath("lib", "WannierNLQGWannier", "src", "FastProjectability.jl"),
            joinpath("test", "pdwf_disentanglement_unit.jl"),
        )
            src_lines = readlines(joinpath(dirname(@__DIR__), relpath))
            for line in src_lines
                stripped = lstrip(line)
                startswith(stripped, "#") || continue
                @test !occursin(
                    r"(?i)\b(qe|vasp|wannier90|quantum\s+espresso|openmx|abacus)\b",
                    stripped,
                )
            end
        end
    end
end

@testset "PDWF Option A audit closure (P1-01, P1-03, P1-04, P1-06, P1-07, P1-08, P2-07)" begin
    W = WannierNLQG.Wannierization
    WIO = WannierNLQG.IO
    SF = WannierNLQG.SymmetryFoundation
    ext = first(W._load_wannierization_extension!())
    wf_mod = ext.WorkflowOrchestration
    fast_mod = ext.FastWannierEngine
    paw_mod = ext.PAWMatrixElements
    op_mod = ext.OperatorExport

    # P1-03 Reproduction A: solve_wannierization_config with PDWF MUST require explicit solver AMN
    # even when pdwf_resolved or raw_amn is provided (never fall back to random initialization).
    fx_closed = _pdwf_sawf_multiplet_fixture(; split_multiplet = false)
    cfg_08 = W.WannierizationConfig(
        input = W.WannierizationInputConfig(
            wannierization_mode = :symmetry_adapted,
            geometry = fx_closed.geometry,
            projection_basis = fx_closed.basis,
            band_representation = fx_closed.representation,
            eig_file = "c.eig",
            mmn_file = "c.mmn",
            amn_file = "c.amn",
            num_wannier = 2,
            dis_proj_min = 0.2,
            dis_proj_max = 0.8,
        ),
        solver = W.WannierizationSolverConfig(
            initialization = :amn,
            initialization_backend = W.ProjectabilityDisentanglementInitialization(),
            stage_controls = W.WannierizationStageControls(dis_num_iter = 2, num_iter = 2),
        ),
    )
    resolved_08 = fast_mod.resolve_pdwf_config_windows(cfg_08, fx_closed.eig, fx_closed.amn)
    err_no_amn = try
        fast_mod.solve_wannierization_config(
            cfg_08,
            fx_closed.representation,
            fx_closed.eig,
            fx_closed.mmn,
            fx_closed.plan;
            pdwf_resolved = resolved_08,
        )
        nothing
    catch e
        e
    end
    @test err_no_amn isa ArgumentError
    @test occursin("PROJECTABILITY_INPUT_PRECONDITION", sprint(showerror, err_no_amn))

    err_only_raw = try
        fast_mod.solve_wannierization_config(
            cfg_08,
            fx_closed.representation,
            fx_closed.eig,
            fx_closed.mmn,
            fx_closed.plan;
            raw_amn = fx_closed.amn,
            pdwf_resolved = resolved_08,
        )
        nothing
    catch e
        e
    end
    @test err_only_raw isa ArgumentError
    @test occursin("PROJECTABILITY_INPUT_PRECONDITION", sprint(showerror, err_only_raw))

    # P1-03 Reproduction B: standalone solve_wannier_functions_fast rejects bare precomputed_windows
    # (both with conflicting frozen_states=[(1, 4)] and alone without full bound PDWF resolution).
    fast_in_closed = WannierNLQGWannier.FastWannierInput(
        4,
        2,
        fx_closed.geometry.mp_grid,
        true,
        2,
        1.0e-10,
        -1,
        2,
        1.0e-10,
        typemax(Int),
        -Inf,
        Inf,
        Inf,
        -Inf,
        0.5,
        copy(fx_closed.representation.real_lattice),
        copy(fx_closed.representation.reciprocal_lattice),
        copy(fx_closed.representation.kpoints_fractional),
    )
    err_bare_froz = try
        WannierNLQGWannier.solve_wannier_functions_fast(
            fast_in_closed,
            fx_closed.eig,
            fx_closed.mmn,
            fx_closed.amn;
            band_representation = fx_closed.representation,
            symmetry_plan = fx_closed.plan,
            precomputed_windows = resolved_08.windows,
            frozen_states = [(1, 4)],
            strict_stencil = false,
            compute_tb = false,
            write_model_h5 = false,
            write_summary_json = false,
        )
        nothing
    catch e
        e
    end
    @test err_bare_froz isa ArgumentError
    @test occursin("PDWF_WINDOW_CONFLICT", sprint(showerror, err_bare_froz))

    err_bare_only = try
        WannierNLQGWannier.solve_wannier_functions_fast(
            fast_in_closed,
            fx_closed.eig,
            fx_closed.mmn,
            fx_closed.amn;
            band_representation = fx_closed.representation,
            symmetry_plan = fx_closed.plan,
            precomputed_windows = resolved_08.windows,
            strict_stencil = false,
            compute_tb = false,
            write_model_h5 = false,
            write_summary_json = false,
        )
        nothing
    catch e
        e
    end
    @test err_bare_only isa ArgumentError
    @test occursin("PDWF_WINDOW_CONFLICT", sprint(showerror, err_bare_only))

    # P1-06: standalone Fast PDWF+SAWF MUST reject raw corepresentation closure failure before
    # any polar cleaning even when clean_window_sewing = true and residual < clean tolerance.
    fx_split = _pdwf_sawf_multiplet_fixture(; split_multiplet = true)
    s_pert = 0.005
    c_pert = sqrt(1.0 - s_pert^2)
    pert_sewing = copy(fx_split.representation.sewing_matrices)
    B_pert = ComplexF64[
        -c_pert s_pert 0 0
        s_pert c_pert 0 0
        0 0 1 0
        0 0 0 -1
    ]
    for k in 1:size(pert_sewing, 4)
        pert_sewing[:, :, 2, k] .= B_pert
    end
    rep_pert = SF.BandRepresentation(
        fx_split.representation.schema_version,
        fx_split.representation.source_code,
        fx_split.representation.spinor,
        fx_split.representation.real_lattice,
        fx_split.representation.reciprocal_lattice,
        fx_split.representation.mp_grid,
        fx_split.representation.kpoints_fractional,
        fx_split.representation.energies_ev,
        fx_split.representation.operations,
        fx_split.representation.kpoint_map,
        fx_split.representation.reciprocal_shifts,
        pert_sewing,
        fx_split.representation.band_block_labels,
        fx_split.representation.irreducible_indices,
        fx_split.representation.full_to_irreducible,
        fx_split.representation.full_to_operation;
        conventions = fx_split.representation.conventions,
        input_sha256 = fx_split.representation.input_sha256,
    )
    err_fast_sawf = try
        WannierNLQGWannier.solve_wannier_functions_fast(
            fast_in_closed,
            fx_split.eig,
            fx_split.mmn,
            fx_split.amn;
            band_representation = rep_pert,
            symmetry_plan = fx_split.plan,
            dis_proj_min = 0.2,
            dis_proj_max = 0.8,
            symmetry_tolerance = 1.0e-8,
            clean_window_sewing = true,
            window_sewing_clean_tolerance = 1.0e-4,
            strict_stencil = false,
            compute_tb = false,
            write_model_h5 = false,
            write_summary_json = false,
        )
        nothing
    catch e
        e
    end
    @test err_fast_sawf isa ArgumentError
    @test occursin("COREPRESENTATION_BLOCK_NOT_CLOSED", sprint(showerror, err_fast_sawf))

    # P2-07: Non-PDWF Fast qualification callback preserves exact 3311655 15-field NamedTuple order;
    # PDWF qualification callback appends (:outer_indices, :frozen_indices, :pdwf_resolved).
    fx_ext = _pdwf_entangled_crystal_fixture((2, 2, 2))
    fast_in_ext = WannierNLQGWannier.FastWannierInput(
        4,
        2,
        fx_ext.grid,
        false,
        2,
        1.0e-10,
        -1,
        2,
        1.0e-10,
        typemax(Int),
        -Inf,
        Inf,
        Inf,
        -Inf,
        0.5,
        copy(fx_ext.real_lattice),
        copy(fx_ext.recip_lattice),
        copy(fx_ext.kpoints),
    )
    expected_non_pdwf_keys = (
        :input,
        :w,
        :stencil,
        :solved,
        :conv_tol,
        :z_steps,
        :z_history,
        :included_bands,
        :final_status,
        :final_stop,
        :z_mix_ratio,
        :symmetry,
        :u_optimizer,
        :lbfgs_memory,
        :window_sewing_diagnostic,
    )
    mktempdir() do dir
        seen_non = Ref{Any}(nothing)
        seen_pdwf = Ref{Any}(nothing)
        WannierNLQGWannier.solve_wannier_functions_fast(
            fast_in_ext,
            fx_ext.eig,
            fx_ext.mmn,
            fx_ext.amn;
            output_dir = joinpath(dir, "cb_non"),
            purpose = :qualification,
            write_model_h5 = false,
            write_summary_json = false,
            checkpoint_writer = (path, state) -> (seen_non[] = keys(state); path),
        )
        @test seen_non[] == expected_non_pdwf_keys
        WannierNLQGWannier.solve_wannier_functions_fast(
            fast_in_ext,
            fx_ext.eig,
            fx_ext.mmn,
            fx_ext.amn;
            output_dir = joinpath(dir, "cb_pdwf"),
            purpose = :qualification,
            dis_proj_min = 0.05,
            dis_proj_max = 0.90,
            write_model_h5 = false,
            write_summary_json = false,
            checkpoint_writer = (path, state) -> (seen_pdwf[] = keys(state); path),
        )
        @test seen_pdwf[] ==
              (expected_non_pdwf_keys..., :outer_indices, :frozen_indices, :pdwf_resolved)
    end

    # P1-01 & P1-04: Accepted matrix reference PDWF semantic guard + legacy_mmn_only native EIG check.
    mktempdir() do raw_dir
        dir = realpath(raw_dir)
        f = QEPAWMatrixElementsTestSupport.write_qe_paw_fixture(
            dir;
            metric_kind = :norm_conserving,
            spinor = false,
            spinorbit = false,
        )
        shifts = Int[1 -1 0 0 0 0; 0 0 1 -1 0 0; 0 0 0 0 1 -1]
        h5open(joinpath(f.save_directory, "wfc1.hdf5"), "w") do h
            attributes(h)["ik"] = 1
            attributes(h)["xk"] = zeros(3)
            attributes(h)["ispin"] = 1
            attributes(h)["gamma_only"] = ".FALSE."
            attributes(h)["scale_factor"] = 1.0
            attributes(h)["ngw"] = 7
            attributes(h)["igwx"] = 7
            attributes(h)["npol"] = 1
            attributes(h)["nbnd"] = 3
            h["MillerIndices"] = hcat(zeros(Int, 3), shifts)
            ma = HDF5.attributes(h["MillerIndices"])
            ma["bg1"] = [1.0, 0.0, 0.0]
            ma["bg2"] = [0.0, 1.0, 0.0]
            ma["bg3"] = [0.0, 0.0, 1.0]
            evc = zeros(Float64, 14, 3)
            evc[1, 1] = 0.85
            c1 = sqrt(1.0 - 0.85^2) / sqrt(6.0)
            evc[1, 2] = sqrt(1.0 - 0.85^2)
            c2 = -0.85 / sqrt(6.0)
            for g in 2:7
                evc[2 * g - 1, 1] = c1
                evc[2 * g - 1, 2] = c2
            end
            evc[3, 3] = 1.0 / sqrt(2.0)
            evc[5, 3] = -1.0 / sqrt(2.0)
            h["evc"] = evc
        end
        xml_path = joinpath(f.save_directory, "data-file-schema.xml")
        xml_txt = replace(
            replace(read(xml_path, String), "<nbnd>1</nbnd>" => "<nbnd>3</nbnd>"),
            r"<eigenvalues[^>]*>.*?</eigenvalues>"s => "<eigenvalues size=\"3\">-0.25 0.05 0.35</eigenvalues>",
        )
        write(xml_path, xml_txt)
        rows = join(["1 1 " * join(shifts[:, j], " ") for j in 1:6], "\n")
        write(
            f.nnkp_file,
            replace(
                read(f.nnkp_file, String),
                r"begin nnkpts.*?end nnkpts"s => "begin nnkpts\n6\n" * rows * "\nend nnkpts",
            ),
        )
        a = 2.0 * SF.BOHR_TO_ANGSTROM
        win = joinpath(dir, "p101.win")
        eig_good = joinpath(dir, "p101.eig")
        write(
            win,
            "num_wann=1\nmp_grid=1 1 1\nbegin unit_cell_cart\n$(a) 0 0\n0 $(a) 0\n0 0 $(a)\nend unit_cell_cart\nbegin kpoints\n0 0 0\nend kpoints\nbegin atoms_frac\nX 0 0 0\nend atoms_frac\nbegin projections\nX:s\nend projections\n",
        )
        write(
            eig_good,
            "1 1 $(-0.25 * SF.HARTREE_TO_EV)\n2 1 $(0.05 * SF.HARTREE_TO_EV)\n3 1 $(0.35 * SF.HARTREE_TO_EV)\n",
        )
        source =
            SF.QuantumEspressoWavefunctionSource(f.save_directory; include_time_reversal = false)
        art_dir = joinpath(dir, "p101_mats")
        cfg_p101 = W.WannierizationConfig(
            input = W.WannierizationInputConfig(
                wannierization_mode = :ordinary,
                win_file = win,
                eig_file = eig_good,
                mmn_file = joinpath(art_dir, "native_qe_paw.mmn"),
                source = source,
                matrix_elements = W.NativeQEPAWMatrices(
                    f.nnkp_file;
                    artifact_dir = art_dir,
                    require_oracle = false,
                ),
                preparation_execution = W.WavefunctionPreparationExecutionConfig(
                    mode = :streaming_serial,
                    resume = true,
                ),
                num_wannier = 1,
                dis_proj_auto = true,
            ),
            solver = W.WannierizationSolverConfig(
                initialization = :amn,
                initialization_backend = W.ProjectabilityDisentanglementInitialization(),
                stage_controls = W.WannierizationStageControls(dis_num_iter = 3, num_iter = 3),
            ),
            output = W.WannierizationOutputConfig(
                model_file = joinpath(dir, "p101_out1", "model.h5"),
            ),
            checkpoint = W.WannierizationCheckpointConfig(
                checkpoint_hdf5 = joinpath(dir, "p101_out1", "case.wannierization.h5"),
            ),
        )
        res1 = W.construct_wannier_functions(cfg_p101)
        @test res1.status == W.COMPLETED
        @test haskey(res1.input_summary, "native_matrix_acceptance_json")
        acc_ref =
            JSON3.read(res1.input_summary["native_matrix_acceptance_json"], Dict{String, String})

        # Valid HEAD PDWF acceptance reference restores cleanly and reproduces 0.0 + exact bytes.
        cfg_p101_reuse = W.reconfigure_wannierization(
            cfg_p101;
            output = (model_file = joinpath(dir, "p101_out2", "model.h5"),),
            checkpoint = (checkpoint_hdf5 = joinpath(dir, "p101_out2", "case.wannierization.h5"),),
        )
        res_reuse = W.construct_wannier_functions_with_native_inputs(cfg_p101_reuse, acc_ref)
        @test res_reuse.status == W.COMPLETED
        @test maximum(abs, res1.v_matrix .- res_reuse.v_matrix) == 0.0
        @test reinterpret(UInt8, vec(res1.v_matrix)) == reinterpret(UInt8, vec(res_reuse.v_matrix))

        # Construct a legacy-style PDWF acceptance record (old /2 input tag + scopeless provenance)
        # and verify both tag check and PAW provenance scope check reject it.
        saved_acc = WIO.read_preparation_checkpoint(acc_ref["path"], "native-matrix-acceptance/2")
        @test saved_acc !== nothing
        legacy_dir = joinpath(dir, "legacy_acc")
        mkpath(legacy_dir)
        legacy_prov = joinpath(legacy_dir, "legacy_scopeless.provenance.h5")
        cp(saved_acc.resolved.paw_result.artifacts["provenance_hdf5"], legacy_prov; force = true)
        h5open(legacy_prov, "r+") do h
            HDF5.delete_object(h, "qualification_scope")
        end
        legacy_artifacts = copy(saved_acc.resolved.paw_result.artifacts)
        legacy_artifacts["provenance_hdf5"] = legacy_prov
        pr = saved_acc.resolved.paw_result
        legacy_paw = W.QEPAWMatrixElementResult(
            pr.mmn,
            pr.amn,
            pr.mmn_parity,
            pr.amn_parity,
            pr.amn_max_principal_angle_rad,
            pr.amn_projector_max_absolute,
            pr.generalized_norm_max_absolute,
            pr.passed,
            pr.physical_overlap_available,
            pr.diagnostics,
            legacy_artifacts,
            pr.input_sha256,
        )
        legacy_resolved = merge(saved_acc.resolved, (paw_result = legacy_paw,))
        err_scope = try
            wf_mod._validate_restored_pdwf_paw_qualification(legacy_resolved, cfg_p101_reuse)
            nothing
        catch e
            e
        end
        @test err_scope isa ArgumentError
        @test occursin("ACCEPTED_MATRIX_PDWF_QUALIFICATION_MISMATCH", sprint(showerror, err_scope))

        # Also construct an old /2-tagged accepted.bin and verify restore rejects input tag drift.
        basis_p101 = wf_mod._configured_projection_basis(cfg_p101_reuse.input)
        cfg_p101_bound = wf_mod._config_with_projection_basis(cfg_p101_reuse, basis_p101)
        src_files_p101 = wf_mod._native_matrix_source_files(cfg_p101_bound)
        old_inputs = WIO.scientific_input_definition_bytes(; directory = legacy_dir) do stream
            fields = [
                (name, getfield(cfg_p101_bound.input, name)) for
                name in fieldnames(typeof(cfg_p101_bound.input)) if name != :preparation_execution
            ]
            WIO.write_native_definition_value(
                stream,
                (
                    "wanniernlqg.native-acceptance-input/2",
                    wf_mod._native_acceptance_value(fields),
                    WannierNLQG.WannierProjection.projection_basis_input_values(basis_p101),
                ),
            )
            wf_mod._write_native_acceptance_files(stream, src_files_p101)
        end
        old_acc_path = joinpath(legacy_dir, "accepted.bin")
        WIO.write_preparation_checkpoint(
            old_acc_path,
            "native-matrix-acceptance/2",
            (;
                resolved = saved_acc.resolved,
                inputs = old_inputs,
                artifacts = saved_acc.artifacts,
                artifact_definitions = saved_acc.artifact_definitions,
            ),
        )
        old_ref = Dict(
            "schema" => "native-matrix-acceptance-v2",
            "content_authentication" => "NOT_PERFORMED",
            "path" => realpath(old_acc_path),
        )
        err_old_tag = try
            wf_mod._restore_accepted_matrix_reference(
                old_ref,
                cfg_p101_bound,
                basis_p101,
                src_files_p101,
            )
            nothing
        catch e
            e
        end
        @test err_old_tag isa ArgumentError
        @test occursin("ACCEPTED_MATRIX_REFERENCE_INPUT_MISMATCH", sprint(showerror, err_old_tag))
        cfg_p101_old = W.reconfigure_wannierization(
            cfg_p101;
            output = (model_file = joinpath(dir, "p101_out_old", "model.h5"),),
            checkpoint = (
                checkpoint_hdf5 = joinpath(dir, "p101_out_old", "case.wannierization.h5"),
            ),
        )
        err_old_wf = try
            W.construct_wannier_functions_with_native_inputs(cfg_p101_old, old_ref)
            nothing
        catch e
            e
        end
        @test err_old_wf isa ArgumentError
        @test occursin("ACCEPTED_MATRIX_REFERENCE_INPUT_MISMATCH", sprint(showerror, err_old_wf))

        # P1-04: Native wavefunction source + external modified EIG + external MMN + matrix_elements=nothing
        # + amn_file=nothing + PDWF MUST fail with NATIVE_QE_EIG_SOURCE_MISMATCH.
        eig_tampered = joinpath(dir, "legacy_tampered.eig")
        write(
            eig_tampered,
            "1 1 $(-0.25 * SF.HARTREE_TO_EV)\n2 1 3.0\n3 1 $(0.35 * SF.HARTREE_TO_EV)\n",
        )
        cfg_legacy_mmn = W.WannierizationConfig(
            input = W.WannierizationInputConfig(
                wannierization_mode = :ordinary,
                win_file = win,
                eig_file = eig_tampered,
                mmn_file = joinpath(art_dir, "native_qe_paw.mmn"),
                amn_file = nothing,
                source = source,
                matrix_elements = nothing,
                num_wannier = 1,
                outer_max_ev = 2.0,
                dis_proj_min = 0.0,
            ),
            solver = W.WannierizationSolverConfig(
                initialization = :amn,
                initialization_backend = W.ProjectabilityDisentanglementInitialization(),
                stage_controls = W.WannierizationStageControls(dis_num_iter = 2, num_iter = 2),
            ),
            output = W.WannierizationOutputConfig(
                model_file = joinpath(dir, "legacy_mmn_out", "model.h5"),
            ),
        )
        res_legacy_mmn = W.construct_wannier_functions(cfg_legacy_mmn)
        @test res_legacy_mmn.status == W.INVALID_INPUT
        @test any(
            d -> occursin("NATIVE_QE_EIG_SOURCE_MISMATCH", d.message),
            res_legacy_mmn.diagnostics,
        )
    end

    # P1-07: Native spinor SPN forwarding of PDWF target_contract: excluded high-energy band with
    # bad generalized norm must fail legacy full-parent gate but PASS with PDWF target_contract
    # while recording exact dual masks & parent_audit_status = AUDIT_EXCEEDED.
    mktempdir() do dir
        f_spn = QEPAWMatrixElementsTestSupport.write_qe_paw_fixture(
            dir;
            metric_kind = :norm_conserving,
            spinor = true,
            spinorbit = false,
        )
        # Upgrade spinor fixture to 3 bands at Gamma: bands 1 & 2 are orthonormal spin-up/down states,
        # while excluded band 3 has norm^2 = 1.02 (exceeding generalized norm threshold).
        h5open(joinpath(f_spn.save_directory, "wfc1.hdf5"), "w") do h
            attributes(h)["ik"] = 1
            attributes(h)["xk"] = zeros(3)
            attributes(h)["ispin"] = 4
            attributes(h)["gamma_only"] = ".FALSE."
            attributes(h)["scale_factor"] = 1.0
            attributes(h)["ngw"] = 3
            attributes(h)["igwx"] = 3
            attributes(h)["npol"] = 2
            attributes(h)["nbnd"] = 3
            h["MillerIndices"] = Int[0 1 -1; 0 0 0; 0 0 0]
            ma = HDF5.attributes(h["MillerIndices"])
            ma["bg1"] = [1.0, 0.0, 0.0]
            ma["bg2"] = [0.0, 1.0, 0.0]
            ma["bg3"] = [0.0, 0.0, 1.0]
            # 2 * npol * igwx = 12 rows (interleaved real/imag), 3 bands.
            evc = zeros(Float64, 12, 3)
            evc[1, 1] = 1.0          # band 1: spin-up, G1
            evc[7, 2] = 1.0          # band 2: spin-down, G1
            evc[3, 3] = sqrt(1.02)   # band 3: spin-up, G2, deliberately non-unit norm^2 = 1.02
            h["evc"] = evc
        end
        xml_path = joinpath(f_spn.save_directory, "data-file-schema.xml")
        xml_txt = replace(
            replace(read(xml_path, String), "<nbnd>1</nbnd>" => "<nbnd>3</nbnd>"),
            r"<eigenvalues[^>]*>.*?</eigenvalues>"s => "<eigenvalues size=\"3\">-0.3 0.0 0.8</eigenvalues>",
        )
        write(xml_path, xml_txt)
        spn_source = SF.QuantumEspressoWavefunctionSource(
            f_spn.save_directory;
            include_time_reversal = false,
        )
        dummy_mmn = joinpath(dir, "dummy.mmn")
        write(dummy_mmn, "dummy mmn\n3 1 1\n")
        mmn_ref = WIO.scientific_source_collection_definition(Dict("MMN" => dummy_mmn))
        id_gauge = paw_mod.generation_band_gauge_contract(
            spn_source,
            W.NativeDFTHamiltonian(),
            nothing,
            3,
            1,
        )
        ham_def = op_mod._native_authoritative_band_hamiltonian(
            WIO.WannierEIG(3, 1, reshape([-0.3, 0.0, 0.8] .* SF.HARTREE_TO_EV, 3, 1)),
        ).definition
        outer_spn = BitMatrix(reshape([true, true, false], 3, 1))
        frozen_spn = BitMatrix(reshape([true, false, false], 3, 1))
        scope_spn = SF.BandRepresentationQualificationScope(
            outer_spn,
            frozen_spn;
            content_authentication = false,
        )
        target_spn = W.WannierOperatorTargetContract(
            dummy_mmn,
            mmn_ref,
            dummy_mmn,
            mmn_ref,
            "native_dft_eigenstate",
            "native_dft_eigenstate",
            id_gauge.transform_definition,
            id_gauge.contract_definition,
            id_gauge.contract_definition,
            "native_dft",
            ham_def,
            3,
            1,
            1;
            qualification_scope = scope_spn,
            target_authority = "outer_window",
            parent_audit_policy = "audit_only",
        )
        # Legacy full-parent SPN call (target_contract=nothing) fails on excluded band 3 norm.
        spn_legacy_file = joinpath(dir, "legacy.spn")
        spn_legacy = W.generate_qe_paw_spn(
            spn_source,
            f_spn.nnkp_file;
            output_spn_file = spn_legacy_file,
            provenance_json = spn_legacy_file * ".json",
        )
        @test !spn_legacy.passed
        @test spn_legacy.generalized_norm_max_absolute > 1.0e-2

        # PDWF target_contract call ignores excluded band 3 in target gate and records dual masks.
        spn_pdwf_file = joinpath(dir, "pdwf.spn")
        spn_pdwf = W.generate_qe_paw_spn(
            spn_source,
            f_spn.nnkp_file;
            output_spn_file = spn_pdwf_file,
            provenance_json = spn_pdwf_file * ".json",
            target_contract = target_spn,
        )
        @test spn_pdwf.passed
        @test spn_pdwf.generalized_norm_max_absolute <= 1.0e-12
        prov_json = JSON3.read(read(spn_pdwf.provenance_json, String))
        @test prov_json.target_authority == "outer_window"
        @test prov_json.parent_audit_policy == "audit_only"
        @test prov_json.parent_audit_status == "AUDIT_EXCEEDED"
        @test prov_json.parent_generalized_norm_max_absolute > 1.0e-2
        @test prov_json.outer_mask_definition == scope_spn.outer_mask_definition
        @test prov_json.frozen_mask_definition == scope_spn.frozen_mask_definition
        @test prov_json.operator_target_contract_sha256 == target_spn.definition
        att = paw_mod.read_qe_paw_spn_provenance(spn_pdwf.provenance_json)
        @test att.outer_mask_definition == scope_spn.outer_mask_definition
        @test att.frozen_mask_definition == scope_spn.frozen_mask_definition
        @test att.target_authority == "outer_window"
        @test att.parent_audit_policy == "audit_only"

        # Mismatched PDWF dual masks in SPN provenance must fail _validate_spn_pdwf_target_contract.
        bad_att = merge(att, (outer_mask_definition = "MISMATCHED_MASK",))
        err_spn_mask = try
            op_mod._validate_spn_pdwf_target_contract(cfg_08, bad_att, att.input_sha256, target_spn)
            nothing
        catch e
            e
        end
        @test err_spn_mask isa ArgumentError
        @test occursin("SPN_PROVENANCE_PDWF_MASK_MISMATCH", sprint(showerror, err_spn_mask))
    end

    # P1-08: >64 KiB dual-mask + target_contract spin-operator provenance HDF5 write & readback.
    mktempdir() do dir
        nb_big, nk_big = 64, 64
        outer_big = trues(nb_big, nk_big)
        outer_big[60:64, :] .= false
        frozen_big = falses(nb_big, nk_big)
        frozen_big[1:12, :] .= true
        scope_big = SF.BandRepresentationQualificationScope(
            outer_big,
            frozen_big;
            content_authentication = false,
        )
        @test sizeof(scope_big.outer_mask_definition) > 65536
        @test sizeof(scope_big.frozen_mask_definition) > 65536
        big_contract_def =
            "operator-target-values/2:" *
            scope_big.outer_mask_definition *
            scope_big.frozen_mask_definition
        @test sizeof(big_contract_def) > 131072
        lat = Matrix{Float64}(5.0 * I, 3, 3)
        rlat = 2.0 * pi * inv(transpose(lat))
        poscar = joinpath(dir, "POSCAR")
        wavecar = joinpath(dir, "WAVECAR")
        potcar = joinpath(dir, "POTCAR")
        spn_out = joinpath(dir, "big.spn")
        write(poscar, "big spn fixture\n")
        write(wavecar, "big wavecar fixture\n")
        write(potcar, "big potcar fixture\n")
        spn_obj = WIO.WannierSPN(1, 1, zeros(ComplexF64, 1, 1, 3, 1))
        WIO.write_wannier_spn(spn_out, spn_obj; formatted = false)
        src_big = SF.VASPWavefunctionSource(
            poscar,
            wavecar;
            potcar_file = potcar,
            band_range = 1:1,
            include_time_reversal = false,
        )
        kpt_big = SF.PlaneWaveKPoint(
            zeros(3),
            zeros(Int, 1, 3),
            reshape(ComplexF64[1.0, 0.0], 1, 1, 2),
            [0.0],
        )
        src_def = WIO.scientific_source_collection_definition(
            Dict("POSCAR" => poscar, "WAVECAR" => wavecar, "POTCAR" => potcar),
        )
        native_big = SF.NativeWavefunctionData(
            :vasp,
            SF.CrystalStructure(lat, ["X"], zeros(3, 1)),
            rlat,
            (1, 1, 1),
            true,
            [kpt_big],
            Dict{String, String}(),
            Dict("fixture" => "big_spn");
            source_definition = src_def,
        )
        header_big = SF.VASPWavecarHeader(512, 1, 45200, 1, 1, 50.0, lat, rlat, 0.0, ComplexF32)
        res_big = W.VASPPAWSPNResult(
            spn_obj,
            nothing,
            0.0,
            0.0,
            0.0,
            0.0,
            true,
            String["ok"],
            Dict("total_frobenius" => 0.0),
            Dict("spn" => spn_out),
            Dict("OPERATOR_TARGET_CONTRACT" => big_contract_def),
        )
        big_spn_prov = joinpath(dir, "big_spn.provenance.h5")
        paw_mod._write_vasp_paw_spn_provenance(
            big_spn_prov,
            res_big,
            W.VASPPAWSPNThresholds(),
            native_big,
            src_big,
            header_big;
            qualification_scope = scope_big,
            parent_generalized_norm_max_absolute = 0.0,
            target_contract_sha256 = big_contract_def,
            require_oracle = false,
        )
        loaded_spn_prov = W.read_vasp_paw_spn_provenance(big_spn_prov; verify_spn = true)
        @test loaded_spn_prov.target_authority == "outer_window"
        @test loaded_spn_prov.parent_audit_policy == "audit_only"
        @test loaded_spn_prov.operator_target_contract_sha256 == big_contract_def
        @test loaded_spn_prov.qualification_scope !== nothing
        @test loaded_spn_prov.qualification_scope.outer_mask == outer_big
        @test loaded_spn_prov.qualification_scope.frozen_mask == frozen_big
        @test loaded_spn_prov.qualification_scope.outer_mask_definition ==
              scope_big.outer_mask_definition
        @test loaded_spn_prov.qualification_scope.frozen_mask_definition ==
              scope_big.frozen_mask_definition
    end
end
