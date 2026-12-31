module NativeModelSymmetryTestSupport

using WannierNLQG, LinearAlgebra, Random, JSON3

export _build_mm2prime_test_model,
    _build_pt_afm_test_model,
    _build_centrosym_nonmag_test_model,
    _read_dat_matrix,
    _read_sym_summary

# Build a 3-band non-degenerate noncentrosymmetric magnetic TB model with exact m'm2' symmetry.
function _build_mm2prime_test_model()
    lat3 = Matrix{Float64}(I, 3, 3) * 3.0
    r_list = NTuple{3, Int}[(0, 0, 0)]
    for dx in -1:1, dy in -1:1, dz in -1:1
        (dx == 0 && dy == 0 && dz == 0) && continue
        abs(dx) + abs(dy) + abs(dz) <= 2 && push!(r_list, (dx, dy, dz))
    end
    nr = length(r_list)
    r_mat = zeros(Int, 3, nr)
    r_map = Dict{NTuple{3, Int}, Int}()
    for (idx, rv3) in enumerate(r_list)
        r_mat[:, idx] .= collect(rv3)
        r_map[rv3] = idx
    end
    rng = MersenneTwister(20261210)
    h_raw = zeros(ComplexF64, 3, 3, nr)
    h_raw[:, :, 1] = Diagonal([-1.8, -0.25, 1.55])
    for idx in 2:nr
        rv3 = r_list[idx]
        neg_idx = r_map[(-rv3[1], -rv3[2], -rv3[3])]
        idx <= neg_idx || continue
        amp = abs(rv3[1]) + abs(rv3[2]) + abs(rv3[3]) == 1 ? 0.14 : 0.06
        blk = amp * (randn(rng, 3, 3) + im * randn(rng, 3, 3))
        h_raw[:, :, idx] .= blk
        h_raw[:, :, neg_idx] .= blk'
    end
    # Symmetrize under m'm2' = {E, m_y, m_x*T, C2z*T} with trivial representation U = I_3.
    h_sym = zeros(ComplexF64, 3, 3, nr)
    for (idx, (rx, ry, rz)) in enumerate(r_list)
        i_e = idx
        i_my = r_map[(rx, -ry, rz)]
        i_mx = r_map[(-rx, ry, rz)]
        i_c2z = r_map[(-rx, -ry, rz)]
        h_sym[:, :, idx] =
            0.25 .* (
                h_raw[:, :, i_e] .+ h_raw[:, :, i_my] .+ conj.(h_raw[:, :, i_mx]) .+
                conj.(h_raw[:, :, i_c2z])
            )
    end
    for (idx, (rx, ry, rz)) in enumerate(r_list)
        neg_idx = r_map[(-rx, -ry, -rz)]
        if idx == neg_idx
            h_sym[:, :, idx] = 0.5 .* (h_sym[:, :, idx] .+ h_sym[:, :, idx]')
        elseif idx < neg_idx
            avg = 0.5 .* (h_sym[:, :, idx] .+ h_sym[:, :, neg_idx]')
            h_sym[:, :, idx] = avg
            h_sym[:, :, neg_idx] = avg'
        end
    end
    # Distinct z-positions preserve m_x, m_y, C2z while breaking inversion along z.
    tau3 = Float64[
        0.0 0.0 0.0
        0.0 0.0 0.0
        0.0 0.17 -0.23
    ]
    model = RealSpaceTBInput(
        lattice = lat3,
        r_vectors = r_mat,
        hamiltonian_r = h_sym,
        orbital_positions = tau3,
        position_model = :point_orbitals,
    )
    I3 = Matrix{Int}(I, 3, 3)
    my = Diagonal(Int[1, -1, 1]) |> Matrix
    mx = Diagonal(Int[-1, 1, 1]) |> Matrix
    c2z = Diagonal(Int[-1, -1, 1]) |> Matrix
    U3 = Matrix{ComplexF64}(I, 3, 3)
    ops = [
        PointOrbitalSymmetryOperation(rotation_fractional = I3, representation = U3),
        PointOrbitalSymmetryOperation(rotation_fractional = my, representation = U3),
        PointOrbitalSymmetryOperation(
            rotation_fractional = mx,
            antiunitary = true,
            representation = U3,
        ),
        PointOrbitalSymmetryOperation(
            rotation_fractional = c2z,
            antiunitary = true,
            representation = U3,
        ),
    ]
    rops = [
        WannierNLQG.IO.ResponseSymmetryOperation(I3, zeros(3), Float64.(I3), false),
        WannierNLQG.IO.ResponseSymmetryOperation(my, zeros(3), Float64.(my), false),
        WannierNLQG.IO.ResponseSymmetryOperation(mx, zeros(3), Float64.(mx), true),
        WannierNLQG.IO.ResponseSymmetryOperation(c2z, zeros(3), Float64.(c2z), true),
    ]
    return model, ops, rops
end

# Build a 2-band PT-symmetric antiferromagnetic TB model with exact M = {E, P*T}.
function _build_pt_afm_test_model()
    lat3 = Matrix{Float64}(I, 3, 3) * 3.0
    r_list = [(0, 0, 0), (1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
    nr = length(r_list)
    r_mat = zeros(Int, 3, nr)
    r_map = Dict{NTuple{3, Int}, Int}()
    for (idx, rv3) in enumerate(r_list)
        r_mat[:, idx] .= collect(rv3)
        r_map[rv3] = idx
    end
    rng = MersenneTwister(20261211)
    h_raw = zeros(ComplexF64, 2, 2, nr)
    h_raw[:, :, 1] = ComplexF64[-1.2 0.25 + 0.15im; 0.25 - 0.15im 1.2]
    for idx in 2:2:nr
        blk = 0.18 * (randn(rng, 2, 2) + im * randn(rng, 2, 2))
        h_raw[:, :, idx] .= blk
        h_raw[:, :, idx + 1] .= blk'
    end
    U_pt = ComplexF64[0 1; 1 0]
    h_sym = zeros(ComplexF64, 2, 2, nr)
    # P*T maps k -> +k while complex conjugation flips e^{i k·R} -> e^{i k·(-R)},
    # so H(R) = U_pt * conj(H(-R)) * U_pt' (with tau_2 = -tau_1).
    for (idx, (rx, ry, rz)) in enumerate(r_list)
        neg_idx = r_map[(-rx, -ry, -rz)]
        h_sym[:, :, idx] = 0.5 .* (h_raw[:, :, idx] .+ U_pt * conj.(h_raw[:, :, neg_idx]) * U_pt')
    end
    for (idx, (rx, ry, rz)) in enumerate(r_list)
        neg_idx = r_map[(-rx, -ry, -rz)]
        if idx == neg_idx
            h_sym[:, :, idx] = 0.5 .* (h_sym[:, :, idx] .+ h_sym[:, :, idx]')
        elseif idx < neg_idx
            avg = 0.5 .* (h_sym[:, :, idx] .+ h_sym[:, :, neg_idx]')
            h_sym[:, :, idx] = avg
            h_sym[:, :, neg_idx] = avg'
        end
    end
    tau2 = Float64[
        0.13 -0.13
        -0.07 0.07
        0.11 -0.11
    ]
    model = RealSpaceTBInput(
        lattice = lat3,
        r_vectors = r_mat,
        hamiltonian_r = h_sym,
        orbital_positions = tau2,
        position_model = :point_orbitals,
    )
    I3 = Matrix{Int}(I, 3, 3)
    inv3 = -I3
    ops = [
        PointOrbitalSymmetryOperation(
            rotation_fractional = I3,
            representation = Matrix{ComplexF64}(I, 2, 2),
        ),
        PointOrbitalSymmetryOperation(
            rotation_fractional = inv3,
            antiunitary = true,
            representation = U_pt,
        ),
    ]
    rops = [
        WannierNLQG.IO.ResponseSymmetryOperation(I3, zeros(3), Float64.(I3), false),
        WannierNLQG.IO.ResponseSymmetryOperation(inv3, zeros(3), Float64.(inv3), true),
    ]
    return model, ops, rops
end

# Build a centrosymmetric nonmagnetic 2-band TB model with {E, P, T, PT}.
function _build_centrosym_nonmag_test_model()
    lat3 = Matrix{Float64}(I, 3, 3) * 3.0
    r_list = [(0, 0, 0), (1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
    nr = length(r_list)
    r_mat = zeros(Int, 3, nr)
    for (idx, rv3) in enumerate(r_list)
        r_mat[:, idx] .= collect(rv3)
    end
    h_sym = zeros(ComplexF64, 2, 2, nr)
    h_sym[:, :, 1] = Diagonal([-1.3, 1.4])
    for (idx, t) in ((2, 0.2), (3, 0.2), (4, 0.17), (5, 0.17), (6, 0.13), (7, 0.13))
        h_sym[:, :, idx] = ComplexF64[t 0.05; 0.05 -t]
    end
    model = RealSpaceTBInput(
        lattice = lat3,
        r_vectors = r_mat,
        hamiltonian_r = h_sym,
        orbital_positions = zeros(3, 2),
        position_model = :point_orbitals,
    )
    I3 = Matrix{Int}(I, 3, 3)
    inv3 = -I3
    U2 = Matrix{ComplexF64}(I, 2, 2)
    ops = [
        PointOrbitalSymmetryOperation(rotation_fractional = I3, representation = U2),
        PointOrbitalSymmetryOperation(rotation_fractional = inv3, representation = U2),
        PointOrbitalSymmetryOperation(
            rotation_fractional = I3,
            antiunitary = true,
            representation = U2,
        ),
        PointOrbitalSymmetryOperation(
            rotation_fractional = inv3,
            antiunitary = true,
            representation = U2,
        ),
    ]
    return model, ops
end

# Read numeric rows of a .dat response file into a Float64 matrix (rows x cols).
function _read_dat_matrix(path::AbstractString)
    rows = Vector{Float64}[]
    for line in eachline(path)
        s = strip(line)
        (isempty(s) || startswith(s, "#")) && continue
        push!(rows, parse.(Float64, split(s)))
    end
    isempty(rows) && return zeros(Float64, 0, 0)
    return permutedims(hcat(rows...))
end

# Read response_symmetry_summary.json from a single-task RunResult.
function _read_sym_summary(res)
    leaf = isempty(res.task_results) ? res : only(res.task_results)
    return JSON3.read(read(joinpath(leaf.run_dir, "response_symmetry_summary.json"), String))
end

end
