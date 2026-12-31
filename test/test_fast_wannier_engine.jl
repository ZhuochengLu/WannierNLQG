using Test
import LinearAlgebra
import JSON3
import HDF5
import WannierNLQG
import WannierNLQGWannier
import Printf: @sprintf

# Emit roundtrip decimal values, optionally using Fortran exponent spelling.
fast_fixture_number(value, fortran) =
    replace(@sprintf("%.17e", value), 'e' => (fortran ? 'D' : 'e'))

"""Build C2 stars with a frozen even band, two free odd bands and one excluded band."""
function fast_engine_b2_fixture(directory; frozen = false)
    base = fast_engine_sawf_fixture(directory)
    sf = WannierNLQG.SymmetryFoundation
    rep0, paths = base.rep, base.paths
    nk = size(rep0.kpoints_fractional, 1)
    targets = zeros(ComplexF64, 2, 2, 2)
    targets[:, :, 1] = Matrix{ComplexF64}(LinearAlgebra.I, 2, 2)
    targets[:, :, 2] = LinearAlgebra.Diagonal(ComplexF64[1, -1])
    plan = sf.WannierSymmetryPlan(rep0.operations, targets, zeros(Int, 3, 2, 2))
    energies = repeat([-2.0, 0.5, 0.5, 8.0], 1, nk)
    gauge = zeros(ComplexF64, 4, 4, nk)
    projection = zeros(ComplexF64, 4, 2, nk)
    for k in 1:nk
        point = rep0.kpoints_fractional[k, :]
        theta = 0.17sin(2pi * point[1]) + 0.09sin(2pi * point[2])
        gauge[:, :, k] = Matrix{ComplexF64}(LinearAlgebra.I, 4, 4)
        gauge[2:3, 2:3, k] = [cos(theta) -sin(theta); sin(theta) cos(theta)]
        projection[1, 1, k] = 1.1
        projection[:, 2, k] = gauge[:, 2, k] + (0.12 + 0.04cos(2pi * point[1])) * gauge[:, 3, k]
    end
    sewing = zeros(ComplexF64, 4, 4, 2, nk)
    for k in 1:nk, op in 1:2
        target = rep0.kpoint_map[op, k]
        action = LinearAlgebra.Diagonal(ComplexF64[1, op == 1 ? 1 : -1, op == 1 ? 1 : -1, 1])
        sewing[:, :, op, k] = gauge[:, :, target] * action * gauge[:, :, k]'
    end
    rep = sf.BandRepresentation(
        "1.0",
        :synthetic,
        false,
        rep0.real_lattice,
        rep0.reciprocal_lattice,
        rep0.mp_grid,
        rep0.kpoints_fractional,
        energies,
        rep0.operations,
        rep0.kpoint_map,
        rep0.reciprocal_shifts,
        sewing,
        ones(Int, 4, nk),
        rep0.irreducible_indices,
        rep0.full_to_irreducible,
        rep0.full_to_operation,
    )
    text = replace(
        read(paths.win_file, String),
        "num_bands = 2" => "num_bands = 4",
        "mp_grid = 3 3 1" => "mp_grid : 3 3 1",
        "site_symmetry = .true." => "site_symmetry : T",
        "dis_num_iter = 0" => "dis_num_iter = 8",
    )
    text *= "\ndis_win_min = -3\ndis_win_max = 3\ndis_mix_ratio = 0.5\n"
    frozen && (text *= "dis_froz_min = -3\ndis_froz_max = -1\n")
    write(paths.win_file, text)
    open(paths.eig_file, "w") do stream
        for k in 1:nk, band in 1:4
            println(stream, band, ' ', k, ' ', fast_fixture_number(energies[band, k], false))
        end
    end
    original_mmn = WannierNLQGWannier._fast_read_mmn(paths.mmn_file)
    open(paths.mmn_file, "w") do stream
        println(stream, "Four-band C2 outer/frozen fixture\n4 $nk 6")
        for k in 1:nk, n in 1:6
            target = original_mmn.neighbors[n, k]
            println(stream, k, ' ', target, ' ', join(original_mmn.reciprocal_shifts[:, n, k], ' '))
            link = gauge[:, :, k] * gauge[:, :, target]'
            for column in 1:4, row in 1:4
                value = link[row, column]
                println(
                    stream,
                    fast_fixture_number(real(value), false),
                    ' ',
                    fast_fixture_number(imag(value), false),
                )
            end
        end
    end
    open(paths.amn_file, "w") do stream
        println(stream, "Four-band covariant projections\n4 $nk 2")
        for k in 1:nk, column in 1:2, band in 1:4
            value = projection[band, column, k]
            println(
                stream,
                band,
                ' ',
                column,
                ' ',
                k,
                ' ',
                fast_fixture_number(real(value), false),
                ' ',
                fast_fixture_number(imag(value), false),
            )
        end
    end
    return (; paths, rep, plan)
end

# Specialize measurements at a function boundary so only warmed kernels are counted.
function fast_engine_b2_allocations(sw, sym, mmn, stencil, ratio)
    WannierNLQGWannier._fast_assemble_z_and_omega_i!(sw.dw, mmn, stencil)
    WannierNLQGWannier._fast_sawf_symmetrize_z!(sw, sym, ratio, true)
    WannierNLQGWannier._fast_sawf_symmetrize_z!(sw, sym, ratio, false)
    WannierNLQGWannier._fast_sawf_disentangle_step!(sw, sym, ratio, true)
    WannierNLQGWannier._fast_sawf_disentangle_step!(sw, sym, ratio, false)
    assemble = @allocated WannierNLQGWannier._fast_assemble_z_and_omega_i!(sw.dw, mmn, stencil)
    sym_first = @allocated WannierNLQGWannier._fast_sawf_symmetrize_z!(sw, sym, ratio, true)
    sym_next = @allocated WannierNLQGWannier._fast_sawf_symmetrize_z!(sw, sym, ratio, false)
    step_first = @allocated WannierNLQGWannier._fast_sawf_disentangle_step!(sw, sym, ratio, true)
    step_next = @allocated WannierNLQGWannier._fast_sawf_disentangle_step!(sw, sym, ratio, false)
    return (; assemble, sym_first, sym_next, step_first, step_next)
end

# Build a periodic two-band gauge fixture with analytical centers and perturbed AMN.
function fast_engine_fixture(directory; fortran = false)
    mkpath(directory)
    lattice = Matrix(LinearAlgebra.Diagonal([5.0, 6.0, 7.0]))
    grid = (2, 2, 2)
    points = vec([(i / 2, j / 2, k / 2) for i in 0:1, j in 0:1, k in 0:1])
    centers = [0.21 0.32 0.17; 0.63 0.24 0.38]
    directions = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
    gauge = Array{ComplexF64, 3}(undef, 2, 2, 8)
    projection = similar(gauge)
    for kpoint in 1:8
        theta = 0.15 * cos(2pi * points[kpoint][1]) + 0.09 * cos(2pi * points[kpoint][2])
        gauge[:, :, kpoint] .= [cos(theta) -sin(theta); sin(theta) cos(theta)]
        delta = 0.06 * cos(2pi * points[kpoint][3])
        projection[:, :, kpoint] .=
            gauge[:, :, kpoint] * [cos(delta) -sin(delta); sin(delta) cos(delta)]
        projection[:, :, kpoint] .*= 1.03
    end
    paths = (;
        win_file = joinpath(directory, "fixture.win"),
        eig_file = joinpath(directory, "fixture.eig"),
        mmn_file = joinpath(directory, "fixture.mmn"),
        amn_file = joinpath(directory, "fixture.amn"),
    )
    open(paths.win_file, "w") do stream
        println(
            stream,
            "NUM_BANDS = 2 ! comment\nnum_wann 2 # comment\nmp_grid = 2 2 2\nsite_symmetry = .false.",
        )
        println(stream, "num_iter = 80\nconv_tol = 1D-12\nconv_window = 3\ndis_num_iter = 0")
        println(stream, "dis_conv_tol = 1d-10\ndis_conv_window = 3\ndis_mix_ratio = 0.5")
        println(stream, "dis_win_min = -9\ndis_win_max = 9\ndis_froz_min = -1\ndis_froz_max = 1")
        println(stream, "begin unit_cell_cart\nangstrom")
        for row in 1:3
            println(stream, join(lattice[row, :], ' '))
        end
        println(stream, "end unit_cell_cart\nbegin kpoints")
        for point in points
            println(stream, join(point, ' '), " 0.125")
        end
        println(stream, "end kpoints")
    end
    open(paths.eig_file, "w") do stream
        println(stream)
        for kpoint in 1:8, band in 1:2
            println(
                stream,
                band,
                ' ',
                kpoint,
                ' ',
                fast_fixture_number(-1.2 + 2band + 0.08cos(kpoint), fortran),
            )
        end
    end
    open(paths.mmn_file, "w") do stream
        println(stream, "Synthetic periodic smooth gauge\n2 8 6")
        for kpoint in 1:8, direction in directions
            offset = ntuple(axis -> points[kpoint][axis] + direction[axis] / 2, 3)
            target_point = ntuple(axis -> mod(offset[axis], 1.0), 3)
            target = only(findall(==(target_point), points))
            shift = ntuple(axis -> round(Int, offset[axis] - target_point[axis]), 3)
            println(stream, kpoint, ' ', target, ' ', join(shift, ' '))
            b = [2pi * direction[axis] / (grid[axis] * lattice[axis, axis]) for axis in 1:3]
            links =
                gauge[:, :, kpoint] *
                LinearAlgebra.Diagonal(cis.(-centers * b)) *
                gauge[:, :, target]'
            for column in 1:2, row in 1:2
                println(
                    stream,
                    fast_fixture_number(real(links[row, column]), fortran),
                    ' ',
                    fast_fixture_number(imag(links[row, column]), fortran),
                )
            end
        end
    end
    open(paths.amn_file, "w") do stream
        println(stream, "Perturbed polar projections\n2 8 2")
        for kpoint in 8:-1:1, orbital in 2:-1:1, band in 2:-1:1
            value = projection[band, orbital, kpoint]
            println(
                stream,
                band,
                ' ',
                orbital,
                ' ',
                kpoint,
                ' ',
                fast_fixture_number(real(value), fortran),
                ' ',
                fast_fixture_number(imag(value), fortran),
            )
        end
    end
    return (; paths, centers)
end

"""Build a cubic C2z crystal with swapped s centers, lattice shifts and nontrivial stars."""
function fast_engine_sawf_fixture(directory)
    mkpath(directory)
    sf, wp = WannierNLQG.SymmetryFoundation, WannierNLQG.WannierProjection
    lattice = 5.0 * Matrix{Float64}(LinearAlgebra.I, 3, 3)
    grid = (3, 3, 1)
    indices = vec([(i, j, k) for i in 0:2, j in 0:2, k in 0:0])
    nk = length(indices)
    points = [point[axis] / grid[axis] for point in indices, axis in 1:3]
    identity = Matrix{Int}(LinearAlgebra.I, 3, 3)
    rotation = Matrix(LinearAlgebra.Diagonal([-1, -1, 1]))
    operations = [
        sf.SymmetryOperation(identity, zeros(3), Float64.(identity)),
        sf.SymmetryOperation(rotation, zeros(3), Float64.(rotation)),
    ]
    block = wp.WannierProjectionBlock(
        "X",
        "s",
        [0.1 0.9; 0.0 0.0; 0.2 0.2],
        reshape([1, 2], 1, 2),
        repeat(Matrix{Float64}(LinearAlgebra.I, 3, 3), 1, 1, 2),
        false,
    )
    basis = wp.WannierProjectionBasis([block], 2, false)
    plan = wp.build_wannier_symmetry_plan(basis, operations)
    mapping = zeros(Int, 2, nk)
    shifts = zeros(Int, 3, 2, nk)
    for k in 1:nk, op in 1:2
        transformed = operations[op].rotation_fractional * points[k, :]
        target_index =
            ntuple(axis -> mod(round(Int, transformed[axis] * grid[axis]), grid[axis]), 3)
        target = only(findall(==(target_index), indices))
        mapping[op, k] = target
        shifts[:, op, k] .= round.(Int, transformed - points[target, :])
    end
    representatives, full_ibz, full_op = Int[], zeros(Int, nk), zeros(Int, nk)
    for r in 1:nk
        full_ibz[r] == 0 || continue
        push!(representatives, r)
        for op in 1:2
            k = mapping[op, r]
            if full_ibz[k] == 0
                full_ibz[k], full_op[k] = length(representatives), op
            end
        end
    end
    energies =
        [-0.4 + 0.1cos(2pi * points[k, 1]) + 0.05cos(2pi * points[k, 2]) for band in 1:2, k in 1:nk]
    rep = sf.BandRepresentation(
        "1.0",
        :synthetic,
        false,
        lattice,
        2pi * inv(lattice)',
        grid,
        points,
        energies,
        operations,
        mapping,
        shifts,
        zeros(ComplexF64, 2, 2, 2, nk),
        ones(Int, 2, nk),
        representatives,
        full_ibz,
        full_op,
    )
    gauge, mixing = zeros(ComplexF64, 2, 2, nk), zeros(ComplexF64, 2, 2, nk)
    for k in 1:nk
        theta = 0.17cos(2pi * points[k, 1]) + 0.09sin(2pi * points[k, 2])
        gauge[:, :, k] .= [cos(theta) -sin(theta); sin(theta) cos(theta)]
        delta = 0.08cos(2pi * (points[k, 1] + 2points[k, 2])) + 0.04
        mixing[:, :, k] .=
            mapping[2, k] == k ? [cos(delta) im*sin(delta); im*sin(delta) cos(delta)] :
            [cos(delta) -sin(delta); sin(delta) cos(delta)]
    end
    targets = zeros(ComplexF64, 2, 2, 2, nk)
    for k in 1:nk, op in 1:2
        target = mapping[op, k]
        for source in 1:2
            phase =
                cis(-2pi * LinearAlgebra.dot(points[target, :], plan.wannier_shifts[:, source, op]))
            targets[:, source, op, k] .= plan.representation_matrices[:, source, op] .* phase
        end
        rep.sewing_matrices[:, :, op, k] .=
            gauge[:, :, target] * targets[:, :, op, k] * gauge[:, :, k]'
    end
    projection = similar(gauge)
    for k in 1:nk
        r = representatives[full_ibz[k]]
        matrix = targets[:, :, full_op[k], r]
        projection[:, :, k] .= 1.03 .* (gauge[:, :, k] * matrix * mixing[:, :, r] * matrix')
    end
    centers = transpose(block.positions_fractional) * lattice
    paths = (;
        win_file = joinpath(directory, "sawf.win"),
        eig_file = joinpath(directory, "sawf.eig"),
        mmn_file = joinpath(directory, "sawf.mmn"),
        amn_file = joinpath(directory, "sawf.amn"),
    )
    open(paths.win_file, "w") do stream
        println(stream, "num_bands = 2\nnum_wann = 2\nmp_grid = 3 3 1\nsite_symmetry = .true.")
        println(stream, "num_iter = 120\nconv_tol = 1e-12\nconv_window = 3\ndis_num_iter = 0")
        println(stream, "begin unit_cell_cart\nangstrom")
        for row in 1:3
            println(stream, join(lattice[row, :], ' '))
        end
        println(stream, "end unit_cell_cart\nbegin kpoints")
        for k in 1:nk
            println(stream, join(points[k, :], ' '))
        end
        println(stream, "end kpoints")
    end
    open(paths.eig_file, "w") do stream
        for k in 1:nk, band in 1:2
            println(stream, band, ' ', k, ' ', fast_fixture_number(energies[band, k], false))
        end
    end
    directions = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
    open(paths.mmn_file, "w") do stream
        println(stream, "Cubic C2z covariant overlaps\n2 $nk 6")
        for k in 1:nk, direction in directions
            target_index = ntuple(axis -> mod(indices[k][axis] + direction[axis], grid[axis]), 3)
            target = only(findall(==(target_index), indices))
            shift = ntuple(
                axis -> (indices[k][axis] + direction[axis] - target_index[axis]) ÷ grid[axis],
                3,
            )
            println(stream, k, ' ', target, ' ', join(shift, ' '))
            b = [2pi * direction[axis] / (5grid[axis]) for axis in 1:3]
            link =
                gauge[:, :, k] * LinearAlgebra.Diagonal(cis.(-centers * b)) * gauge[:, :, target]'
            for column in 1:2, row in 1:2
                value = link[row, column]
                println(
                    stream,
                    fast_fixture_number(real(value), false),
                    ' ',
                    fast_fixture_number(imag(value), false),
                )
            end
        end
    end
    open(paths.amn_file, "w") do stream
        println(stream, "C2z covariant perturbed projections\n2 $nk 2")
        for k in 1:nk, column in 1:2, band in 1:2
            value = projection[band, column, k]
            println(
                stream,
                band,
                ' ',
                column,
                ' ',
                k,
                ' ',
                fast_fixture_number(real(value), false),
                ' ',
                fast_fixture_number(imag(value), false),
            )
        end
    end
    return (; paths, rep, basis, plan, centers, gauge)
end

"""Measure each warmed SAWF hot kernel independently, including accepted-frame commit."""
function fast_engine_sawf_hot_allocations(kernels, w, mmn, stencil, symmetry)
    kernels.objective!(w, w.links, stencil, symmetry)
    kernels.gradient!(w, stencil, symmetry)
    copyto!(w.direction, w.gradient)
    kernels.spectrum!(w, symmetry)
    kernels.rotations!(w, 0.1, symmetry)
    kernels.trial_links!(w, mmn)
    kernels.commit!(w)
    objective = @allocated kernels.objective!(w, w.links, stencil, symmetry)
    gradient = @allocated kernels.gradient!(w, stencil, symmetry)
    spectrum = @allocated kernels.spectrum!(w, symmetry)
    rotations = @allocated kernels.rotations!(w, 0.1, symmetry)
    trial_links = @allocated kernels.trial_links!(w, mmn)
    commit = @allocated kernels.commit!(w)
    return (; objective, gradient, spectrum, rotations, trial_links, commit)
end

# Measure only warmed numerical kernels, excluding setup, IO and terminal certification.
function fast_engine_hot_allocations(kernels, workspace, mmn, stencil)
    kernels.objective!(workspace, workspace.links, stencil)
    kernels.gradient!(workspace, stencil)
    copyto!(workspace.direction, workspace.gradient)
    kernels.spectrum!(workspace)
    kernels.rotations!(workspace, 0.1)
    kernels.trial_links!(workspace, mmn)
    return @allocated begin
        kernels.objective!(workspace, workspace.links, stencil)
        kernels.gradient!(workspace, stencil)
        kernels.spectrum!(workspace)
        kernels.rotations!(workspace, 0.1)
        kernels.trial_links!(workspace, mmn)
        kernels.commit!(workspace)
    end
end

# Retain the original dense gradient arithmetic as an independent optimization oracle.
function fast_engine_reference_gradient!(w, stencil, symmetry)
    fill!(w.gradient, 0)
    nw, _, nn, nk = size(w.links)
    for kpoint in 1:nk, neighbor in 1:nn
        weight = stencil.weights[neighbor]
        for column in 1:nw
            diagonal = w.links[column, column, neighbor, kpoint]
            q =
                weight * (
                    w.phase[column, neighbor, kpoint] +
                    w.center_delta[column, 1] * stencil.b_cartesian[1, neighbor, kpoint] +
                    w.center_delta[column, 2] * stencil.b_cartesian[2, neighbor, kpoint] +
                    w.center_delta[column, 3] * stencil.b_cartesian[3, neighbor, kpoint]
                )
            inverse_phase = q / diagonal
            conjugate_weight = weight * conj(diagonal)
            for row in 1:nw
                link = w.links[row, column, neighbor, kpoint]
                w.cr[row, column] = link * conjugate_weight
                w.ct[row, column] = link * inverse_phase
            end
        end
        for column in 1:nw, row in 1:nw
            w.gradient[row, column, kpoint] +=
                0.5 * (w.cr[row, column] - conj(w.cr[column, row])) +
                0.5im * (w.ct[row, column] + conj(w.ct[column, row]))
        end
    end
    w.gradient .*= 4.0 / nk
    WannierNLQGWannier._fast_project_gradient!(w, symmetry)
    return nothing
end

# Warm and measure the diagonal-probe path separately from the legacy full-link path.
function fast_engine_diagonal_allocations(w, mmn, stencil, symmetry)
    WannierNLQGWannier._fast_trial_diagonals!(w, mmn)
    WannierNLQGWannier._fast_objective_diagonals!(w, w.trial_diag, stencil, symmetry)
    WannierNLQGWannier._fast_commit_trial_links!(w, mmn)
    probe = @allocated WannierNLQGWannier._fast_trial_diagonals!(w, mmn)
    objective =
        @allocated WannierNLQGWannier._fast_objective_diagonals!(w, w.trial_diag, stencil, symmetry)
    commit = @allocated WannierNLQGWannier._fast_commit_trial_links!(w, mmn)
    return (; probe, objective, commit)
end

# Compare accepted/rejected diagonal trials with complete independently rotated links.
function fast_engine_check_diagonal_trials(w, mmn, stencil, symmetry)
    engine = WannierNLQGWannier
    reference, compact = deepcopy(w), deepcopy(w)
    for scale in (0.1, 0.7, 0.03)
        engine._fast_reference!(reference, stencil)
        engine._fast_reference!(compact, stencil)
        engine._fast_objective!(reference, reference.links, stencil, symmetry)
        engine._fast_objective!(compact, compact.links, stencil, symmetry)
        fast_engine_reference_gradient!(reference, stencil, symmetry)
        oracle = deepcopy(compact)
        fast_engine_reference_gradient!(oracle, stencil, symmetry)
        engine._fast_gradient!(compact, stencil, symmetry)
        @test maximum(abs, oracle.gradient - compact.gradient) == 0.0
        copyto!(reference.direction, reference.gradient)
        copyto!(compact.direction, compact.gradient)
        engine._fast_direction_spectrum!(reference, symmetry)
        engine._fast_direction_spectrum!(compact, symmetry)
        engine._fast_rotations!(reference, scale, symmetry)
        engine._fast_rotations!(compact, scale, symmetry)
        snapshot = copy(compact.frames)
        link_snapshot = copy(compact.links)
        engine._fast_trial_links!(reference, mmn)
        engine._fast_trial_diagonals!(compact, mmn)
        @test compact.frames == snapshot
        @test compact.links == link_snapshot
        for k in axes(w.links, 4), n in axes(w.links, 3), orbital in axes(w.links, 1)
            @test abs(
                compact.trial_diag[orbital, n, k] - reference.trial_links[orbital, orbital, n, k],
            ) <= 1e-13
            @test maximum(
                abs,
                compact.trial_links[:, :, n, k] -
                compact.rotation[:, :, k]' * link_snapshot[:, :, n, k],
            ) <= 1e-13
        end
        full = engine._fast_objective!(reference, reference.trial_links, stencil, symmetry)
        diagonal = engine._fast_objective_diagonals!(compact, compact.trial_diag, stencil, symmetry)
        @test full.ok && diagonal.ok
        @test full.reason == diagonal.reason
        @test abs(full.objective - diagonal.objective) <= 1e-13
        @test maximum(abs, reference.centers - compact.centers) <= 1e-13
        @test maximum(abs, reference.spreads - compact.spreads) <= 1e-13
        @test maximum(abs, reference.phase - compact.phase) <= 1e-13
        engine._fast_commit_trial!(reference)
        engine._fast_commit_trial_links!(compact, mmn)
        @test maximum(abs, reference.frames - compact.frames) <= 1e-13
        @test maximum(abs, reference.links - compact.links) <= 1e-13
    end
    for bytes in values(fast_engine_diagonal_allocations(compact, mmn, stencil, symmetry))
        @test bytes == 0
    end
    # Both paths retain the same singular/non-smooth rejection semantics.
    fill!(reference.trial_links, 0)
    fill!(compact.trial_diag, 0)
    @test engine._fast_objective!(reference, reference.trial_links, stencil, symmetry) ==
          engine._fast_objective_diagonals!(compact, compact.trial_diag, stencil, symmetry)
    fill!(reference.ref_phase, 1)
    fill!(compact.ref_phase, 1)
    fill!(reference.trial_links, -1)
    fill!(compact.trial_diag, -1)
    @test engine._fast_objective!(reference, reference.trial_links, stencil, symmetry) ==
          engine._fast_objective_diagonals!(compact, compact.trial_diag, stencil, symmetry)
    return nothing
end

@testset "Multiorbital batched diagonal trials" begin
    engine = WannierNLQGWannier
    nw, nn, nk = 5, 3, 4
    frames = zeros(ComplexF64, nw, nw, nk)
    for k in 1:nk
        trial = [(r == c ? 1.0 : 0.0) + 0.03cis(0.17r * c + 0.13k) for r in 1:nw, c in 1:nw]
        frames[:, :, k] = Matrix(LinearAlgebra.qr(trial).Q)
    end
    mmn = (;
        data = [
            (r == c ? 0.9 : 0.0) + 0.01cis(0.31r + 0.23c + 0.11n * k) for
            r in 1:nw, c in 1:nw, n in 1:nn, k in 1:nk
        ],
        neighbors = [mod1(k + n, nk) for n in 1:nn, k in 1:nk],
        num_neighbors = nn,
    )
    stencil = engine.FastStencilPlan(
        [0.2sin(a + n + k) for a in 1:3, n in 1:nn, k in 1:nk],
        [0.7, 1.1, 0.9],
        [1, 2, 3],
        0.0,
    )
    w = engine._fast_workspace(frames, nn)
    engine._fast_links!(w, mmn)
    fast_engine_check_diagonal_trials(w, mmn, stencil, engine.FastUnconstrainedGauge())
end

@testset "WIN Fortran site_symmetry booleans" begin
    engine = WannierNLQGWannier
    mktempdir() do directory
        paths = fast_engine_fixture(directory).paths
        text = read(paths.win_file, String)
        for (tokens, expected) in (
            ((".true.", "true", ".t.", "t", ".TrUe.", "TrUe", ".T.", "T"), true),
            ((".false.", "false", ".f.", "f", ".FaLsE.", "FaLsE", ".F.", "F"), false),
        )
            for token in tokens
                write(
                    paths.win_file,
                    replace(text, "site_symmetry = .false." => "site_symmetry = $token"),
                )
                @test engine._fast_read_win(paths.win_file).site_symmetry == expected
            end
        end
        for token in ("yes", "no", "1", "0", ".true", "false.", ".", "truth")
            write(
                paths.win_file,
                replace(text, "site_symmetry = .false." => "site_symmetry = $token"),
            )
            @test_throws ArgumentError("invalid WIN boolean") engine._fast_read_win(paths.win_file)
        end
    end
end

@testset "Independent opt-in fast full-band engine" begin
    # Lazy activation uses the existing facade and its existing world-age boundary.
    @test_throws ArgumentError WannierNLQG.Wannierization.construct_wannier_functions_fast(
        win_file = "absent.win",
        eig_file = "absent.eig",
        mmn_file = "absent.mmn",
        amn_file = "absent.amn",
        output_dir = "unused",
        purpose = :invalid,
    )
    engine = WannierNLQGWannier
    io = WannierNLQG.IO
    core = WannierNLQG.Core
    facade = WannierNLQG.Wannierization
    mktempdir() do directory
        fixture = fast_engine_fixture(joinpath(directory, "input"))
        fortran = fast_engine_fixture(joinpath(directory, "fortran"); fortran = true)
        input = engine._fast_read_win(fixture.paths.win_file)
        @test input.num_bands == input.num_wann == 2
        @test input.num_iter == 80 && input.conv_tol == 1e-12 && input.conv_window == 3
        @test input.dis_num_iter == 0 && input.dis_conv_tol == 1e-10 && input.dis_conv_window == 3
        @test input.dis_win_min == -9 && input.dis_win_max == 9
        @test input.dis_froz_min == -1 && input.dis_froz_max == 1 && input.dis_mix_ratio == 0.5
        @test input.site_symmetry == false && input.mp_grid == (2, 2, 2)
        @test maximum(
            abs,
            input.real_lattice * input.reciprocal_lattice' / (2pi) - LinearAlgebra.I,
        ) <= 1e-10
        reference_eig = io.read_wannier_eig(fixture.paths.eig_file)
        reference_mmn = io.read_wannier_mmn(fixture.paths.mmn_file)
        reference_amn = io.read_wannier_amn(fixture.paths.amn_file)
        for paths in (fixture.paths, fortran.paths)
            @test maximum(
                abs,
                engine._fast_read_eig(paths.eig_file, 2, 8).data - reference_eig.data,
            ) == 0.0
            parsed_mmn = engine._fast_read_mmn(paths.mmn_file)
            @test maximum(abs, parsed_mmn.data - reference_mmn.data) == 0.0
            @test parsed_mmn.neighbors == reference_mmn.neighbors
            @test parsed_mmn.reciprocal_shifts == reference_mmn.reciprocal_shifts
            @test maximum(abs, engine._fast_read_amn(paths.amn_file).data - reference_amn.data) ==
                  0.0
        end
        numeric = joinpath(directory, "numeric.txt")
        tokens = (
            "4.9406564584124654e-324",
            "2.2250738585072014e-308",
            "1.7976931348623157e308",
            "-0.00000000000000000e0",
            "1.00000000000000011102230246251565404236316680908203125e0",
        )
        write(numeric, join(tokens, '\n'))
        cursor = engine._fast_ascii_cursor(numeric)
        for token in tokens
            @test isequal(engine._parse_ascii_float(cursor), parse(Float64, token))
        end
        integer_tokens = (string(typemin(Int)), string(typemax(Int)), "+17", "-0")
        write(numeric, join(integer_tokens, '\n'))
        cursor = engine._fast_ascii_cursor(numeric)
        for token in integer_tokens
            @test engine._parse_ascii_int(cursor) == parse(Int, token)
        end
        for token in ("1e+", "1.0junk", "NaN", "Inf", "0x1p0")
            write(numeric, token)
            @test_throws ArgumentError engine._parse_ascii_float(engine._fast_ascii_cursor(numeric))
        end
        for token in (string(typemax(Int)) * "0", "1.5", "+")
            write(numeric, token)
            @test_throws ArgumentError engine._parse_ascii_int(engine._fast_ascii_cursor(numeric))
        end
        win_text = read(fixture.paths.win_file, String)
        modified_win = joinpath(directory, "modified.win")
        write(modified_win, replace(win_text, "angstrom" => "bohr"))
        @test maximum(
            abs,
            engine._fast_read_win(modified_win).real_lattice - input.real_lattice * 0.529177210903,
        ) == 0.0
        defaults = filter(
            line ->
                !startswith(lowercase(line), "num_iter") &&
                !startswith(lowercase(line), "conv_") &&
                !startswith(lowercase(line), "dis_num_iter") &&
                !startswith(lowercase(line), "dis_conv_"),
            split(win_text, '\n'),
        )
        write(modified_win, join(defaults, '\n'))
        defaults_input = engine._fast_read_win(modified_win)
        @test (defaults_input.num_iter, defaults_input.conv_tol, defaults_input.conv_window) ==
              (100, 1e-10, -1)
        @test (
            defaults_input.dis_num_iter,
            defaults_input.dis_conv_tol,
            defaults_input.dis_conv_window,
        ) == (200, 1e-10, 3)
        workspace = engine._fast_workspace(
            engine._fast_initial_frames(reference_amn),
            reference_mmn.num_neighbors,
        )
        stencil = engine._fast_stencil(input, reference_mmn)
        engine._fast_links!(workspace, reference_mmn)
        kernels = (;
            objective! = engine._fast_objective!,
            gradient! = engine._fast_gradient!,
            spectrum! = engine._fast_direction_spectrum!,
            rotations! = engine._fast_rotations!,
            trial_links! = engine._fast_trial_links!,
            commit! = engine._fast_commit_trial!,
        )
        fast_engine_hot_allocations(kernels, workspace, reference_mmn, stencil)
        @test fast_engine_hot_allocations(kernels, workspace, reference_mmn, stencil) == 0
        fast_engine_check_diagonal_trials(
            workspace,
            reference_mmn,
            stencil,
            engine.FastUnconstrainedGauge(),
        )
        first = facade.construct_wannier_functions_fast(;
            fixture.paths...,
            output_dir = joinpath(directory, "first"),
        )
        second = WannierNLQGWannier.construct_wannier_functions_fast(;
            fixture.paths...,
            output_dir = joinpath(directory, "second"),
        )
        @test first.stop != "NOT_STOPPED"
        @test first.u_steps > 0
        @test first.final_omega_total < first.initial_objective
        @test maximum(abs, first.centers - fixture.centers) < 1e-6
        @test first.max_isometry_error <= 1e-10
        @test maximum(abs, first.v_matrix - second.v_matrix) == 0.0
        @test maximum(abs, first.hamiltonian_r - second.hamiltonian_r) == 0.0
        @test maximum(abs, first.position_r - second.position_r) == 0.0
        @test first.checkpoint_h5_path === nothing
        @test !isfile(joinpath(directory, "first", "native.wannierization.h5"))
        loaded = io.read_real_space_operator_bundle(first.model_h5_path)
        @test loaded.manifest.schema_version == "3.0"
        @test all(==(1), loaded.degeneracies)
        @test maximum(
            abs,
            loaded.operators[core.REAL_SPACE_HAMILTONIAN].data - first.hamiltonian_r,
        ) == 0.0
        @test maximum(abs, loaded.operators[core.REAL_SPACE_POSITION].data - first.position_r) ==
              0.0
        qualification = facade.construct_wannier_functions_fast(;
            fixture.paths...,
            output_dir = joinpath(directory, "qualification"),
            purpose = :qualification,
        )
        accepted_keys = (
            "case",
            "status",
            "stop",
            "Z_steps",
            "U_steps",
            "trials",
            "failed_trials",
            "initial_objective",
            "spreads",
            "centers",
        )
        summaries = [
            JSON3.read(read(result.summary_json_path, String)) for
            result in (first, second, qualification)
        ]
        for key in accepted_keys
            @test isequal(summaries[1][key], summaries[2][key])
            @test isequal(summaries[1][key], summaries[3][key])
        end
        @test isfile(qualification.checkpoint_h5_path)
        native = facade.read_wannierization_checkpoint_hdf5(qualification.checkpoint_h5_path)
        @test maximum(abs, native.v_matrix - qualification.v_matrix) == 0.0
        @test native.input_summary["restart_eligible"] == "false"
        reference = facade.build_wannier_tight_binding_model(native, reference_eig, reference_mmn)
        @test reference.r_vectors == qualification.r_vectors
        @test maximum(abs, reference.hamiltonian_r - qualification.hamiltonian_r) <= 1e-13
        @test maximum(abs, reference.position_r - qualification.position_r) <= 1e-13
        skipped = facade.construct_wannier_functions_fast(;
            fixture.paths...,
            output_dir = joinpath(directory, "skipped"),
            num_iter = 0,
            write_model_h5 = false,
            write_summary_json = false,
        )
        @test skipped.stop == "OPTIMIZATION_SKIPPED" &&
              skipped.status == facade.COMPLETED_WITH_WARNINGS
        @test skipped.u_steps == 0 &&
              skipped.model_h5_path === nothing &&
              skipped.summary_json_path === nothing
        disentangled_full = facade.construct_wannier_functions_fast(;
            fixture.paths...,
            output_dir = joinpath(directory, "full_disentangled"),
            dis_num_iter = 1,
        )
        @test disentangled_full.z_steps == 1
        @test disentangled_full.max_isometry_error <= 1e-12
        @test first.z_steps == 0 && first.timings_ms.disentangle_ms == 0.0
        for (old, replacement) in
            (("num_wann 2", "num_wann 1"), ("site_symmetry = .false.", "site_symmetry = .true."))
            write(modified_win, replace(win_text, old => replacement))
            paths = merge(fixture.paths, (; win_file = modified_win))
            @test_throws ArgumentError facade.construct_wannier_functions_fast(;
                paths...,
                output_dir = directory,
            )
        end
        @test_throws ArgumentError facade.construct_wannier_functions_fast(;
            fixture.paths...,
            output_dir = directory,
            wigner_seitz_tolerance = 0,
        )
        @test_throws ArgumentError facade.construct_wannier_functions_fast(;
            fixture.paths...,
            output_dir = directory,
            wigner_seitz_search_size = 0,
        )
        malformed = joinpath(directory, "bad.amn")
        amn_text = read(fixture.paths.amn_file, String)
        write(malformed, amn_text * last(split(chomp(amn_text), '\n')) * "\n")
        @test_throws ArgumentError engine._fast_read_amn(malformed)
        write(malformed, "header\n2 8 2\n1 1 1 NaN 0\n")
        @test_throws ArgumentError engine._fast_read_amn(malformed)
        write(malformed, "header\n2 8 2\n1 1 1 0 0\n")
        @test_throws ArgumentError engine._fast_read_amn(malformed)
    end
end

# Extend the periodic geometry to four smooth mixed bands and rectangular noisy AMN.
function fast_engine_entangled_fixture(directory; frozen = false)
    fixture = fast_engine_fixture(directory)
    paths = fixture.paths
    text = read(paths.win_file, String)
    text = replace(
        text,
        "NUM_BANDS = 2" => "NUM_BANDS = 4",
        "dis_num_iter = 0" => "dis_num_iter = 12",
        "dis_win_max = 9" => "dis_win_max = 5",
        "dis_froz_min = -1\ndis_froz_max = 1" => "",
        "dis_mix_ratio = 0.5" => "dis_mix_ratio = $(frozen ? 0.7 : 0.5)",
    )
    frozen && (text *= "\ndis_froz_max = -1\n")
    write(paths.win_file, text)
    grid = (2, 2, 2)
    points = vec([(i / 2, j / 2, k / 2) for i in 0:1, j in 0:1, k in 0:1])
    centers = [0.21 0.32 0.17; 0.63 0.24 0.38; 0.34 0.41 0.23; 0.51 0.37 0.29]
    lattice = [5.0, 6.0, 7.0]
    directions = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
    gauge = zeros(ComplexF64, 4, 4, 8)
    projection = zeros(ComplexF64, 4, 2, 8)
    for kpoint in 1:8
        theta = 0.1 + 0.04cos(2pi * points[kpoint][1])
        phi = 0.08 + 0.03cos(2pi * points[kpoint][2])
        gauge[:, :, kpoint] .= [
            cos(theta) 0 -sin(theta) 0;
            0 cos(phi) 0 -sin(phi);
            sin(theta) 0 cos(theta) 0;
            0 sin(phi) 0 cos(phi)
        ]
        projection[:, :, kpoint] .= gauge[:, 1:2, kpoint]
        projection[3, 1, kpoint] += 0.035cos(kpoint)
        projection[4, 2, kpoint] += 0.025sin(kpoint)
    end
    open(paths.eig_file, "w") do stream
        for kpoint in 1:8
            energies = (
                -2.0 + 0.05cos(kpoint),
                0.5 + 0.05sin(kpoint),
                3.0,
                5.0 + 0.4cos(2pi * points[kpoint][3]),
            )
            for band in 1:4
                println(stream, band, ' ', kpoint, ' ', fast_fixture_number(energies[band], false))
            end
        end
    end
    open(paths.mmn_file, "w") do stream
        println(stream, "Synthetic entangled periodic gauge\n4 8 6")
        for kpoint in 1:8, direction in directions
            offset = ntuple(axis -> points[kpoint][axis] + direction[axis] / 2, 3)
            target_point = ntuple(axis -> mod(offset[axis], 1.0), 3)
            target = only(findall(==(target_point), points))
            shift = ntuple(axis -> round(Int, offset[axis] - target_point[axis]), 3)
            println(stream, kpoint, ' ', target, ' ', join(shift, ' '))
            b = [2pi * direction[axis] / (grid[axis] * lattice[axis]) for axis in 1:3]
            links =
                gauge[:, :, kpoint] *
                LinearAlgebra.Diagonal(cis.(-centers * b)) *
                gauge[:, :, target]'
            for column in 1:4, row in 1:4
                value = links[row, column]
                println(
                    stream,
                    fast_fixture_number(real(value), false),
                    ' ',
                    fast_fixture_number(imag(value), false),
                )
            end
        end
    end
    open(paths.amn_file, "w") do stream
        println(stream, "Rectangular perturbed AMN\n4 8 2")
        for kpoint in 1:8, column in 1:2, band in 1:4
            value = projection[band, column, kpoint]
            println(
                stream,
                band,
                ' ',
                column,
                ' ',
                kpoint,
                ' ',
                fast_fixture_number(real(value), false),
                ' ',
                fast_fixture_number(imag(value), false),
            )
        end
    end
    return paths
end

# Measure both warmed fused assembly and spectral update, including the LAPACK view path.
function fast_engine_disentangle_hot_allocations(kernels, workspace, mmn, stencil, ratio)
    kernels.assemble!(workspace, mmn, stencil)
    kernels.step!(workspace, ratio, true)
    kernels.assemble!(workspace, mmn, stencil)
    kernels.step!(workspace, ratio, false)
    return @allocated begin
        kernels.assemble!(workspace, mmn, stencil)
        kernels.step!(workspace, ratio, false)
    end
end

@testset "W90 polar projection before frozen splitting" begin
    engine = WannierNLQGWannier
    nb, nw = 8, 3
    outer = [1, 2, 4, 5, 6, 8]
    frozen = [2]
    free = setdiff(outer, frozen)
    data = zeros(ComplexF64, nb, nw, 1)
    data[outer, :, 1] = [
        2 0.4im 0.8
        0.3 1.4 0.1im
        0.6im 0.2 0.7
        0.5 0.9im -0.3
        -0.8 0.1 0.3im
        0.2 0.5 1.1im
    ]
    windows = (; outer = [outer], frozen = [frozen], free = [free])
    frames = engine._fast_initial_disentanglement_frames((; data), windows)
    a = data[outer, :, 1]
    # P = A (A' A)^-1 A'; removing frozen rows/columns gives the free Q P Q block.
    projector = a * inv(a' * a) * a'
    free_local = findall(band -> band in free, outer)
    qpq = LinearAlgebra.Hermitian(projector[free_local, free_local])
    spectrum = LinearAlgebra.eigen(qpq)
    expected = spectrum.vectors[:, (end - 1):end]
    actual = frames[free, 2:3, 1]
    @test maximum(abs, actual * actual' - expected * expected') <= 1e-13
    @test spectrum.values[end - 1] ≈ 1.0 atol = 1e-13
    @test frames[frozen, :, 1] == ComplexF64[1 0 0]
    @test engine._fast_outside_support_error(frames, windows.outer) == 0.0
    @test engine._fast_isometry_error(frames) <= 1e-13
    raw_free = LinearAlgebra.svd(data[free, :, 1]).U[:, 1:2]
    @test LinearAlgebra.norm(actual * actual' - raw_free * raw_free') > 1e-3
    empty_windows = (; outer = [outer], frozen = [Int[]], free = [outer])
    empty_frames = engine._fast_initial_disentanglement_frames((; data), empty_windows)
    factor = LinearAlgebra.svd(a; full = false)
    @test empty_frames[outer, :, 1] == factor.U * factor.Vt
    exact_windows = (; outer = [[1, 2, 4]], frozen = [[2]], free = [[1, 4]])
    exact = engine._fast_initial_disentanglement_frames((; data), exact_windows)
    @test exact[[2, 1, 4], :, 1] == Matrix{ComplexF64}(LinearAlgebra.I, nw, nw)
    full_windows = (; outer = [outer], frozen = [[1, 2, 4]], free = [[5, 6, 8]])
    full = engine._fast_initial_disentanglement_frames((; data), full_windows)
    @test full[[1, 2, 4], :, 1] == Matrix{ComplexF64}(LinearAlgebra.I, nw, nw)
    bad = copy(data)
    bad[:, 3, :] .= bad[:, 1, :]
    for mask in (windows, empty_windows, exact_windows, full_windows)
        @test_throws ArgumentError("rank-deficient outer-window AMN") engine._fast_initial_disentanglement_frames(
            (; data = bad),
            mask,
        )
    end
end

# Independently assemble the full nb x nb field, retaining every frozen/free cross term.
function fast_engine_dense_z(frames, mmn, stencil)
    nb, nw, nk = size(frames)
    z = zeros(ComplexF64, nb, nb, nk)
    w_sum = sum(stencil.weights)
    omega_i_sum = 0.0
    for k in 1:nk
        for n in 1:mmn.num_neighbors
            target = mmn.neighbors[n, k]
            neighbor = mmn.data[:, :, n, k] * frames[:, :, target]
            z[:, :, k] += stencil.weights[n] * neighbor * neighbor'
        end
        tr_k = real(LinearAlgebra.tr(frames[:, :, k]' * z[:, :, k] * frames[:, :, k]))
        omega_i_sum += nw * w_sum - tr_k
    end
    return z, omega_i_sum / nk
end

# Measure each compact kernel, including the first damped step, after specialization.
function fast_engine_compact_allocations(dw, mmn, stencil, ratio)
    WannierNLQGWannier._fast_assemble_z_and_omega_i!(dw, mmn, stencil)
    WannierNLQGWannier._fast_disentangle_step!(dw, ratio, true)
    WannierNLQGWannier._fast_disentangle_step!(dw, ratio, false)
    assemble = @allocated WannierNLQGWannier._fast_assemble_z_and_omega_i!(dw, mmn, stencil)
    first = @allocated WannierNLQGWannier._fast_disentangle_step!(dw, ratio, true)
    step = @allocated WannierNLQGWannier._fast_disentangle_step!(dw, ratio, false)
    return (; assemble, first, step)
end

# Warm and measure invariant-spread assembly without advancing the selected subspace.
function fast_engine_assemble_allocations(dw, mmn, stencil)
    WannierNLQGWannier._fast_assemble_z_and_omega_i!(dw, mmn, stencil)
    return @allocated WannierNLQGWannier._fast_assemble_z_and_omega_i!(dw, mmn, stencil)
end

@testset "Per-k-point invariant spread avoids nk-scale cancellation" begin
    engine = WannierNLQGWannier
    nb, nw, nk, nn = 4, 2, 4096, 2
    frames = zeros(ComplexF64, nb, nw, nk)
    data = zeros(ComplexF64, nb, nb, nn, nk)
    amplitude = sqrt(1.0 - 1e-6)
    for k in 1:nk
        for column in 1:nw
            frames[column, column, k] = 1.0
        end
        for n in 1:nn, band in 1:nb
            data[band, band, n, k] = amplitude
        end
    end
    neighbors = [mod1(k + (n == 1 ? 1 : -1), nk) for n in 1:nn, k in 1:nk]
    mmn = (; data, neighbors, num_neighbors = nn)
    stencil = engine.FastStencilPlan(zeros(3, nn, nk), [0.7, 1.1], [1, 2], 0.0)
    _, omega_reference = fast_engine_dense_z(frames, mmn, stencil)
    @test 0.0 < omega_reference < 1e-5
    outer = [collect(1:nb) for _ in 1:nk]
    for frozen in ([Int[] for _ in 1:nk], [collect(1:mod(k, nw + 1)) for k in 1:nk])
        windows = (; outer, frozen, free = setdiff.(outer, frozen))
        dw = engine._fast_disentanglement_workspace(copy(frames), windows, mmn, stencil)
        @test dw.has_frozen == any(!isempty, frozen)
        if !dw.has_frozen
            @test dw.const_frozen_omega === 0.0
        end
        @test abs(engine._fast_assemble_z_and_omega_i!(dw, mmn, stencil) - omega_reference) <= 1e-14
        @test fast_engine_assemble_allocations(dw, mmn, stencil) == 0
    end
end

@testset "Compact frozen-split SMV field and invariant spread" begin
    engine = WannierNLQGWannier
    nb, nw, nk, nn = 7, 3, 3, 2
    neighbors = [2 3 1; 3 1 2]
    data = [
        0.08cis(0.31r + 0.17c + 0.23n + 0.29k) + (r == c ? 0.6 : 0.0) for
        r in 1:nb, c in 1:nb, n in 1:nn, k in 1:nk
    ]
    mmn = (; data, neighbors, num_neighbors = nn)
    stencil = engine.FastStencilPlan(zeros(3, nn, nk), [0.7, 1.1], [1, 2], 0.0)
    amn = (;
        data = [
            cis(0.13r * c + 0.07k) / (r + c) + (r == c ? 1.0 : 0.0) for
            r in 1:nb, c in 1:nw, k in 1:nk
        ]
    )
    outer = [[1, 2, 4, 5, 7], [2, 3, 4, 6, 7], [1, 3, 4, 5, 6]]
    for (support, frozen) in (
        (outer, [Int[], Int[], Int[]]),
        (outer, [[2], [3], [4]]),
        (outer, [Int[], [3], [1, 3, 4]]),
        ([[1, 2, 4], outer[2], [1, 3, 4]], [Int[], [3], [1, 3, 4]]),
        ([[1, 2, 3] for _ in 1:nk], [[1, 2, 3] for _ in 1:nk]),
    )
        windows = (; outer = support, frozen, free = setdiff.(support, frozen))
        frames = engine._fast_initial_disentanglement_frames(amn, windows)
        for ratio in (0.5, 1.0)
            dw = engine._fast_disentanglement_workspace(copy(frames), windows, mmn, stencil)
            @test dw.has_frozen == any(!isempty, frozen)
            @test dw.frames == dw.trial_frames
            @test size(dw.eig_buf) ==
                  (maximum(length.(windows.free)), maximum(length.(windows.free)))
            @test size(dw.neighbor_buf) ==
                  (maximum(length.(windows.free)), maximum(nw .- length.(frozen)))
            previous = nothing
            for iteration in 1:3
                dense, omega = fast_engine_dense_z(dw.frames, mmn, stencil)
                @test abs(engine._fast_assemble_z_and_omega_i!(dw, mmn, stencil) - omega) <= 1e-13
                expected = copy(dw.frames)
                for k in 1:nk
                    free, nf = windows.free[k], length(frozen[k])
                    needed = nw - nf
                    needed == 0 && continue
                    @test maximum(abs, dw.z_curr[k] - dense[free, free, k]) <= 1e-13
                    if length(free) > needed
                        source = dense[free, free, k]
                        if ratio < 1.0 && previous !== nothing
                            source = ratio * source + (1.0 - ratio) * previous[k]
                        end
                        spectrum = LinearAlgebra.eigen(LinearAlgebra.Hermitian(source))
                        expected[free, (nf + 1):nw, k] =
                            spectrum.vectors[:, end:-1:(end - needed + 1)]
                    else
                        expected[free, (nf + 1):nw, k] =
                            Matrix{ComplexF64}(LinearAlgebra.I, needed, needed)
                    end
                end
                if ratio < 1.0
                    previous = [
                        iteration == 1 ? dense[windows.free[k], windows.free[k], k] :
                        ratio * dense[windows.free[k], windows.free[k], k] +
                        (1.0 - ratio) * previous[k] for k in 1:nk
                    ]
                end
                engine._fast_disentangle_step!(dw, ratio, iteration == 1)
                @test dw.frames == dw.trial_frames
                for k in 1:nk
                    @test maximum(
                        abs,
                        dw.frames[:, :, k] * dw.frames[:, :, k]' -
                        expected[:, :, k] * expected[:, :, k]',
                    ) <= 1e-12
                    nf = length(frozen[k])
                    @test dw.f_free[k] == dw.frames[windows.free[k], (nf + 1):nw, k]
                    @test dw.frames[frozen[k], 1:nf, k] ==
                          Matrix{ComplexF64}(LinearAlgebra.I, nf, nf)
                end
                @test engine._fast_outside_support_error(dw.frames, support) == 0.0
                @test engine._fast_frozen_residual(dw.frames, frozen) <= 1e-12
                @test engine._fast_isometry_error(dw.frames) <= 1e-12
            end
            for bytes in values(fast_engine_compact_allocations(dw, mmn, stencil, ratio))
                @test bytes == 0
            end
        end
    end
end

@testset "Entangled disentanglement (outer and frozen windows)" begin
    facade = WannierNLQG.Wannierization
    engine = WannierNLQGWannier
    io, core = WannierNLQG.IO, WannierNLQG.Core
    mktempdir() do directory
        paths = fast_engine_entangled_fixture(joinpath(directory, "input"))
        input = engine._fast_read_win(paths.win_file)
        @test input.dis_froz_min > input.dis_froz_max
        @test input.dis_mix_ratio == 0.5
        eig = engine._fast_read_eig(paths.eig_file, 4, 8)
        mmn = engine._fast_read_mmn(paths.mmn_file)
        amn = engine._fast_read_amn(paths.amn_file)
        stencil = engine._fast_stencil(input, mmn)
        windows = engine._fast_window_masks(
            eig,
            2,
            input.dis_win_min,
            input.dis_win_max,
            input.dis_froz_min,
            input.dis_froz_max,
        )
        @test any(!, windows.included_bands)
        @test all(isempty, windows.frozen)
        frames = engine._fast_initial_disentanglement_frames(amn, windows)
        dw = engine._fast_disentanglement_workspace(copy(frames), windows, mmn, stencil)
        kernels = (;
            assemble! = engine._fast_assemble_z_and_omega_i!,
            step! = engine._fast_disentangle_step!,
        )
        # Compare the fused identity against an independent two-frame link contraction.
        omega_reference = 0.0
        for kpoint in 1:8, neighbor in 1:mmn.num_neighbors
            target = mmn.neighbors[neighbor, kpoint]
            link = frames[:, :, kpoint]' * mmn.data[:, :, neighbor, kpoint] * frames[:, :, target]
            omega_reference += stencil.weights[neighbor] * (2 - sum(abs2, link)) / 8
        end
        @test abs(kernels.assemble!(dw, mmn, stencil) - omega_reference) <= 1e-12
        fast_engine_disentangle_hot_allocations(kernels, dw, mmn, stencil, 0.5)
        @test fast_engine_disentangle_hot_allocations(kernels, dw, mmn, stencil, 0.5) == 0
        @test fast_engine_disentangle_hot_allocations(kernels, dw, mmn, stencil, 1.0) == 0
        engine._fast_extract_and_align_subspace!(dw.frames, eig, amn, windows)
        for kpoint in 1:8
            @test maximum(
                abs,
                dw.frames[:, :, kpoint] * dw.frames[:, :, kpoint]' -
                dw.trial_frames[:, :, kpoint] * dw.trial_frames[:, :, kpoint]',
            ) <= 1e-12
        end
        first = facade.construct_wannier_functions_fast(;
            paths...,
            output_dir = joinpath(directory, "first"),
        )
        second = WannierNLQGWannier.construct_wannier_functions_fast(;
            paths...,
            output_dir = joinpath(directory, "second"),
        )
        qualification = facade.construct_wannier_functions_fast(;
            paths...,
            output_dir = joinpath(directory, "qualification"),
            purpose = :qualification,
        )
        @test first.z_steps > 0
        @test first.z_final_omega_i <= first.z_initial_omega_i + 1e-12
        @test engine._fast_outside_support_error(first.v_matrix, windows.outer) == 0.0
        @test first.max_isometry_error <= 1e-12
        @test maximum(abs, first.v_matrix - second.v_matrix) == 0.0
        accepted_keys = (
            "case",
            "status",
            "stop",
            "Z_steps",
            "U_steps",
            "trials",
            "failed_trials",
            "initial_objective",
            "spreads",
            "centers",
        )
        summaries = [
            JSON3.read(read(result.summary_json_path, String)) for
            result in (first, second, qualification)
        ]
        for key in accepted_keys
            @test isequal(summaries[1][key], summaries[2][key])
            @test isequal(summaries[1][key], summaries[3][key])
        end
        for result in (first, qualification)
            loaded = io.read_real_space_operator_bundle(result.model_h5_path)
            @test loaded.manifest.schema_version == "3.0"
            @test maximum(
                abs,
                loaded.operators[core.REAL_SPACE_HAMILTONIAN].data - result.hamiltonian_r,
            ) == 0.0
            @test maximum(
                abs,
                loaded.operators[core.REAL_SPACE_POSITION].data - result.position_r,
            ) == 0.0
        end
        native = facade.read_wannierization_checkpoint_hdf5(qualification.checkpoint_h5_path)
        @test native.restart_state.included_bands == windows.included_bands
        @test native.restart_state.optimizer_state.z_steps == qualification.z_steps
        @test native.restart_state.optimizer_state.disentanglement_objective_history ==
              qualification.disentanglement_objective_history
        @test native.status == qualification.status
        @test native.input_summary["stopping_reason"] == qualification.stop
        reference = facade.build_wannier_tight_binding_model(native, eig, mmn)
        @test reference.r_vectors == qualification.r_vectors
        @test maximum(abs, reference.hamiltonian_r - qualification.hamiltonian_r) <= 1e-13
        @test maximum(abs, reference.position_r - qualification.position_r) <= 1e-13
        projected = facade.construct_wannier_functions_fast(;
            paths...,
            output_dir = joinpath(directory, "projected"),
            dis_num_iter = 0,
            num_iter = 0,
            write_model_h5 = false,
            write_summary_json = false,
        )
        @test projected.z_steps == 0 && projected.z_initial_omega_i == projected.z_final_omega_i
        limited = facade.construct_wannier_functions_fast(;
            paths...,
            output_dir = joinpath(directory, "limited"),
            dis_num_iter = 1,
            dis_conv_tol = 0.0,
            dis_conv_window = 3,
            num_iter = 0,
            write_model_h5 = false,
            write_summary_json = false,
        )
        @test limited.z_steps == 1 && limited.status == facade.MAX_ITERATIONS
        @test limited.stop == "MAX_ITERATIONS_REACHED"
        converged = facade.construct_wannier_functions_fast(;
            paths...,
            output_dir = joinpath(directory, "converged"),
            dis_num_iter = 3,
            dis_conv_tol = 1e6,
            dis_conv_window = 1,
            num_iter = 0,
            write_model_h5 = false,
            write_summary_json = false,
        )
        @test converged.z_steps == 1 && converged.status == facade.COMPLETED_WITH_WARNINGS
        @test converged.stop == "OPTIMIZATION_SKIPPED"
        frozen_paths =
            fast_engine_entangled_fixture(joinpath(directory, "frozen_input"); frozen = true)
        frozen_input = engine._fast_read_win(frozen_paths.win_file)
        @test frozen_input.dis_froz_min == -Inf && frozen_input.dis_froz_max == -1
        frozen_windows = engine._fast_window_masks(
            eig,
            2,
            frozen_input.dis_win_min,
            frozen_input.dis_win_max,
            frozen_input.dis_froz_min,
            frozen_input.dis_froz_max,
        )
        @test all(bands -> bands == [1], frozen_windows.frozen)
        frozen_dw = engine._fast_disentanglement_workspace(
            engine._fast_initial_disentanglement_frames(amn, frozen_windows),
            frozen_windows,
            mmn,
            stencil,
        )
        fast_engine_disentangle_hot_allocations(kernels, frozen_dw, mmn, stencil, 0.7)
        @test fast_engine_disentangle_hot_allocations(kernels, frozen_dw, mmn, stencil, 0.7) == 0
        @test engine._fast_frozen_residual(frozen_dw.frames, frozen_windows.frozen) <= 1e-12
        frozen = facade.construct_wannier_functions_fast(;
            frozen_paths...,
            output_dir = joinpath(directory, "frozen"),
        )
        @test engine._fast_frozen_residual(frozen.v_matrix, frozen_windows.frozen) <= 1e-12
        @test engine._fast_outside_support_error(frozen.v_matrix, frozen_windows.outer) == 0.0
        @test frozen.max_isometry_error <= 1e-12
        loaded = io.read_real_space_operator_bundle(frozen.model_h5_path)
        @test maximum(
            abs,
            loaded.operators[core.REAL_SPACE_HAMILTONIAN].data - frozen.hamiltonian_r,
        ) == 0.0
        @test maximum(abs, loaded.operators[core.REAL_SPACE_POSITION].data - frozen.position_r) ==
              0.0
        override = facade.construct_wannier_functions_fast(;
            paths...,
            output_dir = joinpath(directory, "override"),
            dis_froz_max = -1,
            dis_mix_ratio = 0.7,
        )
        @test maximum(abs, override.v_matrix - frozen.v_matrix) == 0.0
        for controls in (
            (; dis_win_max = -1),
            (; dis_froz_max = 3.1),
            (; dis_mix_ratio = 0.0),
            (; dis_mix_ratio = -0.1),
            (; dis_mix_ratio = 1.1),
            (; dis_num_iter = -1),
            (; dis_win_min = 0.0, dis_froz_max = -1),
        )
            @test_throws ArgumentError facade.construct_wannier_functions_fast(;
                paths...,
                controls...,
                output_dir = directory,
            )
        end
        text = read(paths.win_file, String)
        modified = joinpath(directory, "modified.win")
        write(modified, replace(text, "site_symmetry = .false." => "site_symmetry = .true."))
        @test_throws ArgumentError facade.construct_wannier_functions_fast(;
            merge(paths, (; win_file = modified))...,
            output_dir = directory,
        )
        write(modified, text * "\ndis_froz_min = 3.5\n")
        @test engine._fast_read_win(modified).dis_froz_max == Inf
        write(modified, text * "\ndis_froz_min = 2\ndis_froz_max = -2\n")
        @test engine._fast_read_win(modified).dis_froz_min >
              engine._fast_read_win(modified).dis_froz_max
    end
end

@testset "Unitary SAWF localization" begin
    facade = WannierNLQG.Wannierization
    sf = WannierNLQG.SymmetryFoundation
    engine = WannierNLQGWannier
    io, core = WannierNLQG.IO, WannierNLQG.Core
    mktempdir() do directory
        fixture = fast_engine_sawf_fixture(joinpath(directory, "input"))
        rep, basis, plan = fixture.rep, fixture.basis, fixture.plan
        input = engine._fast_read_win(fixture.paths.win_file)
        mmn = io.read_wannier_mmn(fixture.paths.mmn_file)
        amn = io.read_wannier_amn(fixture.paths.amn_file)
        eig = io.read_wannier_eig(fixture.paths.eig_file)
        symmetry = engine._fast_unitary_star_gauge(input, rep, plan)
        @test length(symmetry.representatives) < size(amn.data, 3)
        @test any(>(1), symmetry.counts)
        @test any(stabs -> size(stabs, 3) > 1, symmetry.stabilizers)
        @test any(!iszero, plan.wannier_shifts)
        @test engine._fast_frame_covariance_error(amn.data, rep, plan) <= 1e-12
        @test maximum(abs, engine._fast_initial_sawf_centers(basis, rep) - fixture.centers) == 0.0
        frames = engine._fast_initial_sawf_frames(amn, symmetry)
        @test engine._fast_isometry_error(frames) <= 1e-12
        @test engine._fast_frame_covariance_error(frames, rep, plan) <= 1e-12
        # Compare affine maps with the direct fractional-coordinate group sum.
        raw_centers = [0.31 -0.27 0.19; 0.62 0.43 -0.38]
        raw_spreads = [0.37, 0.83]
        direct_centers, direct_spreads = zeros(2, 3), zeros(2)
        fractional = raw_centers * inv(rep.real_lattice)
        for (op, operation) in enumerate(rep.operations), source in 1:2
            transformed =
                operation.rotation_fractional * fractional[source, :] +
                operation.translation_fractional - plan.wannier_shifts[:, source, op]
            for target in 1:2
                weight = abs2(plan.representation_matrices[target, source, op])
                direct_centers[target, :] .+= weight .* transformed
                direct_spreads[target] += weight * raw_spreads[source]
            end
        end
        direct_centers = direct_centers * rep.real_lattice / length(rep.operations)
        direct_spreads ./= length(rep.operations)
        mapped_centers =
            reshape(symmetry.center_linear * vec(raw_centers) + symmetry.center_offset, 2, 3)
        @test maximum(abs, mapped_centers - direct_centers) <= 1e-14
        @test maximum(abs, symmetry.spread_linear * raw_spreads - direct_spreads) <= 1e-14
        w = engine._fast_workspace(copy(frames), mmn.num_neighbors)
        stencil = engine._fast_stencil(input, mmn)
        engine._fast_links!(w, mmn)
        copyto!(w.centers, fixture.centers)
        engine._fast_reference!(w, stencil)
        kernels = (;
            objective! = engine._fast_objective!,
            gradient! = engine._fast_gradient!,
            spectrum! = engine._fast_direction_spectrum!,
            rotations! = engine._fast_rotations!,
            trial_links! = engine._fast_trial_links!,
            commit! = engine._fast_commit_trial!,
        )
        allocations = fast_engine_sawf_hot_allocations(kernels, w, mmn, stencil, symmetry)
        for bytes in values(allocations)
            @test bytes == 0
        end
        fast_engine_check_diagonal_trials(w, mmn, stencil, symmetry)
        # Nonrepresentative spectra must remain untouched, even with poisoned directions.
        mates = setdiff(axes(w.direction, 3), symmetry.representatives)
        for k in mates
            w.direction[:, :, k] .= NaN
            w.eig_vecs[:, :, k] .= NaN
            w.eig_vals[:, k] .= NaN
        end
        engine._fast_direction_spectrum!(w, symmetry)
        for k in mates
            @test all(isnan, w.eig_vals[:, k])
            @test all(value -> isnan(real(value)), w.eig_vecs[:, :, k])
        end
        engine._fast_rotations!(w, 0.1, symmetry)
        @test all(isfinite, w.rotation)
        for k in axes(w.rotation, 3)
            r = symmetry.representative_for[k]
            matrix = symmetry.conjugator[:, :, k]
            @test LinearAlgebra.norm(
                w.rotation[:, :, k] - matrix * w.rotation[:, :, r] * matrix',
            ) <= 1e-12
        end
        first = facade.construct_wannier_functions_fast(;
            fixture.paths...,
            band_representation = rep,
            projection_basis = basis,
            output_dir = joinpath(directory, "first"),
        )
        second = WannierNLQGWannier.construct_wannier_functions_fast(;
            fixture.paths...,
            band_representation = rep,
            projection_basis = basis,
            output_dir = joinpath(directory, "second"),
        )
        qualification = facade.construct_wannier_functions_fast(;
            fixture.paths...,
            band_representation = rep,
            projection_basis = basis,
            symmetry_plan = plan,
            purpose = :qualification,
            output_dir = joinpath(directory, "qualification"),
        )
        explicit_plan = facade.construct_wannier_functions_fast(;
            fixture.paths...,
            band_representation = rep,
            symmetry_plan = plan,
            output_dir = joinpath(directory, "explicit_plan"),
        )
        for result in (first, second, qualification, explicit_plan)
            @test result.status == facade.COMPLETED
            @test result.u_steps > 0
            @test result.final_omega_total < result.initial_objective
            @test maximum(abs, result.centers - fixture.centers) <= 1e-6
            @test result.max_isometry_error <= 1e-12
            @test result.max_frame_covariance_error <= 1e-11
        end
        @test maximum(abs, first.v_matrix - second.v_matrix) == 0.0
        @test first.z_steps == 0 && first.disentangle_ms == 0.0
        @test first.checkpoint_h5_path === nothing
        accepted_keys = (
            "case",
            "status",
            "stop",
            "Z_steps",
            "U_steps",
            "trials",
            "failed_trials",
            "initial_objective",
            "spreads",
            "centers",
        )
        summaries = [
            JSON3.read(read(result.summary_json_path, String)) for
            result in (first, second, qualification)
        ]
        for key in accepted_keys
            @test isequal(summaries[1][key], summaries[2][key])
            @test isequal(summaries[1][key], summaries[3][key])
        end
        for result in (first, qualification)
            loaded = io.read_real_space_operator_bundle(result.model_h5_path)
            @test all(==(1), loaded.degeneracies)
            @test maximum(
                abs,
                loaded.operators[core.REAL_SPACE_HAMILTONIAN].data - result.hamiltonian_r,
            ) == 0.0
            for axis in 1:3
                @test maximum(
                    abs,
                    loaded.operators[core.REAL_SPACE_POSITION].data[:, :, axis, :] -
                    result.position_r[:, :, axis, :],
                ) == 0.0
            end
        end
        native = facade.read_wannierization_checkpoint_hdf5(qualification.checkpoint_h5_path)
        @test maximum(abs, native.v_matrix - qualification.v_matrix) == 0.0
        for (key, value) in (
            "requested_wannierization_mode" => "symmetry_adapted",
            "effective_wannierization_mode" => "symmetry_adapted",
            "representation_source" => "provided",
            "symmetry_constraints_applied" => "true",
            "restart_eligible" => "false",
            "algorithm_profile" => "fast_unitary_sawf_fletcher_reeves",
            "effective_algorithm_profile" => "fast_unitary_sawf_fletcher_reeves",
            "localization_algorithm" => "fast_unitary_sawf_fletcher_reeves",
        )
            @test native.input_summary[key] == value
        end
        reference = facade.build_wannier_tight_binding_model(native, eig, mmn)
        @test reference.r_vectors == qualification.r_vectors
        @test maximum(abs, reference.hamiltonian_r - qualification.hamiltonian_r) <= 1e-13
        @test maximum(abs, reference.position_r - qualification.position_r) <= 1e-13
        # The no-drift terminal path preserves the exact accepted frame bytes.
        terminal = engine._fast_workspace(copy(first.v_matrix), mmn.num_neighbors)
        terminal.centers .= first.centers
        terminal.spreads .= first.spreads
        snapshot = copy(terminal.frames)
        engine._fast_terminal!(terminal, mmn, stencil, symmetry)
        @test maximum(abs, terminal.frames - snapshot) == 0.0
        terminal.frames .*= 1 + 1e-8
        repaired = engine._fast_terminal!(terminal, mmn, stencil, symmetry)
        @test repaired.isometry <= 1e-12
        @test repaired.frame_covariance <= 1e-11
        terminal.frames[:, :, mates[1]] .*= cis(0.01)
        @test_throws ArgumentError engine._fast_terminal!(terminal, mmn, stencil, symmetry)
        # Singular intertwiners must not be replaced with arbitrary orthonormal frames.
        singular_amn = deepcopy(amn)
        r = symmetry.representatives[1]
        singular_amn.data[:, :, r] .= fixture.gauge[:, :, r] * LinearAlgebra.Diagonal([1, -1])
        @test_throws ArgumentError engine._fast_initial_sawf_frames(singular_amn, symmetry)
        @test_throws ArgumentError facade.construct_wannier_functions_fast(;
            fixture.paths...,
            output_dir = directory,
        )
        @test_throws ArgumentError facade.construct_wannier_functions_fast(;
            fixture.paths...,
            band_representation = rep,
            output_dir = directory,
        )
        antiunitary = deepcopy(rep)
        op = antiunitary.operations[2]
        antiunitary.operations[2] = sf.SymmetryOperation(
            op.rotation_fractional,
            op.translation_fractional,
            op.rotation_cartesian,
            true,
        )
        @test_throws ArgumentError facade.construct_wannier_functions_fast(;
            fixture.paths...,
            band_representation = antiunitary,
            symmetry_plan = plan,
            output_dir = directory,
        )
        mismatch = deepcopy(plan)
        mismatch.operations[2] = mismatch.operations[1]
        @test_throws ArgumentError facade.construct_wannier_functions_fast(;
            fixture.paths...,
            band_representation = rep,
            symmetry_plan = mismatch,
            output_dir = directory,
        )
        shifted = deepcopy(plan)
        shifted.operations[2].translation_fractional[1] += 0.25
        @test_throws ArgumentError engine._fast_unitary_star_gauge(input, rep, shifted)
        incomplete = deepcopy(plan)
        pop!(incomplete.operations)
        @test_throws ArgumentError engine._fast_unitary_star_gauge(input, rep, incomplete)
        for dis_iterations in (1, 2)
            full_dis = facade.construct_wannier_functions_fast(;
                fixture.paths...,
                band_representation = rep,
                symmetry_plan = plan,
                dis_num_iter = dis_iterations,
                output_dir = joinpath(directory, "full_dis_$dis_iterations"),
            )
            @test full_dis.z_steps == dis_iterations
            @test full_dis.max_isometry_error <= 1e-12
            @test full_dis.max_frame_covariance_error <= 1e-11
            for k in axes(full_dis.v_matrix, 3)
                frame = full_dis.v_matrix[:, :, k]
                @test LinearAlgebra.norm(frame * frame' - LinearAlgebra.I) <= 1e-12
            end
        end
        text = read(fixture.paths.win_file, String)
        modified = joinpath(directory, "modified.win")
        write(modified, replace(text, "num_wann = 2" => "num_wann = 1"))
        @test_throws ArgumentError facade.construct_wannier_functions_fast(;
            merge(fixture.paths, (; win_file = modified))...,
            band_representation = rep,
            symmetry_plan = plan,
            output_dir = directory,
        )
        # Any symmetry argument opts in even when WIN does not request site symmetry.
        write(modified, replace(text, "site_symmetry = .true." => "site_symmetry = .false."))
        opt_in = facade.construct_wannier_functions_fast(;
            merge(fixture.paths, (; win_file = modified))...,
            band_representation = rep,
            projection_basis = basis,
            num_iter = 0,
            output_dir = joinpath(directory, "opt_in"),
        )
        @test opt_in.max_frame_covariance_error <= 1e-11
    end
end

@testset "WIN MP coordinates recover decimal rounding only for Gamma-centered grids" begin
    engine = WannierNLQGWannier
    for (grid, coordinates) in ((14, Float64.(-6:7) ./ 14), (2, [0.25, 0.75]))
        rows = join(
            (iszero(k) ? "-0.000000000000 0 0" : @sprintf("%.12f 0 0", k) for k in coordinates),
            '\n',
        )
        text = """
        num_bands = 1
        num_wann = 1
        mp_grid = $grid 1 1
        begin unit_cell_cart
        angstrom
        1 0 0
        0 1 0
        0 0 1
        end unit_cell_cart
        begin kpoints
        $rows
        end kpoints
        """
        bytes = [collect(codeunits(text)); 0x00]
        cursor = engine.FastAsciiCursor(bytes, 1, length(bytes) - 1, Ref(Ptr{UInt8}(0)))
        input = engine._fast_read_win(cursor)
        expected = zeros(length(coordinates), 3)
        expected[:, 1] = coordinates
        @test input.mp_grid == (grid, 1, 1)
        @test maximum(abs, input.kpoints - expected) == 0.0
        @test isequal(input.kpoints, expected)
    end
end

@testset "WIN colon directives preserve ignored projection syntax" begin
    engine = WannierNLQGWannier
    mktempdir() do directory
        paths = fast_engine_fixture(directory).paths
        text = replace(
            read(paths.win_file, String),
            "mp_grid = 2 2 2" => "mp_grid : 2 2 2",
            "site_symmetry = .false." => "site_symmetry : T",
        )
        projection = "f=0,0,0:s"
        text *= "\nbegin projections\n$projection\nend projections\n"
        bytes = [collect(codeunits(text)); 0x00]
        cursor = engine.FastAsciiCursor(bytes, 1, length(bytes) - 1, Ref(Ptr{UInt8}(0)))
        input = engine._fast_read_win(cursor)
        @test input.mp_grid == (2, 2, 2)
        @test input.site_symmetry
        @test occursin(projection, String(bytes[1:(end - 1)]))
    end
end

@testset "B2 disentangled unitary SAWF outer and frozen windows" begin
    engine, facade = WannierNLQGWannier, WannierNLQG.Wannierization
    io, core = WannierNLQG.IO, WannierNLQG.Core
    mktempdir() do directory
        for frozen in (false, true)
            root = joinpath(directory, frozen ? "frozen" : "outer")
            fixture = fast_engine_b2_fixture(joinpath(root, "input"); frozen)
            rep, plan = fixture.rep, fixture.plan
            input = engine._fast_read_win(fixture.paths.win_file)
            eig = engine._fast_read_eig(fixture.paths.eig_file, 4, 9)
            mmn = engine._fast_read_mmn(fixture.paths.mmn_file)
            amn = engine._fast_read_amn(fixture.paths.amn_file)
            stencil = engine._fast_stencil(input, mmn)
            sym = engine._fast_unitary_star_gauge(input, rep, plan)
            @test sym.symmetry_tolerance == 1e-8 && sym.covariance_tolerance == 1e-9
            windows = engine._fast_window_masks(
                eig,
                2,
                input.dis_win_min,
                input.dis_win_max,
                input.dis_froz_min,
                input.dis_froz_max,
            )
            @test all(==([1, 2, 3]), windows.outer)
            @test all(==(frozen ? [1] : Int[]), windows.frozen)
            initialized = engine._fast_initial_sawf_disentanglement_frames(amn, windows, sym)
            for k in 1:9
                frame, split = initialized.frames[:, :, k], initialized.z_frames[:, :, k]
                @test maximum(abs, frame * frame' - split * split') <= 1e-12
            end
            for ratio in (0.5, 1.0)
                sw = engine._fast_sawf_disentanglement_workspace(
                    copy(initialized.z_frames),
                    windows,
                    mmn,
                    stencil,
                    sym,
                )
                _, dense_omega = fast_engine_dense_z(sw.dw.frames, mmn, stencil)
                @test abs(
                    engine._fast_assemble_z_and_omega_i!(sw.dw, mmn, stencil) - dense_omega,
                ) <= 1e-13
                for bytes in values(fast_engine_b2_allocations(sw, sym, mmn, stencil, ratio))
                    @test bytes == 0
                end
                solved = engine._fast_sawf_disentangle!(sw, mmn, stencil, sym, 4, 0.0, 3, ratio)
                @test solved.z_steps > 0
                sealed = copy(sw.dw.frames)
                engine._fast_extract_and_align_sawf_subspace!(
                    sw.dw.frames,
                    amn,
                    windows,
                    sym;
                    reference_frames = initialized.frames,
                )
                for k in 1:9
                    @test maximum(
                        abs,
                        sw.dw.frames[:, :, k] * sw.dw.frames[:, :, k]' -
                        sealed[:, :, k] * sealed[:, :, k]',
                    ) <= 1e-12
                end
                _, aligned_omega = fast_engine_dense_z(sw.dw.frames, mmn, stencil)
                @test abs(aligned_omega - solved.z_final_omega_i) <= 1e-13
            end
            first = engine.construct_wannier_functions_fast(;
                fixture.paths...,
                band_representation = rep,
                symmetry_plan = plan,
                output_dir = joinpath(root, "standalone"),
            )
            second = facade.construct_wannier_functions_fast(;
                fixture.paths...,
                band_representation = rep,
                symmetry_plan = plan,
                output_dir = joinpath(root, "facade"),
            )
            qualification = facade.construct_wannier_functions_fast(;
                fixture.paths...,
                band_representation = rep,
                symmetry_plan = plan,
                output_dir = joinpath(root, "qualification"),
                purpose = :qualification,
            )
            for result in (first, second, qualification)
                @test result.z_steps > 0
                @test result.status in (facade.COMPLETED, facade.MAX_ITERATIONS)
                @test result.z_final_omega_i <= result.z_initial_omega_i + 1e-12
                @test engine._fast_outside_support_error(result.v_matrix, windows.outer) == 0.0
                @test engine._fast_frozen_residual(result.v_matrix, windows.frozen) <= 1e-12
                @test result.max_isometry_error <= 1e-12
                @test result.max_frame_covariance_error <= 1e-10
                @test result.v_matrix == first.v_matrix
                @test result.hamiltonian_r == first.hamiltonian_r
                @test result.position_r == first.position_r
                loaded = io.read_real_space_operator_bundle(result.model_h5_path)
                @test maximum(
                    abs,
                    loaded.operators[core.REAL_SPACE_HAMILTONIAN].data - result.hamiltonian_r,
                ) == 0.0
                @test maximum(
                    abs,
                    loaded.operators[core.REAL_SPACE_POSITION].data - result.position_r,
                ) == 0.0
            end
            native = facade.read_wannierization_checkpoint_hdf5(qualification.checkpoint_h5_path)
            @test native.v_matrix == qualification.v_matrix
            @test native.restart_state.included_bands == windows.included_bands
            @test native.restart_state.optimizer_state.z_steps == qualification.z_steps
            @test native.restart_state.optimizer_state.disentanglement_objective_history ==
                  qualification.disentanglement_objective_history
            @test native.input_summary["symmetry_constraints_applied"] == "true"
            @test native.input_summary["restart_eligible"] == "false"
            legacy = facade.build_wannier_tight_binding_model(native, eig, mmn)
            @test legacy.r_vectors == qualification.r_vectors
            @test maximum(abs, legacy.hamiltonian_r - qualification.hamiltonian_r) <= 1e-13
            @test maximum(abs, legacy.position_r - qualification.position_r) <= 1e-13
            skipped = engine.construct_wannier_functions_fast(;
                fixture.paths...,
                band_representation = rep,
                symmetry_plan = plan,
                dis_num_iter = 0,
                num_iter = 0,
                write_model_h5 = false,
                write_summary_json = false,
                output_dir = joinpath(root, "skipped"),
            )
            @test skipped.z_steps == 0
            @test skipped.v_matrix == initialized.frames
            @test skipped.z_initial_omega_i == skipped.z_final_omega_i

            poisoned = deepcopy(rep)
            poisoned.sewing_matrices[4, :, :, :] .= 1e6 + 2e6im
            poisoned.sewing_matrices[:, 4, :, :] .= -3e6 + 4e6im
            poisoned_sym = engine._fast_unitary_star_gauge(input, poisoned, plan)
            engine._fast_validate_sawf_windows(windows, poisoned_sym)
            dirty_init =
                engine._fast_initial_sawf_disentanglement_frames(amn, windows, poisoned_sym)
            @test dirty_init.frames == initialized.frames
            @test dirty_init.z_frames == initialized.z_frames
            expanded = copy(initialized.frames)
            expanded[4, :, :] .= 1e9
            engine._fast_expand_sawf_frames!(
                expanded,
                poisoned,
                plan;
                outer_indices = windows.outer,
            )
            clean = copy(initialized.frames)
            engine._fast_expand_sawf_frames!(clean, rep, plan; outer_indices = windows.outer)
            @test expanded == clean
            @test engine._fast_outside_support_error(expanded, windows.outer) == 0.0
            @test engine._fast_frame_covariance_error(
                expanded,
                poisoned,
                plan;
                outer_indices = windows.outer,
            ) == engine._fast_frame_covariance_error(
                clean,
                rep,
                plan;
                outer_indices = windows.outer,
            )
            poison_result = engine.construct_wannier_functions_fast(;
                fixture.paths...,
                band_representation = poisoned,
                symmetry_plan = plan,
                write_model_h5 = false,
                write_summary_json = false,
                output_dir = joinpath(root, "poisoned"),
            )
            @test poison_result.v_matrix == first.v_matrix
            @test poison_result.hamiltonian_r == first.hamiltonian_r
            @test poison_result.position_r == first.position_r
            terminal = engine._fast_workspace(copy(first.v_matrix), mmn.num_neighbors)
            terminal.frames[2:3, :, :] .*= 1 + 1e-8
            repaired = engine._fast_terminal!(
                terminal,
                mmn,
                stencil,
                poisoned_sym;
                outer_indices = windows.outer,
                frozen_indices = windows.frozen,
            )
            @test repaired.isometry <= 1e-12 && repaired.frame_covariance <= 1e-10
            @test engine._fast_outside_support_error(terminal.frames, windows.outer) == 0.0
        end
    end
end

"""Use permutations of three axes to construct the real irreducible E representation of S3."""
function fast_engine_b2_group_actions()
    sf = WannierNLQG.SymmetryFoundation
    permutations = ((1, 2, 3), (2, 3, 1), (3, 1, 2), (2, 1, 3), (1, 3, 2), (3, 2, 1))
    plane = [1 / sqrt(2) 1 / sqrt(6); -1 / sqrt(2) 1 / sqrt(6); 0 -2 / sqrt(6)]
    operations = sf.SymmetryOperation[]
    actions = Matrix{ComplexF64}[]
    for permutation in permutations
        rotation = Matrix{Int}(LinearAlgebra.I, 3, 3)[:, collect(permutation)]
        push!(operations, sf.SymmetryOperation(rotation, zeros(3), Float64.(rotation)))
        push!(actions, ComplexF64.(plane' * rotation * plane))
    end
    return (; operations, actions)
end

"""Construct a one-point algebra fixture with explicit ambient and target group actions."""
function fast_engine_b2_algebra_fixture(operations, actions, targets, embedding)
    engine, sf = WannierNLQGWannier, WannierNLQG.SymmetryFoundation
    nb, nw = size(embedding)
    nops = length(operations)
    lattice = Matrix{Float64}(LinearAlgebra.I, 3, 3)
    input = engine.FastWannierInput(
        nb,
        nw,
        (1, 1, 1),
        true,
        0,
        1e-12,
        3,
        2,
        1e-12,
        3,
        -Inf,
        Inf,
        Inf,
        -Inf,
        0.5,
        lattice,
        2pi * lattice,
        zeros(1, 3),
    )
    rep = sf.BandRepresentation(
        "1.0",
        :synthetic,
        false,
        lattice,
        2pi * lattice,
        (1, 1, 1),
        zeros(1, 3),
        zeros(nb, 1),
        operations,
        ones(Int, nops, 1),
        zeros(Int, 3, nops, 1),
        reshape(cat(actions...; dims = 3), nb, nb, nops, 1),
        ones(Int, nb, 1),
        [1],
        [1],
        [1],
    )
    plan = sf.WannierSymmetryPlan(operations, cat(targets...; dims = 3), zeros(Int, 3, nw, nops))
    sym = engine._fast_unitary_star_gauge(input, rep, plan)
    windows = (; outer = [collect(1:nb)], frozen = [Int[]], free = [collect(1:nb)])
    amn = (; data = reshape(ComplexF64.(embedding), nb, nw, 1))
    mmn = (;
        data = reshape(Matrix{ComplexF64}(LinearAlgebra.I, nb, nb), nb, nb, 1, 1),
        neighbors = ones(Int, 1, 1),
        num_neighbors = 1,
    )
    stencil = engine.FastStencilPlan(zeros(3, 1, 1), [1.0], [1], 0.0)
    initialized = engine._fast_initial_sawf_disentanglement_frames(amn, windows, sym)
    sw = engine._fast_sawf_disentanglement_workspace(
        initialized.z_frames,
        windows,
        mmn,
        stencil,
        sym,
    )
    return (; sym, windows, amn, mmn, stencil, sw)
end

@testset "B2 invariance and character checks at irrep crossings and degenerate cutoffs" begin
    engine = WannierNLQGWannier
    group = fast_engine_b2_group_actions()
    # A split across two equivalent E copies has the correct trace at EVERY operation,
    # yet its compressed sewing loses Frobenius norm. Character-only screening is unsafe.
    actions = Matrix{ComplexF64}[]
    permutation = [1, 4, 2, 3]
    for action in group.actions
        doubled = zeros(ComplexF64, 4, 4)
        doubled[1:2, 1:2] = action
        doubled[3:4, 3:4] = action
        push!(actions, doubled[permutation, permutation])
    end
    embedding = zeros(ComplexF64, 4, 2)
    embedding[1, 1], embedding[3, 2] = 1, 1
    fixture = fast_engine_b2_algebra_fixture(group.operations, actions, group.actions, embedding)
    candidate = Matrix{ComplexF64}(LinearAlgebra.I, 4, 4)[:, 3:4]
    for (j, action) in enumerate(actions)
        compressed = candidate' * action * candidate
        @test abs(LinearAlgebra.tr(compressed) - fixture.sw.target_free_chars[1][j]) <= 1e-13
    end
    @test !engine._fast_sawf_candidate_matches!(fixture.sw, 1, candidate)
    fixture.sw.dw.z_curr[1] .= Matrix{ComplexF64}(LinearAlgebra.I, 4, 4)
    engine._fast_sawf_disentangle_step!(fixture.sw, fixture.sym, 1.0, true)
    chosen = fixture.sw.dw.f_free[1]
    @test engine._fast_sawf_candidate_matches!(fixture.sw, 1, chosen)
    projector = chosen * chosen'
    for action in actions
        @test LinearAlgebra.norm(projector * action - action * projector) <= 1e-12
    end

    # E plus A1 is required; the highest eigenvalue sum instead supplies E plus A2.
    # The boundary cluster E(second copy) + A1 + A2 must be refined before search.
    actions, targets = Matrix{ComplexF64}[], Matrix{ComplexF64}[]
    for (operation, action) in zip(group.operations, group.actions)
        ambient = zeros(ComplexF64, 6, 6)
        ambient[1:2, 1:2] = action
        ambient[3:4, 3:4] = action
        ambient[5, 5] = 1
        ambient[6, 6] = LinearAlgebra.det(operation.rotation_cartesian)
        target = zeros(ComplexF64, 3, 3)
        target[1:2, 1:2] = action
        target[3, 3] = 1
        push!(actions, ambient)
        push!(targets, target)
    end
    embedding = zeros(ComplexF64, 6, 3)
    embedding[3, 1], embedding[4, 2], embedding[5, 3] = 1, 1, 1
    fixture = fast_engine_b2_algebra_fixture(group.operations, actions, targets, embedding)
    z = Matrix{ComplexF64}(LinearAlgebra.Diagonal([8, 8, 5, 5, 5, 5]))
    fixture.sw.dw.z_curr[1] .= z
    wrong = Matrix{ComplexF64}(LinearAlgebra.I, 6, 6)[:, [1, 2, 6]]
    for action in actions
        @test abs(sum(abs2, wrong' * action * wrong) - 3) <= 1e-13
    end
    @test !engine._fast_sawf_candidate_matches!(fixture.sw, 1, wrong)
    engine._fast_sawf_disentangle_step!(fixture.sw, fixture.sym, 1.0, true)
    selected = fixture.sw.dw.f_free[1]
    expected = Matrix{ComplexF64}(LinearAlgebra.Diagonal([1, 1, 0, 0, 1, 0]))
    @test maximum(abs, selected * selected' - expected) <= 1e-12
    @test engine._fast_sawf_candidate_matches!(fixture.sw, 1, selected)
    repeated = fast_engine_b2_algebra_fixture(group.operations, actions, targets, embedding)
    repeated.sw.dw.z_curr[1] .= z
    engine._fast_sawf_disentangle_step!(repeated.sw, repeated.sym, 1.0, true)
    @test repeated.sw.dw.frames == fixture.sw.dw.frames

    # A nondegenerate E cluster can only be selected in its entirety.
    cut_actions = [action[[5, 1, 2, 6], [5, 1, 2, 6]] for action in actions]
    embedding = zeros(ComplexF64, 4, 2)
    embedding[2, 1], embedding[3, 2] = 1, 1
    cut = fast_engine_b2_algebra_fixture(group.operations, cut_actions, group.actions, embedding)
    cut.sw.dw.z_curr[1] .= LinearAlgebra.Diagonal([9, 5, 5, 1])
    engine._fast_sawf_disentangle_step!(cut.sw, cut.sym, 1.0, true)
    @test maximum(
        abs,
        cut.sw.dw.f_free[1] * cut.sw.dw.f_free[1]' - LinearAlgebra.Diagonal([0, 1, 1, 0]),
    ) <= 1e-12

    # Alignment must complete a missing E intertwiner without moving the sealed projector
    # or reducing the nonzero A1 AMN alignment.
    sealed = copy(fixture.sw.dw.frames)
    deficient = zeros(ComplexF64, 6, 3, 1)
    deficient[5, 3, 1] = 2.0
    engine._fast_extract_and_align_sawf_subspace!(
        fixture.sw.dw.frames,
        (; data = deficient),
        fixture.windows,
        fixture.sym,
    )
    aligned = fixture.sw.dw.frames[:, :, 1]
    @test maximum(abs, aligned * aligned' - expected) <= 1e-12
    @test abs(aligned[5, 3] - 1) <= 1e-12
    @test engine._fast_frame_covariance_error(
        fixture.sw.dw.frames,
        fixture.sym.representation,
        fixture.sym.plan,
    ) <= 1e-12
    reference = copy(fixture.sw.dw.frames)
    engine._fast_extract_and_align_sawf_subspace!(
        sealed,
        (; data = zeros(ComplexF64, 6, 3, 1)),
        fixture.windows,
        fixture.sym;
        reference_frames = reference,
    )
    @test maximum(abs, sealed - reference) <= 1e-12

    # No invariant block sum of dimension two can have the target E character here.
    impossible = deepcopy(cut.sw)
    impossible.target_free_chars[1] .*= 2
    @test_throws ArgumentError engine._fast_sawf_disentangle_step!(impossible, cut.sym, 1.0, true)
end

@testset "B2 fail-closed windows, sewing, AMN and covariance tolerances" begin
    engine, facade, sf =
        WannierNLQGWannier, WannierNLQG.Wannierization, WannierNLQG.SymmetryFoundation
    mktempdir() do directory
        fixture = fast_engine_b2_fixture(joinpath(directory, "input"); frozen = true)
        input = engine._fast_read_win(fixture.paths.win_file)
        rep, plan = fixture.rep, fixture.plan
        sym = engine._fast_unitary_star_gauge(input, rep, plan)
        eig = engine._fast_read_eig(fixture.paths.eig_file, 4, 9)
        amn = engine._fast_read_amn(fixture.paths.amn_file)
        windows = engine._fast_window_masks(eig, 2, -3.0, 3.0, -3.0, -1.0)
        mate = first(k for k in 1:9 if sym.representative_for[k] != k)
        for frozen_break in (false, true)
            broken = deepcopy(windows)
            if frozen_break
                broken.frozen[mate] = [2]
            else
                broken.outer[mate] = [1, 2, 4]
            end
            broken.free[mate] = setdiff(broken.outer[mate], broken.frozen[mate])
            @test_throws ArgumentError engine._fast_validate_sawf_windows(broken, sym)
        end
        for block in (:outer, :frozen, :cross)
            broken = deepcopy(rep)
            if block == :outer
                broken.sewing_matrices[3, 3, 1, 1] = 0.7
            elseif block == :frozen
                broken.sewing_matrices[1, 1, 1, 1] = 0.7
            else
                theta = 0.2
                broken.sewing_matrices[1:2, 1:2, 1, 1] =
                    [cos(theta) -sin(theta); sin(theta) cos(theta)]
            end
            broken_sym = engine._fast_unitary_star_gauge(input, broken, plan)
            @test_throws ArgumentError engine._fast_validate_sawf_windows(windows, broken_sym)
        end
        for block in (:frozen, :free)
            broken = deepcopy(amn)
            if block == :frozen
                broken.data[1, :, :] .= 0
            else
                broken.data[2:3, :, :] .= 0
            end
            @test_throws ArgumentError engine._fast_initial_sawf_disentanglement_frames(
                broken,
                windows,
                sym,
            )
        end
        no_frozen = engine._fast_window_masks(eig, 2, -3.0, 3.0, Inf, -Inf)
        broken = deepcopy(amn)
        broken.data[:, 2, :] .= 0
        @test_throws ArgumentError engine._fast_initial_sawf_disentanglement_frames(
            broken,
            no_frozen,
            sym,
        )
        antiunitary = deepcopy(rep)
        operation = antiunitary.operations[2]
        antiunitary.operations[2] = sf.SymmetryOperation(
            operation.rotation_fractional,
            operation.translation_fractional,
            operation.rotation_cartesian,
            true,
        )
        @test_throws ArgumentError facade.construct_wannier_functions_fast(;
            fixture.paths...,
            band_representation = antiunitary,
            symmetry_plan = plan,
            output_dir = directory,
        )
        for tolerance in (0.0, -1.0, Inf, NaN)
            @test_throws ArgumentError engine._fast_unitary_star_gauge(
                input,
                rep,
                plan;
                symmetry_tolerance = tolerance,
            )
            @test_throws ArgumentError engine._fast_unitary_star_gauge(
                input,
                rep,
                plan;
                covariance_tolerance = tolerance,
            )
            @test_throws ArgumentError engine.construct_wannier_functions_fast(;
                fixture.paths...,
                band_representation = rep,
                symmetry_plan = plan,
                covariance_tolerance = tolerance,
                output_dir = directory,
            )
        end
        noisy = deepcopy(rep)
        noisy.sewing_matrices[1:3, 1:3, 2, 1] .*= cis(4e-9)
        @test_throws ArgumentError facade.construct_wannier_functions_fast(;
            fixture.paths...,
            band_representation = noisy,
            symmetry_plan = plan,
            dis_num_iter = 0,
            num_iter = 0,
            output_dir = directory,
        )
        calibrated = engine.construct_wannier_functions_fast(;
            fixture.paths...,
            band_representation = noisy,
            symmetry_plan = plan,
            dis_num_iter = 0,
            num_iter = 0,
            covariance_tolerance = 1e-8,
            write_model_h5 = false,
            write_summary_json = false,
            output_dir = joinpath(directory, "calibrated"),
        )
        @test 1e-9 < calibrated.max_frame_covariance_error <= 1e-8
        @test calibrated.max_isometry_error <= 1e-12
    end
end

"""Build explicit spinor corepresentations with complex gauges and complete doublets."""
function fast_engine_b3_data(; nb = 6, nw = 4, nf = 2, ferromagnetic = false)
    engine, sf = WannierNLQGWannier, WannierNLQG.SymmetryFoundation
    identity = Matrix{Int}(LinearAlgebra.I, 3, 3)
    theta = ComplexF64[0 1; -1 0]
    # Two axes with non-TRIM points are necessary for trivial AND magnetic little groups.
    grid = ferromagnetic ? (4, 4, 1) : (4, 2, 1)
    indices = vec([(i, j, k) for i in 0:(grid[1] - 1), j in 0:(grid[2] - 1), k in 0:0])
    nk, nn = length(indices), 6
    points = [index[axis] / grid[axis] for index in indices, axis in 1:3]
    rotations =
        ferromagnetic ?
        [identity, [-1 0 0; 0 -1 0; 0 0 1], [1 0 0; 0 -1 0; 0 0 -1], [-1 0 0; 0 1 0; 0 0 -1]] :
        [identity, identity]
    flags = ferromagnetic ? [false, false, true, true] : [false, true]
    operations = [
        sf.SymmetryOperation(rotation, zeros(3), Float64.(rotation), flag) for
        (rotation, flag) in zip(rotations, flags)
    ]
    spin_actions =
        ferromagnetic ?
        [
            Matrix{ComplexF64}(LinearAlgebra.I, 2, 2),
            ComplexF64[-im 0; 0 im],
            ComplexF64[im 0; 0 -im],
            Matrix{ComplexF64}(LinearAlgebra.I, 2, 2),
        ] : [Matrix{ComplexF64}(LinearAlgebra.I, 2, 2), theta]
    nops = length(operations)
    mapping, shifts = zeros(Int, nops, nk), zeros(Int, 3, nops, nk)
    for k in 1:nk, op in 1:nops
        transformed = (flags[op] ? -1 : 1) * rotations[op] * points[k, :]
        target_index =
            ntuple(axis -> mod(round(Int, transformed[axis] * grid[axis]), grid[axis]), 3)
        target = only(findall(==(target_index), indices))
        mapping[op, k] = target
        shifts[:, op, k] = round.(Int, transformed - points[target, :])
    end
    representatives, full_ibz, full_op = Int[], zeros(Int, nk), zeros(Int, nk)
    for r in 1:nk
        full_ibz[r] == 0 || continue
        push!(representatives, r)
        for op in 1:nops
            k = mapping[op, r]
            if full_ibz[k] == 0
                full_ibz[k], full_op[k] = length(representatives), op
            end
        end
    end
    lattice = 3.0 * Matrix{Float64}(LinearAlgebra.I, 3, 3)
    reciprocal = (2pi / 3.0) * Matrix{Float64}(LinearAlgebra.I, 3, 3)
    energies = [Float64(cld(band, 2) - 2) for band in 1:nb, k in 1:nk]
    input = engine.FastWannierInput(
        nb,
        nw,
        grid,
        true,
        3,
        1e-12,
        3,
        nb == nw ? 0 : 3,
        1e-12,
        3,
        -10.0,
        10.0,
        -10.0,
        nf == 0 ? -10.0 : -0.5,
        0.5,
        lattice,
        reciprocal,
        points,
    )
    targets, ambient = zeros(ComplexF64, nw, nw, nops), zeros(ComplexF64, nb, nb, nops)
    for op in 1:nops
        for first in 1:2:nb
            ambient[first:(first + 1), first:(first + 1), op] = spin_actions[op]
        end
        targets[:, :, op] = ambient[1:nw, 1:nw, op]
    end
    plan = sf.WannierSymmetryPlan(operations, targets, zeros(Int, 3, nw, nops))
    gauge = zeros(ComplexF64, nb, nb, nk)
    amn_data = zeros(ComplexF64, nb, nw, nk)
    embedding = Matrix{ComplexF64}(LinearAlgebra.I, nb, nw)
    if nb > nw
        # A quaternionic mixing block preserves both grey and ferromagnetic actions.
        embedding[(nw + 1):(nw + 2), (nw - 1):nw] = 0.2 * spin_actions[1]
    end
    for k in 1:nk
        for band in 1:nb
            gauge[band, band, k] = cis(0.13band + 0.07sin(2pi * points[k, 1]))
        end
        amn_data[:, :, k] = gauge[:, :, k] * embedding
    end
    sewing = zeros(ComplexF64, nb, nb, nops, nk)
    for k in 1:nk, op in 1:nops
        source = gauge[:, :, k]
        sewing[:, :, op, k] =
            gauge[:, :, mapping[op, k]] *
            ambient[:, :, op] *
            (flags[op] ? transpose(source) : source')
    end
    rep = sf.BandRepresentation(
        "1.0",
        :synthetic,
        true,
        lattice,
        reciprocal,
        grid,
        points,
        energies,
        operations,
        mapping,
        shifts,
        sewing,
        ones(Int, nb, nk),
        representatives,
        full_ibz,
        full_op,
    )
    directions = ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1))
    neighbors, neighbor_shifts = zeros(Int, nn, nk), zeros(Int, 3, nn, nk)
    mmn_data = zeros(ComplexF64, nb, nb, nn, nk)
    for k in 1:nk, (n, direction) in enumerate(directions)
        offset = ntuple(axis -> indices[k][axis] + direction[axis], 3)
        target_index = ntuple(axis -> mod(offset[axis], grid[axis]), 3)
        target = only(findall(==(target_index), indices))
        neighbors[n, k] = target
        neighbor_shifts[:, n, k] .=
            ntuple(axis -> div(offset[axis] - target_index[axis], grid[axis]), 3)
        mmn_data[:, :, n, k] = gauge[:, :, k] * gauge[:, :, target]'
    end
    io = WannierNLQG.IO
    mmn = io.WannierMMN(nb, nk, nn, mmn_data, neighbors, neighbor_shifts)
    amn, eig = io.WannierAMN(nb, nk, nw, amn_data), io.WannierEIG(nb, nk, energies)
    windows = engine._fast_window_masks(eig, nw, -10.0, 10.0, -10.0, input.dis_froz_max)
    return (; input, rep, plan, mmn, amn, eig, windows, gauge)
end

"""Write synthetic native inputs for public standalone/facade and checkpoint comparisons."""
function fast_engine_b3_files(directory, fixture)
    mkpath(directory)
    input, mmn, amn, eig = fixture.input, fixture.mmn, fixture.amn, fixture.eig
    nb, nw, nk = input.num_bands, input.num_wann, size(input.kpoints, 1)
    paths = (;
        win_file = joinpath(directory, "magnetic.win"),
        eig_file = joinpath(directory, "magnetic.eig"),
        mmn_file = joinpath(directory, "magnetic.mmn"),
        amn_file = joinpath(directory, "magnetic.amn"),
    )
    open(paths.win_file, "w") do stream
        println(stream, "num_bands = $nb\nnum_wann = $nw\nsite_symmetry = .true.")
        println(stream, "mp_grid = ", join(input.mp_grid, ' '))
        println(stream, "num_iter = 3\nconv_tol = 1e-12\nconv_window = 3")
        println(stream, "dis_num_iter = ", input.dis_num_iter)
        println(stream, "dis_win_min = -10\ndis_win_max = 10\ndis_froz_min = -10")
        println(stream, "dis_froz_max = ", input.dis_froz_max)
        println(stream, "begin unit_cell_cart\nangstrom")
        for row in 1:3
            println(stream, join(input.real_lattice[row, :], ' '))
        end
        println(stream, "end unit_cell_cart\nbegin kpoints")
        for k in 1:nk
            println(stream, join(input.kpoints[k, :], ' '))
        end
        println(stream, "end kpoints")
    end
    open(paths.eig_file, "w") do stream
        for k in 1:nk, band in 1:nb
            println(stream, band, ' ', k, ' ', fast_fixture_number(eig.data[band, k], false))
        end
    end
    open(paths.mmn_file, "w") do stream
        println(stream, "Magnetic corepresentation fixture\n$nb $nk $(mmn.num_neighbors)")
        for k in 1:nk, n in 1:mmn.num_neighbors
            println(
                stream,
                k,
                ' ',
                mmn.neighbors[n, k],
                ' ',
                join(mmn.reciprocal_shifts[:, n, k], ' '),
            )
            for column in 1:nb, row in 1:nb
                value = mmn.data[row, column, n, k]
                println(
                    stream,
                    fast_fixture_number(real(value), false),
                    ' ',
                    fast_fixture_number(imag(value), false),
                )
            end
        end
    end
    open(paths.amn_file, "w") do stream
        println(stream, "Magnetic projections\n$nb $nk $nw")
        for k in 1:nk, column in 1:nw, row in 1:nb
            value = amn.data[row, column, k]
            println(
                stream,
                row,
                ' ',
                column,
                ' ',
                k,
                ' ',
                fast_fixture_number(real(value), false),
                ' ',
                fast_fixture_number(imag(value), false),
            )
        end
    end
    return paths
end

"""Measure warmed magnetic kernels through statically bound production functions."""
function fast_engine_b3_allocations(sw, sym, w, candidate)
    for iteration in 1:2
        WannierNLQGWannier._fast_sawf_symmetrize_z!(sw, sym, 0.5, false)
        WannierNLQGWannier._fast_sawf_candidate_matches!(sw, 1, candidate)
        WannierNLQGWannier._fast_project_gradient!(w, sym)
        WannierNLQGWannier._fast_rotations!(w, 0.1, sym)
    end
    return (
        @allocated(WannierNLQGWannier._fast_sawf_symmetrize_z!(sw, sym, 0.5, false)),
        @allocated(WannierNLQGWannier._fast_sawf_candidate_matches!(sw, 1, candidate)),
        @allocated(WannierNLQGWannier._fast_project_gradient!(w, sym)),
        @allocated(WannierNLQGWannier._fast_rotations!(w, 0.1, sym)),
    )
end

@testset "B3 magnetic spinor SAWF native and facade contracts" begin
    engine, facade = WannierNLQGWannier, WannierNLQG.Wannierization
    io, core = WannierNLQG.IO, WannierNLQG.Core
    @test engine.FastUnitaryStarGauge === engine.FastStarGauge
    @test all(name -> name in names(engine), (:FastStarGauge, :FastUnitaryStarGauge))
    mktempdir() do directory
        for (nb, nw, nf, ferro) in
            ((2, 2, 0, false), (4, 2, 0, false), (6, 4, 2, false), (6, 4, 2, true))
            fixture = fast_engine_b3_data(; nb, nw, nf, ferromagnetic = ferro)
            root = joinpath(directory, "$(nb)_$(nw)_$(nf)_$ferro")
            paths = fast_engine_b3_files(joinpath(root, "input"), fixture)
            rep, plan, windows = fixture.rep, fixture.plan, fixture.windows
            first = engine.construct_wannier_functions_fast(;
                paths...,
                band_representation = rep,
                symmetry_plan = plan,
                output_dir = joinpath(root, "standalone"),
            )
            repeated = engine.construct_wannier_functions_fast(;
                paths...,
                band_representation = rep,
                symmetry_plan = plan,
                output_dir = joinpath(root, "repeated"),
            )
            performance = facade.construct_wannier_functions_fast(;
                paths...,
                band_representation = rep,
                symmetry_plan = plan,
                output_dir = joinpath(root, "performance"),
            )
            qualification = facade.construct_wannier_functions_fast(;
                paths...,
                band_representation = rep,
                symmetry_plan = plan,
                purpose = :qualification,
                output_dir = joinpath(root, "qualification"),
            )
            extension = Base.get_extension(WannierNLQG, :WannierNLQGWannierizationExt)
            standalone_qualification = engine.construct_wannier_functions_fast(;
                paths...,
                band_representation = rep,
                symmetry_plan = plan,
                purpose = :qualification,
                output_dir = joinpath(root, "standalone_qualification"),
                checkpoint_writer = extension.FastWannierEngine._fast_qualification_checkpoint,
            )
            for result in (first, repeated, performance, qualification, standalone_qualification)
                @test result.max_isometry_error <= 1e-12
                @test result.max_frame_covariance_error <= 1e-11
                @test engine._fast_outside_support_error(result.v_matrix, windows.outer) == 0.0
                @test engine._fast_frozen_residual(result.v_matrix, windows.frozen) <= 1e-12
                for field in (:v_matrix, :hamiltonian_r, :position_r, :centers, :spreads)
                    @test maximum(abs, getproperty(result, field) - getproperty(first, field)) ==
                          0.0
                end
                loaded = io.read_real_space_operator_bundle(result.model_h5_path)
                @test maximum(
                    abs,
                    loaded.operators[core.REAL_SPACE_HAMILTONIAN].data - result.hamiltonian_r,
                ) == 0.0
                @test maximum(
                    abs,
                    loaded.operators[core.REAL_SPACE_POSITION].data - result.position_r,
                ) == 0.0
            end
            for result in (qualification, standalone_qualification)
                checkpoint = facade.read_wannierization_checkpoint_hdf5(result.checkpoint_h5_path)
                @test maximum(abs, checkpoint.v_matrix - result.v_matrix) == 0.0
                for key in
                    ("algorithm_profile", "effective_algorithm_profile", "localization_algorithm")
                    @test checkpoint.input_summary[key] == "fast_magnetic_sawf_fletcher_reeves"
                end
            end
        end
    end
end

@testset "B3 Kramers Z3, commutant fallback and magnetic zero-allocation kernels" begin
    engine = WannierNLQGWannier
    for ferro in (false, true)
        fixture = fast_engine_b3_data(; ferromagnetic = ferro)
        input, rep, plan = fixture.input, fixture.rep, fixture.plan
        windows, amn, mmn = fixture.windows, fixture.amn, fixture.mmn
        sym = engine._fast_star_gauge(input, rep, plan)
        @test sym.has_antiunitary
        @test sym.star_antiunitary ==
              BitVector([rep.operations[op].antiunitary for op in rep.full_to_operation])
        @test any(sym.star_antiunitary)
        stencil = engine._fast_stencil(input, mmn)
        initialized = engine._fast_initial_sawf_disentanglement_frames(amn, windows, sym)
        sw = engine._fast_sawf_disentanglement_workspace(
            initialized.z_frames,
            windows,
            mmn,
            stencil,
            sym,
        )
        @test engine._fast_frame_covariance_error(initialized.frames, rep, plan) <= 1e-11
        @test all(
            ibz -> length(sw.target_free_chars[ibz]) == length(sym.stab_unitary_indices[ibz]),
            eachindex(sym.representatives),
        )
        r = first(sym.representatives)
        free = windows.free[r]
        free_gauge = fixture.gauge[free, free, r]
        split_pair = free_gauge[:, [1, 3]]
        if !ferro
            @test !engine._fast_sawf_candidate_matches!(sw, 1, split_pair)
            theta = rep.sewing_matrices[:, :, 2, r]
            @test maximum(abs, theta * conj(theta) + LinearAlgebra.I) <= 1e-12
        end
        # Deliberately present a split degenerate cutoff to the full-group fallback.
        # Refinement must preserve Kramers blocks (grey), or select matching unitary
        # characters from real-linear invariant blocks (ferromagnetic).
        sw.z_sym[1] .= free_gauge * free_gauge'
        sw.dw.f_free[r] .= split_pair
        engine._fast_sawf_fallback_subspace!(sw, sym, 1, r, free_gauge, ones(4))
        @test engine._fast_sawf_candidate_matches!(sw, 1, sw.dw.f_free[r])
        chosen = copy(sw.dw.f_free[r])
        sw.dw.f_free[r] .= split_pair
        engine._fast_sawf_fallback_subspace!(sw, sym, 1, r, free_gauge, ones(4))
        @test maximum(abs, chosen - sw.dw.f_free[r]) == 0.0
        # A reordered, fully degenerate cutoff must also reject its split leading pair.
        if !ferro
            wrong_order = free_gauge[:, [2, 4, 1, 3]]
            @test !engine._fast_sawf_candidate_matches!(sw, 1, wrong_order[:, 3:4])
            engine._fast_sawf_fallback_subspace!(sw, sym, 1, r, wrong_order, ones(4))
            @test engine._fast_sawf_candidate_matches!(sw, 1, sw.dw.f_free[r])
        else
            # The leading two eigenvectors have the same C2z character. The real
            # Z3 step must use fallback and select the best opposite-spin partner.
            sw.dw.z_curr[r] .=
                free_gauge * LinearAlgebra.Diagonal([4.0, 1.0, 3.0, 0.0]) * free_gauge'
            @test !engine._fast_sawf_candidate_matches!(sw, 1, split_pair)
            engine._fast_sawf_disentangle_step!(sw, sym, 1.0, true)
            selected = sw.dw.f_free[r]
            expected = free_gauge[:, 1:2]
            @test maximum(abs, selected * selected' - expected * expected') <= 1e-12
        end
        engine._fast_sawf_disentangle!(sw, mmn, stencil, sym, 3, 0.0, 3, 0.5)
        engine._fast_extract_and_align_sawf_subspace!(
            sw.dw.frames,
            amn,
            windows,
            sym;
            reference_frames = initialized.frames,
        )
        @test engine._fast_frame_covariance_error(sw.dw.frames, rep, plan) <= 1e-11
        @test engine._fast_frozen_residual(sw.dw.frames, windows.frozen) <= 1e-12
        w = engine._fast_workspace(copy(sw.dw.frames), mmn.num_neighbors)
        for k in axes(w.gradient, 3), column in 1:input.num_wann, row in 1:input.num_wann
            w.gradient[row, column, k] = cis(0.31row + 0.71column + 0.13k)
        end
        raw = copy(w.gradient)
        engine._fast_project_gradient!(w, sym)
        if ferro
            @test any(flags -> !any(flags), sym.stab_antiunitary)
            @test any(flags -> any(flags), sym.stab_antiunitary)
            @test any(stabs -> size(stabs, 3) == 1, sym.stabilizers)
            for (ibz, representative) in enumerate(sym.representatives)
                averaged = zeros(ComplexF64, input.num_wann, input.num_wann)
                for k in axes(raw, 3)
                    sym.representative_for[k] == representative || continue
                    matrix = sym.conjugator[:, :, k]
                    pulled = matrix' * raw[:, :, k] * matrix
                    averaged .+= sym.star_antiunitary[k] ? conj(pulled) : pulled
                end
                averaged ./= sym.counts[ibz]
                stabs = sym.stabilizers[ibz]
                expected = zeros(ComplexF64, input.num_wann, input.num_wann)
                for j in axes(stabs, 3)
                    matrix = stabs[:, :, j]
                    conjugated = matrix' * averaged * matrix
                    expected .+= sym.stab_antiunitary[ibz][j] ? conj(conjugated) : conjugated
                end
                expected ./= size(stabs, 3)
                engine._fast_antihermitian!(expected)
                @test maximum(abs, w.gradient[:, :, representative] - expected) <= 1e-12
                for j in axes(stabs, 3)
                    matrix = stabs[:, :, j]
                    g_rep = w.gradient[:, :, representative]
                    transformed = matrix' * g_rep * matrix
                    sym.stab_antiunitary[ibz][j] && (transformed = conj(transformed))
                    @test maximum(abs, transformed - g_rep) <= 1e-12
                end
            end
        end
        copyto!(w.direction, w.gradient)
        engine._fast_direction_spectrum!(w, sym)
        for bytes in fast_engine_b3_allocations(sw, sym, w, sw.dw.f_free[r])
            @test bytes == 0
        end
        # Independent semilinear star expansion oracle for nonzero rotations.
        engine._fast_rotations!(w, 0.17, sym)
        for k in axes(w.rotation, 3)
            representative = sym.representative_for[k]
            matrix = sym.conjugator[:, :, k]
            source = w.star_sum[:, :, representative]
            expected = matrix * (sym.star_antiunitary[k] ? conj(source) : source) * matrix'
            @test maximum(abs, w.rotation[:, :, k] - expected) <= 1e-13
        end
    end
end

@testset "B3 fail-closed magnetic windows and operation inventories" begin
    engine = WannierNLQGWannier
    fixture = fast_engine_b3_data()
    input, rep, plan, windows = fixture.input, fixture.rep, fixture.plan, fixture.windows
    sym = engine._fast_star_gauge(input, rep, plan)
    r = first(sym.representatives)
    for odd_frozen in (false, true)
        broken = deepcopy(windows)
        if odd_frozen
            broken.frozen[r] = [1]
        else
            pop!(broken.outer[r])
        end
        broken.free[r] = setdiff(broken.outer[r], broken.frozen[r])
        @test_throws ArgumentError engine._fast_validate_sawf_windows(broken, sym)
    end
    broken = deepcopy(rep)
    broken.sewing_matrices[:, :, 2, r] = Matrix{ComplexF64}(LinearAlgebra.I, 6, 6)
    broken_sym = engine._fast_star_gauge(input, broken, plan)
    @test_throws ArgumentError engine._fast_validate_sawf_windows(windows, broken_sym)
    periodic_plan = deepcopy(plan)
    periodic_plan.operations[2].translation_fractional[1] += 1.0
    @test engine._fast_star_gauge(input, rep, periodic_plan) isa engine.FastStarGauge
    mismatch = deepcopy(plan)
    mismatch.operations[2] = mismatch.operations[1]
    @test_throws ArgumentError engine._fast_star_gauge(input, rep, mismatch)
    # An unpaired antiunitary coset cannot define a magnetic little group.
    invalid = deepcopy(rep)
    invalid.operations[1] = invalid.operations[2]
    invalid_plan = deepcopy(plan)
    invalid_plan.operations[1] = invalid_plan.operations[2]
    @test_throws ArgumentError engine._fast_star_gauge(input, invalid, invalid_plan)
end

@testset "B3 facade strict defaults and explicit covariance tolerance forwarding" begin
    engine, facade = WannierNLQGWannier, WannierNLQG.Wannierization
    fixture = fast_engine_b3_data(; nb = 2, nw = 2, nf = 0)
    noisy = deepcopy(fixture.rep)
    partner = fixture.rep.kpoint_map[2, 2]
    noisy.sewing_matrices[:, :, 2, partner] .*= cis(4e-9)
    mktempdir() do directory
        paths = fast_engine_b3_files(joinpath(directory, "input"), fixture)
        for purpose in (:performance, :qualification)
            common =
                (; paths..., band_representation = noisy, symmetry_plan = fixture.plan, purpose)
            @test_throws ArgumentError facade.construct_wannier_functions_fast(;
                common...,
                output_dir = joinpath(directory, "strict_$purpose"),
            )
            accepted = facade.construct_wannier_functions_fast(;
                common...,
                covariance_tolerance = 1e-8,
                output_dir = joinpath(directory, "accepted_$purpose"),
            )
            extension = Base.get_extension(WannierNLQG, :WannierNLQGWannierizationExt)
            standalone = engine.construct_wannier_functions_fast(;
                common...,
                covariance_tolerance = 1e-8,
                checkpoint_writer = extension.FastWannierEngine._fast_qualification_checkpoint,
                output_dir = joinpath(directory, "standalone_$purpose"),
            )
            @test 1e-9 < accepted.max_frame_covariance_error <= 1e-8
            @test accepted.max_isometry_error <= 1e-12
            for field in (:v_matrix, :hamiltonian_r, :position_r, :centers, :spreads)
                @test maximum(abs, getproperty(standalone, field) - getproperty(accepted, field)) ==
                      0.0
            end
        end
    end
end

@testset "Fast engine serializes nonfinite initial localization failure summaries" begin
    engine = WannierNLQGWannier
    contracts = engine.WannierContracts
    for (case_label, scale, expected_status, expected_stop) in (
        ("nonsmooth", -1.0, contracts.LOCALIZATION_FAILED, "NONSMOOTH_PHASE_CHART"),
        ("singular", 0.0, contracts.SINGULAR_LOCALIZATION, "SINGULAR_DIAGONAL"),
    )
        mktempdir() do directory
            fixture = fast_engine_b3_data(; nb = 2, nw = 2, nf = 0)
            paths = fast_engine_b3_files(joinpath(directory, "input"), fixture)
            mmn = engine._fast_read_mmn(paths.mmn_file)
            open(paths.mmn_file, "w") do stream
                println(
                    stream,
                    "Failure summary test ($case_label)\n2 $(mmn.num_kpts) $(mmn.num_neighbors)",
                )
                for k in 1:mmn.num_kpts, n in 1:mmn.num_neighbors
                    println(
                        stream,
                        k,
                        ' ',
                        mmn.neighbors[n, k],
                        ' ',
                        join(mmn.reciprocal_shifts[:, n, k], ' '),
                    )
                    block = copy(mmn.data[:, :, n, k])
                    if k == 1 && n == 1
                        block .*= scale
                    end
                    for column in 1:2, row in 1:2
                        value = block[row, column]
                        println(
                            stream,
                            fast_fixture_number(real(value), false),
                            ' ',
                            fast_fixture_number(imag(value), false),
                        )
                    end
                end
            end
            output_dir = joinpath(directory, "out_$case_label")
            result = engine.construct_wannier_functions_fast(;
                paths...,
                band_representation = fixture.rep,
                symmetry_plan = fixture.plan,
                output_dir,
                write_model_h5 = false,
                write_summary_json = true,
            )
            @test result.status == expected_status
            @test result.stop == expected_stop
            @test result.initial_objective == Inf
            @test isfile(result.summary_json_path)
            parsed = JSON3.read(read(result.summary_json_path, String))
            @test parsed["status"] == string(expected_status)
            @test parsed["stop"] == expected_stop
            @test parsed["initial_objective"] === nothing
        end
    end
end

@testset "In-memory solve_wannier_functions_fast and tighter outer-window sewing UX" begin
    engine = WannierNLQGWannier
    io = WannierNLQG.IO
    fixture = fast_engine_b3_data(; nb = 6, nw = 2, nf = 0)
    # Build in-memory WIN-free FastWannierInput + EIG/MMN/AMN without touching disk.
    mktempdir() do directory
        paths = fast_engine_b3_files(joinpath(directory, "mem"), fixture)
        eig = engine._fast_read_eig(paths.eig_file, 6, size(fixture.rep.kpoints_fractional, 1))
        mmn = engine._fast_read_mmn(paths.mmn_file)
        amn = engine._fast_read_amn(paths.amn_file)
        in_memory = engine.solve_wannier_functions_fast(
            fixture.input,
            eig,
            mmn,
            amn;
            band_representation = fixture.rep,
            symmetry_plan = fixture.plan,
            conv_window = 0,
            frozen_states = [(k, 1) for k in 1:size(fixture.rep.kpoints_fractional, 1)] |> v ->
                vcat(v, [(k, 2) for k in 1:size(fixture.rep.kpoints_fractional, 1)]),
            output_dir = nothing,
            num_iter = 5,
            compute_tb = false,
            write_model_h5 = false,
            write_summary_json = false,
        )
        @test in_memory.status == engine.WannierContracts.MAX_ITERATIONS
        @test in_memory.u_steps == 5
        @test in_memory.model_h5_path === nothing
        @test in_memory.summary_json_path === nothing
        @test in_memory.max_isometry_error <= 1e-12
        @test in_memory.max_frame_covariance_error <= 1e-11
        @test !in_memory.window_sewing_diagnostic.cleaned
        @test size(in_memory.hamiltonian_r, 3) == 0

        # Simulate bounded finite-cutoff outer-window leakage (~1e-6) on a wider BandRepresentation.
        # Perturb only the outer-outside off-diagonal block by a small unitary mixing of angle 1e-6,
        # which introduces O(1e-6) non-unitarity into the sliced outer subblock (matching Cr 64->48).
        leaky = deepcopy(fixture.rep)
        theta = 1.0e-6
        outer_k1 = fixture.windows.outer[1]
        outside_k1 = setdiff(1:6, outer_k1)
        if !isempty(outside_k1)
            b_in = last(outer_k1)
            b_out = first(outside_k1)
            rot = Matrix{ComplexF64}(LinearAlgebra.I, 6, 6)
            rot[b_in, b_in] = cos(theta)
            rot[b_out, b_out] = cos(theta)
            rot[b_in, b_out] = sin(theta)
            rot[b_out, b_in] = -sin(theta)
            # Apply right-perturbation on sewing so outer subblock deviates from unitary by ~theta^2
            # and add a small ~2e-6 direct scaling defect on outer subblock to exercise ~2e-6 residual.
            leaky.sewing_matrices[outer_k1, outer_k1, 1, 1] .*= (1.0 - 2.0e-6)
        else
            leaky.sewing_matrices[:, :, 1, 1] .*= (1.0 - 2.0e-6)
        end
        # 1) Default strict mode rejects with actionable diagnostic context naming k, op, bands, and clean_window_sewing=true.
        err = try
            engine.solve_wannier_functions_fast(
                fixture.input,
                eig,
                mmn,
                amn;
                band_representation = leaky,
                symmetry_plan = fixture.plan,
                output_dir = nothing,
                write_model_h5 = false,
                write_summary_json = false,
            )
            nothing
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("clean_window_sewing=true", sprint(showerror, err))
        @test occursin("k=1", sprint(showerror, err))
        @test occursin("op=1", sprint(showerror, err))

        # 2) Opt-in clean_window_sewing=true polar-cleans bounded leakage and reproduces the unperturbed baseline.
        baseline = engine.solve_wannier_functions_fast(
            fixture.input,
            eig,
            mmn,
            amn;
            band_representation = fixture.rep,
            symmetry_plan = fixture.plan,
            output_dir = nothing,
            write_model_h5 = false,
            write_summary_json = false,
        )
        cleaned = engine.solve_wannier_functions_fast(
            fixture.input,
            eig,
            mmn,
            amn;
            band_representation = leaky,
            symmetry_plan = fixture.plan,
            clean_window_sewing = true,
            window_sewing_clean_tolerance = 1.0e-4,
            output_dir = nothing,
            write_model_h5 = false,
            write_summary_json = false,
        )
        @test cleaned.status == baseline.status
        @test maximum(abs, cleaned.v_matrix - baseline.v_matrix) <= 1e-12
        @test cleaned.window_sewing_diagnostic.cleaned
        @test cleaned.window_sewing_diagnostic.max_raw_unitarity_error > 1.0e-6
        @test cleaned.window_sewing_diagnostic.max_cleaned_unitarity_error <= 1.0e-12
        @test cleaned.max_isometry_error <= 1.0e-12
        @test cleaned.max_frame_covariance_error <= 1.0e-11

        # 3) Fail-closed safety ceiling: large multiplet-splitting leakage (~0.1) is REJECTED even with clean_window_sewing=true,
        #    and window_sewing_clean_tolerance > 1e-3 is always rejected.
        split_rep = deepcopy(fixture.rep)
        split_rep.sewing_matrices[:, :, 1, 1] .*= 0.9
        @test_throws ArgumentError engine.solve_wannier_functions_fast(
            fixture.input,
            eig,
            mmn,
            amn;
            band_representation = split_rep,
            symmetry_plan = fixture.plan,
            clean_window_sewing = true,
            window_sewing_clean_tolerance = 1.0e-4,
            output_dir = nothing,
            write_model_h5 = false,
            write_summary_json = false,
        )
        @test_throws ArgumentError engine.solve_wannier_functions_fast(
            fixture.input,
            eig,
            mmn,
            amn;
            band_representation = leaky,
            symmetry_plan = fixture.plan,
            clean_window_sewing = true,
            window_sewing_clean_tolerance = 5.0e-3,
            output_dir = nothing,
            write_model_h5 = false,
            write_summary_json = false,
        )
    end
end

@testset "SAWF window sewing dead-zone polar cleaning and safety ceilings" begin
    engine = WannierNLQGWannier
    fixture = fast_engine_b3_data(; nb = 6, nw = 4, nf = 2, ferromagnetic = true)
    mktempdir() do directory
        paths = fast_engine_b3_files(joinpath(directory, "dz"), fixture)
        nk = size(fixture.rep.kpoints_fractional, 1)
        eig = engine._fast_read_eig(paths.eig_file, 6, nk)
        mmn = engine._fast_read_mmn(paths.mmn_file)
        amn = engine._fast_read_amn(paths.amn_file)

        # Introduce bounded frozen-free cross-mixing (theta = 5e-6) into sewing at a non-TRIM op,
        # replicating a wider BandRepresentation sliced at a new frozen boundary (1e-13 < raw_max <= sym_tol=1e-5).
        deadzone_rep = deepcopy(fixture.rep)
        theta = 5.0e-6
        rot = Matrix{ComplexF64}(LinearAlgebra.I, 6, 6)
        rot[2, 2] = cos(theta)
        rot[3, 3] = cos(theta)
        rot[2, 3] = sin(theta)
        rot[3, 2] = -sin(theta)
        for k in 1:nk, op in eachindex(deadzone_rep.operations)
            if op > 1 && deadzone_rep.kpoint_map[op, k] != k
                deadzone_rep.sewing_matrices[:, :, op, k] .=
                    deadzone_rep.sewing_matrices[:, :, op, k] * rot
            end
        end

        # 1) Machine-clean baseline skips cleaning (bit-exact fast path).
        clean_base = engine.solve_wannier_functions_fast(
            fixture.input,
            eig,
            mmn,
            amn;
            band_representation = fixture.rep,
            symmetry_plan = fixture.plan,
            symmetry_tolerance = 1.0e-5,
            covariance_tolerance = 1.0e-5,
            output_dir = nothing,
            write_model_h5 = false,
            write_summary_json = false,
        )
        @test !clean_base.window_sewing_diagnostic.cleaned
        @test clean_base.window_sewing_diagnostic.max_cross_leakage == 0.0

        # 2) Dead zone (1e-13 < raw_max <= min(sym_tol, cov_tol, clean_tol, 1e-3)):
        #    auto-cleans and records auditable trace in window_sewing_diagnostic and summary.json.
        dz_out = joinpath(directory, "dz_auto")
        dz_auto = engine.solve_wannier_functions_fast(
            fixture.input,
            eig,
            mmn,
            amn;
            band_representation = deadzone_rep,
            symmetry_plan = fixture.plan,
            symmetry_tolerance = 1.0e-5,
            covariance_tolerance = 1.0e-5,
            output_dir = dz_out,
            write_model_h5 = false,
            write_summary_json = true,
        )
        @test dz_auto.window_sewing_diagnostic.cleaned
        @test dz_auto.window_sewing_diagnostic.max_cross_leakage > 1.0e-6
        @test dz_auto.window_sewing_diagnostic.max_raw_unitarity_error > 1.0e-6
        @test dz_auto.window_sewing_diagnostic.max_cleaned_unitarity_error <= 1.0e-12
        @test dz_auto.max_isometry_error <= 1.0e-12
        @test dz_auto.max_frame_covariance_error <= 1.0e-10
        @test maximum(abs, dz_auto.v_matrix - clean_base.v_matrix) <= 1.0e-9
        parsed = JSON3.read(read(dz_auto.summary_json_path, String))
        @test parsed["window_sewing_cleaned"] == true
        @test parsed["window_sewing_max_cross_leakage"] > 1.0e-6
        @test parsed["window_sewing_max_raw_unitarity_error"] > 1.0e-6
        @test parsed["window_sewing_max_cleaned_unitarity_error"] <= 1.0e-12

        # 3) Guardrail: when raw_max <= sym_tol but raw_max > cov_tol and clean_window_sewing=false,
        #    reject with actionable error naming clean_window_sewing=true (no silent hiding).
        err_cov = try
            engine.solve_wannier_functions_fast(
                fixture.input,
                eig,
                mmn,
                amn;
                band_representation = deadzone_rep,
                symmetry_plan = fixture.plan,
                symmetry_tolerance = 1.0e-5,
                covariance_tolerance = 1.0e-9,
                clean_window_sewing = false,
                output_dir = nothing,
                write_model_h5 = false,
                write_summary_json = false,
            )
            nothing
        catch e
            e
        end
        @test err_cov isa ArgumentError
        @test occursin("clean_window_sewing=true", sprint(showerror, err_cov))

        # 4) Guardrail: hard 1e-3 cap even when sym_tol and cov_tol are huge (e.g. warn_continue cov_tol=10.0).
        big_rep = deepcopy(fixture.rep)
        big_rot = Matrix{ComplexF64}(LinearAlgebra.I, 6, 6)
        big_theta = 5.0e-3
        big_rot[2, 2] = cos(big_theta)
        big_rot[3, 3] = cos(big_theta)
        big_rot[2, 3] = sin(big_theta)
        big_rot[3, 2] = -sin(big_theta)
        for k in 1:nk, op in eachindex(big_rep.operations)
            if op > 1 && big_rep.kpoint_map[op, k] != k
                big_rep.sewing_matrices[:, :, op, k] .=
                    big_rep.sewing_matrices[:, :, op, k] * big_rot
            end
        end
        @test_throws ArgumentError engine.solve_wannier_functions_fast(
            fixture.input,
            eig,
            mmn,
            amn;
            band_representation = big_rep,
            symmetry_plan = fixture.plan,
            symmetry_tolerance = 5.0e-2,
            covariance_tolerance = 10.0,
            clean_window_sewing = false,
            output_dir = nothing,
            write_model_h5 = false,
            write_summary_json = false,
        )
        @test_throws ArgumentError engine.solve_wannier_functions_fast(
            fixture.input,
            eig,
            mmn,
            amn;
            band_representation = big_rep,
            symmetry_plan = fixture.plan,
            symmetry_tolerance = 5.0e-2,
            covariance_tolerance = 10.0,
            clean_window_sewing = true,
            window_sewing_clean_tolerance = 1.0e-3,
            output_dir = nothing,
            write_model_h5 = false,
            write_summary_json = false,
        )
    end
end

@testset "Preallocated ring-buffer Riemannian L-BFGS (ordinary, SAWF, and host WannierizationConfig)" begin
    engine = WannierNLQGWannier
    W = WannierNLQG.Wannierization
    fixture = fast_engine_b3_data(; nb = 4, nw = 4, nf = 0, ferromagnetic = true)
    nk = size(fixture.rep.kpoints_fractional, 1)
    # Apply nontrivial smooth k-dependent gauge rotation so U-stage takes >= 4 real steps
    # and genuinely exercises ring-buffer wrap-around (m = 2) on both SAWF and ordinary paths.
    amn_rot = copy(fixture.amn.data)
    g1 = ComplexF64[0 0 1 0; 0 0 0 1; -1 0 0 0; 0 -1 0 0]
    g2 = ComplexF64[0 0 im 0; 0 0 0 -im; im 0 0 0; 0 -im 0 0]
    for k in 1:nk
        kx, ky = fixture.rep.kpoints_fractional[k, 1], fixture.rep.kpoints_fractional[k, 2]
        rot = exp(0.35 * cos(2pi * kx) * g1 + 0.25 * cos(2pi * ky) * g2)
        amn_rot[:, :, k] .= amn_rot[:, :, k] * rot
    end
    rot_fixture = merge(fixture, (; amn = WannierNLQG.IO.WannierAMN(4, nk, 4, amn_rot)))
    mktempdir() do directory
        paths = fast_engine_b3_files(joinpath(directory, "lb"), rot_fixture)
        eig = engine._fast_read_eig(paths.eig_file, 4, nk)
        mmn = engine._fast_read_mmn(paths.mmn_file)
        amn = engine._fast_read_amn(paths.amn_file)

        # 1) Validation of u_optimizer and lbfgs_memory across fast engine, AccelerationConfig, and SolverConfig.
        @test_throws ArgumentError engine.solve_wannier_functions_fast(
            rot_fixture.input,
            eig,
            mmn,
            amn;
            band_representation = rot_fixture.rep,
            symmetry_plan = rot_fixture.plan,
            u_optimizer = :invalid_opt,
            output_dir = nothing,
            write_model_h5 = false,
            write_summary_json = false,
        )
        @test_throws ArgumentError engine.solve_wannier_functions_fast(
            rot_fixture.input,
            eig,
            mmn,
            amn;
            band_representation = rot_fixture.rep,
            symmetry_plan = rot_fixture.plan,
            u_optimizer = :lbfgs,
            lbfgs_memory = 0,
            output_dir = nothing,
            write_model_h5 = false,
            write_summary_json = false,
        )
        @test_throws ArgumentError W.WannierizationAccelerationConfig(
            u_optimizer = :riemannian_lbfgs,
        )
        @test_throws ArgumentError W.WannierizationAccelerationConfig(lbfgs_memory = 0)
        @test_throws ArgumentError W.WannierizationSolverConfig(u_optimizer = :bad)
        @test_throws ArgumentError W.WannierizationSolverConfig(lbfgs_memory = 0)
        # Preserve negative contracts on retired names and SolverConfig field count (leaf_count == 77).
        @test !hasfield(W.WannierizationSolverConfig, :u_optimizer)
        @test !hasfield(W.WannierizationSolverConfig, :lbfgs_memory)
        @test !hasfield(W.WannierizationAccelerationConfig, :localization_algorithm)
        @test_throws ArgumentError W.WannierizationAccelerationConfig(
            localization_algorithm = :riemannian_lbfgs,
        )
        @test !isdefined(W, :_riemannian_lbfgs_direction)

        solver_lbfgs = W.WannierizationSolverConfig(; u_optimizer = :lbfgs, lbfgs_memory = 7)
        @test solver_lbfgs.acceleration.u_optimizer == :lbfgs
        @test solver_lbfgs.acceleration.lbfgs_memory == 7
        solver_default = W.WannierizationSolverConfig()
        @test solver_default.acceleration.u_optimizer == :fletcher_reeves
        @test solver_default.acceleration.lbfgs_memory == 15

        # 2) SAWF magnetic path: default FR is bit-exact; L-BFGS (including wrap-around m=2 and m=15)
        #    converges cleanly in fewer steps while strictly preserving isometry and covariance.
        sawf_fr1 = engine.solve_wannier_functions_fast(
            rot_fixture.input,
            eig,
            mmn,
            amn;
            band_representation = rot_fixture.rep,
            symmetry_plan = rot_fixture.plan,
            dis_num_iter = 0,
            num_iter = 100,
            conv_tol = 1.0e-10,
            conv_window = 3,
            output_dir = nothing,
            write_model_h5 = false,
            write_summary_json = false,
        )
        sawf_fr2 = engine.solve_wannier_functions_fast(
            rot_fixture.input,
            eig,
            mmn,
            amn;
            band_representation = rot_fixture.rep,
            symmetry_plan = rot_fixture.plan,
            dis_num_iter = 0,
            num_iter = 100,
            conv_tol = 1.0e-10,
            conv_window = 3,
            u_optimizer = :fletcher_reeves,
            output_dir = nothing,
            write_model_h5 = false,
            write_summary_json = false,
        )
        @test sawf_fr1.status == engine.WannierContracts.COMPLETED
        @test sawf_fr1.u_steps >= 4
        @test sawf_fr1.v_matrix == sawf_fr2.v_matrix
        @test sawf_fr1.final_omega_total == sawf_fr2.final_omega_total

        for m_val in (2, 15)
            out_dir = joinpath(directory, "sawf_lbfgs_m$(m_val)")
            sawf_lb = engine.solve_wannier_functions_fast(
                rot_fixture.input,
                eig,
                mmn,
                amn;
                band_representation = rot_fixture.rep,
                symmetry_plan = rot_fixture.plan,
                dis_num_iter = 0,
                num_iter = 100,
                conv_tol = 1.0e-10,
                conv_window = 3,
                u_optimizer = :lbfgs,
                lbfgs_memory = m_val,
                output_dir = out_dir,
                write_model_h5 = false,
                write_summary_json = true,
            )
            @test sawf_lb.status == engine.WannierContracts.COMPLETED
            @test sawf_lb.u_steps >= 4
            @test sawf_lb.max_isometry_error <= 1.0e-12
            @test sawf_lb.max_frame_covariance_error <= 1.0e-10
            @test sawf_lb.final_omega_total <= sawf_fr1.final_omega_total + 1.0e-7
            parsed = JSON3.read(read(sawf_lb.summary_json_path, String))
            @test parsed["u_optimizer"] == "lbfgs"
            @test parsed["lbfgs_memory"] == m_val
        end

        # 3) Ordinary (FastUnconstrainedGauge) path: ring-buffer wrap-around m=2 and m=15 converge cleanly.
        ord_input = engine.FastWannierInput(
            rot_fixture.input.num_bands,
            rot_fixture.input.num_wann,
            rot_fixture.input.mp_grid,
            false,
            100,
            1.0e-10,
            3,
            0,
            1.0e-10,
            3,
            rot_fixture.input.dis_win_min,
            rot_fixture.input.dis_win_max,
            rot_fixture.input.dis_froz_min,
            rot_fixture.input.dis_froz_max,
            rot_fixture.input.dis_mix_ratio,
            rot_fixture.input.real_lattice,
            rot_fixture.input.reciprocal_lattice,
            rot_fixture.input.kpoints,
        )
        ord_fr = engine.solve_wannier_functions_fast(
            ord_input,
            eig,
            mmn,
            amn;
            output_dir = nothing,
            write_model_h5 = false,
            write_summary_json = false,
        )
        @test ord_fr.status == engine.WannierContracts.COMPLETED
        for m_val in (2, 15)
            ord_lb = engine.solve_wannier_functions_fast(
                ord_input,
                eig,
                mmn,
                amn;
                u_optimizer = :lbfgs,
                lbfgs_memory = m_val,
                output_dir = nothing,
                write_model_h5 = false,
                write_summary_json = false,
            )
            @test ord_lb.status == engine.WannierContracts.COMPLETED
            @test ord_lb.u_steps >= 4
            @test ord_lb.max_isometry_error <= 1.0e-12
            @test ord_lb.final_omega_total <= ord_fr.final_omega_total + 1.0e-7
        end

        # 4) Host Wannierization.construct_wannier_functions_fast qualification checkpoint records fast_*_lbfgs.
        qual_dir = joinpath(directory, "qual_lbfgs")
        qual = W.construct_wannier_functions_fast(
            win_file = paths.win_file,
            eig_file = paths.eig_file,
            mmn_file = paths.mmn_file,
            amn_file = paths.amn_file,
            output_dir = qual_dir,
            purpose = :qualification,
            band_representation = rot_fixture.rep,
            symmetry_plan = rot_fixture.plan,
            dis_num_iter = 0,
            num_iter = 100,
            conv_tol = 1.0e-10,
            conv_window = 3,
            u_optimizer = :lbfgs,
            lbfgs_memory = 6,
            write_model_h5 = false,
            write_summary_json = true,
        )
        @test qual.status == engine.WannierContracts.COMPLETED
        chk = W.read_wannierization_checkpoint_hdf5(qual.checkpoint_h5_path)
        @test chk.input_summary["algorithm_profile"] == "fast_magnetic_sawf_lbfgs"
        @test chk.input_summary["localization_algorithm"] == "fast_magnetic_sawf_lbfgs"
    end
end
