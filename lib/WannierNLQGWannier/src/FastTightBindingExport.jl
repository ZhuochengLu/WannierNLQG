"""Construct q-space H and position in the accepted Wannier gauge, reusing final links."""
function _fast_q_operators(w, eig, stencil)
    nb, nw, nk = size(w.frames)
    hamiltonian = zeros(ComplexF64, nw, nw, nk)
    position = zeros(ComplexF64, nw, nw, 3, nk)
    energy_left = Matrix{ComplexF64}(undef, nw, nb)
    center_phase = Vector{ComplexF64}(undef, nw)
    @inbounds for kpoint in 1:nk
        for band in 1:nb, orbital in 1:nw
            energy_left[orbital, band] =
                conj(w.frames[band, orbital, kpoint]) * eig.data[band, kpoint]
        end
        mul!(@view(hamiltonian[:, :, kpoint]), energy_left, @view(w.frames[:, :, kpoint]))
        for neighbor in axes(w.links, 3)
            for orbital in 1:nw
                center_phase[orbital] = cis(
                    w.centers[orbital, 1] * stencil.b_cartesian[1, neighbor, kpoint] +
                    w.centers[orbital, 2] * stencil.b_cartesian[2, neighbor, kpoint] +
                    w.centers[orbital, 3] * stencil.b_cartesian[3, neighbor, kpoint],
                )
            end
            for axis in 1:3
                prefactor = ComplexF64(
                    0,
                    stencil.weights[neighbor] * stencil.b_cartesian[axis, neighbor, kpoint],
                )
                for column in 1:nw, row in 1:nw
                    position[row, column, axis, kpoint] +=
                        prefactor * w.links[row, column, neighbor, kpoint] * center_phase[column]
                end
            end
        end
    end
    return hamiltonian, position
end

# Measure a translated MP residue using row-vector lattice conventions.
function _fast_image_distance(image, shift, lattice)
    d1, d2, d3 = image[1] + shift[1], image[2] + shift[2], image[3] + shift[3]
    c1 = lattice[1, 1] * d1 + lattice[2, 1] * d2 + lattice[3, 1] * d3
    c2 = lattice[1, 2] * d1 + lattice[2, 2] * d2 + lattice[3, 2] * d3
    c3 = lattice[1, 3] * d1 + lattice[2, 3] * d2 + lattice[3, 3] * d3
    return sqrt(c1 * c1 + c2 * c2 + c3 * c3)
end

# Find all tied minimum-distance images without allocating inside the search cube.
function _fast_nearest_images(residue, shift, lattice, grid, tolerance, search_size)
    minimum_distance = Inf
    for i in (-search_size):search_size,
        j in (-search_size):search_size,
        k in (-search_size):search_size

        image = (residue[1] + i * grid[1], residue[2] + j * grid[2], residue[3] + k * grid[3])
        minimum_distance = min(minimum_distance, _fast_image_distance(image, shift, lattice))
    end
    selected = NTuple{3, Int}[]
    for i in (-search_size):search_size,
        j in (-search_size):search_size,
        k in (-search_size):search_size

        image = (residue[1] + i * grid[1], residue[2] + j * grid[2], residue[3] + k * grid[3])
        abs(_fast_image_distance(image, shift, lattice) - minimum_distance) <= tolerance &&
            push!(selected, image)
    end
    return selected
end

"""Scatter two BLAS MP transforms onto pair-dependent materialized Wigner-Seitz replicas."""
function _fast_real_space(input, centers, hamiltonian_q, position_q, tolerance, search_size)
    grid = input.mp_grid
    residues = vec([(i, j, k) for i in 0:(grid[1] - 1), j in 0:(grid[2] - 1), k in 0:(grid[3] - 1)])
    nw, _, nk = size(hamiltonian_q)
    transform = Matrix{ComplexF64}(undef, nk, nk)
    for index in eachindex(residues), kpoint in 1:nk
        residue = residues[index]
        phase =
            input.kpoints[kpoint, 1] * residue[1] +
            input.kpoints[kpoint, 2] * residue[2] +
            input.kpoints[kpoint, 3] * residue[3]
        transform[kpoint, index] = cis(-2pi * phase) / nk
    end
    hamiltonian_grid = similar(hamiltonian_q)
    position_grid = similar(position_q)
    mul!(reshape(hamiltonian_grid, nw * nw, nk), reshape(hamiltonian_q, nw * nw, nk), transform)
    mul!(reshape(position_grid, nw * nw * 3, nk), reshape(position_q, nw * nw * 3, nk), transform)
    fractional = centers * inv(input.real_lattice)
    digits = ceil(Int, -log10(tolerance)) + 1
    pair_shift = Matrix{Int}(undef, nw, nw)
    shifts = Dict{NTuple{3, Float64}, Int}()
    selected = Vector{Vector{NTuple{3, Int}}}[]
    images = Set{NTuple{3, Int}}()
    for left in 1:nw, right in 1:nw
        shift = ntuple(axis -> round(-fractional[left, axis] + fractional[right, axis]; digits), 3)
        index = get(shifts, shift, 0)
        if iszero(index)
            index = length(selected) + 1
            shifts[shift] = index
            selections = [
                _fast_nearest_images(
                    residue,
                    shift,
                    input.real_lattice,
                    grid,
                    tolerance,
                    search_size,
                ) for residue in residues
            ]
            push!(selected, selections)
            for selection in selections
                union!(images, selection)
            end
        end
        pair_shift[left, right] = index
    end
    ordered = sort!(collect(images))
    r_vectors = Matrix{Int}(undef, 3, length(ordered))
    image_index = Dict(image => index for (index, image) in enumerate(ordered))
    for index in eachindex(ordered), axis in 1:3
        r_vectors[axis, index] = ordered[index][axis]
    end
    hamiltonian = zeros(ComplexF64, nw, nw, length(ordered))
    position = zeros(ComplexF64, nw, nw, 3, length(ordered))
    for left in 1:nw, right in 1:nw, residue in 1:nk
        selection = selected[pair_shift[left, right]][residue]
        inverse_degeneracy = 1.0 / length(selection)
        for image in selection
            index = image_index[image]
            hamiltonian[left, right, index] +=
                hamiltonian_grid[left, right, residue] * inverse_degeneracy
            for axis in 1:3
                position[left, right, axis, index] +=
                    position_grid[left, right, axis, residue] * inverse_degeneracy
            end
        end
    end
    return r_vectors, hamiltonian, position, ordered, image_index
end

# Project matched position pairs exactly onto A(R)=A(-R)' and retain absent zero pairs.
function _fast_hermitianize_position!(position, ordered, image_index)
    nw = size(position, 1)
    for (index, image) in enumerate(ordered)
        opposite = get(image_index, (-image[1], -image[2], -image[3]), 0)
        if iszero(opposite)
            maximum(abs, @view(position[:, :, :, index])) == 0.0 ||
                throw(ArgumentError("nonzero position has no opposite R image"))
        elseif index <= opposite
            for axis in 1:3, column in 1:nw, row in 1:nw
                index == opposite && row > column && continue
                value =
                    (
                        position[row, column, axis, index] +
                        conj(position[column, row, axis, opposite])
                    ) / 2
                position[row, column, axis, index] = value
                position[column, row, axis, opposite] = conj(value)
            end
        end
    end
    return nothing
end

# Compute the maximum conjugate-pair residual for either q-last operator rank.
function _fast_hermiticity(values, ordered, image_index)
    nw = size(values, 1)
    components = reshape(values, nw, nw, :, length(ordered))
    residual = 0.0
    for (index, image) in enumerate(ordered)
        opposite = get(image_index, (-image[1], -image[2], -image[3]), 0)
        for axis in axes(components, 3), column in 1:nw, row in 1:nw
            partner = iszero(opposite) ? 0.0im : conj(components[column, row, axis, opposite])
            residual = max(residual, abs(components[row, column, axis, index] - partner))
        end
    end
    return residual
end

"""Build minimum-distance H(R) and position with unit degeneracies and center diagonals."""
function _fast_tight_binding(input, w, eig, stencil, tolerance, search_size)
    hamiltonian_q, position_q = _fast_q_operators(w, eig, stencil)
    r_vectors, hamiltonian, position, ordered, image_index =
        _fast_real_space(input, w.centers, hamiltonian_q, position_q, tolerance, search_size)
    _fast_hermitianize_position!(position, ordered, image_index)
    home = image_index[(0, 0, 0)]
    for orbital in axes(w.centers, 1), axis in 1:3
        position[orbital, orbital, axis, home] = ComplexF64(w.centers[orbital, axis], 0)
    end
    h_error = _fast_hermiticity(hamiltonian, ordered, image_index)
    r_error = _fast_hermiticity(position, ordered, image_index)
    isfinite(h_error) && isfinite(r_error) && max(h_error, r_error) <= 1e-10 ||
        throw(ArgumentError("non-Hermitian terminal tight-binding operators"))
    return (;
        r_vectors,
        hamiltonian_r = hamiltonian,
        position_r = position,
        hamiltonian_hermiticity = h_error,
        position_hermiticity = r_error,
    )
end

# Publish current mathematical operators through the existing atomic IO owner.
function _fast_write_model(path, input, w, tb, tolerance, search_size)
    operators = Dict{Core.RealSpaceOperatorKind, Core.RealSpaceOperator}(
        Core.REAL_SPACE_HAMILTONIAN => Core.RealSpaceOperator(
            Core.RealSpaceOperatorSymmetrySpec(Core.REAL_SPACE_HAMILTONIAN, 0, 1, 1),
            tb.r_vectors,
            tb.hamiltonian_r,
        ),
        Core.REAL_SPACE_POSITION => Core.RealSpaceOperator(
            Core.RealSpaceOperatorSymmetrySpec(Core.REAL_SPACE_POSITION, 1, -1, 1),
            tb.r_vectors,
            tb.position_r,
        ),
    )
    fractional = w.centers * inv(input.real_lattice)
    geometry = Dict{String, Any}(
        "wannier_center_policy" => "validate",
        "real_space_replica_policy" => "minimum_distance",
        "minimum_distance_materialized" => true,
        "mp_grid" => collect(input.mp_grid),
        "wigner_seitz_tolerance" => tolerance,
        "wigner_seitz_search_size" => search_size,
        "raw_wannier_centers_cartesian" => w.centers,
        "raw_wannier_centers_fractional" => fractional,
        "final_wannier_centers_cartesian" => w.centers,
        "final_wannier_centers_fractional" => fractional,
        "center_alignment_lattice_shifts" => zeros(Int, size(w.centers)),
        "replica_mapping_reference" => "embedded-materialized-r-vectors/no-content-authentication",
    )
    IO.write_real_space_operator_bundle(
        path,
        input.real_lattice,
        ones(Int, size(tb.r_vectors, 2)),
        operators;
        overwrite = true,
        content_authentication = false,
        geometry,
        provenance = Dict{String, Any}("authoritative_hamiltonian" => "native_dft"),
        eligibility = Dict{String, Any}(),
    )
    return path
end

# Write a lightweight JSON document atomically in the explicitly requested output directory.
function _fast_write_summary(path, summary)
    temporary, stream = mktemp(dirname(path))
    try
        JSON3.write(stream, summary)
        close(stream)
        mv(temporary, path; force = true)
    finally
        isopen(stream) && close(stream)
        isfile(temporary) && rm(temporary)
    end
    return path
end
