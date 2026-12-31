# Read once and append a sentinel for the bounded libc numeric conversion.
function _fast_ascii_cursor(filename)
    data = read(filename)
    limit = length(data)
    push!(data, 0x00)
    return FastAsciiCursor(data, 1, limit, Ref(Ptr{UInt8}(0)))
end

# Recognize only ASCII whitespace, including CRLF input.
_ascii_space(byte::UInt8) = byte == 0x20 || 0x09 <= byte <= 0x0d

# Skip bounded whitespace; return whether a token remains.
function _ascii_more!(cursor)
    while cursor.position <= cursor.limit && _ascii_space(cursor.data[cursor.position])
        cursor.position += 1
    end
    return cursor.position <= cursor.limit
end

# Return one token span without allocating a line or a token string.
function _ascii_token!(cursor)
    _ascii_more!(cursor) || throw(ArgumentError("truncated ASCII input"))
    first = cursor.position
    while cursor.position <= cursor.limit && !_ascii_space(cursor.data[cursor.position])
        cursor.position += 1
    end
    return first, cursor.position - 1
end

# Compare an ASCII token case-insensitively against a small literal.
function _ascii_equals(data, first, last, literal)
    last - first + 1 == ncodeunits(literal) || return false
    for index in 1:ncodeunits(literal)
        byte = data[first + index - 1]
        lower = 0x41 <= byte <= 0x5a ? byte + 0x20 : byte
        lower == codeunit(literal, index) || return false
    end
    return true
end

# Parse a signed integer with strict token and overflow checks.
function _parse_ascii_int(cursor)
    first, last = _ascii_token!(cursor)
    negative = cursor.data[first] == 0x2d
    if negative || cursor.data[first] == 0x2b
        first += 1
    end
    first <= last || throw(ArgumentError("empty integer token"))
    value = 0
    lower_limit = negative ? typemin(Int) : -typemax(Int)
    for index in first:last
        digit = Int(cursor.data[index]) - 0x30
        0 <= digit <= 9 || throw(ArgumentError("invalid ASCII integer"))
        value >= cld(lower_limit + digit, 10) || throw(ArgumentError("integer overflow"))
        value = 10 * value - digit
    end
    return negative ? value : -value
end

# Parse a decimal token with libc rounding, translating Fortran exponents in place.
function _parse_ascii_float(cursor)
    first, last = _ascii_token!(cursor)
    digits = 0
    for index in first:last
        byte = cursor.data[index]
        if byte == 0x44 || byte == 0x64
            cursor.data[index] = 0x65
        elseif 0x30 <= byte <= 0x39
            digits += 1
        elseif !(byte in (0x2b, 0x2d, 0x2e, 0x45, 0x65))
            throw(ArgumentError("invalid ASCII decimal"))
        end
    end
    digits > 0 || throw(ArgumentError("missing decimal digits"))
    data = cursor.data
    endpoint = cursor.end_pointer
    value = GC.@preserve data endpoint begin
        start = pointer(data, first)
        parsed = ccall(:strtod, Float64, (Ptr{UInt8}, Ref{Ptr{UInt8}}), start, endpoint)
        endpoint[] == pointer(data, last + 1) || throw(ArgumentError("invalid decimal token"))
        parsed
    end
    isfinite(value) || throw(ArgumentError("nonfinite ASCII number"))
    return value
end

# Reject surplus data after an exactly dimensioned numeric payload.
function _ascii_finish!(cursor)
    _ascii_more!(cursor) && throw(ArgumentError("unexpected trailing ASCII data"))
    return nothing
end

# Skip a free-form format header without inspecting or allocating its text.
function _ascii_skip_header!(cursor)
    while cursor.position <= cursor.limit && cursor.data[cursor.position] != 0x0a
        cursor.position += 1
    end
    cursor.position <= cursor.limit || throw(ArgumentError("missing numeric header"))
    cursor.position += 1
    return nothing
end

# Read indexed energies into their declared band/kpoint domain.
function _fast_read_eig(filename, nb, nk)
    cursor = _fast_ascii_cursor(filename)
    values = Matrix{Float64}(undef, nb, nk)
    filled = falses(nb, nk)
    while _ascii_more!(cursor)
        band = _parse_ascii_int(cursor)
        kpoint = _parse_ascii_int(cursor)
        energy = _parse_ascii_float(cursor)
        1 <= band <= nb && 1 <= kpoint <= nk || throw(ArgumentError("EIG index out of range"))
        filled[band, kpoint] && throw(ArgumentError("duplicate EIG entry"))
        values[band, kpoint] = energy
        filled[band, kpoint] = true
    end
    all(filled) || throw(ArgumentError("incomplete EIG payload"))
    return IO.WannierEIG(nb, nk, values)
end

# Read column-major MMN entries, retaining the standard data[n,m,neighbor,k] convention.
function _fast_read_mmn(filename)
    cursor = _fast_ascii_cursor(filename)
    _ascii_skip_header!(cursor)
    nb, nk, nn = ntuple(_ -> _parse_ascii_int(cursor), 3)
    min(nb, nk, nn) > 0 || throw(ArgumentError("nonpositive MMN dimensions"))
    values = Array{ComplexF64, 4}(undef, nb, nb, nn, nk)
    neighbors = Matrix{Int}(undef, nn, nk)
    shifts = Array{Int, 3}(undef, 3, nn, nk)
    for kpoint in 1:nk, neighbor in 1:nn
        _parse_ascii_int(cursor) == kpoint || throw(ArgumentError("MMN source order mismatch"))
        target = _parse_ascii_int(cursor)
        1 <= target <= nk || throw(ArgumentError("MMN target out of range"))
        neighbors[neighbor, kpoint] = target
        for axis in 1:3
            shifts[axis, neighbor, kpoint] = _parse_ascii_int(cursor)
        end
        for column in 1:nb, row in 1:nb
            re = _parse_ascii_float(cursor)
            im = _parse_ascii_float(cursor)
            values[row, column, neighbor, kpoint] = ComplexF64(re, im)
        end
    end
    _ascii_finish!(cursor)
    return IO.WannierMMN(nb, nk, nn, values, neighbors, shifts)
end

# Read arbitrary-order AMN rows with complete index-domain validation.
function _fast_read_amn(filename)
    cursor = _fast_ascii_cursor(filename)
    _ascii_skip_header!(cursor)
    nb, nk, nw = ntuple(_ -> _parse_ascii_int(cursor), 3)
    min(nb, nk, nw) > 0 || throw(ArgumentError("nonpositive AMN dimensions"))
    values = Array{ComplexF64, 3}(undef, nb, nw, nk)
    filled = falses(nb, nw, nk)
    while _ascii_more!(cursor)
        band, orbital, kpoint = ntuple(_ -> _parse_ascii_int(cursor), 3)
        re, im = _parse_ascii_float(cursor), _parse_ascii_float(cursor)
        1 <= band <= nb && 1 <= orbital <= nw && 1 <= kpoint <= nk ||
            throw(ArgumentError("AMN index out of range"))
        filled[band, orbital, kpoint] && throw(ArgumentError("duplicate AMN entry"))
        values[band, orbital, kpoint] = ComplexF64(re, im)
        filled[band, orbital, kpoint] = true
    end
    all(filled) || throw(ArgumentError("incomplete AMN payload"))
    return IO.WannierAMN(nb, nk, nw, values)
end

# Parse WIN directives and geometry using bounded line cursors over one byte buffer.
function _fast_read_win(filename)
    return _fast_read_win(_fast_ascii_cursor(filename))
end

# Parse a borrowed in-memory WIN cursor using the same bounded scanner as file input.
function _fast_read_win(cursor::FastAsciiCursor)
    keys = (
        "num_bands",
        "num_wann",
        "site_symmetry",
        "num_iter",
        "conv_tol",
        "conv_window",
        "dis_num_iter",
        "dis_conv_tol",
        "dis_conv_window",
        "dis_win_min",
        "dis_win_max",
        "dis_froz_min",
        "dis_froz_max",
        "dis_mix_ratio",
    )
    values = Float64[0, 0, 0, 100, 1e-10, -1, 200, 1e-10, 3, -Inf, Inf, -Inf, Inf, 0.5]
    has_froz_min = false
    has_froz_max = false
    integer_keys = (1, 2, 4, 6, 7, 9)
    grid = (0, 0, 0)
    lattice = zeros(3, 3)
    points = NTuple{3, Float64}[]
    block = :none
    rows = 0
    factor = 1.0
    seen_cell = false
    seen_points = false
    while cursor.position <= length(cursor.data) - 1
        start = cursor.position
        ending = start
        while ending < length(cursor.data) && cursor.data[ending] != 0x0a
            ending += 1
        end
        cursor.limit = ending - 1
        for index in start:(ending - 1)
            if cursor.data[index] in (0x21, 0x23)
                cursor.limit = index - 1
                break
            elseif block == :none && cursor.data[index] in (0x3d, 0x3a)
                cursor.data[index] = 0x20
            end
        end
        if _ascii_more!(cursor)
            first, last = _ascii_token!(cursor)
            if _ascii_equals(cursor.data, first, last, "begin")
                block == :none || throw(ArgumentError("nested WIN block"))
                first, last = _ascii_token!(cursor)
                block =
                    _ascii_equals(cursor.data, first, last, "unit_cell_cart") ? :cell :
                    _ascii_equals(cursor.data, first, last, "kpoints") ? :points : :ignored
                if block == :cell
                    seen_cell && throw(ArgumentError("duplicate WIN cell"))
                    seen_cell = true
                elseif block == :points
                    seen_points && throw(ArgumentError("duplicate WIN kpoints"))
                    seen_points = true
                end
            elseif _ascii_equals(cursor.data, first, last, "end")
                block != :none || throw(ArgumentError("unexpected WIN block end"))
                first, last = _ascii_token!(cursor)
                if block == :cell
                    _ascii_equals(cursor.data, first, last, "unit_cell_cart") && rows == 3 ||
                        throw(ArgumentError("invalid WIN cell block"))
                elseif block == :points
                    _ascii_equals(cursor.data, first, last, "kpoints") ||
                        throw(ArgumentError("invalid WIN kpoints block"))
                end
                block = :none
            elseif block == :cell
                if rows == 0 && (
                    _ascii_equals(cursor.data, first, last, "bohr") ||
                    _ascii_equals(cursor.data, first, last, "ang") ||
                    _ascii_equals(cursor.data, first, last, "angstrom")
                )
                    factor = _ascii_equals(cursor.data, first, last, "bohr") ? 0.529177210903 : 1.0
                    _ascii_finish!(cursor)
                else
                    rows += 1
                    rows <= 3 || throw(ArgumentError("too many WIN cell rows"))
                    cursor.position = first
                    for axis in 1:3
                        lattice[rows, axis] = factor * _parse_ascii_float(cursor)
                    end
                    _ascii_finish!(cursor)
                end
            elseif block == :points
                cursor.position = first
                push!(points, ntuple(_ -> _parse_ascii_float(cursor), 3))
                _ascii_more!(cursor) && _parse_ascii_float(cursor)
                _ascii_finish!(cursor)
            elseif block == :none
                if _ascii_equals(cursor.data, first, last, "mp_grid")
                    grid = ntuple(_ -> _parse_ascii_int(cursor), 3)
                    _ascii_finish!(cursor)
                else
                    index = findfirst(key -> _ascii_equals(cursor.data, first, last, key), keys)
                    if index !== nothing
                        has_froz_min |= index == 12
                        has_froz_max |= index == 13
                        if index == 3
                            first, last = _ascii_token!(cursor)
                            truth = any(
                                token -> _ascii_equals(cursor.data, first, last, token),
                                (".true.", "true", ".t.", "t"),
                            )
                            falsity = any(
                                token -> _ascii_equals(cursor.data, first, last, token),
                                (".false.", "false", ".f.", "f"),
                            )
                            truth || falsity || throw(ArgumentError("invalid WIN boolean"))
                            values[index] = truth
                        else
                            values[index] =
                                index in integer_keys ? _parse_ascii_int(cursor) :
                                _parse_ascii_float(cursor)
                        end
                        _ascii_finish!(cursor)
                    end
                end
            end
        end
        cursor.position = ending + 1
    end
    block == :none || throw(ArgumentError("unterminated WIN block"))
    seen_cell && seen_points && rows == 3 || throw(ArgumentError("WIN geometry is incomplete"))
    values[1] > 0 && values[2] > 0 && all(>(0), grid) ||
        throw(ArgumentError("WIN dimensions must be positive"))
    length(points) == prod(grid) || throw(ArgumentError("WIN kpoint count differs from mp_grid"))
    if !has_froz_min && !has_froz_max
        values[12], values[13] = Inf, -Inf
    end
    0.0 < values[14] <= 1.0 || throw(ArgumentError("dis_mix_ratio must lie in (0, 1]"))
    reciprocal = Core.reciprocal_lattice(lattice)
    all(isfinite, reciprocal) && norm(lattice * transpose(reciprocal) / (2pi) - I) <= 1e-10 ||
        throw(ArgumentError("invalid WIN reciprocal lattice"))
    kpoints = Matrix{Float64}(undef, length(points), 3)
    for kpoint in eachindex(points), axis in 1:3
        kpoints[kpoint, axis] = points[kpoint][axis]
    end
    # Restore Gamma-centered MP coordinates rounded by decimal WIN output.
    if all(
        abs(kpoints[kpoint, axis] * grid[axis] - round(kpoints[kpoint, axis] * grid[axis])) <= 1e-9
        for kpoint in eachindex(points), axis in 1:3
    )
        for kpoint in eachindex(points), axis in 1:3
            coordinate = round(kpoints[kpoint, axis] * grid[axis]) / grid[axis]
            kpoints[kpoint, axis] = iszero(coordinate) ? 0.0 : coordinate
        end
    end
    return FastWannierInput(
        Int(values[1]),
        Int(values[2]),
        grid,
        Bool(values[3]),
        Int(values[4]),
        values[5],
        Int(values[6]),
        Int(values[7]),
        values[8],
        Int(values[9]),
        values[10],
        values[11],
        values[12],
        values[13],
        values[14],
        lattice,
        reciprocal,
        kpoints,
    )
end

"""Construct shell-equal Cartesian moments from canonical MP edges at every kpoint."""
function _fast_stencil(input, mmn; strict_stencil::Bool = true)
    nk = size(input.kpoints, 1)
    nn = mmn.num_neighbors
    vectors = Array{Float64, 3}(undef, 3, nn, nk)
    for kpoint in 1:nk, neighbor in 1:nn
        target = mmn.neighbors[neighbor, kpoint]
        displacement = ntuple(3) do axis
            raw =
                (
                    input.kpoints[target, axis] + mmn.reciprocal_shifts[axis, neighbor, kpoint] - input.kpoints[kpoint, axis]
                ) * input.mp_grid[axis]
            abs(raw - round(raw)) <= 1e-8 || throw(ArgumentError("noncanonical MMN MP edge"))
            round(raw) / input.mp_grid[axis]
        end
        for axis in 1:3
            vectors[axis, neighbor, kpoint] =
                sum(input.reciprocal_lattice[j, axis] * displacement[j] for j in 1:3)
        end
    end
    norms = Float64[]
    shells = Vector{Int}[]
    ids = zeros(Int, nn)
    for neighbor in 1:nn
        radius = norm(@view vectors[:, neighbor, 1])
        shell = findfirst(value -> abs(value - radius) <= 1e-8, norms)
        if shell === nothing
            push!(norms, radius)
            push!(shells, Int[])
            shell = length(shells)
        end
        push!(shells[shell], neighbor)
        ids[neighbor] = shell
    end
    system = zeros(9, length(shells))
    for shell in eachindex(shells)
        moment = zeros(3, 3)
        for neighbor in shells[shell]
            vector = @view vectors[:, neighbor, 1]
            moment .+= vector * vector'
        end
        system[:, shell] .= vec(moment)
    end
    target = vec(Matrix{Float64}(I, 3, 3))
    shell_weights = system \ target
    residual = norm(system * shell_weights - target)
    all(isfinite, shell_weights) && isfinite(residual) ||
        throw(ArgumentError("nonfinite MMN stencil weights"))
    if strict_stencil
        residual <= 1e-10 && all(>=(0), shell_weights) ||
            throw(ArgumentError("incomplete or negative-weight MMN stencil"))
    end
    weights = shell_weights[ids]
    for kpoint in 1:nk
        matched = falses(nn)
        moment = zeros(3, 3)
        for neighbor in 1:nn
            vector = @view vectors[:, neighbor, kpoint]
            reference = findfirst(1:nn) do index
                !matched[index] &&
                    norm(vector - @view(vectors[:, index, 1])) <= 1e-8 &&
                    abs(weights[index] - weights[neighbor]) <= 1e-12
            end
            reference === nothing && throw(ArgumentError("MMN stencil changes across kpoints"))
            matched[reference] = true
            moment .+= weights[neighbor] .* (vector * vector')
        end
        k_residual = norm(vec(moment) - target)
        if strict_stencil
            k_residual <= 1e-10 || throw(ArgumentError("MMN moment mismatch"))
        else
            abs(k_residual - residual) <= 1e-8 || throw(ArgumentError("MMN moment mismatch"))
        end
    end
    return FastStencilPlan(vectors, weights, ids, residual)
end

"""Initialize Bloch frames with the full-rank AMN polar factor in band/orbital/k order."""
function _fast_initial_frames(amn)
    frames = similar(amn.data)
    for kpoint in axes(frames, 3)
        factor = svd(@view amn.data[:, :, kpoint])
        minimum(factor.S) > 1e-12 || throw(ArgumentError("singular AMN polar initialization"))
        mul!(@view(frames[:, :, kpoint]), factor.U, factor.Vt)
    end
    all(isfinite, frames) && _fast_isometry_error(frames) <= 1e-12 ||
        throw(ArgumentError("invalid AMN polar initialization"))
    return frames
end

"""Resolve authoritative frozen band indices in original EIG order at every kpoint."""
function _fast_frozen_indices(
    eig,
    froz_min,
    froz_max;
    frozen_states::AbstractVector{Tuple{Int, Int}} = Tuple{Int, Int}[],
    band_block_labels::Union{Nothing, AbstractMatrix{<:Integer}} = nothing,
)
    nb, nk = size(eig.data)
    band_block_labels === nothing ||
        size(band_block_labels) == (nb, nk) ||
        throw(ArgumentError("band_block_labels dimensions disagree with EIG"))
    explicit_frozen = [Int[] for _ in 1:nk]
    for (kpoint, band) in frozen_states
        1 <= kpoint <= nk && 1 <= band <= nb ||
            throw(ArgumentError("frozen_states entry ($kpoint, $band) is out of range"))
        push!(explicit_frozen[kpoint], band)
    end
    frozen = Vector{Vector{Int}}(undef, nk)
    for kpoint in 1:nk
        if band_block_labels !== nothing
            selected_labels = Set{Int}()
            if froz_min <= froz_max
                for band in 1:nb
                    froz_min <= eig.data[band, kpoint] <= froz_max &&
                        push!(selected_labels, Int(band_block_labels[band, kpoint]))
                end
            end
            for band in explicit_frozen[kpoint]
                push!(selected_labels, Int(band_block_labels[band, kpoint]))
            end
            frozen[kpoint] =
                isempty(selected_labels) ? Int[] :
                [band for band in 1:nb if Int(band_block_labels[band, kpoint]) in selected_labels]
        else
            f_list =
                froz_min <= froz_max ?
                [band for band in 1:nb if froz_min <= eig.data[band, kpoint] <= froz_max] : Int[]
            if !isempty(explicit_frozen[kpoint])
                append!(f_list, explicit_frozen[kpoint])
                sort!(unique!(f_list))
            end
            frozen[kpoint] = f_list
        end
    end
    return frozen
end

"""Build inclusive energy windows in the original EIG band order at every kpoint."""
function _fast_window_masks(
    eig,
    nw,
    win_min,
    win_max,
    froz_min,
    froz_max;
    frozen_states::AbstractVector{Tuple{Int, Int}} = Tuple{Int, Int}[],
    band_block_labels::Union{Nothing, AbstractMatrix{<:Integer}} = nothing,
)
    nb, nk = size(eig.data)
    band_block_labels === nothing ||
        size(band_block_labels) == (nb, nk) ||
        throw(ArgumentError("band_block_labels dimensions disagree with EIG"))
    outer = Vector{Vector{Int}}(undef, nk)
    frozen = _fast_frozen_indices(eig, froz_min, froz_max; frozen_states, band_block_labels)
    free = Vector{Vector{Int}}(undef, nk)
    included_bands = falses(nb, nk)
    for kpoint in 1:nk
        if band_block_labels !== nothing
            outer_labels = Set{Int}()
            for band in 1:nb
                win_min <= eig.data[band, kpoint] <= win_max &&
                    push!(outer_labels, Int(band_block_labels[band, kpoint]))
            end
            outer[kpoint] =
                isempty(outer_labels) ? Int[] :
                [band for band in 1:nb if Int(band_block_labels[band, kpoint]) in outer_labels]
        else
            outer[kpoint] = [band for band in 1:nb if win_min <= eig.data[band, kpoint] <= win_max]
        end
        length(outer[kpoint]) >= nw ||
            throw(ArgumentError("outer window has fewer than num_wann bands"))
        length(frozen[kpoint]) <= nw || throw(ArgumentError("frozen window exceeds num_wann"))
        all(band -> band in outer[kpoint], frozen[kpoint]) ||
            throw(ArgumentError("frozen bands must belong to the outer window"))
        free[kpoint] = [band for band in outer[kpoint] if !(band in frozen[kpoint])]
        included_bands[outer[kpoint], kpoint] .= true
    end
    return (; outer, frozen, free, included_bands)
end
