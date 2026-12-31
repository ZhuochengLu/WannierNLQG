# Shared pure-stdlib OpenMX .scfout binary decoding core (3.8 and scfout_v3, spin_mode in {0, 1, 3}).
# Centralizes binary parsing, endianness handling, bounds checking, and trailer reading while
# preserving exact IEEE-754 byte parity for all callers.

"""Read bounded OpenMX scalar arrays with explicit file byte order, independent of host endianness."""
function _read_localized_binary_values(
    stream,
    ::Type{T},
    count::Integer,
    byte_order::Symbol,
) where {T <: Union{Int32, Float64}}
    count >= 0 || throw(ArgumentError("negative binary array length"))
    # Validate available file bytes before allocating from untrusted counts.
    # Plausible atom/cell products can still claim huge neighbor arrays in a
    # tiny truncated file; the file budget must bound these allocations too.
    offset = position(stream)
    seekend(stream)
    remaining = position(stream) - offset
    seek(stream, offset)
    count <= remaining ÷ sizeof(T) || throw(EOFError())
    values = Vector{T}(undef, count)
    read!(stream, values)
    native_little = ENDIAN_BOM == 0x04030201
    if native_little != (byte_order == :little)
        if T == Float64
            return copy(reinterpret(Float64, bswap.(reinterpret(UInt64, values))))
        end
        return bswap.(values)
    end
    return values
end

# Validate one candidate nonorthogonal scfout binary header (3.8 or scfout_v3) without allocating matrix blocks.
function _try_probe_openmx_header_candidate(
    filename::AbstractString,
    file_size::Int,
    format_version::AbstractString,
    byte_order::Symbol,
)
    header_ints = format_version == "3.8" ? 6 : 7
    file_size >= 4 * header_ints || return nothing
    try
        return open(filename, "r") do stream
            read_values(type, count) =
                _read_localized_binary_values(stream, type, count, byte_order)
            header = Int.(read_values(Int32, header_ints))
            atom_count, spin_encoded, _, _, _, translated_cells = header[1:6]
            1 <= atom_count <= 10_000 && 0 <= translated_cells <= 100_000 || return nothing
            if format_version == "3.8"
                binary_version = 0
                spin_mode = spin_encoded
                moment_order = 1
                spin_mode in (0, 1, 3) || return nothing
            else
                binary_version = spin_encoded >> 2
                binary_version == 3 || return nothing
                spin_mode = spin_encoded & 3
                spin_mode in (0, 1, 3) || return nothing
                moment_order = header[7]
                1 <= moment_order <= 8 || return nothing
            end
            cell_count = translated_cells + 1
            translations_cartesian =
                reshape(read_values(Float64, 4cell_count), 4, cell_count)[2:4, :]
            translations = Int.(reshape(read_values(Int32, 4cell_count), 4, cell_count)[2:4, :])
            orbital_counts = Int.(read_values(Int32, atom_count))
            all(count -> 1 <= count <= 512, orbital_counts) && sum(orbital_counts) <= 4096 ||
                return nothing
            neighbor_counts = Int.(read_values(Int32, atom_count)) .+ 1
            all(count -> 1 <= count <= cell_count * atom_count, neighbor_counts) || return nothing
            for count in neighbor_counts
                neighbors = Int.(read_values(Int32, count))
                all(index -> 1 <= index <= atom_count, neighbors) || return nothing
            end
            for count in neighbor_counts
                cells = Int.(read_values(Int32, count)) .+ 1
                all(index -> 1 <= index <= cell_count, cells) || return nothing
            end
            lattice_columns = reshape(read_values(Float64, 12), 4, 3)[2:4, :]
            reciprocal_columns = reshape(read_values(Float64, 12), 4, 3)[2:4, :]
            atom_cartesian_header =
                reshape(read_values(Float64, 4atom_count), 4, atom_count)[2:4, :]
            all(isfinite, lattice_columns) &&
            all(isfinite, reciprocal_columns) &&
            all(isfinite, atom_cartesian_header) &&
            all(isfinite, translations_cartesian) || return nothing
            maximum(abs, translations_cartesian - lattice_columns * translations) <= 1e-8 ||
                return nothing
            spatial_orbitals = sum(orbital_counts)
            spin_representation = spin_mode == 0 ? :spinless : spin_mode == 1 ? :collinear : :spinor
            bohr_to_angstrom = LOCALIZED_UNIT_CONVENTIONS[:legacy_openmx].length_to_angstrom
            return (
                format_version = String(format_version),
                byte_order = byte_order,
                binary_version = binary_version,
                atom_count = atom_count,
                translated_cells = translated_cells,
                spin_mode = spin_mode,
                spin_representation = spin_representation,
                moment_order = moment_order,
                num_spatial_orbitals = spatial_orbitals,
                num_orbitals = spin_mode == 0 ? spatial_orbitals : 2 * spatial_orbitals,
                lattice_angstrom = Matrix{Float64}(transpose(lattice_columns) .* bohr_to_angstrom),
            )
        end
    catch exception
        exception isa EOFError || exception isa ArgumentError || rethrow()
        return nothing
    end
end

# Resolve an existing file path using raw OS traversal without lexical '..' folding before realpath.
function _resolve_existing_localized_file(
    path::AbstractString,
    label::AbstractString;
    base_dir::Union{Nothing, AbstractString} = nothing,
)
    raw = String(path)
    isempty(strip(raw)) && throw(ArgumentError("$(label) path must not be empty"))
    root = base_dir === nothing ? pwd() : String(base_dir)
    unfolded = isabspath(raw) ? raw : joinpath(root, raw)
    isfile(unfolded) || throw(ArgumentError("$(label) does not exist: $(unfolded)"))
    return realpath(unfolded)
end

# Read-only header probe identifying nonorthogonal scfout 3.8 (6 Int32) or scfout_v3 (7 Int32) and byte order.
function _probe_openmx_localized_header(
    path::AbstractString;
    format_version::Union{Nothing, AbstractString} = nothing,
    byte_order::Union{Nothing, Symbol} = nothing,
    max_file_bytes::Integer = 32 * 2^20,
)
    max_file_bytes > 0 || throw(ArgumentError("import limits must be positive"))
    filename = _resolve_existing_localized_file(path, "localized scfout input")
    file_size = filesize(filename)
    file_size <= max_file_bytes ||
        throw(ArgumentError("localized scfout input exceeds declared file budget"))
    formats =
        format_version === nothing ? ("scfout_v3", "3.8") :
        (
            format_version in ("3.8", "scfout_v3") ||
                throw(ArgumentError("unsupported declared localized scfout binary format"));
            (String(format_version),)
        )
    orders =
        byte_order === nothing ? (:little, :big) :
        (
            byte_order in (:little, :big) ||
                throw(ArgumentError("byte_order must be :little or :big"));
            (byte_order,)
        )
    matches = NamedTuple[]
    for fmt in formats, order in orders
        parsed = _try_probe_openmx_header_candidate(filename, file_size, fmt, order)
        parsed === nothing || push!(matches, parsed)
    end
    isempty(matches) && throw(
        ArgumentError("could not identify a valid 3.8 or scfout_v3 binary header in $(filename)"),
    )
    length(matches) == 1 || throw(
        ArgumentError(
            "ambiguous scfout binary header in $(filename); declare format_version and byte_order explicitly",
        ),
    )
    return only(matches)
end

"""Locate the appended coordinate marker by bytes before decoding its ASCII text."""
function _localized_coordinate_marker(bytes::Vector{UInt8})
    marker = collect(codeunits("Fractional coordinates of the final structure"))
    for index in 1:(length(bytes) - length(marker) + 1)
        bytes[index] == marker[1] || continue
        view(bytes, index:(index + length(marker) - 1)) == marker && return index
    end
    throw(ArgumentError("OpenMX 3.8 input requires appended final fractional coordinates"))
end

"""Read appended atom coordinates in persisted atom order, rejecting missing or duplicate rows."""
function _read_localized_atom_coordinates(stream, atom_count)
    tail = read(stream)
    return _parse_localized_atom_coordinates_bytes(tail, atom_count)
end

# Parse strict ASCII appended final fractional coordinates from raw trailer bytes.
function _parse_localized_atom_coordinates_bytes(tail::Vector{UInt8}, atom_count::Int)
    start = _localized_coordinate_marker(tail)
    text_bytes = tail[start:min(length(tail), start + 4095 + 200 * atom_count)]
    all(byte -> byte < 0x80, text_bytes) ||
        throw(ArgumentError("appended coordinate section must be ASCII"))
    pattern =
        r"^\s*(\d+)\s+([A-Za-z][A-Za-z0-9]*)\s+([+\-.0-9Ee]+)\s+([+\-.0-9Ee]+)\s+([+\-.0-9Ee]+)\s*$"
    positions = zeros(Float64, 3, atom_count)
    labels = String[]
    for line in split(String(text_bytes), '\n')
        parsed = match(pattern, line)
        parsed === nothing && continue
        expected = length(labels) + 1
        parse(Int, parsed[1]) == expected ||
            throw(ArgumentError("appended atom coordinate order mismatch"))
        expected <= atom_count || break
        positions[:, expected] = parse.(Float64, parsed.captures[3:5])
        push!(labels, parsed[2])
        length(labels) == atom_count && break
    end
    length(labels) == atom_count && all(isfinite, positions) ||
        throw(ArgumentError("incomplete or nonfinite appended atom coordinates"))
    return positions, labels
end

# Decode an OpenMX 3.8 or scfout_v3 binary file into raw Bohr/Hartree operator arrays and trailer bytes.
function _read_openmx_scfout_core(
    filename::AbstractString;
    format_version::AbstractString,
    byte_order::Symbol,
    max_file_bytes::Union{Nothing, Integer} = 32 * 2^20,
    max_model_bytes::Union{Nothing, Integer} = 512 * 2^20,
    allow_duplicate_pairs::Bool = false,
    enforce_scale_limits::Bool = true,
)
    format_version in ("3.8", "scfout_v3") ||
        throw(ArgumentError("unsupported declared OpenMX binary format"))
    byte_order in (:little, :big) || throw(ArgumentError("byte_order must be :little or :big"))
    max_file_bytes === nothing ||
        max_file_bytes > 0 ||
        throw(ArgumentError("import limits must be positive"))
    max_model_bytes === nothing ||
        max_model_bytes > 0 ||
        throw(ArgumentError("import limits must be positive"))
    full_path = _resolve_existing_localized_file(filename, "OpenMX input")
    file_size = filesize(full_path)
    max_file_bytes === nothing ||
        file_size <= max_file_bytes ||
        throw(ArgumentError("OpenMX input exceeds declared file budget"))
    return open(full_path, "r") do stream
        read_values(type, count) = _read_localized_binary_values(stream, type, count, byte_order)
        header = Int.(read_values(Int32, format_version == "3.8" ? 6 : 7))
        atom_count, spin_encoded, _, _, _, translated_cells = header[1:6]
        binary_version = format_version == "3.8" ? 0 : spin_encoded >> 2
        format_version == "3.8" ||
            binary_version == 3 ||
            throw(ArgumentError("scfout binary version is not 3"))
        spin_mode = format_version == "3.8" ? spin_encoded : spin_encoded & 3
        moment_order = format_version == "3.8" ? 1 : header[7]
        1 <= moment_order <= 8 || throw(ArgumentError("unsupported OpenMX position moment order"))
        if enforce_scale_limits
            1 <= atom_count <= 10_000 && 0 <= translated_cells <= 100_000 ||
                throw(ArgumentError("invalid OpenMX atom/cell counts or byte order"))
        else
            atom_count >= 1 && translated_cells >= 0 ||
                throw(ArgumentError("invalid OpenMX atom/cell counts or byte order"))
        end
        spin_mode in (0, 1, 3) || throw(ArgumentError("unsupported OpenMX spin flag"))
        format_version != "3.8" ||
            spin_mode == 0 ||
            throw(ArgumentError("spinful legacy OpenMX 3.8 format is not qualified"))
        cell_count = translated_cells + 1
        translations_cartesian = reshape(read_values(Float64, 4cell_count), 4, cell_count)[2:4, :]
        translations = Int.(reshape(read_values(Int32, 4cell_count), 4, cell_count)[2:4, :])
        orbital_counts = Int.(read_values(Int32, atom_count))
        if enforce_scale_limits
            all(count -> 1 <= count <= 512, orbital_counts) && sum(orbital_counts) <= 4096 ||
                throw(ArgumentError("invalid OpenMX orbital counts"))
        else
            all(count -> count >= 1, orbital_counts) ||
                throw(ArgumentError("invalid OpenMX orbital counts"))
        end
        neighbor_counts = Int.(read_values(Int32, atom_count)) .+ 1
        all(count -> 1 <= count <= cell_count * atom_count, neighbor_counts) ||
            throw(ArgumentError("invalid OpenMX neighbor counts"))
        neighbor_atoms = [Int.(read_values(Int32, count)) for count in neighbor_counts]
        neighbor_cells = [Int.(read_values(Int32, count)) .+ 1 for count in neighbor_counts]
        all(row -> all(index -> 1 <= index <= atom_count, row), neighbor_atoms) ||
            throw(ArgumentError("OpenMX neighbor atom index out of range"))
        all(row -> all(index -> 1 <= index <= cell_count, row), neighbor_cells) ||
            throw(ArgumentError("OpenMX neighbor cell index out of range"))
        lattice_columns = reshape(read_values(Float64, 12), 4, 3)[2:4, :]
        reciprocal_columns = reshape(read_values(Float64, 12), 4, 3)[2:4, :]
        atom_cartesian_header = reshape(read_values(Float64, 4atom_count), 4, atom_count)[2:4, :]
        all(isfinite, lattice_columns) &&
        all(isfinite, reciprocal_columns) &&
        all(isfinite, atom_cartesian_header) &&
        all(isfinite, translations_cartesian) || throw(ArgumentError("nonfinite OpenMX geometry"))
        translation_error_bohr =
            maximum(abs, translations_cartesian - lattice_columns * translations)
        translation_error_bohr <= 1e-8 ||
            throw(ArgumentError("OpenMX integer/Cartesian cell translations disagree"))
        active_cells =
            sort!(unique(vcat(neighbor_cells...)); by = index -> Tuple(translations[:, index]))
        r_vectors = translations[:, active_cells]
        n, nr = sum(orbital_counts), length(active_cells)
        if max_model_bytes !== nothing
            # Include imported, raw and effective copies and spinor expansion, not
            # only the five final operator arrays. This is a bounded allocation cap.
            estimated_bytes = big(n) * n * nr * (spin_mode == 0 ? 20 : 80) * sizeof(ComplexF64)
            estimated_bytes <= max_model_bytes ||
                throw(ArgumentError("localized arrays exceed declared model budget"))
        end
        # Overflow-safe minimum binary payload check BEFORE allocating dense blocks (protects unbounded caller path against corrupted truncated files).
        total_block_entries = big(0)
        for atom in 1:atom_count
            ra = big(orbital_counts[atom])
            for nb in 1:neighbor_counts[atom]
                total_block_entries += ra * big(orbital_counts[neighbor_atoms[atom][nb]])
            end
        end
        n_block_passes =
            2 * (spin_mode + 1) +
            (spin_mode == 3 ? 3 : 0) +
            1 +
            3 * moment_order +
            (format_version == "scfout_v3" ? 5 : 0)
        min_payload_bytes =
            total_block_entries * big(n_block_passes) * big(sizeof(Float64)) +
            (format_version == "scfout_v3" ? big(88) : big(0))
        remaining_bytes = big(file_size) - big(position(stream))
        min_payload_bytes <= remaining_bytes || throw(EOFError())
        cell_lookup = Dict(index => slot for (slot, index) in enumerate(active_cells))
        orbital_offsets = cumsum(vcat(0, orbital_counts))[1:(end - 1)]
        function read_blocks()
            blocks = zeros(Float64, n, n, nr)
            seen = allow_duplicate_pairs ? nothing : Set{Tuple{Int, Int, Int}}()
            for atom in 1:atom_count, neighbor in 1:neighbor_counts[atom]
                other = neighbor_atoms[atom][neighbor]
                slot = cell_lookup[neighbor_cells[atom][neighbor]]
                if seen !== nothing
                    key = (atom, other, slot)
                    key in seen && throw(ArgumentError("duplicate OpenMX atom-pair/cell block"))
                    push!(seen, key)
                end
                rows = orbital_offsets[atom] .+ (1:orbital_counts[atom])
                columns = orbital_offsets[other] .+ (1:orbital_counts[other])
                # Persisted C row-major bra/ket is read into Julia (ket,bra), then transposed.
                values = reshape(
                    read_values(Float64, length(rows) * length(columns)),
                    length(columns),
                    length(rows),
                )
                all(isfinite, values) || throw(ArgumentError("nonfinite OpenMX matrix block"))
                blocks[rows, columns, slot] = transpose(values)
            end
            return blocks
        end
        real_hamiltonian = [read_blocks() for _ in 0:spin_mode]
        imaginary_hamiltonian = spin_mode == 3 ? [read_blocks() for _ in 1:3] : nothing
        overlap = read_blocks()
        position_moments = zeros(Float64, n, n, 3, nr)
        for axis in 1:3
            for order in 1:moment_order
                values = read_blocks()
                order == 1 && (position_moments[:, :, axis, :] = values)
            end
        end
        if format_version == "scfout_v3"
            for _ in 1:3
                read_blocks() # Momentum is outside this H/S/r import contract.
            end
        end
        # Density is outside this postprocessing contract, but its bytes locate the appended text.
        for _ in 0:spin_mode
            read_blocks()
        end
        chemical_potential = nothing
        electronic_temperature = nothing
        if format_version == "scfout_v3"
            read_blocks()
            read_blocks() # Persisted imaginary density records.
            _ = only(read_values(Int32, 1)) # Solver identifier.
            chemical_potential, electronic_temperature = read_values(Float64, 2)
            all(isfinite, (chemical_potential, electronic_temperature)) ||
                throw(ArgumentError("nonfinite OpenMX thermodynamic metadata"))
            read_values(Float64, 8) # Two dipoles, valence electron count and total spin.
            dummy_blocks = Int(only(read_values(Int32, 1)))
            0 <= dummy_blocks <= file_size ÷ 256 ||
                throw(ArgumentError("invalid OpenMX trailing record count"))
            offset = position(stream)
            seekend(stream)
            remaining = position(stream) - offset
            seek(stream, offset)
            256 * dummy_blocks <= remaining || throw(EOFError())
            read!(stream, Vector{UInt8}(undef, 256 * dummy_blocks))
        end
        tail_bytes = read(stream)
        return (
            format_version = String(format_version),
            byte_order = byte_order,
            binary_version = binary_version,
            atom_count = atom_count,
            cell_count = cell_count,
            spin_mode = spin_mode,
            moment_order = moment_order,
            orbital_counts = orbital_counts,
            orbital_offsets = orbital_offsets,
            neighbor_counts = neighbor_counts,
            lattice_columns = lattice_columns,
            reciprocal_columns = reciprocal_columns,
            atom_cartesian_header = atom_cartesian_header,
            translation_error_bohr = translation_error_bohr,
            r_vectors = r_vectors,
            real_hamiltonian = real_hamiltonian,
            imaginary_hamiltonian = imaginary_hamiltonian,
            overlap = overlap,
            position_moments = position_moments,
            chemical_potential_hartree = chemical_potential,
            electronic_temperature = electronic_temperature,
            tail_bytes = tail_bytes,
        )
    end
end
