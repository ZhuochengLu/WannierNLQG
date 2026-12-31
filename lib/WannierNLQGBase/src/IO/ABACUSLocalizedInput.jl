# Pure-stdlib ABACUS LCAO CSR reader (`data-HR-sparse_SPIN*.csr`, `data-SR-sparse_SPIN0.csr`,
# optional `data-rR-sparse.csr`, `STRU`, and `.orb` shell metadata) covering nspin = 1, 2, and 4.
# Feeds into the unified LocalizedNAONormalization pipeline without adding any third-party dependency.

const _ABACUS_ORB_SHELL_KEYS = (
    ("Number of Sorbital", 0),
    ("Number of Porbital", 1),
    ("Number of Dorbital", 2),
    ("Number of Forbital", 3),
    ("Number of Gorbital", 4),
    ("Number of Horbital", 5),
)

const _ABACUS_STRU_SECTIONS = Set((
    "ATOMIC_SPECIES",
    "NUMERICAL_ORBITAL",
    "LATTICE_CONSTANT",
    "LATTICE_VECTORS",
    "LATTICE_PARAMETERS",
    "ATOMIC_POSITIONS",
    "NUMERICAL_DESCRIPTOR",
    "PAW_FILES",
))

# Resolve an existing path using raw OS traversal (no lexical '..' collapse before realpath).
function _abacus_realpath(path::AbstractString, label::AbstractString; allow_dir::Bool = false)
    raw = String(path)
    isempty(strip(raw)) && throw(ArgumentError("$(label) path must not be empty"))
    unfolded = isabspath(raw) ? raw : joinpath(pwd(), raw)
    if allow_dir
        ispath(unfolded) || throw(ArgumentError("$(label) does not exist: $(unfolded)"))
    else
        isfile(unfolded) || throw(ArgumentError("$(label) does not exist: $(unfolded)"))
    end
    return realpath(unfolded)
end

# Strip inline `#` or `//` comments and surrounding whitespace.
function _abacus_strip_comment(line::AbstractString)
    s = String(line)
    idx_hash = findfirst('#', s)
    idx_slash = findfirst("//", s)
    cut = nothing
    if idx_hash !== nothing
        cut = idx_hash
    end
    if idx_slash !== nothing
        pos = first(idx_slash)
        cut = cut === nothing ? pos : min(cut, pos)
    end
    return strip(cut === nothing ? s : s[1:prevind(s, cut)])
end

# Capture an initial scientific_file_state before a file is opened for the first time.
function _abacus_capture_state!(
    states::Dict{String, Any},
    tag::AbstractString,
    filepath::AbstractString,
)
    haskey(states, tag) && return states[tag]
    st = scientific_file_state(filepath)
    states[String(tag)] = st
    return st
end

# Parse a bounded `.orb` summary header (`Element`, `Lmax`, shell counts, `SUMMARY END`).
function _read_abacus_orb_shells(
    path::AbstractString;
    max_header_bytes::Integer = 65_536,
    max_orbitals::Integer = 16_384,
)
    max_header_bytes > 0 && max_orbitals > 0 ||
        throw(ArgumentError("orbital header limits must be positive"))
    filename = _abacus_realpath(path, "orbital file")
    file_size = filesize(filename)
    file_size > 0 || throw(ArgumentError("orbital file is empty: $(filename)"))
    nread = min(file_size, Int(max_header_bytes))
    raw = open(filename, "r") do io
        read(io, nread)
    end
    any(==(0x00), raw) &&
        throw(ArgumentError("orbital file header contains NUL bytes: $(filename)"))
    text = String(raw)
    lines = split(text, '\n')
    complete_lines = nread < file_size ? lines[1:(end - 1)] : lines

    element = nothing
    lmax = nothing
    summary_end_found = false
    shell_counts = Dict{Int, Int}()
    for line in complete_lines
        stripped = strip(line)
        isempty(stripped) && continue
        startswith(stripped, "---") && continue
        if occursin(r"^SUMMARY\s+END$"i, stripped)
            summary_end_found = true
            break
        end
        m_elem = match(r"^Element\s+([A-Za-z][A-Za-z0-9_]*)$", stripped)
        if m_elem !== nothing
            element === nothing ||
                throw(ArgumentError("duplicate Element header in orbital file $(filename)"))
            element = String(m_elem.captures[1])
            continue
        end
        m_lmax = match(r"^Lmax\s+(\d+)$", stripped)
        if m_lmax !== nothing
            lmax === nothing ||
                throw(ArgumentError("duplicate Lmax header in orbital file $(filename)"))
            lmax = parse(Int, m_lmax.captures[1])
            continue
        end
        for (prefix, l_val) in _ABACUS_ORB_SHELL_KEYS
            if startswith(stripped, prefix)
                haskey(shell_counts, l_val) && throw(
                    ArgumentError("duplicate shell count $(prefix) in orbital file $(filename)"),
                )
                m_cnt = match(r"-->\s*(\d+)$", stripped)
                m_cnt === nothing && throw(
                    ArgumentError(
                        "malformed shell count line in orbital file $(filename): $(stripped)",
                    ),
                )
                shell_counts[l_val] = parse(Int, m_cnt.captures[1])
                break
            end
        end
    end
    summary_end_found || throw(
        ArgumentError(
            "orbital file $(filename) is missing SUMMARY END within $(max_header_bytes) bytes",
        ),
    )
    element === nothing &&
        throw(ArgumentError("orbital file $(filename) is missing Element header"))
    lmax === nothing && throw(ArgumentError("orbital file $(filename) is missing Lmax header"))
    0 <= lmax <= 5 || throw(ArgumentError("unsupported Lmax=$(lmax) in orbital file $(filename)"))
    for (l_val, cnt) in shell_counts
        cnt >= 0 || throw(ArgumentError("negative orbital count in $(filename)"))
        if l_val > lmax && cnt > 0
            throw(
                ArgumentError(
                    "orbital file $(filename) declares nonzero l=$(l_val) shells exceeding Lmax=$(lmax)",
                ),
            )
        end
    end
    total_orbs = big(0)
    for l in 0:lmax
        cnt = get(shell_counts, l, 0)
        total_orbs += big(cnt) * (2 * l + 1)
    end
    1 <= total_orbs <= max_orbitals || throw(
        ArgumentError(
            "orbital file $(filename) defines invalid orbital count $(total_orbs) (expected 1..$(max_orbitals))",
        ),
    )
    shell_ls = Int[]
    for l in 0:lmax
        cnt = get(shell_counts, l, 0)
        for _ in 1:cnt
            push!(shell_ls, l)
        end
    end
    return (
        path = filename,
        element = element,
        lmax = lmax,
        shell_ls = shell_ls,
        num_orbitals = Int(total_orbs),
    )
end

# Validate that each `.orb` Element matches its declared STRU species symbol (allowing numeric/tag suffixes).
function _validate_abacus_orb_species(species::Vector{String}, species_orbs)
    length(species) == length(species_orbs) || throw(
        ArgumentError(
            "orbital_files count ($(length(species_orbs))) must match STRU species count ($(length(species)))",
        ),
    )
    for (sp, orb) in zip(species, species_orbs)
        m_sp = match(r"^([A-Za-z]+)", sp)
        m_orb = match(r"^([A-Za-z]+)", orb.element)
        (m_sp !== nothing && m_orb !== nothing) || throw(
            ArgumentError(
                "unable to compare species $(repr(sp)) with orbital Element $(repr(orb.element))",
            ),
        )
        lowercase(m_sp.captures[1]) == lowercase(m_orb.captures[1]) || throw(
            ArgumentError(
                "orbital file $(orb.path) declares Element $(orb.element), which does not match STRU species $(sp)",
            ),
        )
    end
    return nothing
end

# Parse a STRU file (lattice in Bohr, species, optional orbital entries, atomic positions in Bohr).
function _read_abacus_stru(
    path::AbstractString;
    bohr_to_angstrom::Float64 = LOCALIZED_UNIT_CONVENTIONS[:abacus_native].length_to_angstrom,
    max_file_bytes::Integer = 16 * 2^20,
)
    filename = _abacus_realpath(path, "STRU file")
    filesize(filename) <= max_file_bytes ||
        throw(ArgumentError("STRU file exceeds declared file budget"))
    sections = Dict{String, Vector{String}}()
    current = nothing
    for raw_line in eachline(filename)
        cleaned = _abacus_strip_comment(raw_line)
        isempty(cleaned) && continue
        upper = uppercase(cleaned)
        if upper in _ABACUS_STRU_SECTIONS
            current = upper
            haskey(sections, current) &&
                throw(ArgumentError("duplicate section $(current) in STRU: $(filename)"))
            sections[current] = String[]
            continue
        end
        current === nothing &&
            throw(ArgumentError("unexpected content before section header in STRU: $(cleaned)"))
        push!(sections[current], String(cleaned))
    end
    haskey(sections, "ATOMIC_SPECIES") ||
        throw(ArgumentError("STRU missing ATOMIC_SPECIES: $(filename)"))
    haskey(sections, "LATTICE_CONSTANT") ||
        throw(ArgumentError("STRU missing LATTICE_CONSTANT: $(filename)"))
    haskey(sections, "LATTICE_VECTORS") || throw(
        ArgumentError(
            "STRU must provide explicit LATTICE_VECTORS (LATTICE_PARAMETERS-only STRU is unsupported): $(filename)",
        ),
    )
    haskey(sections, "ATOMIC_POSITIONS") ||
        throw(ArgumentError("STRU missing ATOMIC_POSITIONS: $(filename)"))

    species = String[]
    for line in sections["ATOMIC_SPECIES"]
        toks = split(line)
        length(toks) >= 2 || throw(ArgumentError("invalid ATOMIC_SPECIES entry in STRU: $(line)"))
        push!(species, String(toks[1]))
    end
    isempty(species) && throw(ArgumentError("STRU defines zero species"))
    length(unique(species)) == length(species) ||
        throw(ArgumentError("duplicate species labels in STRU"))

    orbital_file_entries = String[]
    if haskey(sections, "NUMERICAL_ORBITAL")
        orb_lines = sections["NUMERICAL_ORBITAL"]
        length(orb_lines) == length(species) || throw(
            ArgumentError(
                "NUMERICAL_ORBITAL count ($(length(orb_lines))) does not match ATOMIC_SPECIES count ($(length(species))) in $(filename)",
            ),
        )
        for line in orb_lines
            toks = split(line)
            isempty(toks) && throw(ArgumentError("empty NUMERICAL_ORBITAL entry in $(filename)"))
            push!(orbital_file_entries, String(toks[1]))
        end
    end

    lc_lines = sections["LATTICE_CONSTANT"]
    length(lc_lines) == 1 ||
        throw(ArgumentError("LATTICE_CONSTANT must contain exactly one numeric value"))
    lat0_bohr = parse(Float64, first(split(lc_lines[1])))
    isfinite(lat0_bohr) && lat0_bohr > 0 ||
        throw(ArgumentError("LATTICE_CONSTANT must be positive and finite"))

    lv_lines = sections["LATTICE_VECTORS"]
    length(lv_lines) == 3 || throw(ArgumentError("LATTICE_VECTORS must contain exactly 3 rows"))
    lattice_bohr = Matrix{Float64}(undef, 3, 3)
    for row in 1:3
        toks = split(lv_lines[row])
        length(toks) >= 3 ||
            throw(ArgumentError("LATTICE_VECTORS row $(row) requires 3 coordinates"))
        for col in 1:3
            lattice_bohr[row, col] = parse(Float64, toks[col]) * lat0_bohr
        end
    end
    all(isfinite, lattice_bohr) && det(lattice_bohr) > 0 ||
        throw(ArgumentError("STRU lattice must be finite, nonsingular, and right-handed"))

    pos_lines = sections["ATOMIC_POSITIONS"]
    isempty(pos_lines) && throw(ArgumentError("empty ATOMIC_POSITIONS in $(filename)"))
    coord_mode = String(first(split(pos_lines[1])))
    supported_modes = ("Direct", "Cartesian", "Cartesian_au", "Cartesian_angstrom")
    coord_mode in supported_modes || throw(
        ArgumentError(
            "unsupported STRU coordinate type $(repr(coord_mode)); supported: $(join(supported_modes, ", "))",
        ),
    )

    species_index = Dict(s => i for (i, s) in enumerate(species))
    atom_species_idx = Int[]
    atom_labels = String[]
    raw_coords = Vector{NTuple{3, Float64}}()
    seen_species = Set{String}()
    cursor = 2
    while cursor <= length(pos_lines)
        sp = String(first(split(pos_lines[cursor])))
        haskey(species_index, sp) ||
            throw(ArgumentError("unknown species $(repr(sp)) in ATOMIC_POSITIONS"))
        sp in seen_species &&
            throw(ArgumentError("duplicate species block $(repr(sp)) in ATOMIC_POSITIONS"))
        push!(seen_species, sp)
        cursor + 2 <= length(pos_lines) ||
            throw(ArgumentError("truncated species block $(sp) in ATOMIC_POSITIONS"))
        nat_sp = parse(Int, first(split(pos_lines[cursor + 2])))
        nat_sp >= 0 || throw(ArgumentError("negative atom count for species $(sp)"))
        cursor += 3
        cursor + nat_sp - 1 <= length(pos_lines) ||
            throw(ArgumentError("incomplete atom coordinate rows for species $(sp)"))
        for _ in 1:nat_sp
            toks = split(pos_lines[cursor])
            length(toks) >= 3 || throw(
                ArgumentError("atom coordinate line requires 3 coordinates: $(pos_lines[cursor])"),
            )
            c = (parse(Float64, toks[1]), parse(Float64, toks[2]), parse(Float64, toks[3]))
            all(isfinite, c) || throw(ArgumentError("nonfinite atom coordinate in STRU"))
            push!(raw_coords, c)
            push!(atom_species_idx, species_index[sp])
            push!(atom_labels, sp)
            cursor += 1
        end
    end
    nat = length(atom_labels)
    nat > 0 || throw(ArgumentError("STRU defines zero atoms"))

    # Orbitals are ordered by ATOMIC_SPECIES block order even if ATOMIC_POSITIONS lists species differently.
    order = sortperm(1:nat; by = i -> (atom_species_idx[i], i))
    atom_species_idx = atom_species_idx[order]
    atom_labels = atom_labels[order]
    raw_coords = raw_coords[order]

    lattice_cols_bohr = transpose(lattice_bohr)
    atom_positions_bohr = Matrix{Float64}(undef, 3, nat)
    fractional_positions = Matrix{Float64}(undef, 3, nat)
    for a in 1:nat
        v = [raw_coords[a][1], raw_coords[a][2], raw_coords[a][3]]
        if coord_mode == "Direct"
            fractional_positions[:, a] = v
            atom_positions_bohr[:, a] = lattice_cols_bohr * v
        elseif coord_mode == "Cartesian"
            atom_positions_bohr[:, a] = v .* lat0_bohr
            fractional_positions[:, a] = lattice_cols_bohr \ atom_positions_bohr[:, a]
        elseif coord_mode == "Cartesian_au"
            atom_positions_bohr[:, a] = v
            fractional_positions[:, a] = lattice_cols_bohr \ atom_positions_bohr[:, a]
        else # Cartesian_angstrom
            atom_positions_bohr[:, a] = v ./ bohr_to_angstrom
            fractional_positions[:, a] = lattice_cols_bohr \ atom_positions_bohr[:, a]
        end
    end
    return (
        path = filename,
        species = species,
        orbital_file_entries = orbital_file_entries,
        lattice_constant_bohr = lat0_bohr,
        lattice_bohr = lattice_bohr,
        coordinate_mode = coord_mode,
        atom_species_index = atom_species_idx,
        atom_labels = atom_labels,
        atom_positions_bohr = atom_positions_bohr,
        fractional_positions = fractional_positions,
    )
end

# Parse optional `orbital_dir` and `nspin` declarations from an existing case `INPUT` file.
function _read_abacus_input_file(input_path::AbstractString; max_file_bytes::Integer = 1024 * 1024)
    filesize(input_path) <= max_file_bytes ||
        throw(ArgumentError("INPUT file exceeds declared budget: $(input_path)"))
    orbital_dir = nothing
    input_nspin = nothing
    for raw_line in eachline(input_path)
        cleaned = _abacus_strip_comment(raw_line)
        isempty(cleaned) && continue
        toks = split(cleaned)
        length(toks) >= 2 || continue
        key = lowercase(toks[1])
        if key == "orbital_dir"
            orbital_dir = String(toks[2])
        elseif key == "nspin"
            parsed = tryparse(Int, toks[2])
            (parsed !== nothing && parsed in (1, 2, 4)) ||
                throw(ArgumentError("invalid nspin declaration $(repr(toks[2])) in $(input_path)"))
            input_nspin = parsed
        end
    end
    return (orbital_dir = orbital_dir, nspin = input_nspin)
end

# Resolve one relative or absolute `.orb` path without folding '..' before realpath.
# Explicit INPUT orbital_dir takes strict precedence over STRU/case directories to avoid masking;
# distinct candidate files across STRU/case directories raise an ambiguity error instead of guessing.
function _resolve_abacus_orb_file(
    raw_entry::AbstractString,
    stru_dir::AbstractString,
    case_dir::AbstractString,
    orbital_dir::Union{Nothing, AbstractString},
)
    raw = String(raw_entry)
    if isabspath(raw)
        return isfile(raw) ? realpath(raw) : nothing
    end
    if orbital_dir !== nothing
        orb_base = isabspath(orbital_dir) ? String(orbital_dir) : joinpath(case_dir, orbital_dir)
        cand_odir = joinpath(orb_base, raw)
        isfile(cand_odir) && return realpath(cand_odir)
        # If a dedicated orbital_dir distinct from case_dir was explicitly declared, do not silently
        # fall back to a potentially stale file sitting in case_dir/stru_dir.
        if !(isdir(orb_base) && Base.Filesystem.samefile(orb_base, case_dir))
            return nothing
        end
    end
    found = String[]
    for base in (stru_dir, case_dir)
        cand = joinpath(base, raw)
        if isfile(cand)
            rp = realpath(cand)
            any(existing -> existing == rp || Base.Filesystem.samefile(existing, rp), found) ||
                push!(found, rp)
        end
    end
    isempty(found) && return nothing
    length(found) == 1 && return only(found)
    throw(
        ArgumentError(
            "ambiguous orbital file $(repr(raw)) matches multiple distinct files ($(join(found, ", "))); pass orbital_files explicitly or set INPUT orbital_dir",
        ),
    )
end

# Read one bounded short text line (e.g. CSR headers) without unbounded line allocation.
function _read_abacus_bounded_line(io::Base.IO, filename::AbstractString; max_bytes::Int = 4096)
    eof(io) && throw(EOFError())
    buf = UInt8[]
    while !eof(io)
        b = read(io, UInt8)
        b == 0x0a && break
        b == 0x0d && continue
        length(buf) < max_bytes ||
            throw(ArgumentError("CSR header line exceeds $(max_bytes)-byte bound in $(filename)"))
        push!(buf, b)
    end
    return String(buf)
end

# Read only the first whitespace-delimited token of the current CSR value line (bounded bytes, no split).
function _read_abacus_first_token(io::Base.IO, filename::AbstractString; max_bytes::Int = 4096)
    eof(io) && throw(EOFError())
    buf = UInt8[]
    seen_nonspace = false
    scanned = 0
    while !eof(io)
        b = read(io, UInt8)
        scanned += 1
        scanned <= max_bytes ||
            throw(ArgumentError("CSR leading token exceeds $(max_bytes)-byte bound in $(filename)"))
        if b == 0x0a || b == 0x0d
            break
        elseif b == 0x20 || b == 0x09
            seen_nonspace && break
            continue
        else
            seen_nonspace = true
            push!(buf, b)
        end
    end
    isempty(buf) && throw(ArgumentError("missing CSR value token in $(filename)"))
    return String(buf)
end

# Parse one CSR scalar value token: either real float or `(re,im)` complex literal.
function _parse_abacus_csr_value(tok::AbstractString)
    if startswith(tok, '(') && endswith(tok, ')')
        inner = SubString(tok, 2, prevind(tok, lastindex(tok)))
        comma = findfirst(',', inner)
        comma === nothing && throw(ArgumentError("malformed complex CSR entry $(repr(tok))"))
        re = parse(Float64, SubString(inner, 1, prevind(inner, comma)))
        im_part = parse(Float64, SubString(inner, nextind(inner, comma), lastindex(inner)))
        isfinite(re) && isfinite(im_part) ||
            throw(ArgumentError("nonfinite complex CSR entry $(repr(tok))"))
        return ComplexF64(re, im_part), true
    end
    val = parse(Float64, tok)
    isfinite(val) || throw(ArgumentError("nonfinite real CSR entry $(repr(tok))"))
    return ComplexF64(val, 0.0), false
end

# Parse and role-check one CSR header (`STEP`, `Matrix Dimension of <OP>(R)`, `Matrix number of <OP>(R)`).
function _read_abacus_csr_header(
    io::Base.IO,
    filename::AbstractString;
    expected_role::Union{Nothing, AbstractString} = nothing,
)
    step_line = strip(_read_abacus_bounded_line(io, filename))
    m_step = match(r"^STEP:\s*(-?\d+)$", step_line)
    m_step === nothing &&
        throw(ArgumentError("invalid CSR STEP header in $(filename): $(step_line)"))
    step = parse(Int, m_step.captures[1])

    dim_line = strip(_read_abacus_bounded_line(io, filename))
    m_dim = match(r"^Matrix Dimension of ([A-Za-z]+)\(R\):\s*(\d+)$", dim_line)
    m_dim === nothing &&
        throw(ArgumentError("invalid CSR dimension header in $(filename): $(dim_line)"))
    dim_role = String(m_dim.captures[1])
    dim = parse(Int, m_dim.captures[2])

    nr_line = strip(_read_abacus_bounded_line(io, filename))
    m_nr = match(r"^Matrix number of ([A-Za-z]+)\(R\):\s*(\d+)$", nr_line)
    m_nr === nothing &&
        throw(ArgumentError("invalid CSR matrix-count header in $(filename): $(nr_line)"))
    nr_role = String(m_nr.captures[1])
    nr = parse(Int, m_nr.captures[2])

    dim_role == nr_role || throw(
        ArgumentError("inconsistent CSR operator tags ($(dim_role) vs $(nr_role)) in $(filename)"),
    )
    if expected_role !== nothing && dim_role != expected_role
        throw(
            ArgumentError(
                "CSR operator role mismatch in $(filename): expected $(expected_role)(R), got $(dim_role)(R)",
            ),
        )
    end
    1 <= dim <= 16_384 || throw(ArgumentError("invalid CSR matrix dimension $(dim) in $(filename)"))
    1 <= nr <= 200_000 || throw(ArgumentError("invalid CSR R-matrix count $(nr) in $(filename)"))
    return (step = step, role = dim_role, dim = dim, num_r = nr)
end

# Read-only bounded probe of a CSR header (plus first nonzero real/complex tag for H(R) files).
function _probe_abacus_csr_file_header(
    path::AbstractString;
    expected_role::AbstractString,
    check_complexity::Bool = false,
    max_file_bytes::Integer = 128 * 2^20,
)
    filename = _abacus_realpath(path, "CSR file")
    filesize(filename) <= max_file_bytes ||
        throw(ArgumentError("CSR file exceeds declared file budget: $(filename)"))
    return open(filename, "r") do io
        hdr = _read_abacus_csr_header(io, filename; expected_role = expected_role)
        is_complex = nothing
        if check_complexity
            for _ in 1:hdr.num_r
                line = strip(_read_abacus_bounded_line(io, filename))
                toks = split(line)
                length(toks) == 4 ||
                    throw(ArgumentError("invalid HR CSR R-header in $(filename): $(line)"))
                nnz = parse(Int, toks[4])
                nnz >= 0 || throw(ArgumentError("negative nnz in CSR $(filename)"))
                if nnz > 0
                    first_tok = _read_abacus_first_token(io, filename)
                    _, cplx = _parse_abacus_csr_value(first_tok)
                    is_complex = cplx
                    break
                end
            end
        end
        return (
            step = hdr.step,
            role = hdr.role,
            dim = hdr.dim,
            num_r = hdr.num_r,
            is_complex = is_complex,
        )
    end
end

# Read one CSR matrix triplet (values, col_indices, indptr) using streaming bounded token parsing.
function _read_abacus_csr_matrix_lines!(
    dest::Matrix{ComplexF64},
    io::Base.IO,
    dim::Int,
    nnz::Int,
    filename::AbstractString;
    expect_complex::Union{Nothing, Bool} = nothing,
)
    nnz == 0 && return nothing
    eof(io) && throw(EOFError())
    val_line = readline(io)
    vals = Vector{ComplexF64}(undef, nnz)
    val_count = 0
    for tok in eachsplit(val_line)
        val_count += 1
        val_count <= nnz ||
            throw(ArgumentError("CSR value count exceeds nnz=$(nnz) in $(filename)"))
        val, is_cplx = _parse_abacus_csr_value(tok)
        if expect_complex !== nothing && is_cplx != expect_complex
            throw(
                ArgumentError(
                    "CSR real/complex entry mismatch in $(filename): expected complex=$(expect_complex), got $(is_cplx)",
                ),
            )
        end
        vals[val_count] = val
    end
    val_count == nnz || throw(
        ArgumentError("CSR value count mismatch in $(filename): expected $(nnz), got $(val_count)"),
    )

    eof(io) && throw(EOFError())
    col_line = readline(io)
    cols = Vector{Int}(undef, nnz)
    col_count = 0
    for tok in eachsplit(col_line)
        col_count += 1
        col_count <= nnz ||
            throw(ArgumentError("CSR column-index count exceeds nnz=$(nnz) in $(filename)"))
        col0 = parse(Int, tok)
        0 <= col0 < dim || throw(
            ArgumentError("CSR column index $(col0) out of range [0, $(dim - 1)] in $(filename)"),
        )
        cols[col_count] = col0
    end
    col_count == nnz || throw(
        ArgumentError(
            "CSR column-index count mismatch in $(filename): expected $(nnz), got $(col_count)",
        ),
    )

    eof(io) && throw(EOFError())
    ptr_line = readline(io)
    indptr = Vector{Int}(undef, dim + 1)
    ptr_count = 0
    for tok in eachsplit(ptr_line)
        ptr_count += 1
        ptr_count <= dim + 1 ||
            throw(ArgumentError("CSR indptr length exceeds $(dim + 1) in $(filename)"))
        indptr[ptr_count] = parse(Int, tok)
    end
    ptr_count == dim + 1 || throw(
        ArgumentError(
            "CSR indptr length mismatch in $(filename): expected $(dim + 1), got $(ptr_count)",
        ),
    )
    indptr[1] == 0 && indptr[end] == nnz || throw(
        ArgumentError(
            "CSR indptr endpoints invalid in $(filename): first=$(indptr[1]), last=$(indptr[end]), nnz=$(nnz)",
        ),
    )
    for row in 1:dim
        indptr[row] <= indptr[row + 1] ||
            throw(ArgumentError("CSR indptr is not monotonic in $(filename)"))
    end
    for row in 1:dim
        r_start = indptr[row]
        r_end = indptr[row + 1]
        last_col = -1
        for k in (r_start + 1):r_end
            col0 = cols[k]
            col0 > last_col || throw(
                ArgumentError(
                    "CSR row $(row - 1) has unsorted or duplicate column $(col0) in $(filename)",
                ),
            )
            last_col = col0
            dest[row, col0 + 1] = vals[k]
        end
    end
    return nothing
end

# Read a complete scalar/complex H(R) or S(R) CSR file into Dict{NTuple{3,Int}, Matrix{ComplexF64}}.
function _read_abacus_hs_csr(
    path::AbstractString;
    expected_role::AbstractString,
    max_file_bytes::Integer = 128 * 2^20,
    max_model_bytes::Integer = 1024 * 2^20,
    expect_complex::Union{Nothing, Bool} = nothing,
)
    filename = _abacus_realpath(path, "CSR file")
    filesize(filename) <= max_file_bytes ||
        throw(ArgumentError("CSR file exceeds declared file budget: $(filename)"))
    return open(filename, "r") do io
        hdr = _read_abacus_csr_header(io, filename; expected_role = expected_role)
        estimated = big(hdr.dim) * hdr.dim * hdr.num_r * sizeof(ComplexF64)
        estimated <= max_model_bytes ||
            throw(ArgumentError("CSR dense arrays exceed declared model budget"))
        blocks = Dict{NTuple{3, Int}, Matrix{ComplexF64}}()
        sizehint!(blocks, hdr.num_r)
        observed_complex = expect_complex
        for _ in 1:hdr.num_r
            eof(io) && throw(EOFError())
            r_line = strip(readline(io))
            toks = split(r_line)
            length(toks) == 4 ||
                throw(ArgumentError("invalid CSR R-header in $(filename): $(r_line)"))
            R = (parse(Int, toks[1]), parse(Int, toks[2]), parse(Int, toks[3]))
            nnz = parse(Int, toks[4])
            nnz >= 0 && nnz <= hdr.dim * hdr.dim ||
                throw(ArgumentError("invalid nnz=$(nnz) in CSR $(filename)"))
            haskey(blocks, R) && throw(ArgumentError("duplicate R vector $(R) in CSR $(filename)"))
            mat = zeros(ComplexF64, hdr.dim, hdr.dim)
            if nnz > 0 && observed_complex === nothing
                pos_before = position(io)
                first_tok = _read_abacus_first_token(io, filename)
                _, observed_complex = _parse_abacus_csr_value(first_tok)
                seek(io, pos_before)
            end
            _read_abacus_csr_matrix_lines!(
                mat,
                io,
                hdr.dim,
                nnz,
                filename;
                expect_complex = observed_complex,
            )
            blocks[R] = mat
        end
        while !eof(io)
            isempty(strip(readline(io))) ||
                throw(ArgumentError("unexpected trailing data in CSR $(filename)"))
        end
        return (
            step = hdr.step,
            role = hdr.role,
            dim = hdr.dim,
            num_r = hdr.num_r,
            is_complex = something(observed_complex, false),
            blocks = blocks,
        )
    end
end

# Read a complete position r(R) CSR file (`data-rR-sparse.csr`) into Dict{NTuple{3,Int}, Array{ComplexF64,3}}.
function _read_abacus_rr_csr(
    path::AbstractString;
    max_file_bytes::Integer = 128 * 2^20,
    max_model_bytes::Integer = 1024 * 2^20,
)
    filename = _abacus_realpath(path, "rR CSR file")
    filesize(filename) <= max_file_bytes ||
        throw(ArgumentError("rR CSR file exceeds declared file budget: $(filename)"))
    return open(filename, "r") do io
        hdr = _read_abacus_csr_header(io, filename; expected_role = "r")
        estimated = big(hdr.dim) * hdr.dim * 3 * hdr.num_r * sizeof(ComplexF64)
        estimated <= max_model_bytes ||
            throw(ArgumentError("rR CSR dense arrays exceed declared model budget"))
        blocks = Dict{NTuple{3, Int}, Array{ComplexF64, 3}}()
        sizehint!(blocks, hdr.num_r)
        for _ in 1:hdr.num_r
            eof(io) && throw(EOFError())
            r_line = strip(readline(io))
            toks = split(r_line)
            length(toks) == 3 ||
                throw(ArgumentError("invalid rR CSR R-header in $(filename): $(r_line)"))
            R = (parse(Int, toks[1]), parse(Int, toks[2]), parse(Int, toks[3]))
            haskey(blocks, R) &&
                throw(ArgumentError("duplicate R vector $(R) in rR CSR $(filename)"))
            cube = zeros(ComplexF64, hdr.dim, hdr.dim, 3)
            for axis in 1:3
                eof(io) && throw(EOFError())
                nnz_line = strip(readline(io))
                nnz_toks = split(nnz_line)
                length(nnz_toks) == 1 ||
                    throw(ArgumentError("invalid rR nnz line in $(filename): $(nnz_line)"))
                nnz = parse(Int, nnz_toks[1])
                nnz >= 0 && nnz <= hdr.dim * hdr.dim ||
                    throw(ArgumentError("invalid rR nnz=$(nnz) in CSR $(filename)"))
                if nnz > 0
                    mat = zeros(ComplexF64, hdr.dim, hdr.dim)
                    _read_abacus_csr_matrix_lines!(
                        mat,
                        io,
                        hdr.dim,
                        nnz,
                        filename;
                        expect_complex = false,
                    )
                    cube[:, :, axis] = mat
                end
            end
            blocks[R] = cube
        end
        while !eof(io)
            isempty(strip(readline(io))) ||
                throw(ArgumentError("unexpected trailing data in rR CSR $(filename)"))
        end
        return (step = hdr.step, role = hdr.role, dim = hdr.dim, num_r = hdr.num_r, blocks = blocks)
    end
end

# Verify that distinct scientific input roles do not alias the same physical file.
function _validate_abacus_distinct_roles(role_paths::Vector{Tuple{String, String}})
    for i in eachindex(role_paths), j in (i + 1):length(role_paths)
        tag_a, path_a = role_paths[i]
        tag_b, path_b = role_paths[j]
        if path_a == path_b || Base.Filesystem.samefile(path_a, path_b)
            throw(
                ArgumentError(
                    "distinct CSR input roles $(tag_a) and $(tag_b) must not alias the same file: $(path_a)",
                ),
            )
        end
    end
    return nothing
end

# Infer the canonical case root directory owning an OUT.* (or flat) CSR directory.
function _infer_abacus_hr_case_dir(out_dir::AbstractString)
    if startswith(basename(out_dir), "OUT.")
        parent = dirname(out_dir)
        if isfile(joinpath(parent, "STRU")) ||
           isfile(joinpath(parent, "INPUT")) ||
           !isfile(joinpath(out_dir, "STRU"))
            return parent
        end
    end
    return String(out_dir)
end

# Resolve canonical CSR/STRU/INPUT layout from a case directory, OUT.<suffix> directory, or HR/STRU file.
function _resolve_abacus_paths(
    path::AbstractString;
    stru_file::Union{Nothing, AbstractString} = nothing,
    hr_file::Union{Nothing, AbstractString} = nothing,
    hr_spin1_file::Union{Nothing, AbstractString} = nothing,
    sr_file::Union{Nothing, AbstractString} = nothing,
    rr_file::Union{Nothing, AbstractString} = nothing,
    include_rr::Bool = true,
)
    target = _abacus_realpath(path, "localized CSR input path"; allow_dir = true)
    resolved_hr = hr_file === nothing ? nothing : _abacus_realpath(hr_file, "HR CSR file")
    out_dir = ""
    case_dir = ""
    if isfile(target)
        base = basename(target)
        if base == "STRU"
            stru_file = something(stru_file, target)
            if resolved_hr !== nothing
                out_dir = dirname(resolved_hr)
                case_dir = _infer_abacus_hr_case_dir(out_dir)
            else
                case_dir = dirname(target)
                if isfile(joinpath(case_dir, "data-HR-sparse_SPIN0.csr"))
                    out_dir = case_dir
                else
                    out_candidates = sort!(
                        filter(
                            d -> isdir(d) && isfile(joinpath(d, "data-HR-sparse_SPIN0.csr")),
                            [
                                joinpath(case_dir, e) for
                                e in readdir(case_dir) if startswith(e, "OUT.")
                            ],
                        ),
                    )
                    length(out_candidates) == 1 || throw(
                        ArgumentError(
                            "could not uniquely locate OUT.*/data-HR-sparse_SPIN0.csr next to STRU $(target); pass hr_file or OUT.* directory explicitly",
                        ),
                    )
                    out_dir = only(out_candidates)
                end
            end
        elseif startswith(base, "data-SR-sparse") ||
               startswith(base, "data-rR-sparse") ||
               startswith(base, "data-HR-sparse_SPIN1")
            throw(
                ArgumentError(
                    "primary CSR file path must be data-HR-sparse_SPIN0.csr or STRU (or pass the case/OUT.* directory); got $(base)",
                ),
            )
        else
            if resolved_hr !== nothing && !Base.Filesystem.samefile(target, resolved_hr)
                throw(
                    ArgumentError(
                        "conflicting primary HR file $(target) and explicit hr_file $(resolved_hr)",
                    ),
                )
            end
            resolved_hr = target
            out_dir = dirname(resolved_hr)
            case_dir = _infer_abacus_hr_case_dir(out_dir)
        end
    else
        dir_hr = joinpath(target, "data-HR-sparse_SPIN0.csr")
        if resolved_hr !== nothing
            # Explicit hr_file binds both its companion OUT dir and owning case dir; forbid cross-case mixing.
            if isfile(dir_hr) && !Base.Filesystem.samefile(dir_hr, resolved_hr)
                throw(
                    ArgumentError(
                        "directory $(target) contains a different data-HR-sparse_SPIN0.csr than explicit hr_file $(resolved_hr)",
                    ),
                )
            end
            out_dir = dirname(resolved_hr)
            hr_case_dir = _infer_abacus_hr_case_dir(out_dir)
            if !(
                Base.Filesystem.samefile(target, out_dir) ||
                Base.Filesystem.samefile(target, hr_case_dir)
            )
                throw(
                    ArgumentError(
                        "directory $(target) does not belong to explicit hr_file case $(hr_case_dir); pass the matching case directory or pass hr_file directly with explicit companion files",
                    ),
                )
            end
            case_dir = hr_case_dir
        elseif isfile(dir_hr)
            out_dir = target
            case_dir = _infer_abacus_hr_case_dir(out_dir)
        else
            out_candidates = sort!(
                filter(
                    d -> isdir(d) && isfile(joinpath(d, "data-HR-sparse_SPIN0.csr")),
                    [joinpath(target, e) for e in readdir(target) if startswith(e, "OUT.")],
                ),
            )
            length(out_candidates) == 1 || throw(
                ArgumentError(
                    "directory $(target) must contain data-HR-sparse_SPIN0.csr or a unique OUT.*/ directory containing it",
                ),
            )
            out_dir = only(out_candidates)
            case_dir = target
        end
    end

    resolved_hr =
        resolved_hr === nothing ?
        _abacus_realpath(joinpath(out_dir, "data-HR-sparse_SPIN0.csr"), "HR CSR file") : resolved_hr
    resolved_sr =
        sr_file === nothing ?
        _abacus_realpath(joinpath(out_dir, "data-SR-sparse_SPIN0.csr"), "SR CSR file") :
        _abacus_realpath(sr_file, "SR CSR file")

    auto_hr1 = joinpath(out_dir, "data-HR-sparse_SPIN1.csr")
    resolved_hr1 = if hr_spin1_file !== nothing
        _abacus_realpath(hr_spin1_file, "SPIN1 HR CSR file")
    else
        isfile(auto_hr1) ? realpath(auto_hr1) : nothing
    end

    auto_rr = joinpath(out_dir, "data-rR-sparse.csr")
    resolved_rr = if !include_rr
        nothing
    elseif rr_file !== nothing
        _abacus_realpath(rr_file, "rR CSR file")
    else
        isfile(auto_rr) ? realpath(auto_rr) : nothing
    end

    resolved_stru = if stru_file !== nothing
        _abacus_realpath(stru_file, "STRU file")
    elseif isfile(joinpath(case_dir, "STRU"))
        realpath(joinpath(case_dir, "STRU"))
    elseif isfile(joinpath(out_dir, "STRU"))
        realpath(joinpath(out_dir, "STRU"))
    else
        throw(
            ArgumentError(
                "could not locate STRU in $(case_dir) or $(out_dir); pass stru_file explicitly",
            ),
        )
    end

    # Collect ALL applicable INPUT files (case_dir/INPUT and out_dir/INPUT, deduplicated) so
    # conflicting declarations across multiple INPUT files cannot be silently ignored.
    input_files = String[]
    for cand_dir in (case_dir, out_dir)
        cand_in = joinpath(cand_dir, "INPUT")
        if isfile(cand_in)
            rp = realpath(cand_in)
            any(
                existing -> existing == rp || Base.Filesystem.samefile(existing, rp),
                input_files,
            ) || push!(input_files, rp)
        end
    end
    resolved_input = isempty(input_files) ? nothing : first(input_files)

    role_pairs = Tuple{String, String}[
        ("hr_spin0", resolved_hr),
        ("sr", resolved_sr),
        ("stru", resolved_stru),
    ]
    resolved_hr1 === nothing || push!(role_pairs, ("hr_spin1", resolved_hr1))
    resolved_rr === nothing || push!(role_pairs, ("rr", resolved_rr))
    for (idx, inp_path) in enumerate(input_files)
        push!(role_pairs, (idx == 1 ? "input" : "input_$(idx)", inp_path))
    end
    _validate_abacus_distinct_roles(role_pairs)

    return (
        case_dir = case_dir,
        out_dir = out_dir,
        hr_file = resolved_hr,
        hr_spin1_file = resolved_hr1,
        sr_file = resolved_sr,
        rr_file = resolved_rr,
        stru_file = resolved_stru,
        input_file = resolved_input,
        input_files = input_files,
    )
end

# Merge declarations from all applicable INPUT files and fail fast on any nspin or orbital_dir conflict.
function _read_abacus_merged_inputs(
    input_files::Vector{String},
    case_dir::AbstractString;
    max_file_bytes::Integer = 1024 * 1024,
)
    merged_nspin = nothing
    merged_nspin_src = nothing
    merged_orb_dir = nothing
    merged_orb_src = nothing
    for inp_path in input_files
        cur = _read_abacus_input_file(inp_path; max_file_bytes = max_file_bytes)
        if cur.nspin !== nothing
            if merged_nspin !== nothing && merged_nspin != cur.nspin
                throw(
                    ArgumentError(
                        "conflicting nspin declarations across INPUT files: $(merged_nspin_src) (nspin=$(merged_nspin)) vs $(inp_path) (nspin=$(cur.nspin))",
                    ),
                )
            end
            merged_nspin = cur.nspin
            merged_nspin_src = inp_path
        end
        if cur.orbital_dir !== nothing
            if merged_orb_dir !== nothing
                b1 = isabspath(merged_orb_dir) ? merged_orb_dir : joinpath(case_dir, merged_orb_dir)
                b2 =
                    isabspath(cur.orbital_dir) ? cur.orbital_dir :
                    joinpath(case_dir, cur.orbital_dir)
                same_dir = if isdir(b1) && isdir(b2)
                    Base.Filesystem.samefile(b1, b2)
                else
                    rstrip(normpath(b1), '/') == rstrip(normpath(b2), '/')
                end
                same_dir || throw(
                    ArgumentError(
                        "conflicting orbital_dir declarations across INPUT files: $(merged_orb_src) ($(merged_orb_dir)) vs $(inp_path) ($(cur.orbital_dir))",
                    ),
                )
            else
                merged_orb_dir = cur.orbital_dir
                merged_orb_src = inp_path
            end
        end
    end
    return (orbital_dir = merged_orb_dir, nspin = merged_nspin)
end

# Read-only metadata probe for localized CSR inputs (captures pre-read states before opening any file).
function _probe_abacus_localized_metadata(
    path::AbstractString;
    stru_file::Union{Nothing, AbstractString} = nothing,
    hr_file::Union{Nothing, AbstractString} = nothing,
    hr_spin1_file::Union{Nothing, AbstractString} = nothing,
    sr_file::Union{Nothing, AbstractString} = nothing,
    rr_file::Union{Nothing, AbstractString} = nothing,
    orbital_files::Union{Nothing, AbstractVector{<:AbstractString}} = nothing,
    nspin::Union{Nothing, Int} = nothing,
    unit_convention::Symbol = :abacus_native,
    max_file_bytes::Integer = 128 * 2^20,
    include_rr::Bool = true,
)
    max_file_bytes > 0 || throw(ArgumentError("import limits must be positive"))
    units = localized_unit_factors(unit_convention)
    paths = _resolve_abacus_paths(
        path;
        stru_file = stru_file,
        hr_file = hr_file,
        hr_spin1_file = hr_spin1_file,
        sr_file = sr_file,
        rr_file = rr_file,
        include_rr = include_rr,
    )

    # Capture file states BEFORE opening any file for reading.
    pre_states = Dict{String, Any}()
    _abacus_capture_state!(pre_states, "hr_spin0", paths.hr_file)
    _abacus_capture_state!(pre_states, "sr", paths.sr_file)
    _abacus_capture_state!(pre_states, "stru", paths.stru_file)
    paths.hr_spin1_file === nothing ||
        _abacus_capture_state!(pre_states, "hr_spin1", paths.hr_spin1_file)
    paths.rr_file === nothing || _abacus_capture_state!(pre_states, "rr", paths.rr_file)
    for (idx, inp_path) in enumerate(paths.input_files)
        _abacus_capture_state!(pre_states, idx == 1 ? "input" : "input_$(idx)", inp_path)
    end

    hr_hdr = _probe_abacus_csr_file_header(
        paths.hr_file;
        expected_role = "H",
        check_complexity = true,
        max_file_bytes = max_file_bytes,
    )
    sr_hdr = _probe_abacus_csr_file_header(
        paths.sr_file;
        expected_role = "S",
        check_complexity = false,
        max_file_bytes = max_file_bytes,
    )
    hr_hdr.dim == sr_hdr.dim ||
        throw(DimensionMismatch("HR dimension ($(hr_hdr.dim)) != SR dimension ($(sr_hdr.dim))"))
    hr_hdr.step == sr_hdr.step || throw(
        ArgumentError("CSR STEP mismatch between HR ($(hr_hdr.step)) and SR ($(sr_hdr.step))"),
    )
    hr1_hdr = if paths.hr_spin1_file !== nothing
        h1 = _probe_abacus_csr_file_header(
            paths.hr_spin1_file;
            expected_role = "H",
            check_complexity = true,
            max_file_bytes = max_file_bytes,
        )
        h1.dim == hr_hdr.dim || throw(
            DimensionMismatch("HR SPIN1 dimension ($(h1.dim)) != SPIN0 dimension ($(hr_hdr.dim))"),
        )
        h1.step == hr_hdr.step || throw(
            ArgumentError(
                "CSR STEP mismatch between HR SPIN0 ($(hr_hdr.step)) and SPIN1 ($(h1.step))",
            ),
        )
        h1.is_complex === true &&
            throw(ArgumentError("HR SPIN1 CSR must be real-valued for collinear nspin=2"))
        h1
    else
        nothing
    end
    rr_hdr = if paths.rr_file !== nothing
        rh = _probe_abacus_csr_file_header(
            paths.rr_file;
            expected_role = "r",
            check_complexity = false,
            max_file_bytes = max_file_bytes,
        )
        rh.dim == hr_hdr.dim ||
            throw(DimensionMismatch("rR dimension ($(rh.dim)) != HR dimension ($(hr_hdr.dim))"))
        rh.step == hr_hdr.step || throw(
            ArgumentError("CSR STEP mismatch between HR ($(hr_hdr.step)) and rR ($(rh.step))"),
        )
        rh
    else
        nothing
    end

    input_meta = _read_abacus_merged_inputs(
        paths.input_files,
        paths.case_dir;
        max_file_bytes = min(max_file_bytes, 1024 * 1024),
    )
    stru = _read_abacus_stru(
        paths.stru_file;
        bohr_to_angstrom = units.length_to_angstrom,
        max_file_bytes = min(max_file_bytes, 16 * 2^20),
    )

    inferred_nspin = if hr_hdr.is_complex === true
        paths.hr_spin1_file === nothing || throw(
            ArgumentError(
                "SPIN0 HR is complex (nspin=4) but SPIN1 HR file was also found/supplied",
            ),
        )
        4
    elseif paths.hr_spin1_file !== nothing
        2
    else
        1
    end

    if input_meta.nspin !== nothing
        if nspin !== nothing && nspin != input_meta.nspin
            throw(
                ArgumentError(
                    "declared nspin=$(nspin) conflicts with INPUT nspin=$(input_meta.nspin)",
                ),
            )
        end
        if input_meta.nspin == 2 && paths.hr_spin1_file === nothing
            throw(
                ArgumentError(
                    "INPUT declares nspin=2 but data-HR-sparse_SPIN1.csr is missing; refusing to downgrade to spinless nspin=1",
                ),
            )
        elseif input_meta.nspin == 4 && hr_hdr.is_complex === false
            throw(
                ArgumentError(
                    "INPUT declares nspin=4 but data-HR-sparse_SPIN0.csr contains real-only entries",
                ),
            )
        elseif input_meta.nspin == 1 &&
               (hr_hdr.is_complex === true || paths.hr_spin1_file !== nothing)
            throw(
                ArgumentError(
                    "INPUT declares nspin=1 which conflicts with spinful CSR files (detected nspin=$(inferred_nspin))",
                ),
            )
        end
    end

    resolved_nspin =
        nspin === nothing ? (input_meta.nspin === nothing ? inferred_nspin : input_meta.nspin) :
        nspin
    resolved_nspin in (1, 2, 4) ||
        throw(ArgumentError("nspin must be 1, 2, or 4; got $(resolved_nspin)"))
    if resolved_nspin == 1 && (hr_hdr.is_complex === true || paths.hr_spin1_file !== nothing)
        throw(
            ArgumentError(
                "declared nspin=1 conflicts with CSR files (detected nspin=$(inferred_nspin))",
            ),
        )
    elseif resolved_nspin == 2
        hr_hdr.is_complex === true &&
            throw(ArgumentError("declared nspin=2 conflicts with complex spinor HR CSR"))
        paths.hr_spin1_file === nothing &&
            throw(ArgumentError("nspin=2 requires data-HR-sparse_SPIN1.csr"))
    elseif resolved_nspin == 4
        paths.hr_spin1_file === nothing ||
            throw(ArgumentError("nspin=4 must not supply data-HR-sparse_SPIN1.csr"))
        iseven(hr_hdr.dim) ||
            throw(ArgumentError("nspin=4 spinor dimension must be even; got $(hr_hdr.dim)"))
        hr_hdr.is_complex === false &&
            throw(ArgumentError("declared nspin=4 conflicts with real-only HR CSR entries"))
    end

    n_spatial = resolved_nspin == 4 ? (hr_hdr.dim ÷ 2) : hr_hdr.dim
    resolved_orb_files = String[]
    discovered_orb_files = String[]
    if orbital_files !== nothing
        length(orbital_files) == length(stru.species) || throw(
            ArgumentError(
                "orbital_files count ($(length(orbital_files))) must match species count ($(length(stru.species)))",
            ),
        )
        for (idx, raw_orb) in enumerate(orbital_files)
            rp = _abacus_realpath(raw_orb, "orbital_files[$(idx)]")
            push!(resolved_orb_files, rp)
            any(
                existing -> existing == rp || Base.Filesystem.samefile(existing, rp),
                discovered_orb_files,
            ) || push!(discovered_orb_files, rp)
        end
    else
        stru_dir = dirname(paths.stru_file)
        candidates = [
            _resolve_abacus_orb_file(entry, stru_dir, paths.case_dir, input_meta.orbital_dir)
            for entry in stru.orbital_file_entries
        ]
        # Track every discovered .orb file regardless of completeness so template anti-overwrite
        # unconditionally protects existing partial basis files.
        for p in candidates
            p === nothing && continue
            any(
                existing -> existing == p || Base.Filesystem.samefile(existing, p),
                discovered_orb_files,
            ) || push!(discovered_orb_files, p)
        end
        if !isempty(candidates) && all(!isnothing, candidates)
            resolved_orb_files = String[something(p) for p in candidates]
        end
    end

    orb_shells = nothing
    orbital_counts = nothing
    if !isempty(resolved_orb_files)
        # Reject any orbital file aliasing a CSR, STRU, or INPUT file.
        non_orb = filter(
            !isnothing,
            Any[
                paths.hr_file,
                paths.hr_spin1_file,
                paths.sr_file,
                paths.rr_file,
                paths.stru_file,
                paths.input_files...,
            ],
        )
        for of in resolved_orb_files, other in non_orb
            if of == other || Base.Filesystem.samefile(of, other)
                throw(
                    ArgumentError(
                        "orbital file $(of) must not alias another CSR/STRU/INPUT source file",
                    ),
                )
            end
        end
        for (idx, of) in enumerate(resolved_orb_files)
            filesize(of) <= max_file_bytes ||
                throw(ArgumentError("orbital file exceeds declared file budget: $(of)"))
            _abacus_capture_state!(pre_states, "orb_$(idx)", of)
        end
        species_orbs =
            [_read_abacus_orb_shells(p; max_orbitals = n_spatial) for p in resolved_orb_files]
        _validate_abacus_orb_species(stru.species, species_orbs)
        orb_shells = [species_orbs[sp_idx].shell_ls for sp_idx in stru.atom_species_index]
        orbital_counts = [species_orbs[sp_idx].num_orbitals for sp_idx in stru.atom_species_index]
    end

    n_full = resolved_nspin == 1 ? n_spatial : 2 * n_spatial
    spin_rep = resolved_nspin == 1 ? :spinless : resolved_nspin == 2 ? :collinear : :spinor
    return (
        case_dir = paths.case_dir,
        out_dir = paths.out_dir,
        hr_file = paths.hr_file,
        hr_spin1_file = paths.hr_spin1_file,
        sr_file = paths.sr_file,
        rr_file = paths.rr_file,
        stru_file = paths.stru_file,
        input_file = paths.input_file,
        input_files = paths.input_files,
        orbital_files = resolved_orb_files,
        discovered_orbital_files = discovered_orb_files,
        orbital_files_available = orb_shells !== nothing,
        atom_shell_ls = orb_shells,
        orbital_counts = orbital_counts,
        nspin = resolved_nspin,
        spin_representation = spin_rep,
        has_position_r = paths.rr_file !== nothing,
        dim_csr = hr_hdr.dim,
        num_spatial_orbitals = n_spatial,
        num_orbitals = n_full,
        num_r_vectors = hr_hdr.num_r,
        atom_count = length(stru.atom_labels),
        atom_labels = stru.atom_labels,
        lattice_angstrom = stru.lattice_bohr .* units.length_to_angstrom,
        stru = stru,
        csr_headers = (hr0 = hr_hdr, hr1 = hr1_hdr, sr = sr_hdr, rr = rr_hdr),
        pre_states = pre_states,
    )
end

"""
Read an ABACUS LCAO sparse-CSR real-space model (`nspin = 1, 2, or 4`) into a
`NonorthogonalLocalizedInput` through the unified pure-stdlib NAO normalization layer.

Accepts a case directory containing `STRU` and `OUT.<suffix>/`, an `OUT.<suffix>/` directory,
or a direct path to `data-HR-sparse_SPIN0.csr` or `STRU`. Reads `data-HR-sparse_SPIN0.csr`
(plus `data-HR-sparse_SPIN1.csr` for `nspin = 2`), `data-SR-sparse_SPIN0.csr`, optional
`data-rR-sparse.csr`, `STRU`, and `.orb` shell headers with role/STEP cross-validation,
joint peak-memory budgeting, and pre/post-read source-state verification.

Physical units convert explicitly from Rydberg (`HR`) and Bohr (`rR`, `STRU` lattice/atoms)
to eV and Angstrom via `unit_convention` (`:abacus_native` = `13.605698 eV/Ry`,
`0.5291770 A/Bohr`; `:codata_2018_ry_bohr` = CODATA 2018 values).
Real spherical harmonics default to `orbital_order = :canonical_real_sh`, applying the
verified `(-1)^|m|` Condon-Shortley phase transform per shell when `.orb` headers are
available (or pass `orbital_order = :abacus_native` to preserve raw orbital signs).
When `data-rR-sparse.csr` is absent or `operator_scope = :hamiltonian_overlap` is declared,
`position_r` is `nothing`, admitting `Band` (`KPath`) while rejecting optical/geometric
responses fail-fast.
"""
function read_abacus_localized_input(
    path::AbstractString;
    stru_file::Union{Nothing, AbstractString} = nothing,
    hr_file::Union{Nothing, AbstractString} = nothing,
    hr_spin1_file::Union{Nothing, AbstractString} = nothing,
    sr_file::Union{Nothing, AbstractString} = nothing,
    rr_file::Union{Nothing, AbstractString} = nothing,
    orbital_files::Union{Nothing, AbstractVector{<:AbstractString}} = nothing,
    nspin::Union{Nothing, Int} = nothing,
    magnetic_state::Union{Nothing, Symbol} = nothing,
    spin_orbit_coupling::Union{Nothing, Bool} = nothing,
    operator_scope::Union{Nothing, Symbol} = nothing,
    orbital_order::Symbol = :canonical_real_sh,
    unit_convention::Symbol = :abacus_native,
    metric_relative_floor::Real = 1e-10,
    representation_tolerance::Real = 1e-8,
    hamiltonian_representation_tolerance_ev::Real = representation_tolerance,
    overlap_representation_tolerance::Real = representation_tolerance,
    position_translation_tolerance_angstrom::Real = representation_tolerance,
    wannier_center_convention::AbstractString = "Convention_II",
    retain_raw::Bool = true,
    max_file_bytes::Integer = 128 * 2^20,
    max_model_bytes::Integer = 1024 * 2^20,
)
    orbital_order in (:canonical_real_sh, :abacus_native) ||
        throw(ArgumentError("orbital_order must be :canonical_real_sh or :abacus_native"))
    unit_convention in (:abacus_native, :codata_2018_ry_bohr) ||
        throw(ArgumentError("unit_convention must be :abacus_native or :codata_2018_ry_bohr"))
    max_file_bytes > 0 && max_model_bytes > 0 ||
        throw(ArgumentError("import limits must be positive"))
    if operator_scope !== nothing
        operator_scope in (:hamiltonian_overlap, :hamiltonian_overlap_position) ||
            throw(ArgumentError("unsupported imported operator scope"))
        if operator_scope == :hamiltonian_overlap && rr_file !== nothing
            throw(
                ArgumentError(
                    "operator_scope=:hamiltonian_overlap cannot be combined with explicit rr_file",
                ),
            )
        end
    end

    units = localized_unit_factors(unit_convention)
    ry_to_ev = units.energy_to_ev
    bohr_to_angstrom = units.length_to_angstrom
    want_rr = operator_scope != :hamiltonian_overlap

    meta = _probe_abacus_localized_metadata(
        path;
        stru_file = stru_file,
        hr_file = hr_file,
        hr_spin1_file = hr_spin1_file,
        sr_file = sr_file,
        rr_file = want_rr ? rr_file : nothing,
        orbital_files = orbital_files,
        nspin = nspin,
        unit_convention = unit_convention,
        max_file_bytes = max_file_bytes,
        include_rr = want_rr,
    )
    resolved_nspin = meta.nspin
    resolved_scope = if operator_scope === nothing
        meta.has_position_r ? :hamiltonian_overlap_position : :hamiltonian_overlap
    else
        if operator_scope == :hamiltonian_overlap_position && !meta.has_position_r
            throw(
                ArgumentError(
                    "operator_scope=:hamiltonian_overlap_position requires data-rR-sparse.csr, which was not found; pass operator_scope=:hamiltonian_overlap for H/S-only input",
                ),
            )
        end
        operator_scope
    end
    active_rr_file = resolved_scope == :hamiltonian_overlap_position ? meta.rr_file : nothing

    if resolved_nspin == 1
        magnetic = magnetic_state === nothing ? :nonmagnetic : magnetic_state
        soc = spin_orbit_coupling === nothing ? false : spin_orbit_coupling
        magnetic == :nonmagnetic && !soc || throw(
            ArgumentError(
                "nspin=1 (spinless) requires magnetic_state=:nonmagnetic and spin_orbit_coupling=false",
            ),
        )
    else
        magnetic_state !== nothing && spin_orbit_coupling !== nothing || throw(
            ArgumentError(
                "spinful nspin=$(resolved_nspin) input requires explicit magnetic_state and spin_orbit_coupling",
            ),
        )
        magnetic = magnetic_state
        soc = spin_orbit_coupling
        if resolved_nspin == 2 && soc
            throw(ArgumentError("SOC requires nspin=4 spinor format, not collinear nspin=2"))
        end
        if resolved_nspin == 2 && magnetic == :noncollinear
            throw(ArgumentError("noncollinear magnetism requires nspin=4 spinor format"))
        end
    end

    # Joint stage-by-stage peak-memory budget check BEFORE decoding any full CSR payload.
    # Accounts for temporary CSR blocks, live dense input/transform/effective/raw copies,
    # and Core projection work matrices (h_pair, s_pair, and optional r_mid).
    hdrs = meta.csr_headers
    n_spatial = meta.num_spatial_orbitals
    n_full = meta.num_orbitals
    dim_csr = meta.dim_csr
    temp_csr_blocks =
        big(hdrs.hr0.num_r) +
        big(hdrs.sr.num_r) +
        (hdrs.hr1 === nothing ? big(0) : big(hdrs.hr1.num_r)) +
        (hdrs.rr === nothing ? big(0) : big(3) * hdrs.rr.num_r)
    temp_csr_bytes = temp_csr_blocks * dim_csr * dim_csr * sizeof(ComplexF64)
    nr_upper = max(
        hdrs.hr0.num_r,
        hdrs.sr.num_r,
        hdrs.hr1 === nothing ? 0 : hdrs.hr1.num_r,
        hdrs.rr === nothing ? 0 : hdrs.rr.num_r,
    )
    ops_per_r = active_rr_file === nothing ? 2 : 5
    transform_extra = (orbital_order == :canonical_real_sh && meta.orbital_files_available) ? 1 : 0
    # Peak live dense copies: assembled input + optional transformed copy + effective + optional raw copy.
    live_dense_copies = (retain_raw ? 3 : 2) + transform_extra
    proj_work_bytes =
        big(n_full) * n_full * (active_rr_file === nothing ? 2 : 3) * sizeof(ComplexF64)
    dense_bytes =
        big(n_full) * n_full * nr_upper * ops_per_r * live_dense_copies * sizeof(ComplexF64)
    temp_csr_bytes + dense_bytes + proj_work_bytes <= max_model_bytes ||
        throw(ArgumentError("localized CSR import exceeds declared model budget"))

    observed_files = Tuple{String, String}[
        ("hr_spin0", meta.hr_file),
        ("sr", meta.sr_file),
        ("stru", meta.stru_file),
    ]
    meta.hr_spin1_file === nothing || push!(observed_files, ("hr_spin1", meta.hr_spin1_file))
    active_rr_file === nothing || push!(observed_files, ("rr", active_rr_file))
    for (idx, inp_path) in enumerate(meta.input_files)
        push!(observed_files, (idx == 1 ? "input" : "input_$(idx)", inp_path))
    end
    if meta.orbital_files_available
        for (idx, of) in enumerate(meta.orbital_files)
            push!(observed_files, ("orb_$(idx)", of))
        end
    end
    file_states = meta.pre_states

    expect_hr_cplx = resolved_nspin == 4
    expect_sr_cplx = resolved_nspin == 4 ? nothing : false
    hr0 = _read_abacus_hs_csr(
        meta.hr_file;
        expected_role = "H",
        max_file_bytes = max_file_bytes,
        max_model_bytes = max_model_bytes,
        expect_complex = expect_hr_cplx,
    )
    sr = _read_abacus_hs_csr(
        meta.sr_file;
        expected_role = "S",
        max_file_bytes = max_file_bytes,
        max_model_bytes = max_model_bytes,
        expect_complex = expect_sr_cplx,
    )
    hr0.dim == sr.dim ||
        throw(DimensionMismatch("HR dimension ($(hr0.dim)) != SR dimension ($(sr.dim))"))
    hr0.step == sr.step ||
        throw(ArgumentError("CSR STEP mismatch between HR ($(hr0.step)) and SR ($(sr.step))"))
    hr1 = if resolved_nspin == 2
        parsed = _read_abacus_hs_csr(
            meta.hr_spin1_file;
            expected_role = "H",
            max_file_bytes = max_file_bytes,
            max_model_bytes = max_model_bytes,
            expect_complex = false,
        )
        parsed.dim == hr0.dim || throw(
            DimensionMismatch("HR SPIN1 dimension ($(parsed.dim)) != SPIN0 dimension ($(hr0.dim))"),
        )
        parsed.step == hr0.step || throw(
            ArgumentError(
                "CSR STEP mismatch between HR SPIN0 ($(hr0.step)) and SPIN1 ($(parsed.step))",
            ),
        )
        parsed
    else
        nothing
    end
    rr = if active_rr_file !== nothing
        parsed = _read_abacus_rr_csr(
            active_rr_file;
            max_file_bytes = max_file_bytes,
            max_model_bytes = max_model_bytes,
        )
        parsed.dim == hr0.dim || throw(
            DimensionMismatch("rR dimension ($(parsed.dim)) != HR dimension ($(hr0.dim))"),
        )
        parsed.step == hr0.step || throw(
            ArgumentError("CSR STEP mismatch between HR ($(hr0.step)) and rR ($(parsed.step))"),
        )
        parsed
    else
        nothing
    end

    # Build canonical sorted union of active R vectors across HR/SR/rR and enforce R/-R closure.
    r_set = Set{NTuple{3, Int}}(keys(hr0.blocks))
    union!(r_set, keys(sr.blocks))
    hr1 === nothing || union!(r_set, keys(hr1.blocks))
    rr === nothing || union!(r_set, keys(rr.blocks))
    r_list = sort!(collect(r_set))
    nr = length(r_list)
    r_vectors = Matrix{Int}(undef, 3, nr)
    for (idx, R) in enumerate(r_list)
        r_vectors[1, idx] = R[1]
        r_vectors[2, idx] = R[2]
        r_vectors[3, idx] = R[3]
    end
    _localized_validate_r_partners(r_vectors; label = "CSR")

    # Re-verify actual union-R budget (including projection work matrices) before dense allocation.
    actual_dense_bytes =
        big(n_full) * n_full * nr * ops_per_r * live_dense_copies * sizeof(ComplexF64)
    temp_csr_bytes + actual_dense_bytes + proj_work_bytes <= max_model_bytes ||
        throw(ArgumentError("localized CSR dense arrays exceed declared model budget"))

    spin_ordering = resolved_nspin == 1 ? :scalar : resolved_nspin == 2 ? :blocked : :interleaved

    orbital_transform = nothing
    centers = nothing
    if meta.orbital_files_available
        sum(meta.orbital_counts) == n_spatial || throw(
            DimensionMismatch(
                "sum of .orb spatial orbitals ($(sum(meta.orbital_counts))) != CSR spatial dimension ($(n_spatial))",
            ),
        )
        spatial_centers = Matrix{Float64}(undef, 3, n_spatial)
        offset = 0
        for a in eachindex(meta.orbital_counts)
            cnt = meta.orbital_counts[a]
            pos_A = meta.stru.atom_positions_bohr[:, a] .* bohr_to_angstrom
            for j in 1:cnt
                spatial_centers[:, offset + j] = pos_A
            end
            offset += cnt
        end
        if spin_ordering == :scalar
            centers = spatial_centers
        elseif spin_ordering == :blocked
            centers = hcat(spatial_centers, spatial_centers)
        else # :interleaved
            centers = Matrix{Float64}(undef, 3, n_full)
            for i in 1:n_spatial
                centers[:, 2 * i - 1] = spatial_centers[:, i]
                centers[:, 2 * i] = spatial_centers[:, i]
            end
        end
        if orbital_order == :canonical_real_sh
            orbital_transform = build_localized_orbital_transform(
                :abacus_real_sh,
                meta.atom_shell_ls;
                spin_ordering = spin_ordering,
            )
        end
    elseif orbital_order == :canonical_real_sh
        throw(
            ArgumentError(
                "orbital_order=:canonical_real_sh requires readable .orb shell metadata (from STRU NUMERICAL_ORBITAL or orbital_files); pass orbital_order=:abacus_native when .orb files are unavailable",
            ),
        )
    end

    hamiltonian_ev = zeros(ComplexF64, n_full, n_full, nr)
    overlap_r = zeros(ComplexF64, n_full, n_full, nr)
    position_angstrom = rr === nothing ? nothing : zeros(ComplexF64, n_full, n_full, 3, nr)
    for (idx, R) in enumerate(r_list)
        h0_blk = get(hr0.blocks, R, nothing)
        s_blk = get(sr.blocks, R, nothing)
        r_blk = rr === nothing ? nothing : get(rr.blocks, R, nothing)
        if resolved_nspin == 1 || resolved_nspin == 4
            h0_blk === nothing || (hamiltonian_ev[:, :, idx] .= h0_blk .* ry_to_ev)
            s_blk === nothing || (overlap_r[:, :, idx] .= s_blk)
            if r_blk !== nothing
                position_angstrom[:, :, :, idx] .= r_blk .* bohr_to_angstrom
            end
        else # resolved_nspin == 2 (:blocked: up in 1:n, down in (n+1):2n)
            h1_blk = get(hr1.blocks, R, nothing)
            h0_blk === nothing ||
                (hamiltonian_ev[1:n_spatial, 1:n_spatial, idx] .= h0_blk .* ry_to_ev)
            h1_blk === nothing || (
                hamiltonian_ev[(n_spatial + 1):n_full, (n_spatial + 1):n_full, idx] .=
                    h1_blk .* ry_to_ev
            )
            if s_blk !== nothing
                overlap_r[1:n_spatial, 1:n_spatial, idx] .= s_blk
                overlap_r[(n_spatial + 1):n_full, (n_spatial + 1):n_full, idx] .= s_blk
            end
            if r_blk !== nothing
                scaled = r_blk .* bohr_to_angstrom
                position_angstrom[1:n_spatial, 1:n_spatial, :, idx] .= scaled
                position_angstrom[(n_spatial + 1):n_full, (n_spatial + 1):n_full, :, idx] .= scaled
            end
        end
    end

    aux_sources =
        Dict{String, String}(tag => fp for (tag, fp) in observed_files if tag != "hr_spin0")
    aux_identities = Dict{String, Any}(
        tag => scientific_file_identity(file_states[tag]) for
        (tag, _) in observed_files if tag != "hr_spin0"
    )
    input = normalize_localized_nao_input(;
        lattice_angstrom = meta.lattice_angstrom,
        r_vectors = r_vectors,
        hamiltonian_ev = hamiltonian_ev,
        overlap_r = overlap_r,
        position_angstrom = position_angstrom,
        operator_scope = resolved_scope,
        orbital_centers_cartesian = centers,
        orbital_transform = orbital_transform,
        spin_representation = meta.spin_representation,
        magnetic_state = magnetic,
        spin_orbit_coupling = soc,
        spin_ordering = spin_ordering,
        metric_relative_floor = metric_relative_floor,
        representation_tolerance = representation_tolerance,
        hamiltonian_representation_tolerance_ev = hamiltonian_representation_tolerance_ev,
        overlap_representation_tolerance = overlap_representation_tolerance,
        position_translation_tolerance_angstrom = position_translation_tolerance_angstrom,
        wannier_center_convention = wannier_center_convention,
        retain_raw = retain_raw,
        source_file = meta.hr_file,
        label = "CSR",
        provenance_builder = (model, raw_position_defect) -> (
            format = "abacus_csr",
            csr_step = hr0.step,
            nspin = resolved_nspin,
            unit_convention = unit_convention,
            rydberg_to_ev = ry_to_ev,
            bohr_to_angstrom = bohr_to_angstrom,
            spin_mode = meta.spin_representation,
            magnetic_state = magnetic,
            spin_orbit_coupling = soc,
            spin_ordering = model.spin_ordering,
            explicit_state_multiplicity = 1,
            spatial_orbital_count = n_spatial,
            wannier_center_convention = String(wannier_center_convention),
            orbital_order = orbital_order,
            abacus_real_sh_sign_transform_applied = orbital_transform !== nothing,
            atom_labels = meta.atom_labels,
            orbital_counts = meta.orbital_counts,
            fractional_atom_positions = meta.stru.fractional_positions,
            coordinate_mode = meta.stru.coordinate_mode,
            admitted_operators = resolved_scope == :hamiltonian_overlap_position ?
                                 (:hamiltonian, :overlap, :position) :
                                 (:hamiltonian, :overlap),
            raw_position_translation_defect_angstrom = raw_position_defect,
            position_operator_admitted = resolved_scope == :hamiltonian_overlap_position,
            hamiltonian_partner_norm = :absolute_frobenius_ev,
            overlap_partner_norm = :absolute_frobenius_dimensionless,
            position_translation_norm = :absolute_max_entry_angstrom,
            hamiltonian_representation_tolerance_ev = model.hamiltonian_representation_tolerance_ev,
            overlap_representation_tolerance = model.overlap_representation_tolerance,
            position_translation_tolerance_angstrom = model.position_translation_tolerance_angstrom,
            source_provenance_schema = "wanniernlqg.native-source-lifetime/2",
            file_identity = scientific_file_identity(file_states["hr_spin0"]),
            auxiliary_source_files = aux_sources,
            auxiliary_file_identities = aux_identities,
        ),
    )
    # Post-import TOCTOU verification on every source file read across probe and decode phases.
    for (tag, fp) in observed_files
        isequal(scientific_file_state(fp), file_states[tag]) ||
            throw(ArgumentError("LOCALIZED_INPUT_CHANGED_DURING_IMPORT: $(tag)"))
    end
    return input
end
