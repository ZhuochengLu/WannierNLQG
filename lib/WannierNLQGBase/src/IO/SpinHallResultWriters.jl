# Pure-stdlib writer and independent lossless reader for spin Hall conductivity outputs.

"""Schema version string recorded in spin Hall conductivity output tables."""
const SPIN_HALL_RESULT_SCHEMA_VERSION = "wanniernlqg.spin-hall-conductivity/1.0"

# Format a 3-index tensor component (alpha, beta, gamma) as its Cartesian label.
function _spin_hall_component_label(component::NTuple{3, Int})
    component[1] in 1:3 && component[2] in 1:3 && component[3] in 1:3 ||
        throw(ArgumentError("SPIN_HALL_RESULT_COMPONENT_OUT_OF_BOUNDS: $(component)"))
    axes = ("x", "y", "z")
    return axes[component[1]] * axes[component[2]] * axes[component[3]]
end

# Parse a 3-letter Cartesian label back to a 1-based 3-tuple of axis integers.
function _spin_hall_parse_component_label(label::AbstractString)
    length(label) == 3 || throw(ArgumentError("invalid spin Hall component label $(repr(label))"))
    map_axis(ch) =
        ch == 'x' ? 1 :
        ch == 'y' ? 2 :
        ch == 'z' ? 3 : throw(ArgumentError("invalid Cartesian axis $(repr(ch)) in $(repr(label))"))
    return (map_axis(label[1]), map_axis(label[2]), map_axis(label[3]))
end

# Return the canonical SI unit string for a given spin Hall scope and spatial dimension.
function _spin_hall_expected_units(scope::Symbol, spatial_dimension::Int)
    if scope == :k_slice
        return "(hbar/2e) S*m^2"
    elseif scope == :bz_integral
        spatial_dimension == 3 && return "(hbar/2e) S/m"
        spatial_dimension == 2 && return "(hbar/2e) S"
        spatial_dimension == 1 && return "(hbar/2e) S*m"
    end
    throw(
        ArgumentError(
            "SPIN_HALL_RESULT_DIMENSION_INVALID: unsupported scope=$(scope), spatial_dimension=$(spatial_dimension)",
        ),
    )
end

# Parse a comma-separated 3-tuple header like "1,2,3".
function _spin_hall_parse_component_indices(raw::AbstractString)
    parts = split(strip(raw), ',')
    length(parts) == 3 ||
        throw(ArgumentError("SPIN_HALL_RESULT_COMPONENT_INDICES_INVALID: $(repr(raw))"))
    a = tryparse(Int, strip(parts[1]))
    b = tryparse(Int, strip(parts[2]))
    c = tryparse(Int, strip(parts[3]))
    (a !== nothing && b !== nothing && c !== nothing) ||
        throw(ArgumentError("SPIN_HALL_RESULT_COMPONENT_INDICES_INVALID: $(repr(raw))"))
    return (a, b, c)
end

# Canonical task filenames bind both the observable and the sampling scope.
const SPIN_HALL_TABLE_NAMES = (
    "spin_hall_conductivity.dat",
    "spin_hall_conductivity_kslice.dat",
    "ac_spin_hall_conductivity.dat",
    "ac_spin_hall_conductivity_kslice.dat",
)

# Shared contract validator invoked by both write_spin_hall_result_table and read_spin_hall_result.
function _validate_spin_hall_table_contract(
    path::AbstractString,
    headers::AbstractDict{String, String},
    coordinate_labels::AbstractVector{<:AbstractString},
    components::AbstractVector{NTuple{3, Int}},
    coordinates::AbstractMatrix{<:Real},
    nrows::Int,
    units::AbstractString,
)
    get(headers, "schema", SPIN_HALL_RESULT_SCHEMA_VERSION) == SPIN_HALL_RESULT_SCHEMA_VERSION ||
        throw(
            ArgumentError(
                "SPIN_HALL_RESULT_SCHEMA_MISMATCH: expected $(SPIN_HALL_RESULT_SCHEMA_VERSION), got $(repr(get(headers, "schema", "")))",
            ),
        )
    quantity_str = get(headers, "quantity", "")
    quantity_str in ("spin_hall_conductivity", "ac_spin_hall_conductivity") ||
        throw(ArgumentError("SPIN_HALL_RESULT_QUANTITY_MISMATCH: $(repr(quantity_str))"))
    quantity = Symbol(quantity_str)
    dc = quantity == :spin_hall_conductivity
    scope_str = get(headers, "scope", "")
    scope_str in ("bz_integral", "k_slice") ||
        throw(ArgumentError("SPIN_HALL_RESULT_SCOPE_INVALID: $(repr(scope_str))"))
    scope = Symbol(scope_str)
    expected_name = quantity_str * (scope == :k_slice ? "_kslice.dat" : ".dat")
    basename(path) in SPIN_HALL_TABLE_NAMES &&
        basename(path) != expected_name &&
        throw(ArgumentError("SPIN_HALL_RESULT_FILENAME_MISMATCH: expected $expected_name"))
    axis_key = dc ? "mu_eV" : "energy_eV"
    count_axis = dc ? "fermi_energies_count" : "photon_energies_count"
    other_count = dc ? "photon_energies_count" : "fermi_energies_count"
    haskey(headers, other_count) &&
        throw(ArgumentError("SPIN_HALL_RESULT_UNEXPECTED_HEADER: $other_count"))
    if scope == :k_slice
        haskey(headers, dc ? "energy_eV" : "mu_eV") &&
            throw(ArgumentError("SPIN_HALL_RESULT_UNEXPECTED_SLICE_AXIS"))
        tryparse(Int, get(headers, count_axis, "1")) == 1 ||
            throw(ArgumentError("SPIN_HALL_RESULT_SLICE_AXIS_COUNT_INVALID"))
    elseif any(key -> haskey(headers, key), ("mu_eV", "energy_eV", "kpoints_count"))
        throw(ArgumentError("SPIN_HALL_RESULT_UNEXPECTED_SLICE_HEADER"))
    end
    sdim = tryparse(Int, get(headers, "spatial_dimension", ""))
    sdim !== nothing && sdim in 1:3 || throw(
        ArgumentError(
            "SPIN_HALL_RESULT_DIMENSION_INVALID: $(repr(get(headers, "spatial_dimension", "")))",
        ),
    )
    scope == :k_slice &&
        !(sdim in (2, 3)) &&
        throw(ArgumentError("SPIN_HALL_RESULT_KSLICE_DIMENSION_INVALID: $(sdim)"))
    expected_units = _spin_hall_expected_units(scope, sdim)
    String(units) == expected_units || throw(
        ArgumentError(
            "SPIN_HALL_RESULT_UNITS_MISMATCH: expected $(repr(expected_units)) for scope=$(scope_str), spatial_dimension=$(sdim); got $(repr(String(units)))",
        ),
    )
    expected_coords = scope == :k_slice ? ["kx", "ky", "kz"] : [axis_key]
    String.(coordinate_labels) == expected_coords || throw(
        ArgumentError(
            "SPIN_HALL_RESULT_COORDINATE_LABELS_MISMATCH: expected $(expected_coords), got $(String.(coordinate_labels))",
        ),
    )
    nrows > 0 || throw(ArgumentError("SPIN_HALL_RESULT_EMPTY"))
    count_key = scope == :k_slice ? "kpoints_count" : count_axis
    expected_rows = tryparse(Int, get(headers, count_key, ""))
    expected_rows !== nothing && expected_rows > 0 || throw(
        ArgumentError(
            "SPIN_HALL_RESULT_ROW_COUNT_HEADER_INVALID: $(count_key)=$(repr(get(headers, count_key, "")))",
        ),
    )
    nrows == expected_rows || throw(
        ArgumentError(
            "SPIN_HALL_RESULT_ROW_COUNT_MISMATCH: header $(count_key)=$(expected_rows) != actual rows $(nrows)",
        ),
    )
    isempty(components) && throw(ArgumentError("SPIN_HALL_RESULT_COMPONENTS_EMPTY"))
    length(unique(components)) == length(components) ||
        throw(ArgumentError("SPIN_HALL_RESULT_DUPLICATE_COMPONENT"))
    for comp in components
        comp[1] in 1:sdim && comp[2] in 1:sdim && comp[3] in 1:3 ||
            throw(ArgumentError("SPIN_HALL_RESULT_COMPONENT_OUT_OF_BOUNDS: $(comp)"))
    end
    if scope == :bz_integral
        expected_ncomp = 3 * sdim * sdim
        length(components) == expected_ncomp || throw(
            ArgumentError(
                "SPIN_HALL_RESULT_INTEGRAL_COMPONENTS_INCOMPLETE: expected $(expected_ncomp) unique components for spatial_dimension=$(sdim), got $(length(components))",
            ),
        )
        if dc
            validate_fermi_energies(Float64[Float64(coordinates[r, 1]) for r in 1:nrows])
        else
            all(r -> coordinates[r, 1] >= 0.0, 1:nrows) ||
                throw(ArgumentError("SPIN_HALL_RESULT_NEGATIVE_PHOTON_ENERGY"))
        end
    else
        length(components) == 1 || throw(
            ArgumentError(
                "SPIN_HALL_RESULT_KSLICE_COMPONENT_COUNT_INVALID: expected 1 component, got $(length(components))",
            ),
        )
        haskey(headers, "component_indices") ||
            throw(ArgumentError("SPIN_HALL_RESULT_COMPONENT_INDICES_MISSING"))
        hdr_comp = _spin_hall_parse_component_indices(headers["component_indices"])
        hdr_comp == only(components) || throw(
            ArgumentError(
                "SPIN_HALL_RESULT_COMPONENT_INDICES_MISMATCH: header $(hdr_comp) != column $(only(components))",
            ),
        )
        axis_val = tryparse(Float64, get(headers, axis_key, ""))
        axis_val !== nothing && isfinite(axis_val) ||
            throw(ArgumentError("SPIN_HALL_RESULT_SLICE_AXIS_MISSING: $(axis_key)"))
        !dc && axis_val < 0.0 && throw(ArgumentError("SPIN_HALL_RESULT_NEGATIVE_PHOTON_ENERGY"))
    end
    return (quantity = quantity, scope = scope, spatial_dimension = sdim)
end

"""
Write a spin Hall conductivity result table (BZ integral or k-slice) in SI units.

Values must already be physically normalized in `(hbar/2e) S/m` (3D integral),
`(hbar/2e) S` (2D sheet integral), `(hbar/2e) S*m` (1D integral), or
`(hbar/2e) S*m^2` (k-slice integrand). `headers` must satisfy the complete
`wanniernlqg.spin-hall-conductivity/1.0` schema contract (validated identically
on write and read). Precision defaults to `digits = 17` so decimal serialization
preserves finite IEEE-754 `Float64` values losslessly.
"""
function write_spin_hall_result_table(
    path::AbstractString,
    coordinates::AbstractMatrix{<:Real},
    coordinate_labels::AbstractVector{<:AbstractString},
    values::AbstractMatrix{<:Number},
    components::AbstractVector{NTuple{3, Int}};
    units::AbstractString,
    headers::AbstractVector{Pair{String, String}},
    digits::Int = 17,
)
    7 <= digits <= 17 || throw(ArgumentError("response precision digits must be in 7:17"))
    size(coordinates, 1) == size(values, 1) || throw(
        DimensionMismatch(
            "spin Hall coordinate rows $(size(coordinates, 1)) != value rows $(size(values, 1))",
        ),
    )
    size(coordinates, 2) == length(coordinate_labels) || throw(
        DimensionMismatch(
            "spin Hall coordinate columns $(size(coordinates, 2)) != label count $(length(coordinate_labels))",
        ),
    )
    size(values, 2) == length(components) || throw(
        DimensionMismatch(
            "spin Hall value columns $(size(values, 2)) != component count $(length(components))",
        ),
    )
    isempty(components) && throw(ArgumentError("spin Hall table requires at least one component"))
    all(isfinite, coordinates) || throw(ArgumentError("nonfinite coordinates in spin Hall table"))
    all(isfinite, values) || throw(ArgumentError("nonfinite values in spin Hall table"))

    header_dict = Dict{String, String}("schema" => SPIN_HALL_RESULT_SCHEMA_VERSION)
    seen_schema = false
    for (key, value) in headers
        key_str = String(key)
        val_str = String(value)
        if key_str == "schema"
            seen_schema && throw(ArgumentError("SPIN_HALL_RESULT_DUPLICATE_HEADER: schema"))
            val_str == SPIN_HALL_RESULT_SCHEMA_VERSION ||
                throw(ArgumentError("SPIN_HALL_RESULT_SCHEMA_MISMATCH: $(repr(val_str))"))
            seen_schema = true
            continue
        end
        key_str == "units" && throw(
            ArgumentError("SPIN_HALL_RESULT_DUPLICATE_HEADER: pass units via keyword argument"),
        )
        haskey(header_dict, key_str) &&
            throw(ArgumentError("SPIN_HALL_RESULT_DUPLICATE_HEADER: $(key_str)"))
        header_dict[key_str] = val_str
    end
    header_dict["units"] = String(units)
    validated = _validate_spin_hall_table_contract(
        path,
        header_dict,
        coordinate_labels,
        components,
        coordinates,
        size(values, 1),
        units,
    )

    labels = String[_spin_hall_component_label(c) for c in components]
    fmt = Printf.Format("%." * string(digits) * "e")
    if validated.scope == :bz_integral && validated.quantity == :spin_hall_conductivity
        serialized_fermi = Float64[
            parse(Float64, Printf.format(fmt, Float64(coordinates[row, 1]))) for
            row in axes(coordinates, 1)
        ]
        validate_fermi_energies(serialized_fermi)
    end
    mkpath(dirname(abspath(path)))
    open(path, "w") do io
        println(io, "# schema=", SPIN_HALL_RESULT_SCHEMA_VERSION)
        for (key, value) in headers
            key == "schema" && continue
            println(io, "# ", key, "=", value)
        end
        println(io, "# units=", units)
        col_names = vcat(
            String.(coordinate_labels),
            String[label * suffix for label in labels for suffix in ("_real", "_imag")],
        )
        println(io, "# ", join(col_names, " "))
        row_values = Vector{Float64}(undef, size(coordinates, 2) + 2 * length(components))
        for row in axes(values, 1)
            cursor = 0
            for col in axes(coordinates, 2)
                cursor += 1
                row_values[cursor] = Float64(coordinates[row, col])
            end
            for col in axes(values, 2)
                v = ComplexF64(values[row, col])
                cursor += 1
                row_values[cursor] = real(v)
                cursor += 1
                row_values[cursor] = imag(v)
            end
            println(io, join((Printf.format(fmt, x) for x in row_values), " "))
        end
    end
    return String(path)
end

"""
Read and validate a spin Hall conductivity result table written by `write_spin_hall_result_table`.

Pass a direct file or a directory containing exactly one canonical DC or AC table.
Canonical names must match the quantity and scope in the header. The result
includes the quantity symbol, scope, spatial dimension, units, parsed headers,
components and labels, coordinates, physical scan axis and complex values.
"""
function read_spin_hall_result(path_or_dir::AbstractString)
    target = if isdir(path_or_dir)
        tables = [
            joinpath(path_or_dir, name) for
            name in SPIN_HALL_TABLE_NAMES if isfile(joinpath(path_or_dir, name))
        ]
        length(tables) == 1 || throw(
            ArgumentError(
                "Expected exactly one spin Hall table in $(path_or_dir), found $(length(tables))",
            ),
        )
        only(tables)
    else
        String(path_or_dir)
    end
    isfile(target) || throw(ArgumentError("spin Hall result file does not exist: $(target)"))
    headers = Dict{String, String}()
    columns = String[]
    rows = Vector{Vector{Float64}}()
    seen_data = false
    for line in eachline(target)
        stripped = strip(line)
        isempty(stripped) && continue
        if startswith(stripped, "# ")
            seen_data && throw(ArgumentError("SPIN_HALL_RESULT_INTERLEAVED_HEADER"))
            body = stripped[3:end]
            if occursin('=', body)
                key, value = split(body, '='; limit = 2)
                key_str = String(key)
                haskey(headers, key_str) &&
                    throw(ArgumentError("SPIN_HALL_RESULT_DUPLICATE_HEADER: $(key_str)"))
                headers[key_str] = String(value)
            elseif occursin("_real", body)
                isempty(columns) || throw(ArgumentError("SPIN_HALL_RESULT_DUPLICATE_COLUMNS"))
                columns = String.(split(body))
            end
        elseif !startswith(stripped, "#")
            seen_data = true
            tokens = split(stripped)
            parsed = Float64[parse(Float64, tok) for tok in tokens]
            push!(rows, parsed)
        end
    end
    haskey(headers, "schema") || throw(ArgumentError("SPIN_HALL_RESULT_SCHEMA_MISSING"))
    units = get(headers, "units", "")
    isempty(units) && throw(ArgumentError("SPIN_HALL_RESULT_UNITS_MISSING"))
    isempty(columns) && throw(ArgumentError("SPIN_HALL_RESULT_COLUMNS_MISSING"))
    isempty(rows) && throw(ArgumentError("SPIN_HALL_RESULT_EMPTY"))
    scope_str = get(headers, "scope", "")
    scope_str in ("bz_integral", "k_slice") ||
        throw(ArgumentError("SPIN_HALL_RESULT_SCOPE_INVALID: $(repr(scope_str))"))
    coord_count = scope_str == "k_slice" ? 3 : 1
    length(columns) > coord_count && iseven(length(columns) - coord_count) ||
        throw(ArgumentError("SPIN_HALL_RESULT_COLUMNS_INVALID"))
    coordinate_labels = columns[1:coord_count]
    ncomp = div(length(columns) - coord_count, 2)
    labels = String[]
    components = NTuple{3, Int}[]
    for idx in 1:ncomp
        re_col = columns[coord_count + 2 * idx - 1]
        im_col = columns[coord_count + 2 * idx]
        endswith(re_col, "_real") && endswith(im_col, "_imag") ||
            throw(ArgumentError("SPIN_HALL_RESULT_VALUE_COLUMNS_INVALID"))
        stem_re = String(chopsuffix(re_col, "_real"))
        stem_im = String(chopsuffix(im_col, "_imag"))
        stem_re == stem_im || throw(ArgumentError("SPIN_HALL_RESULT_REAL_IMAG_LABEL_MISMATCH"))
        comp = _spin_hall_parse_component_label(stem_re)
        push!(labels, stem_re)
        push!(components, comp)
    end
    all(row -> length(row) == length(columns), rows) ||
        throw(ArgumentError("SPIN_HALL_RESULT_ROW_WIDTH_MISMATCH"))
    nrows = length(rows)
    coordinates = Matrix{Float64}(undef, nrows, coord_count)
    values = Matrix{ComplexF64}(undef, nrows, ncomp)
    for r in 1:nrows
        row = rows[r]
        all(isfinite, row) || throw(ArgumentError("SPIN_HALL_RESULT_NONFINITE"))
        for c in 1:coord_count
            coordinates[r, c] = row[c]
        end
        for idx in 1:ncomp
            values[r, idx] = ComplexF64(row[coord_count + 2 * idx - 1], row[coord_count + 2 * idx])
        end
    end
    validated = _validate_spin_hall_table_contract(
        target,
        headers,
        coordinate_labels,
        components,
        coordinates,
        nrows,
        units,
    )
    axis = if validated.scope == :bz_integral
        copy(coordinates[:, 1])
    else
        axis_key = validated.quantity == :spin_hall_conductivity ? "mu_eV" : "energy_eV"
        Float64[parse(Float64, headers[axis_key])]
    end
    return (
        path = abspath(target),
        headers = headers,
        quantity = validated.quantity,
        scope = validated.scope,
        spatial_dimension = validated.spatial_dimension,
        units = units,
        components = components,
        labels = labels,
        coordinate_labels = coordinate_labels,
        coordinates = coordinates,
        axis = axis,
        values = values,
    )
end
