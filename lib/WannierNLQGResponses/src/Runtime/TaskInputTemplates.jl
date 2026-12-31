# Dynamic task-registry introspection and schema-faithful TOML template generation.
# All task, method, operator, symmetry, and nonorthogonal capabilities are derived
# directly from live Core and Runtime registries without duplicating static tables.

const _TEMPLATE_SAMPLING_KINDS = ("bz_mesh", "k_slice", "k_region", "k_path")
const _TEMPLATE_SOURCE_KINDS = ("wannier", "openmx", "abacus", "julia")
const _TEMPLATE_TB_MAX_HEADER_BYTES = 65_536

# Resolve the nearest existing ancestor directory and remaining prospective path components
# using POSIX symlink-before-'..' traversal (never collapsing '..' before realpath).
function _template_ancestor_and_tail(path::AbstractString)
    raw = String(path)
    isempty(raw) && throw(ArgumentError("template path must not be empty"))
    unfolded = isabspath(raw) ? raw : joinpath(pwd(), raw)
    ispath(unfolded) && return realpath(unfolded), String[]
    parts = splitpath(unfolded)
    isempty(parts) && throw(ArgumentError("template path must not be empty"))
    cursor = parts[1]
    ispath(cursor) && (cursor = realpath(cursor))
    tail = String[]
    for idx in 2:length(parts)
        comp = parts[idx]
        if comp == "." || isempty(comp)
            continue
        elseif comp == ".."
            isempty(tail) || throw(
                ArgumentError(
                    "path contains parent traversal '..' after non-existent directory: $(path)",
                ),
            )
            isdir(cursor) ||
                throw(ArgumentError("path traverses '..' through non-directory path: $(path)"))
            cursor = realpath(dirname(cursor))
        elseif isempty(tail)
            candidate = joinpath(cursor, comp)
            if ispath(candidate)
                cursor = realpath(candidate)
            elseif islink(candidate)
                idx == length(parts) ||
                    throw(ArgumentError("path traverses broken symbolic link: $(path)"))
                push!(tail, comp)
            else
                push!(tail, comp)
            end
        else
            push!(tail, comp)
        end
    end
    return cursor, tail
end

# Resolve an existing path or prospective path through its canonical POSIX ancestor.
function _canonical_existing_or_parent_path(path::AbstractString)
    resolved, tail = _template_ancestor_and_tail(path)
    return isempty(tail) ? resolved : joinpath(resolved, tail...)
end

# Bind a template output destination once, rejecting directory-trailing slashes and invalid '..' traversals.
function _bind_template_output_path(path::AbstractString)
    raw = String(path)
    isempty(raw) && throw(ArgumentError("template output path must not be empty"))
    if length(raw) > 1 && (endswith(raw, '/') || (Sys.iswindows() && endswith(raw, '\\')))
        throw(
            ArgumentError(
                "template output path must be a regular file destination, not a directory path: $(path)",
            ),
        )
    end
    return _canonical_existing_or_parent_path(raw)
end

# Resolve an existing declared input path using raw OS traversal before any lexical simplification.
function _resolve_template_existing_input(
    path::AbstractString,
    label::AbstractString;
    allow_dir::Bool = false,
)
    raw = String(path)
    isempty(raw) && throw(ArgumentError("$(label) path must not be empty"))
    unfolded = isabspath(raw) ? raw : joinpath(pwd(), raw)
    if allow_dir
        ispath(unfolded) || throw(ArgumentError("$(label) path does not exist: $(unfolded)"))
    else
        isfile(unfolded) || throw(ArgumentError("$(label) path does not exist: $(unfolded)"))
    end
    return realpath(unfolded)
end

# Fold one prospective path component for Unicode-aware case/compatibility equivalence.
function _template_fold_ci_component(comp::AbstractString)
    return Base.Unicode.normalize(String(comp); casefold = true, compat = true)
end

# Probe read-only whether an existing directory resides on a case-insensitive filesystem.
function _template_dir_case_insensitive(dir::AbstractString)
    cursor = isdir(dir) ? realpath(dir) : dirname(_canonical_existing_or_parent_path(dir))
    while isdir(cursor)
        name = basename(cursor)
        parent = dirname(cursor)
        if !isempty(name) && parent != cursor
            flipped = lowercase(name) == name ? uppercase(name) : lowercase(name)
            if flipped != name
                alt = joinpath(parent, flipped)
                if ispath(alt)
                    st_a = stat(cursor)
                    st_b = stat(alt)
                    return st_a.device == st_b.device && st_a.inode == st_b.inode && st_a.inode != 0
                end
                return false
            end
        end
        parent == cursor && break
        cursor = parent
    end
    return Sys.iswindows()
end

# Normalize prospective path components for filesystem-aware alias comparisons.
function _template_prospective_parts(path::AbstractString)
    base, tail = _template_ancestor_and_tail(path)
    parts = splitpath(base)
    if !isempty(tail)
        base_dir = isdir(base) ? base : dirname(base)
        ci = _template_dir_case_insensitive(base_dir)
        for comp in tail
            push!(parts, ci ? _template_fold_ci_component(comp) : comp)
        end
    end
    return parts
end

# Return true when ancestor_path equals or is an ancestor directory of descendant_path.
function _template_path_is_ancestor_or_same(
    ancestor_path::AbstractString,
    descendant_path::AbstractString,
)
    anc = _template_prospective_parts(ancestor_path)
    desc = _template_prospective_parts(descendant_path)
    length(anc) <= length(desc) || return false
    anc == desc[1:length(anc)] && return true
    base_a, _ = _template_ancestor_and_tail(ancestor_path)
    dir_a = isdir(base_a) ? base_a : dirname(base_a)
    if _template_dir_case_insensitive(dir_a)
        return _template_fold_ci_component.(anc) ==
               _template_fold_ci_component.(desc[1:length(anc)])
    end
    return false
end

# Classify a symmetry option, rejecting leading/trailing whitespace so templates and runtime agree.
function _classify_template_symmetry(symmetry::Union{Nothing, AbstractString})
    symmetry === nothing && return (kind = :omitted, raw = nothing)
    raw = String(symmetry)
    trimmed = strip(raw)
    isempty(trimmed) && throw(ArgumentError("symmetry option must not be empty"))
    raw != trimmed && throw(
        ArgumentError(
            "symmetry option must not contain leading or trailing whitespace: $(repr(raw))",
        ),
    )
    raw in ("none", "reduced", "full") && return (kind = Symbol(raw), raw = raw)
    return (kind = :file, raw = raw)
end

# Unconditionally prevent writing a template over any existing directory or declared input file.
function _reject_template_input_alias(bound_target::AbstractString, input_paths)
    isdir(bound_target) && throw(
        ArgumentError("template output path must not be an existing directory: $(bound_target)"),
    )
    ispath(bound_target) &&
        !isfile(bound_target) &&
        throw(
            ArgumentError(
                "template output path must be a regular file destination: $(bound_target)",
            ),
        )
    for raw in input_paths
        raw === nothing && continue
        input_real = _canonical_existing_or_parent_path(String(raw))
        # When an input is a model directory (e.g., a sparse-CSR case dir), forbid overwriting
        # the directory itself or any ancestor of it, while allowing a new TOML file inside
        # that directory (individual CSR/STRU/INPUT/.orb files are checked separately after probing).
        same = if isdir(input_real)
            bound_target == input_real ||
                _template_path_is_ancestor_or_same(bound_target, input_real) ||
                (ispath(bound_target) && Base.Filesystem.samefile(bound_target, input_real))
        else
            bound_target == input_real ||
                _template_path_is_ancestor_or_same(bound_target, input_real) ||
                _template_path_is_ancestor_or_same(input_real, bound_target) ||
                (
                    ispath(bound_target) &&
                    ispath(input_real) &&
                    Base.Filesystem.samefile(bound_target, input_real)
                )
        end
        same && throw(
            ArgumentError(
                "template output path must not overwrite an input model or symmetry artifact: $(bound_target)",
            ),
        )
    end
    return nothing
end

# Map a validated TOML sampling selector to its TaskRegistry calculation symbol.
function _template_sampling_calculation(sampling::AbstractString)
    sampling in ("bz_mesh", "k_region") && return :integral
    sampling == "k_slice" && return :kslice
    sampling == "k_path" && return :kpath
    throw(
        ArgumentError(
            "sampling must be one of $(join(_TEMPLATE_SAMPLING_KINDS, ", ")); got $(repr(sampling))",
        ),
    )
end

# A slice label fixes the calculation even when the quantity also supports integrals.
function _template_implies_kslice(token::AbstractString, quantity::Symbol)
    label = quantity_short_label_definition(token)
    return (label !== nothing && label.calculation == CALCULATION_KSLICE) || (
        isempty(registry_supported_methods(quantity, :integral)) &&
        !isempty(registry_supported_methods(quantity, :kslice))
    )
end

# Map a TaskRegistry calculation symbol to its supported TOML sampling selectors.
function _template_calculation_samplings(calculation::Symbol)
    calculation == :integral && return ("bz_mesh", "k_region")
    calculation == :kslice && return ("k_slice",)
    calculation == :kpath && return ("k_path",)
    return ()
end

# Collect canonical short labels registered for a quantity across selected calculations.
function _template_short_labels(quantity::Symbol, calculations::AbstractVector{Symbol})
    qid = quantity_id(quantity)
    calc_ids = Set(calculation_id.(calculations))
    labels = String[]
    for entry in QUANTITY_SHORT_LABELS
        if entry.quantity == qid && entry.calculation in calc_ids
            entry.label in labels || push!(labels, entry.label)
        end
    end
    return labels
end

# Compute a relative path from the canonical bound template parent directory to the canonical input path.
function _template_relative_path(file_path::AbstractString, bound_template_path::AbstractString)
    target_dir = dirname(_canonical_existing_or_parent_path(bound_template_path))
    file_canon = _canonical_existing_or_parent_path(file_path)
    rel = try
        relpath(file_canon, target_dir)
    catch
        file_canon
    end
    return Sys.iswindows() ? replace(rel, '\\' => '/') : rel
end

# Escape one string for pure-stdlib JSON serialization without loading an external JSON dependency.
function _template_json_escape(value::AbstractString)
    buf = IOBuffer()
    write(buf, '"')
    for ch in value
        if ch == '"'
            write(buf, "\\\"")
        elseif ch == '\\'
            write(buf, "\\\\")
        elseif ch == '\n'
            write(buf, "\\n")
        elseif ch == '\r'
            write(buf, "\\r")
        elseif ch == '\t'
            write(buf, "\\t")
        elseif codepoint(ch) < 0x20
            write(buf, @sprintf("\\u%04x", Int(codepoint(ch))))
        else
            write(buf, ch)
        end
    end
    write(buf, '"')
    return String(take!(buf))
end

# Encode a scalar, vector, or NamedTuple as deterministic pure-stdlib JSON.
function _template_json_encode(value)
    value isa Bool && return value ? "true" : "false"
    value isa Integer && return string(value)
    value isa AbstractString && return _template_json_escape(value)
    value isa Symbol && return _template_json_escape(String(value))
    if value isa AbstractVector || value isa Tuple
        return "[" * join((_template_json_encode(item) for item in value), ", ") * "]"
    end
    if value isa NamedTuple
        parts = String[
            _template_json_escape(String(k)) * ": " * _template_json_encode(getproperty(value, k)) for k in keys(value)
        ]
        return "{" * join(parts, ", ") * "}"
    end
    throw(ArgumentError("unsupported JSON value type $(typeof(value))"))
end

# Format list_tasks records as a deterministic aligned ASCII table for CLI output.
function _format_list_tasks_table(entries::AbstractVector)
    buf = IOBuffer()
    println(
        buf,
        rpad("TASK", 40),
        " ",
        rpad("LABELS", 14),
        " ",
        rpad("SAMPLINGS", 26),
        " ",
        rpad("METHODS", 34),
        " ",
        rpad("SYM", 4),
        " ",
        rpad("NONORTH", 8),
        "OPERATORS",
    )
    for row in entries
        println(
            buf,
            rpad(row.quantity, 40),
            " ",
            rpad(join(row.short_labels, ","), 14),
            " ",
            rpad(join(row.samplings, ","), 26),
            " ",
            rpad(join(row.methods, ","), 34),
            " ",
            rpad(row.symmetry_supported ? "yes" : "no", 4),
            " ",
            rpad(row.nonorthogonal_supported ? "yes" : "no", 8),
            isempty(row.conditional_operators) ? join(row.required_operators, ",") :
            join(row.required_operators, ",") * " (+" * join(row.conditional_operators, ",") * ")",
        )
    end
    return String(take!(buf))
end

# Format list_tasks records as deterministic indented pure-stdlib JSON for CLI output.
function _format_list_tasks_json(entries::AbstractVector)
    isempty(entries) && return "[]\n"
    lines = String["["]
    for (idx, row) in enumerate(entries)
        suffix = idx == length(entries) ? "" : ","
        push!(lines, "  " * _template_json_encode(row) * suffix)
    end
    push!(lines, "]")
    return join(lines, "\n") * "\n"
end

"""
    list_tasks(; sampling = nothing, source = nothing)

Query the live task, operator-requirement, response-symmetry, and nonorthogonal
registries and return deterministic task descriptors sorted by canonical task name.

Optional `sampling` (`"bz_mesh"`, `"k_slice"`, `"k_region"`, `"k_path"`) and
`source` (`"wannier"`, `"openmx"`, `"abacus"`, `"julia"`) filter the returned rows
to tasks and methods supported under that selection. `required_operators` lists
`RealSpaceOperatorKind` demands; nonorthogonal localized sources (`"openmx"`,
`"abacus"`) additionally supply their native overlap metric `S`, and nonorthogonal
`band_structure` requires only `hamiltonian` (plus native `S`) without `position`.
"""
function list_tasks(;
    sampling::Union{Nothing, AbstractString} = nothing,
    source::Union{Nothing, AbstractString} = nothing,
)
    target_calc = sampling === nothing ? nothing : _template_sampling_calculation(sampling)
    if source !== nothing
        source in _TEMPLATE_SOURCE_KINDS || throw(
            ArgumentError(
                "source must be one of $(join(_TEMPLATE_SOURCE_KINDS, ", ")); got $(repr(source))",
            ),
        )
    end
    nonorth_source = source in ("openmx", "abacus")
    by_quantity = Dict{Symbol, Vector{TaskDefinition}}()
    for def in TASK_DEFINITIONS
        calc = calculation_symbol(def.calculation)
        target_calc !== nothing && calc != target_calc && continue
        qty = quantity_symbol(def.quantity)
        meth = method_symbol(def.method)
        if nonorth_source && !_nonorthogonal_task_allowed(qty, meth, calc)
            continue
        end
        push!(get!(by_quantity, qty, TaskDefinition[]), def)
    end
    quantities = sort!(collect(keys(by_quantity)); by = String)
    rows = NamedTuple[]
    oam_semantics = nonorth_source ? :defined_finite_model : :unspecified
    for qty in quantities
        defs = by_quantity[qty]
        calculations = Symbol[]
        methods_sym = Symbol[]
        ranks = Int[]
        requires_spin = false
        requires_finite_q = false
        for def in defs
            c = calculation_symbol(def.calculation)
            m = method_symbol(def.method)
            c in calculations || push!(calculations, c)
            m in methods_sym || push!(methods_sym, m)
            Int(def.tensor_rank) in ranks || push!(ranks, Int(def.tensor_rank))
            requires_spin |= def.requires_spin
            requires_finite_q |= def.requires_finite_q
        end
        samplings = String[]
        for c in calculations, s in _template_calculation_samplings(c)
            qty in SPIN_HALL_QUANTITIES && s == "k_region" && continue
            if sampling !== nothing && s != sampling
                continue
            end
            s in samplings || push!(samplings, s)
        end
        isempty(samplings) && continue
        # Resolve minimal operators required by ALL listed methods separately from
        # method-conditional or optional-flag operators (never overstating Projector-only
        # or include_external=true operators as mandatory for Conventional).
        per_method_ops = [
            String[
                real_space_operator_name(op) for op in _template_required_bundle_operators(
                    qty,
                    m;
                    orbital_input_semantics = oam_semantics,
                    nonorthogonal_hamiltonian_overlap_only = (
                        nonorth_source && qty == :band_structure
                    ),
                )
            ] for m in methods_sym
        ]
        all_method_sets = [Set(ops) for ops in per_method_ops]
        req_ops = String[
            op for op in first(per_method_ops) if all(op_set -> op in op_set, all_method_sets)
        ]
        cond_ops = String[]
        for ops in per_method_ops, op in ops
            if !(op in req_ops) && !(op in cond_ops)
                push!(cond_ops, op)
            end
        end
        if !nonorth_source && qty in EXTERNAL_METRIC_QUANTITIES
            ext_op = real_space_operator_name(REAL_SPACE_DERIVATIVE_OVERLAP_TENSOR)
            if !(ext_op in req_ops) && !(ext_op in cond_ops)
                push!(cond_ops, ext_op)
            end
        end
        nonorth_supported = any(
            def -> _nonorthogonal_task_allowed(
                qty,
                method_symbol(def.method),
                calculation_symbol(def.calculation),
            ),
            defs,
        )
        sym_supported =
            nonorth_source ? false :
            any(
                def -> (qty, method_symbol(def.method), calculation_symbol(def.calculation)) in
                RESPONSE_SYMMETRY_SUPPORTED_TASKS,
                defs,
            )
        push!(
            rows,
            (
                quantity = String(qty),
                short_labels = _template_short_labels(qty, calculations),
                calculations = String[String(c) for c in calculations],
                samplings = samplings,
                methods = String[canonical_method_name(m) for m in methods_sym],
                required_operators = req_ops,
                conditional_operators = cond_ops,
                symmetry_supported = sym_supported,
                nonorthogonal_supported = nonorth_supported,
                requires_spin = requires_spin,
                requires_finite_q = requires_finite_q,
                tensor_rank = first(ranks),
            ),
        )
    end
    return rows
end

# Normalize a single string or vector of comma-separated task selectors, rejecting empty tokens.
function _parse_template_task_tokens(tasks)
    raw_items =
        tasks isa AbstractString ? String[String(tasks)] :
        tasks isa AbstractVector{<:AbstractString} ? String[String(item) for item in tasks] :
        throw(ArgumentError("tasks must be a string or vector of strings"))
    isempty(raw_items) && throw(ArgumentError("tasks must not be empty"))
    tokens = String[]
    for item in raw_items
        parts = split(item, ',')
        for part in parts
            trimmed = strip(part)
            isempty(trimmed) &&
                throw(ArgumentError("tasks contains an empty task token in $(repr(item))"))
            push!(tokens, trimmed)
        end
    end
    isempty(tokens) && throw(ArgumentError("tasks must not be empty"))
    return tokens
end

# Generate unique deterministic ASCII task IDs matching TaskInput validation rules.
function _template_task_ids(quantities::AbstractVector{Symbol})
    totals = Dict{Symbol, Int}()
    for q in quantities
        totals[q] = get(totals, q, 0) + 1
    end
    seen = Dict{Symbol, Int}()
    ids = String[]
    for q in quantities
        base = String(q)
        if totals[q] == 1
            push!(ids, base)
        else
            idx = get(seen, q, 0) + 1
            seen[q] = idx
            push!(ids, "$(base)_$(idx)")
        end
    end
    return ids
end

# Return true when a task/method combination requires full Hilbert-space derivative-overlap provenance.
function _template_requires_full_projector_geometry(quantity::Symbol, method::Symbol)
    method == :projector && quantity in (:shift_current, :quantum_hermitian_connection)
end

# Return true when a manifest confirms full Hilbert-space derivative-overlap provenance.
function _manifest_has_qualified_full_derivative_overlap(manifest::OperatorBundleManifest)
    return REAL_SPACE_DERIVATIVE_OVERLAP_TENSOR in manifest.inventory &&
           manifest.schema_version == OPERATOR_BUNDLE_SCHEMA_VERSION &&
           manifest.derivative_overlap_completeness == "full_hilbert_space" &&
           manifest.derivative_overlap_source == "neighbor_pair_overlap" &&
           manifest.derivative_overlap_algorithm_version ==
           FULL_DERIVATIVE_OVERLAP_ALGORITHM_VERSION
end

# Return the minimal persisted operator inventory required by (quantity, method).
function _template_required_bundle_operators(
    quantity::Symbol,
    method::Symbol;
    orbital_input_semantics::Symbol = :unspecified,
    spin_hall_input_semantics::Symbol = :unspecified,
    nonorthogonal_hamiltonian_overlap_only::Bool = false,
)
    resolution = resolve_operator_requirements(
        [OperatorTask(; quantity, method)];
        orbital_input_semantics,
        spin_hall_input_semantics,
        nonorthogonal_hamiltonian_overlap_only,
    )
    ops = collect(resolution.required_operators)
    if quantity in EXTERNAL_METRIC_QUANTITIES &&
       !_template_requires_full_projector_geometry(quantity, method)
        filter!(!=(REAL_SPACE_DERIVATIVE_OVERLAP_TENSOR), ops)
    end
    return ops
end

# Check whether a manifest satisfies operator inventory for (quantity, method), including defined_finite_model OAM/SHC.
function _manifest_supports_task_method(
    manifest::OperatorBundleManifest,
    quantity::Symbol,
    method::Symbol,
    has_full_uiu::Bool,
)
    _template_requires_full_projector_geometry(quantity, method) && !has_full_uiu && return false
    req_ops = _template_required_bundle_operators(quantity, method)
    all(op -> op in manifest.inventory, req_ops) && return true
    if quantity == :orbital_magnetization
        finite_ops = _template_required_bundle_operators(
            quantity,
            method;
            orbital_input_semantics = :defined_finite_model,
        )
        return all(op -> op in manifest.inventory, finite_ops)
    elseif quantity in SPIN_HALL_QUANTITIES
        finite_ops = _template_required_bundle_operators(
            quantity,
            method;
            spin_hall_input_semantics = :defined_finite_model,
        )
        return all(op -> op in manifest.inventory, finite_ops)
    end
    return false
end

# Read only the structural header (lattice, num_orbitals, num_r_vectors) of a Wannier text TB file
# within a strict cumulative byte budget so corrupted or newline-free files fail fast.
function _probe_wannier_tb_header(
    filename::AbstractString;
    max_header_bytes::Int = _TEMPLATE_TB_MAX_HEADER_BYTES,
)
    file_size = filesize(filename)
    file_size > 0 || throw(ArgumentError("Wannier text TB file is empty: $(filename)"))
    nread = min(file_size, max_header_bytes)
    raw = open(filename, "r") do io
        read(io, nread)
    end
    any(==(0x00), raw) && throw(
        ArgumentError("Wannier text TB header contains NUL bytes (non-text file): $(filename)"),
    )
    text = String(raw)
    lines = split(text, '\n')
    # If the file was truncated at max_header_bytes without finishing the 6th line, reject cleanly.
    complete_lines = nread < file_size ? lines[1:(end - 1)] : lines
    length(complete_lines) >= 6 || throw(
        ArgumentError(
            "Wannier text TB header must contain 6 complete lines within $(max_header_bytes) bytes: $(filename)",
        ),
    )
    lattice = zeros(Float64, 3, 3)
    for row in 1:3
        parts = split(strip(complete_lines[1 + row]))
        length(parts) == 3 || throw(
            ArgumentError(
                "expected 3 lattice coordinates per row in Wannier text TB file: $(filename)",
            ),
        )
        parsed = tryparse.(Float64, parts)
        any(isnothing, parsed) && throw(
            ArgumentError("non-numeric lattice coordinate in Wannier text TB file: $(filename)"),
        )
        lattice[row, :] .= Float64.(parsed)
    end
    all(isfinite, lattice) && abs(det(lattice)) > eps(Float64) ||
        throw(ArgumentError("invalid or singular lattice in Wannier text TB file: $(filename)"))
    num_orbitals = tryparse(Int, strip(complete_lines[5]))
    num_r_vectors = tryparse(Int, strip(complete_lines[6]))
    (
        num_orbitals !== nothing &&
        num_orbitals > 0 &&
        num_r_vectors !== nothing &&
        num_r_vectors > 0
    ) || throw(
        ArgumentError("invalid orbital or R-vector count in Wannier text TB file: $(filename)"),
    )
    return (; lattice, num_orbitals, num_r_vectors)
end

# Check whether the leading bytes of a file match the HDF5 signature.
function _has_hdf5_signature(filename::AbstractString)
    filesize(filename) >= 8 || return false
    magic = open(filename, "r") do io
        read(io, 8)
    end
    return magic == UInt8[0x89, 0x48, 0x44, 0x46, 0x0d, 0x0a, 0x1a, 0x0a]
end

# Detect whether a canonical existing path points to a sparse-CSR directory, STRU, or CSR file.
function _is_abacus_template_path(path::AbstractString)
    if isdir(path)
        isfile(joinpath(path, "data-HR-sparse_SPIN0.csr")) && return true
        return any(
            e ->
                startswith(e, "OUT.") &&
                isdir(joinpath(path, e)) &&
                isfile(joinpath(path, e, "data-HR-sparse_SPIN0.csr")),
            readdir(path),
        )
    end
    base = basename(path)
    return base == "STRU" || endswith(lowercase(base), ".csr")
end

# Perform a strictly read-only metadata probe for --from-model without loading full dense matrices.
function _probe_model_for_template(
    model_path::AbstractString;
    source_hint::Union{Nothing, AbstractString},
    quantities::AbstractVector{Symbol},
    explicit_method::Union{Nothing, Symbol},
    calculation::Symbol,
    template_path::AbstractString,
)
    file_abs = _resolve_template_existing_input(model_path, "--from-model"; allow_dir = true)
    lower = lowercase(file_abs)
    rel_model = _template_relative_path(file_abs, template_path)
    is_abacus = _is_abacus_template_path(file_abs)
    if isdir(file_abs) && !is_abacus
        throw(
            ArgumentError(
                "--from-model directory $(file_abs) is not a recognized localized CSR model directory (expected data-HR-sparse_SPIN0.csr or unique OUT.*/data-HR-sparse_SPIN0.csr)",
            ),
        )
    end
    is_h5 =
        !is_abacus &&
        (endswith(lower, ".h5") || endswith(lower, ".hdf5") || _has_hdf5_signature(file_abs))
    is_scfout = !is_abacus && endswith(lower, ".scfout")
    is_tb =
        !is_abacus &&
        !is_h5 &&
        !is_scfout &&
        (endswith(lower, "_tb.dat") || endswith(lower, ".dat"))

    if is_abacus
        source_hint === nothing ||
            source_hint == "abacus" ||
            throw(
                ArgumentError(
                    "--from-model $(basename(file_abs)) is a nonorthogonal sparse-CSR input (source = \"abacus\"), which conflicts with --source $(source_hint)",
                ),
            )
        meta = _probe_abacus_localized_metadata(file_abs)
        # Protect every resolved CSR/STRU/INPUT and all discovered .orb files against overwriting (even when partial).
        protected_abacus_files = Any[
            meta.hr_file,
            meta.hr_spin1_file,
            meta.sr_file,
            meta.rr_file,
            meta.stru_file,
            meta.input_files...,
            meta.discovered_orbital_files...,
        ]
        _reject_template_input_alias(template_path, protected_abacus_files)
        if !meta.has_position_r && any(q -> q != :band_structure, quantities)
            throw(
                ArgumentError(
                    "localized CSR model at $(file_abs) has no data-rR-sparse.csr (H/S-only); only band_structure (k_path) is supported without position_r",
                ),
            )
        end
        resolved_methods = Symbol[]
        for q in quantities
            supported = registry_supported_methods(q, calculation)
            eligible = [m for m in supported if _nonorthogonal_task_allowed(q, m, calculation)]
            if explicit_method !== nothing
                explicit_method in supported || throw(
                    ArgumentError(
                        "method $(canonical_method_name(explicit_method)) is not registered for $(q) ($(calculation))",
                    ),
                )
                explicit_method in eligible || throw(
                    ArgumentError(
                        "nonorthogonal models do not support $(q) with method $(canonical_method_name(explicit_method)) ($(calculation))",
                    ),
                )
                push!(resolved_methods, explicit_method)
            else
                isempty(eligible) && throw(
                    ArgumentError("nonorthogonal models do not support $(q) ($(calculation))"),
                )
                if :conventional in eligible
                    push!(resolved_methods, :conventional)
                elseif length(eligible) == 1
                    push!(resolved_methods, only(eligible))
                else
                    throw(
                        ArgumentError(
                            "multiple nonorthogonal methods exist for $(q) ($(calculation)): $(join(canonical_method_name.(eligible), ", ")); specify --method explicitly",
                        ),
                    )
                end
            end
        end
        model_lines = String["source = \"abacus\""]
        if isdir(file_abs)
            push!(model_lines, "model_dir = $(_template_json_escape(rel_model))")
        elseif basename(file_abs) == "STRU"
            push!(
                model_lines,
                "model_dir = $(_template_json_escape(_template_relative_path(meta.case_dir, template_path)))",
            )
            push!(model_lines, "stru_file = $(_template_json_escape(rel_model))")
        else
            push!(model_lines, "hr_file = $(_template_json_escape(rel_model))")
            push!(
                model_lines,
                "sr_file = $(_template_json_escape(_template_relative_path(meta.sr_file, template_path)))",
            )
            push!(
                model_lines,
                "stru_file = $(_template_json_escape(_template_relative_path(meta.stru_file, template_path)))",
            )
            meta.hr_spin1_file === nothing || push!(
                model_lines,
                "hr_spin1_file = $(_template_json_escape(_template_relative_path(meta.hr_spin1_file, template_path)))",
            )
            if meta.rr_file !== nothing
                push!(
                    model_lines,
                    "rr_file = $(_template_json_escape(_template_relative_path(meta.rr_file, template_path)))",
                )
            end
        end
        push!(model_lines, "nspin = $(meta.nspin)")
        push!(
            model_lines,
            "operator_scope = $(_template_json_escape(meta.has_position_r ? "hamiltonian_overlap_position" : "hamiltonian_overlap"))",
        )
        push!(
            model_lines,
            "orbital_order = $(_template_json_escape(meta.orbital_files_available ? "canonical_real_sh" : "abacus_native"))",
        )
        push!(model_lines, "unit_convention = \"abacus_native\"")
        notes =
            String["Probed nonorthogonal sparse-CSR header and STRU metadata only (nspin=$(meta.nspin), spin=$(meta.spin_representation), atoms=$(meta.atom_count), orbitals=$(meta.num_orbitals), num_r=$(meta.num_r_vectors), has_position_r=$(meta.has_position_r)); numerical matrix payload is not verified until run.",]
        if !meta.has_position_r
            push!(
                notes,
                "data-rR-sparse.csr was not found; template selects operator_scope = \"hamiltonian_overlap\" (H/S-only Band KPath).",
            )
        end
        if !meta.orbital_files_available
            push!(
                notes,
                "Readable .orb shell headers were not found; orbital_order defaults to \"abacus_native\" (supply orbital_files for canonical_real_sh).",
            )
        end
        if meta.nspin in (2, 4)
            if meta.nspin == 2
                push!(
                    model_lines,
                    "# magnetic_state = \"collinear\"  # or \"nonmagnetic\" (collinear nspin=2); do not guess",
                )
                push!(
                    model_lines,
                    "# spin_orbit_coupling = false  # required for collinear nspin=2 (must be false)",
                )
            else
                push!(
                    model_lines,
                    "# magnetic_state = \"noncollinear\"  # or \"collinear\" | \"nonmagnetic\"; do not guess",
                )
                push!(
                    model_lines,
                    "# spin_orbit_coupling = true  # required boolean for spinor nspin=4",
                )
            end
            push!(
                notes,
                "Spinful sparse-CSR nspin=$(meta.nspin) input requires explicit magnetic_state and spin_orbit_coupling before run (check reports pending until supplied).",
            )
        end
        return (
            source = "abacus",
            model_lines = model_lines,
            notes = notes,
            resolved_methods = resolved_methods,
            nonorthogonal = true,
            oam_finite_only = true,
            shc_finite_only = false,
        )
    elseif is_h5
        source_hint === nothing ||
            source_hint == "wannier" ||
            throw(
                ArgumentError(
                    "--from-model $(basename(file_abs)) is a Packed HDF5 operator bundle (orthonormal Wannier source), which conflicts with --source $(source_hint)",
                ),
            )
        manifest = read_real_space_operator_bundle_manifest(file_abs)
        manifest.schema_version == OPERATOR_BUNDLE_SCHEMA_VERSION || throw(
            ArgumentError(
                "Packed HDF5 bundle schema $(manifest.schema_version) is unsupported; expected $(OPERATOR_BUNDLE_SCHEMA_VERSION)",
            ),
        )
        _manifest_task_closure(manifest)
        inv_names = [real_space_operator_name(k) for k in manifest.inventory]
        has_full_uiu = _manifest_has_qualified_full_derivative_overlap(manifest)
        resolved_methods = Symbol[]
        notes = String[
            "Probed Packed HDF5 operator bundle (manifest-only read; numerical payload is not verified until run).",
            "Manifest-confirmed schema: $(manifest.schema_version) (orthonormal basis), profile=$(manifest.profile), num_orbitals=$(manifest.num_orbitals).",
            "Manifest-confirmed operators: $(join(inv_names, ", ")).",
            "Manifest-confirmed full derivative-overlap provenance: $(has_full_uiu ? "qualified" : "absent or incomplete").",
        ]
        for q in quantities
            supported = registry_supported_methods(q, calculation)
            if explicit_method !== nothing
                explicit_method in supported || throw(
                    ArgumentError(
                        "method $(canonical_method_name(explicit_method)) is not registered for $(q) ($(calculation)); supported: $(join(canonical_method_name.(supported), ", "))",
                    ),
                )
                if _template_requires_full_projector_geometry(q, explicit_method) && !has_full_uiu
                    throw(
                        ArgumentError(
                            "Packed bundle $(basename(file_abs)) lacks qualified full Hilbert-space derivative-overlap provenance required by $(q) (Projector)",
                        ),
                    )
                end
                if !_manifest_supports_task_method(manifest, q, explicit_method, has_full_uiu)
                    req_ops = _template_required_bundle_operators(q, explicit_method)
                    missing_ops = [op for op in req_ops if !(op in manifest.inventory)]
                    throw(
                        ArgumentError(
                            "Packed bundle $(basename(file_abs)) is missing required operators for $(q) ($(canonical_method_name(explicit_method))): $(join(real_space_operator_name.(missing_ops), ", "))",
                        ),
                    )
                end
                push!(resolved_methods, explicit_method)
            else
                eligible = Symbol[
                    m for m in supported if
                    _manifest_supports_task_method(manifest, q, m, has_full_uiu)
                ]
                if isempty(eligible)
                    throw(
                        ArgumentError(
                            "Packed bundle $(basename(file_abs)) does not provide the required operators/provenance for $(q) ($(calculation)); available: $(join(inv_names, ", "))",
                        ),
                    )
                elseif :conventional in eligible
                    push!(resolved_methods, :conventional)
                elseif length(eligible) == 1
                    push!(resolved_methods, only(eligible))
                else
                    throw(
                        ArgumentError(
                            "multiple manifest-compatible methods exist for $(q) ($(calculation)): $(join(canonical_method_name.(eligible), ", ")); specify --method explicitly",
                        ),
                    )
                end
            end
        end
        full_oam_ops = _template_required_bundle_operators(:orbital_magnetization, :conventional)
        oam_finite_only = !all(op -> op in manifest.inventory, full_oam_ops)
        if any(q -> q == :orbital_magnetization, quantities) && oam_finite_only
            push!(
                notes,
                "This Packed bundle lacks the five-operator energy-overlap inventory for orbital_magnetization; only input_semantics = \"defined_finite_model\" is manifest-compatible.",
            )
        end
        full_shc_ops = _template_required_bundle_operators(:spin_hall_conductivity, :conventional)
        shc_finite_only = !all(op -> op in manifest.inventory, full_shc_ops)
        if any(q -> q in SPIN_HALL_QUANTITIES, quantities) && shc_finite_only
            push!(
                notes,
                "This Packed bundle supplies spin without SH/Sr/SHr spin-velocity operators; only input_semantics = \"defined_finite_model\" is manifest-compatible (complete_spin_velocity requires S/SH/Sr/SHr).",
            )
        end
        return (
            source = "wannier",
            model_lines = String[
                "source = \"wannier\"",
                "real_space_operator_bundle_file = $(_template_json_escape(rel_model))",
            ],
            notes = notes,
            resolved_methods = resolved_methods,
            nonorthogonal = false,
            oam_finite_only = oam_finite_only,
            shc_finite_only = shc_finite_only,
        )
    elseif is_scfout
        source_hint === nothing ||
            source_hint == "openmx" ||
            throw(
                ArgumentError(
                    "--from-model $(basename(file_abs)) is a nonorthogonal .scfout file (source = \"openmx\"), which conflicts with --source $(source_hint)",
                ),
            )
        header = _probe_openmx_localized_header(file_abs)
        if header.format_version == "3.8" && header.spin_mode != 0
            throw(ArgumentError("spinful legacy 3.8 binary format is not qualified"))
        end
        resolved_methods = Symbol[]
        for q in quantities
            supported = registry_supported_methods(q, calculation)
            eligible = [m for m in supported if _nonorthogonal_task_allowed(q, m, calculation)]
            if explicit_method !== nothing
                explicit_method in supported || throw(
                    ArgumentError(
                        "method $(canonical_method_name(explicit_method)) is not registered for $(q) ($(calculation))",
                    ),
                )
                explicit_method in eligible || throw(
                    ArgumentError(
                        "nonorthogonal models do not support $(q) with method $(canonical_method_name(explicit_method)) ($(calculation))",
                    ),
                )
                push!(resolved_methods, explicit_method)
            else
                isempty(eligible) && throw(
                    ArgumentError("nonorthogonal models do not support $(q) ($(calculation))"),
                )
                if :conventional in eligible
                    push!(resolved_methods, :conventional)
                elseif length(eligible) == 1
                    push!(resolved_methods, only(eligible))
                else
                    throw(
                        ArgumentError(
                            "multiple nonorthogonal methods exist for $(q) ($(calculation)): $(join(canonical_method_name.(eligible), ", ")); specify --method explicitly",
                        ),
                    )
                end
            end
        end
        model_lines = String[
            "source = \"openmx\"",
            "model_file = $(_template_json_escape(rel_model))",
            "format_version = $(_template_json_escape(header.format_version))",
            "byte_order = $(_template_json_escape(String(header.byte_order)))",
        ]
        notes =
            String["Probed nonorthogonal scfout binary header only (format_version=$(header.format_version), byte_order=$(header.byte_order), atoms=$(header.atom_count), spin=$(header.spin_representation), orbitals=$(header.num_orbitals)); numerical matrix payload is not verified until run.",]
        if header.spin_mode in (1, 3)
            if header.spin_mode == 1
                push!(
                    model_lines,
                    "# magnetic_state = \"collinear\"  # or \"nonmagnetic\" (collinear scfout_v3); do not guess",
                )
                push!(
                    model_lines,
                    "# spin_orbit_coupling = false  # required for collinear scfout_v3 (must be false)",
                )
            else
                push!(
                    model_lines,
                    "# magnetic_state = \"noncollinear\"  # or \"collinear\" | \"nonmagnetic\"; do not guess",
                )
                push!(
                    model_lines,
                    "# spin_orbit_coupling = true  # required boolean for noncollinear spinor scfout_v3",
                )
            end
            push!(
                notes,
                "Spinful scfout_v3 requires explicit magnetic_state and spin_orbit_coupling before run (check reports pending until supplied).",
            )
        end
        return (
            source = "openmx",
            model_lines = model_lines,
            notes = notes,
            resolved_methods = resolved_methods,
            nonorthogonal = true,
            oam_finite_only = true,
            shc_finite_only = false,
        )
    elseif is_tb
        source_hint === nothing ||
            source_hint == "wannier" ||
            throw(
                ArgumentError(
                    "--from-model $(basename(file_abs)) is a Wannier text TB file, which conflicts with --source $(source_hint)",
                ),
            )
        tb_header = _probe_wannier_tb_header(file_abs)
        has_spin_current = any(q -> q in (:shift_spin_current, :injection_spin_current), quantities)
        has_shc = any(q -> q in SPIN_HALL_QUANTITIES, quantities)
        base_name = basename(file_abs)
        if has_spin_current
            seed_basename =
                endswith(base_name, "_tb.dat") ? String(chopsuffix(base_name, "_tb.dat")) : ""
            if isempty(seed_basename)
                throw(
                    ArgumentError(
                        "legacy text-TB spin-current tasks require a file matching seedname * \"_tb.dat\" with a nonempty seed stem (plus matched .spn/.chk/.eig/.mmn files), or a spin-velocity-capable Packed .h5 bundle; got $(base_name)",
                    ),
                )
            end
        end
        resolved_methods = Symbol[]
        notes =
            String["Probed Wannier text TB header only (num_orbitals=$(tb_header.num_orbitals), num_r_vectors=$(tb_header.num_r_vectors)); format declares Hamiltonian and position only, and numerical payload is not verified until run.",]
        for q in quantities
            supported = registry_supported_methods(q, calculation)
            if explicit_method !== nothing
                explicit_method in supported || throw(
                    ArgumentError(
                        "method $(canonical_method_name(explicit_method)) is not registered for $(q) ($(calculation))",
                    ),
                )
                if _template_requires_full_projector_geometry(q, explicit_method)
                    throw(
                        ArgumentError(
                            "text TB file $(base_name) does not supply the full derivative-overlap operator required by $(q) (Projector); use Conventional or a derivative-capable Packed .h5 bundle",
                        ),
                    )
                end
                push!(resolved_methods, explicit_method)
            else
                eligible =
                    [m for m in supported if !_template_requires_full_projector_geometry(q, m)]
                if :conventional in eligible
                    push!(resolved_methods, :conventional)
                elseif length(eligible) == 1
                    push!(resolved_methods, only(eligible))
                else
                    throw(
                        ArgumentError(
                            "multiple methods exist for $(q) ($(calculation)): $(join(canonical_method_name.(eligible), ", ")); specify --method explicitly",
                        ),
                    )
                end
            end
        end
        model_lines =
            String["source = \"wannier\"", "model_file = $(_template_json_escape(rel_model))"]
        if has_spin_current
            endswith(rel_model, "_tb.dat") || throw(
                ArgumentError(
                    "legacy text-TB spin-current relative path must end with \"_tb.dat\"; got $(rel_model)",
                ),
            )
            seed_rel = String(chopsuffix(rel_model, "_tb.dat"))
            isempty(basename(seed_rel)) && throw(
                ArgumentError(
                    "legacy text-TB spin-current seed stem must not be empty; got $(rel_model)",
                ),
            )
            push!(
                notes,
                "Spin-current calculations with text TB require the complete matched seed chain: seedname=\"$(seed_rel)\", $(seed_rel)_tb.dat, $(seed_rel).spn, $(seed_rel).chk, $(seed_rel).eig, and $(seed_rel).mmn (or a spin-velocity-capable Packed .h5 bundle).",
            )
            push!(model_lines, "# seedname = $(_template_json_escape(seed_rel))")
            push!(model_lines, "# spin_enabled = true")
            push!(model_lines, "# spin_file = $(_template_json_escape(seed_rel * ".spn"))")
            push!(model_lines, "# checkpoint_file = $(_template_json_escape(seed_rel * ".chk"))")
        elseif any(q -> is_zeeman_interband_quantum_geometry_quantity(q), quantities)
            push!(
                notes,
                "Zeeman interband geometry requires spin_enabled = true with spin_file and checkpoint_file (or a spin-capable Packed .h5 bundle).",
            )
            push!(model_lines, "# spin_enabled = true")
            push!(model_lines, "# spin_file = \"path/to/seed.spn\"")
            push!(model_lines, "# checkpoint_file = \"path/to/seed.chk\"")
        end
        if has_shc
            push!(
                notes,
                "Spin Hall conductivity with text TB supports input_semantics = \"defined_finite_model\" together with spin_enabled = true, spin_file, and checkpoint_file; complete_spin_velocity semantics require a six-operator Packed .h5 bundle with sHu/sIu provenance.",
            )
            if !has_spin_current
                push!(model_lines, "spin_enabled = true")
                push!(model_lines, "# spin_file = \"path/to/seed.spn\"")
                push!(model_lines, "# checkpoint_file = \"path/to/seed.chk\"")
            end
        end
        if any(q -> q == :orbital_magnetization, quantities)
            push!(
                notes,
                "Orbital magnetization with text TB supports input_semantics = \"defined_finite_model\"; full energy-overlap semantics require a qualified operator bundle.",
            )
        end
        return (
            source = "wannier",
            model_lines = model_lines,
            notes = notes,
            resolved_methods = resolved_methods,
            nonorthogonal = false,
            oam_finite_only = true,
            shc_finite_only = has_shc,
        )
    else
        throw(
            ArgumentError(
                "unsupported model format for --from-model: $(file_abs); supported inputs are Packed .h5 operator bundles, Wannier *_tb.dat/.dat files, nonorthogonal .scfout files, and localized sparse-CSR directories/files",
            ),
        )
    end
end

# Return the commented physical placeholder lines required for a single task quantity.
function _template_task_physics_placeholders(quantity::Symbol, calculation::Symbol)
    lines = String[]
    fermi_scan_line =
        calculation == :kslice ?
        "# fermi_energies_ev = [<single finite energy in eV>]  # KSlice requires one Fermi energy" :
        "# fermi_energies_ev = [<finite energy in eV>, ...]"
    photon_line =
        calculation == :kslice ?
        "# photon_energies_ev = [<single photon energy in eV>]  # KSlice requires one photon energy" :
        "# photon_energies_ev = [<photon energy in eV>, ...]"
    if quantity == :band_structure
        push!(lines, "# fermi_energy_ev = <finite real energy in eV>")
    elseif quantity in BERRY_MULTIPOLE_QUANTITIES
        push!(lines, fermi_scan_line)
        push!(lines, "# temperature_k = <finite nonnegative temperature in K>")
    elseif quantity == :intrinsic_ahc
        push!(lines, fermi_scan_line)
        push!(lines, "# temperature_k = 0.0  # intrinsic AHC requires zero temperature")
    elseif quantity == :spin_hall_conductivity
        push!(lines, fermi_scan_line)
        push!(lines, "# temperature_k = <finite nonnegative temperature in K>")
        push!(lines, "# broadening_ev = 0.0  # optional nonnegative DC Lorentzian broadening in eV")
    elseif quantity == :ac_spin_hall_conductivity
        push!(lines, photon_line)
        push!(lines, "# fermi_energy_ev = <finite real energy in eV>")
        push!(lines, "# temperature_k = <finite nonnegative temperature in K>")
        push!(lines, "# broadening_ev = <strictly positive broadening in eV>")
    elseif quantity in (:linear_transport, :orbital_magnetization)
        push!(lines, fermi_scan_line)
        push!(lines, "# temperature_k = <finite nonnegative temperature in K>")
    elseif quantity in (:photon_drag_shift_current, :photon_drag_injection_current)
        push!(lines, "# fermi_energy_ev = <finite real energy in eV>")
        push!(lines, "# temperature_k = <finite nonnegative temperature in K>")
        push!(lines, photon_line)
        push!(lines, "# photon_momentum_A_inverse = [<qx>, <qy>, <qz>]")
    elseif quantity == :linear_optical_response || quantity in OPTICAL_TASK_QUANTITIES
        push!(lines, "# fermi_energy_ev = <finite real energy in eV>")
        push!(lines, "# temperature_k = <finite nonnegative temperature in K>")
        push!(lines, photon_line)
    else
        # Pure geometry k-slice tasks: no mandatory physical axis unless occupied_sum is enabled.
        if calculation == :kslice
            push!(
                lines,
                "# Optional when observable.occupied_sum != \"none\": fermi_energy_ev, temperature_k",
            )
        end
    end
    return lines
end

# Return the commented task-specific structured control placeholders for a quantity.
function _template_task_control_placeholders(
    quantity::Symbol,
    nonorthogonal::Bool,
    oam_finite_only::Bool,
    shc_finite_only::Bool = false,
    shc_finite_is_text_tb::Bool = false,
)
    lines = String[]
    if quantity in (:linear_transport, :linear_optical_response)
        push!(
            lines,
            "# relaxation = { gamma_intra_ev = <positive eV>, gamma_inter_ev = <positive eV> }",
        )
        push!(
            lines,
            "# Note: if temperature_k = 0.0, also set [response.tasks.<id>.numerics] fs_kind and eta_fs_ev.",
        )
    elseif quantity in SPIN_HALL_QUANTITIES
        if shc_finite_only
            reason =
                shc_finite_is_text_tb ?
                "text TB provides H/r only (supply spin_file + checkpoint_file; complete_spin_velocity requires a 6-operator Packed .h5 bundle)" :
                "bundle provides S without SH/Sr/SHr"
            push!(lines, "# input_semantics = \"defined_finite_model\"  # $(reason)")
        else
            push!(
                lines,
                "# input_semantics = \"complete_spin_velocity\"  # or \"defined_finite_model\"",
            )
        end
    elseif quantity == :orbital_magnetization
        if nonorthogonal || oam_finite_only
            push!(lines, "# input_semantics = \"defined_finite_model\"")
        else
            push!(
                lines,
                "# input_semantics = \"defined_finite_model\"  # or \"projected_energy_overlap\" | \"direct_energy_overlap\"",
            )
        end
    elseif quantity in BERRY_MULTIPOLE_QUANTITIES
        push!(lines, "# relaxation_time_fs = <positive relaxation time in fs>")
        push!(lines, "# integral_form = \"fermi_surface\"  # or \"fermi_sea\"")
        push!(
            lines,
            "# Note: for integral_form = \"fermi_surface\" with temperature_k = 0.0, also set [response.tasks.<id>.numerics] eta_fs_ev > 0.",
        )
    elseif quantity == :second_harmonic_generation
        push!(lines, "# output = \"total\"  # or \"terms\" | \"both\"")
        push!(lines, "# response = \"conductivity\"  # or \"susceptibility\" | \"both\"")
    elseif quantity == :third_harmonic_generation
        push!(lines, "# formulation = \"regrouped\"  # or \"unregrouped\" | \"both\"")
        push!(lines, "# response = \"conductivity\"  # or \"susceptibility\" | \"both\"")
        push!(lines, "# output = \"total\"  # or \"terms\" | \"both\"")
    elseif quantity == :jerk_current
        push!(lines, "# projection = \"ordered\"  # or \"symmetric\" | \"antisymmetric\"")
    elseif quantity in EXTERNAL_METRIC_QUANTITIES && !nonorthogonal
        push!(
            lines,
            "# include_external = false  # true requires qualified full derivative-overlap provenance",
        )
    end
    return lines
end

# Return commented KSlice observable group placeholder lines matching TaskConfiguration._task_group_observation.
function _template_kslice_group_placeholders(definition::TaskDefinition)
    qty = definition.quantity
    policy = definition.band_policy
    optical_pair = qty in (
        QUANTITY_SHIFT_CURRENT,
        QUANTITY_INJECTION_CURRENT,
        QUANTITY_SHIFT_SPIN_CURRENT,
        QUANTITY_INJECTION_SPIN_CURRENT,
        QUANTITY_JERK_CURRENT,
    )
    if optical_pair
        return String["# groups = [[<source_band>, ...], [<target_band>, ...]]  # optional; omit for total response",]
    elseif qty in (QUANTITY_INTRINSIC_AHC, QUANTITY_ORBITAL_MAGNETIZATION)
        return String["# groups = [[<band_1>, ...]]  # optional single band group"]
    elseif qty in (
        QUANTITY_SECOND_HARMONIC_GENERATION,
        QUANTITY_THIRD_HARMONIC_GENERATION,
        QUANTITY_LINEAR_TRANSPORT,
        QUANTITY_LINEAR_OPTICAL_RESPONSE,
        QUANTITY_BERRY_CURVATURE_DIPOLE_CONDUCTIVITY,
        QUANTITY_BERRY_CURVATURE_QUADRUPOLE_CONDUCTIVITY,
        QUANTITY_SPIN_HALL_CONDUCTIVITY,
        QUANTITY_AC_SPIN_HALL_CONDUCTIVITY,
        QUANTITY_PHOTON_DRAG_SHIFT_CURRENT,
        QUANTITY_PHOTON_DRAG_INJECTION_CURRENT,
    )
        return String[]
    elseif qty == QUANTITY_HERMITIAN_CURVATURE_TENSOR ||
           policy == BAND_INTERBAND_GROUPS ||
           policy == BAND_PAIR
        return String["# groups = [[<band_1>, ...], [<band_2>, ...]]  # required: exactly two explicit band groups",]
    elseif policy == BAND_TRIPLE_GROUPS
        return String["# groups = [[<band_1>, ...], [<band_2>, ...], [<band_3>, ...]]  # required: exactly three explicit band groups",]
    elseif policy == BAND_TARGET_GROUP
        return String["# groups = [[<band_1>, ...]]  # required: explicit target band group(s)"]
    elseif policy == BAND_RESOLVED
        return String["# groups = [[<band_1>, ...]]  # or set occupied_sum = \"only\" with fermi_energy_ev and temperature_k",]
    end
    return String[]
end

# Classify the physical axis/temperature compatibility group so shared axes never depend on task order.
function _template_axis_group(quantity::Symbol)
    quantity == :band_structure && return :band
    quantity == :intrinsic_ahc && return :ahc_zero_t
    quantity in SPIN_HALL_QUANTITIES && return quantity
    quantity in (:linear_transport, :orbital_magnetization) && return :spectral
    quantity in BERRY_MULTIPOLE_QUANTITIES && return :spectral
    quantity in (:photon_drag_shift_current, :photon_drag_injection_current) && return :finite_q
    (quantity == :linear_optical_response || quantity in OPTICAL_TASK_QUANTITIES) && return :optical
    return :geometry
end

"""Write an intentionally incomplete physical template, with no fabricated occupation or energy axis."""
function write_task_input_template(
    path::AbstractString;
    workflow::AbstractString = "response",
    mode = nothing,
    tasks = nothing,
    method::Union{Nothing, AbstractString} = nothing,
    sampling::Union{Nothing, AbstractString} = nothing,
    source::Union{Nothing, AbstractString} = nothing,
    symmetry::Union{Nothing, AbstractString} = nothing,
    from_model::Union{Nothing, AbstractString} = nothing,
)
    raw_has_response_options =
        tasks !== nothing ||
        method !== nothing ||
        sampling !== nothing ||
        source !== nothing ||
        symmetry !== nothing ||
        from_model !== nothing
    bound_path = _bind_template_output_path(path)
    if workflow != "response"
        raw_has_response_options && throw(
            ArgumentError(
                "response template options (tasks, method, sampling, source, symmetry, from_model) require workflow = \"response\"",
            ),
        )
        _WORKFLOW_TEMPLATE_WRITER[] === nothing &&
            throw(ArgumentError("workflow template '$(workflow)' requires top-level WannierNLQG"))
        return _WORKFLOW_TEMPLATE_WRITER[](bound_path, workflow, mode)
    end
    mode === nothing || throw(ArgumentError("response templates do not accept workflow mode"))

    sym_cls = _classify_template_symmetry(symmetry)
    effective_symmetry = sym_cls.kind == :none ? (kind = :omitted, raw = nothing) : sym_cls
    symmetry_file_input = effective_symmetry.kind == :file ? effective_symmetry.raw : nothing
    _reject_template_input_alias(bound_path, (from_model, symmetry_file_input))

    has_response_options =
        tasks !== nothing ||
        method !== nothing ||
        sampling !== nothing ||
        source !== nothing ||
        effective_symmetry.kind != :omitted ||
        from_model !== nothing
    if !has_response_options
        return write_task_input_text(
            bound_path,
            """# WannierNLQG input schema $(TASK_INPUT_SCHEMA_VERSION).
# Fill every physical placeholder before run. check reports missing values.

[model]
source = "wannier"
# model_file = "path/to/model_tb.dat"  # relative to this file; lattice/position in Å

[response]
# fermi_energy_ev = <finite real energy in eV>
# temperature_k = <finite nonnegative temperature in K>
# photon_energies_ev = [<photon energy in eV>, ...]

[response.sampling]
kind = "bz_mesh"
# k_mesh = [<positive integer>, <positive integer>, <positive integer>]
# spatial_dimension = <1, 2 or 3 physical Cartesian axes>

[response.execution]
fourier_backend = "direct"  # explicit implementation selection, not a physical default
# Numerical defaults are obtained from the current task/method/model resolver.

[response.tasks.shift]
kind = "shift_current"
method = "Conventional"  # legality checked against the existing task registry

[output]
# output_root = "results"
""",
        )
    end

    if source !== nothing
        source in _TEMPLATE_SOURCE_KINDS || throw(
            ArgumentError(
                "source must be one of $(join(_TEMPLATE_SOURCE_KINDS, ", ")); got $(repr(source))",
            ),
        )
    end

    raw_tokens = tasks === nothing ? String["shift_current"] : _parse_template_task_tokens(tasks)
    quantities = Symbol[normalize_quantity(tok) for tok in raw_tokens]
    resolved_sampling = if sampling !== nothing
        _template_sampling_calculation(sampling)
        String(sampling)
    elseif all(q -> q == :band_structure, quantities)
        "k_path"
    elseif all(_template_implies_kslice(tok, q) for (tok, q) in zip(raw_tokens, quantities))
        "k_slice"
    else
        "bz_mesh"
    end
    calculation = _template_sampling_calculation(resolved_sampling)
    for (tok, q) in zip(raw_tokens, quantities)
        try
            validate_quantity_short_label_calculation(tok, q, calculation)
        catch err
            err isa ErrorException || rethrow()
            throw(ArgumentError(err.msg))
        end
        if q in SPIN_HALL_QUANTITIES && resolved_sampling == "k_region"
            throw(
                ArgumentError(
                    "task $(tok) ($(q)) is not supported with sampling k_region; supported samplings: bz_mesh, k_slice",
                ),
            )
        end
        supported = registry_supported_methods(q, calculation)
        if isempty(supported)
            alt_calcs = unique(
                calculation_symbol(def.calculation) for
                def in TASK_DEFINITIONS if quantity_symbol(def.quantity) == q
            )
            alt_samplings = String[]
            for c in alt_calcs, s in _template_calculation_samplings(c)
                s in alt_samplings || push!(alt_samplings, s)
            end
            hint =
                isempty(alt_samplings) ? "" : "; supported samplings: $(join(alt_samplings, ", "))"
            throw(
                ArgumentError(
                    "task $(tok) ($(q)) is not registered for sampling $(resolved_sampling) ($(calculation))$(hint)",
                ),
            )
        end
    end
    explicit_method_sym = method === nothing ? nothing : normalize_method(method)

    # Resolve model section and method recommendations (probing --from-model read-only if supplied).
    probe = if from_model !== nothing
        _probe_model_for_template(
            from_model;
            source_hint = source,
            quantities,
            explicit_method = explicit_method_sym,
            calculation,
            template_path = bound_path,
        )
    else
        eff_source = something(source, "wannier")
        nonorth = eff_source in ("openmx", "abacus")
        resolved_methods = Symbol[]
        for q in quantities
            supported = registry_supported_methods(q, calculation)
            eligible =
                nonorth ?
                [m for m in supported if _nonorthogonal_task_allowed(q, m, calculation)] :
                supported
            if explicit_method_sym !== nothing
                explicit_method_sym in supported || throw(
                    ArgumentError(
                        "method $(canonical_method_name(explicit_method_sym)) is not registered for $(q) ($(calculation)); supported: $(join(canonical_method_name.(supported), ", "))",
                    ),
                )
                explicit_method_sym in eligible || throw(
                    ArgumentError(
                        "source $(eff_source) does not support $(q) with method $(canonical_method_name(explicit_method_sym)) ($(calculation))",
                    ),
                )
                push!(resolved_methods, explicit_method_sym)
            else
                isempty(eligible) && throw(
                    ArgumentError("source $(eff_source) does not support $(q) ($(calculation))"),
                )
                if :conventional in eligible
                    push!(resolved_methods, :conventional)
                elseif length(eligible) == 1
                    push!(resolved_methods, only(eligible))
                else
                    throw(
                        ArgumentError(
                            "multiple methods exist for $(q) ($(calculation)): $(join(canonical_method_name.(eligible), ", ")); specify --method explicitly",
                        ),
                    )
                end
            end
        end
        model_lines = if eff_source == "wannier"
            if any(q -> q in SPIN_HALL_QUANTITIES, quantities)
                String[
                    "source = \"wannier\"",
                    "# real_space_operator_bundle_file = \"path/to/model.h5\"  # six-operator Packed HDF5 bundle required for complete_spin_velocity; or model_file + spin_enabled/spin_file/checkpoint_file with input_semantics = \"defined_finite_model\"",
                ]
            else
                String[
                    "source = \"wannier\"",
                    "# model_file = \"path/to/model_tb.dat\"  # or real_space_operator_bundle_file = \"path/to/model.h5\"",
                ]
            end
        elseif eff_source == "openmx"
            String[
                "source = \"openmx\"",
                "# model_file = \"path/to/model.scfout\"",
                "# format_version = \"scfout_v3\"  # or \"3.8\" (scalar only)",
                "# byte_order = \"little\"  # or \"big\"",
            ]
        elseif eff_source == "abacus"
            String[
                "source = \"abacus\"",
                "# model_dir = \"path/to/csr_case\"  # directory with STRU and OUT.*/ (or data-HR-sparse_SPIN0.csr)",
                "# orbital_order = \"canonical_real_sh\"  # Condon-Shortley real-SH phase transform (requires .orb); or \"abacus_native\"",
                "# unit_convention = \"abacus_native\"  # or \"codata_2018_ry_bohr\"",
                "# operator_scope = \"hamiltonian_overlap_position\"  # or \"hamiltonian_overlap\" for H/S-only Band KPath",
            ]
        else
            String[
                "source = \"julia\"",
                "# identity = \"caller-declared-model-id\"  # supply actual AbstractNativeModelInput via Julia API",
            ]
        end
        (
            source = eff_source,
            model_lines = model_lines,
            notes = String[],
            resolved_methods = resolved_methods,
            nonorthogonal = nonorth,
            oam_finite_only = nonorth,
            shc_finite_only = false,
        )
    end

    # Validate --symmetry compatibility (symmetry == "none" was normalized to :omitted above).
    symmetry_active_request = effective_symmetry.kind != :omitted
    if symmetry_active_request
        resolved_sampling == "k_path" &&
            throw(ArgumentError("response symmetry is not supported for k_path / band_structure"))
        probe.nonorthogonal && throw(
            ArgumentError(
                "response symmetry is unsupported for nonorthogonal models; run on the full mesh or omit --symmetry",
            ),
        )
        for (q, m) in zip(quantities, probe.resolved_methods)
            (q, m, calculation) in RESPONSE_SYMMETRY_SUPPORTED_TASKS || throw(
                ArgumentError(
                    "response symmetry does not support task $(q) with method $(canonical_method_name(m)) ($(calculation))",
                ),
            )
        end
    end

    task_ids = _template_task_ids(quantities)
    axis_groups = [_template_axis_group(q) for q in quantities]
    use_shared_axes = length(unique(axis_groups)) == 1 && first(axis_groups) != :geometry
    buf = IOBuffer()
    println(buf, "# WannierNLQG input schema $(TASK_INPUT_SCHEMA_VERSION).")
    println(buf, "# Fill every physical placeholder before run. check reports missing values.")
    for note in probe.notes
        println(buf, "# ", note)
    end
    println(buf)
    println(buf, "[model]")
    for line in probe.model_lines
        println(buf, line)
    end
    println(buf)
    println(buf, "[response]")
    if use_shared_axes
        for line in _template_task_physics_placeholders(first(quantities), calculation)
            println(buf, line)
        end
    elseif length(quantities) == 1
        println(
            buf,
            "# Fill the commented physical placeholders inside [response.tasks.$(only(task_ids))] below.",
        )
    else
        println(
            buf,
            "# Tasks use distinct physical axes or temperature constraints; fill the commented physical placeholders inside each [response.tasks.<id>] section.",
        )
    end
    println(buf)
    println(buf, "[response.sampling]")
    println(buf, "kind = $(_template_json_escape(resolved_sampling))")
    if resolved_sampling == "bz_mesh"
        println(buf, "# spatial_dimension = <1, 2 or 3 physical Cartesian axes>")
        println(
            buf,
            "# k_mesh = [<positive integer>, ...]  # 1/2/3 entries matching spatial_dimension (a 2-entry [N1, N2] mesh is also supported with spatial_dimension = 3)",
        )
    elseif resolved_sampling == "k_slice"
        println(buf, "# spatial_dimension = <2 or 3 physical Cartesian axes>")
        println(buf, "# k_mesh = [<positive integer>, <positive integer>]")
        println(buf, "# origin = [0.0, 0.0, 0.0]")
        println(buf, "# vector_1 = [1.0, 0.0, 0.0]")
        println(buf, "# vector_2 = [0.0, 1.0, 0.0]")
    elseif resolved_sampling == "k_region"
        println(buf, "# spatial_dimension = <1, 2 or 3 physical Cartesian axes>")
        println(buf, "# k_mesh = [<positive integer>, ...]  # length must equal spatial_dimension")
        println(
            buf,
            "# lower = [<k_min>, ...]  # length must equal spatial_dimension (inverse Angstrom)",
        )
        println(
            buf,
            "# upper = [<k_max>, ...]  # length must equal spatial_dimension (inverse Angstrom)",
        )
    else
        println(buf, "# kpoints_per_segment = 21")
        println(
            buf,
            "# Uncomment the entire [response.sampling.nodes] block together to define a manual k-path:",
        )
        println(buf, "# [response.sampling.nodes]")
        println(buf, "# label = [\"G\", \"X\"]")
        println(buf, "# fractional_coordinates = [[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]]")
    end
    println(buf)
    println(buf, "[response.execution]")
    println(
        buf,
        "fourier_backend = \"direct\"  # explicit implementation selection, not a physical default",
    )
    if symmetry_active_request
        explanation_only = resolved_sampling in ("k_slice", "k_region")
        if effective_symmetry.kind in (:reduced, :full)
            mode_str = String(effective_symmetry.kind)
            println(
                buf,
                "# Symmetry is NOT active yet. Uncomment ALL THREE lines below together to activate \"$(mode_str)\" mode:",
            )
            if explanation_only
                println(
                    buf,
                    "# Note: $(resolved_sampling) uses response symmetry as explanation/reporting only (not IBZ mesh reduction).",
                )
            else
                println(
                    buf,
                    "# Note: bz_mesh supports numerical IBZ k-mesh reduction in \"reduced\" mode; \"full\" mode records symmetry explanation/reporting only without numerical projection.",
                )
            end
            println(buf, "# response_symmetry_file = \"path/to/response_symmetry.json\"")
            println(buf, "# response_symmetry_kmesh_mode = $(_template_json_escape(mode_str))")
            println(buf, "# response_symmetry_report_enabled = true")
        else
            rel_sym = _template_relative_path(effective_symmetry.raw, bound_path)
            eff_mode = explanation_only ? "full" : "reduced"
            if explanation_only
                println(
                    buf,
                    "# Note: $(resolved_sampling) uses response symmetry as explanation/reporting only (mode = \"full\").",
                )
            else
                println(
                    buf,
                    "# Note: bz_mesh applies numerical IBZ k-mesh reduction in \"reduced\" mode.",
                )
            end
            println(buf, "response_symmetry_file = $(_template_json_escape(rel_sym))")
            println(buf, "response_symmetry_kmesh_mode = $(_template_json_escape(eff_mode))")
            println(buf, "response_symmetry_report_enabled = true")
        end
    end
    println(buf, "# Numerical defaults are obtained from the current task/method/model resolver.")
    for (id, q, m) in zip(task_ids, quantities, probe.resolved_methods)
        println(buf)
        println(buf, "[response.tasks.$(id)]")
        println(buf, "kind = $(_template_json_escape(String(q)))")
        println(buf, "method = $(_template_json_escape(canonical_method_name(m)))")
        if !use_shared_axes
            for line in _template_task_physics_placeholders(q, calculation)
                println(buf, line)
            end
        end
        shc_finite_is_text_tb = any(l -> startswith(l, "model_file = "), probe.model_lines)
        for line in _template_task_control_placeholders(
            q,
            probe.nonorthogonal,
            probe.oam_finite_only,
            probe.shc_finite_only,
            shc_finite_is_text_tb,
        )
            println(buf, line)
        end
        if resolved_sampling == "k_slice"
            def = task_definition(q, m, calculation)
            rank = def === nothing ? 3 : Int(def.tensor_rank)
            comp_line = if q in SPIN_HALL_QUANTITIES
                "# component = [<alpha 1..d>, <beta 1..d>, <gamma 1..3>]  # [spin-current, electric-field, spin-polarization]; in 2D alpha,beta in 1..2 and gamma in 1..3"
            else
                comp_placeholder = "[" * join(fill("<axis 1..3>", rank), ", ") * "]"
                "# component = $(comp_placeholder)"
            end
            group_lines = def === nothing ? String[] : _template_kslice_group_placeholders(def)
            println(
                buf,
                "# Uncomment the observable block below and fill required fields before run:",
            )
            println(buf, "# [response.tasks.$(id).observable]")
            println(buf, "# kind = \"kslice\"")
            println(buf, comp_line)
            for gl in group_lines
                println(buf, gl)
            end
        end
    end
    println(buf)
    println(buf, "[output]")
    println(buf, "# output_root = \"results\"")
    return write_task_input_text(bound_path, String(take!(buf)))
end

"""
    init_template(path; overwrite = false, workflow = "response", mode = nothing,
                  tasks = nothing, method = nothing, sampling = nothing,
                  source = nothing, symmetry = nothing, from_model = nothing)

Create a schema-faithful WannierNLQG TOML input template at `path` without
fabricating physical defaults (such as Fermi energy, temperature, photon energies,
or k-mesh sizes).

Refuses to overwrite an existing file unless `overwrite = true`, and unconditionally
refuses to overwrite any existing directory or input model/symmetry artifact
supplied via `from_model` or `symmetry`.
"""
function init_template(
    path::AbstractString;
    overwrite::Bool = false,
    workflow::AbstractString = "response",
    mode = nothing,
    tasks = nothing,
    method::Union{Nothing, AbstractString} = nothing,
    sampling::Union{Nothing, AbstractString} = nothing,
    source::Union{Nothing, AbstractString} = nothing,
    symmetry::Union{Nothing, AbstractString} = nothing,
    from_model::Union{Nothing, AbstractString} = nothing,
)
    bound_path = _bind_template_output_path(path)
    sym_cls =
        workflow == "response" ? _classify_template_symmetry(symmetry) :
        (kind = :omitted, raw = nothing)
    symmetry_file_input = sym_cls.kind == :file ? sym_cls.raw : nothing
    _reject_template_input_alias(bound_path, (from_model, symmetry_file_input))
    if !overwrite && (ispath(bound_path) || islink(bound_path))
        throw(ArgumentError("init_template refuses to overwrite an existing path: $(bound_path)"))
    end
    return write_task_input_template(
        bound_path;
        workflow,
        mode,
        tasks,
        method,
        sampling,
        source,
        symmetry,
        from_model,
    )
end
