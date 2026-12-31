# File-backed TOML adapter for sparse-CSR localized inputs (`source = "abacus"`).
# Parsing, real-SH normalization, and physical admission remain in `WannierNLQGBase.IO`.
const _ABACUS_TEXT_KEYS = (
    "source",
    "model_dir",
    "stru_file",
    "hr_file",
    "hr_spin1_file",
    "sr_file",
    "rr_file",
    "orbital_files",
    "nspin",
    "magnetic_state",
    "spin_orbit_coupling",
    "operator_scope",
    "orbital_order",
    "unit_convention",
    "wannier_center_convention",
    "retain_raw",
    "max_file_bytes",
    "max_model_bytes",
    "metric_relative_floor",
    "representation_tolerance",
    "hamiltonian_representation_tolerance_ev",
    "overlap_representation_tolerance",
    "position_translation_tolerance_angstrom",
)

# Resolve one existing file or directory path against base_dir without lexical '..' folding.
function _abacus_resolve_text_path(
    base_dir::AbstractString,
    raw_value,
    label::AbstractString;
    allow_dir::Bool = false,
)
    raw = _task_input_string(raw_value, label)
    isempty(strip(raw)) && throw(ArgumentError("$label must not be empty."))
    unfolded = isabspath(raw) ? raw : joinpath(base_dir, raw)
    if allow_dir
        ispath(unfolded) || throw(ArgumentError("localized CSR $label does not exist: $unfolded"))
    else
        isfile(unfolded) || throw(ArgumentError("localized CSR $label does not exist: $unfolded"))
    end
    return realpath(unfolded)
end

# Parse explicit sparse-CSR source settings and record missing spin/path fields without guessing physical state.
function _task_input_abacus(table, records, pending, base_dir; model = nothing)
    model === nothing || throw(ArgumentError("A Julia model cannot override source=abacus."))
    _task_input_keys(table, _ABACUS_TEXT_KEYS, "model")
    effective = Dict{String, Any}(table)

    # Validate all supplied independent scalar, enum, boolean, and budget settings BEFORE pending checks.
    kwargs = Dict{Symbol, Any}()
    symbolic = ("operator_scope", "orbital_order", "unit_convention", "magnetic_state")
    for (key, value) in table
        key in (
            "source",
            "model_dir",
            "stru_file",
            "hr_file",
            "hr_spin1_file",
            "sr_file",
            "rr_file",
            "orbital_files",
        ) && continue
        if key in symbolic
            kwargs[Symbol(key)] = Symbol(_task_input_string(value, "model.$key"))
        elseif key == "nspin"
            value isa Integer && !(value isa Bool) && value in (1, 2, 4) ||
                throw(ArgumentError("model.nspin must be 1, 2, or 4."))
            kwargs[:nspin] = Int(value)
        elseif key in ("spin_orbit_coupling", "retain_raw")
            value isa Bool || throw(ArgumentError("model.$key must be Boolean."))
            kwargs[Symbol(key)] = value
        elseif key in ("max_file_bytes", "max_model_bytes")
            value isa Integer && !(value isa Bool) && value > 0 ||
                throw(ArgumentError("model.$key must be a positive integer."))
            kwargs[Symbol(key)] = Int(value)
        elseif key in (
            "metric_relative_floor",
            "representation_tolerance",
            "hamiltonian_representation_tolerance_ev",
            "overlap_representation_tolerance",
            "position_translation_tolerance_angstrom",
        )
            value isa Real && !(value isa Bool) && isfinite(value) ||
                throw(ArgumentError("model.$key must be a finite real number."))
            kwargs[Symbol(key)] = value
        else
            kwargs[Symbol(key)] = _task_input_string(value, "model.$key")
        end
    end

    if haskey(kwargs, :operator_scope)
        kwargs[:operator_scope] in (:hamiltonian_overlap, :hamiltonian_overlap_position) ||
            throw(ArgumentError("unsupported imported operator scope"))
        if kwargs[:operator_scope] == :hamiltonian_overlap && haskey(table, "rr_file")
            throw(
                ArgumentError(
                    "operator_scope=hamiltonian_overlap cannot be combined with explicit rr_file",
                ),
            )
        end
    end
    if haskey(kwargs, :orbital_order)
        kwargs[:orbital_order] in (:canonical_real_sh, :abacus_native) ||
            throw(ArgumentError("orbital_order must be canonical_real_sh or abacus_native"))
    end
    if haskey(kwargs, :unit_convention)
        kwargs[:unit_convention] in (:abacus_native, :codata_2018_ry_bohr) ||
            throw(ArgumentError("unit_convention must be abacus_native or codata_2018_ry_bohr"))
    end
    if haskey(kwargs, :magnetic_state)
        kwargs[:magnetic_state] in (:nonmagnetic, :collinear, :noncollinear) ||
            throw(ArgumentError("unsupported declared magnetic state"))
    end
    if haskey(kwargs, :wannier_center_convention)
        kwargs[:wannier_center_convention] in ("Convention_I", "Convention_II") ||
            throw(ArgumentError("unsupported localized Bloch convention"))
    end
    if haskey(kwargs, :metric_relative_floor)
        0 < kwargs[:metric_relative_floor] < 1 ||
            throw(ArgumentError("metric_relative_floor must be finite and in (0,1)"))
    end
    for tol_key in (
        :representation_tolerance,
        :hamiltonian_representation_tolerance_ev,
        :overlap_representation_tolerance,
        :position_translation_tolerance_angstrom,
    )
        if haskey(kwargs, tol_key)
            kwargs[tol_key] >= 0 || throw(ArgumentError("model.$(tol_key) must be nonnegative."))
        end
    end

    has_entry = haskey(table, "model_dir") || haskey(table, "hr_file")
    if !has_entry
        _task_input_missing!(
            pending,
            records,
            "model.model_dir";
            reason = "Supply model_dir (case or OUT.* directory) or explicit hr_file.",
        )
        return nothing, effective
    end

    entry_path =
        haskey(table, "model_dir") ?
        _abacus_resolve_text_path(
            base_dir,
            table["model_dir"],
            "model.model_dir";
            allow_dir = true,
        ) :
        _abacus_resolve_text_path(base_dir, table["hr_file"], "model.hr_file"; allow_dir = false)

    for key in ("stru_file", "hr_file", "hr_spin1_file", "sr_file", "rr_file")
        haskey(table, key) || continue
        kwargs[Symbol(key)] =
            _abacus_resolve_text_path(base_dir, table[key], "model.$key"; allow_dir = false)
    end
    if haskey(table, "orbital_files")
        raw_orbs = table["orbital_files"]
        raw_orbs isa AbstractVector ||
            throw(ArgumentError("model.orbital_files must be an array of file paths."))
        isempty(raw_orbs) &&
            throw(ArgumentError("model.orbital_files must not be empty when supplied."))
        kwargs[:orbital_files] = String[
            _abacus_resolve_text_path(
                base_dir,
                item,
                "model.orbital_files[$idx]";
                allow_dir = false,
            ) for (idx, item) in enumerate(raw_orbs)
        ]
    end

    probe_limit = get(kwargs, :max_file_bytes, 128 * 2^20)
    want_rr = get(kwargs, :operator_scope, nothing) != :hamiltonian_overlap
    meta = _probe_abacus_localized_metadata(
        entry_path;
        stru_file = get(kwargs, :stru_file, nothing),
        hr_file = get(kwargs, :hr_file, nothing),
        hr_spin1_file = get(kwargs, :hr_spin1_file, nothing),
        sr_file = get(kwargs, :sr_file, nothing),
        rr_file = want_rr ? get(kwargs, :rr_file, nothing) : nothing,
        orbital_files = get(kwargs, :orbital_files, nothing),
        nspin = get(kwargs, :nspin, nothing),
        unit_convention = get(kwargs, :unit_convention, :abacus_native),
        max_file_bytes = probe_limit,
        include_rr = want_rr,
    )

    if get(kwargs, :operator_scope, nothing) == :hamiltonian_overlap_position &&
       !meta.has_position_r
        throw(
            ArgumentError(
                "operator_scope=hamiltonian_overlap_position requires data-rR-sparse.csr, which was not found",
            ),
        )
    end
    if meta.nspin == 1
        if get(kwargs, :magnetic_state, :nonmagnetic) != :nonmagnetic ||
           get(kwargs, :spin_orbit_coupling, false) === true
            throw(
                ArgumentError(
                    "nspin=1 (spinless) requires magnetic_state=nonmagnetic and spin_orbit_coupling=false",
                ),
            )
        end
    else
        if meta.nspin == 2
            get(kwargs, :spin_orbit_coupling, false) === true &&
                throw(ArgumentError("SOC requires nspin=4 spinor format, not collinear nspin=2"))
            get(kwargs, :magnetic_state, nothing) == :noncollinear &&
                throw(ArgumentError("noncollinear magnetism requires nspin=4 spinor format"))
        end
        missing_spin_fields = false
        for key in ("magnetic_state", "spin_orbit_coupling")
            if !haskey(table, key)
                _task_input_missing!(
                    pending,
                    records,
                    "model.$key";
                    reason = "Spinful localized CSR nspin=$(meta.nspin) input requires explicit $key.",
                )
                missing_spin_fields = true
            end
        end
        if missing_spin_fields
            effective["hr_file"] = meta.hr_file
            effective["sr_file"] = meta.sr_file
            effective["stru_file"] = meta.stru_file
            effective["nspin"] = meta.nspin
            return nothing, effective
        end
    end

    input = read_abacus_localized_input(entry_path; kwargs...)
    p = input.parameters
    effective = Dict{String, Any}(
        "source" => "abacus",
        "stru_file" => meta.stru_file,
        "hr_file" => meta.hr_file,
        "sr_file" => meta.sr_file,
        "nspin" => p.nspin,
        "magnetic_state" => string(p.magnetic_state),
        "spin_orbit_coupling" => p.spin_orbit_coupling,
        "operator_scope" => (
            p.position_operator_admitted ? "hamiltonian_overlap_position" : "hamiltonian_overlap"
        ),
        "orbital_order" => string(p.orbital_order),
        "unit_convention" => string(p.unit_convention),
        "wannier_center_convention" => p.wannier_center_convention,
        "retain_raw" => input.model.raw_arrays_retained,
        "metric_relative_floor" => input.model.metric_relative_floor,
        "hamiltonian_representation_tolerance_ev" => p.hamiltonian_representation_tolerance_ev,
        "overlap_representation_tolerance" => p.overlap_representation_tolerance,
        "position_translation_tolerance_angstrom" => p.position_translation_tolerance_angstrom,
    )
    # Record model_dir only when it does not contain a conflicting root data-HR-sparse_SPIN0.csr.
    root_hr = joinpath(meta.case_dir, "data-HR-sparse_SPIN0.csr")
    if meta.case_dir == meta.out_dir ||
       !isfile(root_hr) ||
       Base.Filesystem.samefile(root_hr, meta.hr_file)
        effective["model_dir"] = meta.case_dir
    end
    meta.hr_spin1_file === nothing || (effective["hr_spin1_file"] = meta.hr_spin1_file)
    if p.position_operator_admitted && meta.rr_file !== nothing
        effective["rr_file"] = meta.rr_file
    end
    if meta.orbital_files_available
        effective["orbital_files"] = copy(meta.orbital_files)
    end
    for budget_key in ("max_file_bytes", "max_model_bytes")
        haskey(kwargs, Symbol(budget_key)) && (effective[budget_key] = kwargs[Symbol(budget_key)])
    end
    for (key, value) in effective
        key == "source" && continue
        _task_input_record!(
            records,
            "model.$key",
            value,
            haskey(table, key) ? "USER" : "DERIVED",
            "Localized CSR reader",
            "Resolved localized NAO CSR reader contract; no fabricated physical defaults.",
        )
    end
    return input, effective
end
