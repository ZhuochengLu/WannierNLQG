const HAMILTONIAN_SYMMETRY_SPEC = RealSpaceOperatorSymmetrySpec(REAL_SPACE_HAMILTONIAN, 0, 1, 1)
const POSITION_SYMMETRY_SPEC = RealSpaceOperatorSymmetrySpec(REAL_SPACE_POSITION, 1, -1, 1)
const SPIN_SYMMETRY_SPEC = RealSpaceOperatorSymmetrySpec(REAL_SPACE_SPIN, 1, 1, -1)
const SPIN_HAMILTONIAN_SYMMETRY_SPEC =
    RealSpaceOperatorSymmetrySpec(REAL_SPACE_SPIN_TIMES_HAMILTONIAN, 1, 1, -1)
const SPIN_POSITION_SYMMETRY_SPEC =
    RealSpaceOperatorSymmetrySpec(REAL_SPACE_SPIN_TIMES_POSITION, 2, -1, -1)
const SPIN_HAMILTONIAN_POSITION_SYMMETRY_SPEC =
    RealSpaceOperatorSymmetrySpec(REAL_SPACE_SPIN_TIMES_HAMILTONIAN_POSITION, 2, -1, -1)
const HAMILTONIAN_WEIGHTED_CONNECTION_SYMMETRY_SPEC =
    RealSpaceOperatorSymmetrySpec(REAL_SPACE_HAMILTONIAN_WEIGHTED_CONNECTION, 1, -1, 1)
const HAMILTONIAN_WEIGHTED_AXIAL_DERIVATIVE_OVERLAP_SYMMETRY_SPEC = RealSpaceOperatorSymmetrySpec(
    REAL_SPACE_HAMILTONIAN_WEIGHTED_AXIAL_DERIVATIVE_OVERLAP,
    1,
    1,
    -1,
)
const DERIVATIVE_OVERLAP_TENSOR_SYMMETRY_SPEC =
    RealSpaceOperatorSymmetrySpec(REAL_SPACE_DERIVATIVE_OVERLAP_TENSOR, 2, 1, 1)
const AXIAL_DERIVATIVE_OVERLAP_SYMMETRY_SPEC =
    RealSpaceOperatorSymmetrySpec(REAL_SPACE_AXIAL_DERIVATIVE_OVERLAP, 1, 1, -1)
const SYMMETRIC_DERIVATIVE_OVERLAP_SYMMETRY_SPEC =
    RealSpaceOperatorSymmetrySpec(REAL_SPACE_SYMMETRIC_DERIVATIVE_OVERLAP, 2, 1, 1)

const WANNIER_DERIVATIVE_SYMMETRY_SPECS = Dict(
    REAL_SPACE_HAMILTONIAN_WEIGHTED_CONNECTION => HAMILTONIAN_WEIGHTED_CONNECTION_SYMMETRY_SPEC,
    REAL_SPACE_HAMILTONIAN_WEIGHTED_AXIAL_DERIVATIVE_OVERLAP =>
        HAMILTONIAN_WEIGHTED_AXIAL_DERIVATIVE_OVERLAP_SYMMETRY_SPEC,
    REAL_SPACE_DERIVATIVE_OVERLAP_TENSOR => DERIVATIVE_OVERLAP_TENSOR_SYMMETRY_SPEC,
    REAL_SPACE_AXIAL_DERIVATIVE_OVERLAP => AXIAL_DERIVATIVE_OVERLAP_SYMMETRY_SPEC,
    REAL_SPACE_SYMMETRIC_DERIVATIVE_OVERLAP => SYMMETRIC_DERIVATIVE_OVERLAP_SYMMETRY_SPEC,
)

const SPIN_FAMILY_SYMMETRY_SPECS = Dict(
    REAL_SPACE_SPIN => SPIN_SYMMETRY_SPEC,
    REAL_SPACE_SPIN_TIMES_HAMILTONIAN => SPIN_HAMILTONIAN_SYMMETRY_SPEC,
    REAL_SPACE_SPIN_TIMES_POSITION => SPIN_POSITION_SYMMETRY_SPEC,
    REAL_SPACE_SPIN_TIMES_HAMILTONIAN_POSITION => SPIN_HAMILTONIAN_POSITION_SYMMETRY_SPEC,
)

const SYMMETRIZATION_OPERATOR_PROFILE_ASSEMBLY_ALGORITHM_VERSION = "WannierNLQG.symmetrization_operator_profile/1.0"
const SYMMETRIZATION_PAIR_WIGNER_SEITZ_STORAGE_POLICY = "PAIR_DEPENDENT_MINIMUM_DISTANCE_UNIT_DEGENERACY"

const SPIN_VELOCITY_OPERATOR_KINDS = (
    REAL_SPACE_SPIN,
    REAL_SPACE_SPIN_TIMES_HAMILTONIAN,
    REAL_SPACE_SPIN_TIMES_POSITION,
    REAL_SPACE_SPIN_TIMES_HAMILTONIAN_POSITION,
)

# Normalize one required Julia path at workflow entry.
function _required_workflow_path(path::AbstractString, field::AbstractString)
    isempty(strip(path)) && throw(ArgumentError("$(field) must not be empty"))
    return normpath(abspath(path))
end

# Normalize one optional Julia path at workflow entry.
function _optional_workflow_path(path::Union{Nothing, AbstractString}, field::AbstractString)
    path === nothing && return nothing
    return _required_workflow_path(path, field)
end

# Require one finite strictly positive tolerance.
function _positive_tolerance(value::Float64, field::AbstractString)
    isfinite(value) && value > 0.0 || throw(ArgumentError("$(field) must be finite and positive"))
    return value
end

# Require one finite nonnegative tolerance.
function _nonnegative_tolerance(value::Float64, field::AbstractString)
    isfinite(value) && value >= 0.0 ||
        throw(ArgumentError("$(field) must be finite and nonnegative"))
    return value
end

# Validate configured operation indices before reading scientific inputs.
function _validate_configured_operation_indices(configured::Union{Nothing, Vector{Int}})
    configured === nothing && return nothing
    isempty(configured) && throw(ArgumentError("operation_indices must not be empty"))
    length(unique(configured)) == length(configured) ||
        throw(ArgumentError("operation_indices contains duplicates"))
    all(index -> index >= 1, configured) ||
        throw(ArgumentError("operation_indices uses one-based Julia indices"))
    return nothing
end

# Validate selected indices against the detected operation count.
function _selected_operation_indices(
    configured::Union{Nothing, Vector{Int}},
    num_operations::Int;
    prevalidated::Bool = false,
)
    prevalidated || _validate_configured_operation_indices(configured)
    selected_operation_indices =
        configured === nothing ? collect(1:num_operations) : copy(configured)
    all(index -> 1 <= index <= num_operations, selected_operation_indices) ||
        throw(ArgumentError("operation_indices uses one-based Julia indices and is out of range"))
    return selected_operation_indices
end

# Validate exactly one explicitly selected magnetic-moment provider.
function _validate_magnetic_config(magnetic::Union{Nothing, MagneticMomentConfig})
    magnetic === nothing && return nothing
    _positive_tolerance(magnetic.mapping_tolerance, "magnetic.mapping_tolerance")
    if magnetic.source in (:qe, :vasp)
        magnetic.file === nothing &&
            throw(ArgumentError("magnetic source=$(magnetic.source) requires file"))
        _required_workflow_path(magnetic.file, "magnetic.file")
        magnetic.moments_cartesian === nothing || throw(
            ArgumentError("magnetic source=$(magnetic.source) does not accept moments_cartesian"),
        )
    elseif magnetic.source == :cartesian
        magnetic.file === nothing ||
            throw(ArgumentError("magnetic source=:cartesian does not accept file"))
        magnetic.collinear_axis_cartesian === nothing || throw(
            ArgumentError("magnetic source=:cartesian does not accept collinear_axis_cartesian"),
        )
        magnetic.moments_cartesian === nothing &&
            throw(ArgumentError("magnetic source=:cartesian requires moments_cartesian"))
        size(magnetic.moments_cartesian, 1) == 3 ||
            throw(ArgumentError("moments_cartesian must have size (3, num_atoms)"))
        all(isfinite, magnetic.moments_cartesian) ||
            throw(ArgumentError("moments_cartesian contains non-finite values"))
    else
        throw(ArgumentError("magnetic.source must be :qe, :vasp, or :cartesian"))
    end
    return nothing
end

# Load exactly one explicitly selected magnetic-moment provider.
function _configured_magnetic_moments(
    magnetic::Union{Nothing, MagneticMomentConfig},
    input::Union{WannierWinData, CrystalStructure},
)
    magnetic === nothing && return nothing
    axis =
        magnetic.collinear_axis_cartesian === nothing ? nothing :
        collect(magnetic.collinear_axis_cartesian)
    moments = if magnetic.source == :qe
        path = _required_workflow_path(something(magnetic.file), "magnetic.file")
        read_qe_magnetic_moments(
            path,
            input;
            collinear_axis_cartesian = axis,
            tolerance = magnetic.mapping_tolerance,
        )
    elseif magnetic.source == :vasp
        path = _required_workflow_path(something(magnetic.file), "magnetic.file")
        read_vasp_magnetic_moments(path, input; collinear_axis_cartesian = axis)
    else
        read_config_magnetic_moments(something(magnetic.moments_cartesian), input)
    end
    maximum(abs, moments) > 0.0 || throw(
        ArgumentError("explicit magnetic source contains only zero moments; omit magnetic instead"),
    )
    return moments
end

# Reuse the same validated physical provider for WIN-free owned structures.
function _owned_projection_magnetic_moments(magnetic, structure::CrystalStructure)
    _validate_magnetic_config(magnetic)
    return _configured_magnetic_moments(magnetic, structure)
end

# Infer one complete operator profile from explicitly supplied auxiliary inputs.
function _configured_operator_families(config::SymmetrizationConfig)
    has_checkpoint = config.chk_file !== nothing
    has_eigenvalues = config.eig_file !== nothing
    has_overlaps = config.mmn_file !== nothing
    has_spin = config.spn_file !== nothing
    has_eigenvalues == has_overlaps ||
        throw(ArgumentError("eig_file and mmn_file must be provided together"))
    (has_eigenvalues || has_spin) &&
        !has_checkpoint &&
        throw(ArgumentError("derivative or spin inputs require chk_file"))
    has_checkpoint &&
        !(has_eigenvalues || has_spin) &&
        throw(ArgumentError("chk_file alone does not define a complete operator profile"))
    has_eigenvalues &&
        has_spin &&
        throw(
            ArgumentError(
                "LEGACY_FULL_PROFILE_REMOVED: schema-6 :full requires formal uIu/uHu/sIu/sHu " *
                "generators and provenance; use the Wannierization profile=:full workflow",
            ),
        )
    profile = if !has_checkpoint
        :hamiltonian_position
    elseif has_eigenvalues
        :derivative
    else
        :hamiltonian_position_spin
    end
    selected_operator_kinds = collect(OPERATOR_PROFILE_INVENTORIES[profile])
    derivative_operator_kinds =
        [kind for kind in WANNIER_DERIVATIVE_OPERATOR_KINDS if kind in selected_operator_kinds]
    spin_operator_kinds =
        [kind for kind in SPIN_VELOCITY_OPERATOR_KINDS if kind in selected_operator_kinds]
    velocity_requested = any(kind -> kind != REAL_SPACE_SPIN, spin_operator_kinds)
    return (
        profile = profile,
        selected_operator_kinds = selected_operator_kinds,
        derivative = derivative_operator_kinds,
        spin = spin_operator_kinds,
        spin_velocity = velocity_requested,
    )
end

# Resolve the nearest existing ancestor directory and remaining prospective tail components
# using POSIX symlink-before-'..' traversal (never pre-collapsing '..' before realpath).
function _existing_ancestor_and_tail(path::AbstractString)
    raw = String(path)
    isempty(raw) && throw(ArgumentError("path must not be empty"))
    unfolded = isabspath(raw) ? raw : joinpath(pwd(), raw)
    ispath(unfolded) && return realpath(unfolded), String[]
    parts = splitpath(unfolded)
    isempty(parts) && throw(ArgumentError("path must not be empty"))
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

# Canonicalize an existing or prospective path through the nearest existing ancestor directory.
function _canonical_path_for_identity(path::AbstractString)
    resolved_base, tail = _existing_ancestor_and_tail(path)
    return isempty(tail) ? resolved_base : joinpath(resolved_base, tail...)
end

# Fold one prospective path component for Unicode-aware case/compatibility equivalence on case-insensitive volumes.
function _fold_case_insensitive_component(comp::AbstractString)
    return Base.Unicode.normalize(String(comp); casefold = true, compat = true)
end

# Probe read-only whether an existing directory resides on a case-insensitive filesystem.
function _directory_is_case_insensitive(dir::AbstractString)
    cursor = isdir(dir) ? realpath(dir) : dirname(_canonical_path_for_identity(dir))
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

# Normalize prospective path components for filesystem-aware comparison (including Unicode-aware case-insensitive volumes).
function _prospective_identity_parts(path::AbstractString)
    base, tail = _existing_ancestor_and_tail(path)
    parts = splitpath(base)
    if !isempty(tail)
        base_dir = isdir(base) ? base : dirname(base)
        ci = _directory_is_case_insensitive(base_dir)
        for comp in tail
            push!(parts, ci ? _fold_case_insensitive_component(comp) : comp)
        end
    end
    return parts
end

# Return true when ancestor_path is the same target as or a parent directory of descendant_path.
function _path_is_ancestor_or_same(ancestor_path::AbstractString, descendant_path::AbstractString)
    anc = _prospective_identity_parts(ancestor_path)
    desc = _prospective_identity_parts(descendant_path)
    length(anc) <= length(desc) || return false
    if anc == desc[1:length(anc)]
        return true
    end
    # Also check Unicode case/compatibility-folded equality when the common existing root is case-insensitive.
    base_a, _ = _existing_ancestor_and_tail(ancestor_path)
    dir_a = isdir(base_a) ? base_a : dirname(base_a)
    if _directory_is_case_insensitive(dir_a)
        return _fold_case_insensitive_component.(anc) ==
               _fold_case_insensitive_component.(desc[1:length(anc)])
    end
    return false
end

# Compare two paths by POSIX canonical identity, Unicode-aware case-insensitive prospective identity, and OS file identity (device, inode).
function _same_filesystem_target(path_a::AbstractString, path_b::AbstractString)
    canon_a = _canonical_path_for_identity(path_a)
    canon_b = _canonical_path_for_identity(path_b)
    canon_a == canon_b && return true
    if ispath(canon_a) && ispath(canon_b)
        st_a = stat(canon_a)
        st_b = stat(canon_b)
        if st_a.device == st_b.device && st_a.inode == st_b.inode && st_a.inode != 0
            return true
        end
    end
    parts_a = _prospective_identity_parts(canon_a)
    parts_b = _prospective_identity_parts(canon_b)
    parts_a == parts_b && return true
    if length(parts_a) == length(parts_b) &&
       _fold_case_insensitive_component.(parts_a) == _fold_case_insensitive_component.(parts_b)
        base_a, _ = _existing_ancestor_and_tail(canon_a)
        base_b, _ = _existing_ancestor_and_tail(canon_b)
        dir_a = isdir(base_a) ? base_a : dirname(base_a)
        dir_b = isdir(base_b) ? base_b : dirname(base_b)
        if _directory_is_case_insensitive(dir_a) && _directory_is_case_insensitive(dir_b)
            return true
        end
    end
    return false
end

# Reject non-regular/directory outputs, ancestor collisions, output-output collisions, and output-input aliasing before any file is written.
function _validate_disjoint_io_paths(input_paths, output_paths; overwrite::Bool = true)
    bound_inputs =
        String[_canonical_path_for_identity(String(p)) for p in input_paths if p !== nothing]
    bound_outputs = String[]
    for raw in output_paths
        raw === nothing && continue
        raw_str = String(raw)
        if length(raw_str) > 1 &&
           (endswith(raw_str, '/') || (Sys.iswindows() && endswith(raw_str, '\\')))
            throw(
                ArgumentError(
                    "output path must be a regular file destination, not a directory path: $(raw_str)",
                ),
            )
        end
        push!(bound_outputs, _canonical_path_for_identity(raw_str))
    end
    for out_path in bound_outputs
        if isdir(out_path)
            throw(ArgumentError("output path must not be an existing directory: $(out_path)"))
        end
        if ispath(out_path) && !isfile(out_path)
            throw(ArgumentError("output path must be a regular file destination: $(out_path)"))
        end
    end
    for i in eachindex(bound_outputs)
        for j in (i + 1):length(bound_outputs)
            if _same_filesystem_target(bound_outputs[i], bound_outputs[j]) ||
               _path_is_ancestor_or_same(bound_outputs[i], bound_outputs[j]) ||
               _path_is_ancestor_or_same(bound_outputs[j], bound_outputs[i])
                throw(ArgumentError("configured output paths must be distinct"))
            end
        end
    end
    for out_path in bound_outputs
        for in_path in bound_inputs
            if _same_filesystem_target(out_path, in_path) ||
               _path_is_ancestor_or_same(out_path, in_path) ||
               _path_is_ancestor_or_same(in_path, out_path)
                throw(
                    ArgumentError(
                        "an output path must not overwrite or conflict with a scientific input: $(out_path)",
                    ),
                )
            end
        end
    end
    if !overwrite
        for out_path in bound_outputs
            (ispath(out_path) || islink(out_path)) &&
                throw(ArgumentError("refusing to overwrite output: $(out_path)"))
        end
    end
    return nothing
end

# Reject output collisions and existing outputs before scientific input is read.
function _validate_output_paths(config::SymmetrizationConfig, input_paths, output_paths)
    return _validate_disjoint_io_paths(input_paths, output_paths; overwrite = config.overwrite)
end

# Validate the complete unified workflow before reading scientific input files.
# Validate only immutable configuration choices; no input materialization or output mutation.
function _validate_symmetrization_options(config::SymmetrizationConfig)
    (config.tb_file === nothing) != (config.input_operator_bundle_file === nothing) ||
        throw(ArgumentError("projection requires exactly one TB or Packed input"))
    if config.input_operator_bundle_file !== nothing
        all(isnothing, (config.chk_file, config.eig_file, config.mmn_file, config.spn_file)) ||
            throw(
                ArgumentError("Packed input cannot be combined with operator regeneration inputs"),
            )
    end
    families = _configured_operator_families(config)
    if config.win_file === nothing
        config.structure !== nothing &&
        config.projection_basis !== nothing &&
        config.mp_grid !== nothing || throw(
            ArgumentError("WIN-free projection requires structure, projection basis and mp_grid"),
        )
        all(>(0), config.mp_grid) || throw(ArgumentError("mp_grid must be positive"))
        config.magnetic === nothing ||
            throw(ArgumentError("owned structure already contains magnetic moments"))
    else
        config.structure === nothing &&
        config.projection_basis === nothing &&
        config.mp_grid === nothing ||
            throw(ArgumentError("legacy WIN and owned projection geometry cannot be mixed"))
    end
    _positive_tolerance(config.symmetry_tolerance, "symmetry_tolerance")
    _positive_tolerance(config.projection_tolerance, "projection_tolerance")
    _positive_tolerance(config.representation_tolerance, "representation_tolerance")
    _nonnegative_tolerance(config.support_tolerance, "support_tolerance")
    _positive_tolerance(config.wigner_seitz_tolerance, "wigner_seitz_tolerance")
    config.wigner_seitz_search_size >= 1 ||
        throw(ArgumentError("wigner_seitz_search_size must be positive"))
    config.wannier_center_policy in (:symmetrize, :validate, :keep_input) ||
        throw(ArgumentError("wannier_center_policy must be :symmetrize, :validate, or :keep_input"))
    _positive_tolerance(config.wannier_center_tolerance, "wannier_center_tolerance")
    config.real_space_replica_policy in (:input, :minimum_distance) ||
        throw(ArgumentError("real_space_replica_policy must be :input or :minimum_distance"))
    _positive_tolerance(config.roundtrip_tolerance, "roundtrip_tolerance")
    _nonnegative_tolerance(config.covariance_tolerance, "covariance_tolerance")
    _nonnegative_tolerance(config.idempotence_tolerance, "idempotence_tolerance")
    config.cutoff === nothing || _nonnegative_tolerance(config.cutoff, "cutoff")
    config.response_symmetry_representation_storage in (:inline, :sidecar) ||
        throw(ArgumentError("response_symmetry_representation_storage must be :inline or :sidecar"))
    _validate_configured_operation_indices(config.operation_indices)
    _validate_magnetic_config(config.magnetic)

    return families
end

# Add the existing input/output availability guards after the shared immutable option checks.
function _validate_symmetrization_config(config::SymmetrizationConfig)
    families = _validate_symmetrization_options(config)
    win_path = _optional_workflow_path(config.win_file, "win_file")
    tb_path = _optional_workflow_path(config.tb_file, "tb_file")
    packed_path =
        _optional_workflow_path(config.input_operator_bundle_file, "input_operator_bundle_file")
    win_path === nothing ||
        isfile(win_path) ||
        throw(ArgumentError("win_file does not exist: $(win_path)"))
    tb_path === nothing ||
        isfile(tb_path) ||
        throw(ArgumentError("tb_file does not exist: $(tb_path)"))
    output_tb = _required_workflow_path(config.output_tb_file, "output_tb_file")
    bundle_path = _required_workflow_path(
        config.output_real_space_operator_bundle_file,
        "output_real_space_operator_bundle_file",
    )
    report = if config.report_json_file === nothing
        joinpath(dirname(bundle_path), "wannier_symmetrization.json")
    else
        _required_workflow_path(config.report_json_file, "report_json_file")
    end
    checksums = joinpath(dirname(bundle_path), "SHA256SUMS")
    response_symmetry_path =
        _optional_workflow_path(config.response_symmetry_file, "response_symmetry_file")
    response_symmetry_sidecar =
        if response_symmetry_path !== nothing &&
           config.response_symmetry_representation_storage == :sidecar
            _default_wannier_representation_sidecar_path(response_symmetry_path)
        else
            nothing
        end
    needs_checkpoint = !isempty(families.derivative) || !isempty(families.spin)
    needs_eigenvalues_and_overlaps = !isempty(families.derivative) || families.spin_velocity
    chk_path = if needs_checkpoint
        config.chk_file === nothing && throw(ArgumentError("chk_file is required"))
        _required_workflow_path(config.chk_file, "chk_file")
    else
        config.chk_file === nothing ||
            throw(ArgumentError("chk_file requires derivative or spin operators"))
        nothing
    end
    eig_path, mmn_path = if needs_eigenvalues_and_overlaps
        config.eig_file === nothing && throw(ArgumentError("eig_file is required"))
        config.mmn_file === nothing && throw(ArgumentError("mmn_file is required"))
        (
            _required_workflow_path(config.eig_file, "eig_file"),
            _required_workflow_path(config.mmn_file, "mmn_file"),
        )
    else
        config.eig_file === nothing ||
            throw(ArgumentError("eig_file requires derivative or spin-velocity operators"))
        config.mmn_file === nothing ||
            throw(ArgumentError("mmn_file requires derivative or spin-velocity operators"))
        (nothing, nothing)
    end
    spn_path = if isempty(families.spin)
        config.spn_file === nothing ||
            throw(ArgumentError("spn_file requires a selected spin operator"))
        nothing
    else
        config.spn_file === nothing && throw(ArgumentError("spin operators require spn_file"))
        _required_workflow_path(config.spn_file, "spn_file")
    end
    magnetic_input =
        config.magnetic === nothing ? nothing :
        _optional_workflow_path(config.magnetic.file, "magnetic.file")
    input_paths = String[state.path for state in config.geometry_source_states]
    tb_path === nothing || push!(input_paths, tb_path)
    packed_path === nothing || push!(input_paths, packed_path)
    win_path === nothing || push!(input_paths, win_path)
    chk_path === nothing || push!(input_paths, chk_path)
    eig_path === nothing || push!(input_paths, eig_path)
    mmn_path === nothing || push!(input_paths, mmn_path)
    spn_path === nothing || push!(input_paths, spn_path)
    magnetic_input === nothing || push!(input_paths, magnetic_input)
    for path in input_paths
        isfile(path) || throw(ArgumentError("configured scientific input does not exist: $(path)"))
    end
    output_paths = (
        output_tb,
        bundle_path,
        report,
        checksums,
        response_symmetry_path,
        response_symmetry_sidecar,
    )
    _validate_output_paths(config, input_paths, output_paths)
    return (
        families = families,
        win = win_path,
        tb = tb_path,
        packed = packed_path,
        chk = chk_path,
        eig = eig_path,
        mmn = mmn_path,
        spn = spn_path,
        output_tb = output_tb,
        operator_bundle = bundle_path,
        report = report,
        checksums = checksums,
        response_symmetry = response_symmetry_path,
        response_symmetry_sidecar = response_symmetry_sidecar,
    )
end

# Verify that the TB model agrees with the WIN-authoritative structure.
function _validate_tb_against_win(
    model::TightBindingModel,
    input::WannierWinData;
    tolerance::Float64,
)
    model.num_orbitals == input.num_wannier ||
        throw(ArgumentError("TB num_orbitals does not match WIN num_wann"))
    isapprox(model.lattice, input.lattice; atol = tolerance, rtol = 0.0) ||
        throw(ArgumentError("TB lattice does not match the WIN-authoritative lattice"))
    return nothing
end

# Build WIN, model, operations, basis, and representation once for one config.
function _build_symmetrization_context(config::SymmetrizationConfig, paths)
    model = if paths.packed === nothing
        read_wannier_tb(paths.tb)
    else
        packed = read_real_space_operator_bundle(paths.packed)
        Set(packed.manifest.inventory) == Set((REAL_SPACE_HAMILTONIAN, REAL_SPACE_POSITION)) ||
            throw(
                ArgumentError(
                    "Packed projection currently supports exactly H/r; other inventory is not projected or dropped",
                ),
            )
        packed.manifest.mp_grid === nothing ||
            config.mp_grid === nothing ||
            packed.manifest.mp_grid == config.mp_grid ||
            throw(ArgumentError("Packed generation grid differs from requested geometry"))
        # Packed payloads use the same serialized-degeneracy convention as TB.
        # Existing normalization and center handling therefore remain authoritative.
        TightBindingModel(
            packed.lattice,
            packed.manifest.num_orbitals,
            size(packed.manifest.r_vectors, 2),
            packed.degeneracies,
            packed.manifest.r_vectors,
            packed.operators[REAL_SPACE_HAMILTONIAN].data,
            packed.operators[REAL_SPACE_POSITION].data,
        )
    end
    input, structure, basis = if paths.win === nothing
        structure = something(config.structure)
        basis = something(config.projection_basis)
        model.num_orbitals == basis.num_wannier ||
            throw(ArgumentError("TB orbital count differs from expanded basis"))
        isapprox(model.lattice, structure.lattice; atol = config.projection_tolerance, rtol = 0) || throw(ArgumentError("TB lattice differs from owned structure"))
        (
            (
                lattice = structure.lattice,
                mp_grid = something(config.mp_grid),
                source_path = nothing,
            ),
            structure,
            basis,
        )
    else
        legacy = read_wannier_win(paths.win)
        legacy.mp_grid === nothing && throw(ArgumentError("WIN input must define mp_grid"))
        _validate_tb_against_win(model, legacy; tolerance = config.projection_tolerance)
        moments = _configured_magnetic_moments(config.magnetic, legacy)
        (
            legacy,
            crystal_structure(legacy; magnetic_moments_cartesian = moments),
            build_wannier_projection_basis(legacy; tolerance = config.projection_tolerance),
        )
    end
    operations = detect_tb_compatibility_symmetry_operations(
        structure;
        include_time_reversal = config.include_time_reversal,
        symmetry_tolerance = config.symmetry_tolerance,
    )
    selected_operation_indices = _selected_operation_indices(
        config.operation_indices,
        length(operations);
        prevalidated = true,
    )
    plan = build_wannier_symmetry_plan(
        basis,
        operations;
        operation_indices = selected_operation_indices,
        tolerance = config.representation_tolerance,
    )
    projection = RealSpaceProjectionContext(plan)
    return (
        input = input,
        structure = structure,
        model = model,
        operations = operations,
        basis = basis,
        plan = plan,
        projection = projection,
    )
end
