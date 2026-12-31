const OPERATOR_BUNDLE_SCHEMA = "wanniernlqg.real-space-operators"
const OPERATOR_BUNDLE_SCHEMA_VERSION = "3.0"
const FULL_DERIVATIVE_OVERLAP_ALGORITHM_VERSION = "neighbor-pair-overlap-fourier/1"
const OPERATOR_BUNDLE_EXTENSION_NAME = :WannierNLQGBaseOperatorBundleExt
const OPERATOR_BUNDLE_EXTENSION_LOCK = ReentrantLock()

const OPERATOR_PROFILE_INVENTORIES = Dict{Symbol, Tuple}(
    :hamiltonian_position => (REAL_SPACE_HAMILTONIAN, REAL_SPACE_POSITION),
    :hamiltonian_position_spin =>
        (REAL_SPACE_HAMILTONIAN, REAL_SPACE_POSITION, REAL_SPACE_SPIN),
    :derivative => (
        REAL_SPACE_HAMILTONIAN,
        REAL_SPACE_POSITION,
        REAL_SPACE_HAMILTONIAN_WEIGHTED_CONNECTION,
        REAL_SPACE_HAMILTONIAN_WEIGHTED_AXIAL_DERIVATIVE_OVERLAP,
        REAL_SPACE_DERIVATIVE_OVERLAP_TENSOR,
        REAL_SPACE_AXIAL_DERIVATIVE_OVERLAP,
        REAL_SPACE_SYMMETRIC_DERIVATIVE_OVERLAP,
    ),
    :full => REAL_SPACE_OPERATOR_REGISTRY,
)

"""One zero-based row of the packed operator-component index."""
struct OperatorBundleIndexEntry
    kind::RealSpaceOperatorKind
    component_rank::UInt8
    component_indices::NTuple{2, Int8}
    offset_elements::UInt64
    length_elements::UInt64
    logical_shape::NTuple{3, Int}
    component_reference::String
end

"""Name a component inside one bundle publication, without inspecting its values.

The bundle's publication identity supplies the lifetime. Kind and Cartesian
indices identify an index row; this reference never proves numerical equality.
"""
function operator_component_reference(kind::RealSpaceOperatorKind, indices)
    length(indices)==2 || throw(ArgumentError("InvalidOperatorComponentReference"))
    return string(
        "wanniernlqg.operator-component/1:",
        UInt8(kind),
        ':',
        Int(indices[1]),
        ':',
        Int(indices[2]),
    )
end

"""Validated small metadata needed before loading a packed operator payload."""
struct OperatorBundleManifest
    path::String
    profile::Symbol
    inventory::Vector{RealSpaceOperatorKind}
    num_orbitals::Int
    lattice::Matrix{Float64}
    r_vectors::Matrix{Int}
    degeneracies::Vector{Int}
    entries::Vector{OperatorBundleIndexEntry}
    payload_length::Int
    paired_tb_source_bytes::Union{Nothing, Int}
    publication_identity::String
    schema_version::String
    wannier_centers_cartesian::Union{Nothing, Matrix{Float64}}
    wannier_centers_fractional::Union{Nothing, Matrix{Float64}}
    raw_wannier_centers_cartesian::Union{Nothing, Matrix{Float64}}
    raw_wannier_centers_fractional::Union{Nothing, Matrix{Float64}}
    wannier_center_policy::Symbol
    real_space_replica_policy::Symbol
    production_eligible::Bool
    minimum_distance_materialized::Bool
    mp_grid::Union{Nothing, NTuple{3, Int}}
    wigner_seitz_tolerance::Union{Nothing, Float64}
    wigner_seitz_search_size::Union{Nothing, Int}
    replica_mapping_reference::Union{Nothing, String}
    geometry_metadata_definition_hex::Union{Nothing, String}
    wannierization_status::Union{Nothing, String}
    solver_status::Union{Nothing, String}
    solver_convergence::Union{Nothing, String}
    initialization_status::Union{Nothing, String}
    initializer_algorithm_version::Union{Nothing, String}
    numerical_quality::Union{Nothing, String}
    tb_export_status::Union{Nothing, String}
    converged::Union{Nothing, Bool}
    quality_review_recommended::Bool
    physics_qualification::Union{Nothing, String}
    tb_usability::Union{Nothing, String}
    stopping_reason::Union{Nothing, String}
    iterations_completed::Union{Nothing, Int}
    last_attempted_iteration::Union{Nothing, Int}
    last_accepted_iteration::Union{Nothing, Int}
    last_persisted_iteration::Union{Nothing, Int}
    convergence_metric::Union{Nothing, Float64}
    convergence_tolerance::Union{Nothing, Float64}
    checkpoint_sha256::Union{Nothing, String}
    checkpoint_publication_identity::Union{Nothing, String}
    input_sha256::Union{Nothing, String}
    spread_metric::Union{Nothing, String}
    amn_sha256::Union{Nothing, String}
    projection_basis_sha256::Union{Nothing, String}
    finite_difference_stencil_sha256::Union{Nothing, String}
    optimizer_strategy::Union{Nothing, String}
    projector_residual::Union{Nothing, Float64}
    z_residual::Union{Nothing, Float64}
    u_residual::Union{Nothing, Float64}
    solver_validation_ready::Union{Nothing, Bool}
    isometry_before_export::Union{Nothing, Float64}
    isometry_after_export::Union{Nothing, Float64}
    polar_repaired_for_export::Union{Nothing, Bool}
    frozen_residual::Union{Nothing, Float64}
    hamiltonian_hermiticity_residual::Union{Nothing, Float64}
    position_hermiticity_residual::Union{Nothing, Float64}
    roundtrip_tolerance::Union{Nothing, Float64}
    post_validation_present::Bool
    final_tb_usability::Union{Nothing, String}
    final_physics_qualification::Union{Nothing, String}
    final_production_eligible::Union{Nothing, Bool}
    post_validation_source_sha256::Union{Nothing, String}
    post_validation_content_sha256::Union{Nothing, String}
    tb_symmetry_qualification_present::Bool
    tb_symmetry_qualification_overall::String
    tb_symmetry_qualification_reason::String
    tb_symmetry_qualification_sha256::Union{Nothing, String}
    authoritative_hamiltonian::String
    authoritative_hamiltonian_sha256::String
    energy_shift_qualification::String
    maximum_energy_shift_audit_reference_ev::String
    rms_energy_shift_audit_reference_ev::String
    target_energy_shift_audit_status::String
    symmetrized_parent_energy_shift_audit_status::String
    residual_gate_phase::String
    raw_preflight_diagnostic_status::String
    native_difference_qualification::String
    native_difference_audit_status::String
    qualification_scope::String
    target_anchor::String
    target_complement_completion::String
    target_complement_max_element_ev::String
    auxiliary_parent_qualification::String
    symmetrized_target_subspace_status::String
    auxiliary_parent_audit_status::String
    target_scope_production_eligible::Bool
    scoped_production_eligible::Bool
    global_production_eligible::Bool
    parent_audit_policy::String
    target_authority::String
    outer_mask_sha256::String
    frozen_mask_sha256::String
    target_subspace_contract_sha256::String
    target_leakage_semantics::String
    target_leakage_formula_sha256::String
    target_leakage_threshold::Union{Nothing, Float64}
    derivative_overlap_source::String
    derivative_overlap_completeness::String
    derivative_overlap_source_sha256::Union{Nothing, String}
    derivative_overlap_algorithm_version::String
    operator_qualification::Dict{String, Any}
    operator_qualification_sha256::Union{Nothing, String}
    spin_family_qualification::String
    spin_family_qualification_reason::String
    spin_family_production_eligible::Bool
    finite_band_galerkin_qualification::String
    finite_band_galerkin_qualification_reason::String
    finite_band_galerkin_production_eligible::Bool
    band_frame_contract_status::String
    band_frame_transform_sha256::String
    band_frame_contract_sha256::String
    band_frame_metric_kind::String
    band_frame_physical_isometry_maximum::Union{Nothing, Float64}
    band_frame_physical_isometry_tolerance::Union{Nothing, Float64}
    band_frame_replay_maximum::Union{Nothing, Float64}
    band_frame_replay_tolerance::Union{Nothing, Float64}
    band_frame_euclidean_nonunitarity_maximum::Union{Nothing, Float64}
    band_frame_minimum_singular_value::Union{Nothing, Float64}
    band_frame_maximum_condition_number::Union{Nothing, Float64}
    operator_selection_mode::String
    requested_tasks::Vector{String}
    normalized_tasks::String
    task_dependency_closure::String
    resolved_operator_inventory::String
    resolved_source_inventory::String
    operator_requirement_registry_version::String
    operator_selection_sha256::Union{Nothing, String}
    operator_target_contract_sha256::Union{Nothing, String}
end

"""
Read-only logical R-last Cartesian operator backed by independently packed
component matrices. Missing components are represented in the inventory but
raise on access, so K-slice demand plans can avoid touching unrelated payload.
"""
struct PackedCartesianOperator{R, N, C <: AbstractArray{ComplexF64, 3}} <:
       AbstractArray{ComplexF64, N}
    components::Vector{C}
    available::BitVector
    dimensions::NTuple{N, Int}
end

# Use Cartesian indexing for logical packed operator views.
Base.IndexStyle(::Type{<:PackedCartesianOperator}) = IndexCartesian()
# Return the complete logical operator dimensions.
Base.size(operator::PackedCartesianOperator) = operator.dimensions

# Validate a rank-one Cartesian index before component lookup.
@inline function _packed_rank1_linear(component::Integer)
    c = Int(component)
    1 <= c <= 3 || throw(BoundsError(1:3, c))
    return c
end

# Validate a rank-two Cartesian index pair before component lookup.
@inline function _packed_rank2_linear(first_component::Integer, second_component::Integer)
    c1 = Int(first_component)
    c2 = Int(second_component)
    (1 <= c1 <= 3 && 1 <= c2 <= 3) || throw(BoundsError((1:3, 1:3), (c1, c2)))
    return (c1 - 1) * 3 + c2
end

# Build a packed rank-one or rank-two logical operator from selected components.
function PackedCartesianOperator(rank::Int, component_views::AbstractDict, logical_shape)
    rank in (1, 2) || throw(ArgumentError("packed Cartesian operator rank must be one or two"))
    isempty(component_views) && throw(ArgumentError("at least one packed component is required"))
    shape_tuple = Tuple(Int(d) for d in logical_shape)
    length(shape_tuple) == 3 && all(>=(0), shape_tuple) ||
        throw(DimensionMismatch("packed component logical shape must be a non-negative 3-tuple"))
    first_component = first(values(component_views))
    first_component isa AbstractArray{ComplexF64, 3} ||
        throw(ArgumentError("packed components must be rank-three ComplexF64 arrays"))
    component_count = 3^rank
    components = fill(first_component, component_count)
    available = falses(component_count)
    for (indices, component) in pairs(component_views)
        component isa typeof(first_component) ||
            throw(ArgumentError("packed components must share one storage type"))
        Base.require_one_based_indexing(component)
        linear = if rank == 1
            (length(indices) == 1 || (length(indices) == 2 && Int(indices[2]) == 0)) || throw(
                ArgumentError(
                    "rank-1 packed Cartesian component index must be (c,) or (c, 0); got $(indices)",
                ),
            )
            c1 = Int(indices[1])
            1 <= c1 <= 3 || throw(ArgumentError("invalid Cartesian component index $(indices)"))
            c1
        else
            length(indices) == 2 || throw(
                ArgumentError(
                    "rank-2 packed Cartesian component index must have length 2; got $(indices)",
                ),
            )
            c1 = Int(indices[1])
            c2 = Int(indices[2])
            (1 <= c1 <= 3 && 1 <= c2 <= 3) ||
                throw(ArgumentError("invalid Cartesian component index $(indices)"))
            (c1 - 1) * 3 + c2
        end
        size(component) == shape_tuple ||
            throw(DimensionMismatch("packed component logical shape mismatch"))
        components[linear] = component
        available[linear] = true
    end
    dimensions =
        rank == 1 ? (shape_tuple[1], shape_tuple[2], 3, shape_tuple[3]) :
        (shape_tuple[1], shape_tuple[2], 3, 3, shape_tuple[3])
    return PackedCartesianOperator{rank, length(dimensions), typeof(first_component)}(
        components,
        available,
        dimensions,
    )
end

# Return one loaded component and reject demand-plan omissions.
@inline function _packed_component(operator::PackedCartesianOperator, linear::Int)
    1 <= linear <= length(operator.available) || throw(BoundsError(operator.available, linear))
    operator.available[linear] ||
        throw(ArgumentError("requested Cartesian component was not loaded by the demand plan"))
    return operator.components[linear]
end

# Index a rank-one packed operator without materializing the complete array.
@inline function Base.getindex(
    operator::PackedCartesianOperator{1, 4},
    left::Int,
    right::Int,
    component::Int,
    r_index::Int,
)
    return _packed_component(operator, _packed_rank1_linear(component))[left, right, r_index]
end

# Index a rank-two packed operator without materializing the complete array.
@inline function Base.getindex(
    operator::PackedCartesianOperator{2, 5},
    left::Int,
    right::Int,
    first_component::Int,
    second_component::Int,
    r_index::Int,
)
    linear = _packed_rank2_linear(first_component, second_component)
    return _packed_component(operator, linear)[left, right, r_index]
end

# Return one rank-one component view.
function Base.view(
    operator::PackedCartesianOperator{1, 4},
    ::Colon,
    ::Colon,
    component::Integer,
    ::Colon,
)
    return _packed_component(operator, _packed_rank1_linear(component))
end

# Return one rank-two component view.
function Base.view(
    operator::PackedCartesianOperator{2, 5},
    ::Colon,
    ::Colon,
    first_component::Integer,
    second_component::Integer,
    ::Colon,
)
    return _packed_component(operator, _packed_rank2_linear(first_component, second_component))
end

"""Return the stable HDF5 inventory name for a registered real-space operator kind."""
operator_storage_name(kind::RealSpaceOperatorKind) = real_space_operator_name(kind)

"""Resolve a canonical HDF5 inventory name; throw `ArgumentError` for unknown names."""
function operator_kind_from_storage_name(name::AbstractString)
    target = String(name)
    for kind in REAL_SPACE_OPERATOR_REGISTRY
        real_space_operator_name(kind) == target && return kind
    end
    throw(ArgumentError("unsupported real-space operator $(target)"))
end

"""Return an inventory in schema registry order after rejecting duplicates."""
function canonical_operator_inventory(inventory)
    kinds = RealSpaceOperatorKind[inventory...]
    length(unique(kinds)) == length(kinds) ||
        throw(ArgumentError("operator inventory contains duplicates"))
    kind_set = Set(kinds)
    return RealSpaceOperatorKind[kind for kind in REAL_SPACE_OPERATOR_REGISTRY if kind in kind_set]
end

"""Infer the only valid profile for an exact operator inventory."""
function infer_operator_profile(inventory)
    canonical = canonical_operator_inventory(inventory)
    for profile in (:hamiltonian_position, :hamiltonian_position_spin, :derivative, :full)
        canonical == collect(OPERATOR_PROFILE_INVENTORIES[profile]) && return profile
    end
    throw(
        ArgumentError(
            "operator inventory does not match a supported complete profile: " *
            join(real_space_operator_name.(canonical), ", "),
        ),
    )
end

"""Validate that a profile name and exact inventory describe the same capability."""
function validate_operator_profile(profile::Symbol, inventory)
    profile == :spin && throw(
        ArgumentError(
            "operator profile :spin was removed; migrate to :hamiltonian_position_spin and regenerate as schema 1.0",
        ),
    )
    haskey(OPERATOR_PROFILE_INVENTORIES, profile) ||
        throw(ArgumentError("unsupported operator profile $(profile)"))
    inferred = infer_operator_profile(inventory)
    inferred == profile ||
        throw(ArgumentError("operator profile $(profile) disagrees with inventory $(inferred)"))
    return canonical_operator_inventory(inventory)
end

"""Return semantic matrix capabilities provided by an exact inventory."""
function available_matrix_capabilities(inventory)
    kinds = Set(canonical_operator_inventory(inventory))
    capabilities = String[]
    REAL_SPACE_HAMILTONIAN in kinds && push!(capabilities, "hamiltonian")
    REAL_SPACE_POSITION in kinds && push!(capabilities, "position")
    REAL_SPACE_SPIN in kinds && push!(capabilities, "spin")
    all(kind -> kind in kinds, OPERATOR_PROFILE_INVENTORIES[:derivative]) &&
        push!(capabilities, "derivative")
    all(
        kind -> kind in kinds,
        (
            REAL_SPACE_HAMILTONIAN,
            REAL_SPACE_POSITION,
            REAL_SPACE_SPIN,
            REAL_SPACE_SPIN_TIMES_HAMILTONIAN,
            REAL_SPACE_SPIN_TIMES_POSITION,
            REAL_SPACE_SPIN_TIMES_HAMILTONIAN_POSITION,
        ),
    ) && push!(capabilities, "spin_velocity")
    return capabilities
end

"""Fixed operator profiles accepted by the public Wannierization output selection."""
const OPERATOR_SELECTION_PROFILES = (:hamiltonian_position, :full)

"""Resolved operator selection shared by the Wannierization export and Runtime paths."""
struct OperatorSelection
    mode::Symbol
    profile::Symbol
    inventory::Vector{RealSpaceOperatorKind}
    sources::Vector{Symbol}
    requested_tasks::Tuple
    normalized_tasks::Tuple
    closure::Tuple
    registry_version::String
    selection_sha256::Union{Nothing, String}
end

"""Return `:profile` or `:tasks` for one resolved operator selection."""
operator_selection_mode(selection::OperatorSelection) = selection.mode

"""Return the stored profile label of one resolved operator selection."""
resolved_operator_profile(selection::OperatorSelection) = selection.profile

"""Return the resolved real-space operator inventory in canonical registry order."""
resolved_operator_inventory(selection::OperatorSelection) = selection.inventory

"""Return the resolved upstream source closure in canonical source-registry order."""
resolved_source_inventory(selection::OperatorSelection) = selection.sources

"""Return the per-task dependency closure recorded for one resolved selection."""
resolved_task_closure(selection::OperatorSelection) = selection.closure

"""Return the operator-requirement registry version bound into one selection."""
operator_selection_registry_version(selection::OperatorSelection) = selection.registry_version

"""Return the stable selection digest, or `nothing` for a fixed profile."""
operator_selection_sha256(selection::OperatorSelection) = selection.selection_sha256

"""
Return the union of upstream source closures of one complete operator inventory.

The result follows the canonical `OPERATOR_TASK_SOURCE_REGISTRY` order so that a
profile selection and an equivalent task-derived selection bind the same sources.
"""
function operator_inventory_source_closure(inventory)
    canonical = canonical_operator_inventory(inventory)
    requested = Set{Symbol}()
    for kind in canonical, source in OPERATOR_SOURCE_CLOSURES[kind]
        push!(requested, source)
    end
    return Symbol[source for source in OPERATOR_TASK_SOURCE_REGISTRY if source in requested]
end

"""Encode one requested operator task as a stable `quantity:method` token."""
operator_task_token(task::OperatorTask) = string(task.quantity, ":", task.method)

"""Decode one `quantity:method` token back into an `OperatorTask`."""
function operator_task_from_token(token::AbstractString)
    parts = split(String(token), ':')
    length(parts) == 2 || throw(ArgumentError("malformed operator task token $(token)"))
    return OperatorTask(quantity = Symbol(parts[1]), method = Symbol(parts[2]))
end

"""
Decode a persisted vector of `quantity:method` tokens back into requested tasks.

The fresh reader must re-derive one task-derived closure from the recorded
`requested_tasks` tokens, not from their already-normalized expansion: the requested
tokens carry the caller's original `method=:all` form that the selection digest binds.
"""
function operator_tasks_from_tokens(tokens)
    return OperatorTask[operator_task_from_token(token) for token in tokens]
end

"""
Resolve one mutually exclusive operator selection into its canonical inventory,
source closure, and per-task dependency closure.

`profile` selects a fixed complete inventory; `operator_tasks` selects a
task-derived inventory.  Exactly one must be supplied.  Task-derived selections are
re-derived from the shared `Core` requirement registry, so the Wannierization
generation path and the Runtime consumption path cannot disagree about a task.
"""
function resolve_operator_selection(
    profile::Union{Nothing, Symbol},
    operator_tasks = ();
    content_authentication::Bool = true,
)
    tasks = Tuple(operator_tasks)
    if profile !== nothing
        isempty(tasks) || throw(
            OperatorSelectionError(
                "AMBIGUOUS_OPERATOR_SELECTION",
                "profile=$(profile) and $(length(tasks)) operator_tasks were both supplied; " *
                "select exactly one of a fixed profile or operator_tasks",
            ),
        )
        profile == :spin && throw(
            OperatorSelectionError(
                "UNSUPPORTED_OPERATOR_PROFILE",
                "operator profile :spin was removed; select operator_tasks or profile=:full",
            ),
        )
        profile in OPERATOR_SELECTION_PROFILES || throw(
            OperatorSelectionError(
                "UNSUPPORTED_OPERATOR_PROFILE",
                "profile=$(profile) is not a supported fixed operator profile; supported " *
                "profiles: $(join(String.(OPERATOR_SELECTION_PROFILES), ", "))",
            ),
        )
        inventory = collect(OPERATOR_PROFILE_INVENTORIES[profile])
        return OperatorSelection(
            :profile,
            profile,
            inventory,
            operator_inventory_source_closure(inventory),
            (),
            (),
            (),
            OPERATOR_REQUIREMENT_REGISTRY_VERSION,
            nothing,
        )
    end
    isempty(tasks) && throw(
        OperatorSelectionError(
            "EMPTY_OPERATOR_TASK_SELECTION",
            "profile=nothing requires at least one OperatorTask",
        ),
    )
    resolution = resolve_operator_requirements(tasks; content_authentication)
    inventory = collect(resolution.required_operators)
    # A task-derived selection always stores the `:task_derived` label, even when its
    # inventory happens to coincide with a fixed profile.  The persisted profile is a
    # provenance identity, not an inferred inventory class: relabelling a task selection
    # as a fixed profile would silently upgrade an artifact that never passed the fixed
    # profile qualification path.
    stored = :task_derived
    return OperatorSelection(
        :tasks,
        stored,
        inventory,
        collect(resolution.required_sources),
        tasks,
        resolution.tasks,
        resolution.closure,
        resolution.registry_version,
        resolution.selection_sha256,
    )
end

"""
Re-derive one stored task-derived selection and reject any tampering with the
requested tasks, the resolved inventory or source closure, their canonical order,
the registry version, or the selection digest.
"""
function validate_task_derived_operator_selection(
    requested_tasks,
    inventory,
    sources,
    selection_sha256,
    registry_version;
    content_authentication::Bool = false,
)
    tokens = String[String(token) for token in requested_tasks]
    isempty(tokens) && throw(
        ArgumentError("TASK_DERIVED_OPERATOR_SELECTION_INVALID: requested_tasks must not be empty"),
    )
    String(registry_version) == OPERATOR_REQUIREMENT_REGISTRY_VERSION || throw(
        ArgumentError(
            "TASK_DERIVED_OPERATOR_SELECTION_INVALID: unsupported operator requirement " *
            "registry version $(registry_version)",
        ),
    )
    resolution = try
        resolve_operator_requirements(operator_tasks_from_tokens(tokens); content_authentication)
    catch error
        error isa Union{OperatorSelectionError, ArgumentError} || rethrow()
        throw(ArgumentError("TASK_DERIVED_OPERATOR_SELECTION_INVALID: $(sprint(showerror, error))"))
    end
    expected_inventory = canonical_operator_inventory(resolution.required_operators)
    stored_inventory = canonical_operator_inventory(inventory)
    RealSpaceOperatorKind[inventory...] == stored_inventory || throw(
        ArgumentError(
            "TASK_DERIVED_OPERATOR_SELECTION_INVALID: stored operator inventory is not in " *
            "canonical registry order",
        ),
    )
    stored_inventory == expected_inventory || throw(
        ArgumentError(
            "TASK_DERIVED_OPERATOR_SELECTION_INVALID: stored operator inventory " *
            "$(join(real_space_operator_name.(stored_inventory), ", ")) disagrees with the " *
            "re-derived inventory $(join(real_space_operator_name.(expected_inventory), ", "))",
        ),
    )
    stored_sources = Symbol[Symbol(source) for source in sources]
    expected_sources = collect(resolution.required_sources)
    stored_sources == expected_sources || throw(
        ArgumentError(
            "TASK_DERIVED_OPERATOR_SELECTION_INVALID: stored source inventory " *
            "$(join(String.(stored_sources), ", ")) disagrees with the re-derived source " *
            "inventory $(join(String.(expected_sources), ", "))",
        ),
    )
    if content_authentication
        String(selection_sha256) == resolution.selection_sha256 || throw(
            ArgumentError("TASK_DERIVED_OPERATOR_SELECTION_INVALID: selection digest differs"),
        )
    else
        selection_sha256 === nothing || throw(
            ArgumentError(
                "TASK_DERIVED_OPERATOR_SELECTION_INVALID: unauthenticated selection has a digest",
            ),
        )
    end
    return resolution
end

# Atomic publication box for the operator-bundle extension adapter table.
mutable struct _OperatorBundleDispatchBox
    @atomic table::Any
end

const _OPERATOR_BUNDLE_DISPATCH_BOX = _OperatorBundleDispatchBox(nothing)
const _OPERATOR_BUNDLE_DISPATCH_LOCK = ReentrantLock()
const _OPERATOR_BUNDLE_EXT_ACTIVATED = Threads.Atomic{Bool}(false)
const _OPERATOR_BUNDLE_LOAD_COND = Threads.Condition(OPERATOR_BUNDLE_EXTENSION_LOCK)
const _OPERATOR_BUNDLE_LOAD_IN_FLIGHT = Ref{Bool}(false)

# Register operator-bundle extension handlers with atomic release semantics and no lock nesting with Base.require.
function _set_operator_bundle_dispatch!(handlers)
    lock(_OPERATOR_BUNDLE_DISPATCH_LOCK)
    try
        @atomic :release _OPERATOR_BUNDLE_DISPATCH_BOX.table = handlers
    finally
        unlock(_OPERATOR_BUNDLE_DISPATCH_LOCK)
    end
    return nothing
end

# Read the published operator-bundle adapter table with acquire semantics.
@inline function _get_operator_bundle_dispatch()
    return @atomic :acquire _OPERATOR_BUNDLE_DISPATCH_BOX.table
end

# Resolve a registered operator-bundle extension adapter through one fixed positional protocol.
function _operator_bundle_handler(name::Symbol)
    handlers = _get_operator_bundle_dispatch()
    if handlers === nothing
        extension, _ = _load_operator_bundle_extension!()
        handlers = _get_operator_bundle_dispatch()
        if handlers === nothing
            table_builder =
                isdefined(extension, :_operator_bundle_dispatch_table) ?
                Base.invokelatest(getproperty, extension, :_operator_bundle_dispatch_table) :
                nothing
            table_builder === nothing && error(
                "WannierNLQG operator-bundle extension is active but did not publish adapter table for $(name)",
            )
            handlers = Base.invokelatest(table_builder)
            handlers === nothing && error(
                "WannierNLQG operator-bundle extension returned an empty adapter table for $(name)",
            )
            _set_operator_bundle_dispatch!(handlers)
        end
    end
    hasproperty(handlers, name) ||
        error("WannierNLQG operator-bundle adapter table does not provide handler $(name)")
    return getproperty(handlers, name)
end

# Return the active HDF5-only model-package extension, if loaded.
function _active_operator_bundle_extension()
    return Base.get_extension(parentmodule(@__MODULE__), OPERATOR_BUNDLE_EXTENSION_NAME)
end

# Load the HDF5-only model-package extension on first expert I/O use with single-flight coordination and no module lock held across Base.require.
function _load_operator_bundle_extension!()
    extension = _active_operator_bundle_extension()
    if extension !== nothing
        was_activated = Threads.atomic_xchg!(_OPERATOR_BUNDLE_EXT_ACTIVATED, true)
        return extension, !was_activated
    end
    lock(OPERATOR_BUNDLE_EXTENSION_LOCK)
    try
        while _OPERATOR_BUNDLE_LOAD_IN_FLIGHT[]
            wait(_OPERATOR_BUNDLE_LOAD_COND)
        end
        extension = _active_operator_bundle_extension()
        if extension !== nothing
            was_activated = Threads.atomic_xchg!(_OPERATOR_BUNDLE_EXT_ACTIVATED, true)
            return extension, !was_activated
        end
        _OPERATOR_BUNDLE_LOAD_IN_FLIGHT[] = true
    finally
        unlock(OPERATOR_BUNDLE_EXTENSION_LOCK)
    end
    # Require dependencies strictly outside module locks to avoid lock-order inversion with Julia's
    # package-loading lock or extension __init__ callbacks, while single-flight keeps concurrent callers
    # from racing past Base.require before extension callbacks finish.
    try
        Base.require(Base.PkgId(Base.UUID("f67ccb44-e63f-5c2f-98bd-6dc0ccc4ba2f"), "HDF5"))
        Base.require(Base.PkgId(Base.UUID("0f8b85d8-7281-11e9-16c2-39a750bddbf1"), "JSON3"))
        if _active_operator_bundle_extension() === nothing &&
           isdefined(Base, :retry_load_extensions)
            Base.retry_load_extensions()
        end
    finally
        lock(OPERATOR_BUNDLE_EXTENSION_LOCK)
        try
            _OPERATOR_BUNDLE_LOAD_IN_FLIGHT[] = false
            notify(_OPERATOR_BUNDLE_LOAD_COND; all = true)
        finally
            unlock(OPERATOR_BUNDLE_EXTENSION_LOCK)
        end
    end
    extension = _active_operator_bundle_extension()
    extension === nothing &&
        error("WannierNLQG operator-bundle extension did not activate after loading HDF5 and JSON3")
    was_activated = Threads.atomic_xchg!(_OPERATOR_BUNDLE_EXT_ACTIVATED, true)
    return extension, !was_activated
end

# Lazy fallback is less specific than the preloaded extension's typed method.
function _ext_write_real_space_operator_bundle(arguments...; keywords...)
    extension, _ = _load_operator_bundle_extension!()
    implementation = Base.invokelatest(getproperty, extension, :write_real_space_operator_bundle)
    return Base.invokelatest(implementation, arguments...; keywords...)
end

# Lazy fallback is less specific than the preloaded extension's typed method.
function _ext_read_real_space_operator_bundle_manifest(arguments...; keywords...)
    extension, _ = _load_operator_bundle_extension!()
    implementation =
        Base.invokelatest(getproperty, extension, :read_real_space_operator_bundle_manifest)
    return Base.invokelatest(implementation, arguments...; keywords...)
end

# Lazy fallback is less specific than the preloaded extension's typed method.
function _ext_read_real_space_operator_bundle(arguments...; keywords...)
    extension, _ = _load_operator_bundle_extension!()
    implementation = Base.invokelatest(getproperty, extension, :read_real_space_operator_bundle)
    return Base.invokelatest(implementation, arguments...; keywords...)
end

# Lazy fallback is less specific than the preloaded extension's typed method.
function _ext_read_operator_bundle_payload(arguments...; keywords...)
    extension, _ = _load_operator_bundle_extension!()
    implementation = Base.invokelatest(getproperty, extension, :read_operator_bundle_payload)
    return Base.invokelatest(implementation, arguments...; keywords...)
end

# Lazy fallback is less specific than the preloaded extension's typed method.
function _ext_read_operator_bundle_components(arguments...; keywords...)
    extension, _ = _load_operator_bundle_extension!()
    implementation = Base.invokelatest(getproperty, extension, :read_operator_bundle_components)
    return Base.invokelatest(implementation, arguments...; keywords...)
end

# Lazy fallback is less specific than the preloaded extension's typed method.
function _ext_validate_packed_paired_tb(arguments...; keywords...)
    extension, _ = _load_operator_bundle_extension!()
    implementation = Base.invokelatest(getproperty, extension, :validate_packed_paired_tb)
    return Base.invokelatest(implementation, arguments...; keywords...)
end

# Lazy fallback is less specific than the preloaded extension's typed method.
function _ext_adopt_real_space_operator_bundle(arguments...; keywords...)
    extension, _ = _load_operator_bundle_extension!()
    implementation = Base.invokelatest(getproperty, extension, :adopt_real_space_operator_bundle)
    return Base.invokelatest(implementation, arguments...; keywords...)
end

"""
Write the current mathematical model atomically with an explicit physical inventory.

The file contains operators, support, geometry, units and interpretation definitions.
Qualification evidence and content hashes are not persisted in this format.
"""
function write_real_space_operator_bundle(
    filename::AbstractString,
    lattice,
    degeneracies,
    operators::AbstractDict;
    overwrite::Bool = false,
    content_authentication::Bool = false,
    paired_tb_file::Union{Nothing, AbstractString} = nothing,
    paired_tb_expected_state = nothing,
    paired_tb_writer = nothing,
    return_receipt::Bool = false,
    provenance = Dict{String, Any}(),
    geometry,
    eligibility = Dict{String, Any}(),
)
    return Base.invokelatest(
        _operator_bundle_handler(:write_real_space_operator_bundle),
        filename,
        lattice,
        degeneracies,
        operators;
        overwrite,
        content_authentication,
        paired_tb_file,
        paired_tb_expected_state,
        paired_tb_writer,
        return_receipt,
        provenance,
        geometry,
        eligibility,
    )
end

"""
Read current mathematical metadata and index extents without scanning numerical payload.

Old schemas require the separately invoked migration tool; no qualification file is read.
"""
function read_real_space_operator_bundle_manifest(filename::AbstractString; receipt_path = nothing)
    return Base.invokelatest(
        _operator_bundle_handler(:read_real_space_operator_bundle_manifest),
        filename,
        receipt_path,
    )::OperatorBundleManifest
end

"""
Read and reconstruct every operator in a compatible Packed HDF5 bundle.

Current-format reads always validate publication and complete metadata/domain rules.
The retired checksum-specific `verify_digests` keyword is not a current interface.
"""
function read_real_space_operator_bundle(filename::AbstractString; receipt_path = nothing)
    return Base.invokelatest(
        _operator_bundle_handler(:read_real_space_operator_bundle),
        filename,
        receipt_path,
    )
end

"""Map the sole packed payload when compatible, otherwise return a buffered copy."""
function read_operator_bundle_payload(
    filename::AbstractString;
    prefer_mmap::Bool = true,
    receipt_path = nothing,
)
    return Base.invokelatest(
        _operator_bundle_handler(:read_operator_bundle_payload),
        filename,
        prefer_mmap,
        receipt_path,
    )
end

"""Load only requested component ranges, preserving component-contiguous views."""
function read_operator_bundle_components(
    filename::AbstractString,
    requested_components::AbstractDict;
    prefer_mmap::Bool = true,
    receipt_path = nothing,
)
    return Base.invokelatest(
        _operator_bundle_handler(:read_operator_bundle_components),
        filename,
        requested_components,
        prefer_mmap,
        receipt_path,
    )
end

"""Compare a declared original paired TB against every stored source byte.

This is strict original-source matching, including encoded order/comments. It
must not compare transformed final operators to an untransformed input model.
"""
function validate_packed_paired_tb(
    bundle::AbstractString,
    filename::AbstractString;
    receipt_path = nothing,
)
    return Base.invokelatest(
        _operator_bundle_handler(:validate_packed_paired_tb),
        bundle,
        filename,
        receipt_path,
    )
end

"""Validate the current mathematical manifest without writing a receipt.

This does not convert legacy schemas or upgrade historical science qualification.
"""
function adopt_real_space_operator_bundle(filename::AbstractString; receipt_path = nothing)
    return Base.invokelatest(
        _operator_bundle_handler(:adopt_real_space_operator_bundle),
        filename,
        receipt_path,
    )
end

"""
Internal HDF5 extension port preserving attribute read semantics while avoiding
fixed-string length as a Julia type parameter. The caller retains ownership of
an already opened attribute; this reader closes only its temporary handles.
The already imported backend is explicit so sibling extensions can precompile
independently while IO remains free of eager HDF5 loading.
"""
function read_hdf5_attribute_value(attribute, hdf5::Module)
    datatype = hdf5.datatype(attribute)
    try
        if hdf5.API.h5t_get_class(datatype) != hdf5.API.H5T_STRING ||
           hdf5.API.h5t_is_variable_str(datatype)
            return read(attribute)
        end
        space = hdf5.dataspace(attribute)
        try
            hdf5.API.h5s_get_simple_extent_type(space) == hdf5.API.H5S_SCALAR ||
                return read(attribute)
        finally
            close(space)
        end
        buffer = Vector{UInt8}(undef, sizeof(datatype))
        # Passing the Julia array to the installed locked wrapper roots its buffer
        # for the native call. The identical file/memory datatype needs no coercion.
        hdf5.read_attribute(attribute, datatype, buffer)
        return hdf5.unpad(String(buffer), hdf5.API.h5t_get_strpad(datatype))
    finally
        close(datatype)
    end
end
