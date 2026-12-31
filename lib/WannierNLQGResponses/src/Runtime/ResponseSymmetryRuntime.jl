# Legacy q=0 photogalvanic/spin-current quantities whose pre-Stage-10 per-task policy tests retain warning-only strict fallback.
const _LEGACY_PHOTOGALVANIC_SYMMETRY_QUANTITIES =
    (:shift_current, :injection_current, :shift_spin_current, :injection_spin_current)

const RESPONSE_SYMMETRY_SUPPORTED_TASKS = Set([
    # Existing q=0 photogalvanic / spin-current families
    (:shift_current, :conventional, :integral),
    (:shift_current, :projector, :integral),
    (:shift_current, :geometric_loop, :integral),
    (:shift_current, :wilson_loop, :integral),
    (:injection_current, :conventional, :integral),
    (:shift_spin_current, :conventional, :integral),
    (:injection_spin_current, :conventional, :integral),
    (:shift_current, :conventional, :kslice),
    (:shift_current, :projector, :kslice),
    (:shift_current, :geometric_loop, :kslice),
    (:shift_current, :wilson_loop, :kslice),
    (:injection_current, :conventional, :kslice),
    (:shift_spin_current, :conventional, :kslice),
    (:injection_spin_current, :conventional, :kslice),
    # 1. LinearOpticalResponse
    (:linear_optical_response, :conventional, :integral),
    (:linear_optical_response, :projector, :integral),
    (:linear_optical_response, :conventional, :kslice),
    (:linear_optical_response, :projector, :kslice),
    # 2. LinearTransport
    (:linear_transport, :conventional, :integral),
    (:linear_transport, :projector, :integral),
    (:linear_transport, :conventional, :kslice),
    (:linear_transport, :projector, :kslice),
    # 3. IntrinsicHall
    (:intrinsic_ahc, :conventional, :integral),
    (:intrinsic_ahc, :projector, :integral),
    (:intrinsic_ahc, :conventional, :kslice),
    (:intrinsic_ahc, :projector, :kslice),
    # 4. OrbitalMagnetization
    (:orbital_magnetization, :conventional, :integral),
    (:orbital_magnetization, :projector, :integral),
    (:orbital_magnetization, :conventional, :kslice),
    (:orbital_magnetization, :projector, :kslice),
    # 5. SecondHarmonicGeneration
    (:second_harmonic_generation, :conventional, :integral),
    (:second_harmonic_generation, :conventional, :kslice),
    # 6. ThirdHarmonicGeneration
    (:third_harmonic_generation, :conventional, :integral),
    (:third_harmonic_generation, :conventional, :kslice),
    # 7. JerkCurrent
    (:jerk_current, :conventional, :integral),
    (:jerk_current, :conventional, :kslice),
    # 8. QuantumGeometry (BZ-integrated multipole conductivities + 15 KSlice observables)
    (:berry_curvature_dipole_conductivity, :conventional, :integral),
    (:berry_curvature_dipole_conductivity, :conventional, :kslice),
    (:berry_curvature_quadrupole_conductivity, :conventional, :integral),
    (:berry_curvature_quadrupole_conductivity, :conventional, :kslice),
    (:berry_curvature, :conventional, :kslice),
    (:quantum_metric, :conventional, :kslice),
    (:interband_berry_curvature, :conventional, :kslice),
    (:interband_quantum_metric, :conventional, :kslice),
    (:zeeman_interband_berry_curvature, :conventional, :kslice),
    (:zeeman_interband_quantum_metric, :conventional, :kslice),
    (:berry_curvature_dipole, :conventional, :kslice),
    (:berry_curvature_quadrupole, :conventional, :kslice),
    (:quantum_metric_dipole, :conventional, :kslice),
    (:quantum_metric_quadrupole, :conventional, :kslice),
    (:quantum_christoffel_symbol, :conventional, :kslice),
    (:quantum_hermitian_connection, :conventional, :kslice),
    (:quantum_hermitian_connection, :projector, :kslice),
    (:quantum_hermitian_connection, :wilson_loop, :kslice),
    (:shift_vector, :geometric_loop, :kslice),
    (:shift_vector, :wilson_loop, :kslice),
    (:hermitian_curvature_tensor, :conventional, :kslice),
    (:triple_phase_product, :conventional, :kslice),
    # 9. PhotonDragShiftCurrent & 10. PhotonDragInjectionCurrent (finite-q little cogroup M(q))
    (:photon_drag_shift_current, :geometric_loop, :integral),
    (:photon_drag_shift_current, :geometric_loop, :kslice),
    (:photon_drag_injection_current, :conventional, :integral),
    (:photon_drag_injection_current, :conventional, :kslice),
    # 11-12. DC and AC spin Hall conductivity (dual i-type / c-type channels with axial spin axis)
    (:spin_hall_conductivity, :conventional, :integral),
    (:spin_hall_conductivity, :conventional, :kslice),
    (:ac_spin_hall_conductivity, :conventional, :integral),
    (:ac_spin_hall_conductivity, :conventional, :kslice),
])

# Extract the unitary subgroup H = {g in M : eta_g = +1} from validated magnetic point-group operations.
function _response_unitary_subgroup(operations::Vector{ResponseSymmetryOperation})
    unitary = ResponseSymmetryOperation[op for op in operations if !op.antiunitary]
    isempty(unitary) && error("response symmetry group contains no unitary operations.")
    return unitary
end

# Extract the exact Cartesian q-little cogroup M(q) = {g=(R,eta_g) in M : ||eta_g*R*q - q||_2 <= eps}
# (or the exact intersection across multiple finite q vectors).
function _response_q_little_cogroup(
    operations::Vector{ResponseSymmetryOperation},
    q_vectors::AbstractVector{<:AbstractVector{<:Real}};
    tolerance_scale::Float64 = 1.0e-8,
)
    isempty(q_vectors) && return copy(operations)
    kept = ResponseSymmetryOperation[]
    for op in operations
        sign = op.antiunitary ? -1.0 : 1.0
        invariant = true
        for q in q_vectors
            length(q) == 3 || throw(DimensionMismatch("photon momentum vector must have length 3"))
            qv = Float64[q[1], q[2], q[3]]
            tol = tolerance_scale * max(1.0, norm(qv))
            if norm(sign .* (op.rotation_cartesian * qv) .- qv) > tol
                invariant = false
                break
            end
        end
        invariant && push!(kept, op)
    end
    isempty(kept) && error("q-little cogroup M(q) is unexpectedly empty (identity missing).")
    return kept
end

# Select the active constraint subgroup for one task bundle (unitary H for THG, M(q) for photon drag, full M otherwise).
function _response_symmetry_effective_operations(
    cfg::EffectiveTaskConfig,
    specs::Vector{NormalizedTaskSpec},
    operations::Vector{ResponseSymmetryOperation},
)
    quantities = unique(spec.quantity for spec in specs)
    if :third_harmonic_generation in quantities
        return (
            operations = _response_unitary_subgroup(operations),
            constraint_kind = "unitary_subgroup_H",
            q_vectors = Vector{Float64}[],
        )
    end
    if any(q -> q in (:photon_drag_shift_current, :photon_drag_injection_current), quantities)
        q_vectors = if cfg.photon_momentum_path !== nothing
            unique(
                Vector{Float64}[
                    collect(Float64, g.photon_momentum) for g in cfg.photon_momentum_path.groups
                ],
            )
        else
            Vector{Float64}[collect(Float64, cfg.photon_momentum)]
        end
        little = _response_q_little_cogroup(operations, q_vectors)
        return (
            operations = little,
            constraint_kind = length(q_vectors) > 1 ? "q_little_cogroup_intersection" :
                              "q_little_cogroup",
            q_vectors = q_vectors,
        )
    end
    return (
        operations = copy(operations),
        constraint_kind = "full_magnetic_point_group",
        q_vectors = Vector{Float64}[],
    )
end

# Build full magnetic group i-type / c-type tensor classification annotation for THG reports.
function _third_harmonic_full_magnetic_annotation(
    spatial_dimension::Int,
    full_operations::Vector{ResponseSymmetryOperation},
)
    p_even = response_symmetry_projector(
        :third_harmonic_generation,
        spatial_dimension,
        full_operations;
        component_part = :i_type,
    )
    p_odd = response_symmetry_projector(
        :third_harmonic_generation,
        spatial_dimension,
        full_operations;
        component_part = :c_type,
    )
    b_even = response_symmetry_basis(p_even; tolerance = 1.0e-12)
    b_odd = response_symmetry_basis(p_odd; tolerance = 1.0e-12)
    return Dict{String, Any}(
        "reduction_group" => "unitary_subgroup_H",
        "full_magnetic_group_order" => length(full_operations),
        "i_type_independent_dimension" => size(b_even, 2),
        "c_type_independent_dimension" => size(b_odd, 2),
    )
end

"""
Immutable tensor projector, basis, relations, and raw-component work plan.
"""
struct ResponseTensorSymmetryPlan
    quantity::Symbol
    component_labels::Vector{String}
    projector::Matrix{Float64}
    imaginary_projector::Matrix{Float64}
    basis::Matrix{Float64}
    imaginary_basis::Matrix{Float64}
    forbidden::Vector{String}
    imaginary_forbidden::Vector{String}
    equal::Vector{Tuple{String, String}}
    imaginary_equal::Vector{Tuple{String, String}}
    opposite::Vector{Tuple{String, String}}
    imaginary_opposite::Vector{Tuple{String, String}}
    constraint_matrix::Matrix{Float64}
    imaginary_constraint_matrix::Matrix{Float64}
    basis_support_indices::Vector{Int}
    raw_component_indices::Vector{Int}
    accumulation_path::Symbol
    projector_idempotence_residual::Float64
    imaginary_projector_idempotence_residual::Float64
end

"""
Preserve the schema-1.0 expert constructor; its single projector is interpreted
identically for both complex parts only for legacy diagnostic fixtures.
"""
function ResponseTensorSymmetryPlan(
    quantity,
    component_labels,
    projector,
    basis,
    forbidden,
    equal,
    opposite,
    constraint_matrix,
    basis_support_indices,
    raw_component_indices,
    accumulation_path,
    projector_idempotence_residual,
)
    return ResponseTensorSymmetryPlan(
        quantity,
        component_labels,
        projector,
        copy(projector),
        basis,
        copy(basis),
        forbidden,
        copy(forbidden),
        equal,
        copy(equal),
        opposite,
        copy(opposite),
        constraint_matrix,
        copy(constraint_matrix),
        basis_support_indices,
        raw_component_indices,
        accumulation_path,
        projector_idempotence_residual,
        projector_idempotence_residual,
    )
end

"""
Immutable orbit and tensor plan broadcast from the MPI root process.
"""
struct ResponseSymmetryExecutionPlan
    artifact_file::String
    artifact_sha256::String
    artifact_schema::String
    artifact_sealed::Bool
    production_eligible::Bool
    model_sha256::String
    structure_sha256::String
    policy::Symbol
    kmesh_mode::Symbol
    explanation_only::Bool
    status::Symbol
    covariance_status::String
    covariance_max_relative_residual::Union{Nothing, Float64}
    covariance_tolerance::Float64
    warnings::Vector{String}
    operations::Vector{ResponseSymmetryOperation}
    representatives::Vector{Int}
    multiplicities::Vector{Int}
    full_kpoint_count::Int
    tensor_plans::Vector{ResponseTensorSymmetryPlan}
    group_report::Dict{String, Any}
end

"""Preserve the pre-group-report execution-plan constructor for expert tests and callers."""
function ResponseSymmetryExecutionPlan(
    artifact_file,
    artifact_sha256,
    artifact_schema,
    artifact_sealed,
    production_eligible,
    model_sha256,
    structure_sha256,
    policy,
    kmesh_mode,
    explanation_only,
    status,
    covariance_status,
    covariance_max_relative_residual,
    covariance_tolerance,
    warnings,
    operations,
    representatives,
    multiplicities,
    full_kpoint_count,
    tensor_plans,
)
    return ResponseSymmetryExecutionPlan(
        artifact_file,
        artifact_sha256,
        artifact_schema,
        artifact_sealed,
        production_eligible,
        model_sha256,
        structure_sha256,
        policy,
        kmesh_mode,
        explanation_only,
        status,
        covariance_status,
        covariance_max_relative_residual,
        covariance_tolerance,
        warnings,
        operations,
        representatives,
        multiplicities,
        full_kpoint_count,
        tensor_plans,
        Dict{String, Any}(),
    )
end

"""
Preserve the schema-1.0 expert constructor as a reduced numerical plan.
"""
function ResponseSymmetryExecutionPlan(
    artifact_file,
    artifact_sha256,
    artifact_schema,
    artifact_sealed,
    production_eligible,
    model_sha256,
    structure_sha256,
    policy,
    status,
    covariance_status,
    covariance_max_relative_residual,
    covariance_tolerance,
    warnings,
    operations,
    representatives,
    multiplicities,
    full_kpoint_count,
    tensor_plans,
)
    return ResponseSymmetryExecutionPlan(
        artifact_file,
        artifact_sha256,
        artifact_schema,
        artifact_sealed,
        production_eligible,
        model_sha256,
        structure_sha256,
        policy,
        :reduced,
        false,
        status,
        covariance_status,
        covariance_max_relative_residual,
        covariance_tolerance,
        warnings,
        operations,
        representatives,
        multiplicities,
        full_kpoint_count,
        tensor_plans,
    )
end

# Normalize the public strict or diagnostic policy value.
function _response_symmetry_policy(value::AbstractString)
    policy = Symbol(_canonical_key(value))
    policy in (:strict, :diagnostic) || error(
        "response_symmetry_policy=$(repr(value)) is invalid; use \"strict\" or \"diagnostic\".",
    )
    return policy
end

"""Normalize the response-symmetry reduced/full k-mesh policy."""
function _response_symmetry_kmesh_mode(value::AbstractString)
    mode = Symbol(_canonical_key(value))
    mode in (:reduced, :full) || error(
        "response_symmetry_kmesh_mode=$(repr(value)) is invalid; use \"reduced\" or \"full\".",
    )
    return mode
end

"""Map each fused K-slice quantity to the ordered component it calculates."""
function _response_symmetry_calculated_components(specs, tensor_indices)
    components = Dict{Symbol, Any}()
    for spec in specs
        components[spec.quantity] = tensor_indices
    end
    return components
end

# Build the exact point-operation key used for group validation.
function _response_symmetry_operation_key(operation::ResponseSymmetryOperation)
    return (Tuple(vec(operation.rotation_fractional)), operation.antiunitary)
end

# Enforce exact fractional group integrity and bound Cartesian closure residuals.
function _validate_response_point_group(
    operations::Vector{ResponseSymmetryOperation};
    cartesian_tolerance::Real = 1.0e-8,
    fail_on_cartesian_residual::Bool = false,
)
    tolerance = Float64(cartesian_tolerance)
    isfinite(tolerance) && tolerance > 0.0 ||
        error("response symmetry Cartesian tolerance must be positive and finite.")
    isempty(operations) && error("response symmetry artifact contains no point-group operations.")
    key_to_index = Dict{Tuple{Tuple, Bool}, Int}()
    for (index, operation) in enumerate(operations)
        key = _response_symmetry_operation_key(operation)
        haskey(key_to_index, key) && error(
            "response symmetry point group contains duplicate operation indices $(key_to_index[key]) and $(index).",
        )
        key_to_index[key] = index
    end
    identity_key = (Tuple(vec(Matrix{Int}(I, 3, 3))), false)
    haskey(key_to_index, identity_key) ||
        error("response symmetry point group does not contain the unitary identity.")
    warning_messages = String[]
    maximum_cartesian_closure_residual = 0.0
    maximum_cartesian_closure_pair = (0, 0)
    for (left_index, left) in enumerate(operations), (right_index, right) in enumerate(operations)
        rotation = left.rotation_fractional * right.rotation_fractional
        antiunitary = xor(left.antiunitary, right.antiunitary)
        key = (Tuple(vec(rotation)), antiunitary)
        haskey(key_to_index, key) || error(
            "response symmetry point group is not closed: operation $(left_index) * $(right_index) is missing.",
        )
        product_index = key_to_index[key]
        expected_cartesian = left.rotation_cartesian * right.rotation_cartesian
        residual = maximum(abs, expected_cartesian - operations[product_index].rotation_cartesian)
        if residual > maximum_cartesian_closure_residual
            maximum_cartesian_closure_residual = residual
            maximum_cartesian_closure_pair = (left_index, right_index)
        end
    end
    for (index, operation) in enumerate(operations)
        inverse_rotation = round.(Int, inv(operation.rotation_fractional))
        key = (Tuple(vec(inverse_rotation)), operation.antiunitary)
        haskey(key_to_index, key) ||
            error("response symmetry point group has no inverse for operation $(index).")
    end
    if maximum_cartesian_closure_residual > tolerance
        message =
            "response symmetry Cartesian closure residual " *
            "$(maximum_cartesian_closure_residual) exceeds tolerance $(tolerance) " *
            "at operations $(maximum_cartesian_closure_pair)"
        if fail_on_cartesian_residual
            error(message)
        else
            @warn message
            push!(warning_messages, message)
        end
    end
    return warning_messages
end

# Require all structural qualifications declared by the artifact writer.
function _validate_response_artifact_declared_checks(artifact::ResponseSymmetryArtifact)
    symmetry = get(artifact.payload, "symmetry", nothing)
    symmetry isa AbstractDict || error("response symmetry artifact has no symmetry object.")
    checks = get(symmetry, "checks", nothing)
    checks isa AbstractDict || error("response symmetry artifact has no symmetry.checks object.")
    for key in ("identity", "inverse", "closure")
        get(checks, key, false) === true ||
            error("response symmetry artifact declared check $(key)=false or missing.")
    end
    if artifact.cartesian_rotation_policy != "legacy_raw_unspecified"
        for group_name in ("space_group", "point_group")
            group_check = get(checks, group_name, nothing)
            group_check isa AbstractDict || error(
                "response symmetry complete-contract artifact has no checks.$(group_name) object.",
            )
            get(group_check, "pass", false) === true ||
                error("response symmetry artifact declared checks.$(group_name).pass=false.")
        end
    end
    atom_mapping = get(checks, "atom_mapping", nothing)
    atom_mapping isa AbstractDict ||
        error("response symmetry artifact has no symmetry.checks.atom_mapping object.")
    haskey(atom_mapping, "pass") ||
        error("response symmetry artifact declared atom_mapping.pass missing.")
    get(atom_mapping, "pass", false) isa Bool ||
        error("response symmetry artifact atom_mapping.pass must be Boolean.")
    warning_messages = String[]
    if artifact.cartesian_rotation_policy != "legacy_raw_unspecified" &&
       get(atom_mapping, "bijection", false) !== true
        error("response symmetry complete-contract atom mapping is not a declared bijection.")
    end
    if get(atom_mapping, "pass", false) !== true
        message = "response symmetry artifact declared atom_mapping.pass=false"
        @warn message
        push!(warning_messages, message)
    end
    cartesian =
        artifact.cartesian_rotation_policy != "legacy_raw_unspecified" ?
        get(checks, "cartesian_rotation", nothing) : get(checks, "cartesian_orthogonality", nothing)
    if artifact.cartesian_rotation_policy != "legacy_raw_unspecified" &&
       !(cartesian isa AbstractDict)
        error("response symmetry complete-contract artifact has no cartesian_rotation check.")
    end
    cartesian_passed = if artifact.cartesian_rotation_policy != "legacy_raw_unspecified"
        cartesian isa AbstractDict && get(cartesian, "production_pass", false) === true
    elseif cartesian isa AbstractDict
        get(cartesian, "production_pass", get(cartesian, "pass", true)) === true
    else
        true
    end
    if !cartesian_passed
        residual =
            cartesian isa AbstractDict ?
            get(
                cartesian,
                "maximum_effective_orthogonality_residual",
                get(cartesian, "maximum_residual", "unknown"),
            ) : "missing"
        message =
            "response symmetry artifact declared Cartesian rotation qualification warning; " *
            "maximum_residual=$(residual)"
        @warn message
        push!(warning_messages, message)
    end
    if artifact.cartesian_rotation_policy != "legacy_raw_unspecified"
        stability = get(checks, "tolerance_stability", nothing)
        stability isa AbstractDict ||
            error("response symmetry complete-contract artifact has no tolerance_stability check.")
        if get(stability, "pass", false) !== true
            message = "response symmetry artifact declared tolerance_stability.pass=false"
            @warn message
            push!(warning_messages, message)
        end
    end
    return warning_messages
end

# Read writer-recorded warning strings without requiring them in legacy artifacts.
function _response_artifact_warning_messages(artifact::ResponseSymmetryArtifact)
    qualification = get(artifact.payload, "qualification", nothing)
    qualification isa AbstractDict || return String[]
    raw = get(qualification, "warnings", Any[])
    raw isa AbstractVector || error("response symmetry qualification.warnings must be an array.")
    return String[string(item) for item in raw]
end

# Extend a two-dimensional mesh with its fixed unit third axis.
function _response_symmetry_mesh3(k_mesh::Union{NTuple{1, Int}, NTuple{2, Int}, NTuple{3, Int}})
    return ntuple(axis -> axis <= length(k_mesh) ? k_mesh[axis] : 1, 3)
end

# Construct the exact modular reciprocal-grid action of one operation.
function _response_symmetry_integer_action(
    operation::ResponseSymmetryOperation,
    mesh::NTuple{3, Int},
)
    reciprocal_rotation = round.(Int, inv(operation.rotation_fractional)')
    operation.rotation_fractional' * reciprocal_rotation == Matrix{Int}(I, 3, 3) ||
        error("response symmetry fractional rotation has no exact integer reciprocal inverse.")
    operation.antiunitary && (reciprocal_rotation .*= -1)
    action = zeros(Int, 3, 3)
    for output_axis in 1:3, input_axis in 1:3
        numerator = mesh[output_axis] * reciprocal_rotation[output_axis, input_axis]
        denominator = mesh[input_axis]
        numerator % denominator == 0 || error(
            "response symmetry operation does not close k_mesh=$(mesh): " *
            "axis coefficient ($(output_axis),$(input_axis))=$(numerator)/$(denominator) is non-integral.",
        )
        action[output_axis, input_axis] = div(numerator, denominator)
    end
    return action
end

# Decode one linear Gamma-centered mesh index into zero-based coordinates.
function _response_symmetry_decode_index(index::Int, mesh::NTuple{3, Int})
    zero_index = index - 1
    first = zero_index % mesh[1]
    second = (zero_index ÷ mesh[1]) % mesh[2]
    third = zero_index ÷ (mesh[1] * mesh[2])
    return (first, second, third)
end

# Encode zero-based modular mesh coordinates into one linear index.
function _response_symmetry_encode_index(indices::NTuple{3, Int}, mesh::NTuple{3, Int})
    return indices[1] + mesh[1] * indices[2] + mesh[1] * mesh[2] * indices[3] + 1
end

# Verify and return the full mesh permutation induced by one operation.
function _response_symmetry_permutation(operation::ResponseSymmetryOperation, mesh::NTuple{3, Int})
    action = _response_symmetry_integer_action(operation, mesh)
    point_count = prod(mesh)
    permutation = Vector{Int}(undef, point_count)
    seen = falses(point_count)
    for index in 1:point_count
        coordinates = _response_symmetry_decode_index(index, mesh)
        mapped = ntuple(
            axis -> mod(
                sum(action[axis, source] * coordinates[source] for source in 1:3),
                mesh[axis],
            ),
            3,
        )
        mapped_index = _response_symmetry_encode_index(mapped, mesh)
        seen[mapped_index] &&
            error("response symmetry operation is not a permutation of k_mesh=$(mesh).")
        seen[mapped_index] = true
        permutation[index] = mapped_index
    end
    all(seen) || error("response symmetry operation does not cover the complete k mesh.")
    return permutation
end

# Merge two orbit nodes through deterministic union-find representatives.
function _response_symmetry_union!(parent::Vector{Int}, left::Int, right::Int)
    while parent[left] != left
        parent[left] = parent[parent[left]]
        left = parent[left]
    end
    while parent[right] != right
        parent[right] = parent[parent[right]]
        right = parent[right]
    end
    left == right && return nothing
    if left < right
        parent[right] = left
    else
        parent[left] = right
    end
    return nothing
end

"""Build exact Gamma-centred integer orbits and multiplicities."""
function response_symmetry_kmesh_orbits(k_mesh, operations::Vector{ResponseSymmetryOperation})
    mesh = _response_symmetry_mesh3(k_mesh)
    all(>(0), mesh) || error("response symmetry k mesh entries must be positive.")
    permutations = [_response_symmetry_permutation(operation, mesh) for operation in operations]
    point_count = prod(mesh)
    parent = collect(1:point_count)
    for permutation in permutations, index in 1:point_count
        _response_symmetry_union!(parent, index, permutation[index])
    end
    for index in 1:point_count
        root = index
        while parent[root] != root
            root = parent[root]
        end
        parent[index] = root
    end
    groups = Dict{Int, Vector{Int}}()
    for index in 1:point_count
        push!(get!(groups, parent[index], Int[]), index)
    end
    representatives = sort!([minimum(group) for group in values(groups)])
    multiplicity_by_representative =
        Dict(minimum(group) => length(group) for group in values(groups))
    multiplicities = [multiplicity_by_representative[index] for index in representatives]
    sum(multiplicities) == point_count ||
        error("response symmetry orbit multiplicities do not sum to the full k mesh.")
    return (
        representatives = representatives,
        multiplicities = multiplicities,
        permutations = permutations,
        full_kpoint_count = point_count,
    )
end

# Validate and normalize one response-validation SHA-256 string.
function _response_validation_sha256(value, context::AbstractString)
    normalized = lowercase(strip(String(value)))
    length(normalized) == 64 &&
    all(character -> character in ('0':'9') || character in ('a':'f'), normalized) ||
        throw(ArgumentError("$(context) must be a 64-character hexadecimal SHA-256 digest"))
    return normalized
end

"""
Stream a complete response-integrand covariance comparison without a full-grid cache.

The evaluator receives a one-based mesh index and its fractional k point, and
returns a component-by-frequency matrix. Every operation, source k point,
frequency, and tensor component is checked against the final-tensor action. The
antiunitary rule is already part of that real action; no additional complex
conjugation is applied here.
"""
function validate_response_integrand_covariance(
    evaluator,
    k_mesh,
    operations::Vector{ResponseSymmetryOperation};
    quantity::Symbol = :shift_current,
    spatial_dimension::Integer = 3,
    photon_energies,
    absolute_tolerance::Real = 1.0e-10,
    relative_tolerance::Real = 1.0e-8,
    input_sha256::Union{Nothing, AbstractString} = nothing,
    component_part::Symbol = :real,
)
    mesh = _response_symmetry_mesh3(k_mesh)
    all(>(0), mesh) || error("integrand covariance k-mesh entries must be positive.")
    frequencies = Float64.(collect(photon_energies))
    isempty(frequencies) && error("integrand covariance requires photon energies.")
    all(isfinite, frequencies) || error("integrand covariance photon energies are non-finite.")
    absolute_threshold = Float64(absolute_tolerance)
    relative_threshold = Float64(relative_tolerance)
    isfinite(absolute_threshold) && absolute_threshold > 0.0 ||
        error("integrand covariance absolute tolerance must be positive and finite.")
    isfinite(relative_threshold) && relative_threshold > 0.0 ||
        error("integrand covariance relative tolerance must be positive and finite.")
    normalized_input_sha256 =
        input_sha256 === nothing ? nothing :
        _response_validation_sha256(input_sha256, "integrand covariance input_sha256")

    labels = response_component_labels(quantity, spatial_dimension)
    component_count = length(labels)
    permutations = [_response_symmetry_permutation(operation, mesh) for operation in operations]
    actions = [
        response_symmetry_action_matrix(
            quantity,
            spatial_dimension,
            operation.rotation_cartesian,
            operation.antiunitary;
            component_part,
        ) for operation in operations
    ]
    maximum_absolute = 0.0
    maximum_mixed = 0.0
    squared_difference = 0.0
    squared_reference = 0.0
    nonfinite_count = 0
    worst = (operation = 0, source_kpoint = 0, target_kpoint = 0, frequency = 0, component = 0)
    evaluation_count = 0

    function evaluated(index::Int)
        coordinates = _response_symmetry_decode_index(index, mesh)
        kpoint = ntuple(axis -> coordinates[axis] / mesh[axis], 3)
        values = Matrix(evaluator(index, kpoint))
        size(values) == (component_count, length(frequencies)) || error(
            "integrand evaluator returned size $(size(values)); expected " *
            "($(component_count), $(length(frequencies))).",
        )
        evaluation_count += 1
        return values
    end

    for source in 1:prod(mesh)
        source_values = evaluated(source)
        for operation_index in eachindex(operations)
            target = permutations[operation_index][source]
            target_values = evaluated(target)
            expected_values = actions[operation_index] * source_values
            for frequency in eachindex(frequencies), component in 1:component_count
                actual = target_values[component, frequency]
                expected = expected_values[component, frequency]
                if !isfinite(actual) || !isfinite(expected)
                    nonfinite_count += 1
                    continue
                end
                difference = abs(actual - expected)
                scale = max(abs(actual), abs(expected))
                mixed = difference / (absolute_threshold + relative_threshold * scale)
                squared_difference += abs2(actual - expected)
                squared_reference += abs2(expected)
                if mixed > maximum_mixed ||
                   (mixed == maximum_mixed && difference > maximum_absolute)
                    maximum_mixed = mixed
                    maximum_absolute = difference
                    worst = (
                        operation = operation_index,
                        source_kpoint = source,
                        target_kpoint = target,
                        frequency,
                        component,
                    )
                else
                    maximum_absolute = max(maximum_absolute, difference)
                end
            end
        end
    end
    l2_relative =
        sqrt(squared_reference) <= absolute_threshold && maximum_absolute <= absolute_threshold ?
        0.0 : sqrt(squared_difference / max(squared_reference, eps(Float64)))
    pass = nonfinite_count == 0 && maximum_mixed <= 1.0 && l2_relative <= relative_threshold
    return Dict{String, Any}(
        "status" => pass ? "PASS" : "FAIL",
        "pass" => pass,
        "contract" => "stream_all_operations_kpoints_frequencies_components_no_extra_conjugation",
        "k_mesh" => collect(mesh),
        "operation_count" => length(operations),
        "kpoint_count" => prod(mesh),
        "frequency_count" => length(frequencies),
        "component_count" => component_count,
        "comparison_count" =>
            length(operations) * prod(mesh) * length(frequencies) * component_count,
        "evaluator_call_count" => evaluation_count,
        "absolute_tolerance" => absolute_threshold,
        "relative_tolerance" => relative_threshold,
        "maximum_absolute_residual" => maximum_absolute,
        "maximum_mixed_error" => maximum_mixed,
        "l2_relative" => l2_relative,
        "maximum_relative_residual" => l2_relative,
        "tolerance" => relative_threshold,
        "nonfinite_count" => nonfinite_count,
        "input_sha256" => normalized_input_sha256,
        "worst" => Dict(
            "operation_index" => worst.operation,
            "source_kpoint_index" => worst.source_kpoint,
            "target_kpoint_index" => worst.target_kpoint,
            "photon_energy_index" => worst.frequency,
            "photon_energy" => worst.frequency == 0 ? nothing : frequencies[worst.frequency],
            "component_index" => worst.component,
            "component_label" => worst.component == 0 ? nothing : labels[worst.component],
        ),
    )
end

"""Compare full-grid and reduced-grid response tensors under one mixed gate."""
function validate_response_full_grid_consistency(
    full_values::AbstractArray,
    reduced_values::AbstractArray;
    absolute_tolerance::Real = 1.0e-10,
    relative_tolerance::Real = 1.0e-8,
    nonzero_l2_relative_tolerance::Real = 1.0e-8,
    full_input_sha256::Union{Nothing, AbstractString} = nothing,
    reduced_input_sha256::Union{Nothing, AbstractString} = nothing,
)
    size(full_values) == size(reduced_values) || throw(
        DimensionMismatch(
            "full/reduced response shapes differ: $(size(full_values)) and $(size(reduced_values))",
        ),
    )
    isempty(full_values) && throw(ArgumentError("full-grid consistency arrays must not be empty"))
    absolute_threshold = Float64(absolute_tolerance)
    relative_threshold = Float64(relative_tolerance)
    l2_threshold = Float64(nonzero_l2_relative_tolerance)
    all(
        value -> isfinite(value) && value > 0.0,
        (absolute_threshold, relative_threshold, l2_threshold),
    ) || throw(ArgumentError("full-grid consistency tolerances must be positive and finite"))
    xor(full_input_sha256 === nothing, reduced_input_sha256 === nothing) &&
        throw(ArgumentError("full_input_sha256 and reduced_input_sha256 must be supplied together"))
    normalized_input_sha256 = nothing
    if full_input_sha256 !== nothing
        normalized_full = _response_validation_sha256(full_input_sha256, "full-grid input SHA-256")
        normalized_reduced =
            _response_validation_sha256(reduced_input_sha256, "reduced-grid input SHA-256")
        normalized_full == normalized_reduced ||
            throw(ArgumentError("full/reduced response inputs do not have the same SHA-256 digest"))
        normalized_input_sha256 = normalized_full
    end

    maximum_absolute = 0.0
    maximum_mixed = 0.0
    difference_square_sum = 0.0
    reference_square_sum = 0.0
    nonzero_count = 0
    nonfinite_count = 0
    worst_index = first(CartesianIndices(full_values))
    for index in CartesianIndices(full_values)
        full_value = full_values[index]
        reduced_value = reduced_values[index]
        if !isfinite(full_value) || !isfinite(reduced_value)
            nonfinite_count += 1
            continue
        end
        difference = abs(reduced_value - full_value)
        scale = max(abs(full_value), abs(reduced_value))
        mixed = difference / (absolute_threshold + relative_threshold * scale)
        if mixed > maximum_mixed || (mixed == maximum_mixed && difference > maximum_absolute)
            maximum_mixed = mixed
            maximum_absolute = difference
            worst_index = index
        else
            maximum_absolute = max(maximum_absolute, difference)
        end
        if scale > absolute_threshold
            difference_square_sum += abs2(reduced_value - full_value)
            reference_square_sum += abs2(full_value)
            nonzero_count += 1
        end
    end
    nonzero_l2_relative =
        nonzero_count == 0 ? 0.0 :
        sqrt(difference_square_sum / max(reference_square_sum, eps(Float64)))
    pass = nonfinite_count == 0 && maximum_mixed <= 1.0 && nonzero_l2_relative <= l2_threshold
    return Dict{String, Any}(
        "status" => pass ? "PASS" : "FAIL",
        "pass" => pass,
        "shape" => collect(size(full_values)),
        "element_count" => length(full_values),
        "nonzero_element_count" => nonzero_count,
        "nonfinite_count" => nonfinite_count,
        "absolute_tolerance" => absolute_threshold,
        "relative_tolerance" => relative_threshold,
        "nonzero_l2_relative_tolerance" => l2_threshold,
        "maximum_absolute_residual" => maximum_absolute,
        "maximum_mixed_error" => maximum_mixed,
        "nonzero_l2_relative" => nonzero_l2_relative,
        "worst_cartesian_index" => collect(Tuple(worst_index)),
        "same_input_sha256" => normalized_input_sha256,
    )
end

# Construct the projector basis and selected raw-component plan for one response.
function _response_tensor_symmetry_plan(
    quantity::Symbol,
    spatial_dimension::Int,
    operations::Vector{ResponseSymmetryOperation},
    ;
    numerical_reduction::Bool = true,
)
    projector_raw =
        response_symmetry_projector(quantity, spatial_dimension, operations; component_part = :real)
    imaginary_projector_raw = response_symmetry_projector(
        quantity,
        spatial_dimension,
        operations;
        component_part = :imaginary,
    )
    idempotence_residual = maximum(abs, projector_raw * projector_raw - projector_raw)
    imaginary_idempotence_residual =
        maximum(abs, imaginary_projector_raw * imaginary_projector_raw - imaginary_projector_raw)
    if idempotence_residual > 1.0e-10
        @warn "response symmetry group-average idempotence residual $(idempotence_residual) " *
              "exceeds warning threshold 1.0e-10 for quantity=$(quantity)"
    end
    basis = response_symmetry_basis(projector_raw; tolerance = 1.0e-12)
    imaginary_basis = response_symmetry_basis(imaginary_projector_raw; tolerance = 1.0e-12)
    projector = basis * basis'
    imaginary_projector = imaginary_basis * imaginary_basis'
    relations = response_symmetry_relations(quantity, spatial_dimension, projector)
    imaginary_relations =
        response_symmetry_relations(quantity, spatial_dimension, imaginary_projector)
    basis_support_indices = findall(
        index -> any(abs(value) > 1.0e-12 for value in @view basis[index, :]),
        axes(basis, 1),
    )
    full_component_indices = collect(axes(basis, 1))
    imaginary_basis_support_indices = findall(
        index -> any(abs(value) > 1.0e-12 for value in @view imaginary_basis[index, :]),
        axes(imaginary_basis, 1),
    )
    # Validation-only oracle: execute the same representatives and projector
    # through the dense response kernels without changing the public EffectiveTaskConfig.
    force_dense = lowercase(strip(get(ENV, "WANNIERNLQG_RESPONSE_SYMMETRY_FORCE_DENSE", "0"))) in
    ("1", "true", "yes", "on")
    combined_support = sort!(unique(vcat(basis_support_indices, imaginary_basis_support_indices)))
    use_selected_components =
        numerical_reduction &&
        !force_dense &&
        length(combined_support) < length(full_component_indices)
    raw_component_indices = use_selected_components ? combined_support : full_component_indices
    path =
        !numerical_reduction ? :full_kmesh_explanation_only :
        use_selected_components ? :selected_component_kernel_compact_coefficients :
        :dense_kernel_compact_coefficients
    return ResponseTensorSymmetryPlan(
        quantity,
        relations.labels,
        projector,
        imaginary_projector,
        basis,
        imaginary_basis,
        relations.forbidden,
        imaginary_relations.forbidden,
        relations.equal,
        imaginary_relations.equal,
        relations.opposite,
        imaginary_relations.opposite,
        relations.constraint_matrix,
        imaginary_relations.constraint_matrix,
        basis_support_indices,
        raw_component_indices,
        path,
        idempotence_residual,
        imaginary_idempotence_residual,
    )
end

# Convert a matrix into JSON-compatible row arrays.
function _response_symmetry_matrix_rows(matrix::AbstractMatrix)
    return [[matrix[row, column] for column in axes(matrix, 2)] for row in axes(matrix, 1)]
end

# Serialize nonzero rows of the general linear constraint X equals P X.
function _response_symmetry_linear_equations(tensor_plan::ResponseTensorSymmetryPlan)
    equations = String[]
    for row in axes(tensor_plan.constraint_matrix, 1)
        coefficients = @view tensor_plan.constraint_matrix[row, :]
        first_nonzero = findfirst(value -> abs(value) > 1.0e-12, coefficients)
        first_nonzero === nothing && continue
        scale = coefficients[first_nonzero]
        normalized = coefficients ./ scale
        terms = String[]
        for column in eachindex(normalized)
            abs(normalized[column]) > 1.0e-12 || continue
            push!(
                terms,
                @sprintf("%+.16g*%s", normalized[column], tensor_plan.component_labels[column]),
            )
        end
        push!(equations, join(terms, " ") * " = 0")
    end
    return equations
end

# Assemble the complete machine-readable response symmetry summary.
"""Emit explicit native source observations or the remaining legacy certificate fields."""
function response_symmetry_binding_metadata(plan)
    if plan.artifact_schema == NATIVE_RESPONSE_SYMMETRY_SCHEMA
        binding = plan.group_report["native_binding"]
        return (;
            artifact_source_identity = binding["artifact_source_identity"],
            model_definition_source_identity = binding["model_definition_source_identity"],
            model_binding = binding["model_binding"],
        )
    end
    return (;
        artifact_sha256 = plan.artifact_sha256,
        model_sha256 = plan.model_sha256,
        structure_sha256 = plan.structure_sha256,
    )
end

"""Describe the actual operation, orbit and tensor plan beside its calculated components."""
function _response_symmetry_summary_payload(
    plan::ResponseSymmetryExecutionPlan;
    calculated_components = Dict{Symbol, Any}(),
)
    response_entries = Dict{String, Any}()
    for tensor_plan in plan.tensor_plans
        real_part = _response_part_symmetry_model(tensor_plan, :real)
        imaginary_part = _response_part_symmetry_model(tensor_plan, :imaginary)
        real_payload = _response_part_summary_payload(real_part)
        imaginary_payload = _response_part_summary_payload(imaginary_part)
        entry = Dict{String, Any}(
            "component_labels" => tensor_plan.component_labels,
            "raw_component_count" => length(tensor_plan.raw_component_indices),
            "raw_component_indices" => tensor_plan.raw_component_indices,
            "basis_support_indices" => tensor_plan.basis_support_indices,
            "accumulation_path" => string(tensor_plan.accumulation_path),
            "projector_idempotence_residual" => tensor_plan.projector_idempotence_residual,
            "imaginary_projector_idempotence_residual" =>
                tensor_plan.imaginary_projector_idempotence_residual,
            "real_part" => real_payload,
            "imaginary_part" => imaginary_payload,
            "real_imaginary_components" => _response_ordered_slot_report(tensor_plan),
            "time_reversal" => _response_time_reversal_channel_table(tensor_plan.quantity),
            "calculated_component" => _response_calculated_component_report(
                tensor_plan,
                get(calculated_components, tensor_plan.quantity, nothing),
            ),
        )
        if tensor_plan.quantity in (:second_harmonic_generation, SPIN_HALL_QUANTITIES...)
            i_forb = _response_symmetry_forbidden_mask(real_part.projector)
            c_forb = _response_symmetry_forbidden_mask(imaginary_part.projector)
            both_forb = i_forb .& c_forb
            final_forbidden = String[
                tensor_plan.component_labels[idx] for idx in eachindex(both_forb) if both_forb[idx]
            ]
            final_allowed = String[
                tensor_plan.component_labels[idx] for idx in eachindex(both_forb) if !both_forb[idx]
            ]
            real_payload["channel_semantics"] = "pre_frequency_i_type_T_even_not_final_complex_real"
            real_payload["final_complex_forbidden"] = final_forbidden
            imaginary_payload["channel_semantics"] = "pre_frequency_c_type_T_odd_not_final_complex_imaginary"
            imaginary_payload["final_complex_forbidden"] = final_forbidden
            entry["channel_decomposition"] = "pre_frequency_i_type_and_c_type"
            entry["pre_frequency_i_type"] = _response_part_summary_payload(real_part)
            entry["pre_frequency_c_type"] = _response_part_summary_payload(imaginary_part)
            entry["final_complex_tensor_allowedness"] = Dict{String, Any}(
                "allowed" => final_allowed,
                "forbidden" => final_forbidden,
                "real_part_forbidden" => final_forbidden,
                "imaginary_part_forbidden" => final_forbidden,
                "note" =>
                    tensor_plan.quantity in SPIN_HALL_QUANTITIES ?
                    "Finite broadening eta > 0 and AC frequencies mix Re/Im of the i-type (T-even, Im M_nm) and c-type (T-odd, Re M_nm) Kubo channels; a final complex spin Hall slot is forbidden only when forbidden in BOTH pre_frequency_i_type and pre_frequency_c_type." :
                    "Causal frequency factors mix Re/Im of each pre-frequency channel; a final complex SHG slot is forbidden only when forbidden in BOTH pre_frequency_i_type and pre_frequency_c_type.",
            )
        end
        response_entries[string(tensor_plan.quantity)] = entry
    end
    effective_subgroup = get(
        plan.group_report,
        "effective_constraint_subgroup",
        Dict{String, Any}(
            "kind" => "full_magnetic_point_group",
            "operation_count" => length(plan.operations),
            "full_operation_count" => length(plan.operations),
            "q_vectors_inv_ang" => Vector{Float64}[],
        ),
    )
    payload = Dict{String, Any}(
        "schema" =>
            plan.artifact_schema == NATIVE_RESPONSE_SYMMETRY_SCHEMA ?
            "wanniernlqg.response-symmetry-summary/2.0" :
            "wanniernlqg.response-symmetry-summary/1.0",
        "status" => string(plan.status),
        "policy" => string(plan.policy),
        "kmesh_mode" => string(plan.kmesh_mode),
        "explanation_only" => plan.explanation_only,
        "numerical_tensor_projection_applied" =>
            plan.kmesh_mode == :reduced && !plan.explanation_only,
        "warnings" => plan.warnings,
        "artifact_file" => basename(plan.artifact_file),
        (
            String(key) => value for
            (key, value) in pairs(response_symmetry_binding_metadata(plan))
        )...,
        "artifact_schema" => plan.artifact_schema,
        "artifact_sealed" => plan.artifact_sealed,
        "production_eligible" => plan.production_eligible,
        "integrand_covariance" => Dict(
            "status" => plan.covariance_status,
            "maximum_relative_residual" => plan.covariance_max_relative_residual,
            "tolerance" => plan.covariance_tolerance,
        ),
        "k_mesh" => Dict(
            "full_kpoint_count" => plan.full_kpoint_count,
            "representative_count" => length(plan.representatives),
            "representatives_one_based" => plan.representatives,
            "multiplicities" => plan.multiplicities,
            "reduction_factor" => plan.full_kpoint_count / length(plan.representatives),
        ),
        "group_classification" =>
            get(plan.group_report, "group_classification", Dict("status" => "UNRESOLVED")),
        "active_constraint_group" =>
            get(plan.group_report, "active_constraint_group", Dict("status" => "UNRESOLVED")),
        "effective_constraint_subgroup" => effective_subgroup,
        "generators" => get(plan.group_report, "generators", Dict("status" => "UNRESOLVED")),
        "classification_source" =>
            get(plan.group_report, "classification_source", Dict("status" => "NOT_RECORDED")),
        "responses" => response_entries,
    )
    if haskey(plan.group_report, "third_harmonic_full_magnetic_classification")
        payload["third_harmonic_full_magnetic_classification"] =
            plan.group_report["third_harmonic_full_magnetic_classification"]
    end
    if haskey(plan.group_report, "runtime_covariance_verification")
        payload["runtime_covariance_verification"] =
            plan.group_report["runtime_covariance_verification"]
    end
    if haskey(plan.group_report, "real_space_representation_verification")
        payload["real_space_representation_verification"] =
            plan.group_report["real_space_representation_verification"]
    end
    if haskey(plan.group_report, "whole_domain_coverage_certified")
        payload["whole_domain_coverage_certified"] =
            plan.group_report["whole_domain_coverage_certified"]
    end
    return payload
end

# Write the projector, basis, orbit, and relation summary beside results.
function _write_response_symmetry_summary(
    plan::ResponseSymmetryExecutionPlan,
    run_dir::AbstractString,
    ;
    calculated_components = Dict{Symbol, Any}(),
)
    path = joinpath(run_dir, "response_symmetry_summary.json")
    open(path, "w") do io
        write(
            io,
            progress_json_value(_response_symmetry_summary_payload(plan; calculated_components)),
            '\n',
        )
    end
    return path
end

# Return the Cartesian tensor axis dimension consumed by a response driver (3 for always-3D drivers, cfg.spatial_dimension for IntegralDriver currents).
function _response_symmetry_tensor_spatial_dimension(quantity::Symbol, cfg_spatial_dimension::Int)
    return quantity in (
        :shift_current,
        :injection_current,
        :shift_spin_current,
        :injection_spin_current,
        :photon_drag_shift_current,
        :photon_drag_injection_current,
        SPIN_HALL_QUANTITIES...,
    ) ? cfg_spatial_dimension : 3
end

include("ResponseSymmetryRealSpaceVerification.jl")
include("ResponseSymmetryCovarianceProbes.jl")
include("ResponseSymmetryReporting.jl")
