# Look up the tensor plan for one normalized response quantity.
function response_tensor_symmetry_plan(plan::ResponseSymmetryExecutionPlan, quantity::Symbol)
    index = findfirst(tensor_plan -> tensor_plan.quantity == quantity, plan.tensor_plans)
    index === nothing && error("missing response tensor symmetry plan for quantity=$(quantity)")
    return plan.tensor_plans[index]
end

# Report the actual raw-component workload used by the task bundle.
function response_symmetry_component_workload(
    plan::ResponseSymmetryExecutionPlan,
    specs::Vector{NormalizedTaskSpec},
    num_photon_energies::Int,
)
    return num_photon_energies * sum(
        length(response_tensor_symmetry_plan(plan, spec.quantity).raw_component_indices) for
        spec in specs
    )
end

# Reconstruct compact coefficients and enforce the unified split Re/Im projector on states.
function apply_response_symmetry!(states, plan::ResponseSymmetryExecutionPlan)
    (plan.kmesh_mode == :full || plan.explanation_only) && return nothing
    for state in states
        tensor_plan = response_tensor_symmetry_plan(plan, state.spec.quantity)
        dim = size(state.global_data, 2)
        components = response_component_tuples(state.spec.quantity, dim)
        ncomp = length(components)
        ri_proj = _response_real_imaginary_projectors(tensor_plan)
        re_forb = _response_symmetry_forbidden_mask(ri_proj.real_projector)
        im_forb = _response_symmetry_forbidden_mask(ri_proj.imaginary_projector)
        raw_re = zeros(Float64, ncomp)
        raw_im = zeros(Float64, ncomp)
        proj_re = zeros(Float64, ncomp)
        proj_im = zeros(Float64, ncomp)
        for energy_index in axes(state.global_data, 1)
            for (cidx, comp) in enumerate(components)
                val = state.global_data[(energy_index, comp...)...]
                raw_re[cidx] = real(val)
                raw_im[cidx] = imag(val)
            end
            _project_response_vector!(proj_re, raw_re, ri_proj.real_basis, re_forb)
            _project_response_vector!(proj_im, raw_im, ri_proj.imaginary_basis, im_forb)
            for (cidx, comp) in enumerate(components)
                state.global_data[(energy_index, comp...)...] =
                    complex(proj_re[cidx], proj_im[cidx])
            end
        end
    end
    return nothing
end

# Return a BitVector marking components whose projector row norm is below tolerance (symmetry-forbidden).
function _response_symmetry_forbidden_mask(
    projector::AbstractMatrix{Float64};
    tolerance::Float64 = 1.0e-10,
)
    Base.require_one_based_indexing(projector)
    return BitVector(norm(@view projector[i, :]) <= tolerance for i in axes(projector, 1))
end

# Project one flat response-component vector through an orthonormal symmetry basis and zero forbidden slots exactly.
function _project_response_vector!(
    dest::AbstractVector{T},
    src::AbstractVector{T},
    basis::AbstractMatrix{Float64},
    forbidden::BitVector,
) where {T <: Union{Float64, ComplexF64}}
    Base.require_one_based_indexing(dest, src, basis, forbidden)
    n = size(basis, 1)
    length(dest) == n && length(src) == n && length(forbidden) == n || throw(
        DimensionMismatch(
            "symmetry projection vector length mismatch: dest=$(length(dest)), src=$(length(src)), basis=$(size(basis)), forbidden=$(length(forbidden))",
        ),
    )
    if size(basis, 2) == 0
        fill!(dest, zero(T))
        return dest
    end
    coeffs = transpose(basis) * src
    mul!(dest, basis, coeffs)
    @inbounds for i in 1:n
        forbidden[i] && (dest[i] = zero(T))
    end
    return dest
end

# Select the conventional tensor symbol used only in the human-readable report.
function _response_symmetry_tensor_symbol(quantity::Symbol)
    return quantity == :shift_current ? "σ" :
           quantity == :injection_current ? "η" :
           quantity == :shift_spin_current ? "σˢ" :
           quantity == :injection_spin_current ? "ηˢ" :
           quantity in (:linear_optical_response, :linear_transport, :intrinsic_ahc) ? "σ" :
           quantity == :orbital_magnetization ? "M" :
           quantity == :second_harmonic_generation ? "χ⁽²⁾" :
           quantity == :third_harmonic_generation ? "χ⁽³⁾" :
           quantity == :jerk_current ? "J" :
           quantity == :berry_curvature_dipole_conductivity ? "σᴮᶜᴰ" :
           quantity == :berry_curvature_quadrupole_conductivity ? "σᴮᶜQ" :
           quantity in (:berry_curvature, :interband_berry_curvature) ? "Ω" :
           quantity in (:quantum_metric, :interband_quantum_metric) ? "g" :
           quantity == :zeeman_interband_berry_curvature ? "Ωᶻ" :
           quantity == :zeeman_interband_quantum_metric ? "gᶻ" :
           quantity == :berry_curvature_dipole ? "D" :
           quantity == :berry_curvature_quadrupole ? "Q" :
           quantity == :quantum_metric_dipole ? "G" :
           quantity == :quantum_metric_quadrupole ? "Qᵍ" :
           quantity == :quantum_christoffel_symbol ? "Γ" :
           quantity == :quantum_hermitian_connection ? "C" :
           quantity == :shift_vector ? "R" :
           quantity == :hermitian_curvature_tensor ? "F" :
           quantity == :triple_phase_product ? "W" :
           quantity == :photon_drag_shift_current ? "σᵖᵈ" :
           quantity == :photon_drag_injection_current ? "ηᵖᵈ" :
           quantity in SPIN_HALL_QUANTITIES ? "σˢᴴ" : "T"
end

# Prefix one Cartesian label without changing the machine-readable label contract.
function _response_symmetry_display_component(quantity::Symbol, label::AbstractString)
    return _response_symmetry_tensor_symbol(quantity) * "_" * String(label)
end

# Build signed graph classes while isolating inconsistent components as forbidden.
function _response_symmetry_signed_classes(
    labels::Vector{String},
    projector::AbstractMatrix,
    forbidden_labels::Vector{String},
    equal_pairs::Vector{Tuple{String, String}},
    opposite_pairs::Vector{Tuple{String, String}},
)
    label_to_index = Dict(label => index for (index, label) in pairs(labels))
    forbidden = Set(forbidden_labels)
    active = BitVector(norm(@view(projector[index, :])) > 1.0e-10 for index in eachindex(labels))
    adjacency = [Tuple{Int, Int}[] for _ in labels]
    for (left, right, sign) in ((left, right, 1) for (left, right) in equal_pairs)
        left_index = label_to_index[left]
        right_index = label_to_index[right]
        (left in forbidden || right in forbidden || !active[left_index] || !active[right_index]) &&
            continue
        push!(adjacency[left_index], (right_index, sign))
        push!(adjacency[right_index], (left_index, sign))
    end
    for (left, right) in opposite_pairs
        left_index = label_to_index[left]
        right_index = label_to_index[right]
        (left in forbidden || right in forbidden || !active[left_index] || !active[right_index]) &&
            continue
        push!(adjacency[left_index], (right_index, -1))
        push!(adjacency[right_index], (left_index, -1))
    end
    signs = zeros(Int, length(labels))
    classes = NamedTuple[]
    inconsistent_indices = Int[]
    for root in eachindex(labels)
        (labels[root] in forbidden || !active[root]) && continue
        signs[root] != 0 && continue
        signs[root] = 1
        queue = Int[root]
        members = Int[]
        inconsistent = false
        while !isempty(queue)
            current = popfirst!(queue)
            push!(members, current)
            for (target, edge_sign) in adjacency[current]
                expected = signs[current] * edge_sign
                if signs[target] == 0
                    signs[target] = expected
                    push!(queue, target)
                elseif signs[target] != expected
                    inconsistent = true
                end
            end
        end
        sort!(members)
        if inconsistent
            append!(inconsistent_indices, members)
            continue
        end
        representative_sign = signs[first(members)]
        class_signs = Int[signs[index] * representative_sign for index in members]
        push!(classes, (members = members, signs = class_signs))
    end
    sort!(unique!(inconsistent_indices))
    return (classes = classes, inconsistent_indices = inconsistent_indices)
end

# Verify that graph classes exactly represent the projector, not general constraints.
function _response_symmetry_simple_class_model(
    projector::AbstractMatrix,
    basis::AbstractMatrix,
    classes::Vector{NamedTuple};
    tolerance::Float64 = 1.0e-9,
)
    length(classes) == size(basis, 2) || return false
    ideal = zeros(Float64, size(projector))
    for class in classes
        normalization = length(class.members)
        for (left_position, left) in pairs(class.members),
            (right_position, right) in pairs(class.members)

            ideal[left, right] =
                class.signs[left_position] * class.signs[right_position] / normalization
        end
    end
    active = findall(index -> ideal[index, index] > 0.0, axes(ideal, 1))
    inactive = setdiff(collect(axes(ideal, 1)), active)
    active_residual =
        isempty(active) ? 0.0 :
        maximum(abs, ideal[active, active] - projector[active, active]; init = 0.0)
    inactive_leakage = isempty(inactive) ? 0.0 : maximum(abs, projector[inactive, :]; init = 0.0)
    return active_residual <= tolerance && inactive_leakage <= 1.0e-7
end

# Select the earliest linearly independent basis rows for general constraints.
function _response_symmetry_general_representative_indices(
    basis::AbstractMatrix;
    tolerance::Float64 = 1.0e-12,
)
    dimension = size(basis, 2)
    dimension == 0 && return Int[]
    orthonormal = Vector{Vector{Float64}}()
    selected = Int[]
    for row in axes(basis, 1)
        candidate = Vector{Float64}(@view basis[row, :])
        for direction in orthonormal
            candidate .-= dot(direction, candidate) .* direction
        end
        magnitude = norm(candidate)
        magnitude > tolerance || continue
        push!(orthonormal, candidate ./ magnitude)
        push!(selected, row)
        length(selected) == dimension && break
    end
    length(selected) == dimension || error(
        "could not select $(dimension) independent component rows from response symmetry basis",
    )
    return selected
end

"""Return the Real-part and Imaginary-part time-reversal parities for any supported response."""
function _response_time_reversal_channel_table(quantity::Symbol)
    quantity == :shift_current && return (
        real_part = :even,
        imaginary_part = :odd,
        description = "charge shift: Real part even, Imaginary part odd",
    )
    quantity == :injection_current && return (
        real_part = :odd,
        imaginary_part = :even,
        description = "charge injection: Real part odd, Imaginary part even",
    )
    quantity == :shift_spin_current && return (
        real_part = :odd,
        imaginary_part = :even,
        description = "spin shift: Real part odd, Imaginary part even",
    )
    quantity == :injection_spin_current && return (
        real_part = :even,
        imaginary_part = :odd,
        description = "spin injection: Real part even, Imaginary part odd",
    )
    quantity == :linear_optical_response && return (
        real_part = :onsager_split,
        imaginary_part = :onsager_split,
        description = "Onsager reciprocity: symmetric part (drude/metric) T-even, antisymmetric part (Berry curvature) T-odd for both Re and Im",
    )
    quantity == :linear_transport && return (
        real_part = :onsager_split,
        imaginary_part = :identically_zero,
        description = "DC Onsager reciprocity: pure real, symmetric part T-even, antisymmetric part T-odd",
    )
    quantity == :intrinsic_ahc && return (
        real_part = :odd,
        imaginary_part = :identically_zero,
        description = "intrinsic anomalous Hall conductivity: pure real antisymmetric polar 2-form, T-odd",
    )
    quantity == :orbital_magnetization && return (
        real_part = :odd,
        imaginary_part = :identically_zero,
        description = "orbital magnetization: pure real axial vector, T-odd",
    )
    quantity == :second_harmonic_generation && return (
        real_part = :i_type_even,
        imaginary_part = :c_type_odd,
        description = "SHG pre-frequency i/c split: chi real(M) & sigma im*imag(M) are i-type (T-even); chi im*imag(M) & sigma real(M) are c-type (T-odd)",
    )
    quantity in SPIN_HALL_QUANTITIES && return (
        real_part = :i_type_even,
        imaginary_part = :c_type_odd,
        description = "spin Hall conductivity dual i/c split: intrinsic spin Berry curvature channel (Im M_nm) is i-type (T-even, axial spin axis); magnetic/dissipative channel (Re M_nm) is c-type (T-odd, axial spin axis); finite eta or AC frequencies mix both into complex Re/Im",
    )
    quantity == :third_harmonic_generation && return (
        real_part = :unitary_subgroup_H,
        imaginary_part = :unitary_subgroup_H,
        description = "THG reduction uses unitary subgroup H (eta_g = +1); full magnetic group i/c counts annotated separately",
    )
    quantity == :jerk_current && return (
        real_part = :even,
        imaginary_part = :odd,
        description = "jerk current: optical-field swap (b<->c), Real part even, Imaginary part odd",
    )
    quantity == :berry_curvature_dipole_conductivity && return (
        real_part = :even,
        imaginary_part = :identically_zero,
        description = "BCD DC conductivity: pure real polar rank-3 tensor, T-even",
    )
    quantity == :berry_curvature_quadrupole_conductivity && return (
        real_part = :odd,
        imaginary_part = :identically_zero,
        description = "BCQ DC conductivity: pure real polar rank-4 tensor, T-odd",
    )
    quantity in (:berry_curvature, :interband_berry_curvature) && return (
        real_part = :odd,
        imaginary_part = :identically_zero,
        description = "Berry curvature: pure real antisymmetric polar 2-form, T-odd",
    )
    quantity in (:quantum_metric, :interband_quantum_metric) && return (
        real_part = :even,
        imaginary_part = :identically_zero,
        description = "quantum metric: pure real symmetric polar rank-2 tensor, T-even",
    )
    quantity == :zeeman_interband_berry_curvature && return (
        real_part = :even,
        imaginary_part = :identically_zero,
        description = "Zeeman interband Berry curvature: pure real axial-polar rank-2 tensor, T-even",
    )
    quantity == :zeeman_interband_quantum_metric && return (
        real_part = :odd,
        imaginary_part = :identically_zero,
        description = "Zeeman interband quantum metric: pure real axial-polar rank-2 tensor, T-odd",
    )
    quantity == :berry_curvature_dipole && return (
        real_part = :even,
        imaginary_part = :identically_zero,
        description = "Berry curvature dipole: pure real polar rank-3 tensor, T-even",
    )
    quantity == :berry_curvature_quadrupole && return (
        real_part = :odd,
        imaginary_part = :identically_zero,
        description = "Berry curvature quadrupole: pure real polar rank-4 tensor, T-odd",
    )
    quantity == :quantum_metric_dipole && return (
        real_part = :odd,
        imaginary_part = :identically_zero,
        description = "quantum metric dipole: pure real polar rank-3 tensor, T-odd",
    )
    quantity == :quantum_metric_quadrupole && return (
        real_part = :even,
        imaginary_part = :identically_zero,
        description = "quantum metric quadrupole: pure real polar rank-4 tensor, T-even",
    )
    quantity == :quantum_christoffel_symbol && return (
        real_part = :odd,
        imaginary_part = :identically_zero,
        description = "quantum Christoffel symbol: pure real polar rank-3 tensor, T-odd",
    )
    quantity == :quantum_hermitian_connection && return (
        real_part = :odd,
        imaginary_part = :even,
        description = "quantum Hermitian connection: Real part T-odd, Imaginary part T-even",
    )
    quantity in (:shift_vector, :triple_phase_product) && return (
        real_part = :even,
        imaginary_part = :odd,
        description = "$(quantity): Real part T-even, Imaginary part T-odd",
    )
    quantity == :hermitian_curvature_tensor && return (
        real_part = :even,
        imaginary_part = :odd,
        description = "Hermitian curvature tensor: Real antisymmetric (b,a) T-even, Imaginary symmetric (b,a) T-odd",
    )
    quantity == :photon_drag_shift_current && return (
        real_part = :even,
        imaginary_part = :odd,
        description = "finite-q photon-drag shift under M(q): Real part even (PT-forbidden), Imaginary part odd (PT-allowed)",
    )
    quantity == :photon_drag_injection_current && return (
        real_part = :odd,
        imaginary_part = :even,
        description = "finite-q photon-drag injection under M(q): Real part odd (PT-allowed), Imaginary part even (PT-forbidden)",
    )
    throw(ArgumentError("time-reversal channel table is unavailable for $(quantity)"))
end

"""Report whether a component combination survives a symmetry projector."""
_response_symmetry_allowed(projector, vector) = norm(projector * vector) > 1.0e-10

"""Infer the Cartesian spatial dimension represented by a tensor plan."""
function _response_tensor_dimension(tensor_plan::ResponseTensorSymmetryPlan)
    n = length(tensor_plan.component_labels)
    for d in 1:3
        length(response_component_tuples(tensor_plan.quantity, d)) == n && return d
    end
    return nothing
end

"""Build the Real and Imaginary projectors appropriate for one response tensor plan."""
function _response_real_imaginary_projectors(tensor_plan::ResponseTensorSymmetryPlan)
    dimension = _response_tensor_dimension(tensor_plan)
    dimension === nothing && error("cannot infer tensor dimension for response-symmetry report")
    spec = Responses._response_symmetry_spec(tensor_plan.quantity)
    components = response_component_tuples(tensor_plan.quantity, dimension)
    n = length(components)
    if spec.pure_real
        real_basis = response_symmetry_basis(tensor_plan.projector; tolerance = 1.0e-12)
        return (
            real_projector = real_basis * transpose(real_basis),
            real_basis = real_basis,
            imaginary_projector = zeros(Float64, n, n),
            imaginary_basis = zeros(Float64, n, 0),
        )
    end
    if spec.anti_mode in (:swap_last2_plus, :swap_last2_minus, :swap_23_plus, :swap_12_minus)
        component_index = Dict(component => index for (index, component) in pairs(components))
        real_exchange = zeros(Float64, n, n)
        imaginary_exchange = zeros(Float64, n, n)
        for (index, component) in pairs(components)
            exchanged = if spec.anti_mode == :swap_23_plus
                (component[1], component[3], component[2], component[4])
            elseif spec.anti_mode == :swap_12_minus
                (component[2], component[1], component[3], component[4])
            else
                prefix = Base.front(Base.front(component))
                b, c = component[(end - 1):end]
                (prefix..., c, b)
            end
            exchanged_index = component_index[exchanged]
            if spec.anti_mode == :swap_12_minus
                # HCT: Real part is antisymmetric in (1,2), Imaginary part is symmetric in (1,2).
                real_exchange[index, index] += 0.5
                real_exchange[index, exchanged_index] -= 0.5
                imaginary_exchange[index, index] += 0.5
                imaginary_exchange[index, exchanged_index] += 0.5
            else
                real_exchange[index, index] += 0.5
                real_exchange[index, exchanged_index] += 0.5
                imaginary_exchange[index, index] += 0.5
                imaginary_exchange[index, exchanged_index] -= 0.5
            end
        end
        real_raw = real_exchange * tensor_plan.projector * real_exchange
        imaginary_raw = imaginary_exchange * tensor_plan.imaginary_projector * imaginary_exchange
        real_basis = response_symmetry_basis(real_raw; tolerance = 1.0e-12)
        imaginary_basis = response_symmetry_basis(imaginary_raw; tolerance = 1.0e-12)
        return (
            real_projector = real_basis * transpose(real_basis),
            real_basis = real_basis,
            imaginary_projector = imaginary_basis * transpose(imaginary_basis),
            imaginary_basis = imaginary_basis,
        )
    end
    real_basis = response_symmetry_basis(tensor_plan.projector; tolerance = 1.0e-12)
    imaginary_basis = response_symmetry_basis(tensor_plan.imaginary_projector; tolerance = 1.0e-12)
    return (
        real_projector = real_basis * transpose(real_basis),
        real_basis = real_basis,
        imaginary_projector = imaginary_basis * transpose(imaginary_basis),
        imaginary_basis = imaginary_basis,
    )
end

"""List Real/Imaginary allowedness for every Cartesian tensor component."""
function _response_ordered_slot_report(tensor_plan::ResponseTensorSymmetryPlan)
    projections = _response_real_imaginary_projectors(tensor_plan)
    dimension = _response_tensor_dimension(tensor_plan)
    dimension === nothing && error("cannot infer tensor dimension for response-symmetry report")
    spec = Responses._response_symmetry_spec(tensor_plan.quantity)
    components = response_component_tuples(tensor_plan.quantity, dimension)
    if tensor_plan.quantity in (:second_harmonic_generation, SPIN_HALL_QUANTITIES...)
        return [
            begin
                i_allowed = norm(@view(projections.real_projector[index, :])) > 1.0e-10
                c_allowed = norm(@view(projections.imaginary_projector[index, :])) > 1.0e-10
                final_allowed = i_allowed || c_allowed
                (
                    component = _response_symmetry_display_component(tensor_plan.quantity, label),
                    slot = label,
                    real_part = final_allowed ? :allowed : :forbidden,
                    imaginary_part = final_allowed ? :allowed : :forbidden,
                    pre_frequency_i_type = i_allowed ? :allowed : :forbidden,
                    pre_frequency_c_type = c_allowed ? :allowed : :forbidden,
                )
            end for (index, (label, _)) in enumerate(zip(tensor_plan.component_labels, components))
        ]
    end
    return [
        begin
            im_zero =
                spec.pure_real ||
                (
                    spec.anti_mode in (:swap_last2_plus, :swap_last2_minus) &&
                    component[end - 1] == component[end]
                ) ||
                (spec.anti_mode == :swap_23_plus && component[2] == component[3])
            re_zero = spec.anti_mode == :swap_12_minus && component[1] == component[2]
            (
                component = _response_symmetry_display_component(tensor_plan.quantity, label),
                slot = label,
                real_part = re_zero ? :identically_zero :
                            norm(@view(projections.real_projector[index, :])) > 1.0e-10 ? :allowed :
                            :forbidden,
                imaginary_part = im_zero ? :identically_zero :
                                 norm(@view(projections.imaginary_projector[index, :])) > 1.0e-10 ?
                                 :allowed : :forbidden,
            )
        end for
        (index, (label, component)) in enumerate(zip(tensor_plan.component_labels, components))
    ]
end

"""Describe the calculated K-slice component after the complete slot inventory."""
function _response_calculated_component_report(tensor_plan, calculated_component)
    calculated_component === nothing && return nothing
    component = Tuple(Int.(collect(calculated_component)))
    components = response_component_tuples(
        tensor_plan.quantity,
        something(_response_tensor_dimension(tensor_plan), 1),
    )
    index = findfirst(==(component), components)
    index === nothing && return (component = join(component), status = :not_a_tensor_slot)
    return _response_ordered_slot_report(tensor_plan)[index]
end

"""Build one filtered Real- or Imaginary-part relation model for reporting."""
function _response_part_symmetry_model(
    tensor_plan::ResponseTensorSymmetryPlan,
    component_part::Symbol,
)
    component_part in (:real, :imaginary) || throw(
        ArgumentError("component_part must be :real or :imaginary; got $(repr(component_part))"),
    )
    projections = _response_real_imaginary_projectors(tensor_plan)
    projector =
        component_part == :real ? projections.real_projector : projections.imaginary_projector
    basis = component_part == :real ? projections.real_basis : projections.imaginary_basis
    dimension = _response_tensor_dimension(tensor_plan)
    dimension === nothing && error("cannot infer tensor dimension for response-symmetry report")
    relations = response_symmetry_relations(tensor_plan.quantity, dimension, projector)
    signed = _response_symmetry_signed_classes(
        tensor_plan.component_labels,
        projector,
        relations.forbidden,
        relations.equal,
        relations.opposite,
    )
    inconsistent_labels = tensor_plan.component_labels[signed.inconsistent_indices]
    forbidden_labels = sort!(
        unique(vcat(relations.forbidden, inconsistent_labels));
        by = label -> findfirst(==(label), tensor_plan.component_labels),
    )
    simple =
        isempty(signed.inconsistent_indices) &&
        _response_symmetry_simple_class_model(projector, basis, signed.classes)
    representative_indices =
        simple ? Int[first(class.members) for class in signed.classes] :
        _response_symmetry_general_representative_indices(basis)
    part_label =
        tensor_plan.quantity in SPIN_HALL_QUANTITIES ?
        (component_part == :real ? "i-type" : "c-type") : (component_part == :real ? "Re" : "Im")
    relation_lines = String[]
    equal_pairs = Tuple{String, String}[]
    opposite_pairs = Tuple{String, String}[]
    for class in signed.classes
        for left_position in eachindex(class.members),
            right_position in (left_position + 1):length(class.members)

            left = tensor_plan.component_labels[class.members[left_position]]
            right = tensor_plan.component_labels[class.members[right_position]]
            if class.signs[left_position] == class.signs[right_position]
                push!(equal_pairs, (left, right))
            else
                push!(opposite_pairs, (left, right))
            end
        end
        length(class.members) > 1 || continue
        formatted = String[]
        for (position, index) in pairs(class.members)
            component = _response_symmetry_display_component(
                tensor_plan.quantity,
                tensor_plan.component_labels[index],
            )
            term = "$(part_label) $(component)"
            push!(formatted, class.signs[position] == 1 ? term : "-" * term)
        end
        push!(relation_lines, join(formatted, " = "))
    end
    simple || push!(relation_lines, "general tensor constraints; see JSON")
    return (
        component_part = component_part,
        component_labels = copy(tensor_plan.component_labels),
        projector = projector,
        basis = basis,
        constraint_matrix = Matrix{Float64}(I, size(projector)...) - projector,
        independent_dimension = size(basis, 2),
        representatives = String[
            _response_symmetry_display_component(
                tensor_plan.quantity,
                tensor_plan.component_labels[index],
            ) for index in representative_indices
        ],
        forbidden = forbidden_labels,
        equal = equal_pairs,
        opposite = opposite_pairs,
        relation_lines = relation_lines,
        simple_signed_equivalence_classes = simple,
        inconsistent_sign_components = String[inconsistent_labels...],
    )
end

# Preserve the internal single-argument helper for focused graph diagnostics.
function _response_symmetry_signed_classes(tensor_plan::ResponseTensorSymmetryPlan)
    return _response_symmetry_signed_classes(
        tensor_plan.component_labels,
        tensor_plan.projector,
        tensor_plan.forbidden,
        tensor_plan.equal,
        tensor_plan.opposite,
    )
end

"""Serialize one Real/Imaginary relation model without ambiguous zero-row pairs."""
function _response_part_summary_payload(model)
    labels = size(model.projector, 1)
    equations = String[]
    for row in 1:labels
        coefficients = @view model.constraint_matrix[row, :]
        first_nonzero = findfirst(value -> abs(value) > 1.0e-12, coefficients)
        first_nonzero === nothing && continue
        normalized = coefficients ./ coefficients[first_nonzero]
        terms = String[]
        for column in eachindex(normalized)
            abs(normalized[column]) > 1.0e-12 || continue
            push!(terms, @sprintf("%+.16g*%s", normalized[column], model.component_labels[column]))
        end
        push!(equations, join(terms, " ") * " = 0")
    end
    return Dict{String, Any}(
        "independent_dimension" => model.independent_dimension,
        "independent_representatives" => model.representatives,
        "forbidden" => model.forbidden,
        "equal" => [collect(pair) for pair in model.equal],
        "opposite" => [collect(pair) for pair in model.opposite],
        "symmetry_relations" => model.relation_lines,
        "projector" => _response_symmetry_matrix_rows(model.projector),
        "basis" => _response_symmetry_matrix_rows(model.basis),
        "constraint_matrix_I_minus_P" => _response_symmetry_matrix_rows(model.constraint_matrix),
        "constraint_equations" => equations,
        "simple_signed_equivalence_classes" => model.simple_signed_equivalence_classes,
        "inconsistent_sign_components" => model.inconsistent_sign_components,
    )
end

"""Return one layered, deterministic human-readable tensor symmetry summary."""
function response_symmetry_human_summary(
    tensor_plan::ResponseTensorSymmetryPlan,
    plan::ResponseSymmetryExecutionPlan,
    ;
    calculated_component = nothing,
)
    real_part = _response_part_symmetry_model(tensor_plan, :real)
    imaginary_part = _response_part_symmetry_model(tensor_plan, :imaginary)
    is_dual_ic = tensor_plan.quantity in (:second_harmonic_generation, SPIN_HALL_QUANTITIES...)
    dual_final_forbidden = if is_dual_ic
        i_forb = _response_symmetry_forbidden_mask(real_part.projector)
        c_forb = _response_symmetry_forbidden_mask(imaginary_part.projector)
        both_forb = i_forb .& c_forb
        String[
            _response_symmetry_display_component(
                tensor_plan.quantity,
                tensor_plan.component_labels[idx],
            ) for idx in eachindex(both_forb) if both_forb[idx]
        ]
    else
        String[]
    end
    qualification_note =
        tensor_plan.quantity in SPIN_HALL_QUANTITIES ?
        "Tensor constraints follow the supplied symmetry operations. For $(tensor_plan.quantity), real_independent_dimension/imaginary_independent_dimension report pre-frequency i-type (T-even, Im M_nm) and c-type (T-odd, Re M_nm) channels, while final complex Re/Im forbidden components are their intersection (i_forb & c_forb)." :
        is_dual_ic ?
        "Tensor constraints follow the supplied symmetry operations; SHG real_independent_dimension/imaginary_independent_dimension report pre-frequency i-type (T-even) and c-type (T-odd) channels, while final complex Re/Im forbidden components are their intersection (i_forb & c_forb)." :
        "Tensor constraints follow the supplied symmetry operations; measured covariance and warnings are reported separately."
    return (
        quantity = tensor_plan.quantity,
        title = uppercase(replace(string(tensor_plan.quantity), "_" => "-")) *
                " TENSOR SYMMETRY SUMMARY",
        input_cartesian_components = length(tensor_plan.component_labels),
        candidate_raw_slots = length(tensor_plan.raw_component_indices),
        real_independent_dimension = real_part.independent_dimension,
        imaginary_independent_dimension = imaginary_part.independent_dimension,
        real_independent_representatives = real_part.representatives,
        imaginary_independent_representatives = imaginary_part.representatives,
        real_symmetry_relations = real_part.relation_lines,
        imaginary_symmetry_relations = imaginary_part.relation_lines,
        real_forbidden_components = is_dual_ic ? dual_final_forbidden :
                                    String[
            _response_symmetry_display_component(tensor_plan.quantity, label) for
            label in real_part.forbidden
        ],
        imaginary_forbidden_components = is_dual_ic ? dual_final_forbidden :
                                         String[
            _response_symmetry_display_component(tensor_plan.quantity, label) for
            label in imaginary_part.forbidden
        ],
        real_imaginary_components = _response_ordered_slot_report(tensor_plan),
        time_reversal = _response_time_reversal_channel_table(tensor_plan.quantity),
        calculated_component = _response_calculated_component_report(
            tensor_plan,
            calculated_component,
        ),
        real_simple_signed_equivalence_classes = real_part.simple_signed_equivalence_classes,
        imaginary_simple_signed_equivalence_classes = imaginary_part.simple_signed_equivalence_classes,
        qualification = plan.status,
        qualification_note = qualification_note,
        summary_file = "response_symmetry_summary.json",
    )
end

# Return flattened plan metadata for human-readable and JSONL outputs.
function response_symmetry_metadata(
    plan::ResponseSymmetryExecutionPlan;
    calculated_components = Dict{Symbol, Any}(),
)
    part_models = Dict(
        tensor_plan.quantity => (
            real = _response_part_symmetry_model(tensor_plan, :real),
            imaginary = _response_part_symmetry_model(tensor_plan, :imaginary),
        ) for tensor_plan in plan.tensor_plans
    )
    independent = Dict{String, Any}()
    for (quantity, models) in part_models
        if quantity in (:second_harmonic_generation, SPIN_HALL_QUANTITIES...)
            independent[string(quantity)] = Dict{String, Any}(
                "real_part" => models.real.independent_dimension,
                "imaginary_part" => models.imaginary.independent_dimension,
                "pre_frequency_i_type" => models.real.independent_dimension,
                "pre_frequency_c_type" => models.imaginary.independent_dimension,
                "channel_semantics" => "pre_frequency_i_type_and_c_type",
            )
        else
            independent[string(quantity)] = Dict{String, Any}(
                "real_part" => models.real.independent_dimension,
                "imaginary_part" => models.imaginary.independent_dimension,
            )
        end
    end
    raw_counts = Dict(
        string(tensor_plan.quantity) => length(tensor_plan.raw_component_indices) for
        tensor_plan in plan.tensor_plans
    )
    support_counts = Dict(
        string(tensor_plan.quantity) => length(tensor_plan.basis_support_indices) for
        tensor_plan in plan.tensor_plans
    )
    paths = Dict(
        string(tensor_plan.quantity) => string(tensor_plan.accumulation_path) for
        tensor_plan in plan.tensor_plans
    )
    forbidden = Dict{String, Any}()
    for (quantity, models) in part_models
        if quantity in (:second_harmonic_generation, SPIN_HALL_QUANTITIES...)
            i_forb = _response_symmetry_forbidden_mask(models.real.projector)
            c_forb = _response_symmetry_forbidden_mask(models.imaginary.projector)
            both_forb = i_forb .& c_forb
            final_forb = String[
                models.real.component_labels[idx] for idx in eachindex(both_forb) if both_forb[idx]
            ]
            forbidden[string(quantity)] = Dict{String, Any}(
                "real_part" => final_forb,
                "imaginary_part" => final_forb,
                "pre_frequency_i_type" => models.real.forbidden,
                "pre_frequency_c_type" => models.imaginary.forbidden,
            )
        else
            forbidden[string(quantity)] = Dict{String, Any}(
                "real_part" => models.real.forbidden,
                "imaginary_part" => models.imaginary.forbidden,
            )
        end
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
    equal = Dict{String, Any}()
    opposite = Dict{String, Any}()
    for (quantity, models) in part_models
        eq_re = [join(pair, "=") for pair in models.real.equal]
        eq_im = [join(pair, "=") for pair in models.imaginary.equal]
        opp_re = [join(pair, "=-") for pair in models.real.opposite]
        opp_im = [join(pair, "=-") for pair in models.imaginary.opposite]
        if quantity in SPIN_HALL_QUANTITIES
            common_eq = intersect(eq_re, eq_im)
            common_opp = intersect(opp_re, opp_im)
            equal[string(quantity)] = Dict{String, Any}(
                "real_part" => common_eq,
                "imaginary_part" => common_eq,
                "pre_frequency_i_type" => eq_re,
                "pre_frequency_c_type" => eq_im,
            )
            opposite[string(quantity)] = Dict{String, Any}(
                "real_part" => common_opp,
                "imaginary_part" => common_opp,
                "pre_frequency_i_type" => opp_re,
                "pre_frequency_c_type" => opp_im,
            )
        else
            equal[string(quantity)] = Dict("real_part" => eq_re, "imaginary_part" => eq_im)
            opposite[string(quantity)] = Dict("real_part" => opp_re, "imaginary_part" => opp_im)
        end
    end
    human_summaries = [
        response_symmetry_human_summary(
            tensor_plan,
            plan;
            calculated_component = get(calculated_components, tensor_plan.quantity, nothing),
        ) for tensor_plan in plan.tensor_plans
    ]
    return (;
        enabled = true,
        status = plan.status,
        policy = plan.policy,
        kmesh_mode = plan.kmesh_mode,
        explanation_only = plan.explanation_only,
        numerical_tensor_projection_applied = plan.kmesh_mode == :reduced && !plan.explanation_only,
        artifact_file = plan.artifact_file,
        response_symmetry_binding_metadata(plan)...,
        artifact_schema = plan.artifact_schema,
        artifact_sealed = plan.artifact_sealed,
        production_eligible = plan.production_eligible,
        full_kpoint_count = plan.full_kpoint_count,
        representative_kpoint_count = length(plan.representatives),
        represented_weight = sum(plan.multiplicities),
        reduction_factor = plan.full_kpoint_count / length(plan.representatives),
        multiplicities = plan.multiplicities,
        independent_dimensions = independent,
        basis_support_component_counts = support_counts,
        raw_component_counts = raw_counts,
        accumulation_paths = paths,
        forbidden_components = forbidden,
        equal_components = equal,
        opposite_components = opposite,
        human_summaries = human_summaries,
        covariance_status = plan.covariance_status,
        covariance_max_relative_residual = plan.covariance_max_relative_residual,
        covariance_tolerance = plan.covariance_tolerance,
        symmetry_warnings = plan.warnings,
        symmetry_warning_count = length(plan.warnings),
        group_classification = get(
            plan.group_report,
            "group_classification",
            Dict("status" => "UNRESOLVED"),
        ),
        active_constraint_group = get(
            plan.group_report,
            "active_constraint_group",
            Dict("status" => "UNRESOLVED"),
        ),
        effective_constraint_subgroup = effective_subgroup,
        third_harmonic_full_magnetic_classification = get(
            plan.group_report,
            "third_harmonic_full_magnetic_classification",
            nothing,
        ),
        point_group_generators = get(
            get(plan.group_report, "generators", Dict()),
            "active_point_group",
            Dict("status" => "UNRESOLVED", "generators" => Any[]),
        ),
        summary_file = "response_symmetry_summary.json",
    )
end
