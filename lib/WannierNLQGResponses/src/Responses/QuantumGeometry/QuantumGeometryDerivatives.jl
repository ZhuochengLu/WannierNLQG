# Bind the geometry workspace to its offset-cache slot, allocating lazy fallback slots for orthogonal models when no batch cache exists.
function _bind_conventional_offset!(
    workspace::ConventionalQuantumGeometryWorkspace{W, D, B},
    offset::KPointOffset;
    allow_fallback::Bool = false,
) where {W, D, B}
    if workspace.matrix_batch !== nothing
        workspace.data = matrix_data!(workspace.matrix_batch, offset)
        return workspace.data
    end
    if offset == KPointOffset()
        workspace.data = workspace.central_data
        return workspace.data
    end
    allow_fallback || return workspace.data
    slots = workspace.fallback_slots
    if slots === nothing
        slots = Dict{KPointOffset, D}()
        workspace.fallback_slots = slots
    end
    slot = get!(slots, offset) do
        central = workspace.central_data
        created = KPointMatrixData(
            length(central.spectrum.energies),
            length(central.fourier_factors),
            workspace.scratch.plan,
        )
        created.spectral_gap_tolerance = central.spectral_gap_tolerance
        created.metric_completion_required = central.metric_completion_required
        created
    end
    workspace.data = slot
    return workspace.data
end

# Validate k-point, (3,3) stencil, tensor rank/axes, and workspace orbital/spatial storage before @inbounds kernels.
@inline function _validate_fd_derivative_inputs(
    ws::ConventionalQuantumGeometryWorkspace,
    kpoint::Vector{Float64},
    finite_difference_vectors::Matrix{Float64},
    tensor_indices::Vector{Int},
    expected_rank::Int,
    num_orbitals::Int64,
    spatial_dimension::Int64;
    physical_axis_count::Int = 2,
    require_curvature::Bool = false,
)
    k_buf = ws.shifted_kpoint
    length(k_buf) == 3 || throw(
        DimensionMismatch(
            "Expected a 3-component shifted_kpoint buffer, got length $(length(k_buf)).",
        ),
    )
    length(kpoint) == 3 ||
        throw(DimensionMismatch("Expected a 3-component k-point, got length $(length(kpoint))."))
    size(finite_difference_vectors) == (3, 3) || throw(
        DimensionMismatch(
            "Expected finite_difference_vectors with size (3, 3), got size $(size(finite_difference_vectors)).",
        ),
    )
    length(tensor_indices) == expected_rank || throw(
        DimensionMismatch(
            "Expected $(expected_rank) tensor indices, got length $(length(tensor_indices)).",
        ),
    )
    for axis in tensor_indices
        1 <= axis <= 3 || throw(BoundsError(finite_difference_vectors, (1, axis)))
    end
    plan_dim = ws.scratch.plan.spatial_dimension
    (1 <= plan_dim <= 3 && 1 <= spatial_dimension <= plan_dim) || throw(
        DimensionMismatch(
            "spatial_dimension=$(spatial_dimension) disagrees with workspace plan spatial_dimension=$(plan_dim).",
        ),
    )
    bc = ws.data.berry_connection
    (
        bc !== nothing &&
        1 <= num_orbitals <= size(bc, 1) &&
        size(bc, 2) >= num_orbitals &&
        size(bc, 3) == plan_dim
    ) || throw(
        DimensionMismatch(
            "num_orbitals=$(num_orbitals) or spatial_dimension=$(plan_dim) disagrees with workspace berry_connection storage.",
        ),
    )
    for idx in 1:physical_axis_count
        axis = tensor_indices[idx]
        1 <= axis <= size(bc, 3) || throw(BoundsError(bc, (1, 1, axis)))
    end
    if require_curvature
        hc = ws.data.hamiltonian_curvature
        (
            hc !== nothing &&
            size(hc, 1) >= num_orbitals &&
            size(hc, 2) >= num_orbitals &&
            size(hc, 3) == plan_dim &&
            size(hc, 4) == plan_dim
        ) || throw(
            DimensionMismatch(
                "num_orbitals=$(num_orbitals) or spatial_dimension=$(plan_dim) disagrees with workspace hamiltonian_curvature storage.",
            ),
        )
    end
    return nothing
end

# Fill reusable shifted k-point scratch for one axial finite-difference step without allocation.
@inline function _fill_shifted_kpoint!(
    dest::Vector{Float64},
    kpoint::Vector{Float64},
    finite_difference_vectors::Matrix{Float64},
    direction::Int,
    sign::Float64,
)
    @inbounds for axis in 1:3
        dest[axis] = kpoint[axis] + sign * finite_difference_vectors[axis, direction]
    end
    return dest
end

# Fill reusable shifted k-point scratch for a two-axis corner step matching exact left-to-right addition.
@inline function _fill_shifted_kpoint_corner!(
    dest::Vector{Float64},
    kpoint::Vector{Float64},
    finite_difference_vectors::Matrix{Float64},
    c::Int,
    sign_c::Float64,
    d::Int,
    sign_d::Float64,
)
    @inbounds for axis in 1:3
        dest[axis] =
            (kpoint[axis] + sign_c * finite_difference_vectors[axis, c]) +
            sign_d * finite_difference_vectors[axis, d]
    end
    return dest
end

# Evaluate the selected metric contribution at a shifted point in its owned cache slot.
function _quantum_christoffel_metric_at!(
    ws::ConventionalQuantumGeometryWorkspace,
    conventional_model::AbstractResponseModel,
    kpoint::Vector{Float64},
    denominator_regularization::Float64,
    spatial_dimension::Int64,
    band_group::Vector{Int},
    a::Int,
    b::Int,
    num_orbitals::Int64,
    offset::KPointOffset,
)
    _bind_conventional_offset!(
        ws,
        offset;
        allow_fallback = !(conventional_model isa NonorthogonalLocalizedModel),
    )
    ws.data.metric_completion_required = ws.metric_contribution !== :internal
    compute_kpoint!(
        ws.data,
        ws.scratch,
        conventional_model,
        kpoint;
        denominator_regularization = denominator_regularization,
        spatial_dimension = spatial_dimension,
    )
    conventional_model isa NonorthogonalLocalizedModel &&
        denominator_regularization == 0 &&
        MatrixElements.geometry_isolated_spectrum_minimum_gap(
            ws.data.spectrum.energies,
            ws.data.spectral_gap_tolerance,
        )
    return real(
        _quantum_metric_group_sum_component(
            ws.data,
            band_group,
            a,
            b,
            num_orbitals;
            contribution = ws.metric_contribution,
        ),
    )
end

# Evaluate the target-subspace Berry curvature at a shifted point after binding its matrix-cache slot.
function _berry_curvature_dipole_curvature_at!(
    ws::ConventionalQuantumGeometryWorkspace,
    conventional_model::AbstractResponseModel,
    kpoint::Vector{Float64},
    denominator_regularization::Float64,
    spatial_dimension::Int64,
    band_group::Vector{Int},
    a::Int,
    b::Int,
    num_orbitals::Int64,
    offset::KPointOffset,
)
    _bind_conventional_offset!(
        ws,
        offset;
        allow_fallback = !(conventional_model isa NonorthogonalLocalizedModel),
    )
    compute_kpoint!(
        ws.data,
        ws.scratch,
        conventional_model,
        kpoint;
        denominator_regularization = denominator_regularization,
        spatial_dimension = spatial_dimension,
    )
    if ws.isolation_threshold_ev !== nothing ||
       (conventional_model isa NonorthogonalLocalizedModel && denominator_regularization == 0)
        gap = MatrixElements.geometry_isolated_spectrum_minimum_gap(
            ws.data.spectrum.energies,
            something(ws.isolation_threshold_ev, ws.data.spectral_gap_tolerance),
        )
        ws.minimum_isolated_gap_ev = min(ws.minimum_isolated_gap_ev, gap)
    end
    return real(_berry_curvature_group_sum_component(ws.data, band_group, a, b, num_orbitals))
end

"""
Return `Gamma_{r;lj}=(partial_j g_lr + partial_l g_rj - partial_r g_lj)/2` using centered Cartesian differences of the target-subspace metric.

`tensor_indices=(r,l,j)`; fractional displacement columns correspond to the supplied Cartesian step. Reuse shifted matrix slots and restore the central binding; no occupation or k-point weights are included.
"""
function quantum_christoffel_symbol_component!(
    ws::ConventionalQuantumGeometryWorkspace,
    conventional_model::AbstractResponseModel,
    kpoint::Vector{Float64},
    finite_difference_vectors::Matrix{Float64},
    band_group::Vector{Int},
    tensor_indices::Vector{Int},
    finite_difference_step::Float64,
    denominator_regularization::Float64,
    num_orbitals::Int64,
    spatial_dimension::Int64,
)
    _validate_fd_derivative_inputs(
        ws,
        kpoint,
        finite_difference_vectors,
        tensor_indices,
        3,
        num_orbitals,
        spatial_dimension;
        physical_axis_count = 3,
    )
    r, l, j = tensor_indices
    k_buf = ws.shifted_kpoint
    ws.matrix_batch === nothing && (ws.central_data = ws.data)
    try
        function metric_derivative(a::Int, b::Int, direction::Int)
            _fill_shifted_kpoint!(k_buf, kpoint, finite_difference_vectors, direction, 1.0)
            plus = _quantum_christoffel_metric_at!(
                ws,
                conventional_model,
                k_buf,
                denominator_regularization,
                spatial_dimension,
                band_group,
                a,
                b,
                num_orbitals,
                KPointOffset(ntuple(axis -> axis == direction ? 1 : 0, 3), 0),
            )
            _fill_shifted_kpoint!(k_buf, kpoint, finite_difference_vectors, direction, -1.0)
            minus = _quantum_christoffel_metric_at!(
                ws,
                conventional_model,
                k_buf,
                denominator_regularization,
                spatial_dimension,
                band_group,
                a,
                b,
                num_orbitals,
                KPointOffset(ntuple(axis -> axis == direction ? -1 : 0, 3), 0),
            )
            return (plus - minus) / (2.0 * finite_difference_step)
        end

        d1 = metric_derivative(l, r, j)
        d2 = (r == l && j == r) ? d1 : metric_derivative(r, j, l)
        d3 = r == j ? d1 : l == r ? d2 : metric_derivative(l, j, r)
        value = 0.5 * (d1 + d2 - d3)
        return ComplexF64(value, 0.0)
    finally
        _bind_conventional_offset!(ws, KPointOffset())
    end
end

"""
Return the centered Cartesian derivative `partial_c g_ab` of the target-subspace metric.

`tensor_indices=(a,b,c)`; fractional displacement columns and Cartesian step must agree. Reuse shifted matrix storage and restore the central slot; no occupation factors are applied.
"""
function quantum_metric_dipole_component!(
    ws::ConventionalQuantumGeometryWorkspace,
    conventional_model::AbstractResponseModel,
    kpoint::Vector{Float64},
    finite_difference_vectors::Matrix{Float64},
    band_group::Vector{Int},
    tensor_indices::Vector{Int},
    finite_difference_step::Float64,
    denominator_regularization::Float64,
    num_orbitals::Int64,
    spatial_dimension::Int64,
)
    _validate_fd_derivative_inputs(
        ws,
        kpoint,
        finite_difference_vectors,
        tensor_indices,
        3,
        num_orbitals,
        spatial_dimension,
    )
    a, b, c = tensor_indices
    k_buf = ws.shifted_kpoint
    ws.matrix_batch === nothing && (ws.central_data = ws.data)
    try
        _fill_shifted_kpoint!(k_buf, kpoint, finite_difference_vectors, c, 1.0)
        plus = _quantum_christoffel_metric_at!(
            ws,
            conventional_model,
            k_buf,
            denominator_regularization,
            spatial_dimension,
            band_group,
            a,
            b,
            num_orbitals,
            KPointOffset(ntuple(axis -> axis == c ? 1 : 0, 3), 0),
        )
        _fill_shifted_kpoint!(k_buf, kpoint, finite_difference_vectors, c, -1.0)
        minus = _quantum_christoffel_metric_at!(
            ws,
            conventional_model,
            k_buf,
            denominator_regularization,
            spatial_dimension,
            band_group,
            a,
            b,
            num_orbitals,
            KPointOffset(ntuple(axis -> axis == c ? -1 : 0, 3), 0),
        )
        return ComplexF64((plus - minus) / (2.0 * finite_difference_step), 0.0)
    finally
        _bind_conventional_offset!(ws, KPointOffset())
    end
end

"""
Return the centered Cartesian derivative `partial_c Omega_ab` of the target-subspace curvature.

Use `(a,b,c)` axes and a positive step matching the fractional displacement vectors; reuse shifted matrix slots and restore the central binding without occupation factors.
"""
function berry_curvature_dipole_component!(
    ws::ConventionalQuantumGeometryWorkspace,
    conventional_model::AbstractResponseModel,
    kpoint::Vector{Float64},
    finite_difference_vectors::Matrix{Float64},
    band_group::Vector{Int},
    tensor_indices::Vector{Int},
    finite_difference_step::Float64,
    denominator_regularization::Float64,
    num_orbitals::Int64,
    spatial_dimension::Int64,
)
    _validate_fd_derivative_inputs(
        ws,
        kpoint,
        finite_difference_vectors,
        tensor_indices,
        3,
        num_orbitals,
        spatial_dimension;
        require_curvature = true,
    )
    a, b, c = tensor_indices
    k_buf = ws.shifted_kpoint
    ws.matrix_batch === nothing && (ws.central_data = ws.data)
    try
        _fill_shifted_kpoint!(k_buf, kpoint, finite_difference_vectors, c, 1.0)
        plus = _berry_curvature_dipole_curvature_at!(
            ws,
            conventional_model,
            k_buf,
            denominator_regularization,
            spatial_dimension,
            band_group,
            a,
            b,
            num_orbitals,
            KPointOffset(ntuple(axis -> axis == c ? 1 : 0, 3), 0),
        )
        _fill_shifted_kpoint!(k_buf, kpoint, finite_difference_vectors, c, -1.0)
        minus = _berry_curvature_dipole_curvature_at!(
            ws,
            conventional_model,
            k_buf,
            denominator_regularization,
            spatial_dimension,
            band_group,
            a,
            b,
            num_orbitals,
            KPointOffset(ntuple(axis -> axis == c ? -1 : 0, 3), 0),
        )
        return ComplexF64((plus - minus) / (2.0 * finite_difference_step), 0.0)
    finally
        _bind_conventional_offset!(ws, KPointOffset())
    end
end

"""
Return `partial_c partial_d g_ab` using central second differences for equal axes or a four-corner stencil for distinct axes.

Cartesian step and fractional displacement columns must agree. Mutate reusable shifted-point storage and restore the central binding; no occupation or k-space weights are added.
"""
function quantum_metric_quadrupole_component!(
    ws::ConventionalQuantumGeometryWorkspace,
    conventional_model::AbstractResponseModel,
    kpoint::Vector{Float64},
    finite_difference_vectors::Matrix{Float64},
    band_group::Vector{Int},
    tensor_indices::Vector{Int},
    finite_difference_step::Float64,
    denominator_regularization::Float64,
    num_orbitals::Int64,
    spatial_dimension::Int64,
)
    _validate_fd_derivative_inputs(
        ws,
        kpoint,
        finite_difference_vectors,
        tensor_indices,
        4,
        num_orbitals,
        spatial_dimension,
    )
    a, b, c, d = tensor_indices
    k_buf = ws.shifted_kpoint
    ws.matrix_batch === nothing && (ws.central_data = ws.data)
    try
        if c == d
            _fill_shifted_kpoint!(k_buf, kpoint, finite_difference_vectors, c, 1.0)
            plus = _quantum_christoffel_metric_at!(
                ws,
                conventional_model,
                k_buf,
                denominator_regularization,
                spatial_dimension,
                band_group,
                a,
                b,
                num_orbitals,
                KPointOffset(ntuple(axis -> axis == c ? 1 : 0, 3), 0),
            )
            center = _quantum_christoffel_metric_at!(
                ws,
                conventional_model,
                kpoint,
                denominator_regularization,
                spatial_dimension,
                band_group,
                a,
                b,
                num_orbitals,
                KPointOffset(),
            )
            _fill_shifted_kpoint!(k_buf, kpoint, finite_difference_vectors, c, -1.0)
            minus = _quantum_christoffel_metric_at!(
                ws,
                conventional_model,
                k_buf,
                denominator_regularization,
                spatial_dimension,
                band_group,
                a,
                b,
                num_orbitals,
                KPointOffset(ntuple(axis -> axis == c ? -1 : 0, 3), 0),
            )
            return ComplexF64((plus - 2.0 * center + minus) / (finite_difference_step^2), 0.0)
        end

        _fill_shifted_kpoint_corner!(k_buf, kpoint, finite_difference_vectors, c, 1.0, d, 1.0)
        pp = _quantum_christoffel_metric_at!(
            ws,
            conventional_model,
            k_buf,
            denominator_regularization,
            spatial_dimension,
            band_group,
            a,
            b,
            num_orbitals,
            KPointOffset(ntuple(axis -> (axis == c) + (axis == d), 3), 0),
        )
        _fill_shifted_kpoint_corner!(k_buf, kpoint, finite_difference_vectors, c, 1.0, d, -1.0)
        pm = _quantum_christoffel_metric_at!(
            ws,
            conventional_model,
            k_buf,
            denominator_regularization,
            spatial_dimension,
            band_group,
            a,
            b,
            num_orbitals,
            KPointOffset(ntuple(axis -> (axis == c) - (axis == d), 3), 0),
        )
        _fill_shifted_kpoint_corner!(k_buf, kpoint, finite_difference_vectors, c, -1.0, d, 1.0)
        mp = _quantum_christoffel_metric_at!(
            ws,
            conventional_model,
            k_buf,
            denominator_regularization,
            spatial_dimension,
            band_group,
            a,
            b,
            num_orbitals,
            KPointOffset(ntuple(axis -> -(axis == c) + (axis == d), 3), 0),
        )
        _fill_shifted_kpoint_corner!(k_buf, kpoint, finite_difference_vectors, c, -1.0, d, -1.0)
        mm = _quantum_christoffel_metric_at!(
            ws,
            conventional_model,
            k_buf,
            denominator_regularization,
            spatial_dimension,
            band_group,
            a,
            b,
            num_orbitals,
            KPointOffset(ntuple(axis -> -(axis == c) - (axis == d), 3), 0),
        )
        return ComplexF64((pp - pm - mp + mm) / (4.0 * finite_difference_step^2), 0.0)
    finally
        _bind_conventional_offset!(ws, KPointOffset())
    end
end

"""
Return `partial_c partial_d Omega_ab` with a central three-point or mixed four-corner stencil.

Tensor order is `(a,b,c,d)` and the Cartesian step must match the fractional displacements. Reuse shifted-point buffers and restore the central binding without occupation weights.
"""
function berry_curvature_quadrupole_component!(
    ws::ConventionalQuantumGeometryWorkspace,
    conventional_model::AbstractResponseModel,
    kpoint::Vector{Float64},
    finite_difference_vectors::Matrix{Float64},
    band_group::Vector{Int},
    tensor_indices::Vector{Int},
    finite_difference_step::Float64,
    denominator_regularization::Float64,
    num_orbitals::Int64,
    spatial_dimension::Int64,
)
    _validate_fd_derivative_inputs(
        ws,
        kpoint,
        finite_difference_vectors,
        tensor_indices,
        4,
        num_orbitals,
        spatial_dimension;
        require_curvature = true,
    )
    a, b, c, d = tensor_indices
    k_buf = ws.shifted_kpoint
    ws.matrix_batch === nothing && (ws.central_data = ws.data)
    try
        if c == d
            _fill_shifted_kpoint!(k_buf, kpoint, finite_difference_vectors, c, 1.0)
            plus = _berry_curvature_dipole_curvature_at!(
                ws,
                conventional_model,
                k_buf,
                denominator_regularization,
                spatial_dimension,
                band_group,
                a,
                b,
                num_orbitals,
                KPointOffset(ntuple(axis -> axis == c ? 1 : 0, 3), 0),
            )
            center = _berry_curvature_dipole_curvature_at!(
                ws,
                conventional_model,
                kpoint,
                denominator_regularization,
                spatial_dimension,
                band_group,
                a,
                b,
                num_orbitals,
                KPointOffset(),
            )
            _fill_shifted_kpoint!(k_buf, kpoint, finite_difference_vectors, c, -1.0)
            minus = _berry_curvature_dipole_curvature_at!(
                ws,
                conventional_model,
                k_buf,
                denominator_regularization,
                spatial_dimension,
                band_group,
                a,
                b,
                num_orbitals,
                KPointOffset(ntuple(axis -> axis == c ? -1 : 0, 3), 0),
            )
            return ComplexF64((plus - 2.0 * center + minus) / (finite_difference_step^2), 0.0)
        end

        _fill_shifted_kpoint_corner!(k_buf, kpoint, finite_difference_vectors, c, 1.0, d, 1.0)
        pp = _berry_curvature_dipole_curvature_at!(
            ws,
            conventional_model,
            k_buf,
            denominator_regularization,
            spatial_dimension,
            band_group,
            a,
            b,
            num_orbitals,
            KPointOffset(ntuple(axis -> (axis == c) + (axis == d), 3), 0),
        )
        _fill_shifted_kpoint_corner!(k_buf, kpoint, finite_difference_vectors, c, 1.0, d, -1.0)
        pm = _berry_curvature_dipole_curvature_at!(
            ws,
            conventional_model,
            k_buf,
            denominator_regularization,
            spatial_dimension,
            band_group,
            a,
            b,
            num_orbitals,
            KPointOffset(ntuple(axis -> (axis == c) - (axis == d), 3), 0),
        )
        _fill_shifted_kpoint_corner!(k_buf, kpoint, finite_difference_vectors, c, -1.0, d, 1.0)
        mp = _berry_curvature_dipole_curvature_at!(
            ws,
            conventional_model,
            k_buf,
            denominator_regularization,
            spatial_dimension,
            band_group,
            a,
            b,
            num_orbitals,
            KPointOffset(ntuple(axis -> -(axis == c) + (axis == d), 3), 0),
        )
        _fill_shifted_kpoint_corner!(k_buf, kpoint, finite_difference_vectors, c, -1.0, d, -1.0)
        mm = _berry_curvature_dipole_curvature_at!(
            ws,
            conventional_model,
            k_buf,
            denominator_regularization,
            spatial_dimension,
            band_group,
            a,
            b,
            num_orbitals,
            KPointOffset(ntuple(axis -> -(axis == c) - (axis == d), 3), 0),
        )
        return ComplexF64((pp - pm - mp + mm) / (4.0 * finite_difference_step^2), 0.0)
    finally
        _bind_conventional_offset!(ws, KPointOffset())
    end
end

"""
Average the ordered cyclic Berry-connection product over triples from the three selected band groups.

For Cartesian indices `(alpha,beta,gamma)`, average `A[ib,ia,alpha]*A[ic,ib,beta]*A[ia,ic,gamma]`. Reject repeated band indices and an empty product set. Hamiltonian-gauge connections supply the length factors; occupation and k-point weights are not applied.
"""
@inline function triple_phase_product_component(
    data::KPointMatrixData,
    band_selection::Tuple{Vector{Int}, Vector{Int}, Vector{Int}},
    tensor_indices::Vector{Int},
)
    alpha, beta, gamma = tensor_indices
    first_group, second_group, third_group = band_selection
    total = COMPLEX_ZERO
    count = 0
    @inbounds for ia in first_group
        for ib in second_group
            for ic in third_group
                if ia == ib || ib == ic || ia == ic
                    error(
                        "Invalid Triple_Phase_Product band_selection=$(band_selection); each band triple must contain three distinct indices.",
                    )
                end
                total +=
                    data.berry_connection[ib, ia, alpha] *
                    data.berry_connection[ic, ib, beta] *
                    data.berry_connection[ia, ic, gamma]
                count += 1
            end
        end
    end
    count > 0 || error(
        "Invalid Triple_Phase_Product band_selection=$(band_selection); band groups must produce at least one triple.",
    )
    return total / count
end
