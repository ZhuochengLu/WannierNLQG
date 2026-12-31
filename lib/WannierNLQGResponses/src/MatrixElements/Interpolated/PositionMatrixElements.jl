"""
Prepare selected R-space derivatives of the Wannier connection using Cartesian displacements in the plan's center convention.

Reuse caller scratch and compact direction-pair channels; no Fourier phases or response normalization are applied at this stage.

Prepare position real space in place.
"""
function prepare_position_real_space!(
    scratch::PositionMatrixScratch,
    model::AbstractResponseModel,
    plan::MatrixElementPlan,
    ;
    scratch_workspace::MatrixElementScratch,
)
    if _uses_position_curl(plan)
        return prepare_position_curl_real_space!(scratch, model, plan; scratch_workspace)
    end
    gradient = scratch.gradient_real_space
    gradient === nothing && return scratch
    Base.require_one_based_indexing(model.r_vectors)
    model.position_r isa AbstractArray && Base.require_one_based_indexing(model.position_r)
    spatial_dimension = plan.spatial_dimension
    for position_direction in 1:spatial_dimension, derivative_direction in 1:spatial_dimension
        _pair_required(
            plan,
            INTERNAL_CONNECTION_DERIVATIVES,
            position_direction,
            derivative_direction,
        ) || continue
        channel = _pair_channel(
            plan,
            INTERNAL_CONNECTION_DERIVATIVES,
            position_direction,
            derivative_direction,
        )
        fill!(@view(gradient[:, :, channel, :]), COMPLEX_ZERO)
    end
    @inbounds for r_vector_index in 1:model.num_r_vectors
        r_cartesian = _r_vector_cartesian(model, r_vector_index)
        for orbital_row in 1:model.num_orbitals
            for orbital_column in 1:model.num_orbitals
                for position_direction in 1:spatial_dimension
                    for derivative_direction in 1:spatial_dimension
                        _pair_required(
                            plan,
                            INTERNAL_CONNECTION_DERIVATIVES,
                            position_direction,
                            derivative_direction,
                        ) || continue
                        position_value = _convention_position_value(
                            model.position_r[
                                orbital_row,
                                orbital_column,
                                position_direction,
                                r_vector_index,
                            ],
                            position_direction,
                            orbital_row,
                            orbital_column,
                            r_vector_index,
                            scratch_workspace,
                            plan,
                        )
                        displacement = _convention_displacement_component(
                            r_cartesian,
                            derivative_direction,
                            orbital_row,
                            orbital_column,
                            scratch_workspace,
                            plan,
                        )
                        channel = _pair_channel(
                            plan,
                            INTERNAL_CONNECTION_DERIVATIVES,
                            position_direction,
                            derivative_direction,
                        )
                        gradient[orbital_row, orbital_column, channel, r_vector_index] =
                            1.0im * displacement * position_value
                    end
                end
            end
        end
    end
    return scratch
end

# Share only the exact-zero eligibility contract; dense, indexed and selected
# output traversals retain their own validity and scalar reduction semantics.
function _source_gauge_zero_skipping_eligible(num_rows, left, right)
    return num_rows >= 64 && 2 * Base.count(iszero, right) >= length(right) && all(isfinite, left)
end

# Rotate an input matrix with native source-gauge eigenvectors into the caller's output, reusing multiplication scratch.
# Keep each output's intermediate-index order while holding four rows in registers.
# The caller supplies disjoint multiplication scratch, as in the original traversal.
# Zero right factors are inactive only when every left factor is finite.
# Dense/nonfinite cases keep the original products; no summation index is reordered.
function _source_gauge_product!(
    output::AbstractMatrix{ComplexF64},
    left::AbstractMatrix{ComplexF64},
    right::AbstractMatrix{ComplexF64},
)
    # Exact finite zero products have the same positive-zero scalar reductions.
    # Preserve the original loop for either nonfinite factor and all nonzero work.
    finite_zero_product =
        (all(iszero, left) && all(isfinite, right)) || (all(iszero, right) && all(isfinite, left))
    if finite_zero_product
        fill!(output, COMPLEX_ZERO)
        return output
    end
    skip_zero = _source_gauge_zero_skipping_eligible(size(output, 1), left, right)
    return skip_zero ? _source_gauge_product!(output, left, right, Val(true)) :
           _source_gauge_product!(output, left, right, Val(false))
end

"""Overwrite the source-gauge product in the established scalar intermediate-band order; SkipZero controls exact-zero right-factor skipping."""
function _source_gauge_product!(
    output::AbstractMatrix{ComplexF64},
    left::AbstractMatrix{ComplexF64},
    right::AbstractMatrix{ComplexF64},
    ::Val{SkipZero},
) where {SkipZero}
    count = size(output, 1)
    blocked = count - rem(count, 4)
    @inbounds for column in 1:count
        for row in 1:4:blocked
            first = COMPLEX_ZERO
            second = COMPLEX_ZERO
            third = COMPLEX_ZERO
            fourth = COMPLEX_ZERO
            for intermediate in 1:count
                value = right[intermediate, column]
                SkipZero && iszero(value) && continue
                first += left[row, intermediate] * value
                second += left[row + 1, intermediate] * value
                third += left[row + 2, intermediate] * value
                fourth += left[row + 3, intermediate] * value
            end
            output[row, column] = first
            output[row + 1, column] = second
            output[row + 2, column] = third
            output[row + 3, column] = fourth
        end
        for row in (blocked + 1):count
            value = COMPLEX_ZERO
            for intermediate in 1:count
                right_value = right[intermediate, column]
                SkipZero && iszero(right_value) && continue
                value += left[row, intermediate] * right_value
            end
            output[row, column] = value
        end
    end
    return output
end

# Index scratch is worker-owned capacity only. Each column rebuilds its exact
# nonzero list before consumption; no validity survives a column, call, point or q.
# This retains the reference zero predicate, four-row accumulators and ascending
# intermediate order. Nonfinite left factors and dense inputs use the old loop.
function source_gauge_first_product!(output, left, right, nonzero_indices::Vector{Int})
    n = size(output, 1)
    skip_zero = _source_gauge_zero_skipping_eligible(n, left, right)
    skip_zero || return _source_gauge_product!(output, left, right, Val(false))
    blocked = n - rem(n, 4)
    @inbounds for column in 1:n
        nonzero_count = 0
        for intermediate in 1:n
            iszero(right[intermediate, column]) && continue
            nonzero_count += 1
            nonzero_indices[nonzero_count] = intermediate
        end
        for row in 1:4:blocked
            first = COMPLEX_ZERO
            second = COMPLEX_ZERO
            third = COMPLEX_ZERO
            fourth = COMPLEX_ZERO
            for index in 1:nonzero_count
                intermediate = nonzero_indices[index]
                value = right[intermediate, column]
                first += left[row, intermediate] * value
                second += left[row + 1, intermediate] * value
                third += left[row + 2, intermediate] * value
                fourth += left[row + 3, intermediate] * value
            end
            output[row, column] = first
            output[row + 1, column] = second
            output[row + 2, column] = third
            output[row + 3, column] = fourth
        end
        for row in (blocked + 1):n
            value = COMPLEX_ZERO
            for index in 1:nonzero_count
                intermediate = nonzero_indices[index]
                value += left[row, intermediate] * right[intermediate, column]
            end
            output[row, column] = value
        end
    end
    return output
end

# Rotate with the original scalar products and per-element summation order.
function _transform_source_gauge!(
    output::AbstractMatrix{ComplexF64},
    eigenvectors_adjoint::AbstractMatrix{ComplexF64},
    input::AbstractMatrix{ComplexF64},
    eigenvectors::AbstractMatrix{ComplexF64},
    temporary::AbstractMatrix{ComplexF64},
)
    _source_gauge_product!(temporary, eigenvectors_adjoint, input)
    _source_gauge_product!(output, temporary, eigenvectors)
    return output
end

# Assemble native-source-gauge Hamiltonian derivatives, Berry connections and velocity vertices from the current eigensystem.
function _compute_source_gauge_geometry!(workspace::MatrixElementWorkspace)
    data = workspace.data
    position_data = data.position
    position_scratch = workspace.scratch.position
    spectrum = data.spectrum
    spatial_dimension = workspace.plan.spatial_dimension
    for direction in 1:spatial_dimension
        _axis_required(workspace.plan, BERRY_CONNECTION, direction) || continue
        @views _transform_source_gauge!(
            position_data.source_gauge_berry_connection[:, :, direction],
            spectrum.source_eigenvectors_adjoint,
            position_data.wannier_gauge[:, :, direction],
            spectrum.source_eigenvectors,
            position_scratch.source_internal_temporary,
        )
        @views position_data.source_gauge_berry_connection[:, :, direction] .+=
            -1.0im .* data.hamiltonian.source_gauge_derivatives[:, :, direction] .*
            position_data.inverse_energy_differences
    end
    return position_data.source_gauge_berry_connection
end

# Populate only requested Wannier position/derivative Fourier channels, using Mixed-FFT where available and direct sums otherwise.
function _fourier_position_capabilities!(
    workspace::MatrixElementWorkspace,
    model::AbstractResponseModel,
)
    plan = workspace.plan
    data = workspace.data
    position_data = data.position
    position_data === nothing && return data
    scratch = workspace.scratch
    position_scratch = scratch.position
    spatial_dimension = plan.spatial_dimension
    needs_wannier =
        has_capability(plan, WANNIER_POSITION) &&
        !_has_capability(data.computed_mask, WANNIER_POSITION)
    needs_gradient =
        has_capability(plan, INTERNAL_CONNECTION_DERIVATIVES) &&
        !_has_capability(data.computed_mask, INTERNAL_CONNECTION_DERIVATIVES)
    if !(needs_wannier || needs_gradient)
        return data
    end
    wannier_channel_map = _axis_channel_map(plan, WANNIER_POSITION)
    gradient_channel_map = _pair_channel_map(plan, INTERNAL_CONNECTION_DERIVATIVES)
    wannier_mixed =
        needs_wannier && _shared_or_mixed_copy!(
            position_scratch.wannier_gauge,
            workspace,
            model,
            Val(:A),
            data.kpoint,
        )
    gradient_mixed =
        needs_gradient && _shared_or_mixed_copy!(
            position_scratch.gradient_wannier,
            workspace,
            model,
            Val(:dA),
            data.kpoint,
        )
    if (needs_wannier && !wannier_mixed) || (needs_gradient && !gradient_mixed)
        fourier_t0 = time_ns()
        if needs_wannier && !wannier_mixed
            pos_r = model.position_r
            pos_r isa AbstractArray && Base.require_one_based_indexing(pos_r)
            n = model.num_orbitals
            nr = model.num_r_vectors
            if pos_r isa PackedCartesianOperator{1, 4}
                for position_direction in 1:spatial_dimension
                    channel = wannier_channel_map[position_direction]
                    iszero(channel) && continue
                    pos_r.available[position_direction] || throw(
                        ArgumentError(
                            "requested Cartesian component was not loaded by the demand plan",
                        ),
                    )
                    _direct_fourier_input_component!(
                        @view(position_scratch.wannier_gauge[:, :, channel]),
                        pos_r.components[position_direction],
                        scratch.fourier_factors,
                    )
                end
            elseif pos_r isa Array{ComplexF64, 4} &&
                   size(pos_r, 1) == n &&
                   size(pos_r, 2) == n &&
                   size(pos_r, 3) >= spatial_dimension &&
                   size(pos_r, 4) == nr
                nv = n * n
                ndir = size(pos_r, 3)
                r_stride = nv * ndir
                fill!(position_scratch.wannier_gauge, COMPLEX_ZERO)
                if nr > 0 && nv > 0
                    for position_direction in 1:spatial_dimension
                        channel = wannier_channel_map[position_direction]
                        iszero(channel) && continue
                        elem_offset = (position_direction - 1) * nv
                        _fourier_linear_simd!(
                            vec(@view(position_scratch.wannier_gauge[:, :, channel])),
                            pos_r,
                            elem_offset,
                            r_stride,
                            scratch.fourier_factors,
                            nv,
                            nr,
                        )
                    end
                end
            else
                fill!(position_scratch.wannier_gauge, COMPLEX_ZERO)
                @inbounds for r_vector_index in 1:nr
                    fourier_factor = scratch.fourier_factors[r_vector_index]
                    for position_direction in 1:spatial_dimension
                        channel = wannier_channel_map[position_direction]
                        iszero(channel) && continue
                        for orbital_column in 1:n
                            for orbital_row in 1:n
                                position_scratch.wannier_gauge[
                                    orbital_row,
                                    orbital_column,
                                    channel,
                                ] +=
                                    fourier_factor * pos_r[
                                        orbital_row,
                                        orbital_column,
                                        position_direction,
                                        r_vector_index,
                                    ]
                            end
                        end
                    end
                end
            end
        end
        if needs_gradient && !gradient_mixed
            _direct_fourier_gemv!(
                position_scratch.gradient_wannier,
                position_scratch.gradient_real_space,
                scratch.fourier_factors,
            )
        end
        _record_direct_fourier!(workspace, (time_ns() - fourier_t0) * 1e-9)
    end
    needs_wannier &&
        _store_shared_fourier!(position_scratch.wannier_gauge, workspace, model, :A, data.kpoint)
    needs_gradient && _store_shared_fourier!(
        position_scratch.gradient_wannier,
        workspace,
        model,
        :dA,
        data.kpoint,
    )
    if needs_wannier
        for position_direction in 1:spatial_dimension
            channel = wannier_channel_map[position_direction]
            iszero(channel) && continue
            matrix = @view position_scratch.wannier_gauge[:, :, channel]
            if plan.wannier_center_convention == CONVENTION_I
                @inbounds for orbital in 1:model.num_orbitals
                    matrix[orbital, orbital] -=
                        scratch.wannier_centers_cartesian[position_direction, orbital]
                end
            end
            _apply_wannier_center_similarity!(matrix, scratch, plan)
        end
    end
    if needs_gradient
        for channel in axes(position_scratch.gradient_wannier, 3)
            @views _apply_wannier_center_similarity!(
                position_scratch.gradient_wannier[:, :, channel],
                scratch,
                plan,
            )
        end
    end
    if needs_wannier
        for direction in 1:spatial_dimension
            channel = wannier_channel_map[direction]
            iszero(channel) && continue
            @views position_data.wannier_gauge[:, :, direction] .=
                position_scratch.wannier_gauge[:, :, channel]
        end
        data.computed_mask |= _capability_bit(WANNIER_POSITION)
        workspace.counts.capability_computations[WANNIER_POSITION] += 1
    end
    if needs_gradient
        for position_direction in 1:spatial_dimension
            for derivative_direction in 1:spatial_dimension
                channel = _pair_map_channel(
                    gradient_channel_map,
                    position_direction,
                    derivative_direction,
                )
                iszero(channel) && continue
                @views position_data.wannier_connection_derivatives[
                    :,
                    :,
                    position_direction,
                    derivative_direction,
                ] .= position_scratch.gradient_wannier[:, :, channel]
                @views transform_to_hamiltonian_gauge!(
                    position_data.internal_connection_derivatives[
                        :,
                        :,
                        position_direction,
                        derivative_direction,
                    ],
                    data.spectrum,
                    position_scratch.gradient_wannier[:, :, channel],
                    scratch.matrix_temporary,
                )
            end
        end
        data.computed_mask |= _capability_bit(INTERNAL_CONNECTION_DERIVATIVES)
        workspace.counts.capability_computations[INTERNAL_CONNECTION_DERIVATIVES] += 1
    end
    return data
end

"""
Fill missing position, connection, curvature and velocity capabilities after the spectrum is available.

Apply the plan's regularized denominators and native Wannier-center convention, update capability masks/counters, and return workspace data without response normalization.
"""
function compute_position_capabilities!(
    workspace::MatrixElementWorkspace,
    model::AbstractResponseModel,
)
    plan = workspace.plan
    data = workspace.data
    position_data = data.position
    position_data === nothing && return data
    _fourier_position_capabilities!(workspace, model)
    scratch = workspace.scratch
    position_scratch = scratch.position
    spatial_dimension = plan.spatial_dimension

    if has_capability(plan, INTERNAL_CONNECTION) &&
       !_has_capability(data.computed_mask, INTERNAL_CONNECTION)
        for direction in 1:spatial_dimension
            _axis_required(plan, INTERNAL_CONNECTION, direction) || continue
            @views transform_to_hamiltonian_gauge!(
                position_data.internal_connection[:, :, direction],
                data.spectrum,
                position_data.wannier_gauge[:, :, direction],
                scratch.matrix_temporary,
            )
        end
        data.computed_mask |= _capability_bit(INTERNAL_CONNECTION)
        workspace.counts.capability_computations[INTERNAL_CONNECTION] += 1
    end

    if has_capability(plan, GAUGE_CORRECTION) &&
       !_has_capability(data.computed_mask, GAUGE_CORRECTION)
        energy_differences = data.hamiltonian.energy_differences
        if iszero(plan.denominator_regularization)
            # Exact scalar geometry needs an isolated eigenframe, including for expert callers.
            geometry_isolated_spectrum_minimum_gap(
                data.spectrum.energies,
                data.spectral_gap_tolerance,
            )
            for index in CartesianIndices(energy_differences)
                difference = energy_differences[index]
                position_data.inverse_energy_differences[index] =
                    iszero(difference) ? 0.0 : inv(difference)
            end
        else
            @. position_data.inverse_energy_differences =
                regularized_energy_inverse(energy_differences, plan.denominator_regularization)
        end
        for direction in 1:spatial_dimension
            _axis_required(plan, GAUGE_CORRECTION, direction) || continue
            @views position_data.gauge_correction[:, :, direction] .=
                -data.hamiltonian.derivatives[:, :, direction] .*
                position_data.inverse_energy_differences
        end
        data.computed_mask |= _capability_bit(GAUGE_CORRECTION)
        workspace.counts.capability_computations[GAUGE_CORRECTION] += 1
    end

    if has_capability(plan, BERRY_CONNECTION) &&
       !_has_capability(data.computed_mask, BERRY_CONNECTION)
        for direction in 1:spatial_dimension
            _axis_required(plan, BERRY_CONNECTION, direction) || continue
            @views position_data.berry_connection[:, :, direction] .=
                position_data.internal_connection[:, :, direction] .+
                1.0im .* position_data.gauge_correction[:, :, direction]
        end
        plan.source_gauge_required && _compute_source_gauge_geometry!(workspace)
        data.computed_mask |= _capability_bit(BERRY_CONNECTION)
        workspace.counts.capability_computations[BERRY_CONNECTION] += 1
    end

    if has_capability(plan, WANNIER_CURVATURE) &&
       !_has_capability(data.computed_mask, WANNIER_CURVATURE)
        wannier_position = position_data.wannier_gauge
        wannier_gradient = position_scratch.gradient_wannier
        wannier_curvature = position_data.wannier_curvature
        hamiltonian_curvature = position_data.hamiltonian_curvature
        curl_pairs = position_scratch.curl_pairs
        use_curl = _uses_position_curl(plan)
        use_curl && _fourier_position_curl!(workspace, model)
        for direction in 1:spatial_dimension
            _pair_required(plan, WANNIER_CURVATURE, direction, direction) || continue
            fill!(@view(wannier_curvature[:, :, direction, direction]), COMPLEX_ZERO)
            fill!(@view(hamiltonian_curvature[:, :, direction, direction]), COMPLEX_ZERO)
        end
        for first_direction in 1:spatial_dimension,
            second_direction in (first_direction + 1):spatial_dimension

            req_ab = _pair_required(plan, WANNIER_CURVATURE, first_direction, second_direction)
            req_ba = _pair_required(plan, WANNIER_CURVATURE, second_direction, first_direction)
            (req_ab || req_ba) || continue
            w_target =
                req_ab ? @view(wannier_curvature[:, :, first_direction, second_direction]) :
                @view(wannier_curvature[:, :, second_direction, first_direction])
            h_target =
                req_ab ? @view(hamiltonian_curvature[:, :, first_direction, second_direction]) :
                @view(hamiltonian_curvature[:, :, second_direction, first_direction])
            if use_curl
                curl_channel = findfirst(==((first_direction, second_direction)), curl_pairs)
                curl_channel === nothing && error("missing required curvature curl pair")
                if req_ab
                    w_target .= @view(position_scratch.curl_wannier[:, :, curl_channel])
                else
                    w_target .= .-@view(position_scratch.curl_wannier[:, :, curl_channel])
                end
            else
                ch_ba = _pair_channel(
                    plan,
                    INTERNAL_CONNECTION_DERIVATIVES,
                    second_direction,
                    first_direction,
                )
                ch_ab = _pair_channel(
                    plan,
                    INTERNAL_CONNECTION_DERIVATIVES,
                    first_direction,
                    second_direction,
                )
                if req_ab
                    w_target .=
                        @view(wannier_gradient[:, :, ch_ba]) .- @view(wannier_gradient[:, :, ch_ab])
                else
                    w_target .=
                        @view(wannier_gradient[:, :, ch_ab]) .- @view(wannier_gradient[:, :, ch_ba])
                end
            end
            pos_a = @view(wannier_position[:, :, first_direction])
            pos_b = @view(wannier_position[:, :, second_direction])
            sign_val = req_ab ? 1.0 : -1.0
            mul!(w_target, pos_a, pos_b, ComplexF64(0.0, -sign_val), one(ComplexF64))
            mul!(w_target, pos_b, pos_a, ComplexF64(0.0, sign_val), one(ComplexF64))
            transform_to_hamiltonian_gauge!(
                h_target,
                data.spectrum,
                w_target,
                scratch.matrix_temporary,
            )
            if req_ab && req_ba
                @views wannier_curvature[:, :, second_direction, first_direction] .= .-w_target
                @views hamiltonian_curvature[:, :, second_direction, first_direction] .= .-h_target
            end
        end
        data.computed_mask |= _capability_bit(WANNIER_CURVATURE)
        workspace.counts.capability_computations[WANNIER_CURVATURE] += 1
    end

    if has_capability(plan, VELOCITY_VERTICES) &&
       !_has_capability(data.computed_mask, VELOCITY_VERTICES)
        energy_differences = data.hamiltonian.energy_differences
        if plan.source_gauge_required
            @inbounds for orbital_row in 1:model.num_orbitals
                for orbital_column in 1:model.num_orbitals
                    for direction in 1:spatial_dimension
                        _axis_required(plan, VELOCITY_VERTICES, direction) || continue
                        position_data.velocity_vertices[orbital_row, orbital_column, direction] =
                            1.0im *
                            energy_differences[orbital_row, orbital_column] *
                            position_data.berry_connection[orbital_row, orbital_column, direction]
                        position_data.source_gauge_velocity_vertices[
                            orbital_row,
                            orbital_column,
                            direction,
                        ] =
                            1.0im *
                            energy_differences[orbital_row, orbital_column] *
                            position_data.source_gauge_berry_connection[
                                orbital_row,
                                orbital_column,
                                direction,
                            ]
                    end
                end
            end
        else
            @inbounds for orbital_row in 1:model.num_orbitals
                for orbital_column in 1:model.num_orbitals
                    for direction in 1:spatial_dimension
                        _axis_required(plan, VELOCITY_VERTICES, direction) || continue
                        position_data.velocity_vertices[orbital_row, orbital_column, direction] =
                            1.0im *
                            energy_differences[orbital_row, orbital_column] *
                            position_data.berry_connection[orbital_row, orbital_column, direction]
                    end
                end
            end
        end
        data.computed_mask |= _capability_bit(VELOCITY_VERTICES)
        workspace.counts.capability_computations[VELOCITY_VERTICES] += 1
    end
    return data
end
