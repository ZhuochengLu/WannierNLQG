# Strict PAW/USPP band sewing. This file is included only after both native
# QE and VASP projector/Q backends, so it can reuse their qualified primitives.

const TARGET_LEAKAGE_WEIGHT_SEMANTICS = "physical_paw_s_leakage_weight_v1"
const TARGET_LEAKAGE_WEIGHT_FORMULAS =
    "W_state=max_i(R' S R)_ii;W_reconstruction=lambda_max(R' S R);" *
    "W_T_to_C=opnorm(B_CT,2)^2;W_C_to_T=opnorm(B_TC,2)^2;" *
    "rows=target;columns=source"
const TARGET_LEAKAGE_WEIGHT_FORMULA_DEFINITION = TARGET_LEAKAGE_WEIGHT_FORMULAS

"""Private marker for one native augmentation-aware q=0 sewing metric."""
abstract type _AbstractStrictSewingMetric end

# Cache the complete QE q=0 metric and projector basis at every native k point.
struct _QEStrictSewingMetric <: _AbstractStrictSewingMetric
    upf_data::Dict{String, QEUPFData}
    plan::QEProjectorPlan
    projectors::AbstractVector{Array{ComplexF64, 3}}
    projector_bases::AbstractVector{Matrix{ComplexF64}}
    spinorbit::Bool
    finite_b_cache::Dict{Tuple{String, NTuple{3, Float64}, Int, Bool}, Array{ComplexF64, 4}}
    metric_kind::String
end

# Cache the complete VASP q=0 PAW metric and projector basis at every k point.
struct _VASPStrictSewingMetric <: _AbstractStrictSewingMetric
    paw::VASPPawSystem
    projectors::AbstractVector{Array{ComplexF64, 3}}
    projector_bases::AbstractVector{Matrix{ComplexF64}}
end

# Read unnormalized, untruncated coefficients for one strict QE sewing build.
function _read_augmentation_aware_native_source(source::QuantumEspressoWavefunctionSource)
    source.representation_cutoff_ev === nothing || throw(
        ArgumentError(
            "PAW_SEWING_FULL_CUTOFF_REQUIRED: QE representation_cutoff_ev must be nothing",
        ),
    )
    metadata = read_qe_xml(source)
    native = read_qe_wavefunctions(
        source;
        purpose = :band_representation,
        retain_all_plane_waves = true,
        normalize_coefficients = false,
        metadata,
        native_paw_construction = true,
        point_storage = _qe_disk_bounded() ? :bounded_source :
                        preparation_vector(PlaneWaveKPoint, "raw"),
    )
    get(native.source_metadata, "coefficient_normalization", "") == "qe_raw" || throw(
        ArgumentError("QE_PAW_RAW_COEFFICIENTS_REQUIRED: strict sewing received normalized data"),
    )
    if _qe_disk_bounded()
        guards =
            [_qe_stat_guard(qe_wavefunction_file(source, k)) for k in eachindex(native.kpoints)]
        shared =
            [_qe_stat_guard(path) for path in (metadata.xml_file, values(metadata.upf_files)...)]
        guard = k -> begin
            foreach(f -> f(k), shared)
            guards[k](k)
        end
        points = _qe_guarded(native.kpoints, guard)
        return NativeWavefunctionData(
            native.source_code,
            native.structure,
            native.reciprocal_lattice,
            native.mp_grid,
            native.spinor,
            points,
            native.input_sha256,
            native.source_metadata;
            source_definition = native.source_definition,
        )
    end
    return native
end

# Read unnormalized, untruncated coefficients for one strict VASP sewing build.
function _read_augmentation_aware_native_source(source::VASPWavefunctionSource)
    source.representation_cutoff_ev === nothing || throw(
        ArgumentError(
            "PAW_SEWING_FULL_CUTOFF_REQUIRED: VASP representation_cutoff_ev must be nothing",
        ),
    )
    source.potcar_file === nothing &&
        throw(ArgumentError("VASP_PAW_DATA_REQUIRED: strict sewing requires POTCAR"))
    native = read_vasp_wavefunctions(
        source;
        content_authentication = false,
        point_provider = native_vasp_point_provider,
        normalize_coefficients = false,
    )
    get(native.source_metadata, "coefficient_normalization", "") == "vasp_raw" || throw(
        ArgumentError("VASP_PAW_RAW_COEFFICIENTS_REQUIRED: strict sewing received normalized data"),
    )
    return native
end

# Fail explicitly for future native sources until they provide projector/Q data.
function _read_augmentation_aware_native_source(source::AbstractWavefunctionSource)
    throw(
        ArgumentError(
            "PAW_SEWING_BACKEND_UNAVAILABLE: no augmentation-aware reader for $(typeof(source))",
        ),
    )
end

# Build the complete QE projector/Q context and its mandatory native norm gate.
function _strict_sewing_metric(
    source::QuantumEspressoWavefunctionSource,
    native::NativeWavefunctionData,
)
    metadata = read_qe_xml(source)
    upf_data = Dict(
        label => read_qe_upf_data(path) for
        (label, path) in sort!(collect(metadata.upf_files); by = first)
    )
    plan = build_qe_projector_plan(metadata, upf_data)
    metadata.spinorbit &&
        !native.spinor &&
        throw(
            ArgumentError(
                "QE_UPF_DATA_REQUIRED: spin-orbit augmentation requires spinor coefficients",
            ),
        )
    projectors, bases = _qe_beta_overlaps(native, upf_data, plan)
    residual, worst =
        _qe_generalized_norm_residual(native, projectors, upf_data, plan, metadata.spinorbit)
    metric = _QEStrictSewingMetric(
        upf_data,
        plan,
        projectors,
        bases,
        metadata.spinorbit,
        Dict{Tuple{String, NTuple{3, Float64}, Int, Bool}, Array{ComplexF64, 4}}(),
        qe_metric_kind_label(metadata.metric_kinds),
    )
    return metric, residual, worst
end

# Build the complete VASP projector/Q context and its mandatory native norm gate.
function _strict_sewing_metric(source::VASPWavefunctionSource, native::NativeWavefunctionData)
    paw = read_vasp_paw_system(something(source.potcar_file), native.structure)
    projectors = _paw_projectors(native, paw)
    bases = [_paw_projector_basis(point, native, paw) for point in native.kpoints]
    residual, worst = _paw_generalized_norm_residuals(native, paw, projectors)
    return _VASPStrictSewingMetric(paw, projectors, bases), residual, worst
end

# Build a unique G-vector lookup table once per k-point.
function _strict_build_g_vector_index(g_vectors::AbstractMatrix{<:Integer})
    row_count = size(g_vectors, 1)
    index = Dict{NTuple{3, Int}, Int}()
    sizehint!(index, row_count)
    @inbounds for row in 1:row_count
        key = (Int(g_vectors[row, 1]), Int(g_vectors[row, 2]), Int(g_vectors[row, 3]))
        haskey(index, key) && throw(
            ArgumentError(
                "PAW_SEWING_G_VECTOR_DUPLICATE: target plane-wave indices are not unique",
            ),
        )
        index[key] = row
    end
    return index
end

# Propagate NaN strictly when comparing candidate residuals against a running maximum.
@inline _strict_exceeds(candidate::Float64, current::Float64) =
    isnan(candidate) ? !isnan(current) : (!isnan(current) && candidate > current)

# Compute max|M - I| without allocating an identity matrix or difference buffer.
function _strict_max_abs_diff_identity(matrix::AbstractMatrix{ComplexF64})
    rows, cols = size(matrix)
    maximum_residual = 0.0
    @inbounds for col in 1:cols, row in 1:rows
        value = row == col ? abs(matrix[row, col] - 1.0) : abs(matrix[row, col])
        isnan(value) && return NaN
        value > maximum_residual && (maximum_residual = value)
    end
    return maximum_residual
end

# Compute left/right unitarity residuals max|B*B' - I| and max|B'*B - I| using one scratch matrix.
function _strict_unitarity_residuals!(
    scratch::Matrix{ComplexF64},
    block::AbstractMatrix{ComplexF64},
)
    rows, cols = size(block)
    left_buf = @view scratch[1:rows, 1:rows]
    mul!(left_buf, block, block')
    left_residual = _strict_max_abs_diff_identity(left_buf)
    right_buf = @view scratch[1:cols, 1:cols]
    mul!(right_buf, block', block)
    right_residual = _strict_max_abs_diff_identity(right_buf)
    return left_residual, right_residual
end

# Apply the exact canonical real-space operation in the target plane-wave basis into preallocated buffers.
function _strict_transform_plane_wave_coefficients!(
    transformed::Array{ComplexF64, 3},
    hits::BitVector,
    source::PlaneWaveKPoint,
    target::PlaneWaveKPoint,
    operation::SymmetryOperation,
    reciprocal_shift::AbstractVector{<:Integer},
    target_index::Dict{NTuple{3, Int}, Int},
    reciprocal_action::AbstractMatrix{Float64},
    spin_matrix::AbstractMatrix{ComplexF64};
    check_finite::Bool = true,
)
    if check_finite
        all(isfinite, source.coefficients) && all(isfinite, target.coefficients) ||
            throw(ArgumentError("NONFINITE_COEFFICIENT_BLOCK: strict sewing input is non-finite"))
    end
    nb = size(source.coefficients, 1)
    nb == size(target.coefficients, 1) ||
        throw(ArgumentError("PAW_SEWING_BAND_COUNT_MISMATCH: source and target bands disagree"))
    spin_components = size(source.coefficients, 3)
    size(target.coefficients, 3) == spin_components || throw(
        ArgumentError("PAW_SEWING_SPIN_MISMATCH: source and target spin conventions disagree"),
    )
    target_npw = size(target.g_vectors, 1)
    length(target_index) == target_npw || throw(
        ArgumentError("PAW_SEWING_G_VECTOR_DUPLICATE: target plane-wave indices are not unique"),
    )
    fill!(transformed, zero(ComplexF64))
    fill!(hits, false)

    a11 = reciprocal_action[1, 1]
    a12 = reciprocal_action[1, 2]
    a13 = reciprocal_action[1, 3]
    a21 = reciprocal_action[2, 1]
    a22 = reciprocal_action[2, 2]
    a23 = reciprocal_action[2, 3]
    a31 = reciprocal_action[3, 1]
    a32 = reciprocal_action[3, 2]
    a33 = reciprocal_action[3, 3]
    sk1 = source.k_fractional[1]
    sk2 = source.k_fractional[2]
    sk3 = source.k_fractional[3]
    tk1 = target.k_fractional[1]
    tk2 = target.k_fractional[2]
    tk3 = target.k_fractional[3]
    t1 = operation.translation_fractional[1]
    t2 = operation.translation_fractional[2]
    t3 = operation.translation_fractional[3]
    s1 = Int(reciprocal_shift[1])
    s2 = Int(reciprocal_shift[2])
    s3 = Int(reciprocal_shift[3])
    sign = operation.antiunitary ? -1.0 : 1.0
    antiunitary = operation.antiunitary
    source_g_vectors = source.g_vectors
    source_coefficients = source.coefficients
    source_npw = size(source_g_vectors, 1)

    if spin_components == 1
        sm11 = spin_matrix[1, 1]
        @inbounds for source_g in 1:source_npw
            g1 = source_g_vectors[source_g, 1]
            g2 = source_g_vectors[source_g, 2]
            g3 = source_g_vectors[source_g, 3]
            mg1 = sign * (a11 * g1 + a12 * g2 + a13 * g3)
            mg2 = sign * (a21 * g1 + a22 * g2 + a23 * g3)
            mg3 = sign * (a31 * g1 + a32 * g2 + a33 * g3)
            rg1 = round(mg1)
            rg2 = round(mg2)
            rg3 = round(mg3)
            max(abs(mg1 - rg1), abs(mg2 - rg2), abs(mg3 - rg3)) <= 1.0e-8 ||
                throw(ArgumentError("INVALID_SYMMETRY_ACTION: noninteger mapped plane-wave index"))
            tg1 = s1 + round(Int, rg1)
            tg2 = s2 + round(Int, rg2)
            tg3 = s3 + round(Int, rg3)
            sw1 = sk1 + g1
            sw2 = sk2 + g2
            sw3 = sk3 + g3
            tw1 = sign * (a11 * sw1 + a12 * sw2 + a13 * sw3)
            tw2 = sign * (a21 * sw1 + a22 * sw2 + a23 * sw3)
            tw3 = sign * (a31 * sw1 + a32 * sw2 + a33 * sw3)
            max(abs(tw1 - tk1 - tg1), abs(tw2 - tk2 - tg2), abs(tw3 - tk3 - tg3)) <= 1.0e-8 ||
                throw(
                    ArgumentError(
                        "INVALID_SYMMETRY_ACTION: reciprocal shift contradicts plane-wave action",
                    ),
                )
            target_row = get(target_index, (tg1, tg2, tg3), 0)
            target_row != 0 || throw(
                ArgumentError(
                    "PAW_SEWING_PLANE_WAVE_MAPPING_INCOMPLETE: full-cutoff target omits mapped G=$([tg1, tg2, tg3])",
                ),
            )
            hits[target_row] && throw(
                ArgumentError(
                    "PAW_SEWING_PLANE_WAVE_MAPPING_NONBIJECTIVE: target G was mapped twice",
                ),
            )
            hits[target_row] = true
            phase = cis(-2.0 * pi * (tw1 * t1 + tw2 * t2 + tw3 * t3))
            if antiunitary
                for band in 1:nb
                    transformed[band, target_row, 1] =
                        phase * (sm11 * conj(source_coefficients[band, source_g, 1]))
                end
            else
                for band in 1:nb
                    transformed[band, target_row, 1] =
                        phase * (sm11 * source_coefficients[band, source_g, 1])
                end
            end
        end
    elseif spin_components == 2
        sm11 = spin_matrix[1, 1]
        sm12 = spin_matrix[1, 2]
        sm21 = spin_matrix[2, 1]
        sm22 = spin_matrix[2, 2]
        @inbounds for source_g in 1:source_npw
            g1 = source_g_vectors[source_g, 1]
            g2 = source_g_vectors[source_g, 2]
            g3 = source_g_vectors[source_g, 3]
            mg1 = sign * (a11 * g1 + a12 * g2 + a13 * g3)
            mg2 = sign * (a21 * g1 + a22 * g2 + a23 * g3)
            mg3 = sign * (a31 * g1 + a32 * g2 + a33 * g3)
            rg1 = round(mg1)
            rg2 = round(mg2)
            rg3 = round(mg3)
            max(abs(mg1 - rg1), abs(mg2 - rg2), abs(mg3 - rg3)) <= 1.0e-8 ||
                throw(ArgumentError("INVALID_SYMMETRY_ACTION: noninteger mapped plane-wave index"))
            tg1 = s1 + round(Int, rg1)
            tg2 = s2 + round(Int, rg2)
            tg3 = s3 + round(Int, rg3)
            sw1 = sk1 + g1
            sw2 = sk2 + g2
            sw3 = sk3 + g3
            tw1 = sign * (a11 * sw1 + a12 * sw2 + a13 * sw3)
            tw2 = sign * (a21 * sw1 + a22 * sw2 + a23 * sw3)
            tw3 = sign * (a31 * sw1 + a32 * sw2 + a33 * sw3)
            max(abs(tw1 - tk1 - tg1), abs(tw2 - tk2 - tg2), abs(tw3 - tk3 - tg3)) <= 1.0e-8 ||
                throw(
                    ArgumentError(
                        "INVALID_SYMMETRY_ACTION: reciprocal shift contradicts plane-wave action",
                    ),
                )
            target_row = get(target_index, (tg1, tg2, tg3), 0)
            target_row != 0 || throw(
                ArgumentError(
                    "PAW_SEWING_PLANE_WAVE_MAPPING_INCOMPLETE: full-cutoff target omits mapped G=$([tg1, tg2, tg3])",
                ),
            )
            hits[target_row] && throw(
                ArgumentError(
                    "PAW_SEWING_PLANE_WAVE_MAPPING_NONBIJECTIVE: target G was mapped twice",
                ),
            )
            hits[target_row] = true
            phase = cis(-2.0 * pi * (tw1 * t1 + tw2 * t2 + tw3 * t3))
            if antiunitary
                for band in 1:nb
                    c1 = conj(source_coefficients[band, source_g, 1])
                    c2 = conj(source_coefficients[band, source_g, 2])
                    transformed[band, target_row, 1] = phase * (sm11 * c1 + sm12 * c2)
                    transformed[band, target_row, 2] = phase * (sm21 * c1 + sm22 * c2)
                end
            else
                for band in 1:nb
                    c1 = source_coefficients[band, source_g, 1]
                    c2 = source_coefficients[band, source_g, 2]
                    transformed[band, target_row, 1] = phase * (sm11 * c1 + sm12 * c2)
                    transformed[band, target_row, 2] = phase * (sm21 * c1 + sm22 * c2)
                end
            end
        end
    else
        @inbounds for source_g in 1:source_npw
            g1 = source_g_vectors[source_g, 1]
            g2 = source_g_vectors[source_g, 2]
            g3 = source_g_vectors[source_g, 3]
            mg1 = sign * (a11 * g1 + a12 * g2 + a13 * g3)
            mg2 = sign * (a21 * g1 + a22 * g2 + a23 * g3)
            mg3 = sign * (a31 * g1 + a32 * g2 + a33 * g3)
            rg1 = round(mg1)
            rg2 = round(mg2)
            rg3 = round(mg3)
            max(abs(mg1 - rg1), abs(mg2 - rg2), abs(mg3 - rg3)) <= 1.0e-8 ||
                throw(ArgumentError("INVALID_SYMMETRY_ACTION: noninteger mapped plane-wave index"))
            tg1 = s1 + round(Int, rg1)
            tg2 = s2 + round(Int, rg2)
            tg3 = s3 + round(Int, rg3)
            sw1 = sk1 + g1
            sw2 = sk2 + g2
            sw3 = sk3 + g3
            tw1 = sign * (a11 * sw1 + a12 * sw2 + a13 * sw3)
            tw2 = sign * (a21 * sw1 + a22 * sw2 + a23 * sw3)
            tw3 = sign * (a31 * sw1 + a32 * sw2 + a33 * sw3)
            max(abs(tw1 - tk1 - tg1), abs(tw2 - tk2 - tg2), abs(tw3 - tk3 - tg3)) <= 1.0e-8 ||
                throw(
                    ArgumentError(
                        "INVALID_SYMMETRY_ACTION: reciprocal shift contradicts plane-wave action",
                    ),
                )
            target_row = get(target_index, (tg1, tg2, tg3), 0)
            target_row != 0 || throw(
                ArgumentError(
                    "PAW_SEWING_PLANE_WAVE_MAPPING_INCOMPLETE: full-cutoff target omits mapped G=$([tg1, tg2, tg3])",
                ),
            )
            hits[target_row] && throw(
                ArgumentError(
                    "PAW_SEWING_PLANE_WAVE_MAPPING_NONBIJECTIVE: target G was mapped twice",
                ),
            )
            hits[target_row] = true
            phase = cis(-2.0 * pi * (tw1 * t1 + tw2 * t2 + tw3 * t3))
            for band in 1:nb, output_spin in 1:spin_components
                value = 0.0 + 0.0im
                for input_spin in 1:spin_components
                    coefficient = source_coefficients[band, source_g, input_spin]
                    antiunitary && (coefficient = conj(coefficient))
                    value += spin_matrix[output_spin, input_spin] * coefficient
                end
                transformed[band, target_row, output_spin] = phase * value
            end
        end
    end
    all(hits) || throw(
        ArgumentError(
            "PAW_SEWING_PLANE_WAVE_MAPPING_INCOMPLETE: source/target full-cutoff bases differ",
        ),
    )
    return transformed
end

# Apply the exact canonical real-space operation in the target plane-wave basis.
function _strict_transform_plane_wave_coefficients(
    source::PlaneWaveKPoint,
    target::PlaneWaveKPoint,
    operation::SymmetryOperation,
    reciprocal_shift::AbstractVector{<:Integer},
)
    target_index = _strict_build_g_vector_index(target.g_vectors)
    spin_components = size(source.coefficients, 3)
    transformed = Array{ComplexF64, 3}(
        undef,
        size(source.coefficients, 1),
        size(target.g_vectors, 1),
        spin_components,
    )
    hits = BitVector(undef, size(target.g_vectors, 1))
    reciprocal_action = Matrix{Float64}(transpose(inv(operation.rotation_fractional)))
    spin_matrix = Matrix{ComplexF64}(spin_action_matrix(operation, spin_components == 2))
    return _strict_transform_plane_wave_coefficients!(
        transformed,
        hits,
        source,
        target,
        operation,
        reciprocal_shift,
        target_index,
        reciprocal_action,
        spin_matrix;
        check_finite = true,
    )
end

# Zero-copy BLAS contraction: conj(A) * transpose(B) == conj(A * B').
function _strict_pseudo_overlap!(
    output::Matrix{ComplexF64},
    scratch::Matrix{ComplexF64},
    target_coefficients::AbstractArray{ComplexF64, 3},
    transformed_coefficients::AbstractArray{ComplexF64, 3},
)
    size(target_coefficients, 2) == size(transformed_coefficients, 2) || throw(
        ArgumentError("PAW_SEWING_PLANE_WAVE_MAPPING_INCOMPLETE: coefficient widths disagree"),
    )
    size(target_coefficients, 3) == size(transformed_coefficients, 3) ||
        throw(ArgumentError("PAW_SEWING_SPIN_MISMATCH: coefficient spin dimensions disagree"))
    fill!(output, zero(ComplexF64))
    for spin in axes(target_coefficients, 3)
        mul!(
            scratch,
            @view(target_coefficients[:, :, spin]),
            @view(transformed_coefficients[:, :, spin])',
        )
        @inbounds for idx in eachindex(output)
            output[idx] += conj(scratch[idx])
        end
    end
    return output
end

# Contract the pseudo coefficient part in target-row/source-column convention.
function _strict_pseudo_overlap(
    target_coefficients::AbstractArray{ComplexF64, 3},
    transformed_coefficients::AbstractArray{ComplexF64, 3},
)
    rows = size(target_coefficients, 1)
    cols = size(transformed_coefficients, 1)
    output = Matrix{ComplexF64}(undef, rows, cols)
    scratch = Matrix{ComplexF64}(undef, rows, cols)
    return _strict_pseudo_overlap!(output, scratch, target_coefficients, transformed_coefficients)
end

# Scalar-Q₀ contraction used by VASP and synthetic non-SOC test oracles.
function _strict_scalar_q0_overlap(
    target_projectors::AbstractArray{ComplexF64, 3},
    transformed_projectors::AbstractArray{ComplexF64, 3},
    q0::AbstractMatrix{<:Real},
)
    size(target_projectors, 2) == size(q0, 1) == size(q0, 2) ||
        throw(ArgumentError("PAW_SEWING_PROJECTOR_DIMENSION_MISMATCH: Q₀ dimensions disagree"))
    size(target_projectors, 3) == size(transformed_projectors, 3) ||
        throw(ArgumentError("PAW_SEWING_SPIN_MISMATCH: projector spin dimensions disagree"))
    rows = size(target_projectors, 1)
    cols = size(transformed_projectors, 1)
    nchan = size(q0, 1)
    output = zeros(ComplexF64, rows, cols)
    q0_complex = Matrix{ComplexF64}(q0)
    tmp = Matrix{ComplexF64}(undef, rows, nchan)
    buf = Matrix{ComplexF64}(undef, rows, cols)
    for spin in axes(target_projectors, 3)
        mul!(tmp, @view(target_projectors[:, :, spin]), q0_complex)
        mul!(buf, tmp, @view(transformed_projectors[:, :, spin])')
        @inbounds for idx in eachindex(output)
            output[idx] += conj(buf[idx])
        end
    end
    return output
end

# Complex Neumaier summation used by the cancellation audit without changing production order.
function _strict_compensated_complex_sum(terms::Vector{ComplexF64})
    total = 0.0 + 0.0im
    correction = 0.0 + 0.0im
    for term in terms
        updated = total + term
        correction += abs(total) >= abs(term) ? (total - updated) + term : (term - updated) + total
        total = updated
    end
    return total + correction
end

# Accumulate the same Float64 scalar terms at a frozen arbitrary precision.
function _strict_bigfloat_complex_sum(terms::Vector{ComplexF64}, precision_bits::Int)
    return setprecision(BigFloat, precision_bits) do
        total = Complex{BigFloat}(0, 0)
        for term in terms
            total += Complex{BigFloat}(BigFloat(real(term)), BigFloat(imag(term)))
        end
        ComplexF64(total)
    end
end

# Expand one pseudo-overlap matrix element into its deterministic G/spin scalar terms.
function _strict_pseudo_overlap_terms(
    target_coefficients::Array{ComplexF64, 3},
    transformed_coefficients::Array{ComplexF64, 3},
    target_band::Int,
    source_band::Int,
)
    terms = ComplexF64[]
    sizehint!(terms, size(target_coefficients, 2) * size(target_coefficients, 3))
    for spin in axes(target_coefficients, 3), plane_wave in axes(target_coefficients, 2)
        push!(
            terms,
            conj(target_coefficients[target_band, plane_wave, spin]) *
            transformed_coefficients[source_band, plane_wave, spin],
        )
    end
    return terms
end

# Expand one QE augmentation element into deterministic atom/spin/channel scalar terms.
function _strict_augmentation_overlap_terms(
    metric::_QEStrictSewingMetric,
    target_projectors::Array{ComplexF64, 3},
    transformed_projectors::Array{ComplexF64, 3},
    target_band::Int,
    source_band::Int,
)
    terms = ComplexF64[]
    spin_components = size(target_projectors, 3)
    rounded_zero = (0.0, 0.0, 0.0)
    for atom in metric.plan.atoms
        dataset = metric.upf_data[atom.atomic_type_label]
        dataset.metric_kind == :norm_conserving && continue
        q0 = get!(
            metric.finite_b_cache,
            (atom.atomic_type_label, rounded_zero, spin_components, metric.spinorbit),
        ) do
            scalar = _qe_finite_b_scalar_matrix(dataset, atom.channels, zeros(3))
            _qe_spin_augmentation_matrix(
                scalar,
                dataset,
                atom.channels,
                spin_components,
                metric.spinorbit,
            )
        end
        for spin_left in 1:spin_components,
            spin_right in 1:spin_components,
            local_left in axes(q0, 1),
            local_right in axes(q0, 2)

            global_left = first(atom.channel_range) + local_left - 1
            global_right = first(atom.channel_range) + local_right - 1
            push!(
                terms,
                conj(target_projectors[target_band, global_left, spin_left]) *
                q0[local_left, local_right, spin_left, spin_right] *
                transformed_projectors[source_band, global_right, spin_right],
            )
        end
    end
    return terms
end

# Expand one VASP augmentation element into deterministic spin/channel scalar terms.
function _strict_augmentation_overlap_terms(
    metric::_VASPStrictSewingMetric,
    target_projectors::Array{ComplexF64, 3},
    transformed_projectors::Array{ComplexF64, 3},
    target_band::Int,
    source_band::Int,
)
    terms = ComplexF64[]
    q0 = metric.paw.q0_augmentation
    for spin in axes(target_projectors, 3), left in axes(q0, 1), right in axes(q0, 2)
        push!(
            terms,
            conj(target_projectors[target_band, left, spin]) *
            q0[left, right] *
            transformed_projectors[source_band, right, spin],
        )
    end
    return terms
end

"""Recompute one pseudo plus augmentation element using independent accumulation orders."""
function _strict_metric_overlap_element_stability(
    metric::_AbstractStrictSewingMetric,
    target_coefficients::Array{ComplexF64, 3},
    transformed_coefficients::Array{ComplexF64, 3},
    target_projectors::Array{ComplexF64, 3},
    transformed_projectors::Array{ComplexF64, 3},
    target_band::Int,
    source_band::Int;
    precision_bits::Int = 256,
)
    pseudo_terms = _strict_pseudo_overlap_terms(
        target_coefficients,
        transformed_coefficients,
        target_band,
        source_band,
    )
    augmentation_terms = _strict_augmentation_overlap_terms(
        metric,
        target_projectors,
        transformed_projectors,
        target_band,
        source_band,
    )
    production_pseudo = sum(pseudo_terms)
    production_augmentation = sum(augmentation_terms)
    reverse_pseudo = sum(Iterators.reverse(pseudo_terms))
    reverse_augmentation = sum(Iterators.reverse(augmentation_terms))
    compensated_pseudo = _strict_compensated_complex_sum(pseudo_terms)
    compensated_augmentation = _strict_compensated_complex_sum(augmentation_terms)
    reference_pseudo = _strict_bigfloat_complex_sum(pseudo_terms, precision_bits)
    reference_augmentation = _strict_bigfloat_complex_sum(augmentation_terms, precision_bits)
    production_total = production_pseudo + production_augmentation
    reverse_total = reverse_pseudo + reverse_augmentation
    compensated_total = compensated_pseudo + compensated_augmentation
    reference_total = reference_pseudo + reference_augmentation
    return (
        production_pseudo = production_pseudo,
        production_augmentation = production_augmentation,
        production_total = production_total,
        reverse_total = reverse_total,
        compensated_total = compensated_total,
        reference_pseudo = reference_pseudo,
        reference_augmentation = reference_augmentation,
        reference_total = reference_total,
        production_absolute_difference = abs(production_total - reference_total),
        reverse_absolute_difference = abs(reverse_total - reference_total),
        compensated_absolute_difference = abs(compensated_total - reference_total),
        pseudo_absolute_difference = abs(production_pseudo - reference_pseudo),
        augmentation_absolute_difference = abs(production_augmentation - reference_augmentation),
        cancellation_condition = (abs(reference_pseudo) + abs(reference_augmentation)) /
                                 max(abs(reference_total), eps(Float64)),
    )
end
