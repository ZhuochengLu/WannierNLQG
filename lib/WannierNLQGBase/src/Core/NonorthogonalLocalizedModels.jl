"""
Finite localized metric model with consistent effective H/S/r and optional retained raw arrays.

Lattice rows and position blocks use Angstrom; H uses eV and S is dimensionless.
R vectors are integer columns with explicit R/-R partners and a home cell.
Effective H/S use equal-weight Hermitian pair averages. For the fixed effective
S, position pairs are projected to r_R-r_-R'=(lattice'*R)S_R. These are explicit
in-memory model changes, not a rewrite of the original file or a joint weighted
least-squares fit. All Fourier matrices and their derivatives use these same
effective arrays. Raw/effective defects, adjustment norms, and domain-tagged
SHA-256 digests of the raw operators are always recorded at construction time.
Setting `retain_raw=true` (the default) keeps private raw H/S/r copies for
per-k raw residual diagnostics and legacy definition encodings; `retain_raw=false`
avoids keeping raw array copies in memory without mutating caller inputs.
Absent position permits H/S-only work and never supplies zero positions.
Spin representation is explicit: `:spinless`, `:collinear` (two uncoupled
blocks), or `:spinor` (all states counted once, including spin mixing).
Spinful S/r must be a spin identity in the declared `:blocked` or `:interleaved`
ordering. No spin multiplicity is inferred from matrix size. Optional orbital
centers have shape (3,N) in Cartesian Angstrom in that same persisted ordering;
Convention I requires them and never infers them from position diagonals.
"""
struct NonorthogonalLocalizedModel <: AbstractResponseModel
    lattice::Matrix{Float64}
    num_orbitals::Int
    num_r_vectors::Int
    r_vectors::Matrix{Int}
    hamiltonian_r::Array{ComplexF64, 3}
    overlap_r::Array{ComplexF64, 3}
    position_r::Union{Nothing, Array{ComplexF64, 4}}
    metric_relative_floor::Float64
    hamiltonian_representation_tolerance_ev::Float64
    overlap_representation_tolerance::Float64
    position_translation_tolerance_angstrom::Float64
    raw_hamiltonian_r::Union{Nothing, Array{ComplexF64, 3}}
    raw_overlap_r::Union{Nothing, Array{ComplexF64, 3}}
    raw_position_r::Union{Nothing, Array{ComplexF64, 4}}
    representation_diagnostics::NamedTuple
    spin_representation::Symbol
    magnetic_state::Symbol
    spin_orbit_coupling::Bool
    spin_ordering::Symbol
    num_spatial_orbitals::Int
    orbital_centers_cartesian::Union{Nothing, Matrix{Float64}}
    raw_arrays_retained::Bool
    raw_position_provided::Bool
    raw_input_digests::NamedTuple
    data_owner::ScientificDataOwner
end

"""Return the two declared spin index lists without changing persisted orbital order."""
function _localized_spin_indices(n, ordering)
    ordering == :blocked && return (collect(1:(n ÷ 2)), collect((n ÷ 2 + 1):n))
    ordering == :interleaved && return (collect(1:2:n), collect(2:2:n))
    throw(ArgumentError("spinful localized ordering must be :blocked or :interleaved"))
end

# Return zero-allocation index ranges for the two declared spin components.
function _localized_spin_ranges(n::Int, ordering::Symbol)
    half = n ÷ 2
    ordering == :blocked && return (1:1:half, (half + 1):1:n)
    ordering == :interleaved && return (1:2:n, 2:2:n)
    throw(ArgumentError("spinful localized ordering must be :blocked or :interleaved"))
end

# Propagate NaN strictly when accumulating nonnegative scalar maxima.
@inline function _localized_strict_max(a::Float64, b::Float64)
    return (isnan(a) || isnan(b)) ? NaN : max(a, b)
end

# Compute complex magnitude while ensuring NaN in either component always yields NaN.
@inline function _localized_strict_abs(z::ComplexF64)
    re = real(z)
    im_part = imag(z)
    return (isnan(re) || isnan(im_part)) ? NaN : abs(z)
end

# Accumulate one real component into an overflow/underflow-safe scaled sum of squares.
@inline function _localized_scaled_ssq_step(
    scale::Float64,
    ssq::Float64,
    has_inf::Bool,
    has_nan::Bool,
    x::Float64,
)
    if isnan(x)
        return (scale, ssq, has_inf, true)
    elseif isinf(x)
        return (scale, ssq, true, has_nan)
    end
    ax = abs(x)
    if ax > 0.0
        if ax > scale
            ratio = scale / ax
            ssq = 1.0 + ssq * (ratio * ratio)
            scale = ax
        else
            ratio = ax / scale
            ssq += ratio * ratio
        end
    end
    return (scale, ssq, has_inf, has_nan)
end

# Finalize a scaled Frobenius norm with strict NaN precedence over Inf.
@inline function _localized_finalize_frobenius(
    scale::Float64,
    ssq::Float64,
    has_inf::Bool,
    has_nan::Bool,
)
    has_nan && return NaN
    has_inf && return Inf
    scale == 0.0 && return 0.0
    return scale * sqrt(ssq)
end

# Return an independent ComplexF64 3D copy with at most one full-array allocation.
function _copy_localized_array3(source)
    return source isa Array{ComplexF64, 3} ? copy(source) : Array{ComplexF64, 3}(source)
end

# Return an independent ComplexF64 4D copy with at most one full-array allocation.
function _copy_localized_array4(source)
    return source isa Array{ComplexF64, 4} ? copy(source) : Array{ComplexF64, 4}(source)
end

# Return an independent Float64 matrix copy with at most one allocation.
function _copy_localized_matrix(source)
    return source isa Matrix{Float64} ? copy(source) : Matrix{Float64}(source)
end

# Verify that a 3D spinful operator is strictly block-diagonal with equal spin blocks.
function _validate_localized_spin_identity_3d(
    operator::AbstractArray,
    up::AbstractRange{Int},
    down::AbstractRange{Int},
)
    nr = size(operator, 3)
    m = length(up)
    @inbounds for k in 1:nr, j in 1:m, i in 1:m
        ui = up[i]
        uj = up[j]
        di = down[i]
        dj = down[j]
        iszero(operator[ui, dj, k]) &&
        iszero(operator[di, uj, k]) &&
        operator[ui, uj, k] == operator[di, dj, k] || return false
    end
    return true
end

# Verify that a 4D spinful operator is strictly block-diagonal with equal spin blocks.
function _validate_localized_spin_identity_4d(
    operator::AbstractArray,
    up::AbstractRange{Int},
    down::AbstractRange{Int},
)
    naxes = size(operator, 3)
    nr = size(operator, 4)
    m = length(up)
    @inbounds for k in 1:nr, axis in 1:naxes, j in 1:m, i in 1:m
        ui = up[i]
        uj = up[j]
        di = down[i]
        dj = down[j]
        iszero(operator[ui, dj, axis, k]) &&
        iszero(operator[di, uj, axis, k]) &&
        operator[ui, uj, axis, k] == operator[di, dj, axis, k] || return false
    end
    return true
end

# Verify that a collinear Hamiltonian has exact zeros in both spin-mixing blocks.
function _validate_localized_collinear_hamiltonian(
    hamiltonian::AbstractArray,
    up::AbstractRange{Int},
    down::AbstractRange{Int},
)
    nr = size(hamiltonian, 3)
    m = length(up)
    @inbounds for k in 1:nr, j in 1:m, i in 1:m
        iszero(hamiltonian[up[i], down[j], k]) && iszero(hamiltonian[down[i], up[j], k]) ||
            return false
    end
    return true
end

# Verify that both spin components of each spatial orbital share the exact same center.
function _validate_localized_spin_centers(
    centers::Matrix{Float64},
    up::AbstractRange{Int},
    down::AbstractRange{Int},
)
    m = length(up)
    @inbounds for j in 1:m, axis in 1:3
        centers[axis, up[j]] == centers[axis, down[j]] || return false
    end
    return true
end

"""Validate a declared representation; never discard spin mixing or supply a factor of two."""
function _validate_localized_spin(h, s, r, representation, magnetic_state, soc, ordering)
    representation in (:spinless, :collinear, :spinor) ||
        throw(ArgumentError("unsupported localized spin representation"))
    magnetic_state in (:nonmagnetic, :collinear, :noncollinear) ||
        throw(ArgumentError("unsupported declared magnetic state"))
    n = size(h, 1)
    if representation == :spinless
        magnetic_state == :nonmagnetic && !soc && ordering == :scalar || throw(
            ArgumentError("spinless representation requires nonmagnetic SOC-off scalar input"),
        )
        return n
    end
    iseven(n) || throw(DimensionMismatch("spinful localized states require two spin components"))
    up, down = _localized_spin_ranges(n, ordering)
    # This is an operator-scope contract, not a residual quality gate. A
    # spin-dependent metric/position needs a future explicitly supported backend.
    _validate_localized_spin_identity_3d(s, up, down) ||
        throw(ArgumentError("localized spinful S/r must be an explicit spin identity"))
    if r !== nothing
        _validate_localized_spin_identity_4d(r, up, down) ||
            throw(ArgumentError("localized spinful S/r must be an explicit spin identity"))
    end
    if representation == :collinear
        magnetic_state in (:nonmagnetic, :collinear) && !soc || throw(
            ArgumentError("SOC or noncollinear magnetism requires a full spinor representation"),
        )
        _validate_localized_collinear_hamiltonian(h, up, down) || throw(
            ArgumentError(
                "spin-mixing Hamiltonian requires :spinor; collinearity does not remove mixing",
            ),
        )
    end
    return n ÷ 2
end

# Build a direct integer-tuple R lookup table without per-column vector slices.
function _build_localized_r_lookup(rv::Matrix{Int})
    nr = size(rv, 2)
    lookup = Dict{NTuple{3, Int}, Int}()
    sizehint!(lookup, nr)
    @inbounds for index in 1:nr
        lookup[(rv[1, index], rv[2, index], rv[3, index])] = index
    end
    return lookup
end

# Compute one Cartesian displacement component of lattice' * R without allocating a vector.
@inline function _localized_displacement_component(
    lattice::Matrix{Float64},
    vectors::Matrix{Int},
    index::Int,
    axis::Int,
)
    @inbounds return lattice[1, axis] * vectors[1, index] +
                     lattice[2, axis] * vectors[2, index] +
                     lattice[3, axis] * vectors[3, index]
end

# Compute scaled Frobenius norm and strict max-abs of (a - b) in a single zero-allocation pass.
function _localized_diff_frobenius_and_max(a::AbstractArray, b::AbstractArray)
    Base.require_one_based_indexing(a, b)
    size(a) == size(b) || throw(DimensionMismatch("localized operator array sizes differ"))
    scale = 0.0
    ssq = 0.0
    has_inf = false
    has_nan = false
    max_abs = 0.0
    n = Int(length(a))
    @inbounds for idx in 1:n
        d = ComplexF64(a[idx]) - ComplexF64(b[idx])
        re = real(d)
        im_part = imag(d)
        scale, ssq, has_inf, has_nan = _localized_scaled_ssq_step(scale, ssq, has_inf, has_nan, re)
        scale, ssq, has_inf, has_nan =
            _localized_scaled_ssq_step(scale, ssq, has_inf, has_nan, im_part)
        max_abs = _localized_strict_max(max_abs, _localized_strict_abs(d))
    end
    return (_localized_finalize_frobenius(scale, ssq, has_inf, has_nan), max_abs)
end

# Project effective Hermitian H/S and translation-consistent r using bounded (N, N) scratch blocks.
function _project_localized_effective_operators!(
    h::Array{ComplexF64, 3},
    s::Array{ComplexF64, 3},
    pos::Union{Nothing, Array{ComplexF64, 4}},
    lat::Matrix{Float64},
    rv::Matrix{Int},
    raw_h::AbstractArray,
    raw_s::AbstractArray,
    raw_r::Union{Nothing, AbstractArray},
    lookup::Dict{NTuple{3, Int}, Int},
    h_pair::Matrix{ComplexF64},
    s_pair::Matrix{ComplexF64},
    r_mid::Union{Nothing, Matrix{ComplexF64}},
)
    n = size(h, 1)
    @inbounds for (translation, index) in lookup
        partner = lookup[(-translation[1], -translation[2], -translation[3])]
        index <= partner || continue
        for j in 1:n, i in 1:n
            h_pair[i, j] =
                ComplexF64(raw_h[i, j, index]) / 2 + conj(ComplexF64(raw_h[j, i, partner])) / 2
            s_pair[i, j] =
                ComplexF64(raw_s[i, j, index]) / 2 + conj(ComplexF64(raw_s[j, i, partner])) / 2
        end
        for j in 1:n, i in 1:n
            h[i, j, index] = h_pair[i, j]
            s[i, j, index] = s_pair[i, j]
        end
        for j in 1:n, i in 1:n
            h[i, j, partner] = conj(h_pair[j, i])
            s[i, j, partner] = conj(s_pair[j, i])
        end
        pos === nothing && continue
        for axis in 1:3
            half_displacement = _localized_displacement_component(lat, rv, index, axis) / 2
            for j in 1:n, i in 1:n
                r_mid[i, j] =
                    ComplexF64(raw_r[i, j, axis, index]) / 2 +
                    conj(ComplexF64(raw_r[j, i, axis, partner])) / 2
            end
            for j in 1:n, i in 1:n
                pos[i, j, axis, index] = r_mid[i, j] + half_displacement * s_pair[i, j]
            end
            for j in 1:n, i in 1:n
                pos[i, j, axis, partner] = conj(r_mid[j, i] - half_displacement * s_pair[j, i])
            end
        end
    end
    return nothing
end

"""Measure real-space partner defects using explicit operator units and norms."""
function _localized_partner_residuals(lattice, vectors, hamiltonian, overlap, position, lookup)
    n = size(hamiltonian, 1)
    h_frobenius = 0.0
    s_frobenius = 0.0
    h_maximum = 0.0
    s_maximum = 0.0
    r_maximum = position === nothing ? nothing : 0.0
    @inbounds for (translation, index) in lookup
        partner = lookup[(-translation[1], -translation[2], -translation[3])]
        h_scale = 0.0
        h_ssq = 0.0
        h_inf = false
        h_nan = false
        s_scale = 0.0
        s_ssq = 0.0
        s_inf = false
        s_nan = false
        for j in 1:n, i in 1:n
            hd = ComplexF64(hamiltonian[i, j, index]) - conj(ComplexF64(hamiltonian[j, i, partner]))
            sd = ComplexF64(overlap[i, j, index]) - conj(ComplexF64(overlap[j, i, partner]))
            h_scale, h_ssq, h_inf, h_nan =
                _localized_scaled_ssq_step(h_scale, h_ssq, h_inf, h_nan, real(hd))
            h_scale, h_ssq, h_inf, h_nan =
                _localized_scaled_ssq_step(h_scale, h_ssq, h_inf, h_nan, imag(hd))
            s_scale, s_ssq, s_inf, s_nan =
                _localized_scaled_ssq_step(s_scale, s_ssq, s_inf, s_nan, real(sd))
            s_scale, s_ssq, s_inf, s_nan =
                _localized_scaled_ssq_step(s_scale, s_ssq, s_inf, s_nan, imag(sd))
            h_maximum = _localized_strict_max(h_maximum, _localized_strict_abs(hd))
            s_maximum = _localized_strict_max(s_maximum, _localized_strict_abs(sd))
        end
        h_frobenius = _localized_strict_max(
            h_frobenius,
            _localized_finalize_frobenius(h_scale, h_ssq, h_inf, h_nan),
        )
        s_frobenius = _localized_strict_max(
            s_frobenius,
            _localized_finalize_frobenius(s_scale, s_ssq, s_inf, s_nan),
        )
        position === nothing && continue
        for axis in 1:3
            displacement = _localized_displacement_component(lattice, vectors, index, axis)
            for j in 1:n, i in 1:n
                defect =
                    ComplexF64(position[i, j, axis, index]) -
                    conj(ComplexF64(position[j, i, axis, partner])) -
                    displacement * ComplexF64(overlap[i, j, index])
                r_maximum = _localized_strict_max(r_maximum, _localized_strict_abs(defect))
            end
        end
    end
    return (
        hamiltonian_frobenius_ev = h_frobenius,
        overlap_frobenius = s_frobenius,
        hamiltonian_max_entry_ev = h_maximum,
        overlap_max_entry = s_maximum,
        position_translation_max_entry_angstrom = r_maximum,
    )
end

# Stream a domain-tagged SHA-256 digest of a raw operator array using bounded 64 KiB scratch.
function _localized_raw_operator_sha256(field_tag::AbstractString, source::AbstractArray)
    ctx = SHA.SHA256_CTX()
    header = "wanniernlqg-localized-raw-operator-v1\nfield=$(field_tag)\neltype=ComplexF64\ndims=$(size(source))\n"
    SHA.update!(ctx, Vector{UInt8}(codeunits(header)))
    chunk_elems = 4096
    c_buf = Vector{ComplexF64}(undef, chunk_elems)
    u8_buf = Vector{UInt8}(undef, chunk_elems * sizeof(ComplexF64))
    u8_view = reinterpret(UInt8, c_buf)
    filled = 0
    @inbounds for value in source
        filled += 1
        c_buf[filled] = ComplexF64(value)
        if filled == chunk_elems
            copyto!(u8_buf, 1, u8_view, 1, sizeof(u8_buf))
            SHA.update!(ctx, u8_buf)
            filled = 0
        end
    end
    if filled > 0
        nbytes = filled * sizeof(ComplexF64)
        copyto!(u8_buf, 1, u8_view, 1, nbytes)
        SHA.update!(ctx, view(u8_buf, 1:nbytes))
    end
    return bytes2hex(SHA.digest!(ctx))
end

"""Construct one consistent effective model, optionally retaining raw input copies."""
function NonorthogonalLocalizedModel(;
    lattice,
    r_vectors,
    hamiltonian_r,
    overlap_r,
    position_r,
    metric_relative_floor::Real = 1e-10,
    representation_tolerance::Real = 1e-10,
    hamiltonian_representation_tolerance_ev::Real = representation_tolerance,
    overlap_representation_tolerance::Real = representation_tolerance,
    position_translation_tolerance_angstrom::Real = representation_tolerance,
    spin_representation::Symbol = :spinless,
    magnetic_state::Symbol = :nonmagnetic,
    spin_orbit_coupling::Bool = false,
    spin_ordering::Symbol = spin_representation == :spinless ? :scalar : :blocked,
    orbital_centers_cartesian = nothing,
    retain_raw::Bool = true,
)
    Base.require_one_based_indexing(lattice, r_vectors, hamiltonian_r, overlap_r)
    position_r === nothing || Base.require_one_based_indexing(position_r)
    orbital_centers_cartesian === nothing ||
        Base.require_one_based_indexing(orbital_centers_cartesian)
    lat = _copy_localized_matrix(lattice)
    size(lat) == (3, 3) && all(isfinite, lat) && det(lat) > 0 || throw(
        ArgumentError("lattice must be finite, nonsingular and right handed with rows in Angstrom"),
    )
    rv = r_vectors isa Matrix{Int} ? copy(r_vectors) : Matrix{Int}(r_vectors)
    size(rv, 1) == 3 || throw(DimensionMismatch("R vectors require three rows"))
    ndims(hamiltonian_r) == 3 && ndims(overlap_r) == 3 ||
        throw(DimensionMismatch("H and S must have shape (N,N,NR) with N,NR positive"))
    n, nr = size(hamiltonian_r, 1), size(rv, 2)
    n > 0 && nr > 0 && size(hamiltonian_r) == size(overlap_r) == (n, n, nr) ||
        throw(DimensionMismatch("H and S must have shape (N,N,NR) with N,NR positive"))
    (position_r === nothing || (ndims(position_r) == 4 && size(position_r) == (n, n, 3, nr))) ||
        throw(DimensionMismatch("r must have shape (N,N,3,NR)"))
    position_provided = position_r !== nothing
    if retain_raw
        raw_h = _copy_localized_array3(hamiltonian_r)
        raw_s = _copy_localized_array3(overlap_r)
        raw_r = position_provided ? _copy_localized_array4(position_r) : nothing
        src_h, src_s, src_r = raw_h, raw_s, raw_r
    else
        raw_h = nothing
        raw_s = nothing
        raw_r = nothing
        src_h, src_s, src_r = hamiltonian_r, overlap_r, position_r
    end
    all(isfinite, src_h) && all(isfinite, src_s) && (src_r === nothing || all(isfinite, src_r)) ||
        throw(ArgumentError("localized operators contain nonfinite values"))
    spatial_count = _validate_localized_spin(
        src_h,
        src_s,
        src_r,
        spin_representation,
        magnetic_state,
        spin_orbit_coupling,
        spin_ordering,
    )
    centers =
        orbital_centers_cartesian === nothing ? nothing :
        _copy_localized_matrix(orbital_centers_cartesian)
    (centers === nothing || (size(centers) == (3, n) && all(isfinite, centers))) || throw(
        ArgumentError(
            "orbital_centers_cartesian must be finite Cartesian Angstrom with shape (3,N)",
        ),
    )
    if centers !== nothing && spin_representation != :spinless
        up, down = _localized_spin_ranges(n, spin_ordering)
        _validate_localized_spin_centers(centers, up, down) || throw(
            ArgumentError(
                "spin components of each localized spatial orbital require the same center",
            ),
        )
    end
    isfinite(metric_relative_floor) && 0 < metric_relative_floor < 1 ||
        throw(ArgumentError("metric_relative_floor must be finite and in (0,1)"))
    all(
        value -> isfinite(value) && value >= 0,
        (
            representation_tolerance,
            hamiltonian_representation_tolerance_ev,
            overlap_representation_tolerance,
            position_translation_tolerance_angstrom,
        ),
    ) || throw(ArgumentError("representation tolerances must be finite and nonnegative"))
    lookup = _build_localized_r_lookup(rv)
    length(lookup) == nr || throw(ArgumentError("duplicate R vectors"))
    haskey(lookup, (0, 0, 0)) || throw(ArgumentError("home-cell R block is required"))
    all(haskey(lookup, (-t[1], -t[2], -t[3])) for t in keys(lookup)) ||
        throw(ArgumentError("missing R/-R partner"))
    h = Array{ComplexF64, 3}(undef, n, n, nr)
    s = Array{ComplexF64, 3}(undef, n, n, nr)
    pos = position_provided ? Array{ComplexF64, 4}(undef, n, n, 3, nr) : nothing
    h_pair = Matrix{ComplexF64}(undef, n, n)
    s_pair = Matrix{ComplexF64}(undef, n, n)
    r_mid = pos === nothing ? nothing : Matrix{ComplexF64}(undef, n, n)
    _project_localized_effective_operators!(
        h,
        s,
        pos,
        lat,
        rv,
        src_h,
        src_s,
        src_r,
        lookup,
        h_pair,
        s_pair,
        r_mid,
    )
    all(isfinite, h) && all(isfinite, s) && (pos === nothing || all(isfinite, pos)) ||
        throw(ArgumentError("effective operator construction overflowed"))
    raw_defects = _localized_partner_residuals(lat, rv, src_h, src_s, src_r, lookup)
    effective_defects = _localized_partner_residuals(lat, rv, h, s, pos, lookup)
    h_tolerance = Float64(hamiltonian_representation_tolerance_ev)
    s_tolerance = Float64(overlap_representation_tolerance)
    r_tolerance = Float64(position_translation_tolerance_angstrom)
    h_adj_frob, h_adj_max = _localized_diff_frobenius_and_max(h, src_h)
    s_adj_frob, s_adj_max = _localized_diff_frobenius_and_max(s, src_s)
    r_adj_frob, r_adj_max =
        pos === nothing ? (nothing, nothing) : _localized_diff_frobenius_and_max(pos, src_r)
    raw_digests = (
        scheme = "sha256-domain-tagged-raw-localized-v1",
        hamiltonian_sha256 = _localized_raw_operator_sha256("raw_hamiltonian_r", src_h),
        overlap_sha256 = _localized_raw_operator_sha256("raw_overlap_r", src_s),
        position_sha256 = position_provided ?
                          _localized_raw_operator_sha256("raw_position_r", src_r) : nothing,
    )
    adjustment = (
        hamiltonian_frobenius_ev = h_adj_frob,
        overlap_frobenius = s_adj_frob,
        position_frobenius_angstrom = r_adj_frob,
        hamiltonian_max_entry_ev = h_adj_max,
        overlap_max_entry = s_adj_max,
        position_max_entry_angstrom = r_adj_max,
    )
    warning =
        raw_defects.hamiltonian_frobenius_ev > h_tolerance ||
        raw_defects.overlap_frobenius > s_tolerance ||
        (position_provided && raw_defects.position_translation_max_entry_angstrom > r_tolerance)
    diagnostics = (
        scheme = "hermitian-pair-average; position equal-weight constrained projection for fixed effective overlap",
        raw = raw_defects,
        effective = effective_defects,
        adjustment,
        exceeds_reporting_tolerance = warning,
        raw_file_modified = false,
    )
    if warning
        if retain_raw
            @warn "Localized input defects exceed reporting tolerances; calculations use the consistent effective operators and retain raw arrays" raw_defects adjustment
        else
            @warn "Localized input defects exceed reporting tolerances; calculations use the consistent effective operators and do not retain raw arrays" raw_defects adjustment
        end
    end
    return NonorthogonalLocalizedModel(
        lat,
        n,
        nr,
        rv,
        h,
        s,
        pos,
        Float64(metric_relative_floor),
        h_tolerance,
        s_tolerance,
        r_tolerance,
        raw_h,
        raw_s,
        raw_r,
        diagnostics,
        spin_representation,
        magnetic_state,
        spin_orbit_coupling,
        spin_ordering,
        spatial_count,
        centers,
        retain_raw,
        position_provided,
        raw_digests,
        ScientificDataOwner(),
    )
end

"""Observe the lifetime shared by raw and adopted effective localized operators."""
scientific_data_generation(model::NonorthogonalLocalizedModel) =
    scientific_data_generation(model.data_owner)

"""Retire raw/effective operators together before constructing a replacement."""
invalidate_scientific_data!(model::NonorthogonalLocalizedModel) =
    invalidate_scientific_data!(model.data_owner)

"""
Programmatic nonorthogonal input with complete localized H/S/r and provenance.

Convention II is the compatibility default. Convention I requires explicit model
centers; both conventions use their native operators and the original D_eta.
Spin states are explicitly represented and counted once. Importers perform unit
and orbital-order conversion at the IO boundary, with declared upstream metadata.
"""
struct NonorthogonalLocalizedInput{P} <: AbstractNativeModelInput
    model::NonorthogonalLocalizedModel
    parameters::P
    operators::NamedTuple{(), Tuple{}}
    source_file::String
    wannier_center_convention::String
end

"""Use the lifetime of the adopted localized raw/effective model."""
scientific_data_generation(input::NonorthogonalLocalizedInput) =
    scientific_data_generation(input.model)

"""Retire the localized input before constructing a replacement."""
invalidate_scientific_data!(input::NonorthogonalLocalizedInput) =
    invalidate_scientific_data!(input.model)

"""Adopt an independent localized model without reprojecting its effective operators.

The default copies caller-owned model data once. An importer may transfer its
new private model with `copy_data=false`; that model must then remain read-only.
"""
function NonorthogonalLocalizedInput(
    model::NonorthogonalLocalizedModel;
    parameters = NamedTuple(),
    source_file = "",
    wannier_center_convention::AbstractString = "Convention_II",
    copy_data::Bool = true,
)
    scientific_data_generation(model)
    wannier_center_convention in ("Convention_I", "Convention_II") ||
        throw(ArgumentError("unsupported localized Bloch convention"))
    wannier_center_convention != "Convention_I" ||
        model.orbital_centers_cartesian !== nothing ||
        throw(ArgumentError("Convention I requires explicit localized orbital centers"))
    owned = if copy_data
        values = ntuple(i -> deepcopy(getfield(model, i)), fieldcount(NonorthogonalLocalizedModel) - 1)
        NonorthogonalLocalizedModel(values..., ScientificDataOwner())
    else
        model
    end
    return NonorthogonalLocalizedInput(
        owned,
        deepcopy(parameters),
        NamedTuple(),
        String(source_file),
        String(wannier_center_convention),
    )
end
