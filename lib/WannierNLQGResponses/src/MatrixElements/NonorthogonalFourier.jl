"""Lazy native-convention coefficients for the existing bounded Fourier store.

Cartesian jets use R_cart + tau_ket - tau_bra before any eigensystem or D_eta.
The remaining orbital-center phase is applied to the extracted source arrays.
No derivative bank or second global cache is allocated.
"""
struct NonorthogonalFourierSource{G, N} <: AbstractArray{ComplexF64, N}
    model::NonorthogonalLocalizedModel
    convention::WannierCenterConvention
end

"""Expose linear indexing of the lazily packed localized Cartesian Fourier coefficients."""
Base.IndexStyle(::Type{<:NonorthogonalFourierSource}) = IndexLinear()
"""Return orbital-pair, Cartesian derivative and translation dimensions for this coefficient group."""
function Base.size(source::NonorthogonalFourierSource{G, N}) where {G, N}
    n, nr = source.model.num_orbitals, source.model.num_r_vectors
    return N == 4 ? (n, n, 3, nr) : (n, n, 3, 3, nr)
end

"""Return the Cartesian translation, including the native Convention I ket-minus-bra center shift."""
@inline function _localized_fourier_displacement(source, row, col, cell, axis)
    model = source.model
    value = sum(model.lattice[c, axis] * model.r_vectors[c, cell] for c in 1:3)
    source.convention == CONVENTION_I && (
        value +=
            model.orbital_centers_cartesian[axis, col] - model.orbital_centers_cartesian[axis, row]
    )
    return value
end

"""Evaluate one native H/S/r coefficient or Cartesian derivative without allocating a derivative bank."""
@inline function Base.getindex(source::NonorthogonalFourierSource{G, N}, index::Int) where {G, N}
    @boundscheck checkbounds(source, index)
    model = source.model;
    n = model.num_orbitals
    pair, channel_cell = mod(index-1, n*n), div(index-1, n*n)
    row, col = mod(pair, n)+1, div(pair, n)+1
    channels = N == 4 ? 3 : 9
    cell, channel = div(channel_cell, channels)+1, mod(channel_cell, channels)
    a, b = mod(channel, 3)+1, div(channel, 3)+1
    if G in (:nao_r, :nao_dr)
        value = model.position_r[row, col, a, cell]
        source.convention == CONVENTION_I &&
            (value -= model.orbital_centers_cartesian[a, row] * model.overlap_r[row, col, cell])
        return G == :nao_r ? value :
               im * _localized_fourier_displacement(source, row, col, cell, b) * value
    end
    value =
        G in (:nao_dH, :nao_ddH) ? model.hamiltonian_r[row, col, cell] :
        model.overlap_r[row, col, cell]
    displacement = _localized_fourier_displacement(source, row, col, cell, a)
    return N == 4 ? im * displacement * value :
           -displacement * _localized_fourier_displacement(source, row, col, cell, b) * value
end

"""Every localized R entry already has its declared weight; spin is counted once."""
_mixed_r_degeneracy(::NonorthogonalLocalizedModel, cell) = 1

"""Only uniform fractional full-BZ axes use this localized provider."""
function _validate_mixed_model_grid(model::NonorthogonalLocalizedModel, grid)
    grid.directions == Matrix{Float64}(I, 3, 3) && grid.r_grid == model.r_vectors || throw(
        ArgumentError(
            "localized FFT/Mixed requires uniform full-BZ fractional axes; arbitrary slices/regions use Direct",
        ),
    )
    all(isfinite, grid.origin) || throw(ArgumentError("nonfinite localized Fourier grid origin"))
    return nothing
end

"""Pack H/S and only the native Cartesian operator groups required by the capability plan."""
function _nonorthogonal_fourier_layout(model, plan)
    groups = Symbol[:H, :S]
    if _nonorthogonal_needs_first_order(plan)
        append!(groups, (:nao_dH, :nao_dS))
        _nonorthogonal_needs_ddh(plan) && push!(groups, :nao_ddH)
        _nonorthogonal_needs_dds_dr(plan) && push!(groups, :nao_ddS)
        if model.position_r !== nothing
            push!(groups, :nao_r)
            _nonorthogonal_needs_dds_dr(plan) && push!(groups, :nao_dr)
        end
    end
    return MixedFourierLayout(groups, sum(_mixed_group_channel_count(plan, g) for g in groups))
end

# Accumulate a contiguous slice of src[:, cell] scaled by w into value-major scratch or bin-major dest.
@inline function _pack_nonorth_axpy_scratch!(
    scratch::AbstractMatrix{ComplexF64},
    base::Int,
    bin::Int,
    src::AbstractMatrix{ComplexF64},
    cell::Int,
    w::ComplexF64,
    count::Int,
)
    @inbounds @simd for v in 1:count
        scratch[base + v, bin] += w * src[v, cell]
    end
    return nothing
end

# Accumulate a contiguous slice of src[:, cell] scaled by w into bin-major dest (low-memory fallback).
@inline function _pack_nonorth_axpy_dest!(
    dest::AbstractMatrix{ComplexF64},
    base::Int,
    bin::Int,
    src::AbstractMatrix{ComplexF64},
    cell::Int,
    w::ComplexF64,
    count::Int,
)
    @inbounds for v in 1:count
        dest[bin, base + v] += w * src[v, cell]
    end
    return nothing
end

# Return the packed Cartesian channel count for one localized nonorthogonal Fourier group.
@inline function _nonorthogonal_group_channels(group::Symbol)
    (group === :nao_dH || group === :nao_dS || group === :nao_r) && return 3
    (group === :nao_ddH || group === :nao_ddS || group === :nao_dr) && return 9
    throw(ArgumentError("unknown localized Fourier source group $group"))
end

# Pure side-effect-free preflight validation for nonorthogonal Mixed-FFT packing before any buffer or cache mutation.
function _validate_mixed_pack_nonorthogonal(
    dest::AbstractMatrix{ComplexF64},
    source::NonorthogonalFourierSource{G, N},
    bins::Vector{Int},
    factors::Vector{ComplexF64},
    scratch::Union{Nothing, AbstractMatrix{ComplexF64}},
) where {G, N}
    channels = _nonorthogonal_group_channels(G)
    model = source.model
    n = model.num_orbitals
    nr = model.num_r_vectors
    (n >= 0 && nr >= 0) || throw(
        DimensionMismatch("nonorthogonal model dimensions must be non-negative: n=$(n), nr=$(nr)"),
    )
    nn = Base.checked_mul(n, n)
    expected_nv = Base.checked_mul(channels, nn)
    lat = model.lattice
    rv = model.r_vectors
    use_scratch = scratch !== nothing
    Base.require_one_based_indexing(dest, bins, factors, lat, rv)
    use_scratch && Base.require_one_based_indexing(scratch)
    nb = size(dest, 1)
    size(dest, 2) == expected_nv || throw(
        DimensionMismatch(
            "nonorthogonal pack dest width $(size(dest, 2)) != expected $(expected_nv)",
        ),
    )
    if use_scratch
        size(scratch) == (expected_nv, nb) || throw(
            DimensionMismatch(
                "nonorthogonal pack scratch size $(size(scratch)) != ($(expected_nv), $(nb))",
            ),
        )
    end
    length(bins) >= nr && length(factors) >= nr || throw(
        DimensionMismatch(
            "nonorthogonal pack R metadata lengths ($(length(bins)), $(length(factors))) < nr=$(nr)",
        ),
    )
    size(lat) == (3, 3) ||
        throw(DimensionMismatch("nonorthogonal lattice size $(size(lat)) != (3, 3)"))
    size(rv, 1) == 3 && size(rv, 2) >= nr || throw(
        DimensionMismatch("nonorthogonal r_vectors size $(size(rv)) incompatible with nr=$(nr)"),
    )
    for cell in 1:nr
        b = bins[cell]
        1 <= b <= nb || throw(BoundsError(dest, (b, 1)))
    end
    use_scratch &&
        Base.mightalias(dest, scratch) &&
        throw(ArgumentError("nonorthogonal pack scratch must not alias dest"))
    (
        Base.mightalias(dest, bins) ||
        Base.mightalias(dest, factors) ||
        Base.mightalias(dest, lat) ||
        Base.mightalias(dest, rv) ||
        (
            use_scratch && (
                Base.mightalias(scratch, bins) ||
                Base.mightalias(scratch, factors) ||
                Base.mightalias(scratch, lat) ||
                Base.mightalias(scratch, rv)
            )
        )
    ) && throw(ArgumentError("nonorthogonal pack scratch/dest must not alias metadata inputs"))
    if G === :nao_dH || G === :nao_ddH
        h_r = model.hamiltonian_r
        Base.require_one_based_indexing(h_r)
        size(h_r) == (n, n, nr) ||
            throw(DimensionMismatch("hamiltonian_r size $(size(h_r)) != ($(n), $(n), $(nr))"))
        (Base.mightalias(dest, h_r) || (use_scratch && Base.mightalias(scratch, h_r))) &&
            throw(ArgumentError("nonorthogonal pack scratch/dest must not alias hamiltonian_r"))
    elseif G === :nao_dS || G === :nao_ddS
        s_r = model.overlap_r
        Base.require_one_based_indexing(s_r)
        size(s_r) == (n, n, nr) ||
            throw(DimensionMismatch("overlap_r size $(size(s_r)) != ($(n), $(n), $(nr))"))
        (Base.mightalias(dest, s_r) || (use_scratch && Base.mightalias(scratch, s_r))) &&
            throw(ArgumentError("nonorthogonal pack scratch/dest must not alias overlap_r"))
    else
        pos_r = model.position_r
        pos_r === nothing &&
            throw(ArgumentError("nonorthogonal position_r is required for group $G"))
        Base.require_one_based_indexing(pos_r)
        size(pos_r) == (n, n, 3, nr) ||
            throw(DimensionMismatch("position_r size $(size(pos_r)) != ($(n), $(n), 3, $(nr))"))
        (Base.mightalias(dest, pos_r) || (use_scratch && Base.mightalias(scratch, pos_r))) &&
            throw(ArgumentError("nonorthogonal pack scratch/dest must not alias position_r"))
        if source.convention != CONVENTION_II
            s_r = model.overlap_r
            Base.require_one_based_indexing(s_r)
            size(s_r) == (n, n, nr) ||
                throw(DimensionMismatch("overlap_r size $(size(s_r)) != ($(n), $(n), $(nr))"))
            (Base.mightalias(dest, s_r) || (use_scratch && Base.mightalias(scratch, s_r))) &&
                throw(ArgumentError("nonorthogonal pack scratch/dest must not alias overlap_r"))
        end
    end
    if source.convention != CONVENTION_II
        centers = model.orbital_centers_cartesian
        centers === nothing &&
            throw(ArgumentError("Convention I requires explicit localized orbital centers"))
        Base.require_one_based_indexing(centers)
        size(centers) == (3, n) ||
            throw(DimensionMismatch("orbital_centers_cartesian size $(size(centers)) != (3, $(n))"))
        (Base.mightalias(dest, centers) || (use_scratch && Base.mightalias(scratch, centers))) &&
            throw(
                ArgumentError(
                    "nonorthogonal pack scratch/dest must not alias orbital_centers_cartesian",
                ),
            )
    end
    return (channels = channels, n = n, nr = nr, nn = nn, expected_nv = expected_nv)
end

# Direct zero-derivative-bank packer for NonorthogonalFourierSource avoiding elementwise div/mod and R_cart recomputation.
function _mixed_pack_nonorthogonal!(
    dest::AbstractMatrix{ComplexF64},
    source::NonorthogonalFourierSource{G, N},
    bins::Vector{Int},
    factors::Vector{ComplexF64},
    scratch::Union{Nothing, AbstractMatrix{ComplexF64}},
) where {G, N}
    meta = _validate_mixed_pack_nonorthogonal(dest, source, bins, factors, scratch)
    model = source.model
    n = meta.n
    nr = meta.nr
    nn = meta.nn
    lat = model.lattice
    rv = model.r_vectors
    use_scratch = scratch !== nothing
    use_scratch && fill!(scratch, COMPLEX_ZERO)

    if source.convention == CONVENTION_II
        if G === :nao_dH || G === :nao_dS
            arr = reshape(G === :nao_dH ? model.hamiltonian_r : model.overlap_r, nn, nr)
            @inbounds for cell in 1:nr
                bin = bins[cell]
                fac = factors[cell]
                ifac = ComplexF64(-imag(fac), real(fac))
                r1 = rv[1, cell];
                r2 = rv[2, cell];
                r3 = rv[3, cell]
                rx = lat[1, 1] * r1 + lat[2, 1] * r2 + lat[3, 1] * r3
                ry = lat[1, 2] * r1 + lat[2, 2] * r2 + lat[3, 2] * r3
                rz = lat[1, 3] * r1 + lat[2, 3] * r2 + lat[3, 3] * r3
                if use_scratch
                    _pack_nonorth_axpy_scratch!(scratch, 0, bin, arr, cell, rx * ifac, nn)
                    _pack_nonorth_axpy_scratch!(scratch, nn, bin, arr, cell, ry * ifac, nn)
                    _pack_nonorth_axpy_scratch!(scratch, 2 * nn, bin, arr, cell, rz * ifac, nn)
                else
                    _pack_nonorth_axpy_dest!(dest, 0, bin, arr, cell, rx * ifac, nn)
                    _pack_nonorth_axpy_dest!(dest, nn, bin, arr, cell, ry * ifac, nn)
                    _pack_nonorth_axpy_dest!(dest, 2 * nn, bin, arr, cell, rz * ifac, nn)
                end
            end
        elseif G === :nao_ddH || G === :nao_ddS
            arr = reshape(G === :nao_ddH ? model.hamiltonian_r : model.overlap_r, nn, nr)
            # Channel layout: ch = (b - 1) * 3 + a (1-based). Accumulate 6 canonical (a <= b) then mirror.
            @inbounds for cell in 1:nr
                bin = bins[cell]
                mfac = -factors[cell]
                r1 = rv[1, cell];
                r2 = rv[2, cell];
                r3 = rv[3, cell]
                rx = lat[1, 1] * r1 + lat[2, 1] * r2 + lat[3, 1] * r3
                ry = lat[1, 2] * r1 + lat[2, 2] * r2 + lat[3, 2] * r3
                rz = lat[1, 3] * r1 + lat[2, 3] * r2 + lat[3, 3] * r3
                w11 = (rx * rx) * mfac
                w12 = (rx * ry) * mfac
                w13 = (rx * rz) * mfac
                w22 = (ry * ry) * mfac
                w23 = (ry * rz) * mfac
                w33 = (rz * rz) * mfac
                if use_scratch
                    _pack_nonorth_axpy_scratch!(scratch, 0, bin, arr, cell, w11, nn)       # (1,1) -> ch 1
                    _pack_nonorth_axpy_scratch!(scratch, 3 * nn, bin, arr, cell, w12, nn)  # (1,2) -> ch 4
                    _pack_nonorth_axpy_scratch!(scratch, 6 * nn, bin, arr, cell, w13, nn)  # (1,3) -> ch 7
                    _pack_nonorth_axpy_scratch!(scratch, 4 * nn, bin, arr, cell, w22, nn)  # (2,2) -> ch 5
                    _pack_nonorth_axpy_scratch!(scratch, 7 * nn, bin, arr, cell, w23, nn)  # (2,3) -> ch 8
                    _pack_nonorth_axpy_scratch!(scratch, 8 * nn, bin, arr, cell, w33, nn)  # (3,3) -> ch 9
                else
                    _pack_nonorth_axpy_dest!(dest, 0, bin, arr, cell, w11, nn)
                    _pack_nonorth_axpy_dest!(dest, nn, bin, arr, cell, w12, nn)
                    _pack_nonorth_axpy_dest!(dest, 2 * nn, bin, arr, cell, w13, nn)
                    _pack_nonorth_axpy_dest!(dest, 3 * nn, bin, arr, cell, w12, nn)
                    _pack_nonorth_axpy_dest!(dest, 4 * nn, bin, arr, cell, w22, nn)
                    _pack_nonorth_axpy_dest!(dest, 5 * nn, bin, arr, cell, w23, nn)
                    _pack_nonorth_axpy_dest!(dest, 6 * nn, bin, arr, cell, w13, nn)
                    _pack_nonorth_axpy_dest!(dest, 7 * nn, bin, arr, cell, w23, nn)
                    _pack_nonorth_axpy_dest!(dest, 8 * nn, bin, arr, cell, w33, nn)
                end
            end
            if use_scratch
                # Mirror canonical (1,2)->(2,1), (1,3)->(3,1), (2,3)->(3,2) in scratch before transpose.
                @views begin
                    scratch[(nn + 1):(2 * nn), :] .= scratch[(3 * nn + 1):(4 * nn), :]
                    scratch[(2 * nn + 1):(3 * nn), :] .= scratch[(6 * nn + 1):(7 * nn), :]
                    scratch[(5 * nn + 1):(6 * nn), :] .= scratch[(7 * nn + 1):(8 * nn), :]
                end
            end
        elseif G === :nao_r
            pos_arr = reshape(model.position_r, nn * 3, nr)
            @inbounds for cell in 1:nr
                bin = bins[cell]
                fac = factors[cell]
                if use_scratch
                    _pack_nonorth_axpy_scratch!(scratch, 0, bin, pos_arr, cell, fac, nn * 3)
                else
                    _pack_nonorth_axpy_dest!(dest, 0, bin, pos_arr, cell, fac, nn * 3)
                end
            end
        elseif G === :nao_dr
            pos_arr = reshape(model.position_r, nn * 3, nr)
            n3 = nn * 3
            @inbounds for cell in 1:nr
                bin = bins[cell]
                fac = factors[cell]
                ifac = ComplexF64(-imag(fac), real(fac))
                r1 = rv[1, cell];
                r2 = rv[2, cell];
                r3 = rv[3, cell]
                rx = lat[1, 1] * r1 + lat[2, 1] * r2 + lat[3, 1] * r3
                ry = lat[1, 2] * r1 + lat[2, 2] * r2 + lat[3, 2] * r3
                rz = lat[1, 3] * r1 + lat[2, 3] * r2 + lat[3, 3] * r3
                if use_scratch
                    _pack_nonorth_axpy_scratch!(scratch, 0, bin, pos_arr, cell, rx * ifac, n3)
                    _pack_nonorth_axpy_scratch!(scratch, n3, bin, pos_arr, cell, ry * ifac, n3)
                    _pack_nonorth_axpy_scratch!(scratch, 2 * n3, bin, pos_arr, cell, rz * ifac, n3)
                else
                    _pack_nonorth_axpy_dest!(dest, 0, bin, pos_arr, cell, rx * ifac, n3)
                    _pack_nonorth_axpy_dest!(dest, n3, bin, pos_arr, cell, ry * ifac, n3)
                    _pack_nonorth_axpy_dest!(dest, 2 * n3, bin, pos_arr, cell, rz * ifac, n3)
                end
            end
        else
            throw(ArgumentError("unknown localized Fourier source group $G"))
        end
    else
        # Convention I: hoist R_cart per cell and ket center per column, scanning row contiguously.
        centers = model.orbital_centers_cartesian
        if G === :nao_dH || G === :nao_dS
            arr3 = G === :nao_dH ? model.hamiltonian_r : model.overlap_r
            @inbounds for cell in 1:nr
                bin = bins[cell]
                fac = factors[cell]
                ifac = ComplexF64(-imag(fac), real(fac))
                r1 = rv[1, cell];
                r2 = rv[2, cell];
                r3 = rv[3, cell]
                rx = lat[1, 1] * r1 + lat[2, 1] * r2 + lat[3, 1] * r3
                ry = lat[1, 2] * r1 + lat[2, 2] * r2 + lat[3, 2] * r3
                rz = lat[1, 3] * r1 + lat[2, 3] * r2 + lat[3, 3] * r3
                for col in 1:n
                    col_off = (col - 1) * n
                    dx_k = rx + centers[1, col]
                    dy_k = ry + centers[2, col]
                    dz_k = rz + centers[3, col]
                    if use_scratch
                        for row in 1:n
                            v = arr3[row, col, cell] * ifac
                            idx = col_off + row
                            scratch[idx, bin] += (dx_k - centers[1, row]) * v
                            scratch[nn + idx, bin] += (dy_k - centers[2, row]) * v
                            scratch[2 * nn + idx, bin] += (dz_k - centers[3, row]) * v
                        end
                    else
                        for row in 1:n
                            v = arr3[row, col, cell] * ifac
                            idx = col_off + row
                            dest[bin, idx] += (dx_k - centers[1, row]) * v
                            dest[bin, nn + idx] += (dy_k - centers[2, row]) * v
                            dest[bin, 2 * nn + idx] += (dz_k - centers[3, row]) * v
                        end
                    end
                end
            end
        elseif G === :nao_ddH || G === :nao_ddS
            arr3 = G === :nao_ddH ? model.hamiltonian_r : model.overlap_r
            @inbounds for cell in 1:nr
                bin = bins[cell]
                mfac = -factors[cell]
                r1 = rv[1, cell];
                r2 = rv[2, cell];
                r3 = rv[3, cell]
                rx = lat[1, 1] * r1 + lat[2, 1] * r2 + lat[3, 1] * r3
                ry = lat[1, 2] * r1 + lat[2, 2] * r2 + lat[3, 2] * r3
                rz = lat[1, 3] * r1 + lat[2, 3] * r2 + lat[3, 3] * r3
                for col in 1:n
                    col_off = (col - 1) * n
                    dx_k = rx + centers[1, col]
                    dy_k = ry + centers[2, col]
                    dz_k = rz + centers[3, col]
                    if use_scratch
                        for row in 1:n
                            v = arr3[row, col, cell] * mfac
                            dx = dx_k - centers[1, row]
                            dy = dy_k - centers[2, row]
                            dz = dz_k - centers[3, row]
                            idx = col_off + row
                            scratch[idx, bin] += (dx * dx) * v
                            scratch[3 * nn + idx, bin] += (dx * dy) * v
                            scratch[6 * nn + idx, bin] += (dx * dz) * v
                            scratch[4 * nn + idx, bin] += (dy * dy) * v
                            scratch[7 * nn + idx, bin] += (dy * dz) * v
                            scratch[8 * nn + idx, bin] += (dz * dz) * v
                        end
                    else
                        for row in 1:n
                            v = arr3[row, col, cell] * mfac
                            dx = dx_k - centers[1, row]
                            dy = dy_k - centers[2, row]
                            dz = dz_k - centers[3, row]
                            v12 = (dx * dy) * v
                            v13 = (dx * dz) * v
                            v23 = (dy * dz) * v
                            idx = col_off + row
                            dest[bin, idx] += (dx * dx) * v
                            dest[bin, nn + idx] += v12
                            dest[bin, 2 * nn + idx] += v13
                            dest[bin, 3 * nn + idx] += v12
                            dest[bin, 4 * nn + idx] += (dy * dy) * v
                            dest[bin, 5 * nn + idx] += v23
                            dest[bin, 6 * nn + idx] += v13
                            dest[bin, 7 * nn + idx] += v23
                            dest[bin, 8 * nn + idx] += (dz * dz) * v
                        end
                    end
                end
            end
            if use_scratch
                @views begin
                    scratch[(nn + 1):(2 * nn), :] .= scratch[(3 * nn + 1):(4 * nn), :]
                    scratch[(2 * nn + 1):(3 * nn), :] .= scratch[(6 * nn + 1):(7 * nn), :]
                    scratch[(5 * nn + 1):(6 * nn), :] .= scratch[(7 * nn + 1):(8 * nn), :]
                end
            end
        elseif G === :nao_r
            pos4 = model.position_r
            ovl3 = model.overlap_r
            @inbounds for cell in 1:nr
                bin = bins[cell]
                fac = factors[cell]
                for a in 1:3
                    a_off = (a - 1) * nn
                    for col in 1:n
                        col_off = a_off + (col - 1) * n
                        if use_scratch
                            for row in 1:n
                                val =
                                    pos4[row, col, a, cell] - centers[a, row] * ovl3[row, col, cell]
                                scratch[col_off + row, bin] += fac * val
                            end
                        else
                            for row in 1:n
                                val =
                                    pos4[row, col, a, cell] - centers[a, row] * ovl3[row, col, cell]
                                dest[bin, col_off + row] += fac * val
                            end
                        end
                    end
                end
            end
        elseif G === :nao_dr
            pos4 = model.position_r
            ovl3 = model.overlap_r
            @inbounds for cell in 1:nr
                bin = bins[cell]
                fac = factors[cell]
                ifac = ComplexF64(-imag(fac), real(fac))
                r1 = rv[1, cell];
                r2 = rv[2, cell];
                r3 = rv[3, cell]
                rx = lat[1, 1] * r1 + lat[2, 1] * r2 + lat[3, 1] * r3
                ry = lat[1, 2] * r1 + lat[2, 2] * r2 + lat[3, 2] * r3
                rz = lat[1, 3] * r1 + lat[2, 3] * r2 + lat[3, 3] * r3
                for col in 1:n
                    col_off = (col - 1) * n
                    dx_k = rx + centers[1, col]
                    dy_k = ry + centers[2, col]
                    dz_k = rz + centers[3, col]
                    for a in 1:3
                        a_off = (a - 1) * nn + col_off
                        if use_scratch
                            for row in 1:n
                                val =
                                    (
                                        pos4[row, col, a, cell] -
                                        centers[a, row] * ovl3[row, col, cell]
                                    ) * ifac
                                idx = a_off + row
                                scratch[idx, bin] += (dx_k - centers[1, row]) * val
                                scratch[3 * nn + idx, bin] += (dy_k - centers[2, row]) * val
                                scratch[6 * nn + idx, bin] += (dz_k - centers[3, row]) * val
                            end
                        else
                            for row in 1:n
                                val =
                                    (
                                        pos4[row, col, a, cell] -
                                        centers[a, row] * ovl3[row, col, cell]
                                    ) * ifac
                                idx = a_off + row
                                dest[bin, idx] += (dx_k - centers[1, row]) * val
                                dest[bin, 3 * nn + idx] += (dy_k - centers[2, row]) * val
                                dest[bin, 6 * nn + idx] += (dz_k - centers[3, row]) * val
                            end
                        end
                    end
                end
            end
        else
            throw(ArgumentError("unknown localized Fourier source group $G"))
        end
    end
    use_scratch && permutedims!(dest, scratch, (2, 1))
    return dest
end
"""Build the localized layout through the public model-aware constructor port."""
MixedFourierLayout(plan::MatrixElementPlan, model::NonorthogonalLocalizedModel) =
    _nonorthogonal_fourier_layout(model, plan)

"""Select localized operator groups for the workspace capability plan."""
_mixed_layout(workspace, model::NonorthogonalLocalizedModel) =
    _nonorthogonal_fourier_layout(model, workspace.plan)

"""Return the native real-space coefficient array or its lazy Cartesian derivative group."""
function _mixed_source(
    workspace::MatrixElementWorkspace,
    model::NonorthogonalLocalizedModel,
    group::Symbol,
)
    group == :H && return model.hamiltonian_r
    group == :S && return model.overlap_r
    group in (:nao_r, :nao_dr) && model.position_r === nothing && return nothing
    group in (:nao_dH, :nao_dS, :nao_ddH, :nao_ddS, :nao_r, :nao_dr) ||
        throw(ArgumentError("unknown localized Fourier source group"))
    dimensions = group in (:nao_dH, :nao_dS, :nao_r) ? 4 : 5
    return NonorthogonalFourierSource{group, dimensions}(
        model,
        workspace.plan.wannier_center_convention,
    )
end

"""Extract native unregularized H/S/r jets; reject off-grid calls before FFT work."""
function _workspace_nonorthogonal_operators(workspace, model, kpoint; full = true)
    provider = _mixed_provider(workspace)
    if provider === nothing
        started = time_ns()
        matrices = _nonorthogonal_direct_operators!(workspace, model, kpoint; full = full)
        _record_direct_fourier!(workspace, (time_ns() - started) * 1e-9)
        return matrices
    end
    provider.model === model || throw(ArgumentError("localized Fourier provider/model mismatch"))
    _validate_nonorthogonal_kpoint(kpoint)
    grid = provider.grid
    c1 = (Float64(kpoint[1]) - grid.origin[1]) * grid.mesh[1]
    c2 = (Float64(kpoint[2]) - grid.origin[2]) * grid.mesh[2]
    c3 = (Float64(kpoint[3]) - grid.origin[3]) * grid.mesh[3]
    l1 = round(Int, c1);
    l2 = round(Int, c2);
    l3 = round(Int, c3)
    max(abs(c1 - l1), abs(c2 - l2), abs(c3 - l3)) <= 1e-9 ||
        throw(ArgumentError("localized FFT/Mixed point is outside its declared uniform grid"))
    begin_mixed_kpoint!(
        workspace,
        kpoint,
        (mod(l1, grid.mesh[1]), mod(l2, grid.mesh[2]), mod(l3, grid.mesh[3])),
    )
    prepare_real_space!(workspace, model)
    scratch = workspace.scratch
    # Clear Direct operator cache before any Mixed write into shared scratch.op_* (including error paths).
    _invalidate_direct_operator_cache!(scratch)
    n = model.num_orbitals
    conv_i = workspace.plan.wannier_center_convention == CONVENTION_I
    if conv_i
        centers = model.orbital_centers_cartesian
        invL = scratch.inv_lattice
        k1 = Float64(kpoint[1]);
        k2 = Float64(kpoint[2]);
        k3 = Float64(kpoint[3])
        kc1 = 2.0 * pi * (invL[1, 1] * k1 + invL[1, 2] * k2 + invL[1, 3] * k3)
        kc2 = 2.0 * pi * (invL[2, 1] * k1 + invL[2, 2] * k2 + invL[2, 3] * k3)
        kc3 = 2.0 * pi * (invL[3, 1] * k1 + invL[3, 2] * k2 + invL[3, 3] * k3)
        phases = scratch.op_center_phases
        @inbounds for j in 1:n
            phases[j] = cis(kc1 * centers[1, j] + kc2 * centers[2, j] + kc3 * centers[3, j])
        end
    end
    function extract!(destination, group)
        _mixed_copy!(destination, workspace, model, group, kpoint) || throw(
            ArgumentError("missing planned localized Fourier group $group; no Direct fallback"),
        )
        if conv_i
            phases = scratch.op_center_phases
            if ndims(destination) == 2
                @inbounds for col in 1:n
                    pc = phases[col]
                    for row in 1:n
                        destination[row, col] *= conj(phases[row]) * pc
                    end
                end
            elseif ndims(destination) == 3
                @inbounds for ch in axes(destination, 3), col in 1:n
                    pc = phases[col]
                    for row in 1:n
                        destination[row, col, ch] *= conj(phases[row]) * pc
                    end
                end
            else
                @inbounds for b in axes(destination, 4), a in axes(destination, 3), col in 1:n
                    pc = phases[col]
                    for row in 1:n
                        destination[row, col, a, b] *= conj(phases[row]) * pc
                    end
                end
            end
        end
        return destination
    end
    h = extract!(scratch.op_h, :H)
    s = extract!(scratch.op_s, :S)
    full || return (hamiltonian = h, overlap = s)
    groups = provider.layout.groups
    :nao_dH in groups || return (hamiltonian = h, overlap = s)
    dh = extract!(scratch.op_dh, :nao_dH)
    ds = extract!(scratch.op_ds, :nao_dS)
    d2h =
        (:nao_ddH in groups && scratch.op_d2h !== nothing) ? extract!(scratch.op_d2h, :nao_ddH) :
        nothing
    d2s =
        (:nao_ddS in groups && scratch.op_d2s !== nothing) ? extract!(scratch.op_d2s, :nao_ddS) :
        nothing
    r = scratch.op_r === nothing ? nothing : extract!(scratch.op_r, :nao_r)
    dr =
        (r !== nothing && :nao_dr in groups && scratch.op_dr !== nothing) ?
        extract!(scratch.op_dr, :nao_dr) : nothing
    return (
        hamiltonian = h,
        overlap = s,
        hamiltonian_derivatives = dh,
        overlap_derivatives = ds,
        hamiltonian_second_derivatives = d2h,
        overlap_second_derivatives = d2s,
        position = r,
        position_derivatives = dr,
    )
end
