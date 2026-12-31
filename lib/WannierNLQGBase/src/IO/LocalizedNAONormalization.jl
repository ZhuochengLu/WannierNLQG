# Unified pure-stdlib nonorthogonal NAO normalization layer shared by sparse-CSR and binary .scfout readers.
# Handles explicit provenance unit conversions, real spherical harmonic orbital-order transforms,
# R/-R partner closure, affine position translation defect measurement, and spin/SOC contract assembly.

const LOCALIZED_UNIT_CONVENTIONS = Dict{Symbol, NamedTuple}(
    :legacy_openmx => (
        energy_unit = :hartree,
        length_unit = :bohr,
        energy_to_ev = 27.211399,
        length_to_angstrom = 0.529177249,
        description = "Historical Hartree/Bohr conversion constants (27.211399 eV/Hartree, 0.529177249 Angstrom/Bohr).",
    ),
    :abacus_native => (
        energy_unit = :rydberg,
        length_unit = :bohr,
        energy_to_ev = 13.605698,
        length_to_angstrom = 0.5291770,
        description = "Native sparse-CSR Rydberg/Bohr constants (13.605698 eV/Ry, 0.5291770 Angstrom/Bohr).",
    ),
    :codata_2018_ry_bohr => (
        energy_unit = :rydberg,
        length_unit = :bohr,
        energy_to_ev = 13.605693122994,
        length_to_angstrom = 0.529177210903,
        description = "CODATA 2018 constants (13.605693122994 eV/Ry, 0.529177210903 Angstrom/Bohr).",
    ),
    :codata_2018_ha_bohr => (
        energy_unit = :hartree,
        length_unit = :bohr,
        energy_to_ev = 27.211386245988,
        length_to_angstrom = 0.529177210903,
        description = "CODATA 2018 constants (27.211386245988 eV/Hartree, 0.529177210903 Angstrom/Bohr).",
    ),
    :ev_angstrom => (
        energy_unit = :ev,
        length_unit = :angstrom,
        energy_to_ev = 1.0,
        length_to_angstrom = 1.0,
        description = "Direct eV and Angstrom units.",
    ),
)

"""Return explicit provenance unit-conversion factors for a declared localized NAO unit convention."""
function localized_unit_factors(convention::Symbol)
    haskey(LOCALIZED_UNIT_CONVENTIONS, convention) || throw(
        ArgumentError(
            "unsupported localized unit convention $(repr(convention)); supported: " *
            join(string.(sort!(collect(keys(LOCALIZED_UNIT_CONVENTIONS)))), ", "),
        ),
    )
    return LOCALIZED_UNIT_CONVENTIONS[convention]
end

"""
Canonical WannierNLQG positive-leading real spherical harmonic labels for angular momentum `l`.

Matches `WannierProjectionRepresentations.ORBITAL_LABELS` (`m = 0, +1, -1, +2, -2, ...`):
- `l = 0`: `("s",)`
- `l = 1`: `("pz", "px", "py")`
- `l = 2`: `("dz2", "dxz", "dyz", "dx2-y2", "dxy")`
- `l = 3`: `("fz3", "fxz2", "fyz2", "fzx2-zy2", "fxyz", "fx3-3xy2", "f3yx2-y3")`
"""
function canonical_real_spherical_harmonic_labels(l::Int)
    l >= 0 || throw(ArgumentError("angular momentum l must be nonnegative; got $(l)"))
    l == 0 && return ("s",)
    l == 1 && return ("pz", "px", "py")
    l == 2 && return ("dz2", "dxz", "dyz", "dx2-y2", "dxy")
    l == 3 && return ("fz3", "fxz2", "fyz2", "fzx2-zy2", "fxyz", "fx3-3xy2", "f3yx2-y3")
    labels = String["l$(l)_m0"]
    for m in 1:l
        push!(labels, "l$(l)_m+$(m)")
        push!(labels, "l$(l)_m-$(m)")
    end
    return Tuple(labels)
end

"""
Return `(permutation, signs)` mapping one angular-momentum shell `l` from a declared
upstream real spherical harmonic basis into WannierNLQG's canonical positive-leading
real spherical harmonic basis (`m = 0, +1, -1, +2, -2, ...`).

For `:abacus_real_sh`, the real spherical harmonic `m` sequence is
`[0, +1, -1, +2, -2, ...]` with Condon-Shortley phase `(-1)^|m|` on odd `|m|`
(`l=0: [+1]`, `l=1: [+1, -1, -1]`, `l=2: [+1, -1, -1, +1, +1]`,
`l=3: [+1, -1, -1, +1, +1, -1, -1]`).
"""
function real_spherical_harmonic_shell_transform(source_convention::Symbol, l::Int)
    l >= 0 || throw(ArgumentError("angular momentum l must be nonnegative; got $(l)"))
    count = 2 * l + 1
    if source_convention == :canonical_real_sh
        return collect(1:count), fill(1.0, count)
    elseif source_convention == :abacus_real_sh
        perm = collect(1:count)
        signs = Vector{Float64}(undef, count)
        signs[1] = 1.0 # m = 0
        for m in 1:l
            sgn = isodd(m) ? -1.0 : 1.0
            signs[2 * m] = sgn     # m = +m
            signs[2 * m + 1] = sgn # m = -m
        end
        return perm, signs
    end
    throw(
        ArgumentError(
            "unsupported real spherical harmonic source convention: $(source_convention)",
        ),
    )
end

"""
Build full-basis `(permutation, signs)` from per-atom angular-momentum shell specifications
`atom_shell_ls::AbstractVector{<:AbstractVector{Int}}` (e.g. `[[0, 0, 1, 1, 2], ...]`),
expanding cleanly across `:scalar`, `:blocked`, or `:interleaved` spin orderings.
"""
function build_localized_orbital_transform(
    source_convention::Symbol,
    atom_shell_ls::AbstractVector{<:AbstractVector{Int}};
    spin_ordering::Symbol = :scalar,
)
    spin_ordering in (:scalar, :blocked, :interleaved) ||
        throw(ArgumentError("unsupported spin_ordering: $(spin_ordering)"))
    spatial_perm = Int[]
    spatial_signs = Float64[]
    offset = 0
    for shell_ls in atom_shell_ls
        for l in shell_ls
            p, s = real_spherical_harmonic_shell_transform(source_convention, l)
            append!(spatial_perm, offset .+ p)
            append!(spatial_signs, s)
            offset += length(p)
        end
    end
    n_spatial = offset
    if spin_ordering == :scalar
        return spatial_perm, spatial_signs
    elseif spin_ordering == :blocked
        return vcat(spatial_perm, spatial_perm .+ n_spatial), vcat(spatial_signs, spatial_signs)
    else
        # :interleaved -> (orb_1 up, orb_1 down, orb_2 up, orb_2 down, ...)
        perm = Vector{Int}(undef, 2 * n_spatial)
        signs = Vector{Float64}(undef, 2 * n_spatial)
        @inbounds for i in 1:n_spatial
            p = spatial_perm[i]
            s = spatial_signs[i]
            perm[2 * i - 1] = 2 * p - 1
            perm[2 * i] = 2 * p
            signs[2 * i - 1] = s
            signs[2 * i] = s
        end
        return perm, signs
    end
end

# Validate that (perm, signs) is a genuine orthogonal signed permutation of size n.
function _validate_signed_permutation(
    perm::AbstractVector{<:Integer},
    signs::AbstractVector{<:Real},
    n::Int,
)
    length(perm) == n && length(signs) == n ||
        throw(DimensionMismatch("orbital transform length must match operator dimension $(n)"))
    isperm(perm) ||
        throw(ArgumentError("orbital transform permutation must be a valid bijection on 1:$(n)"))
    all(s -> s == 1.0 || s == -1.0, signs) ||
        throw(ArgumentError("orbital transform signs must each be strictly +1.0 or -1.0"))
    return nothing
end

# Apply an orthogonal signed permutation X' = P X P^T to a 3D (N, N, NR) operator block array.
function _apply_signed_permutation_3d(
    A::AbstractArray{T, 3},
    perm::AbstractVector{<:Integer},
    signs::AbstractVector{<:Real},
) where {T <: Number}
    Base.require_one_based_indexing(A, perm, signs)
    n, m, nr = size(A)
    n == m || throw(DimensionMismatch("operator matrix must be square; got ($(n), $(m))"))
    _validate_signed_permutation(perm, signs, n)
    is_identity = all(i -> perm[i] == i && signs[i] == 1.0, 1:n)
    is_identity && return A
    out = Array{T, 3}(undef, n, n, nr)
    @inbounds for k in 1:nr, j in 1:n
        pj = Int(perm[j])
        sj = Float64(signs[j])
        for i in 1:n
            out[i, j, k] = (Float64(signs[i]) * sj) * A[Int(perm[i]), pj, k]
        end
    end
    return out
end

# Apply an orthogonal signed permutation X' = P X P^T to a 4D (N, N, 3, NR) position array.
function _apply_signed_permutation_4d(
    A::AbstractArray{T, 4},
    perm::AbstractVector{<:Integer},
    signs::AbstractVector{<:Real},
) where {T <: Number}
    Base.require_one_based_indexing(A, perm, signs)
    n, m, naxes, nr = size(A)
    n == m || throw(DimensionMismatch("position matrix must be square; got ($(n), $(m))"))
    _validate_signed_permutation(perm, signs, n)
    is_identity = all(i -> perm[i] == i && signs[i] == 1.0, 1:n)
    is_identity && return A
    out = Array{T, 4}(undef, n, n, naxes, nr)
    @inbounds for k in 1:nr, ax in 1:naxes, j in 1:n
        pj = Int(perm[j])
        sj = Float64(signs[j])
        for i in 1:n
            out[i, j, ax, k] = (Float64(signs[i]) * sj) * A[Int(perm[i]), pj, ax, k]
        end
    end
    return out
end

# Permute (3, N) Cartesian orbital centers consistently with `perm`.
function _apply_orbital_center_permutation(
    centers::Union{Nothing, AbstractMatrix{Float64}},
    perm::AbstractVector{<:Integer},
)
    centers === nothing && return nothing
    Base.require_one_based_indexing(centers, perm)
    size(centers, 2) == length(perm) ||
        throw(DimensionMismatch("orbital transform length must match centers count"))
    isperm(perm) || throw(
        ArgumentError(
            "orbital transform permutation must be a valid bijection on 1:$(length(perm))",
        ),
    )
    all(i -> perm[i] == i, eachindex(perm)) && return Matrix{Float64}(centers)
    return Matrix{Float64}(centers[:, perm])
end

# Validate R-vector uniqueness, home-cell presence, and R/-R partner closure; return lookup table.
function _localized_validate_r_partners(r_vectors::Matrix{Int}; label::AbstractString = "localized")
    size(r_vectors, 1) == 3 || throw(DimensionMismatch("$(label) R vectors must have 3 rows"))
    nr = size(r_vectors, 2)
    nr > 0 || throw(ArgumentError("$(label) input has no active R vectors"))
    partners = Dict{NTuple{3, Int}, Int}()
    sizehint!(partners, nr)
    for i in 1:nr
        key = (r_vectors[1, i], r_vectors[2, i], r_vectors[3, i])
        haskey(partners, key) && throw(ArgumentError("duplicate $(label) R vector $(key)"))
        partners[key] = i
    end
    haskey(partners, (0, 0, 0)) ||
        throw(ArgumentError("$(label) input is missing home cell (0,0,0)"))
    for key in keys(partners)
        neg = (-key[1], -key[2], -key[3])
        haskey(partners, neg) ||
            throw(ArgumentError("$(label) active cell $(key) has no negative partner $(neg)"))
    end
    return partners
end

# Measure raw affine position translation defect max_{R,axis} |r_R - r_-R' - (lattice' * R)_axis S_R| in Angstrom.
function _localized_raw_position_defect_angstrom(
    lattice_angstrom::Matrix{Float64},
    r_vectors::Matrix{Int},
    overlap_r::AbstractArray{<:Number, 3},
    position_r_angstrom::AbstractArray{<:Number, 4},
    cell_partners::Dict{NTuple{3, Int}, Int},
)
    nr = size(r_vectors, 2)
    lattice_cols = transpose(lattice_angstrom)
    defect = 0.0
    for i in 1:nr
        r = r_vectors[:, i]
        partner = cell_partners[(-r[1], -r[2], -r[3])]
        displacement = lattice_cols * r
        for axis in 1:3
            residual =
                position_r_angstrom[:, :, axis, i] - position_r_angstrom[:, :, axis, partner]' -
                displacement[axis] * overlap_r[:, :, i]
            defect = max(defect, maximum(abs, residual))
        end
    end
    return defect
end

"""
Assemble a validated `NonorthogonalLocalizedInput` through the unified NAO normalization pipeline.

Callers pass row-stored `lattice_angstrom`, integer `(3, NR)` `r_vectors`, `hamiltonian_ev`,
dimensionless `overlap_r`, optional `position_angstrom` (or `nothing`), and explicit spin/SOC
and provenance metadata. When `orbital_transform !== nothing`, the orthogonal signed permutation
`(perm, signs)` is applied uniformly to `H`, `S`, `r`, and `orbital_centers_cartesian` before
partner-defect auditing and model construction.
"""
function normalize_localized_nao_input(;
    lattice_angstrom::Matrix{Float64},
    r_vectors::Matrix{Int},
    hamiltonian_ev::AbstractArray{<:Number, 3},
    overlap_r::AbstractArray{<:Number, 3},
    position_angstrom::Union{Nothing, AbstractArray{<:Number, 4}},
    operator_scope::Symbol = position_angstrom === nothing ? :hamiltonian_overlap :
                             :hamiltonian_overlap_position,
    orbital_centers_cartesian::Union{Nothing, AbstractMatrix{Float64}} = nothing,
    orbital_transform::Union{Nothing, Tuple{AbstractVector{<:Integer}, AbstractVector{<:Real}}} = nothing,
    spin_representation::Symbol = :spinless,
    magnetic_state::Symbol = :nonmagnetic,
    spin_orbit_coupling::Bool = false,
    spin_ordering::Symbol = spin_representation == :spinless ? :scalar : :blocked,
    metric_relative_floor::Real = 1e-10,
    representation_tolerance::Real = 1e-8,
    hamiltonian_representation_tolerance_ev::Real = representation_tolerance,
    overlap_representation_tolerance::Real = representation_tolerance,
    position_translation_tolerance_angstrom::Real = representation_tolerance,
    wannier_center_convention::AbstractString = "Convention_II",
    retain_raw::Bool = true,
    source_file::AbstractString = "",
    provenance_builder = nothing,
    label::AbstractString = "localized",
)
    Base.require_one_based_indexing(lattice_angstrom, r_vectors, hamiltonian_ev, overlap_r)
    position_angstrom === nothing || Base.require_one_based_indexing(position_angstrom)
    orbital_centers_cartesian === nothing ||
        Base.require_one_based_indexing(orbital_centers_cartesian)
    operator_scope in (:hamiltonian_overlap, :hamiltonian_overlap_position) ||
        throw(ArgumentError("unsupported imported operator scope"))
    if operator_scope == :hamiltonian_overlap_position && position_angstrom === nothing
        throw(
            ArgumentError(
                "$(label) operator_scope=:hamiltonian_overlap_position requires a position operator; pass operator_scope=:hamiltonian_overlap for H/S-only input",
            ),
        )
    end
    partners = _localized_validate_r_partners(r_vectors; label = label)
    h_use = hamiltonian_ev
    s_use = overlap_r
    r_use = position_angstrom
    centers_use = orbital_centers_cartesian
    if orbital_transform !== nothing
        perm, signs = orbital_transform
        _validate_signed_permutation(perm, signs, size(h_use, 1))
        h_use = _apply_signed_permutation_3d(h_use, perm, signs)
        s_use = _apply_signed_permutation_3d(s_use, perm, signs)
        r_use = r_use === nothing ? nothing : _apply_signed_permutation_4d(r_use, perm, signs)
        centers_use = _apply_orbital_center_permutation(centers_use, perm)
    end
    raw_position_defect =
        r_use === nothing ? nothing :
        _localized_raw_position_defect_angstrom(lattice_angstrom, r_vectors, s_use, r_use, partners)
    admitted_position = operator_scope == :hamiltonian_overlap_position ? r_use : nothing
    model = NonorthogonalLocalizedModel(
        lattice = lattice_angstrom,
        r_vectors = r_vectors,
        hamiltonian_r = h_use,
        overlap_r = s_use,
        position_r = admitted_position,
        metric_relative_floor = metric_relative_floor,
        representation_tolerance = representation_tolerance,
        hamiltonian_representation_tolerance_ev = hamiltonian_representation_tolerance_ev,
        overlap_representation_tolerance = overlap_representation_tolerance,
        position_translation_tolerance_angstrom = position_translation_tolerance_angstrom,
        spin_representation = spin_representation,
        magnetic_state = magnetic_state,
        spin_orbit_coupling = spin_orbit_coupling,
        spin_ordering = spin_ordering,
        orbital_centers_cartesian = centers_use,
        retain_raw = retain_raw,
    )
    provenance =
        provenance_builder === nothing ? NamedTuple() :
        provenance_builder(model, raw_position_defect)
    return NonorthogonalLocalizedInput(
        model;
        copy_data = false,
        parameters = provenance,
        source_file = source_file,
        wannier_center_convention = wannier_center_convention,
    )
end
