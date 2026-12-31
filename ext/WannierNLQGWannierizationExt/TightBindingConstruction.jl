# Return complete noncentered MP residue vectors in deterministic order.
function _mp_residue_vectors(mp_grid::NTuple{3, Int})
    residues =
        [(i, j, k) for i in 0:(mp_grid[1] - 1), j in 0:(mp_grid[2] - 1), k in 0:(mp_grid[3] - 1)]
    return reshape(reduce(hcat, collect(residue) for residue in residues), 3, :)
end

# Canonicalize a CHK/MMN edge to its exact integer MP-grid displacement.
function _tight_binding_mmn_displacement(
    chk::WannierCHK,
    mmn::WannierMMN,
    neighbor::Int,
    kpoint::Int,
)
    target = mmn.neighbors[neighbor, kpoint]
    displacement =
        @view(chk.kpt_red[target, :]) .+ @view(mmn.reciprocal_shifts[:, neighbor, kpoint]) .-
        @view(chk.kpt_red[kpoint, :])
    mesh = Float64[chk.mp_grid...]
    mesh_coordinates = displacement .* mesh
    integer_coordinates = round.(mesh_coordinates)
    maximum(abs, mesh_coordinates - integer_coordinates) <= 1.0e-8 ||
        throw(ArgumentError("MMN neighbour displacement is not an integer MP-grid edge"))
    return integer_coordinates ./ mesh
end

# Derive shell-equal finite-difference weights directly from CHK/MMN geometry.
function _tight_binding_mmn_weights(chk::WannierCHK, mmn::WannierMMN)
    vectors = Matrix{Float64}(undef, mmn.num_neighbors, 3)
    for neighbor in 1:mmn.num_neighbors
        displacement = _tight_binding_mmn_displacement(chk, mmn, neighbor, 1)
        vectors[neighbor, :] .= transpose(chk.recip_lattice) * displacement
    end
    rank(vectors; atol = 1.0e-8) == 3 || throw(
        ArgumentError("MMN neighbour vectors do not form a complete three-dimensional stencil"),
    )
    shell_norms = Float64[]
    shells = Vector{Vector{Int}}()
    for neighbor in axes(vectors, 1)
        length_value = norm(@view vectors[neighbor, :])
        shell = findfirst(value -> abs(value - length_value) <= 1.0e-8, shell_norms)
        if shell === nothing
            push!(shell_norms, length_value)
            push!(shells, [neighbor])
        else
            push!(shells[shell], neighbor)
        end
    end
    target = Matrix{Float64}(I, 3, 3)
    system = Matrix{Float64}(undef, 9, length(shells))
    for shell in eachindex(shells)
        moment = zeros(Float64, 3, 3)
        for neighbor in shells[shell]
            vector = @view vectors[neighbor, :]
            moment .+= vector * vector'
        end
        system[:, shell] .= vec(moment)
    end
    shell_weights = system \ vec(target)
    norm(system * shell_weights - vec(target)) <= 1.0e-10 || throw(
        ArgumentError(
            "MMN neighbour shells do not form a complete three-dimensional finite-difference stencil",
        ),
    )
    weights = zeros(Float64, mmn.num_neighbors)
    for shell in eachindex(shells), neighbor in shells[shell]
        weights[neighbor] = shell_weights[shell]
    end
    return weights
end

# Validate saved weights against every edge, allowing equal-weight direction permutations.
function _tight_binding_saved_stencil_weights(chk::WannierCHK, mmn::WannierMMN, stencil)
    length(stencil.weights) == mmn.num_neighbors ||
        throw(ArgumentError("TB_STENCIL_IDENTITY_MISMATCH: neighbor count differs"))
    all(isfinite, stencil.weights) || throw(ArgumentError("TB_STENCIL_NONFINITE"))
    for kpoint in 1:chk.num_kpts
        matched = falses(mmn.num_neighbors)
        for neighbor in 1:mmn.num_neighbors
            displacement = _tight_binding_mmn_displacement(chk, mmn, neighbor, kpoint)
            vector = transpose(chk.recip_lattice) * displacement
            # MMN orders equal-length directions independently at each k point.
            # The solver uses index weights and each edge's actual displacement.
            reference = findfirst(1:mmn.num_neighbors) do index
                !matched[index] &&
                    stencil.weights[index] == stencil.weights[neighbor] &&
                    maximum(abs, vector - stencil.vectors_cartesian[index, :]) <= 1.0e-10
            end
            reference === nothing && throw(
                ArgumentError("TB_STENCIL_IDENTITY_MISMATCH: neighbor support or weight differs"),
            )
            matched[reference] = true
        end
    end
    return stencil.weights
end

# Inverse-transform one k-last matrix field onto the complete MP residue grid.
function _inverse_mp_fourier(values::Array{ComplexF64, N}, chk::WannierCHK) where {N}
    size(values, N) == chk.num_kpts ||
        throw(ArgumentError("k-last matrix field has incompatible k-point count"))
    r_vectors = _mp_residue_vectors(chk.mp_grid)
    nr = size(r_vectors, 2)
    nk = chk.num_kpts
    output = zeros(ComplexF64, Base.front(size(values))..., nr)
    output_matrix = reshape(output, :, nr)
    input_matrix = reshape(values, :, nk)
    nrows = size(input_matrix, 1)
    kpts = chk.kpt_red
    @inbounds for r_index in 1:nr
        rx = r_vectors[1, r_index]
        ry = r_vectors[2, r_index]
        rz = r_vectors[3, r_index]
        for kpoint in 1:nk
            phase = cis(
                -2.0 * pi * (kpts[kpoint, 1] * rx + kpts[kpoint, 2] * ry + kpts[kpoint, 3] * rz),
            )
            for row in 1:nrows
                output_matrix[row, r_index] += phase * input_matrix[row, kpoint] / nk
            end
        end
    end
    return r_vectors, output
end

# Collect the finite union of pair-dependent nearest supercell images needed by
# the shared center-aware Wigner-Seitz transform.
function _pair_wigner_seitz_support(
    chk::WannierCHK;
    wigner_seitz_tolerance::Float64,
    search_size::Int,
    retain_pair_images::Bool = false,
)
    centers_fractional = chk.wannier_centers_cart * inv(chk.real_lattice)
    digits = ceil(Int, -log10(wigner_seitz_tolerance)) + 1
    images = Set{NTuple{3, Int}}()
    pair_images =
        retain_pair_images ? Dict{Tuple{Int, Int, NTuple{3, Int}}, Vector{NTuple{3, Int}}}() :
        nothing
    residues = chk.num_orbitals > 0 ? _mp_residue_vectors(chk.mp_grid) : nothing
    for left in 1:chk.num_orbitals, right in 1:chk.num_orbitals
        center_shift =
            round.(-centers_fractional[left, :] .+ centers_fractional[right, :]; digits = digits)
        for residue_column in eachcol(something(residues))
            residue = Tuple(residue_column)
            selected_images = nearest_wigner_seitz_images(
                residue,
                center_shift,
                chk.real_lattice,
                chk.mp_grid;
                tolerance = wigner_seitz_tolerance,
                search_size = search_size,
            )
            union!(images, selected_images)
            pair_images === nothing || (pair_images[(left, right, residue)] = selected_images)
        end
    end
    ordered_images = sort!(collect(images))
    isempty(ordered_images) && error("center-aware Wigner-Seitz support is empty")
    r_vectors = reshape(reduce(hcat, collect(image) for image in ordered_images), 3, :)
    return retain_pair_images ? (r_vectors, pair_images) : r_vectors
end

# Reuse the Symmetrization extension's center-aware transform for a q-last
# operator. This keeps the Wannier-center convention and tied-image weights
# identical across SAWF construction and downstream operator workflows.
function _inverse_pair_wigner_seitz_fourier(
    values::Array{ComplexF64, N},
    chk::WannierCHK;
    wigner_seitz_tolerance::Float64,
    search_size::Int,
    audit::Union{Nothing, AbstractDict} = nothing,
    label::AbstractString = "SAWF operator",
    construction_policy::Symbol = :standard,
) where {N}
    transform = _pair_wigner_seitz_inverse_transform(
        chk;
        wigner_seitz_tolerance,
        search_size,
        audit,
        construction_policy,
    )
    return transform(values, label)
end

# Own one geometry plan for one CHK/configuration during this export only.
# The returned transform reads the plan and allocates each operator's output.
function _pair_wigner_seitz_inverse_transform(
    chk::WannierCHK;
    wigner_seitz_tolerance::Float64,
    search_size::Int,
    audit::Union{Nothing, AbstractDict} = nothing,
    construction_policy::Symbol = :standard,
)
    validate_ordinary_construction_policy(construction_policy)
    r_vectors, pair_images = _pair_wigner_seitz_support(
        chk;
        wigner_seitz_tolerance = wigner_seitz_tolerance,
        search_size = search_size,
        retain_pair_images = true,
    )
    plan = WannierNLQG.MatrixElements.wannier_pair_wigner_seitz_plan_from_images(
        chk,
        r_vectors;
        wigner_seitz_tolerance = wigner_seitz_tolerance,
        search_size = search_size,
        precomputed_images = pair_images,
    )
    return function (values, label::AbstractString)
        output = wannier_q_to_pair_wigner_seitz(
            values,
            chk,
            plan;
            support_tolerance = 0.0,
            label = "SAWF operator",
        )
        roundtrip_error = unit_degeneracy_roundtrip_error(values, output, chk, plan)
        isfinite(roundtrip_error) || error("FATAL_INTEGRITY: nonfinite Wigner-Seitz roundtrip")
        audit === nothing || (audit[String(label)] = roundtrip_error)
        return r_vectors, output
    end
end

"""
Build a tight-binding model from a completed SAWF result and its explicit
Hamiltonian authority.

By default the builder reuses the Symmetrization extension's center-aware
minimum-distance Wigner-Seitz transform. `real_space_replica_policy=:mp_grid`
retains the complete noncentered MP residue grid for exact grid diagnostics.
The finite-difference position matrix is projected onto
`A(R) = A(-R)'` after the real-space transform. This is the physical
Hermiticity closure of the position operator, not a space-group projection.
Finite-difference overlaps first receive the Convention-I right-center phase;
the home-cell diagonal is then set to the exact checkpoint centers to serialize
the Convention-II position operator, including nonperiodic axes and without
retaining finite-stencil center drift.
Subsequent real-space symmetry projection remains an explicit downstream step.
"""
function build_wannier_tight_binding_model(
    result::WannierizationResult,
    band_hamiltonian::AuthoritativeBandHamiltonian,
    mmn::WannierMMN;
    real_space_replica_policy::Symbol = :minimum_distance,
    wigner_seitz_tolerance::Float64 = 1.0e-5,
    wigner_seitz_search_size::Int = 3,
    construction_diagnostics::Union{Nothing, AbstractDict} = nothing,
    construction_policy::Symbol = :standard,
    precomputed_links::Union{Nothing, Array{ComplexF64, 4}} = nothing,
)
    validate_ordinary_construction_policy(construction_policy)
    result.wannier_chk === nothing &&
        throw(ArgumentError("tight-binding construction requires a result with WannierCHK data"))
    result.status != IN_PROGRESS_CHECKPOINT ||
        throw(ArgumentError("tight-binding construction rejects an in-progress checkpoint"))
    result.restart_state !== nothing ||
        throw(ArgumentError("tight-binding construction requires a finite accepted restart state"))
    real_space_replica_policy in (:mp_grid, :minimum_distance) ||
        throw(ArgumentError("real_space_replica_policy must be :mp_grid or :minimum_distance"))
    wigner_seitz_tolerance > 0.0 || throw(ArgumentError("wigner_seitz_tolerance must be positive"))
    wigner_seitz_search_size > 0 ||
        throw(ArgumentError("wigner_seitz_search_size must be positive"))
    chk = result.wannier_chk
    size(band_hamiltonian.matrices_ev) == (chk.num_bands, chk.num_bands, chk.num_kpts) || throw(
        ArgumentError("authoritative Hamiltonian dimensions do not match the SAWF checkpoint"),
    )
    band_hamiltonian.qualified ||
        throw(ArgumentError("authoritative Hamiltonian is not qualified for TB construction"))
    mmn.num_bands == chk.num_bands && mmn.num_kpts == chk.num_kpts ||
        throw(ArgumentError("MMN dimensions do not match the SAWF checkpoint"))
    nb, nw, nk = chk.num_bands, chk.num_orbitals, chk.num_kpts
    hamiltonian_q = Array{ComplexF64, 3}(undef, nw, nw, nk)
    temp_wb = Matrix{ComplexF64}(undef, nw, nb)
    for kpoint in 1:nk
        gauge = @view chk.v_matrix[:, :, kpoint]
        mul!(temp_wb, gauge', @view(band_hamiltonian.matrices_ev[:, :, kpoint]))
        mul!(@view(hamiltonian_q[:, :, kpoint]), temp_wb, gauge)
    end
    weights = if result.restart_state === nothing
        _tight_binding_mmn_weights(chk, mmn)
    else
        _tight_binding_saved_stencil_weights(chk, mmn, result.restart_state.stencil)
    end
    use_precomputed =
        precomputed_links !== nothing && size(precomputed_links) == (nw, nw, mmn.num_neighbors, nk)
    position_q = zeros(ComplexF64, nw, nw, 3, nk)
    overlap = Matrix{ComplexF64}(undef, nw, nw)
    center_phases = Vector{ComplexF64}(undef, nw)
    for kpoint in 1:nk
        v_source = @view chk.v_matrix[:, :, kpoint]
        for neighbor in 1:mmn.num_neighbors
            if use_precomputed
                copyto!(overlap, @view(precomputed_links[:, :, neighbor, kpoint]))
            else
                target = mmn.neighbors[neighbor, kpoint]
                mul!(temp_wb, v_source', @view(mmn.data[:, :, neighbor, kpoint]))
                mul!(overlap, temp_wb, @view(chk.v_matrix[:, :, target]))
            end
            displacement = _tight_binding_mmn_displacement(chk, mmn, neighbor, kpoint)
            b_cartesian = transpose(chk.recip_lattice) * displacement
            bx, by, bz = b_cartesian[1], b_cartesian[2], b_cartesian[3]
            @inbounds for w in 1:nw
                center_phases[w] = cis(
                    chk.wannier_centers_cart[w, 1] * bx +
                    chk.wannier_centers_cart[w, 2] * by +
                    chk.wannier_centers_cart[w, 3] * bz,
                )
            end
            @inbounds for col in 1:nw
                cp = center_phases[col]
                for row in 1:nw
                    overlap[row, col] *= cp
                end
            end
            w_n = weights[neighbor]
            for direction in 1:3
                prefactor = ComplexF64(0.0, w_n * b_cartesian[direction])
                @inbounds for col in 1:nw, row in 1:nw
                    position_q[row, col, direction, kpoint] += prefactor * overlap[row, col]
                end
            end
        end
    end
    transform_audit = Dict{String, Float64}()
    transform = if real_space_replica_policy == :mp_grid
        (values, _label) -> _inverse_mp_fourier(values, chk)
    else
        _pair_wigner_seitz_inverse_transform(
            chk;
            wigner_seitz_tolerance = wigner_seitz_tolerance,
            search_size = wigner_seitz_search_size,
            audit = transform_audit,
            construction_policy,
        )
    end
    r_vectors, hamiltonian_r = transform(hamiltonian_q, "hamiltonian")
    position_r_vectors, position_r = transform(position_q, "position")
    r_vectors == position_r_vectors || error("internal Fourier support mismatch")
    if real_space_replica_policy == :minimum_distance
        position_r = hermitianize_real_space_pairs(position_r, r_vectors)
    end
    home_index = only(findall(index -> all(iszero, @view(r_vectors[:, index])), axes(r_vectors, 2)))
    for wannier in 1:chk.num_orbitals, direction in 1:3
        position_r[wannier, wannier, direction, home_index] =
            chk.wannier_centers_cart[wannier, direction]
    end
    if construction_diagnostics !== nothing
        construction_diagnostics["real_space_replica_policy"] = String(real_space_replica_policy)
        construction_diagnostics["fourier_roundtrip_gate_tolerance"] = 1.0e-10
        construction_diagnostics["hamiltonian_fourier_roundtrip_residual"] =
            get(transform_audit, "hamiltonian", NaN)
        construction_diagnostics["position_fourier_roundtrip_residual"] =
            get(transform_audit, "position", NaN)
        construction_diagnostics["authoritative_hamiltonian"] = band_hamiltonian.authority
        construction_diagnostics["authoritative_band_hamiltonian_algorithm_version"] =
            band_hamiltonian.algorithm_version
    end
    return TightBindingModel(
        chk.real_lattice,
        chk.num_orbitals,
        size(r_vectors, 2),
        ones(Int, size(r_vectors, 2)),
        r_vectors,
        hamiltonian_r,
        position_r,
    )
end

"""Build a native-EIG tight-binding model through the authoritative-Hamiltonian path."""
function build_wannier_tight_binding_model(
    result::WannierizationResult,
    eig::WannierEIG,
    mmn::WannierMMN;
    kwargs...,
)
    native = _native_authoritative_band_hamiltonian(eig)
    return build_wannier_tight_binding_model(result, native, mmn; kwargs...)
end
