# Bind a stable backend identity while preserving every sewing-array element.
function _representation_with_sewing_backend(
    representation::BandRepresentation,
    backend::AbstractBandSewingBackend,
)
    conventions = Dict{String, String}(representation.conventions)
    conventions["sewing_backend"] = band_sewing_backend_key(backend)
    backend isa CoefficientMappingSewing &&
        (conventions["sewing_metric"] = "pseudo_coefficient_linear_map")
    return BandRepresentation(
        "1.5",
        representation.source_code,
        representation.spinor,
        representation.real_lattice,
        representation.reciprocal_lattice,
        representation.mp_grid,
        representation.kpoints_fractional,
        representation.energies_ev,
        representation.operations,
        representation.kpoint_map,
        representation.reciprocal_shifts,
        representation.sewing_matrices,
        representation.band_block_labels,
        representation.irreducible_indices,
        representation.full_to_irreducible,
        representation.full_to_operation;
        conventions,
        input_sha256 = representation.input_sha256,
        input_definitions = representation.input_definitions,
    )
end

# Dispatch the expert backend without changing the legacy numerical path.
function _build_band_representation(
    native::NativeWavefunctionData,
    energies_ev::Matrix{Float64},
    operations::Vector{SymmetryOperation},
    degeneracy_tolerance_ev::Float64;
    symmetry_inventory = nothing,
    plane_wave_convention::Symbol = :canonical,
    diagnostic_outer_masks = nothing,
    diagnostic_frozen_masks = nothing,
    source::Union{Nothing, AbstractWavefunctionSource} = nothing,
    sewing_backend::AbstractBandSewingBackend = CoefficientMappingSewing(),
    strict_metric = nothing,
    return_diagnostics::Bool = false,
    construction_policy::Symbol = :standard,
)
    validate_ordinary_construction_policy(construction_policy)
    built = if sewing_backend isa CoefficientMappingSewing
        legacy = build_canonical_band_representation(
            native,
            energies_ev,
            operations,
            degeneracy_tolerance_ev;
            symmetry_inventory,
            plane_wave_convention,
            diagnostic_outer_masks,
            diagnostic_frozen_masks,
        )
        (
            representation = _representation_with_sewing_backend(
                legacy.representation,
                sewing_backend,
            ),
            construction_diagnostics = legacy.construction_diagnostics,
        )
    else
        source === nothing && throw(
            ArgumentError("PAW_SEWING_SOURCE_REQUIRED: strict sewing requires its native source"),
        )
        build_augmentation_aware_band_representation(
            source,
            native,
            energies_ev,
            operations,
            degeneracy_tolerance_ev,
            sewing_backend;
            symmetry_inventory,
            plane_wave_convention,
            diagnostic_outer_masks,
            diagnostic_frozen_masks,
            strict_metric,
            enforce_thresholds = false,
        )
    end
    return return_diagnostics ? built : built.representation
end

# Require an explicit physical-overlap capability before a native QE operation uses inner products.
function _require_native_physical_overlap(native::NativeWavefunctionData, operation::Symbol)
    native.source_code == :qe || return nothing
    available = get(native.source_metadata, "physical_overlap_available", "false")
    metric_kind = get(native.source_metadata, "qe_metric_kind", "unknown")
    available == "true" || throw(
        ArgumentError(
            "QE_AUGMENTATION_METRIC_REQUIRED: operation=$(operation) requires the physical " *
            "QE overlap metric, but the native source has no beta/Q augmentation backend " *
            "(qe_metric_kind=$(metric_kind))",
        ),
    )
    return nothing
end

# Generate physical AMN projections from native plane waves and the ordered projection basis.
function _generate_amn(
    native::NativeWavefunctionData,
    basis::WannierProjectionBasis;
    normalize_trials::Bool = false,
)
    _require_native_physical_overlap(native, :generate_wannier_amn)
    nb = size(first(native.kpoints).coefficients, 1)
    nk = length(native.kpoints)
    amn = zeros(ComplexF64, nb, basis.num_wannier, nk)
    spin_components = native.spinor ? 2 : 1
    volume_normalization = inv(sqrt(abs(det(native.structure.lattice))))
    function point_amn(kpoint_index, point)
        block_amn = zeros(ComplexF64, nb, basis.num_wannier)
        band_norms = [norm(@view point.coefficients[band, :, :]) for band in 1:nb]
        all(>(1.0e-14), band_norms) ||
            throw(ArgumentError("native wavefunction contains a zero-norm band"))
        trial_matrices = [
            zeros(ComplexF64, size(point.g_vectors, 1), basis.num_wannier) for
            _ in 1:spin_components
        ]
        for block in basis.blocks, center in axes(block.positions_fractional, 2)
            local_dimension = div(size(block.indices, 1), spin_components)
            for g_index in axes(point.g_vectors, 1)
                q_fractional = point.k_fractional .+ @view(point.g_vectors[g_index, :])
                q_cartesian = transpose(native.reciprocal_lattice) * q_fractional
                local_q = @view(block.local_bases[:, :, center]) * q_cartesian
                orbital_values = projection_orbital_values(
                    block,
                    local_q;
                    radial_transform = basis.radial_transform,
                )
                length(orbital_values) == local_dimension ||
                    throw(ArgumentError("projection orbital dimension is inconsistent"))
                phase =
                    cis(-2.0 * pi * dot(q_fractional, @view(block.positions_fractional[:, center])))
                for local_index in axes(block.indices, 1)
                    spin = spin_components == 1 ? 1 : mod(local_index - 1, 2) + 1
                    orbital = spin_components == 1 ? local_index : div(local_index - 1, 2) + 1
                    wannier = block.indices[local_index, center]
                    trial = volume_normalization * phase * orbital_values[orbital]
                    trial_matrices[spin][g_index, wannier] += trial
                end
            end
        end
        if normalize_trials
            for wannier in 1:basis.num_wannier
                trial_norm_sq = sum(
                    spin -> sum(abs2, @view(trial_matrices[spin][:, wannier])),
                    1:spin_components,
                )
                isfinite(trial_norm_sq) && trial_norm_sq > 1.0e-24 || throw(
                    ArgumentError(
                        "native AMN trial orbital $(wannier) has non-positive norm $(trial_norm_sq) at k-point $(kpoint_index)",
                    ),
                )
                inv_norm = inv(sqrt(trial_norm_sq))
                for spin in 1:spin_components
                    trial_matrices[spin][:, wannier] .*= inv_norm
                end
            end
        end
        for spin in 1:spin_components
            normalized_conjugate = Matrix{ComplexF64}(undef, nb, size(point.g_vectors, 1))
            @inbounds for band in 1:nb, g_index in axes(point.g_vectors, 1)
                normalized_conjugate[band, g_index] =
                    conj(point.coefficients[band, g_index, spin]) / band_norms[band]
            end
            block_amn .+= normalized_conjugate * trial_matrices[spin]
        end
        for wannier in 1:basis.num_wannier
            norm_value = norm(@view block_amn[:, wannier])
            norm_value > 1.0e-14 || throw(
                ArgumentError(
                    "native AMN projection $(wannier) vanished at k-point $(kpoint_index)",
                ),
            )
        end
        all(isfinite, block_amn) ||
            throw(ArgumentError("FATAL_INTEGRITY: nonfinite native AMN block"))
        return block_amn
    end
    # Do not reuse a persisted numerical block whose implementation provenance is
    # only a retired digest. The actual basis and point inputs remain recorded.
    contract = "ordinary-native-amn-input/3:" * projection_basis_definition(basis)
    foreach_preparation_block(
        point_amn,
        k -> native.kpoints[k],
        (k, values) -> (amn[:, :, k] .= values),
        nk;
        contract,
        label = "native-amn",
        reuse_completed_blocks = false,
        input_values = point -> (
            coefficients = point.coefficients,
            g_vectors = point.g_vectors,
            k_fractional = point.k_fractional,
            reciprocal_lattice = native.reciprocal_lattice,
            real_lattice = native.structure.lattice,
            spinor = native.spinor,
        ),
    )
    return amn
end

# Preserve the internal array boundary while delegating format ownership to IO.
_read_wannier_amn(filename::AbstractString) = read_wannier_amn_file(filename).data

# Persist an audit-only AMN provenance companion without entering the solver path.
function _write_amn_provenance_hdf5(
    filename::AbstractString,
    amn::WannierAMN,
    basis::WannierProjectionBasis,
    native::NativeWavefunctionData,
)
    HDF5.enable_complex_support()
    return atomic_hdf5_write(filename) do temporary
        HDF5.h5open(temporary, "w") do handle
            attributes = HDF5.attributes(handle)
            attributes["schema"] = "WannierNLQG.amn_provenance"
            attributes["schema_version"] = "2.0"
            attributes["content_authentication"] = "NOT_PERFORMED"
            attributes["source_code"] = String(native.source_code)
            attributes["spinor"] = basis.spinor
            attributes["num_bands"] = amn.num_bands
            attributes["num_kpoints"] = amn.num_kpts
            attributes["num_wannier"] = amn.num_wannier
            attributes["coordinate_convention"] = "fractional column centers; Cartesian row local bases"
            attributes["spin_convention"] =
                basis.spinor ? "interlaced orbital-up/orbital-down" : "scalar"
            radial_contract = projection_radial_transform_contract(basis.radial_transform)
            radial_group = HDF5.create_group(handle, "radial_transform")
            radial_attributes = HDF5.attributes(radial_group)
            for (key, value) in pairs(radial_contract)
                radial_attributes[String(key)] = value isa Symbol ? String(value) : value
            end
            expansion = HDF5.create_group(handle, "projection_expansion")
            for (block_index, block) in enumerate(basis.blocks)
                group = HDF5.create_group(expansion, lpad(string(block_index), 6, '0'))
                group_attributes = HDF5.attributes(group)
                group_attributes["selector"] = block.selector
                group_attributes["orbital_set"] = block.orbital_set
                group["positions_fractional"] = block.positions_fractional
                group["indices"] = block.indices
                group["local_bases"] = block.local_bases
            end
            native.source_definition === nothing &&
                throw(ArgumentError("NATIVE_SOURCE_COMPLETE_DEFINITION_REQUIRED"))
            write_scientific_input_reference_hdf5(
                handle,
                "source_definition",
                native.source_definition,
            )
            environment = HDF5.create_group(handle, "environment")
            write_generation_environment(environment)
        end
    end
end

"""Generate native AMN data and optionally publish its formatted/provenance pair."""
function generate_wannier_amn(
    source::Union{VASPWavefunctionSource, QuantumEspressoWavefunctionSource},
    basis::WannierProjectionBasis;
    amn_file::Union{Nothing, AbstractString} = nothing,
    provenance_hdf5::Union{Nothing, AbstractString} = nothing,
)
    source isa VASPWavefunctionSource && throw(
        ArgumentError(
            "VASP_PAW_AMN_REQUIRED: native pseudo-only VASP AMN generation is disabled; " *
            "use an external VASP AMN or the qualified NativeVASPPAWMatrices backend",
        ),
    )
    provenance_hdf5 !== nothing &&
        amn_file === nothing &&
        throw(ArgumentError("provenance_hdf5 requires amn_file"))
    native = read_native_source(source; purpose = :physical_overlap)
    native.spinor == basis.spinor ||
        throw(ArgumentError("wavefunction and projection basis spin conventions disagree"))
    values = _generate_amn(native, basis)
    amn = WannierAMN(size(values, 1), size(values, 3), size(values, 2), values)
    if amn_file !== nothing
        output = write_wannier_amn(something(amn_file), amn)
        root, _ = splitext(output)
        companion =
            provenance_hdf5 === nothing ? root * ".amn-provenance.h5" :
            abspath(something(provenance_hdf5))
        _write_amn_provenance_hdf5(companion, amn, basis, native)
    end
    return amn
end

# Remove Wannier/Fortran inline comments before parsing one mesh line.
function _strip_wannierization_win_comment(line::AbstractString)
    return strip(first(split(first(split(String(line), '!'; limit = 2)), '#'; limit = 2)))
end

# Parse the full-BZ mesh geometry required by symmetry-free Wannierization.
function _read_wannierization_win_mesh(filename::AbstractString)
    isfile(filename) || throw(ArgumentError("WIN file does not exist: $(filename)"))
    lines = readlines(filename)
    mp_grid = nothing
    lattice_lines = String[]
    kpoint_lines = String[]
    active_block = nothing
    for raw_line in lines
        line = _strip_wannierization_win_comment(raw_line)
        isempty(line) && continue
        begin_match = match(r"(?i)^begin\s+([A-Za-z0-9_]+)\s*$", line)
        if begin_match !== nothing
            active_block === nothing || throw(ArgumentError("nested WIN blocks are not supported"))
            active_block = lowercase(begin_match.captures[1])
            continue
        end
        end_match = match(r"(?i)^end\s+([A-Za-z0-9_]+)\s*$", line)
        if end_match !== nothing
            active_block == lowercase(end_match.captures[1]) ||
                throw(ArgumentError("WIN block end does not match its begin line"))
            active_block = nothing
            continue
        end
        if active_block == "unit_cell_cart"
            push!(lattice_lines, line)
        elseif active_block == "kpoints"
            push!(kpoint_lines, line)
        elseif active_block === nothing
            keyword = match(r"(?i)^mp_grid(?=\s|=|:|$)\s*(?:[=:]\s*)?(.*)$", line)
            keyword === nothing && continue
            value = only(keyword.captures)
            mp_grid === nothing || throw(ArgumentError("WIN file defines mp_grid more than once"))
            tokens = split(replace(strip(value), ',' => ' '))
            length(tokens) == 3 || throw(ArgumentError("mp_grid must contain three integers"))
            values = Tuple(parse.(Int, tokens))
            all(>(0), values) || throw(ArgumentError("mp_grid entries must be positive"))
            mp_grid = (values[1], values[2], values[3])
        end
    end
    active_block === nothing || throw(ArgumentError("WIN file contains an unterminated block"))
    mp_grid === nothing && throw(ArgumentError("WIN file must define mp_grid"))

    length(lattice_lines) in (3, 4) ||
        throw(ArgumentError("unit_cell_cart must contain three vectors and an optional unit line"))
    length_factor = 1.0
    if length(lattice_lines) == 4
        unit = lowercase(strip(first(lattice_lines)))
        length_factor =
            unit in ("ang", "angstrom", "angstroms", "a") ? 1.0 :
            unit in ("bohr", "bohrs", "au", "a.u.") ? 0.529177210903 :
            throw(ArgumentError("unsupported unit_cell_cart unit $(repr(unit))"))
        lattice_lines = lattice_lines[2:end]
    end
    lattice = zeros(Float64, 3, 3)
    for row in 1:3
        tokens = split(lattice_lines[row])
        length(tokens) == 3 || throw(ArgumentError("unit_cell_cart row $(row) is invalid"))
        values = parse.(Float64, replace.(tokens, 'D' => 'E', 'd' => 'e'))
        all(isfinite, values) || throw(ArgumentError("unit_cell_cart contains non-finite data"))
        lattice[row, :] .= length_factor .* values
    end
    abs(det(lattice)) > 1.0e-12 || throw(ArgumentError("WIN lattice is singular"))

    isempty(kpoint_lines) && throw(ArgumentError("WIN file must contain begin kpoints"))
    kpoints = zeros(Float64, length(kpoint_lines), 3)
    for (index, line) in enumerate(kpoint_lines)
        tokens = split(line)
        length(tokens) == 3 || throw(ArgumentError("k-point row $(index) is invalid"))
        values = parse.(Float64, replace.(tokens, 'D' => 'E', 'd' => 'e'))
        all(isfinite, values) || throw(ArgumentError("WIN k-points contain non-finite data"))
        kpoints[index, :] .= values
    end
    prod(something(mp_grid)) == size(kpoints, 1) ||
        throw(ArgumentError("WIN k-point count does not match mp_grid"))
    return (
        lattice = lattice,
        reciprocal_lattice = 2.0 * pi * inv(lattice)',
        mp_grid = something(mp_grid),
        kpoints_fractional = kpoints,
    )
end

# Build the identity-only structural representation used by symmetry-free runs.
function _identity_band_representation(
    config::Union{WannierizationConfig, BandRepresentationPreparationConfig},
    basis::WannierProjectionBasis,
    eig::WannierEIG,
)
    input = config isa WannierizationConfig ? config.input : config
    geometry = if input.geometry === nothing
        _read_wannierization_win_mesh(something(input.win_file))
    else
        data = input.geometry
        lattice = data.structure.lattice
        (
            lattice = lattice,
            reciprocal_lattice = 2.0 * pi * inv(lattice)',
            mp_grid = data.mp_grid,
            kpoints_fractional = data.kpoints_fractional,
        )
    end
    eig.num_kpts == size(geometry.kpoints_fractional, 1) ||
        throw(ArgumentError("EIG and WIN k-point counts disagree"))
    num_bands = eig.num_bands
    num_kpoints = eig.num_kpts
    identity_operation =
        SymmetryOperation(Matrix{Int}(I, 3, 3), zeros(Float64, 3), Matrix{Float64}(I, 3, 3), false)
    sewing = zeros(ComplexF64, num_bands, num_bands, 1, num_kpoints)
    for kpoint in 1:num_kpoints
        sewing[:, :, 1, kpoint] .= Matrix{ComplexF64}(I, num_bands, num_bands)
    end
    labels = repeat(reshape(collect(1:num_bands), :, 1), 1, num_kpoints)
    backend_key = band_sewing_backend_key(input.sewing_backend)
    augmentation_metric = input.sewing_backend isa AugmentationAwareSewing
    return BandRepresentation(
        "1.16",
        :ordinary_localization,
        basis.spinor,
        geometry.lattice,
        geometry.reciprocal_lattice,
        geometry.mp_grid,
        geometry.kpoints_fractional,
        eig.data,
        [identity_operation],
        reshape(collect(1:num_kpoints), 1, num_kpoints),
        zeros(Int, 3, 1, num_kpoints),
        sewing,
        labels,
        collect(1:num_kpoints),
        collect(1:num_kpoints),
        ones(Int, num_kpoints);
        conventions = Dict(
            (
                input.geometry === nothing ? Dict{String, String}() :
                Dict(
                    "normalized_geometry_contract" => "1",
                    "content_authentication" => "NOT_PERFORMED",
                )
            )...,
            "requested_wannierization_mode" => String(input.wannierization_mode),
            "effective_wannierization_mode" => "ordinary",
            "representation_source" => "identity",
            "symmetry_constraints_applied" => "false",
            "kpoint_authority" => input.geometry === nothing ? "WIN_full_BZ" : "normalized_full_BZ",
            "band_block_policy" => "singleton",
            "sewing_backend" => backend_key,
            "sewing_metric" => augmentation_metric ? "paw_s_identity_operation" : "identity",
            "sewing_role" => "identity_only_no_symmetry",
            "augmentation_metric_role" =>
                augmentation_metric ? "ordinary_wannierization_input_metric" : "not_applicable",
            "physical_overlap_available" => "false",
            "symmetry_tolerance" => string(input.symmetry_tolerance),
            "symmetry_tolerance_status" => "NOT_APPLICABLE",
        ),
    )
end

"""Reject a supplied no-symmetry artifact unless it is the canonical full-BZ identity."""
function _validate_no_symmetry_identity_representation(
    representation::BandRepresentation,
    tolerance::Float64,
)
    representation.schema_version == "1.0" &&
        validate_unified_representation_mode_contract(representation)
    representation.schema_version in (
        "1.0",
        "1.4",
        "1.5",
        "1.6",
        "1.7",
        "1.8",
        "1.9",
        "1.10",
        "1.11",
        "1.12",
        "1.13",
        "1.14",
        "1.15",
        "1.16",
        "1.17",
    ) || throw(
        ArgumentError(
            "wannierization_mode=:ordinary requires a supported sealed identity representation",
        ),
    )
    length(representation.operations) == 1 || throw(
        ArgumentError("no-symmetry identity representation must contain exactly one operation"),
    )
    operation = only(representation.operations)
    !operation.antiunitary || throw(ArgumentError("no-symmetry identity operation must be unitary"))
    operation.rotation_fractional == Matrix{Int}(I, 3, 3) ||
        throw(ArgumentError("no-symmetry fractional operation must be identity"))
    maximum(abs, operation.translation_fractional; init = 0.0) <= tolerance ||
        throw(ArgumentError("no-symmetry identity operation must have zero translation"))
    maximum(abs, operation.rotation_cartesian - Matrix{Float64}(I, 3, 3); init = 0.0) <=
    tolerance || throw(ArgumentError("no-symmetry Cartesian operation must be identity"))
    num_bands, num_kpoints = size(representation.energies_ev)
    representation.kpoint_map == reshape(collect(1:num_kpoints), 1, num_kpoints) ||
        throw(ArgumentError("no-symmetry k-point action must map every full-BZ point to itself"))
    all(iszero, representation.reciprocal_shifts) ||
        throw(ArgumentError("no-symmetry identity action must have zero reciprocal shifts"))
    representation.irreducible_indices == collect(1:num_kpoints) &&
    representation.full_to_irreducible == collect(1:num_kpoints) &&
    representation.full_to_operation == ones(Int, num_kpoints) ||
        throw(ArgumentError("no-symmetry identity representation must retain the complete full BZ"))
    expected_labels = repeat(reshape(collect(1:num_bands), :, 1), 1, num_kpoints)
    representation.band_block_labels == expected_labels ||
        throw(ArgumentError("no-symmetry identity representation must use singleton band blocks"))
    identity_bands = Matrix{ComplexF64}(I, num_bands, num_bands)
    for kpoint in 1:num_kpoints
        residual = maximum(
            abs,
            @view(representation.sewing_matrices[:, :, 1, kpoint]) - identity_bands;
            init = 0.0,
        )
        residual <= tolerance || throw(
            ArgumentError(
                "no-symmetry identity sewing failed at k-point $(kpoint): residual=$(residual)",
            ),
        )
    end
    return nothing
end

# Construct the dimension-only identity target plan without orbital symmetry data.
function _identity_wannier_plan(num_wannier::Int, operation::SymmetryOperation)
    matrices = zeros(ComplexF64, num_wannier, num_wannier, 1)
    matrices[:, :, 1] .= Matrix{ComplexF64}(I, num_wannier, num_wannier)
    return WannierSymmetryPlan([operation], matrices, zeros(Int, 3, num_wannier, 1))
end

# Supply solver bookkeeping without evaluating representation compatibility.
function _no_symmetry_compatibility_contract(representation::BandRepresentation, tolerance::Float64)
    product_table = build_representation_product_table(
        representation.operations,
        representation.spinor;
        tolerance,
    )
    identity_unitarity = 0.0
    for kpoint in axes(representation.sewing_matrices, 4)
        sewing = @view representation.sewing_matrices[:, :, 1, kpoint]
        identity_unitarity = max(identity_unitarity, maximum(abs, sewing' * sewing - I))
    end
    isfinite(identity_unitarity) ||
        throw(ArgumentError("ordinary identity sewing unitarity is nonfinite"))
    diagnostics = [
        WannierizationDiagnostic(
            :SYMMETRY_CONSTRAINTS_DISABLED,
            :info,
            "space-group, magnetic-group, and antiunitary constraints are not applied";
            context = Dict(
                "identity_sewing_unitarity_residual" => string(identity_unitarity),
                "measurement_scope" => "IDENTITY_BOOKKEEPING_ONLY",
                "physical_representation_status" => "NOT_RUN",
                "physical_representation_reason" => "nontrivial physical band sewing overlaps are unavailable on the ordinary matrix route; WIN target actions alone do not supply them",
            ),
        ),
    ]
    zeros4 = (0.0, 0.0, 0.0, 0.0)
    return RepresentationCompatibilityReport(
        "1.3",
        true,
        true,
        tolerance,
        product_table,
        zeros4,
        zeros4,
        zeros4,
        empty_group_law_worst_cases(),
        empty_group_law_worst_cases(),
        0.0,
        0.0,
        0.0,
        diagnostics,
        :not_applicable,
        GATE_NOT_EVALUATED,
        REPRESENTATION_UNDETERMINED,
        identity_unitarity,
        nothing,
        nothing,
        :analytic,
        representation_static_definition(representation),
    )
end
