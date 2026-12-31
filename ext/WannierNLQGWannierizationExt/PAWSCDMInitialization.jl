const PAW_SCDM_INPUT_SCHEMA = "WannierNLQG.paw_scdm_input"
const PAW_SCDM_INPUT_SCHEMA_VERSION = "2.0"

# Historical field names may carry complete values; absence is never equality.
function _paw_scdm_authority_definition(values, key)
    definition = get(values, key, nothing)
    definition isa AbstractString && !isempty(definition) && definition != "MISSING" || throw(
        ArgumentError(
            "SCDM_INPUT_PRECONDITION: complete Hamiltonian authority definition required",
        ),
    )
    return String(definition)
end

# Require the exact source identities needed to reproduce projector/Q overlaps.
function _paw_scdm_source_identity(payload)
    native = payload.native
    metadata = native.source_metadata
    coefficient_normalization = get(metadata, "coefficient_normalization", "")
    coefficient_normalization in ("qe_raw", "vasp_raw") || throw(
        ArgumentError(
            "SCDM_INPUT_PRECONDITION: completed WFC coefficients are not full-cutoff raw coefficients",
        ),
    )
    native.source_code == :qe &&
        get(metadata, "qe_reader_purpose", "") != "native_paw_matrix_construction_raw" &&
        throw(
            ArgumentError(
                "SCDM_INPUT_PRECONDITION: QE WFC provenance does not certify native PAW construction",
            ),
        )
    metric = payload.metric
    if metric isa _QEStrictSewingMetric
        metric.plan.num_channels > 0 ||
            throw(ArgumentError("SCDM_INPUT_PRECONDITION: QE projector plan is empty"))
        metric.metric_kind == "nc" ||
            metric.plan.has_augmentation ||
            throw(ArgumentError("SCDM_INPUT_PRECONDITION: PAW/USPP Q augmentation is absent"))
    elseif metric isa _VASPStrictSewingMetric
        metric.paw.num_channels > 0 ||
            throw(ArgumentError("SCDM_INPUT_PRECONDITION: VASP projector plan is empty"))
        size(metric.paw.q0_augmentation) == (metric.paw.num_channels, metric.paw.num_channels) ||
            throw(ArgumentError("SCDM_INPUT_PRECONDITION: VASP Q dimensions differ"))
    else
        throw(ArgumentError("SCDM_INPUT_PRECONDITION: unsupported PAW metric"))
    end
    native.source_definition === nothing &&
        throw(ArgumentError("SCDM_INPUT_PRECONDITION: complete native source definition required"))
    authority_definition =
        _paw_scdm_authority_definition(payload.input_sha256, "AUTHORITATIVE_HAMILTONIAN_SHA256")
    return Dict(
        "source_code" => String(native.source_code),
        "coefficient_normalization" => coefficient_normalization,
        "cutoff_contract" => "complete_native_g_vector_inventory_no_representation_truncation",
        "kpoint_count" => string(length(native.kpoints)),
        "band_count" => string(size(first(native.kpoints).coefficients, 1)),
        "spin_components" => string(size(first(native.kpoints).coefficients, 3)),
        "spinor" => string(native.spinor),
        "metric_kind" => metric isa _QEStrictSewingMetric ? metric.metric_kind : "paw",
        "authoritative_hamiltonian" =>
            get(payload.source_metadata, "authoritative_hamiltonian", "native_dft"),
        "authoritative_hamiltonian_definition" => String(authority_definition),
        "projector_overlap_source" => "recomputed_from_completed_wfc_and_parsed_paw_metric",
        "augmentation_source" => "parsed_upf_or_potcar_q0_not_mmn_amn",
        "sampling_contract" => "pseudo_coordinate_columns_after_paw_s_lowdin_whitening",
    )
end

# Construct the positive PAW-S overlap and its symmetric Lowdin inverse square root.
function _paw_scdm_lowdin(metric, kpoint, point)
    overlap, _, _ = _strict_metric_overlap(
        metric,
        point.coefficients,
        point.coefficients,
        metric.projectors[kpoint],
        metric.projectors[kpoint],
    )
    all(isfinite, overlap) ||
        throw(ArgumentError("SCDM_INPUT_PRECONDITION: nonfinite PAW-S overlap"))
    decomposition = eigen(Hermitian(0.5 .* (overlap + overlap')))
    minimum(decomposition.values) > 1.0e-10 ||
        throw(ArgumentError("SCDM_INPUT_PRECONDITION: PAW-S metric is rank deficient"))
    lowdin =
        decomposition.vectors * Diagonal(inv.(sqrt.(decomposition.values))) * decomposition.vectors'
    return overlap, lowdin
end

# Evaluate PAW-S-whitened pseudo-coordinate columns on the alias-free grid.
function _paw_scdm_anchor_samples(point, lowdin, sampling_grid)
    coefficients = _star_rotate_rows(point.coefficients, lowdin)
    nbands, _, nspin = size(coefficients)
    ngrid = prod(sampling_grid)
    samples = zeros(ComplexF64, nbands, ngrid * nspin)
    # Keep the original normalized, out-of-place inverse transform. Only its
    # planning and two scratch arrays are shared across the band/spin columns.
    buffer = zeros(ComplexF64, sampling_grid)
    values = similar(buffer)
    inverse_plan = FFTW.plan_ifft(buffer; flags = FFTW.ESTIMATE)
    for spin in 1:nspin, band in 1:nbands
        fill!(buffer, 0)
        for grow in axes(point.g_vectors, 1)
            index = ntuple(axis -> mod(point.g_vectors[grow, axis], sampling_grid[axis]) + 1, 3)
            buffer[index...] = coefficients[band, grow, spin]
        end
        mul!(values, inverse_plan, buffer)
        @views samples[band, ((spin - 1) * ngrid + 1):(spin * ngrid)] .= vec(values)
    end
    return samples
end

# Atomically persist the self-contained PAW-S SCDM initialization artifact.
function _paw_scdm_write(filename, artifact::PAWSCDMInputArtifact)
    return atomic_hdf5_write(filename) do temporary
        HDF5.enable_complex_support()
        HDF5.h5open(temporary, "w") do handle
            attributes = HDF5.attributes(handle)
            attributes["schema"] = PAW_SCDM_INPUT_SCHEMA
            attributes["schema_version"] = PAW_SCDM_INPUT_SCHEMA_VERSION
            attributes["status"] = "PASS"
            attributes["metric"] = "paw_s_full_augmentation"
            attributes["sampling_contract"] = "pseudo_coordinate_columns_after_paw_s_lowdin_whitening"
            attributes["content_authentication"] = "NOT_PERFORMED"
            write_scientific_input_reference_hdf5(
                handle,
                "source_gauge_reference",
                artifact.source_gauge_reference,
            )
            write_scientific_input_reference_hdf5(
                handle,
                "strict_representation_reference",
                artifact.strict_representation_reference,
            )
            attributes["authoritative_hamiltonian"] = artifact.authoritative_hamiltonian
            attributes["authoritative_hamiltonian_definition"] =
                artifact.authoritative_hamiltonian_definition
            attributes["gauge_frame_definition"] = artifact.gauge_frame_definition
            attributes["spinor"] = artifact.spinor
            handle["frames"] = artifact.frames
            handle["projectors"] = artifact.projectors
            handle["selected_grid_indices"] = artifact.selected_grid_indices
            handle["sampling_grid"] = collect(artifact.sampling_grid)
            handle["singular_values"] = artifact.singular_values
            handle["ranks"] = artifact.ranks
            handle["conditions"] = artifact.conditions
            handle["generalized_norm_residuals"] = artifact.generalized_norm_residuals
            handle["paw_s_orthogonality_residuals"] = artifact.paw_s_orthogonality_residuals
            handle["euclidean_orthogonality_residuals"] = artifact.euclidean_orthogonality_residuals
            handle["kpoints_fractional"] = artifact.kpoints_fractional
            handle["mp_grid"] = collect(artifact.mp_grid)
            identity_group = HDF5.create_group(handle, "source_identity")
            write_string_dictionary(identity_group, artifact.source_identity)
        end
    end
end

# Bridge a strict gauge and representation into one validated PAW-S SCDM artifact.
function prepare_paw_scdm_input_artifact(
    gauge_hdf5::AbstractString,
    representation_hdf5::AbstractString,
    output_hdf5::AbstractString;
    num_wannier::Int,
    construction_policy::Symbol = :standard,
    execution = nothing,
)
    run =
        () -> _prepare_paw_scdm_input_artifact(
            gauge_hdf5,
            representation_hdf5,
            output_hdf5;
            num_wannier,
            construction_policy,
        )
    if execution === nothing
        return mktempdir() do workspace
            with_preparation_storage(run, workspace)
        end
    end
    return task_local_storage(:wannier_preparation_execution, execution) do
        execution.mode == :dense_reference && return run()
        if execution.checkpoint_directory === nothing
            return mktempdir() do workspace
                with_preparation_storage(run, workspace)
            end
        end
        with_preparation_storage(run, joinpath(execution.checkpoint_directory, "scdm-workspace"))
    end
end

# Build the durable SCDM artifact inside the caller-owned bounded storage scope.
function _prepare_paw_scdm_input_artifact(
    gauge_hdf5,
    representation_hdf5,
    output_hdf5;
    num_wannier,
    construction_policy,
)
    throw(
        ArgumentError(
            "STAR_GAUGE_RETIRED: prepare_paw_scdm_input_artifact depended on retired StarCovariantPAWGauge",
        ),
    )
end

# Read, structurally validate, and digest-check a PAW-S SCDM artifact.
function read_paw_scdm_input_artifact(filename::AbstractString)
    isfile(filename) ||
        throw(ArgumentError("SCDM_INPUT_PRECONDITION: SCDM input HDF5 does not exist"))
    HDF5.enable_complex_support()
    artifact = HDF5.h5open(filename, "r") do handle
        attributes = HDF5.attributes(handle)
        String(read(attributes["schema"])) == PAW_SCDM_INPUT_SCHEMA ||
            throw(ArgumentError("SCDM_INPUT_PRECONDITION: unsupported SCDM schema"))
        String(read(attributes["schema_version"])) == PAW_SCDM_INPUT_SCHEMA_VERSION ||
            throw(ArgumentError("SCDM_INPUT_PRECONDITION: unsupported SCDM schema version"))
        String(read(attributes["status"])) == "PASS" ||
            throw(ArgumentError("SCDM_INPUT_PRECONDITION: SCDM input status is not PASS"))
        sampling_values = Int.(read(handle["sampling_grid"]))
        mp_values = Int.(read(handle["mp_grid"]))
        frames = ComplexF64.(read(handle["frames"]))
        projectors = ComplexF64.(read(handle["projectors"]))
        selected = Int.(read(handle["selected_grid_indices"]))
        singular_values = Float64.(read(handle["singular_values"]))
        ranks = Int.(read(handle["ranks"]))
        conditions = Float64.(read(handle["conditions"]))
        generalized = Float64.(read(handle["generalized_norm_residuals"]))
        paw_s_residuals = Float64.(read(handle["paw_s_orthogonality_residuals"]))
        euclidean_residuals = Float64.(read(handle["euclidean_orthogonality_residuals"]))
        kpoints = Float64.(read(handle["kpoints_fractional"]))
        source_identity = read_string_dictionary(handle["source_identity"])
        artifact = PAWSCDMInputArtifact(
            PAW_SCDM_INPUT_SCHEMA_VERSION,
            frames,
            projectors,
            selected,
            Tuple(sampling_values),
            singular_values,
            ranks,
            conditions,
            generalized,
            paw_s_residuals,
            euclidean_residuals,
            kpoints,
            Tuple(mp_values),
            Bool(read(attributes["spinor"])),
            read_scientific_input_reference_hdf5(handle, "source_gauge_reference"),
            read_scientific_input_reference_hdf5(handle, "strict_representation_reference"),
            String(read(attributes["authoritative_hamiltonian"])),
            String(read(attributes["authoritative_hamiltonian_definition"])),
            String(read(attributes["gauge_frame_definition"])),
            source_identity,
            String(read(attributes["content_authentication"])),
        )
        artifact
    end
    nbands, num_wannier, nkpoints = size(artifact.frames)
    size(artifact.projectors) == (nbands, nbands, nkpoints) ||
        throw(ArgumentError("SCDM_INPUT_PRECONDITION: projector dimensions differ"))
    size(artifact.singular_values) == (num_wannier, nkpoints) ||
        throw(ArgumentError("SCDM_INPUT_PRECONDITION: singular-value dimensions differ"))
    length(artifact.ranks) == length(artifact.conditions) == nkpoints ||
        throw(ArgumentError("SCDM_INPUT_PRECONDITION: diagnostic dimensions differ"))
    all(isfinite, artifact.frames) &&
    all(isfinite, artifact.projectors) &&
    all(isfinite, artifact.singular_values) &&
    all(isfinite, artifact.conditions) ||
        throw(ArgumentError("SCDM_INPUT_PRECONDITION: nonfinite SCDM payload"))
    all(==(num_wannier), artifact.ranks) ||
        throw(ArgumentError("SCDM_INPUT_PRECONDITION: SCDM payload is rank deficient"))
    artifact.content_authentication == "NOT_PERFORMED" ||
        throw(ArgumentError("SCDM_INPUT_PRECONDITION: content authentication must be explicit"))
    startswith(artifact.gauge_frame_definition, "band-frame-contract-values/") ||
        throw(ArgumentError("SCDM_INPUT_PRECONDITION: complete frame definition required"))
    return artifact
end
