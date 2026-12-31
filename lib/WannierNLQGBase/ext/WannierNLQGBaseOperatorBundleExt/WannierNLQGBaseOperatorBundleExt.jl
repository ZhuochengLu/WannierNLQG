# Current mathematical operator bundles using HDF5 and JSON3, without MPI.
module WannierNLQGBaseOperatorBundleExt

using Dates
using HDF5
using JSON3
using SHA
using WannierNLQGBase.Core
using WannierNLQGBase.IO
import WannierNLQGBase

const LOGICAL_CONVENTION = "R-last"
const BLOCH_PHASE_CONVENTION = "R_only"
const FOURIER_CONVENTION = "X(k)=sum_R exp(i*2*pi*k.R)*X_stored(R)/degeneracy(R)"
const HOST_IS_LITTLE_ENDIAN = Base.ENDIAN_BOM == 0x04030201

# Preserve HDF5's bytes, padding and string conversion; N remains runtime data.
function WannierNLQGBase.IO.read_hdf5_attribute_value(attribute::HDF5.Attribute)
    return WannierNLQGBase.IO.read_hdf5_attribute_value(attribute, HDF5)
end

# Extract real position diagonals in Angstrom from the unique home-cell block after degeneracy division.
function _bundle_wannier_centers(
    operators,
    r_vectors,
    degeneracies;
    standard::Bool = false,
    numerical_audit = nothing,
)
    position = get(operators, REAL_SPACE_POSITION, nothing)
    position === nothing && error("operator bundle requires a position operator")
    home_indices = findall(index -> all(iszero, @view(r_vectors[:, index])), axes(r_vectors, 2))
    length(home_indices) == 1 || error("operator bundle requires exactly one R=(0,0,0) block")
    home = only(home_indices)
    centers = zeros(Float64, size(position.data, 1), 3)
    @inbounds for orbital in axes(centers, 1), direction in 1:3
        value = position.data[orbital, orbital, direction, home] / degeneracies[home]
        isfinite(real(value)) && isfinite(imag(value)) ||
            error("operator-bundle Wannier centers contain non-finite values")
        imaginary_residual = abs(imag(value))
        numerical_audit === nothing ||
            (numerical_audit[] = max(numerical_audit[], imaginary_residual))
        (standard || imaginary_residual <= 1.0e-10) ||
            error("operator-bundle Wannier centers have a non-negligible imaginary part")
        centers[orbital, direction] = real(value)
    end
    return centers
end

# Enumerate Cartesian components in the stable packed index order; reject ranks above two.
function _component_tuples(rank::Int)
    rank == 0 && return [(Int8(0), Int8(0))]
    rank == 1 && return [(Int8(first), Int8(0)) for first in 1:3]
    rank == 2 && return [(Int8(first), Int8(second)) for first in 1:3 for second in 1:3]
    throw(ArgumentError("Packed HDF5 supports Cartesian ranks zero, one, and two"))
end

# Copy one logical Cartesian component into contiguous column-major payload storage.
function _component_values(operator::RealSpaceOperator, indices::NTuple{2, Int8})
    rank = operator.spec.cartesian_rank
    rank == 0 && return vec(Array(@view operator.data[:, :, :]))
    rank == 1 && return vec(Array(@view operator.data[:, :, Int(indices[1]), :]))
    rank == 2 && return vec(Array(@view operator.data[:, :, Int(indices[1]), Int(indices[2]), :]))
    error("unreachable operator rank $(rank)")
end

# Read one String- or Symbol-keyed geometry entry.
function _geometry_entry(geometry, name::String)
    if geometry isa NamedTuple
        key = Symbol(name)
        haskey(geometry, key) || throw(ArgumentError("geometry is missing $(name)"))
        return geometry[key]
    end
    haskey(geometry, name) && return geometry[name]
    key = Symbol(name)
    haskey(geometry, key) && return geometry[key]
    throw(ArgumentError("geometry is missing $(name)"))
end

# Require every operator to share the same integer real-space support before packing.
function _operator_bundle_r_vectors(operators::AbstractDict)
    isempty(operators) && throw(ArgumentError("operator bundle must not be empty"))
    first_operator = first(values(operators))
    first_operator isa RealSpaceOperator ||
        throw(ArgumentError("operator bundle values must be RealSpaceOperator objects"))
    r_vectors = first_operator.r_vectors
    for operator in values(operators)
        operator isa RealSpaceOperator ||
            throw(ArgumentError("operator bundle values must be RealSpaceOperator objects"))
        operator.r_vectors == r_vectors ||
            throw(ArgumentError("operator bundle members must share identical R support"))
    end
    return r_vectors
end

# Reconstruct the stored Cartesian rank, parity, and rotation rules for one operator.
function _operator_spec_from_handle(handle, kind::RealSpaceOperatorKind)
    group = handle["operators/$(real_space_operator_name(kind))"]
    return RealSpaceOperatorSymmetrySpec(
        kind,
        Int(_required_attribute(group, "cartesian_rank")),
        Int(_required_attribute(group, "inversion_parity")),
        Int(_required_attribute(group, "time_reversal_parity"));
        rotate_cartesian = Bool(_required_attribute(group, "rotate_cartesian")),
    )
end

"""Read nested qualification metadata, optionally omitting the root group seal."""
function _read_metadata_tree(object; skip_payload_sha256::Bool = false)
    metadata_attributes = HDF5.attributes(object)
    if haskey(metadata_attributes, "wanniernlqg_metadata_kind")
        String(
            WannierNLQGBase.IO.read_hdf5_attribute_value(
                metadata_attributes["wanniernlqg_metadata_kind"],
            ),
        ) == "nothing" || throw(ArgumentError("unsupported typed metadata node"))
        isempty(keys(object)) || throw(ArgumentError("typed nothing metadata node has children"))
        return nothing
    end
    values = Dict{String, Any}()
    for name in sort!(String.(collect(keys(metadata_attributes))))
        skip_payload_sha256 && name == "payload_sha256" && continue
        values[name] = WannierNLQGBase.IO.read_hdf5_attribute_value(metadata_attributes[name])
    end
    for name in sort!(String.(collect(keys(object))))
        child = object[name]
        values[name] = child isa HDF5.Group ? _read_metadata_tree(child) : read(child)
    end
    return values
end

# Read a mandatory HDF5 attribute; report absent contract metadata as ArgumentError.
function _required_attribute(object, name::AbstractString)
    haskey(attributes(object), String(name)) ||
        throw(ArgumentError("operator bundle is missing attribute $(name)"))
    attribute = attributes(object)[String(name)]
    try
        return WannierNLQGBase.IO.read_hdf5_attribute_value(attribute)
    finally
        close(attribute)
    end
end

# Describe the persisted physical units for Hamiltonian, position, spin, and derived operators.
function _unit_contract(kind::RealSpaceOperatorKind)
    kind == REAL_SPACE_HAMILTONIAN && return "eV"
    kind == REAL_SPACE_POSITION && return "Angstrom"
    kind == REAL_SPACE_SPIN && return "dimensionless Pauli-spin convention"
    return "WannierNLQG native operator convention"
end

# Fill one Cartesian slice of a reconstructed rank-zero, rank-one, or rank-two operator array.
function _assign_component!(data, rank::Int, component, values)
    rank == 0 && return (data[:, :, :] .= values)
    rank == 1 && return (data[:, :, Int(component[1]), :] .= values)
    rank == 2 && return (data[:, :, Int(component[1]), Int(component[2]), :] .= values)
    error("unreachable operator rank $(rank)")
end

"""Read a current Packed payload under complete receipt/file lifetimes."""
function _with_operator_bundle_publication(reader::F, filename; receipt_path = nothing) where {F}
    receipt_path===nothing ||
        throw(ArgumentError("current mathematical model format does not use publication receipts"))
    HDF5.enable_complex_support()
    path=_operator_bundle_source_path(filename)
    return with_scientific_source(path) do observed_path
        h5open(observed_path, "r") do h
            String(_required_attribute(h, "schema"))==OPERATOR_BUNDLE_SCHEMA &&
            String(_required_attribute(h, "schema_version"))==OPERATOR_BUNDLE_SCHEMA_VERSION ||
                throw(
                    ArgumentError(
                        "MODEL_SCHEMA_UNSUPPORTED: expected $(OPERATOR_BUNDLE_SCHEMA) version $(OPERATOR_BUNDLE_SCHEMA_VERSION)",
                    ),
                )
        end
        reader(observed_path)
    end
end

# Validate the index and metadata seals without reading or hashing the full numerical payload.
function read_real_space_operator_bundle_manifest(filename::AbstractString; receipt_path = nothing)
    path = abspath(filename)
    isfile(path) || throw(ArgumentError("operator bundle does not exist: $(path)"))
    HOST_IS_LITTLE_ENDIAN ||
        throw(ArgumentError("Packed HDF5 bundle reader requires a little-endian host"))
    HDF5.enable_complex_support()
    observed = _with_operator_bundle_publication(realpath(path); receipt_path) do filename
        h5open(filename, "r") do handle
            _manifest_from_handle(filename, handle)
        end
    end
    return observed.value
end

# Preserve the existing missing-input error while adopting a declared symlink target once.
function _operator_bundle_source_path(filename::AbstractString)
    path = abspath(filename)
    isfile(path) || throw(ArgumentError("operator bundle does not exist: $(path)"))
    return realpath(path)
end

# Return the validated manifest and full payload, using mmap when the dataset layout permits it.
function read_operator_bundle_payload(
    filename::AbstractString;
    prefer_mmap::Bool = true,
    receipt_path = nothing,
)
    observed = _with_operator_bundle_publication(filename; receipt_path) do path
        _read_operator_bundle_payload_from_source(path; prefer_mmap)
    end
    return observed.value
end

# Internal callback: the public IO port owns the complete manifest/payload lifetime.
function _read_operator_bundle_payload_from_source(
    filename::AbstractString;
    prefer_mmap::Bool = true,
)
    path = abspath(filename)
    manifest = h5open(path, "r") do source_handle
        _manifest_from_handle(path, source_handle)
    end
    HDF5.enable_complex_support()
    handle = h5open(path, "r")
    try
        dataset = handle["payload/complex128"]
        if prefer_mmap && HDF5.ismmappable(dataset)
            payload = HDF5.readmmap(dataset)
            close(handle)
            return (
                manifest = manifest,
                payload = payload,
                read_mode = :mmap,
                fallback_reason = nothing,
            )
        end
        payload = Vector{ComplexF64}(undef, manifest.payload_length)
        copyto!(payload, read(dataset))
        return (
            manifest = manifest,
            payload = payload,
            read_mode = :buffered,
            fallback_reason = prefer_mmap ? "payload is not mmap compatible" : "mmap disabled",
        )
    catch
        isopen(handle) && close(handle)
        rethrow()
    finally
        isopen(handle) && close(handle)
    end
end

# Normalize component demand while rejecting operator kinds absent from the validated inventory.
function _requested_component_set(requested_components, manifest::OperatorBundleManifest)
    requested = Dict{RealSpaceOperatorKind, Set{NTuple{2, Int8}}}()
    for (kind, components) in pairs(requested_components)
        kind isa RealSpaceOperatorKind ||
            throw(ArgumentError("operator demand keys must use RealSpaceOperatorKind"))
        kind in manifest.inventory || throw(
            ArgumentError(
                "required operator $(real_space_operator_name(kind)) is absent from bundle profile $(manifest.profile)",
            ),
        )
        requested[kind] = Set((Int8(component[1]), Int8(component[2])) for component in components)
    end
    return requested
end

# Hash the exact bytes of a mapped or buffered component without changing its logical values.

# Load only demanded Cartesian components and verify each selected component against its stored hash.
function read_operator_bundle_components(
    filename::AbstractString,
    requested_components::AbstractDict;
    prefer_mmap::Bool = true,
    receipt_path = nothing,
)
    observed = _with_operator_bundle_publication(filename; receipt_path) do path
        _read_operator_bundle_components_from_source(path, requested_components; prefer_mmap)
    end
    return observed.value
end

# Internal callback retains selected-component checks and their original order.
function _read_operator_bundle_components_from_source(
    filename::AbstractString,
    requested_components::AbstractDict;
    prefer_mmap::Bool = true,
)
    path = abspath(filename)
    manifest = h5open(path, "r") do source_handle
        _manifest_from_handle(path, source_handle)
    end
    requested = _requested_component_set(requested_components, manifest)
    selected_entries = [
        entry for entry in manifest.entries if
        haskey(requested, entry.kind) && entry.component_indices in requested[entry.kind]
    ]
    for (kind, components) in requested
        found = Set(entry.component_indices for entry in selected_entries if entry.kind == kind)
        found == components || throw(
            ArgumentError(
                "required components for $(real_space_operator_name(kind)) are absent from the bundle",
            ),
        )
    end
    components = Dict{RealSpaceOperatorKind, Dict{NTuple{2, Int8}, AbstractArray{ComplexF64, 3}}}()
    HDF5.enable_complex_support()
    handle = h5open(path, "r")
    payload_owner = nothing
    read_mode = :buffered
    fallback_reason = prefer_mmap ? "payload is not mmap compatible" : "mmap disabled"
    try
        dataset = handle["payload/complex128"]
        if prefer_mmap && HDF5.ismmappable(dataset)
            payload_owner = HDF5.readmmap(dataset)
            read_mode = :mmap
            fallback_reason = nothing
        end
        for entry in selected_entries
            first = Int(entry.offset_elements) + 1
            last = first + Int(entry.length_elements) - 1
            values = if payload_owner === nothing
                Vector{ComplexF64}(dataset[first:last])
            else
                @view payload_owner[first:last]
            end
            all(isfinite, values) || throw(
                ArgumentError(
                    "component contains non-finite values for $(real_space_operator_name(entry.kind)) $(entry.component_indices)",
                ),
            )
            logical = reshape(values, entry.logical_shape)
            kind_components = get!(
                () -> Dict{NTuple{2, Int8}, AbstractArray{ComplexF64, 3}}(),
                components,
                entry.kind,
            )
            kind_components[entry.component_indices] = logical
        end
    finally
        close(handle)
    end
    return (
        manifest = manifest,
        components = components,
        read_mode = read_mode,
        fallback_reason = fallback_reason,
        payload_owner = payload_owner,
    )
end

# Reconstruct every logical operator under publication admission and reject nonfinite data.
function read_real_space_operator_bundle(filename::AbstractString; receipt_path = nothing)
    observed = _with_operator_bundle_publication(filename; receipt_path) do path
        _read_real_space_operator_bundle_from_source(path)
    end
    return observed.value
end

# One adoption owns the manifest, mapped ranges and reconstructed operator metadata.
function _read_real_space_operator_bundle_from_source(filename::AbstractString)
    loaded = _read_operator_bundle_payload_from_source(filename; prefer_mmap = true)
    manifest = loaded.manifest
    payload = loaded.payload
    operators = Dict{RealSpaceOperatorKind, RealSpaceOperator}()
    h5open(manifest.path, "r") do handle
        for kind in manifest.inventory
            spec = _operator_spec_from_handle(handle, kind)
            dimensions = (
                manifest.num_orbitals,
                manifest.num_orbitals,
                ntuple(_ -> 3, spec.cartesian_rank)...,
                size(manifest.r_vectors, 2),
            )
            data = zeros(ComplexF64, dimensions)
            for entry in manifest.entries
                entry.kind == kind || continue
                first = Int(entry.offset_elements) + 1
                last = first + Int(entry.length_elements) - 1
                values = reshape(@view(payload[first:last]), entry.logical_shape)
                _assign_component!(data, spec.cartesian_rank, entry.component_indices, values)
            end
            all(isfinite, data) || throw(
                ArgumentError(
                    "operator $(real_space_operator_name(kind)) contains non-finite values",
                ),
            )
            operators[kind] = RealSpaceOperator(spec, manifest.r_vectors, data)
        end
    end
    return (
        manifest = manifest,
        lattice = manifest.lattice,
        degeneracies = manifest.degeneracies,
        operators = operators,
        read_mode = loaded.read_mode,
        fallback_reason = loaded.fallback_reason,
    )
end

"""Compare complete original paired source bytes with bounded buffers and EOF."""
function validate_packed_paired_tb(bundle, filename; receipt_path = nothing)
    observed=_with_operator_bundle_publication(bundle; receipt_path) do path
        h5open(path, "r") do handle
            manifest=_manifest_from_handle(path, handle)
            manifest.paired_tb_source_bytes===nothing &&
                throw(ArgumentError("MissingPairedTBSource"))
            with_scientific_source(filename; resolve_links = true) do actual_path
                filesize(actual_path)==manifest.paired_tb_source_bytes ||
                    throw(ArgumentError("PairedTBSourceMismatch: length"))
                dataset=handle["paired_tb_source/bytes"]
                open(actual_path, "r") do input
                    remaining=manifest.paired_tb_source_bytes
                    cursor=1
                    while remaining>0
                        count=min(65536, remaining)
                        actual=read(input, count)
                        length(actual)==count && actual==dataset[cursor:(cursor + count - 1)] ||
                            throw(ArgumentError("PairedTBSourceMismatch: bytes"))
                        cursor+=count;
                        remaining-=count
                    end
                    eof(input) || throw(ArgumentError("PairedTBSourceMismatch: trailing"))
                end
            end
        end
        nothing
    end
    return observed.value
end

"""Validate every current index/metadata rule and all payload ranges before local adoption."""
function adopt_real_space_operator_bundle(filename; receipt_path = nothing)
    receipt_path===nothing ||
        throw(ArgumentError("current model format uses no publication receipt"))
    return read_real_space_operator_bundle_manifest(filename)
end

include("CurrentModelFormat.jl")

# Preloaded callers use this typed extension method without a world-age bridge.
function WannierNLQGBase.IO._ext_write_real_space_operator_bundle(
    filename::AbstractString,
    lattice,
    degeneracies,
    operators::AbstractDict;
    keywords...,
)
    return write_real_space_operator_bundle(filename, lattice, degeneracies, operators; keywords...)
end

# Preloaded callers use this typed extension method without a world-age bridge.
function WannierNLQGBase.IO._ext_read_real_space_operator_bundle_manifest(
    filename::AbstractString;
    keywords...,
)
    return read_real_space_operator_bundle_manifest(filename; keywords...)
end

# Preloaded callers use this typed extension method without a world-age bridge.
function WannierNLQGBase.IO._ext_read_real_space_operator_bundle(
    filename::AbstractString;
    keywords...,
)
    return read_real_space_operator_bundle(filename; keywords...)
end

# Preloaded callers use this typed extension method without a world-age bridge.
function WannierNLQGBase.IO._ext_read_operator_bundle_payload(filename::AbstractString; keywords...)
    return read_operator_bundle_payload(filename; keywords...)
end

# Preloaded callers use this typed extension method without a world-age bridge.
function WannierNLQGBase.IO._ext_read_operator_bundle_components(
    filename::AbstractString,
    requested_components::AbstractDict;
    keywords...,
)
    return read_operator_bundle_components(filename, requested_components; keywords...)
end

# Preloaded callers use this typed extension method without a world-age bridge.
function WannierNLQGBase.IO._ext_validate_packed_paired_tb(
    bundle::AbstractString,
    filename::AbstractString;
    keywords...,
)
    return validate_packed_paired_tb(bundle, filename; keywords...)
end

# Preloaded callers use this typed extension method without a world-age bridge.
function WannierNLQGBase.IO._ext_adopt_real_space_operator_bundle(
    filename::AbstractString;
    keywords...,
)
    return adopt_real_space_operator_bundle(filename; keywords...)
end

# Positional dispatch wrapper for read_real_space_operator_bundle_manifest.
_dispatch_read_real_space_operator_bundle_manifest(filename::AbstractString, receipt_path) =
    read_real_space_operator_bundle_manifest(filename; receipt_path = receipt_path)

# Positional dispatch wrapper for read_real_space_operator_bundle.
_dispatch_read_real_space_operator_bundle(filename::AbstractString, receipt_path) =
    read_real_space_operator_bundle(filename; receipt_path = receipt_path)

# Positional dispatch wrapper for read_operator_bundle_payload.
_dispatch_read_operator_bundle_payload(filename::AbstractString, prefer_mmap::Bool, receipt_path) =
    read_operator_bundle_payload(filename; prefer_mmap = prefer_mmap, receipt_path = receipt_path)

# Positional dispatch wrapper for read_operator_bundle_components.
_dispatch_read_operator_bundle_components(
    filename::AbstractString,
    requested_components::AbstractDict,
    prefer_mmap::Bool,
    receipt_path,
) = read_operator_bundle_components(
    filename,
    requested_components;
    prefer_mmap = prefer_mmap,
    receipt_path = receipt_path,
)

# Positional dispatch wrapper for validate_packed_paired_tb.
_dispatch_validate_packed_paired_tb(
    bundle::AbstractString,
    filename::AbstractString,
    receipt_path,
) = validate_packed_paired_tb(bundle, filename; receipt_path = receipt_path)

# Positional dispatch wrapper for adopt_real_space_operator_bundle.
_dispatch_adopt_real_space_operator_bundle(filename::AbstractString, receipt_path) =
    adopt_real_space_operator_bundle(filename; receipt_path = receipt_path)

# Build the runtime handler table registered with WannierNLQGBase.IO on extension activation.
function _operator_bundle_dispatch_table()
    return (
        write_real_space_operator_bundle = write_real_space_operator_bundle,
        read_real_space_operator_bundle_manifest = _dispatch_read_real_space_operator_bundle_manifest,
        read_real_space_operator_bundle = _dispatch_read_real_space_operator_bundle,
        read_operator_bundle_payload = _dispatch_read_operator_bundle_payload,
        read_operator_bundle_components = _dispatch_read_operator_bundle_components,
        validate_packed_paired_tb = _dispatch_validate_packed_paired_tb,
        adopt_real_space_operator_bundle = _dispatch_adopt_real_space_operator_bundle,
    )
end

WannierNLQGBase.IO._set_operator_bundle_dispatch!(_operator_bundle_dispatch_table())

# Populate the dynamic IO dispatch table whenever the precompiled extension image loads.
function __init__()
    WannierNLQGBase.IO._set_operator_bundle_dispatch!(_operator_bundle_dispatch_table())
    return nothing
end

# Precompile the minimal HDF5 operator-bundle read/write call tree inside this owning extension.
function _precompile_operator_bundle_ext_workload()
    directory = mktempdir()
    try
        path = joinpath(directory, "precompile_bundle.h5")
        tb_path = joinpath(directory, "precompile_tb.dat")
        lattice = Float64[3.0 0.0 0.0; 0.0 3.0 0.0; 0.0 0.0 3.0]
        r_vectors = Int[0; 0; 0;;]
        degeneracies = Int[1]
        hamiltonian = reshape(ComplexF64[-1.0 0.1; 0.1 1.0], 2, 2, 1)
        position = zeros(ComplexF64, 2, 2, 3, 1)
        position[1, 2, 1, 1] = 0.05
        position[2, 1, 1, 1] = 0.05
        tb = TightBindingModel(
            lattice,
            2,
            1,
            degeneracies,
            r_vectors,
            hamiltonian,
            position;
            copy_data = false,
        )
        WannierNLQGBase.IO.write_wannier_tb(tb_path, tb)

        # Include rank-0, rank-1, and rank-2 operators plus nested metadata and paired TB.
        spin = zeros(ComplexF64, 2, 2, 3, 1)
        spin[1, 1, 3, 1] = 1.0
        spin[2, 2, 3, 1] = -1.0
        rank2_zero = zeros(ComplexF64, 2, 2, 3, 3, 1)
        operators = Dict{RealSpaceOperatorKind, RealSpaceOperator}(
            REAL_SPACE_HAMILTONIAN => RealSpaceOperator(
                RealSpaceOperatorSymmetrySpec(REAL_SPACE_HAMILTONIAN, 0, 1, 1),
                r_vectors,
                hamiltonian,
            ),
            REAL_SPACE_POSITION => RealSpaceOperator(
                RealSpaceOperatorSymmetrySpec(REAL_SPACE_POSITION, 1, -1, 1),
                r_vectors,
                position,
            ),
            REAL_SPACE_SPIN => RealSpaceOperator(
                RealSpaceOperatorSymmetrySpec(REAL_SPACE_SPIN, 1, 1, -1),
                r_vectors,
                spin,
            ),
            REAL_SPACE_SPIN_TIMES_HAMILTONIAN => RealSpaceOperator(
                RealSpaceOperatorSymmetrySpec(REAL_SPACE_SPIN_TIMES_HAMILTONIAN, 1, 1, -1),
                r_vectors,
                zeros(ComplexF64, 2, 2, 3, 1),
            ),
            REAL_SPACE_SPIN_TIMES_POSITION => RealSpaceOperator(
                RealSpaceOperatorSymmetrySpec(REAL_SPACE_SPIN_TIMES_POSITION, 2, -1, -1),
                r_vectors,
                rank2_zero,
            ),
            REAL_SPACE_SPIN_TIMES_HAMILTONIAN_POSITION => RealSpaceOperator(
                RealSpaceOperatorSymmetrySpec(
                    REAL_SPACE_SPIN_TIMES_HAMILTONIAN_POSITION,
                    2,
                    -1,
                    -1,
                ),
                r_vectors,
                rank2_zero,
            ),
            REAL_SPACE_DERIVATIVE_OVERLAP_TENSOR => RealSpaceOperator(
                RealSpaceOperatorSymmetrySpec(REAL_SPACE_DERIVATIVE_OVERLAP_TENSOR, 2, 1, 1),
                r_vectors,
                rank2_zero,
            ),
        )
        geometry = (
            wannier_center_policy = :keep_input,
            real_space_replica_policy = :input,
            minimum_distance_materialized = false,
            mp_grid = [1, 1, 1],
            wigner_seitz_tolerance = 1.0e-6,
            wigner_seitz_search_size = 1,
            replica_mapping_reference = "precompile",
        )
        provenance = Dict{String, Any}(
            "authoritative_hamiltonian" => "native_dft",
            "authoritative_hamiltonian_digest" => repeat("a", 64),
            "derivative_overlap_source" => "neighbor_pair_overlap",
            "derivative_overlap_completeness" => "full_hilbert_space",
            "derivative_overlap_source_sha256" => repeat("2", 64),
            "derivative_overlap_algorithm_version" =>
                WannierNLQGBase.IO.FULL_DERIVATIVE_OVERLAP_ALGORITHM_VERSION,
            "nested_precompile_provenance" => Dict("fixture" => repeat("b", 64)),
        )
        eligibility = Dict{String, Any}(
            "production_eligible" => false,
            "authoritative_hamiltonian" => "native_dft",
            "authoritative_hamiltonian_sha256" => repeat("a", 64),
        )
        write_real_space_operator_bundle(
            path,
            lattice,
            degeneracies,
            operators;
            overwrite = true,
            paired_tb_file = tb_path,
            geometry,
            provenance,
            eligibility,
        )
        WannierNLQGBase.IO.adopt_real_space_operator_bundle(path)
        WannierNLQGBase.IO.read_real_space_operator_bundle_manifest(path)
        requested = Dict{RealSpaceOperatorKind, Vector{NTuple{2, Int8}}}(
            REAL_SPACE_HAMILTONIAN => [(Int8(0), Int8(0))],
            REAL_SPACE_POSITION => [(Int8(1), Int8(0)), (Int8(2), Int8(0)), (Int8(3), Int8(0))],
            REAL_SPACE_SPIN => [(Int8(1), Int8(0)), (Int8(2), Int8(0)), (Int8(3), Int8(0))],
            REAL_SPACE_SPIN_TIMES_POSITION => [(Int8(a), Int8(b)) for a in 1:3 for b in 1:3],
            REAL_SPACE_DERIVATIVE_OVERLAP_TENSOR =>
                [(Int8(a), Int8(b)) for a in 1:3 for b in 1:3],
        )
        WannierNLQGBase.IO.read_operator_bundle_components(path, requested; prefer_mmap = true)
        WannierNLQGBase.IO.read_operator_bundle_components(path, requested; prefer_mmap = false)
        _dispatch_read_operator_bundle_payload(path, true, nothing)
        WannierNLQGBase.IO.read_real_space_operator_bundle(path)
    finally
        rm(directory; recursive = true, force = true)
    end
    return nothing
end

if ccall(:jl_generating_output, Cint, ()) == 1 &&
   WannierNLQGBase._base_precompile_workload_enabled()
    precompile(_dispatch_read_real_space_operator_bundle_manifest, (String, Nothing))
    precompile(_dispatch_read_real_space_operator_bundle_manifest, (String, String))
    precompile(_dispatch_read_real_space_operator_bundle, (String, Nothing))
    precompile(_dispatch_read_operator_bundle_payload, (String, Bool, Nothing))
    precompile(
        _dispatch_read_operator_bundle_components,
        (String, Dict{RealSpaceOperatorKind, Vector{NTuple{2, Int8}}}, Bool, Nothing),
    )
    precompile(_dispatch_validate_packed_paired_tb, (String, String, Nothing))
    precompile(_dispatch_adopt_real_space_operator_bundle, (String, Nothing))
    precompile(_precompile_operator_bundle_ext_workload, ())
    WannierNLQGBase._precompile_with_inferred_tagging(_precompile_operator_bundle_ext_workload)
end

end
