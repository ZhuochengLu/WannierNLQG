const AUTHORITATIVE_BAND_HAMILTONIAN_ALGORITHM_VERSION = "authoritative-band-hamiltonian-v4-complete-values"

"""Value-bound Hamiltonian field in the exact band gauge used by SAWF."""
struct AuthoritativeBandHamiltonian
    matrices_ev::Array{ComplexF64, 3}
    authority::String
    definition::String
    input_definitions::Dict{String, String}
    algorithm_version::String
    gauge_definition::Union{Nothing, String}
    qualified::Bool

    function AuthoritativeBandHamiltonian(
        matrices_ev,
        authority,
        definition,
        input_definitions,
        algorithm_version,
        gauge_definition,
        qualified,
    )
        matrices = Array{ComplexF64, 3}(matrices_ev)
        size(matrices, 1) == size(matrices, 2) ||
            throw(ArgumentError("authoritative band Hamiltonian matrices must be square"))
        size(matrices, 3) > 0 ||
            throw(ArgumentError("authoritative band Hamiltonian has no k-points"))
        all(isfinite, matrices) ||
            throw(ArgumentError("authoritative band Hamiltonian contains NaN or Inf"))
        residual = maximum(
            norm(@view(matrices[:, :, kpoint]) - @view(matrices[:, :, kpoint])') for
            kpoint in axes(matrices, 3)
        )
        residual <= 1.0e-10 || throw(
            ArgumentError(
                "authoritative band Hamiltonian Hermiticity residual $(residual) exceeds 1e-10 eV",
            ),
        )
        authority_value = validate_authoritative_hamiltonian_key(authority)
        definition_value = String(definition)
        startswith(definition_value, "authoritative-hamiltonian-values/4:") ||
            throw(ArgumentError("AUTHORITATIVE_HAMILTONIAN_EXPLICIT_MIGRATION_REQUIRED"))
        definitions = Dict{String, String}(input_definitions)
        artifact_definition = gauge_definition === nothing ? nothing : String(gauge_definition)
        expected =
            _authoritative_band_hamiltonian_definition(matrices, authority_value, definitions)
        definition_value == expected || throw(
            ArgumentError(
                "HAMILTONIAN_REFERENCE_MISMATCH: supplied complete definition differs from matrices",
            ),
        )
        return new(
            matrices,
            authority_value,
            definition_value,
            definitions,
            String(algorithm_version),
            artifact_definition,
            Bool(qualified),
        )
    end
end

"""Encode the actual authoritative Hamiltonian and its consumed frame definitions."""
function _authoritative_band_hamiltonian_definition(
    matrices::Array{ComplexF64, 3},
    authority::AbstractString,
    input_definitions::AbstractDict,
)
    stream = IOBuffer()
    IO.write_native_definition_value(
        stream,
        (
            algorithm = AUTHORITATIVE_BAND_HAMILTONIAN_ALGORITHM_VERSION,
            authority = String(authority),
            inputs = Dict{String, String}(input_definitions),
            matrices_ev = matrices,
        ),
    )
    return "authoritative-hamiltonian-values/4:" * bytes2hex(take!(stream))
end

"""Materialize diagonal band-gauge Hamiltonians from an EIG energy table."""
function _diagonal_band_hamiltonian(energies_ev::AbstractMatrix{<:Real})
    num_bands, num_kpoints = size(energies_ev)
    matrices = zeros(ComplexF64, num_bands, num_bands, num_kpoints)
    for kpoint in 1:num_kpoints
        matrices[:, :, kpoint] .= Diagonal(@view(energies_ev[:, kpoint]))
    end
    return matrices
end

"""Construct native authority from the exact EIG payload used by the solver."""
function _native_authoritative_band_hamiltonian(
    eig::WannierEIG;
    eig_file::Union{Nothing, AbstractString} = nothing,
)
    eig_file === nothing ||
        isfile(eig_file) ||
        throw(ArgumentError("authoritative EIG file does not exist: $(eig_file)"))
    input_definitions = Dict{String, String}()
    matrices = _diagonal_band_hamiltonian(eig.data)
    authority = authoritative_hamiltonian_key(NativeDFTHamiltonian())
    definition = _authoritative_band_hamiltonian_definition(matrices, authority, input_definitions)
    return AuthoritativeBandHamiltonian(
        matrices,
        authority,
        definition,
        input_definitions,
        AUTHORITATIVE_BAND_HAMILTONIAN_ALGORITHM_VERSION,
        nothing,
        true,
    )
end

"""Apply the sealed physical frame transform to diagonal native EIG Hamiltonians."""
function _native_completed_frame_hamiltonian_matrices(eig::WannierEIG, contract)
    contract.transforms === nothing && throw(
        ArgumentError(
            "BAND_FRAME_TRANSFORM_REQUIRED: completed native-SAWF authority requires a nontrivial transform",
        ),
    )
    num_bands, num_kpoints = size(eig.data)
    size(contract.transforms) == (num_bands, num_bands, num_kpoints) ||
        throw(ArgumentError("BAND_FRAME_TRANSFORM_DIMENSION_MISMATCH"))
    native = _diagonal_band_hamiltonian(eig.data)
    matrices = similar(native)
    for kpoint in 1:num_kpoints
        transform = @view contract.transforms[:, :, kpoint]
        @views matrices[:, :, kpoint] .= transform' * native[:, :, kpoint] * transform
    end
    return matrices
end

"""
Construct native-DFT authority in the sealed completed-SAWF band frame.

The stored transformation maps the raw generalized PAW/USPP frame to the
physically orthonormal completed frame.  It is therefore applied by congruence,
`T† H_EIG T`; Euclidean invariance of the diagonal EIG matrix is neither
expected nor used as a qualification condition.
"""
function _native_completed_authoritative_band_hamiltonian(
    source::AbstractWavefunctionSource,
    gauge_hdf5::AbstractString,
    eig::WannierEIG;
    construction_policy::Symbol = :standard,
    eig_file::Union{Nothing, AbstractString} = nothing,
)
    num_bands, num_kpoints = size(eig.data)
    contract = generation_band_gauge_contract(
        source,
        NativeDFTHamiltonian(),
        gauge_hdf5,
        num_bands,
        num_kpoints;
        construction_policy,
    )
    contract.legacy && throw(ArgumentError("BAND_FRAME_COMPLETE_DATA_REQUIRED"))
    matrices = _native_completed_frame_hamiltonian_matrices(eig, contract)
    eig_file === nothing ||
        isfile(eig_file) ||
        throw(ArgumentError("authoritative EIG file does not exist: $(eig_file)"))
    input_definitions = Dict(
        "BAND_FRAME_TRANSFORM" => contract.transform_definition,
        "BAND_FRAME_CONTRACT" => contract.contract_definition,
    )
    authority = authoritative_hamiltonian_key(NativeDFTHamiltonian())
    definition = _authoritative_band_hamiltonian_definition(matrices, authority, input_definitions)
    return AuthoritativeBandHamiltonian(
        matrices,
        authority,
        definition,
        input_definitions,
        AUTHORITATIVE_BAND_HAMILTONIAN_ALGORITHM_VERSION,
        contract.gauge_definition,
        true,
    )
end

"""Select and construct the configured native or symmetrized Hamiltonian authority."""
function authoritative_band_hamiltonian(config::WannierizationConfig, eig::WannierEIG)
    if config.input.authoritative_hamiltonian isa NativeDFTHamiltonian
        # Public workflows validate the EIG path before this point.  The
        # in-memory expert/export surface remains usable for sealed synthetic
        # tests by retaining the exact supplied Hamiltonian values.
        eig_file = isfile(config.input.eig_file) ? config.input.eig_file : nothing
        if config.input.wavefunction_gauge_hdf5 === nothing
            return _native_authoritative_band_hamiltonian(eig; eig_file)
        end
        config.input.source === nothing && throw(
            ArgumentError(
                "BAND_FRAME_SOURCE_REQUIRED: native-SAWF authority requires native source replay",
            ),
        )
        return _native_completed_authoritative_band_hamiltonian(
            something(config.input.source),
            something(config.input.wavefunction_gauge_hdf5),
            eig;
            eig_file,
            construction_policy = config.input.construction_policy,
        )
    end
    throw(ArgumentError("unsupported authoritative Hamiltonian backend"))
end
