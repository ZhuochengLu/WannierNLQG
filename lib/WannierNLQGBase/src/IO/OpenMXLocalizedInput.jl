"""
Read scalar OpenMX 3.8 or scalar/collinear/spinor binary-version-3 scfout records.

The caller declares `format_version="3.8"` or `"scfout_v3"` and the file byte order.
The latter is the binary contract emitted by the supported 3.9/4.0 interface;
the software release is not inferred from the binary header. Spinful legacy 3.8
is not qualified and is rejected. Version 3 flags 1/3 require explicit
`magnetic_state` and `spin_orbit_coupling`; flag 3 cannot infer either from its
header. Four real and three imaginary H records are consumed for flag 3,
including imaginary mixing when SOC is off. The down/up block at R is the
adjoint up/down block at -R. Spinful ordering is blocked, with atom-major spatial
orbitals repeated in up then down order. S/r are spin identities. Orbitals retain atom-major order
and each atom's persisted orbital order. Lattice columns in Bohr become rows in
Angstrom. Position blocks receive the bra atom's Cartesian position times S before
conversion. Version 3 defaults to binary Cartesian Gxyz in Bohr, preserving
unwrapped cluster coordinates. Version 3.8 retains the explicitly appended final
fractional-coordinate convention. `position_source=:binary_cartesian` is also
available there. Wrapped printed coordinates must not replace Gxyz for clusters.
The explicit `:legacy_openmx` convention uses 27.211399 eV/Hartree and
0.529177249 Angstrom/Bohr, matching the historical OpenMX postprocessing interface.
These values are provenance, not a hidden rescaling to modern physical constants.
No overlap clipping, omitted band or inferred spin factor occurs. Raw arrays and
file bytes remain unchanged. The model explicitly constructs consistent effective
H/S/r by partner projection and records raw/effective defects and adjustment size.
Raw material data and its redistribution rights remain caller-owned.
The default `operator_scope=:hamiltonian_overlap_position` admits finite H/S/r
with complete shapes and translation partners; representation tolerances report
warnings. Explicit `:hamiltonian_overlap` retains H/S and raw position diagnostics
without admitting position; requests needing position then fail before execution.
"""
function read_openmx_localized_input(
    path::AbstractString;
    format_version::AbstractString,
    byte_order::Symbol,
    position_source::Symbol = format_version == "3.8" ? :appended_final_fractional :
                              :binary_cartesian,
    operator_scope::Symbol = :hamiltonian_overlap_position,
    unit_convention::Symbol = :legacy_openmx,
    metric_relative_floor::Real = 1e-10,
    representation_tolerance::Real = 1e-8,
    hamiltonian_representation_tolerance_ev::Real = representation_tolerance,
    overlap_representation_tolerance::Real = representation_tolerance,
    position_translation_tolerance_angstrom::Real = representation_tolerance,
    magnetic_state::Union{Nothing, Symbol} = nothing,
    spin_orbit_coupling::Union{Nothing, Bool} = nothing,
    wannier_center_convention::AbstractString = "Convention_II",
    max_file_bytes::Integer = 32 * 2^20,
    max_model_bytes::Integer = 512 * 2^20,
)
    format_version in ("3.8", "scfout_v3") ||
        throw(ArgumentError("unsupported declared OpenMX binary format"))
    position_source in (:binary_cartesian, :appended_final_fractional) ||
        throw(ArgumentError("unsupported atomic position source"))
    operator_scope in (:hamiltonian_overlap, :hamiltonian_overlap_position) ||
        throw(ArgumentError("unsupported imported operator scope"))
    byte_order in (:little, :big) || throw(ArgumentError("byte_order must be :little or :big"))
    unit_convention == :legacy_openmx || throw(ArgumentError("unsupported OpenMX unit convention"))
    max_file_bytes > 0 && max_model_bytes > 0 ||
        throw(ArgumentError("import limits must be positive"))
    filename = _resolve_existing_localized_file(path, "OpenMX input")
    filesize(filename) <= max_file_bytes ||
        throw(ArgumentError("OpenMX input exceeds declared file budget"))
    units = localized_unit_factors(unit_convention)
    bohr_to_angstrom = units.length_to_angstrom
    hartree_to_ev = units.energy_to_ev
    source_identity = scientific_file_state(filename)
    raw = _read_openmx_scfout_core(
        filename;
        format_version = format_version,
        byte_order = byte_order,
        max_file_bytes = max_file_bytes,
        max_model_bytes = max_model_bytes,
        allow_duplicate_pairs = false,
    )
    spin_mode = raw.spin_mode
    spin_mode == 0 ||
        (magnetic_state !== nothing && spin_orbit_coupling !== nothing) ||
        throw(
            ArgumentError(
                "spinful OpenMX input requires explicit magnetic_state and spin_orbit_coupling",
            ),
        )
    magnetic = magnetic_state === nothing ? :nonmagnetic : magnetic_state
    soc = spin_orbit_coupling === nothing ? false : spin_orbit_coupling
    representation = spin_mode == 0 ? :spinless : spin_mode == 1 ? :collinear : :spinor
    spin_mode != 1 ||
        !soc ||
        throw(ArgumentError("OpenMX SOC requires the noncollinear spinor format"))

    atom_count = raw.atom_count
    lattice_columns = raw.lattice_columns
    orbital_counts = raw.orbital_counts
    orbital_offsets = raw.orbital_offsets
    r_vectors = raw.r_vectors
    n = sum(orbital_counts)
    nr = size(r_vectors, 2)
    overlap = raw.overlap
    position = raw.position_moments
    if position_source == :binary_cartesian
        atom_positions = raw.atom_cartesian_header
        fractional_positions = lattice_columns \ atom_positions
        labels = fill("UNRECORDED", atom_count)
    else
        fractional_positions, labels =
            _parse_localized_atom_coordinates_bytes(raw.tail_bytes, atom_count)
        atom_positions = lattice_columns * fractional_positions
    end
    for atom in 1:atom_count
        rows = orbital_offsets[atom] .+ (1:orbital_counts[atom])
        for axis in 1:3
            @views position[rows, :, axis, :] .+= atom_positions[axis, atom] .* overlap[rows, :, :]
        end
    end
    translated_position = position * bohr_to_angstrom
    cell_partners = _localized_validate_r_partners(r_vectors; label = "OpenMX")
    spatial_centers = zeros(Float64, 3, n)
    for atom in 1:atom_count
        rows = orbital_offsets[atom] .+ (1:orbital_counts[atom])
        spatial_centers[:, rows] .= atom_positions[:, atom] .* bohr_to_angstrom
    end
    if spin_mode == 0
        hamiltonian = raw.real_hamiltonian[1]
        centers = spatial_centers
    else
        hamiltonian = zeros(ComplexF64, 2n, 2n, nr)
        hamiltonian[1:n, 1:n, :] = raw.real_hamiltonian[1]
        hamiltonian[(n + 1):2n, (n + 1):2n, :] = raw.real_hamiltonian[2]
        if spin_mode == 3
            hamiltonian[1:n, 1:n, :] .+= im .* raw.imaginary_hamiltonian[1]
            hamiltonian[(n + 1):2n, (n + 1):2n, :] .+= im .* raw.imaginary_hamiltonian[2]
            mixing =
                raw.real_hamiltonian[3] +
                im .* (raw.real_hamiltonian[4] + raw.imaginary_hamiltonian[3])
            hamiltonian[1:n, (n + 1):2n, :] = mixing
            for index in 1:nr
                partner = cell_partners[(
                    -r_vectors[1, index],
                    -r_vectors[2, index],
                    -r_vectors[3, index],
                )]
                hamiltonian[(n + 1):2n, 1:n, index] = mixing[:, :, partner]'
            end
        end
        spin_overlap = zeros(ComplexF64, 2n, 2n, nr)
        spin_position = zeros(ComplexF64, 2n, 2n, 3, nr)
        for indices in (1:n, (n + 1):2n)
            spin_overlap[indices, indices, :] = overlap
            spin_position[indices, indices, :, :] = translated_position
        end
        overlap = spin_overlap
        translated_position = spin_position
        centers = hcat(spatial_centers, spatial_centers)
    end
    lattice_angstrom = Matrix{Float64}(transpose(lattice_columns) * bohr_to_angstrom)
    input = normalize_localized_nao_input(;
        lattice_angstrom = lattice_angstrom,
        r_vectors = r_vectors,
        hamiltonian_ev = hamiltonian * hartree_to_ev,
        overlap_r = overlap,
        position_angstrom = translated_position,
        operator_scope = operator_scope,
        orbital_centers_cartesian = centers,
        orbital_transform = nothing,
        spin_representation = representation,
        magnetic_state = magnetic,
        spin_orbit_coupling = soc,
        spin_ordering = spin_mode == 0 ? :scalar : :blocked,
        metric_relative_floor = metric_relative_floor,
        representation_tolerance = representation_tolerance,
        hamiltonian_representation_tolerance_ev = hamiltonian_representation_tolerance_ev,
        overlap_representation_tolerance = overlap_representation_tolerance,
        position_translation_tolerance_angstrom = position_translation_tolerance_angstrom,
        wannier_center_convention = wannier_center_convention,
        source_file = filename,
        label = "OpenMX",
        provenance_builder = (model, raw_position_defect) -> (
            format = "OpenMX",
            format_version = String(format_version),
            byte_order = byte_order,
            unit_convention = unit_convention,
            binary_version = raw.binary_version,
            position_moment_order = raw.moment_order,
            hartree_to_ev = hartree_to_ev,
            bohr_to_angstrom = bohr_to_angstrom,
            spin_mode = representation,
            openmx_spin_flag = spin_mode,
            magnetic_state = magnetic,
            spin_orbit_coupling = soc,
            spin_ordering = model.spin_ordering,
            explicit_state_multiplicity = 1,
            spatial_orbital_count = n,
            wannier_center_convention = String(wannier_center_convention),
            orbital_order = :persisted_atom_major,
            atom_labels = labels,
            orbital_counts = orbital_counts,
            fractional_atom_positions = fractional_positions,
            position_origin = position_source,
            admitted_operators = operator_scope == :hamiltonian_overlap_position ?
                                 (:hamiltonian, :overlap, :position) :
                                 (:hamiltonian, :overlap),
            raw_position_translation_defect_angstrom = raw_position_defect,
            position_operator_admitted = operator_scope == :hamiltonian_overlap_position,
            hamiltonian_partner_norm = :absolute_frobenius_ev,
            overlap_partner_norm = :absolute_frobenius_dimensionless,
            position_translation_norm = :absolute_max_entry_angstrom,
            hamiltonian_representation_tolerance_ev = model.hamiltonian_representation_tolerance_ev,
            overlap_representation_tolerance = model.overlap_representation_tolerance,
            position_translation_tolerance_angstrom = model.position_translation_tolerance_angstrom,
            chemical_potential_hartree = raw.chemical_potential_hartree,
            electronic_temperature_record = raw.electronic_temperature,
            electronic_temperature_record_unit = "UNINTERPRETED_UPSTREAM_E_TEMP",
            source_provenance_schema = "wanniernlqg.native-source-lifetime/2",
            file_identity = scientific_file_identity(source_identity),
        ),
    )
    isequal(scientific_file_state(filename), source_identity) ||
        throw(ArgumentError("LOCALIZED_INPUT_CHANGED_DURING_IMPORT"))
    return input
end
