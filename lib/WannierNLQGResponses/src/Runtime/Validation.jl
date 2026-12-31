# Use the same single-point contract before and after lowering public parameters.
function _validate_slice_energy_count(quantity, calculation, axis)
    calculation == :kslice && length(axis) != 1 || return nothing
    n = length(axis)
    code, field_hint, example_hint =
        quantity == :spin_hall_conductivity ?
        (
            "SPIN_HALL_KSLICE_REQUIRES_SINGLE_FERMI_ENERGY",
            "fermi_energies_ev",
            "fermi_energies_ev = [0.0]",
        ) :
        quantity == :ac_spin_hall_conductivity ?
        (
            "AC_SPIN_HALL_KSLICE_REQUIRES_SINGLE_PHOTON_ENERGY",
            "photon_energies_ev",
            "photon_energies_ev = [0.5]",
        ) :
        quantity == :intrinsic_ahc ?
        (
            "INTRINSIC_HALL_KSLICE_REQUIRES_SINGLE_FERMI_ENERGY",
            "fermi_energies_ev",
            "fermi_energies_ev = [0.0]",
        ) :
        quantity == :linear_optical_response ?
        (
            "LINEAR_OPTICAL_KSLICE_REQUIRES_SINGLE_PHOTON_ENERGY",
            "photon_energies_ev",
            "photon_energies_ev = [0.5]",
        ) :
        quantity in BERRY_MULTIPOLE_QUANTITIES ?
        (
            "BERRY_MULTIPOLE_KSLICE_REQUIRES_SINGLE_FERMI_ENERGY",
            "fermi_energies_ev",
            "fermi_energies_ev = [0.0]",
        ) : error("Unknown single-energy contract for $quantity")
    throw(
        ArgumentError(
            "$(code): KSlice $(quantity) accepts exactly one $(field_hint) entry (for example $(example_hint); got $(n)); pass a single-element array or switch to BZMesh sampling.",
        ),
    )
end

# Validate one explicit state group before the loaded model supplies its band count.
function _validate_single_state_group(selection)
    selection == -1 && return nothing
    selection isa Tuple &&
    length(selection) == 1 &&
    only(selection) isa AbstractVector{<:Integer} || throw(
        ArgumentError("This response requires omitted groups or exactly one explicit state group."),
    )
    group = only(selection)
    !isempty(group) &&
    all(i -> !(i isa Bool) && i > 0, group) &&
    length(unique(group)) == length(group) ||
        throw(ArgumentError("A state group must contain distinct positive band indices."))
    return nothing
end

"""
Validate task combinations, geometry, numerical controls, Fourier settings and output options; return normalized task specifications.

Reject unsupported or contradictory settings before numerical computation; the configuration object is not mutated.
"""
function validate_config(cfg::EffectiveTaskConfig)
    specs = normalize_task_specs(cfg)
    for spec in specs
        spec.calculation == :kslice || continue
        if spec.quantity in (:linear_optical_response, :ac_spin_hall_conductivity)
            _validate_slice_energy_count(spec.quantity, spec.calculation, cfg.photon_energies)
        elseif spec.quantity in
               (:intrinsic_ahc, :spin_hall_conductivity, BERRY_MULTIPOLE_QUANTITIES...)
            _validate_slice_energy_count(spec.quantity, spec.calculation, cfg.fermi_energies)
        end
    end
    if any(s->s.quantity==:intrinsic_ahc, specs)
        cfg.integration_algorithm isa UniformIntegration ||
            throw(ArgumentError("intrinsic_ahc first version requires uniform integration"))
        iszero(cfg.temperature) || throw(ArgumentError("INTRINSIC_HALL_REQUIRES_ZERO_TEMPERATURE"))
        _validate_single_state_group(cfg.band_selection)
        cfg.native_model_input isa NonorthogonalLocalizedInput &&
            any(s->s.quantity==:intrinsic_ahc && s.method==:projector, specs) &&
            throw(ArgumentError("NONORTHOGONAL_PROJECTOR_RESPONSE_UNSUPPORTED"))
    end
    if any(s -> s.quantity in SPIN_HALL_QUANTITIES, specs)
        shc_quantity = only(specs).quantity
        cfg.integration_algorithm isa UniformIntegration ||
            throw(ArgumentError("$shc_quantity requires UniformIntegration"))
        cfg.integration_bounds === nothing ||
            throw(ArgumentError("$shc_quantity requires BZMesh or KSlice sampling"))
        cfg.band_selection == -1 ||
            throw(ArgumentError("$shc_quantity currently defines only the total response"))
        cfg.native_model_input isa NonorthogonalLocalizedInput && throw(
            ArgumentError(
                "NONORTHOGONAL_SPIN_HALL_UNSUPPORTED: $shc_quantity currently requires an orthogonal Wannier or native spin model",
            ),
        )
        cfg.spin_hall === nothing && throw(ArgumentError("$shc_quantity requires SpinHallSettings"))
        (nonzero_photon_momentum(cfg.photon_momentum) || cfg.photon_momentum_path !== nothing) &&
            throw(ArgumentError("$shc_quantity is a q=0 calculation"))
        shc_settings = something(cfg.spin_hall)
        shc_settings.input_semantics in (:complete_spin_velocity, :defined_finite_model) ||
            throw(ArgumentError("unsupported $shc_quantity input_semantics"))
        shc_calc = specs[1].calculation
        if shc_calc == :kslice
            cfg.spatial_dimension in (2, 3) || throw(
                ArgumentError(
                    "SPIN_HALL_KSLICE_DIMENSION_INVALID: $shc_quantity KSlice requires spatial_dimension in (2, 3); got $(cfg.spatial_dimension)",
                ),
            )
        elseif shc_calc == :integral
            mesh_len = length(cfg.k_mesh)
            if cfg.spatial_dimension == 1
                mesh_len == 1 || throw(
                    ArgumentError(
                        "SPIN_HALL_SAMPLING_DIMENSION_MISMATCH: 1D $shc_quantity BZMesh requires a 1-entry k_mesh=(nk1,); got k_mesh=$(cfg.k_mesh)",
                    ),
                )
            elseif cfg.spatial_dimension == 2
                mesh_len == 2 || throw(
                    ArgumentError(
                        "SPIN_HALL_SAMPLING_DIMENSION_MISMATCH: 2D $shc_quantity BZMesh requires a 2-entry k_mesh=(nk1,nk2); got k_mesh=$(cfg.k_mesh)",
                    ),
                )
            elseif cfg.spatial_dimension == 3
                mesh_len in (2, 3) || throw(
                    ArgumentError(
                        "SPIN_HALL_SAMPLING_DIMENSION_MISMATCH: 3D $shc_quantity BZMesh requires a 2- or 3-entry k_mesh; got k_mesh=$(cfg.k_mesh)",
                    ),
                )
            else
                throw(
                    ArgumentError(
                        "Invalid spatial_dimension=$(cfg.spatial_dimension); expected 1, 2, or 3.",
                    ),
                )
            end
        end
        if cfg.native_model_input !== nothing
            phys_dim = native_physical_dimension(cfg.native_model_input)
            if phys_dim < 3
                cfg.spatial_dimension == phys_dim || throw(
                    ArgumentError(
                        "SPIN_HALL_NATIVE_DIMENSION_MISMATCH: direct $(phys_dim)D native model requires spatial_dimension=$(phys_dim) for $shc_quantity; got spatial_dimension=$(cfg.spatial_dimension)",
                    ),
                )
                shc_calc == :kslice &&
                    phys_dim < 2 &&
                    throw(
                        ArgumentError(
                            "SPIN_HALL_KSLICE_DIMENSION_INVALID: 1D native model does not support 2D KSlice sampling",
                        ),
                    )
            end
        end
        if shc_quantity == :spin_hall_conductivity
            validate_fermi_energies(cfg.fermi_energies)
            _validate_occupation_values(first(cfg.fermi_energies), cfg.temperature)
            isfinite(shc_settings.broadening_ev) && shc_settings.broadening_ev >= 0.0 || throw(
                ArgumentError(
                    "DC spin_hall_conductivity broadening_ev must be finite and nonnegative",
                ),
            )
        else
            _validate_occupation_values(cfg.fermi_energy, cfg.temperature)
            !isempty(cfg.photon_energies) &&
            all(x -> isfinite(x) && x >= 0.0, cfg.photon_energies) || throw(
                ArgumentError(
                    "ac_spin_hall_conductivity requires nonempty finite nonnegative photon_energies",
                ),
            )
            isfinite(shc_settings.broadening_ev) && shc_settings.broadening_ev > 0.0 || throw(
                ArgumentError(
                    "ac_spin_hall_conductivity requires strictly positive finite broadening_ev",
                ),
            )
        end
    end
    if cfg.integration_algorithm isa UniformIntegration &&
       cfg.integration_algorithm.region_quadrature != :midpoint
        cfg.integration_bounds !== nothing && all(s -> s.calculation == :integral, specs) ||
            throw(ArgumentError("explicit region_quadrature requires an Integral KRegion task"))
    end
    if cfg.integration_affine_region !== nothing
        cfg.integration_algorithm isa UniformIntegration ||
            throw(ArgumentError("affine KRegion currently requires UniformIntegration"))
        length(cfg.k_mesh) == affine_dimension(cfg.integration_affine_region) &&
        all(n -> 0 < n <= 2^52 - 1, cfg.k_mesh) || throw(
            ArgumentError(
                "affine KRegion requires positive midpoint counts matching the basis dimension",
            ),
        )
        foldl(Base.checked_mul, cfg.k_mesh)
        cfg.integration_bounds == cartesian_affine_bounds(cfg.integration_affine_region) ||
            throw(ArgumentError("affine enclosing bounds must match its declared geometry"))
    end
    full_domain_execution =
        cfg.integration_bounds !== nothing || cfg.integration_algorithm isa HAdaptiveCubature
    if cfg.integration_bounds !== nothing
        lowercase(cfg.fourier_backend) in ("direct", "auto") || throw(
            ArgumentError(
                "KRegion currently supports Direct evaluation; use fourier_backend=direct or auto instead of mixed",
            ),
        )
    end
    if cfg.integration_algorithm isa HAdaptiveCubature
        length(specs) == 1 || throw(
            ArgumentError(
                "adaptive integration retains one response tensor/tree/budget per task; use independent TaskSpec objects",
            ),
        )
        all(spec -> spec.calculation == :integral, specs) ||
            throw(ArgumentError("adaptive integration consumes Integral point providers"))
        lowercase(cfg.fourier_backend) in ("direct", "auto") || throw(
            ArgumentError(
                "arbitrary adaptive nodes use Direct evaluation; explicit Mixed requires a regular commensurate grid",
            ),
        )
        validate_integration_budget(response_integration_domain(cfg), cfg.integration_algorithm)
        cfg.temperature>0 || throw(
            ArgumentError("first adaptive response evaluator requires finite positive temperature"),
        )
        cfg.broadening>0 || throw(
            ArgumentError("first adaptive response evaluator requires finite positive broadening"),
        )
        nonzero_photon_momentum(cfg.photon_momentum) &&
            throw(ArgumentError("adaptive response evaluator supports q=0"))
    elseif !(cfg.integration_algorithm isa UniformIntegration)
        throw(
            ArgumentError("unsupported integration algorithm $(typeof(cfg.integration_algorithm))"),
        )
    end
    if any(
        spec->spec.quantity in
              (:linear_transport, :linear_optical_response, :orbital_magnetization),
        specs,
    )
        cfg.spatial_dimension==3 || error("New response tasks require spatial_dimension=3")
        if any(spec -> spec.quantity in (:linear_transport, :linear_optical_response), specs)
            cfg.band_selection == -1 ||
                error("This response currently defines only the total response")
        else
            _validate_single_state_group(cfg.band_selection)
        end
    end
    normalize_wannier_center_convention(cfg.wannier_center_convention)
    _response_symmetry_policy(cfg.response_symmetry_policy)
    response_symmetry_kmesh_mode = _response_symmetry_kmesh_mode(cfg.response_symmetry_kmesh_mode)
    (cfg.response_output_digits === nothing || 7 <= cfg.response_output_digits <= 17) || error(
        "Invalid response_output_digits=$(cfg.response_output_digits); expected an integer from 7 through 17.",
    )
    using_operator_bundle =
        cfg.real_space_operator_bundle_file !== nothing &&
        !isempty(strip(something(cfg.real_space_operator_bundle_file, "")))

    validate_fourier_configuration(cfg)

    if any(n -> n <= 0, cfg.k_mesh)
        error("Invalid k_mesh=$(cfg.k_mesh); all entries must be positive.")
    end
    if cfg.spatial_dimension < 1 || cfg.spatial_dimension > 3
        error("Invalid spatial_dimension=$(cfg.spatial_dimension); expected 1, 2, or 3.")
    end
    calculation = specs[1].calculation
    validate_k_mesh_for_calculation(cfg.k_mesh, calculation, cfg.spatial_dimension)
    band_structure = all(
        spec -> begin
            definition = task_definition(spec.quantity, spec.method, spec.calculation)
            definition !== nothing && definition.executor == EXECUTOR_BAND_STRUCTURE
        end,
        specs,
    )
    if calculation == :kpath
        Symbol(_canonical_key(cfg.fourier_backend)) == :direct || error(
            "K-path calculation requires fourier_backend=\"direct\"; arbitrary paths do not support Mixed/Auto FFT.",
        )
        cfg.NKdiv === nothing && cfg.NKFFT === nothing || error(
            "K-path calculation forbids NKdiv/NKFFT because a path is not a uniform FFT mesh.",
        )
        validate_kpath_config(cfg)
    elseif !isempty(cfg.kpath_nodes) ||
           !isempty(cfg.kpoints_per_segment) ||
           cfg.band_hermiticity_tolerance != 1.0e-10
        error(
            "kpath_nodes, kpoints_per_segment, and Band Hermiticity controls " *
            "are valid only for K-path calculation.",
        )
    end
    if band_structure
        isfinite(cfg.fermi_energy) || error("Band energy reference fermi_energy must be finite.")
        isfinite(cfg.band_hermiticity_tolerance) && cfg.band_hermiticity_tolerance >= 0.0 ||
            error("band_hermiticity_tolerance must be finite and nonnegative.")
    end
    isfinite(cfg.wigner_seitz_tolerance) && cfg.wigner_seitz_tolerance > 0.0 ||
        error("wigner_seitz_tolerance must be finite and positive.")
    cfg.wigner_seitz_search_size > 0 || error("wigner_seitz_search_size must be positive.")
    replica_policy = Symbol(_canonical_key(cfg.real_space_replica_policy))
    replica_policy in (:auto, :input, :minimum_distance) || error(
        "real_space_replica_policy=$(repr(cfg.real_space_replica_policy)) is invalid; use \"auto\", \"input\", or \"minimum_distance\".",
    )
    cfg.wsvec_file === nothing ||
        !isempty(strip(something(cfg.wsvec_file))) ||
        error("wsvec_file must be nothing or a non-empty path.")
    cfg.mp_grid === nothing ||
        all(>(0), something(cfg.mp_grid)) ||
        error("mp_grid entries must be positive; got $(cfg.mp_grid).")
    if response_symmetry_kmesh_mode == :full
        if cfg.response_symmetry_report_enabled
            cfg.response_symmetry_file === nothing && error(
                "response_symmetry_kmesh_mode=\"full\" with " *
                "response_symmetry_report_enabled=true requires response_symmetry_file.",
            )
        elseif cfg.response_symmetry_file !== nothing
            error(
                "response_symmetry_kmesh_mode=\"full\" with " *
                "response_symmetry_report_enabled=false requires response_symmetry_file=nothing; " *
                "enable the report tag before supplying a symmetry artifact.",
            )
        end
    end
    if cfg.response_symmetry_file !== nothing
        isempty(strip(something(cfg.response_symmetry_file))) &&
            error("response_symmetry_file must be nothing or a non-empty path.")
        cfg.native_model_input isa NonorthogonalLocalizedInput && error(
            "response_symmetry_file is unsupported for nonorthogonal localized models; run on the full mesh.",
        )
        calculation in (:integral, :kslice) || error(
            "response_symmetry_file is supported only for Integral or K-slice response tasks.",
        )
        all_photon_drag = all(
            spec ->
                spec.quantity in (:photon_drag_shift_current, :photon_drag_injection_current),
            specs,
        )
        if !all_photon_drag &&
           (nonzero_photon_momentum(cfg.photon_momentum) || cfg.photon_momentum_path !== nothing)
            error(
                "response_symmetry_file supports finite photon_momentum only for Photon_Drag_Shift_Current / Photon_Drag_Injection_Current; got photon_momentum=$(cfg.photon_momentum).",
            )
        end
        for spec in specs
            key = (spec.quantity, spec.method, spec.calculation)
            key in RESPONSE_SYMMETRY_SUPPORTED_TASKS ||
                error("response_symmetry_file does not support task $(spec.label).")
        end
        if response_symmetry_kmesh_mode == :reduced &&
           calculation == :integral &&
           cfg.integration_bounds === nothing &&
           any(spec -> spec.quantity in (:intrinsic_ahc, :orbital_magnetization), specs) &&
           cfg.band_selection != -1
            throw(
                ArgumentError(
                    "Response symmetry IBZ reduction for intrinsic_ahc/orbital_magnetization requires band_selection=-1 (all bands) or kmesh_mode=\"full\".",
                ),
            )
        end
    end
    band_structure || validate_config_cartesian_indices(cfg, specs)
    if cfg.band_window_size != -1 && cfg.band_window_size <= 0
        error(
            "Invalid band_window_size=$(cfg.band_window_size); use a positive value or -1 for all bands.",
        )
    end
    if cfg.finite_difference_step <= 0
        error(
            "Invalid finite_difference_step=$(cfg.finite_difference_step); expected a positive finite-difference step.",
        )
    end
    if cfg.degeneracy_threshold < 0
        error(
            "Invalid degeneracy_threshold=$(cfg.degeneracy_threshold); expected a non-negative threshold.",
        )
    end
    if cfg.spin_enabled
        isempty(cfg.spin_file) && error("spin_enabled=true requires spin_file.")
        isempty(cfg.checkpoint_file) && error("spin_enabled=true requires checkpoint_file.")
    end
    if any(spec -> is_zeeman_interband_quantum_geometry_quantity(spec.quantity), specs) &&
       !cfg.spin_enabled &&
       !using_operator_bundle &&
       cfg.native_model_input === nothing
        error(
            "Zeeman interband quantum geometry requires either a spin-capable operator bundle or spin_enabled=true with spin_file and checkpoint_file.",
        )
    end
    if any(spec -> spec.quantity in SPIN_HALL_QUANTITIES, specs) &&
       cfg.spin_hall !== nothing &&
       cfg.spin_hall.input_semantics == :defined_finite_model &&
       !cfg.spin_enabled &&
       !using_operator_bundle &&
       cfg.native_model_input === nothing
        error(
            "defined_finite_model spin_hall_conductivity requires a spin-capable operator bundle, a native spin model, or spin_enabled=true with spin_file and checkpoint_file.",
        )
    end
    if any(spec -> spec.quantity == :shift_vector && spec.method == :wilson_loop, specs) &&
       nonzero_photon_momentum(cfg.photon_momentum)
        error(
            "Wilson_Loop Shift_Vector K-slice supports only photon_momentum=(0.0, 0.0, 0.0); got photon_momentum=$(cfg.photon_momentum).",
        )
    end
    if any(
        spec -> spec.quantity == :quantum_hermitian_connection && spec.method == :wilson_loop,
        specs,
    ) && nonzero_photon_momentum(cfg.photon_momentum)
        error(
            "Wilson_Loop Quantum_Hermitian_Connection K-slice supports only photon_momentum=(0.0, 0.0, 0.0); got photon_momentum=$(cfg.photon_momentum).",
        )
    end
    cfg.progress_percent_interval === nothing ||
        1 <= cfg.progress_percent_interval <= 100 ||
        error(
            "Invalid progress_percent_interval=$(cfg.progress_percent_interval); use nothing for environment/default behavior or an integer from 1 through 100.",
        )
    progress_verbosity_symbol(cfg.progress_verbosity)

    if any(spec -> spec.quantity == :shift_spin_current, specs) &&
       cfg.denominator_regularization <= 0.0
        error(
            "Shift_Spin_Current requires denominator_regularization > 0 because its interband energy weight contains (Delta_nm^2 + sc_eta^2)^(-2).",
        )
    end

    if calculation == :kslice
        if any(
            spec -> spec.quantity in (
                :shift_current,
                :photon_drag_shift_current,
                :injection_current,
                :injection_spin_current,
                :shift_spin_current,
                :photon_drag_injection_current,
            ),
            specs,
        ) && length(cfg.photon_energies) != 1
            error(
                "K-slice tasks for current responses expect exactly one optical energy in photon_energies, got length=$(length(cfg.photon_energies)).",
            )
        end
    elseif any(
        spec -> spec.quantity in (
            :shift_current,
            :photon_drag_shift_current,
            :injection_current,
            :injection_spin_current,
            :shift_spin_current,
            :photon_drag_injection_current,
        ),
        specs,
    ) && isempty(cfg.photon_energies)
        error("Integral current-response tasks require a non-empty photon_energies vector.")
    end

    if any(spec -> spec.quantity == :second_harmonic_generation, specs)
        cfg.spatial_dimension == 3 || error(
            "SHG uses three Cartesian axes; use spatial_dimension=3, including for planar sampling.",
        )
        cfg.band_window_size == -1 || error("SHG requires all intermediate bands.")
        all(isfinite, cfg.photon_energies) &&
        all(>=(0), cfg.photon_energies) &&
        !isempty(cfg.photon_energies) || error("Invalid SHG energy grid")
        calculation == :kslice &&
            length(cfg.photon_energies) != 1 &&
            error("SHG K-slice requires one energy")
    end
    return specs
end

"""Validate one normalized reciprocal-space path independently of the task using it."""
function validate_kpath_config(cfg::EffectiveTaskConfig)
    length(cfg.kpath_nodes) >= 2 ||
        error("K-path calculation requires at least two kpath_nodes entries.")
    !isempty(cfg.kpath_branches) &&
    all(range -> length(range) >= 2, cfg.kpath_branches) &&
    reduce(vcat, collect.(cfg.kpath_branches)) == collect(eachindex(cfg.kpath_nodes)) ||
        error("KPath branches must partition the nodes into connected chains.")
    segment_count = sum(range -> length(range) - 1, cfg.kpath_branches)
    length(cfg.kpoints_per_segment) == segment_count || error(
        "kpoints_per_segment length=$(length(cfg.kpoints_per_segment)) must equal segment_count=$(segment_count).",
    )
    all(>=(2), cfg.kpoints_per_segment) ||
        error("Every kpoints_per_segment entry must be at least 2; got $(cfg.kpoints_per_segment).")
    isfinite(cfg.wigner_seitz_tolerance) && cfg.wigner_seitz_tolerance > 0.0 ||
        error("wigner_seitz_tolerance must be finite and positive.")
    cfg.wigner_seitz_search_size > 0 || error("wigner_seitz_search_size must be positive.")
    policy = Symbol(_canonical_key(cfg.real_space_replica_policy))
    policy in (:auto, :input, :minimum_distance) || error(
        "real_space_replica_policy=$(repr(cfg.real_space_replica_policy)) is invalid; use \"auto\", \"input\", or \"minimum_distance\".",
    )
    cfg.mp_grid === nothing ||
        all(>(0), something(cfg.mp_grid)) ||
        error("mp_grid entries must be positive; got $(cfg.mp_grid).")
    for (index, (label, coordinate)) in enumerate(cfg.kpath_nodes)
        isempty(strip(label)) && error("kpath_nodes entry $(index) label must not be empty.")
        all(isfinite, coordinate) ||
            error("kpath_nodes entry $(index) contains non-finite fractional coordinates.")
        if index > 1 && !any(range -> first(range) == index, cfg.kpath_branches)
            previous = cfg.kpath_nodes[index - 1][2]
            maximum(abs(coordinate[axis] - previous[axis]) for axis in 1:3) > 1.0e-14 ||
                error("kpath_nodes entries $(index - 1) and $(index) define a zero-length segment.")
        end
    end
    return nothing
end

const LEGACY_FOURIER_CONFIGURATION_ENV =
    ("WANNIERNLQG_FOURIER_BACKEND", "WANNIERNLQG_MIXED_NKDIV", "WANNIERNLQG_MIXED_NKFFT")

"""
Accept an absent factor or positive mesh-compatible one/two/three-entry factors; reject incompatible lengths and nonpositive entries.
"""
function validate_fourier_factor(name::AbstractString, value, k_mesh)
    value === nothing && return nothing
    length(value) in (1, 2, 3) ||
        error("$(name) must contain one, two, or three positive integers.")
    all(>(0), value) || error("$(name) entries must be positive; got $(value).")
    length(value) == length(k_mesh) ||
        (length(value) > length(k_mesh) && all(==(1), value[(length(k_mesh) + 1):end])) ||
        error("$(name)=$(value) is incompatible with k_mesh=$(k_mesh).")
    return nothing
end

"""
Reject retired environment overrides and incompatible explicit Mixed-FFT factors before execution.

Require accepted backend spelling and exact factor divisibility/product against the configured k mesh.
"""
function validate_fourier_configuration(cfg::EffectiveTaskConfig)
    legacy = String[name for name in LEGACY_FOURIER_CONFIGURATION_ENV if haskey(ENV, name)]
    isempty(legacy) || error(
        "Legacy Mixed-FFT environment configuration is no longer supported: " *
        join(legacy, ", ") *
        ". Set EffectiveTaskConfig(fourier_backend=\"direct|mixed|auto\", NKdiv=..., NKFFT=...).",
    )
    backend = Symbol(_canonical_key(cfg.fourier_backend))
    backend in (:mixed, :direct, :auto) || error(
        "fourier_backend=$(repr(cfg.fourier_backend)) is invalid; use \"direct\", \"mixed\", or \"auto\".",
    )
    if backend == :direct && (cfg.NKdiv !== nothing || cfg.NKFFT !== nothing)
        error(
            "fourier_backend=$(repr(cfg.fourier_backend)) forbids NKdiv/NKFFT. " *
            "Use fourier_backend=\"mixed\" for explicit or inferred Mixed-FFT factors.",
        )
    end
    validate_fourier_factor("NKdiv", cfg.NKdiv, cfg.k_mesh)
    validate_fourier_factor("NKFFT", cfg.NKFFT, cfg.k_mesh)
    if backend == :mixed && cfg.NKdiv === nothing && cfg.NKFFT === nothing
        error("fourier_backend=\"mixed\" requires at least one explicit factor: NKdiv or NKFFT.")
    end
    mesh = ntuple(axis -> axis <= length(cfg.k_mesh) ? cfg.k_mesh[axis] : 1, 3)
    nkdiv =
        cfg.NKdiv === nothing ? nothing :
        ntuple(axis -> axis <= length(cfg.NKdiv) ? cfg.NKdiv[axis] : 1, 3)
    nkfft =
        cfg.NKFFT === nothing ? nothing :
        ntuple(axis -> axis <= length(cfg.NKFFT) ? cfg.NKFFT[axis] : 1, 3)
    if nkdiv !== nothing && nkfft !== nothing
        product = ntuple(axis -> nkdiv[axis] * nkfft[axis], 3)
        product == mesh || error("NKdiv*NKFFT=$(product) does not equal k_mesh=$(mesh).")
    elseif nkdiv !== nothing
        all(mesh[axis] % nkdiv[axis] == 0 for axis in 1:3) ||
            error("NKdiv=$(nkdiv) must divide k_mesh=$(mesh) exactly.")
    elseif nkfft !== nothing
        all(mesh[axis] % nkfft[axis] == 0 for axis in 1:3) ||
            error("NKFFT=$(nkfft) must divide k_mesh=$(mesh) exactly.")
    end
    return nothing
end

"""
Require two mesh entries for k slices and compatible one/two/three-dimensional integral meshes.

Sampling dimension is independent of tensor axes; three-entry meshes require dimension three.
"""
function validate_k_mesh_for_calculation(
    k_mesh::Union{NTuple{1, Int}, NTuple{2, Int}, NTuple{3, Int}},
    calculation::Symbol,
    spatial_dimension::Int,
)
    if calculation == :kslice
        length(k_mesh) == 2 ||
            error("K-slice requires two-entry k_mesh=(nk1,nk2); got k_mesh=$(k_mesh).")
    elseif calculation == :integral
        length(k_mesh) in (1, 2, 3) || error(
            "Integral requires k_mesh=(nk1,), (nk1,nk2), or (nk1,nk2,nk3); got k_mesh=$(k_mesh).",
        )
        if length(k_mesh) == 3 && spatial_dimension != 3
            error(
                "Integral with three-entry k_mesh=$(k_mesh) requires spatial_dimension=3; got spatial_dimension=$(spatial_dimension).",
            )
        end
    end
    return nothing
end

# Return the public spelling used in short-label scope errors.
short_label_calculation_name(calculation::Symbol) =
    calculation == :kslice ? "K-slice" : calculation == :kpath ? "K-path" : "Integral"

# Require a short label to be used with the calculation registered for that label.
function validate_quantity_short_label_calculation(
    requested_quantity::AbstractString,
    quantity::Symbol,
    calculation::Symbol,
)
    # SHG is the public quantity name for both supported sampling geometries.
    quantity in (:second_harmonic_generation, :third_harmonic_generation) &&
        uppercase(strip(requested_quantity)) in ("SHG", "THG") &&
        return nothing
    definition = quantity_short_label_definition(requested_quantity)
    definition === nothing && return nothing

    registered_calculation = calculation_symbol(definition.calculation)
    registered_calculation == calculation && return nothing

    replacement = _find_quantity_short_label(quantity, calculation)
    if replacement === nothing
        error(
            "Short label=\"$(requested_quantity)\" is valid only for $(short_label_calculation_name(registered_calculation)); " *
            "$(canonical_quantity_name(quantity)) has no $(short_label_calculation_name(calculation)) task.",
        )
    end
    error(
        "Short label=\"$(requested_quantity)\" is valid only for $(short_label_calculation_name(registered_calculation)); " *
        "use quantity=\"$(replacement)\" for $(short_label_calculation_name(calculation)).",
    )
end

"""
Resolve requested task tuples through the registry into ordered `NormalizedTaskSpec` values, validating supported combinations and bundle compatibility.
"""
function normalize_task_specs(cfg::EffectiveTaskConfig)
    isempty(cfg.tasks) && error(
        "EffectiveTaskConfig.tasks must contain at least one (quantity, method, calculation) or (quantity, calculation) tuple.",
    )

    specs = NormalizedTaskSpec[]
    seen = Set{Tuple{Symbol, Symbol, Symbol}}()
    calculation_ref = nothing

    for requested in cfg.tasks
        requested_tuple = normalize_requested_task_tuple(requested)
        calculation = normalize_calculation(requested_tuple[length(requested_tuple) == 2 ? 2 : 3])
        quantity = normalize_quantity(requested_tuple[1])
        validate_quantity_short_label_calculation(requested_tuple[1], quantity, calculation)
        if length(requested_tuple) == 2
            method = infer_single_supported_method(quantity, calculation)
        else
            method = normalize_method(requested_tuple[2])
        end

        if quantity == :photon_drag_shift_current && method == :wilson_loop
            runtime_notice(
                "quantity=\"Photon_Drag_Shift_Current\" uses the finite-q geometric-loop theory; overriding method=\"Wilson_Loop\" to method=\"Geometric_Loop\".",
            )
            method = :geometric_loop
        end
        if quantity == :injection_current && nonzero_photon_momentum(cfg.photon_momentum)
            runtime_notice(
                "quantity=\"Injection_Current\" is a length-gauge q=0 calculation; ignoring requested photon_momentum=$(cfg.photon_momentum).",
            )
        end
        if quantity in (:injection_spin_current, :shift_spin_current) &&
           nonzero_photon_momentum(cfg.photon_momentum)
            runtime_notice(
                "quantity=\"$(canonical_quantity_name(quantity))\" is a length-gauge q=0 calculation; ignoring requested photon_momentum=$(cfg.photon_momentum).",
            )
        end

        if isnothing(calculation_ref)
            calculation_ref = calculation
        elseif calculation != calculation_ref
            mixed_calculations = Set((calculation_ref, calculation))
            if :kpath in mixed_calculations
                error(
                    "K-path tasks cannot be mixed with Integral or K-slice tasks in one EffectiveTaskConfig; got $(calculation_ref) and $(calculation).",
                )
            end
            error(
                "Mixed Integral and K-slice tasks are not supported in one EffectiveTaskConfig; got $(calculation_ref) and $(calculation).",
            )
        end

        task = select_task(quantity, method, calculation)
        key = (quantity, method, calculation)
        if key in seen
            error(
                "Duplicate task after normalization: $(task_label(quantity, method, calculation)).",
            )
        end
        push!(seen, key)
        push!(
            specs,
            NormalizedTaskSpec(
                quantity,
                method,
                calculation,
                task,
                requested_tuple,
                task_label(quantity, method, calculation),
            ),
        )
    end

    return specs
end

"""
Copy a two- or three-entry tuple of strings into concrete String values; reject other shapes or nonstring fields.
"""
function normalize_requested_task_tuple(requested)
    if !(requested isa Tuple)
        error("Invalid task=$(requested); expected a tuple of strings.")
    end
    if length(requested) != 2 && length(requested) != 3
        error(
            "Invalid task=$(requested); expected (quantity, calculation) or (quantity, method, calculation).",
        )
    end
    if any(value -> !(value isa AbstractString), requested)
        error("Invalid task=$(requested); all task fields must be strings.")
    end
    return ntuple(i -> String(requested[i]), length(requested))
end

"""
Return registered methods for a normalized quantity/calculation pair in stable registry order.
"""
function supported_methods(quantity::Symbol, calculation::Symbol)
    return registry_supported_methods(quantity, calculation)
end

"""
Format supported method display names as a quoted comma-separated list for input errors.
"""
function method_list_text(methods::Vector{Symbol})
    return join(["\"" * canonical_method_name(method) * "\"" for method in methods], ", ")
end

"""
Return the sole registered method, or raise an error for unsupported/ambiguous omitted-method requests.
"""
function infer_single_supported_method(quantity::Symbol, calculation::Symbol)
    methods = supported_methods(quantity, calculation)
    if length(methods) == 1
        return methods[1]
    elseif isempty(methods)
        error(
            "Unsupported combination: $(canonical_quantity_name(quantity)) + $(canonical_calculation_name(calculation)) is not defined.",
        )
    end
    error(
        "Method omitted for $(canonical_quantity_name(quantity)) + $(canonical_calculation_name(calculation)); choose one of $(method_list_text(methods)).",
    )
end

"""
Return the public tensor rank required by a task, including four-axis spin-current and curvature cases.
"""
function expected_cidx_rank(spec::NormalizedTaskSpec)
    spec.quantity in
    (:jerk_current, :third_harmonic_generation, :berry_curvature_quadrupole_conductivity) &&
        return 4
    spec.quantity in (:intrinsic_ahc, :linear_transport, :linear_optical_response) && return 2
    spec.quantity==:orbital_magnetization && return 1
    if is_rank2_real_only_kslice_quantity(spec.quantity)
        return 2
    elseif is_rank4_target_group_real_kslice_quantity(spec.quantity) ||
           spec.quantity == :hermitian_curvature_tensor
        return 4
    elseif spec.quantity in (:injection_spin_current, :shift_spin_current)
        return 4
    end
    return 3
end

"""
Return per-axis Cartesian bounds, retaining three spin components even when spatial dimension is reduced.
"""
function tensor_axis_limits(spec::NormalizedTaskSpec, spatial_dimension::Int)
    if spec.quantity in SPIN_HALL_QUANTITIES
        return Int[spatial_dimension, spatial_dimension, 3]
    elseif spec.quantity in (:injection_spin_current, :shift_spin_current)
        return Int[spatial_dimension, 3, spatial_dimension, spatial_dimension]
    elseif is_zeeman_interband_quantum_geometry_quantity(spec.quantity)
        return Int[spatial_dimension, 3]
    end
    return fill(spatial_dimension, expected_cidx_rank(spec))
end

"""
Test whether every task is a conventional integrated charge/spin current, the permitted mixed-rank tensor bundle.
"""
function is_mixed_rank_integral_current_bundle(specs::Vector{NormalizedTaskSpec})
    quantities = (:shift_current, :injection_current, :injection_spin_current, :shift_spin_current)
    return all(
        spec ->
            spec.calculation == :integral &&
            spec.method == :conventional &&
            spec.quantity in quantities,
        specs,
    )
end

"""
Reject incompatible bundle tensor ranks or per-axis limits, except the explicit mixed-rank conventional integral-current case.
"""
function validate_config_cartesian_indices(
    cfg::EffectiveTaskConfig,
    specs::Vector{NormalizedTaskSpec},
)
    ranks = unique(expected_cidx_rank.(specs))
    if length(ranks) != 1
        is_mixed_rank_integral_current_bundle(specs) && return nothing
        error(
            "Mixed tasks require incompatible tensor_indices ranks: got $(ranks). Split rank-2 tasks such as Berry_Curvature/Quantum_Metric/Interband_Berry_Curvature/Interband_Quantum_Metric/Zeeman_Interband_Berry_Curvature/Zeeman_Interband_Quantum_Metric, rank-3 tensor tasks such as Berry_Curvature_Dipole/Quantum_Metric_Dipole/Quantum_Christoffel_Symbol, and rank-4 tensor tasks such as Hermitian_Curvature_Tensor/Berry_Curvature_Quadrupole/Quantum_Metric_Quadrupole into separate EffectiveTaskConfig runs.",
        )
    end
    limits = unique(Tuple(tensor_axis_limits(spec, cfg.spatial_dimension)) for spec in specs)
    length(limits) == 1 ||
        error("Mixed tasks require incompatible tensor_indices axis limits: got $(limits).")
    normalize_cartesian_indices(cfg.tensor_indices, collect(first(limits)), "tensor_indices")
    return nothing
end

"""
Return the registry task key for a supported normalized combination; otherwise raise its specific public validation error.
"""
function select_task(quantity::Symbol, method::Symbol, calculation::Symbol)
    definition = task_definition(quantity, method, calculation)
    definition !== nothing && return definition.task

    # These messages predate the registry and are part of the public validation
    # contract. Legal routing above has one source of truth; this cold error path
    # deliberately preserves the exact historical diagnostics.
    if quantity == :quantum_hermitian_connection && method == :geometric_loop
        throw(
            ArgumentError(
                "GEOMETRIC_LOOP_QHC_UNSUPPORTED: Quantum Hermitian Connection with Geometric Loop is not supported in WannierNLQG 1.2. Select a supported QHC method explicitly.",
            ),
        )
    elseif quantity == :quantum_hermitian_connection && calculation == :integral
        error("Unsupported combination: Quantum_Hermitian_Connection + Integral is not defined.")
    elseif quantity == :hermitian_curvature_tensor && calculation == :kslice
        error(
            "Unsupported combination: Hermitian_Curvature_Tensor + K-slice currently supports only method=\"Conventional\".",
        )
    elseif quantity == :hermitian_curvature_tensor && calculation == :integral
        error("Unsupported combination: Hermitian_Curvature_Tensor + Integral is not defined.")
    elseif quantity == :berry_curvature && calculation == :kslice
        error(
            "Unsupported combination: Berry_Curvature + K-slice currently supports only method=\"Conventional\".",
        )
    elseif quantity == :berry_curvature && calculation == :integral
        error("Unsupported combination: Berry_Curvature + Integral is not defined.")
    elseif quantity == :berry_curvature_dipole && calculation == :kslice
        error(
            "Unsupported combination: Berry_Curvature_Dipole + K-slice currently supports only method=\"Conventional\".",
        )
    elseif quantity == :berry_curvature_dipole && calculation == :integral
        error("Unsupported combination: Berry_Curvature_Dipole + Integral is not defined.")
    elseif quantity == :berry_curvature_quadrupole && calculation == :kslice
        error(
            "Unsupported combination: Berry_Curvature_Quadrupole + K-slice currently supports only method=\"Conventional\".",
        )
    elseif quantity == :berry_curvature_quadrupole && calculation == :integral
        error("Unsupported combination: Berry_Curvature_Quadrupole + Integral is not defined.")
    elseif quantity == :quantum_metric && calculation == :kslice
        error(
            "Unsupported combination: Quantum_Metric + K-slice currently supports only method=\"Conventional\".",
        )
    elseif quantity == :quantum_metric && calculation == :integral
        error("Unsupported combination: Quantum_Metric + Integral is not defined.")
    elseif quantity == :interband_berry_curvature && calculation == :kslice
        error(
            "Unsupported combination: Interband_Berry_Curvature + K-slice currently supports only method=\"Conventional\".",
        )
    elseif quantity == :interband_berry_curvature && calculation == :integral
        error("Unsupported combination: Interband_Berry_Curvature + Integral is not defined.")
    elseif quantity == :interband_quantum_metric && calculation == :kslice
        error(
            "Unsupported combination: Interband_Quantum_Metric + K-slice currently supports only method=\"Conventional\".",
        )
    elseif quantity == :interband_quantum_metric && calculation == :integral
        error("Unsupported combination: Interband_Quantum_Metric + Integral is not defined.")
    elseif quantity == :zeeman_interband_berry_curvature && calculation == :kslice
        error(
            "Unsupported combination: Zeeman_Interband_Berry_Curvature + K-slice currently supports only method=\"Conventional\".",
        )
    elseif quantity == :zeeman_interband_berry_curvature && calculation == :integral
        error(
            "Unsupported combination: Zeeman_Interband_Berry_Curvature + Integral is not defined.",
        )
    elseif quantity == :zeeman_interband_quantum_metric && calculation == :kslice
        error(
            "Unsupported combination: Zeeman_Interband_Quantum_Metric + K-slice currently supports only method=\"Conventional\".",
        )
    elseif quantity == :zeeman_interband_quantum_metric && calculation == :integral
        error("Unsupported combination: Zeeman_Interband_Quantum_Metric + Integral is not defined.")
    elseif quantity == :quantum_metric_dipole && calculation == :kslice
        error(
            "Unsupported combination: Quantum_Metric_Dipole + K-slice currently supports only method=\"Conventional\".",
        )
    elseif quantity == :quantum_metric_dipole && calculation == :integral
        error("Unsupported combination: Quantum_Metric_Dipole + Integral is not defined.")
    elseif quantity == :quantum_metric_quadrupole && calculation == :kslice
        error(
            "Unsupported combination: Quantum_Metric_Quadrupole + K-slice currently supports only method=\"Conventional\".",
        )
    elseif quantity == :quantum_metric_quadrupole && calculation == :integral
        error("Unsupported combination: Quantum_Metric_Quadrupole + Integral is not defined.")
    elseif quantity == :quantum_christoffel_symbol && calculation == :kslice
        error(
            "Unsupported combination: Quantum_Christoffel_Symbol + K-slice currently supports only method=\"Conventional\".",
        )
    elseif quantity == :quantum_christoffel_symbol && calculation == :integral
        error("Unsupported combination: Quantum_Christoffel_Symbol + Integral is not defined.")
    elseif quantity == :triple_phase_product && calculation == :kslice
        error(
            "Unsupported combination: Triple_Phase_Product + K-slice currently supports only method=\"Conventional\".",
        )
    elseif quantity == :triple_phase_product && calculation == :integral
        error("Unsupported combination: Triple_Phase_Product + Integral is not defined.")
    elseif quantity == :photon_drag_shift_current && calculation == :integral
        error(
            "Unsupported combination: Photon_Drag_Shift_Current + Integral currently supports only method=\"Geometric_Loop\".",
        )
    elseif quantity == :photon_drag_shift_current && calculation == :kslice
        error(
            "Unsupported combination: Photon_Drag_Shift_Current + K-slice currently supports only method=\"Geometric_Loop\".",
        )
    elseif quantity == :shift_vector && calculation == :kslice
        error(
            "Unsupported combination: Shift_Vector + K-slice currently supports only method=\"Geometric_Loop\" or method=\"Wilson_Loop\".",
        )
    elseif quantity == :shift_vector && calculation == :integral
        error("Unsupported combination: Shift_Vector + Integral is not defined.")
    elseif quantity == :injection_current && calculation == :integral
        error(
            "Unsupported combination: Injection_Current + Integral currently supports only method=\"Conventional\".",
        )
    elseif quantity == :injection_current && calculation == :kslice
        error(
            "Unsupported combination: Injection_Current + K-slice currently supports only method=\"Conventional\".",
        )
    elseif quantity == :injection_spin_current && calculation == :integral
        error(
            "Unsupported combination: Injection_Spin_Current + Integral currently supports only method=\"Conventional\".",
        )
    elseif quantity == :injection_spin_current && calculation == :kslice
        error(
            "Unsupported combination: Injection_Spin_Current + K-slice currently supports only method=\"Conventional\".",
        )
    elseif quantity == :shift_spin_current && calculation == :integral
        error(
            "Unsupported combination: Shift_Spin_Current + Integral currently supports only method=\"Conventional\".",
        )
    elseif quantity == :shift_spin_current && calculation == :kslice
        error(
            "Unsupported combination: Shift_Spin_Current + K-slice currently supports only method=\"Conventional\".",
        )
    elseif quantity == :photon_drag_injection_current && calculation == :integral
        error(
            "Unsupported combination: Photon_Drag_Injection_Current + Integral currently supports only method=\"Conventional\".",
        )
    elseif quantity in SPIN_HALL_QUANTITIES && calculation == :integral
        error(
            "Unsupported combination: Spin_Hall_Conductivity + Integral currently supports only method=\"Conventional\".",
        )
    elseif quantity in SPIN_HALL_QUANTITIES && calculation == :kslice
        error(
            "Unsupported combination: Spin_Hall_Conductivity + K-slice currently supports only method=\"Conventional\".",
        )
    elseif quantity == :photon_drag_injection_current && calculation == :kslice
        error(
            "Unsupported combination: Photon_Drag_Injection_Current + K-slice currently supports only method=\"Conventional\".",
        )
    end
    error(
        "Unsupported method/task combination: quantity=$(quantity), method=$(method), calculation=$(calculation).",
    )
end

"""
Emit a notice through active progress reporting, otherwise print it only on the MPI root process.
"""
function runtime_notice(message::AbstractString)
    if isdefined(@__MODULE__, :progress_notice!) && progress_notice!(message)
        return nothing
    end
    if !isdefined(@__MODULE__, :mpi_is_root_process) || mpi_is_root_process()
        println("[WannierNLQG] ", message)
        flush(stdout)
    end
    return nothing
end

"""
Test whether any configured photon-momentum component is nonzero for finite-q task validation.
"""
nonzero_photon_momentum(q) = any(x -> abs(x) > 0.0, q)
