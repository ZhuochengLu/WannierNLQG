# Cold-path parameter validation and numerical control resolution for spin Hall conductivity.

"""Quantity-specific numerical defaults for spin Hall conductivity."""
function spin_hall_numerical_defaults(task)
    semantics =
        hasproperty(task, :physics) && hasproperty(task.physics, :input_semantics) ?
        task.physics.input_semantics : :complete_spin_velocity
    return semantics == :defined_finite_model ? (; gap_tolerance = 1.0e-10) :
           (; gap_tolerance = 1.0e-10, denominator_regularization = 0.001)
end

# Lower only the scan axis owned by the registered spin Hall task.
function spin_hall_task_physics(task, quantity, calculation)
    physics = task.physics
    calculation in (:integral, :kslice) ||
        throw(ArgumentError("$quantity requires BZMesh or KSlice sampling"))
    if quantity == :spin_hall_conductivity
        physics isa SpinHallParameters ||
            throw(ArgumentError("$quantity requires SpinHallParameters"))
        _validate_slice_energy_count(quantity, calculation, physics.fermi_energies)
        axis = validate_fermi_energies(physics.fermi_energies)
        _validate_occupation_values(first(axis), physics.temperature)
        return (;
            fermi_energies = axis,
            fermi_energies_definition = fermi_energy_axis_definition(axis),
            fermi_energy = first(axis),
            temperature = physics.temperature,
            photon_energies = Float64[],
        )
    else
        physics isa ACSpinHallParameters ||
            throw(ArgumentError("$quantity requires ACSpinHallParameters"))
        _validate_slice_energy_count(quantity, calculation, physics.photon_energies)
        _validate_occupation_values(physics.fermi_energy, physics.temperature)
        !isempty(physics.photon_energies) &&
        all(x -> isfinite(x) && x >= 0.0, physics.photon_energies) || throw(
            ArgumentError(
                "ac_spin_hall_conductivity requires nonempty finite nonnegative photon_energies",
            ),
        )
        return (;
            fermi_energies = Float64[],
            fermi_energies_definition = "NOT_APPLICABLE",
            fermi_energy = physics.fermi_energy,
            temperature = physics.temperature,
            photon_energies = copy(physics.photon_energies),
        )
    end
end

# Validate numerical controls for spin Hall conductivity and return concrete EffectiveTaskConfig fields.
function spin_hall_task_numerics(task, quantity; nonorthogonal::Bool)
    nonorthogonal && throw(
        ArgumentError(
            "NONORTHOGONAL_SPIN_HALL_UNSUPPORTED: spin_hall_conductivity currently requires an orthogonal Wannier or native spin model",
        ),
    )
    physics = task.physics::Union{SpinHallParameters, ACSpinHallParameters}
    values = resolved_numerical_values(task, quantity; nonorthogonal)
    isfinite(values.gap_tolerance) && values.gap_tolerance >= 0.0 ||
        throw(ArgumentError("spin_hall_conductivity gap_tolerance must be finite and nonnegative"))
    denom_reg = if physics.input_semantics == :complete_spin_velocity
        reg = Float64(values.denominator_regularization)
        isfinite(reg) && reg > 0.0 || throw(
            ArgumentError(
                "spin_hall_conductivity with complete_spin_velocity requires positive finite denominator_regularization",
            ),
        )
        reg
    else
        0.0
    end
    settings = SpinHallSettings(physics.broadening_ev, physics.input_semantics)
    return (;
        spin_hall = settings,
        spectral_gap_tolerance = Float64(values.gap_tolerance),
        denominator_regularization = denom_reg,
        degeneracy_threshold = 0.0,
    )
end
