# Concrete internal settings for DC/AC spin Hall conductivity execution.

const SPIN_HALL_QUANTITIES = (:spin_hall_conductivity, :ac_spin_hall_conductivity)

"""Resolved spin Hall conductivity runtime controls; physical and numerical widths stay separate."""
struct SpinHallSettings
    broadening_ev::Float64
    input_semantics::Symbol
end
