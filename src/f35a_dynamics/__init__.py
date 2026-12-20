"""F-35A & F-22A Open-Literature Flight Dynamics, Polhamus Vortex Aerodynamics, and FBW Control."""

from .aircraft_parameters import (
    G0,
    PROVENANCE_REGISTER,
    AircraftParameters,
    AtmosphereState,
    get_f22a_parameters,
    get_f35a_parameters,
    standard_atmosphere_1976,
    validate_aircraft_parameters,
)
from .flight_dynamics import (
    analyze_modes,
    build_state_space,
    compute_derivatives,
    design_fbw_controllers,
    polhamus_aerodynamics,
    simulate_eha_pullup,
)
from .vortex_aerodynamics import (
    VortexPolarResult,
    compute_lift_curve_slope,
    polhamus_vortex_polar,
)

__version__ = "1.0.0"
__author__ = "M Sai Deekshit"

__all__ = [
    "G0",
    "PROVENANCE_REGISTER",
    "AircraftParameters",
    "AtmosphereState",
    "get_f35a_parameters",
    "get_f22a_parameters",
    "standard_atmosphere_1976",
    "validate_aircraft_parameters",
    "VortexPolarResult",
    "compute_lift_curve_slope",
    "polhamus_vortex_polar",
    "compute_derivatives",
    "polhamus_aerodynamics",
    "build_state_space",
    "analyze_modes",
    "design_fbw_controllers",
    "simulate_eha_pullup",
]
