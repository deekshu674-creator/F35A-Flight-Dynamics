"""Open-literature aircraft parameter register and 1976 US Standard Atmosphere model.

Data Provenance Classification:
  - Category A: Official public primary specifications (USAF Fact Sheets, Lockheed Martin
    Product Cards, Pratt & Whitney published thrust ratings).
  - Category B: Open academic & semi-empirical geometric/aerodynamic derivations (USAF
    DATCOM, Raymer, Roskam, Polhamus NASA TN D-3767, Nguyen et al. NASA TP-1538).
  - Category C: First-principles physics-derived inertias and representative combat mass /
    center-of-gravity states used for open-literature sensitivity and control studies.

Zero classified, proprietary, or ITAR-restricted OEM parameters are included.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
import math
from typing import Dict, List, Optional

G0: float = 9.80665  # Standard gravitational acceleration [m/s^2]
R_AIR: float = 287.05287  # Dry air specific gas constant [J/(kg*K)]
GAMMA_AIR: float = 1.40  # Ratio of specific heats [-]


@dataclass(frozen=True)
class AtmosphereState:
    """Thermodynamic and aerodynamic state from the 1976 US Standard Atmosphere."""

    alt_m: float
    temperature_k: float
    pressure_pa: float
    density_kgm3: float
    speed_of_sound_mps: float
    velocity_mps: float
    mach: float
    dynamic_pressure_pa: float
    viscosity_pas: float
    reynolds_per_m: float


@dataclass(frozen=True)
class AircraftParameters:
    """Structured geometric, mass/inertia, propulsion, and aerodynamic reference parameters."""

    name: str
    designation: str
    wing_area_m2: float          # S [m^2] (Cat A)
    wingspan_m: float            # b [m] (Cat A)
    mac_m: float                 # c_bar [m] (Cat B)
    length_m: float              # L [m] (Cat A)
    height_m: float              # H [m] (Cat A)
    sweep_le_deg: float          # Leading-edge sweep Lambda_LE [deg] (Cat A)
    tail_cant_deg: float         # Twin vertical stabilizer cant angle [deg] (Cat A)
    taper_ratio: float           # Wing taper ratio lambda = c_tip / c_root [-] (Cat B)
    horiz_tail_area_m2: float    # S_h [m^2] (Cat B)
    vert_tail_area_m2: float     # Total twin vertical tail area S_v [m^2] (Cat B)
    horiz_tail_arm_m: float      # l_h [m] (Cat B)
    vert_tail_arm_m: float       # l_v [m] (Cat B)
    vert_tail_height_m: float    # z_v [m] (Cat B)
    mass_empty_kg: float         # Operating empty mass [kg] (Cat A)
    mass_internal_fuel_kg: float # Max internal fuel mass [kg] (Cat A)
    mass_mtow_kg: float          # Max takeoff mass class [kg] (Cat A)
    mass_combat_kg: float        # Combat reference mass (50% internal fuel + A2A) [kg] (Cat C)
    ixx_kgm2: float              # Roll moment of inertia [kg*m^2] (Cat C)
    iyy_kgm2: float              # Pitch moment of inertia [kg*m^2] (Cat C)
    izz_kgm2: float              # Yaw moment of inertia [kg*m^2] (Cat C)
    ixz_kgm2: float              # Product of inertia I_xz [kg*m^2] (Cat C)
    x_np_subsonic: float         # Subsonic neutral point fraction x_NP / c_bar [-] (Cat B/C)
    x_cg_nominal: float          # Nominal combat CG fraction x_CG / c_bar [-] (Cat C)
    thrust_dry_n: float          # Maximum sea-level static dry thrust [N] (Cat A)
    thrust_wet_n: float          # Maximum sea-level static afterburning thrust [N] (Cat A)
    thrust_z_offset_m: float     # Vertical thrust-line offset below CG z_T [m] (Cat C)
    cd0_subsonic: float          # Subsonic zero-lift drag coefficient C_D0 [-] (Cat B/C)
    oswald_e_subsonic: float     # Subsonic Oswald span efficiency e [-] (Cat B)
    cl0: float                   # Zero-angle-of-attack lift coefficient C_L0 [-] (Cat B/C)
    cm0: float                   # Zero-angle-of-attack pitching moment C_m0 [-] (Cat C)
    alpha_burst_deg: float       # Chine/wing vortex-core breakdown onset AoA [deg] (Cat B)
    chine_vortex_factor: float   # Forebody chine vortex lift augmentation factor [-] (Cat B)
    n_max_g: float               # Design limit load factor [g] (Cat A)
    has_tvc: bool                # Equipped with 2D pitch thrust vectoring (Cat A)
    tvc_arm_m: float             # Nozzle pivot moment arm aft of CG [m] (Cat B)
    tvc_max_deg: float           # Maximum pitch nozzle deflection [deg] (Cat A)

    @property
    def aspect_ratio(self) -> float:
        """Wing geometric aspect ratio AR = b^2 / S."""
        return (self.wingspan_m ** 2) / self.wing_area_m2

    @property
    def weight_combat_n(self) -> float:
        """Combat reference weight W = m * g0 [N]."""
        return self.mass_combat_kg * G0

    @property
    def wing_loading_nm2(self) -> float:
        """Combat wing loading W / S [N/m^2]."""
        return self.weight_combat_n / self.wing_area_m2

    @property
    def tw_dry_combat(self) -> float:
        """SLS dry thrust-to-combat-weight ratio [-]."""
        return self.thrust_dry_n / self.weight_combat_n

    @property
    def tw_wet_combat(self) -> float:
        """SLS afterburning thrust-to-combat-weight ratio [-]."""
        return self.thrust_wet_n / self.weight_combat_n

    @property
    def static_margin_subsonic(self) -> float:
        """Subsonic stick-fixed static margin K_n = (x_NP - x_CG) / c_bar [-].

        Negative values indicate relaxed static stability (x_CG aft of x_NP, C_m_alpha > 0).
        """
        return self.x_np_subsonic - self.x_cg_nominal

    def with_overrides(self, **kwargs: float) -> "AircraftParameters":
        """Return a modified copy of AircraftParameters with updated fields."""
        return replace(self, **kwargs)


PROVENANCE_REGISTER: List[Dict[str, str]] = [
    {
        "parameter": "wing_area_m2, wingspan_m, length_m, height_m, sweep_le_deg, tail_cant_deg",
        "category": "A",
        "source": "USAF F-35A & F-22A Fact Sheets; Lockheed Martin F-35A Product Card",
    },
    {
        "parameter": "mass_empty_kg, mass_internal_fuel_kg, mass_mtow_kg, thrust_dry_n, thrust_wet_n, n_max_g",
        "category": "A",
        "source": "USAF Official Fact Sheets; Pratt & Whitney F135-PW-100 & F119-PW-100 Public Specifications",
    },
    {
        "parameter": "mac_m, taper_ratio, horiz_tail_area_m2, vert_tail_area_m2, horiz_tail_arm_m, vert_tail_arm_m",
        "category": "B",
        "source": "Planform geometry scaling from public 3-view drawings (Raymer Ch. 4, Roskam Part VI)",
    },
    {
        "parameter": "cd0_subsonic, oswald_e_subsonic, alpha_burst_deg, chine_vortex_factor",
        "category": "B",
        "source": "Polhamus NASA TN D-3767 (1966); Nguyen et al. NASA TP-1538 (1979); USAF DATCOM",
    },
    {
        "parameter": "mass_combat_kg, ixx_kgm2, iyy_kgm2, izz_kgm2, ixz_kgm2, x_np_subsonic, x_cg_nominal",
        "category": "C",
        "source": "First-principles radius-of-gyration fighter estimates (Roskam Part V) & 50% fuel combat state",
    },
]


def standard_atmosphere_1976(
    alt_m: float = 6000.0,
    velocity_mps: Optional[float] = 200.0,
    mach: Optional[float] = None,
) -> AtmosphereState:
    """Evaluate 1976 US Standard Atmosphere properties up to 25,000 m altitude.

    Either ``velocity_mps`` or ``mach`` may be specified (if ``mach`` is supplied, it
    takes precedence over ``velocity_mps``).
    """
    if alt_m < -500.0 or alt_m > 32000.0:
        raise ValueError(f"Altitude alt_m={alt_m} m outside supported range [-500, 32000] m.")

    t0 = 288.15
    p0 = 101325.0
    lapse = 0.0065
    h_trop = 11000.0
    h_strat_iso = 20000.0

    if alt_m <= h_trop:
        temp_k = t0 - lapse * alt_m
        press_pa = p0 * (temp_k / t0) ** (G0 / (lapse * R_AIR))
    elif alt_m <= h_strat_iso:
        t_trop = t0 - lapse * h_trop
        p_trop = p0 * (t_trop / t0) ** (G0 / (lapse * R_AIR))
        temp_k = t_trop
        press_pa = p_trop * math.exp(-G0 * (alt_m - h_trop) / (R_AIR * temp_k))
    else:
        t_trop = t0 - lapse * h_trop
        p_trop = p0 * (t_trop / t0) ** (G0 / (lapse * R_AIR))
        p_20k = p_trop * math.exp(-G0 * (h_strat_iso - h_trop) / (R_AIR * t_trop))
        lapse_upper = 0.0010
        temp_k = t_trop + lapse_upper * (alt_m - h_strat_iso)
        press_pa = p_20k * (temp_k / t_trop) ** (-G0 / (lapse_upper * R_AIR))

    rho = press_pa / (R_AIR * temp_k)
    a_mps = math.sqrt(GAMMA_AIR * R_AIR * temp_k)

    if mach is not None:
        if mach <= 0.0 or mach >= 3.5:
            raise ValueError(f"Mach number mach={mach} out of physical fighter envelope (0, 3.5).")
        v_mps = mach * a_mps
        m_val = float(mach)
    else:
        if velocity_mps is None or velocity_mps <= 0.0:
            raise ValueError("True airspeed velocity_mps must be strictly positive when mach is None.")
        v_mps = float(velocity_mps)
        m_val = v_mps / a_mps
        if m_val >= 3.5:
            raise ValueError(f"Computed Mach number {m_val:.3f} exceeds physical envelope (0, 3.5).")

    q_bar = 0.5 * rho * (v_mps ** 2)

    # Sutherland's viscosity law
    mu0 = 1.716e-5
    s_suth = 110.4
    mu = mu0 * ((temp_k / t0) ** 1.5) * (t0 + s_suth) / (temp_k + s_suth)
    re_per_m = rho * v_mps / mu

    return AtmosphereState(
        alt_m=float(alt_m),
        temperature_k=temp_k,
        pressure_pa=press_pa,
        density_kgm3=rho,
        speed_of_sound_mps=a_mps,
        velocity_mps=v_mps,
        mach=m_val,
        dynamic_pressure_pa=q_bar,
        viscosity_pas=mu,
        reynolds_per_m=re_per_m,
    )


def get_f35a_parameters() -> AircraftParameters:
    """Return open-literature Category A-C parameters for the F-35A Lightning II (CTOL)."""
    return AircraftParameters(
        name="F-35A",
        designation="Lockheed Martin F-35A Lightning II (CTOL)",
        wing_area_m2=42.74,
        wingspan_m=10.67,
        mac_m=4.40,
        length_m=15.67,
        height_m=4.39,
        sweep_le_deg=35.0,
        tail_cant_deg=19.0,
        taper_ratio=0.214,
        horiz_tail_area_m2=10.20,
        vert_tail_area_m2=9.80,
        horiz_tail_arm_m=4.85,
        vert_tail_arm_m=4.60,
        vert_tail_height_m=1.75,
        mass_empty_kg=13290.0,
        mass_internal_fuel_kg=8278.0,
        mass_mtow_kg=31751.0,
        mass_combat_kg=20412.0,
        ixx_kgm2=38500.0,
        iyy_kgm2=145000.0,
        izz_kgm2=172000.0,
        ixz_kgm2=-2800.0,
        x_np_subsonic=0.300,
        x_cg_nominal=0.330,
        thrust_dry_n=124600.0,
        thrust_wet_n=191300.0,
        thrust_z_offset_m=0.05,
        cd0_subsonic=0.0150,
        oswald_e_subsonic=0.80,
        cl0=0.120,
        cm0=-0.005,
        alpha_burst_deg=23.5,
        chine_vortex_factor=1.28,
        n_max_g=9.0,
        has_tvc=False,
        tvc_arm_m=0.0,
        tvc_max_deg=0.0,
    )


def get_f22a_parameters() -> AircraftParameters:
    """Return open-literature Category A-C comparative parameters for the F-22A Raptor."""
    return AircraftParameters(
        name="F-22A",
        designation="Lockheed Martin / Boeing F-22A Raptor",
        wing_area_m2=78.04,
        wingspan_m=13.56,
        mac_m=7.00,
        length_m=18.90,
        height_m=5.09,
        sweep_le_deg=42.0,
        tail_cant_deg=28.0,
        taper_ratio=0.169,
        horiz_tail_area_m2=12.60,
        vert_tail_area_m2=16.60,
        horiz_tail_arm_m=5.85,
        vert_tail_arm_m=5.45,
        vert_tail_height_m=1.95,
        mass_empty_kg=19700.0,
        mass_internal_fuel_kg=8200.0,
        mass_mtow_kg=38000.0,
        mass_combat_kg=27000.0,
        ixx_kgm2=58200.0,
        iyy_kgm2=224000.0,
        izz_kgm2=268000.0,
        ixz_kgm2=-3600.0,
        x_np_subsonic=0.300,
        x_cg_nominal=0.330,
        thrust_dry_n=231300.0,
        thrust_wet_n=311400.0,
        thrust_z_offset_m=0.0,
        cd0_subsonic=0.0138,
        oswald_e_subsonic=0.81,
        cl0=0.100,
        cm0=-0.005,
        alpha_burst_deg=26.0,
        chine_vortex_factor=1.34,
        n_max_g=9.0,
        has_tvc=True,
        tvc_arm_m=6.20,
        tvc_max_deg=20.0,
    )


def validate_aircraft_parameters(
    ac: AircraftParameters,
    atm: Optional[AtmosphereState] = None,
) -> bool:
    """Validate geometric, inertial, mass, CG/NP, and atmospheric physical invariants."""
    if ac.wing_area_m2 <= 0.0 or ac.wingspan_m <= 0.0 or ac.mac_m <= 0.0:
        raise ValueError("Wing area, wingspan, and MAC must be strictly positive.")
    if not (1.2 <= ac.aspect_ratio <= 6.0):
        raise ValueError(f"Aspect ratio {ac.aspect_ratio:.2f} outside physical fighter bounds [1.2, 6.0].")
    if not (0.0 < ac.taper_ratio <= 1.0):
        raise ValueError("Wing taper ratio must lie in (0, 1].")
    if not (0.0 < ac.mass_empty_kg < ac.mass_mtow_kg):
        raise ValueError("Operating empty mass must be positive and strictly less than MTOW.")
    if not (ac.mass_empty_kg <= ac.mass_combat_kg <= ac.mass_mtow_kg):
        raise ValueError("Combat reference mass must lie within [mass_empty_kg, mass_mtow_kg].")
    if ac.ixx_kgm2 <= 0.0 or ac.iyy_kgm2 <= 0.0 or ac.izz_kgm2 <= 0.0:
        raise ValueError("Principal moments of inertia Ixx, Iyy, Izz must be strictly positive.")
    if ac.ixx_kgm2 * ac.izz_kgm2 <= ac.ixz_kgm2 ** 2:
        raise ValueError("Inertia tensor fails positive-definiteness: Ixx * Izz > Ixz^2 required.")
    # Triangle inequality for rigid-body principal inertias
    if (ac.ixx_kgm2 + ac.iyy_kgm2 <= ac.izz_kgm2) or (ac.iyy_kgm2 + ac.izz_kgm2 <= ac.ixx_kgm2):
        raise ValueError("Moments of inertia violate rigid-body triangle inequality.")
    if not (0.05 < ac.x_np_subsonic < 0.95) or not (0.05 < ac.x_cg_nominal < 0.95):
        raise ValueError("Normalized neutral point and CG positions must lie in (0.05, 0.95).")
    if ac.thrust_dry_n <= 0.0 or ac.thrust_wet_n < ac.thrust_dry_n:
        raise ValueError("Thrust ratings must satisfy 0 < thrust_dry_n <= thrust_wet_n.")

    if atm is not None:
        if atm.density_kgm3 <= 0.0 or atm.dynamic_pressure_pa <= 0.0 or atm.velocity_mps <= 0.0:
            raise ValueError("Atmospheric density, airspeed, and dynamic pressure must be positive.")
        if not (0.0 < atm.mach < 3.5):
            raise ValueError(f"Mach number {atm.mach} out of valid flight envelope (0, 3.5).")
    return True
