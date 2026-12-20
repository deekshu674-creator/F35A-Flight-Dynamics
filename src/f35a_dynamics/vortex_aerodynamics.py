"""Polhamus leading-edge suction analogy, chine vortex lift, and compressibility aerodynamics.

Implements:
  1. Polhamus (1966, NASA TN D-3767) potential-flow + leading-edge vortex-suction lift:
       C_L(alpha) = C_L0 + f_sep(alpha) * K_p * sin(alpha) * cos^2(alpha)
                         + f_burst(alpha) * K_v * sin^2(alpha) * cos(alpha)
  2. Forebody chine / strake vortex-lift augmentation and smooth vortex-breakdown stall
     attenuation above alpha_burst (Nguyen et al., NASA TP-1538; Erickson, 1995).
  3. High-angle-of-attack drag polar incorporating partial leading-edge suction recovery
     and post-burst separated wake drag.
  4. Compressibility corrections across subsonic (Prandtl-Glauert / Helmbold-Diederich),
     transonic, and supersonic (linearized Busemann / Ackeret finite-wing) Mach regimes.
"""

from __future__ import annotations

from dataclasses import dataclass
import math
import numpy as np

from .aircraft_parameters import AircraftParameters


@dataclass(frozen=True)
class VortexPolarResult:
    """High-angle-of-attack aerodynamic polar decomposition across an AoA sweep."""

    alpha_deg: np.ndarray
    mach: float
    kp_per_rad: float
    kv_per_rad: float
    alpha_burst_deg: float
    alpha_peak_deg: float
    cl_max: float
    cl_linear: np.ndarray
    cl_potential: np.ndarray
    cl_vortex: np.ndarray
    cl_total: np.ndarray
    vortex_breakdown_factor: np.ndarray
    cd_attached: np.ndarray
    cd_total: np.ndarray
    cm_linear: np.ndarray
    cm_total: np.ndarray
    lift_to_drag: np.ndarray


def compute_lift_curve_slope(ac: AircraftParameters, mach: float) -> float:
    """Compute compressible 3D wing-body lift-curve slope C_L_alpha [rad^-1].

    Uses the DATCOM / Helmbold-Diederich swept-wing compressibility relation in the
    subsonic regime (M < 0.92), a C^1 cubic/linear Hermite transition across the
    transonic sonic-boom bucket (0.92 <= M <= 1.20), and linearized supersonic
    finite-aspect-ratio conical-flow theory for M > 1.20.
    """
    if mach <= 0.0 or mach >= 3.5:
        raise ValueError(f"Mach number {mach} outside valid aerodynamic range (0, 3.5).")

    ar = ac.aspect_ratio
    lam_rad = math.radians(ac.sweep_le_deg)

    def _subsonic_cla(m_sub: float) -> float:
        beta_pg = math.sqrt(max(1.0 - m_sub ** 2, 0.10))
        denom = 2.0 + math.sqrt((ar ** 2) * (beta_pg ** 2) * (1.0 + math.tan(lam_rad) ** 2) + 4.0)
        return (2.0 * math.pi * ar) / denom

    def _supersonic_cla(m_sup: float) -> float:
        beta_sup = math.sqrt(max(m_sup ** 2 - 1.0, 0.18))
        tip_loss = max(1.0 - 1.0 / (2.0 * ar * beta_sup), 0.55)
        return (4.0 / beta_sup) * tip_loss

    if mach < 0.92:
        return _subsonic_cla(mach)
    if mach > 1.20:
        return _supersonic_cla(mach)

    # Smooth C^1 cubic Hermite blend across transonic regime [0.92, 1.20]
    t = (mach - 0.92) / 0.28
    h_blend = t * t * (3.0 - 2.0 * t)
    cla_sub_edge = _subsonic_cla(0.92)
    cla_sup_edge = _supersonic_cla(1.20)
    return (1.0 - h_blend) * cla_sub_edge + h_blend * cla_sup_edge


def compute_wave_and_induced_drag_params(
    ac: AircraftParameters,
    mach: float,
) -> tuple[float, float]:
    """Return compressible (C_D0(M), k_ind(M)) accounting for transonic wave-drag rise."""
    s_trans = 0.5 * (1.0 + math.tanh((mach - 0.96) / 0.11))
    dm_crit = max(mach - 0.86, 0.0)
    dcd_wave = 0.024 * (dm_crit ** 2) / (0.25 + dm_crit ** 2)
    cd0 = ac.cd0_subsonic + dcd_wave
    k_ind = (1.0 / (math.pi * ac.aspect_ratio * ac.oswald_e_subsonic)) * (1.0 + 0.35 * s_trans)
    return cd0, k_ind


def polhamus_vortex_polar(
    ac: AircraftParameters,
    alpha_deg: np.ndarray | list[float],
    mach: float = 0.63205,
    static_margin_override: float | None = None,
) -> VortexPolarResult:
    """Evaluate Polhamus potential + vortex-suction lift, drag polar, and pitching moment.

    Parameters
    ----------
    ac : AircraftParameters
        Aircraft geometric and aerodynamic baseline parameters.
    alpha_deg : array-like
        Angle-of-attack evaluation array [deg].
    mach : float, optional
        Freestream Mach number (default 0.63205 corresponding to 200 m/s at 6,000 m).
    static_margin_override : float, optional
        Optional stick-fixed static margin K_n = (x_NP - x_CG) / c_bar.
    """
    alpha_arr = np.asarray(alpha_deg, dtype=float)
    a_rad = np.radians(alpha_arr)

    # Small-angle potential lift constant matches compressible 3D lift-curve slope C_L_alpha
    kp = compute_lift_curve_slope(ac, mach)
    lam_rad = math.radians(ac.sweep_le_deg)

    # Polhamus leading-edge suction constant K_v augmented by chine forebody vortex lift
    # Vortex lift diminishes at supersonic speeds once leading edge becomes supersonic
    s_sup_atten = 1.0 - 0.55 * (0.5 * (1.0 + math.tanh((mach - 1.02) / 0.14)))
    kv_wing = math.pi * math.sin(lam_rad) * (1.0 + 0.42 / math.cos(lam_rad))
    kv = kv_wing * ac.chine_vortex_factor * s_sup_atten

    a_burst = math.radians(ac.alpha_burst_deg)
    width_burst = math.radians(2.8)
    f_burst = 1.0 / (1.0 + np.exp((a_rad - a_burst) / width_burst))

    # Post-stall outer-panel potential-flow separation attenuation well above alpha_burst
    a_sep = a_burst + math.radians(4.0)
    f_sep = 1.0 - 0.42 / (1.0 + np.exp(-(a_rad - a_sep) / math.radians(3.5)))

    cl_lin = ac.cl0 + kp * a_rad
    cl_pot_unsep = ac.cl0 + kp * np.sin(a_rad) * (np.cos(a_rad) ** 2)
    cl_pot = ac.cl0 + f_sep * kp * np.sin(a_rad) * (np.cos(a_rad) ** 2)

    # Leading-edge/chine vortex suction lift (active for positive incidence; symmetric magnitude for negative)
    pos_mask = (a_rad > 0.0).astype(float)
    cl_vor = kv * f_burst * (np.sin(a_rad) ** 2) * np.cos(a_rad) * pos_mask
    cl_tot = cl_pot + cl_vor

    # Drag polar: attached parabolic drag + zero-leading-edge-suction normal-force projection
    cd0, k_ind = compute_wave_and_induced_drag_params(ac, mach)
    cd_attached = cd0 + k_ind * (cl_lin ** 2)
    # In Polhamus theory, vortex lift loses leading-edge axial suction so its resultant acts normal to chord
    cd_vortex_normal = cl_vor * np.tan(np.clip(a_rad, -math.radians(65.0), math.radians(65.0)))
    cd_post_burst = 0.48 * (1.0 - f_burst) * (np.sin(np.maximum(a_rad, 0.0)) ** 2)
    cd_tot = cd0 + k_ind * (cl_pot_unsep ** 2) + 0.65 * np.maximum(cd_vortex_normal, 0.0) + cd_post_burst

    # Static margin and pitching moment curve with high-alpha aft vortex-breakdown pitch-down break
    s_trans = 0.5 * (1.0 + math.tanh((mach - 0.96) / 0.11))
    x_np = ac.x_np_subsonic + 0.155 * s_trans
    kn = (x_np - ac.x_cg_nominal) if static_margin_override is None else float(static_margin_override)
    cma = -kp * kn

    cm_lin = ac.cm0 + cma * a_rad
    a_break = math.radians(15.5)
    cm_break = -0.18 * (np.maximum(a_rad - a_break, 0.0) ** 1.35)
    cm_tot = ac.cm0 + cma * np.sin(a_rad) + cm_break

    idx_max = int(np.argmax(cl_tot))
    ld_ratio = cl_tot / np.maximum(cd_tot, 1e-6)

    return VortexPolarResult(
        alpha_deg=alpha_arr,
        mach=float(mach),
        kp_per_rad=float(kp),
        kv_per_rad=float(kv),
        alpha_burst_deg=float(ac.alpha_burst_deg),
        alpha_peak_deg=float(alpha_arr[idx_max]),
        cl_max=float(cl_tot[idx_max]),
        cl_linear=cl_lin,
        cl_potential=cl_pot,
        cl_vortex=cl_vor,
        cl_total=cl_tot,
        vortex_breakdown_factor=f_burst,
        cd_attached=cd_attached,
        cd_total=cd_tot,
        cm_linear=cm_lin,
        cm_total=cm_tot,
        lift_to_drag=ld_ratio,
    )
