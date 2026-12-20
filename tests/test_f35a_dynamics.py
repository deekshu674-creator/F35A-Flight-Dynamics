"""Automated pytest verification suite for F35A-Flight-Dynamics."""

from __future__ import annotations

from pathlib import Path
import sys

import numpy as np
import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from f35a_dynamics.flight_dynamics import (
    F22A_DATA,
    F35A_DATA,
    M_REF,
    analyze_modes,
    build_state_space,
    compute_derivatives,
    design_fbw_controllers,
    polhamus_aerodynamics,
    simulate_eha_pullup,
)


def test_subsonic_relaxed_static_stability_and_supersonic_np_shift() -> None:
    d_sub = compute_derivatives(F35A_DATA, 0.50)
    d_sup = compute_derivatives(F35A_DATA, 1.40)
    assert d_sub["SM"] < 0.0 and d_sub["Cma"] > 0.0
    assert d_sup["SM"] > 0.0 and d_sup["Cma"] < 0.0
    assert d_sup["x_NP"] > d_sub["x_NP"]


def test_polhamus_vortex_lift_exceeds_potential_lift() -> None:
    alphas = np.array([0.0, 10.0, 18.0, 22.0])
    p = polhamus_aerodynamics(F35A_DATA, alphas)
    assert p["CL_tot"][2] > p["CL_pot"][2]
    assert p["CL_tot"][3] > p["CL_tot"][1]


def test_lqr_fbw_stabilizes_unstable_short_period_and_dutch_roll() -> None:
    d = compute_derivatives(F35A_DATA, M_REF)
    ss = build_state_space(F35A_DATA, d)
    ol = analyze_modes(ss["A_lon"], ss["A_lat"])
    cl = design_fbw_controllers(ss)
    assert ol["unstable_pitch_pole"] > 0.0
    assert all(r < 0.0 for r, _ in cl["sp_cl_eigs"])
    assert 0.55 < cl["zeta_sp"] < 0.90
    assert 0.28 < cl["CAP"] < 3.60  # MIL-STD-1797A Cat A Level 1 band
    assert cl["zeta_dr_cl"] > ol["zeta_dr"]


def test_eha_pullup_tracks_3g_command() -> None:
    d = compute_derivatives(F35A_DATA, M_REF)
    ss = build_state_space(F35A_DATA, d)
    ctrl = design_fbw_controllers(ss)
    sim = simulate_eha_pullup(ss, ctrl)
    assert 2.85 < float(np.max(sim["nz"])) < 3.30
    assert float(np.max(np.abs(sim["ds_deg"]))) <= 25.0 + 1e-6


def test_f22a_positive_directional_stability_and_fbw() -> None:
    d22 = compute_derivatives(F22A_DATA, M_REF)
    ss22 = build_state_space(F22A_DATA, d22)
    c22 = design_fbw_controllers(ss22)
    assert d22["Cnb"] > 0.0
    assert all(r < 0.0 for r, _ in c22["sp_cl_eigs"])
