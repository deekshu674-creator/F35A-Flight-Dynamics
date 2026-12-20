#!/usr/bin/env python3
"""Reproducible F-35A vs F-22A stability, Polhamus vortex lift, and LQR/SAS FBW benchmark."""

from __future__ import annotations

import json
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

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


def main() -> None:
    out_dir = REPO_ROOT / "results"
    fig_dir = out_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update(
        {"font.family": "sans-serif", "font.size": 9.0, "axes.grid": True, "grid.linestyle": "--", "grid.alpha": 0.35, "savefig.dpi": 300}
    )

    d35, d22 = compute_derivatives(F35A_DATA, M_REF), compute_derivatives(F22A_DATA, M_REF)
    ss35, ss22 = build_state_space(F35A_DATA, d35), build_state_space(F22A_DATA, d22)
    m35, m22 = analyze_modes(ss35["A_lon"], ss35["A_lat"]), analyze_modes(ss22["A_lon"], ss22["A_lat"])
    c35, c22 = design_fbw_controllers(ss35), design_fbw_controllers(ss22)
    sim = simulate_eha_pullup(ss35, c35)

    # 1. Polhamus Vortex Lift & Mach Neutral-Point Migration
    alphas = np.linspace(0.0, 35.0, 71)
    p35 = polhamus_aerodynamics(F35A_DATA, alphas)
    machs = np.linspace(0.3, 1.8, 61)
    sm35 = [compute_derivatives(F35A_DATA, float(m))["SM"] * 100.0 for m in machs]
    sm22 = [compute_derivatives(F22A_DATA, float(m))["SM"] * 100.0 for m in machs]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.2, 3.8))
    ax1.plot(alphas, p35["CL_tot"], "-", color="#004488", lw=1.9, label="Polhamus Total CL (w/ burst)")
    ax1.plot(alphas, p35["CL_pot"], "--", color="#009988", lw=1.5, label="Potential Component")
    ax1.plot(alphas, p35["CL_lin"], ":", color="#BB5566", lw=1.5, label="Linear Attached Slope")
    ax1.set_xlabel("Angle of Attack alpha (deg)")
    ax1.set_ylabel("Lift Coefficient CL")
    ax1.set_title("(a) F-35A Polhamus Vortex-Suction Polar", fontweight="bold")
    ax1.legend(fontsize=7.5)

    ax2.plot(machs, sm35, "-", color="#004488", lw=1.9, label="F-35A Static Margin")
    ax2.plot(machs, sm22, "--", color="#EE7733", lw=1.7, label="F-22A Static Margin")
    ax2.axhline(0.0, color="black", ls=":", lw=1.0)
    ax2.set_xlabel("Mach Number M")
    ax2.set_ylabel("Static Margin SM (% cbar)")
    ax2.set_title("(b) Transonic Neutral-Point Migration", fontweight="bold")
    ax2.legend(fontsize=7.5)
    fig.tight_layout()
    fig.savefig(fig_dir / "f35a_polhamus_and_np_migration.png")
    plt.close(fig)

    # 2. Pole Migration & Nonlinear EHA-Limited 3g Pull-Up Response
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.2, 3.8))
    ol_r, ol_i = zip(*m35["lon_eigs"])
    cl_r, cl_i = zip(*c35["sp_cl_eigs"])
    ax1.scatter(ol_r, ol_i, s=65, marker="x", color="#BB5566", lw=2.0, label="Open-Loop Longitudinal (RSS)")
    ax1.scatter(cl_r, cl_i, s=65, marker="o", color="#009988", label="Closed-Loop LQR+nz Short Period")
    ax1.axvline(0.0, color="black", ls=":", lw=1.0)
    ax1.set_xlabel("Real Axis (1/s)")
    ax1.set_ylabel("Imaginary Axis (rad/s)")
    ax1.set_title("(a) F-35A Longitudinal Pole Stabilization", fontweight="bold")
    ax1.legend(fontsize=7.4)

    ax2.plot(sim["t"], sim["nz_ref"], "--", color="black", lw=1.2, label="Commanded nz (g)")
    ax2.plot(sim["t"], sim["nz"], "-", color="#004488", lw=1.8, label="Closed-Loop nz (EHA-limited)")
    ax2.set_xlabel("Time (s)")
    ax2.set_ylabel("Normal Load Factor nz (g)")
    ax2.set_title("(b) Nonlinear EHA-Limited 3g Pull-Up", fontweight="bold")
    ax2.legend(fontsize=7.5)
    fig.tight_layout()
    fig.savefig(fig_dir / "f35a_fbw_poles_and_pullup.png")
    plt.close(fig)

    summary = {
        "flight_condition": {"alt_m": 6000.0, "V_ms": 200.0, "Mach": M_REF},
        "f35a": {
            "open_loop_pitch_pole": m35["unstable_pitch_pole"],
            "t_double_s": m35["t_double_pitch_s"],
            "closed_loop_wn_sp": c35["wn_sp"],
            "closed_loop_zeta_sp": c35["zeta_sp"],
            "CAP": c35["CAP"],
            "open_loop_zeta_dr": m35["zeta_dr"],
            "closed_loop_zeta_dr": c35["zeta_dr_cl"],
            "peak_pullup_nz_g": float(np.max(sim["nz"])),
        },
        "f22a": {
            "open_loop_pitch_pole": m22["unstable_pitch_pole"],
            "closed_loop_wn_sp": c22["wn_sp"],
            "closed_loop_zeta_sp": c22["zeta_sp"],
            "CAP": c22["CAP"],
        },
    }
    json_path = out_dir / "f35a_flight_dynamics_summary.json"
    json_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"F-35A OL unstable pole: +{m35['unstable_pitch_pole']:.4f} s^-1 | CL CAP={c35['CAP']:.3f} s^-2, zeta_sp={c35['zeta_sp']:.3f}")
    print(f"Saved summary -> {json_path}")


if __name__ == "__main__":
    main()
