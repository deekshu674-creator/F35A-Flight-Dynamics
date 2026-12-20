"""Linearized 6-DOF state-space stability, Polhamus vortex lift, LQR/SAS FBW control, and EHA simulation."""

from __future__ import annotations

import numpy as np
import scipy.linalg as la
from scipy.integrate import solve_ivp

G0: float = 9.80665

F35A_DATA: dict = {
    "name": "F-35A Lightning II",
    "S": 42.74, "b": 10.67, "cbar": 4.40, "AR": 10.67**2 / 42.74,
    "sweep_deg": 35.0, "cant_deg": 19.0, "taper": 0.214,
    "Sh": 10.20, "Sv": 9.80, "lh": 4.85, "lv": 4.60, "zv": 1.75,
    "m": 20412.0, "Ixx": 38500.0, "Iyy": 145000.0, "Izz": 172000.0, "Ixz": -2800.0,
    "x_NP_sub": 0.300, "x_CG": 0.330,
    "T_dry": 124600.0, "T_wet": 191300.0,
    "CD0_sub": 0.0150, "e_sub": 0.80, "CL0": 0.120,
    "has_tvc": False, "xtvc": 0.0,
}

F22A_DATA: dict = {
    "name": "F-22A Raptor",
    "S": 78.04, "b": 13.56, "cbar": 7.00, "AR": 13.56**2 / 78.04,
    "sweep_deg": 42.0, "cant_deg": 28.0, "taper": 0.169,
    "Sh": 12.60, "Sv": 16.60, "lh": 5.85, "lv": 5.45, "zv": 1.95,
    "m": 27000.0, "Ixx": 58200.0, "Iyy": 224000.0, "Izz": 268000.0, "Ixz": -3600.0,
    "x_NP_sub": 0.300, "x_CG": 0.330,
    "T_dry": 231300.0, "T_wet": 311400.0,
    "CD0_sub": 0.0138, "e_sub": 0.81, "CL0": 0.100,
    "has_tvc": True, "xtvc": 6.20,
}

ALT_M = 6000.0
T_ALT = 288.15 - 0.0065 * ALT_M
P_ALT = 101325.0 * (T_ALT / 288.15) ** (G0 / (0.0065 * 287.05287))
RHO_ALT = P_ALT / (287.05287 * T_ALT)
A_ALT = float(np.sqrt(1.4 * 287.05287 * T_ALT))
V_REF = 200.0
M_REF = V_REF / A_ALT


def compute_derivatives(ac: dict, mach: float = M_REF) -> dict:
    """Compute longitudinal & lateral-directional stability/control derivatives with transonic NP shift."""
    ar = ac["AR"]
    lam_rad = np.radians(ac["sweep_deg"])
    cant_rad = np.radians(ac["cant_deg"])
    s_ref, b, cbar = ac["S"], ac["b"], ac["cbar"]
    w = ac["m"] * G0
    v = mach * A_ALT
    qbar = 0.5 * RHO_ALT * v**2

    if mach < 0.92:
        beta_pg = np.sqrt(max(1.0 - mach**2, 0.14))
        cl_a = (2.0 * np.pi * ar) / (2.0 + np.sqrt(ar**2 * beta_pg**2 * (1.0 + np.tan(lam_rad) ** 2) + 4.0))
    else:
        beta_sup = np.sqrt(max(mach**2 - 1.0, 0.18))
        cl_a_sup = 4.0 / beta_sup * (1.0 - 1.0 / (2.0 * ar * beta_sup))
        w_sup = np.clip((mach - 0.92) / 0.28, 0.0, 1.0)
        beta_92 = np.sqrt(1.0 - 0.92**2)
        cl_a_92 = (2.0 * np.pi * ar) / (2.0 + np.sqrt(ar**2 * beta_92**2 * (1.0 + np.tan(lam_rad) ** 2) + 4.0))
        cl_a = (1.0 - w_sup) * cl_a_92 + w_sup * cl_a_sup

    s_trans = 0.5 * (1.0 + np.tanh((mach - 0.96) / 0.11))
    x_np = ac["x_NP_sub"] + 0.155 * s_trans
    sm = x_np - ac["x_CG"]
    cm_a = -cl_a * sm

    dcd_wave = 0.024 * (np.maximum(mach - 0.86, 0.0) ** 2) / (0.25 + np.maximum(mach - 0.86, 0.0) ** 2)
    cd0 = ac["CD0_sub"] + dcd_wave
    k_ind = 1.0 / (np.pi * ar * ac["e_sub"]) * (1.0 + 0.35 * s_trans)

    cl_trim = w / (qbar * s_ref)
    alpha_trim = (cl_trim - ac["CL0"]) / cl_a
    cd_trim = cd0 + k_ind * cl_trim**2
    cd_a = 2.0 * k_ind * cl_trim * cl_a

    vh = (ac["Sh"] * ac["lh"]) / (s_ref * cbar)
    eta_h = 0.90
    cl_a_h = 3.20 if ac["name"].startswith("F-35") else 3.05
    cl_q = 2.0 * cl_a_h * eta_h * vh
    cm_q = -2.0 * cl_a_h * eta_h * vh * (ac["lh"] / cbar)
    deps_da = min(2.0 * cl_a / (np.pi * ar), 0.85) * (1.0 - 0.45 * s_trans)
    cl_adot = 2.0 * cl_a_h * eta_h * vh * deps_da
    cm_adot = -2.0 * cl_a_h * eta_h * vh * (ac["lh"] / cbar) * deps_da
    cl_ds = eta_h * (ac["Sh"] / s_ref) * cl_a_h * (1.0 - 0.22 * s_trans)
    cm_ds = -cl_ds * (ac["lh"] / cbar)

    if ac["name"].startswith("F-35"):
        eta_v, sigma_v = 0.92, 0.85
        cl_a_v = 2.85 * np.cos(cant_rad) ** 2
        cy_b_tail = -eta_v * (ac["Sv"] / s_ref) * cl_a_v * sigma_v
        cy_b = -0.1500 + cy_b_tail
        cl_b = -(1.0 / 6.0) * 0.3600 * np.tan(lam_rad) + (ac["zv"] / b) * cy_b_tail - 0.015
        cn_b = -0.0850 - (ac["lv"] / b) * cy_b_tail
        cl_p, cn_p, cn_r, cl_r = -0.3200, -0.0450, -0.1650, 0.0620
        cy_p, cy_r = 2.0 * (ac["zv"] / b) * cy_b_tail, -2.0 * (ac["lv"] / b) * cy_b_tail
        cl_da, cn_da = 0.1250, -0.0120
        cy_dr = eta_v * (ac["Sv"] / s_ref) * cl_a_v * 0.60
        cl_dr, cn_dr = (ac["zv"] / b) * cy_dr, -(ac["lv"] / b) * cy_dr
    else:
        cy_b, cl_b, cn_b = -0.4940, -0.1050, 0.1420
        cl_p, cn_p, cn_r, cl_r = -0.2850, -0.0520, -0.1980, 0.0850
        cy_p, cy_r = -0.1320, 0.3650
        cl_da, cn_da = 0.1340, -0.0105
        cy_dr, cl_dr, cn_dr = 0.2920, 0.0420, -0.1380

    return {
        "M": float(mach), "V": float(v), "qbar": float(qbar),
        "CL_trim": float(cl_trim), "CD_trim": float(cd_trim), "alpha_trim_deg": float(np.degrees(alpha_trim)),
        "x_NP": float(x_np), "SM": float(sm),
        "CLa": float(cl_a), "CDa": float(cd_a), "Cma": float(cm_a), "CLq": float(cl_q), "Cmq": float(cm_q),
        "CLadot": float(cl_adot), "Cmadot": float(cm_adot), "CLds": float(cl_ds), "Cmds": float(cm_ds),
        "CD0": float(cd0), "k_ind": float(k_ind),
        "CYb": float(cy_b), "Clb": float(cl_b), "Cnb": float(cn_b), "Clp": float(cl_p), "Cnp": float(cn_p),
        "Cnr": float(cn_r), "Clr": float(cl_r), "CYp": float(cy_p), "CYr": float(cy_r),
        "Clda": float(cl_da), "Cnda": float(cn_da), "CYdr": float(cy_dr), "Cldr": float(cl_dr), "Cndr": float(cn_dr),
    }


def polhamus_aerodynamics(ac: dict, alpha_deg_arr: np.ndarray) -> dict:
    """Polhamus leading-edge/chine vortex-suction nonlinear lift with smooth vortex-burst decay."""
    d = compute_derivatives(ac, M_REF)
    a = np.radians(alpha_deg_arr)
    kp = d["CLa"]
    lam = np.radians(ac["sweep_deg"])
    kv = np.pi * np.sin(lam) * (1.0 + 0.42 / np.cos(lam)) * (1.28 if ac["name"].startswith("F-35") else 1.34)
    a_burst = np.radians(22.5 if ac["name"].startswith("F-35") else 25.0)
    f_burst = 1.0 / (1.0 + np.exp((a - a_burst) / np.radians(3.4)))
    cl_pot = ac["CL0"] + kp * np.sin(a) * (np.cos(a) ** 2)
    cl_vor = kv * f_burst * (np.sin(a) ** 2) * np.cos(a) * (a > 0.0)
    cm_tot = -0.005 + d["Cma"] * np.sin(a) - 0.18 * np.maximum(a - np.radians(15.5), 0.0) ** 1.35
    return {
        "Kp": float(kp), "Kv": float(kv),
        "CL_lin": ac["CL0"] + kp * a, "CL_pot": cl_pot, "CL_tot": cl_pot + cl_vor,
        "Cm_tot": cm_tot, "ds_trim_deg": np.degrees(-cm_tot / d["Cmds"]),
    }


def build_state_space(ac: dict, d: dict) -> dict:
    """Assemble exact 4x4 linearized longitudinal [u, alpha, q, theta] and lateral [beta, p, r, phi] models."""
    m, s_ref, b, cbar = ac["m"], ac["S"], ac["b"], ac["cbar"]
    ixx, iyy, izz, ixz = ac["Ixx"], ac["Iyy"], ac["Izz"], ac["Ixz"]
    u0, qbar = d["V"], d["qbar"]
    th0 = np.radians(d["alpha_trim_deg"])

    xu = -2.0 * d["CD_trim"] * qbar * s_ref / (m * u0)
    xa = (d["CL_trim"] - d["CDa"]) * qbar * s_ref / m
    zu = -2.0 * d["CL_trim"] * qbar * s_ref / (m * u0)
    za = -(d["CLa"] + d["CD_trim"]) * qbar * s_ref / m
    zq = -d["CLq"] * qbar * s_ref * cbar / (2.0 * m * u0)
    zadot = -d["CLadot"] * qbar * s_ref * cbar / (2.0 * m * u0)
    zds = -d["CLds"] * qbar * s_ref / m

    ma = d["Cma"] * qbar * s_ref * cbar / iyy
    mq = d["Cmq"] * qbar * s_ref * (cbar**2) / (2.0 * iyy * u0)
    madot = d["Cmadot"] * qbar * s_ref * (cbar**2) / (2.0 * iyy * u0)
    mds = d["Cmds"] * qbar * s_ref * cbar / iyy

    e_lon = np.array([[1.0, 0.0, 0.0, 0.0], [0.0, u0 - zadot, 0.0, 0.0], [0.0, -madot, 1.0, 0.0], [0.0, 0.0, 0.0, 1.0]])
    a0_lon = np.array([[xu, xa, 0.0, -G0 * np.cos(th0)], [zu, za, u0 + zq, -G0 * np.sin(th0)], [0.0, ma, mq, 0.0], [0.0, 0.0, 1.0, 0.0]])
    b0_lon = np.array([[0.0], [zds], [mds], [0.0]])
    a_lon = la.solve(e_lon, a0_lon)
    b_lon = la.solve(e_lon, b0_lon)

    yb = d["CYb"] * qbar * s_ref / m
    yp = d["CYp"] * qbar * s_ref * b / (2.0 * m * u0)
    yr = d["CYr"] * qbar * s_ref * b / (2.0 * m * u0)
    ydr = d["CYdr"] * qbar * s_ref / m
    lb, lp, lr = d["Clb"] * qbar * s_ref * b / ixx, d["Clp"] * qbar * s_ref * b**2 / (2.0 * ixx * u0), d["Clr"] * qbar * s_ref * b**2 / (2.0 * ixx * u0)
    lda, ldr = d["Clda"] * qbar * s_ref * b / ixx, d["Cldr"] * qbar * s_ref * b / ixx
    nb, n_p, nr = d["Cnb"] * qbar * s_ref * b / izz, d["Cnp"] * qbar * s_ref * b**2 / (2.0 * izz * u0), d["Cnr"] * qbar * s_ref * b**2 / (2.0 * izz * u0)
    nda, ndr = d["Cnda"] * qbar * s_ref * b / izz, d["Cndr"] * qbar * s_ref * b / izz

    e_lat = np.array([[u0, 0.0, 0.0, 0.0], [0.0, 1.0, -ixz / ixx, 0.0], [0.0, -ixz / izz, 1.0, 0.0], [0.0, 0.0, 0.0, 1.0]])
    a0_lat = np.array([[yb, yp, yr - u0, G0 * np.cos(th0)], [lb, lp, lr, 0.0], [nb, n_p, nr, 0.0], [0.0, 1.0, np.tan(th0), 0.0]])
    b0_lat = np.array([[0.0, ydr], [lda, ldr], [nda, ndr], [0.0, 0.0]])
    return {
        "A_lon": a_lon, "B_lon": b_lon, "n_alpha": float((qbar * s_ref * d["CLa"]) / (m * G0)),
        "A_lat": la.solve(e_lat, a0_lat), "B_lat": la.solve(e_lat, b0_lat),
        "Za": float(za), "Zds": float(zds), "Ma": float(ma), "Mq": float(mq), "Mds": float(mds),
    }


def analyze_modes(a_lon: np.ndarray, a_lat: np.ndarray) -> dict:
    """Extract longitudinal & lateral-directional eigenvalues and flying-qualities parameters."""
    eigs_lon = sorted(la.eigvals(a_lon), key=lambda z: z.real, reverse=True)
    eigs_lat = la.eigvals(a_lat)
    z_dr = [z for z in eigs_lat if abs(z.imag) > 1e-3][0]
    real_lat = sorted([z.real for z in eigs_lat if abs(z.imag) <= 1e-3])
    wn_dr = float(abs(z_dr))
    return {
        "lon_eigs": [(float(z.real), float(z.imag)) for z in eigs_lon],
        "lat_eigs": [(float(z.real), float(z.imag)) for z in eigs_lat],
        "unstable_pitch_pole": float(eigs_lon[0].real),
        "t_double_pitch_s": float(np.log(2.0) / max(eigs_lon[0].real, 1e-6)),
        "wn_dr_rad_s": wn_dr,
        "zeta_dr": float(-z_dr.real / wn_dr),
        "tau_roll_s": float(-1.0 / real_lat[0]),
        "lam_spiral": float(real_lat[1]),
    }


def design_fbw_controllers(ss: dict) -> dict:
    """Synthesize LQR + integral n_z longitudinal FBW and lateral-directional yaw-damper SAS."""
    a_sp, b_sp = ss["A_lon"][1:3, 1:3], ss["B_lon"][1:3, :]
    c_nz = np.array([[-ss["Za"] / G0, 0.0]])
    d_nz = np.array([[-ss["Zds"] / G0]])
    a_aug = np.block([[a_sp, np.zeros((2, 1))], [c_nz, np.zeros((1, 1))]])
    b_aug = np.vstack([b_sp, d_nz])
    q_lqr, r_lqr = np.diag([0.65, 0.14, 2.60]), np.array([[36.0]])
    p_ric = la.solve_continuous_are(a_aug, b_aug, q_lqr, r_lqr)
    k_aug = la.solve(r_lqr, b_aug.T @ p_ric)

    sp_eigs = la.eigvals(a_sp - b_sp @ k_aug[:, :2])
    wn_sp = float(abs(sp_eigs[0]))
    zeta_sp = float(-sp_eigs[0].real / wn_sp)
    cap = (wn_sp**2) / ss["n_alpha"]

    a_lat, b_lat = ss["A_lat"], ss["B_lat"]
    p_lat = la.solve_continuous_are(a_lat, b_lat, np.diag([2.5, 0.25, 1.4, 0.35]), np.diag([22.0, 18.0]))
    k_lat = la.solve(np.diag([22.0, 18.0]), b_lat.T @ p_lat)
    lat_cl = la.eigvals(a_lat - b_lat @ k_lat)
    dr_cl = [z for z in lat_cl if abs(z.imag) > 1e-3]
    zeta_dr_cl = float(-dr_cl[0].real / abs(dr_cl[0])) if dr_cl else 1.0
    return {
        "K_aug": [float(x) for x in k_aug.ravel()],
        "K_lat": k_lat.tolist(),
        "sp_cl_eigs": [(float(z.real), float(z.imag)) for z in sp_eigs],
        "wn_sp": wn_sp, "zeta_sp": zeta_sp, "CAP": float(cap),
        "zeta_dr_cl": zeta_dr_cl, "lat_cl_eigs": [(float(z.real), float(z.imag)) for z in lat_cl],
    }


def simulate_eha_pullup(ss: dict, ctrl: dict, t_end: float = 8.0) -> dict:
    """Simulate nonlinear rate- and position-limited EHA actuator closed-loop 3g pull-up maneuver."""
    ka, kq, ki = ctrl["K_aug"]
    wn_act, zeta_act = 35.0, 0.70
    ds_lim, ds_rate_lim = np.radians(25.0), np.radians(60.0)
    t_sim = np.linspace(0.0, t_end, int(t_end * 100) + 1)

    def cmd_dnz(t: float) -> float:
        if t < 0.5:
            return 0.0
        if t < 4.5:
            return 2.0 * (1.0 - np.exp(-(t - 0.5) / 0.12))
        return 2.0 * np.exp(-(t - 4.5) / 0.15)

    def rhs(t: float, y: np.ndarray) -> list[float]:
        x4, xi = y[:4], y[4]
        ds = float(np.clip(y[5], -ds_lim, ds_lim))
        ds_dot = float(np.clip(y[6], -ds_rate_lim, ds_rate_lim))
        xdot4 = ss["A_lon"] @ x4 + ss["B_lon"].ravel() * ds
        dnz = -(ss["Za"] * x4[1] + ss["Zds"] * ds) / G0
        ds_cmd = float(np.clip(-(ka * x4[1] + kq * x4[2] + ki * xi), -ds_lim, ds_lim))
        ds_ddot = wn_act**2 * (ds_cmd - ds) - 2.0 * zeta_act * wn_act * ds_dot
        return [xdot4[0], xdot4[1], xdot4[2], xdot4[3], dnz - cmd_dnz(t), ds_dot, ds_ddot]

    sol = solve_ivp(rhs, (0.0, t_end), np.zeros(7), t_eval=t_sim, rtol=1e-7, atol=1e-9)
    nz = 1.0 + np.array([-(ss["Za"] * sol.y[1, k] + ss["Zds"] * sol.y[5, k]) / G0 for k in range(len(t_sim))])
    return {
        "t": t_sim, "nz": nz, "nz_ref": 1.0 + np.array([cmd_dnz(float(t)) for t in t_sim]),
        "ds_deg": np.degrees(np.clip(sol.y[5], -ds_lim, ds_lim)),
    }
