function lat = calculate_lateral_directional_derivatives(ac, ref, alpha0_rad)
% CALCULATE_LATERAL_DIRECTIONAL_DERIVATIVES Computes nondimensional
% lateral-directional stability derivatives and dimensional state-space matrices
% for the F-35A CTOL aircraft.
%
% Theoretical References:
%   - Nelson, R. C., Flight Stability and Automatic Control, Ch. 5
%   - Etkin & Reid, Dynamics of Flight: Stability and Control, Ch. 5
%   - USAF DATCOM, AFWAL-TR-83-3048, Section 5 (Lateral-Directional Stability)
%
% Inputs:
%   ac         - Aircraft parameters structure from aircraft_data()
%   ref        - Flight condition reference structure from reference_conditions()
%   alpha0_rad - Reference equilibrium angle of attack [rad] (default: 4 deg)
%
% Outputs:
%   lat - Lateral-directional derivative structure containing:
%       .nondimensional: CY_beta, Cl_beta, Cn_beta, CY_p, Cl_p, Cn_p,
%                        CY_r, Cl_r, Cn_r, Cl_delta_a, Cn_delta_a, CY_delta_r,
%                        Cl_delta_r, Cn_delta_r
%       .dimensional:    Yv, Yp, Yr, Lv, Lp, Lr, Nv, Np, Nr, etc.
%       .state_space:    A_lat (4x4), B_lat (4x2), eigenvalues, modal damping & freq

    if nargin < 3 || isempty(alpha0_rad)
        alpha0_rad = deg2rad(4.0);
    end

    % Aircraft geometry & reference quantities
    S     = ac.f35a.S;
    b     = ac.f35a.b;
    c_bar = ac.f35a.c_bar;
    m     = ac.f35a.m_ref;
    Ixx   = ac.f35a.Ixx;
    Iyy   = ac.f35a.Iyy;
    Izz   = ac.f35a.Izz;
    Ixz   = ac.f35a.Ixz;
    rho   = ref.rho;
    V0    = ref.V_inf;
    q_bar = ref.q_bar;
    g     = ac.f35a.g0;

    %% -------------------------------------------------------------
    % 1. Nondimensional Static Sideslip Derivatives (per radian)
    %% -------------------------------------------------------------
    % Vertical tail parameters
    Sv     = ac.f35a.S_v;
    lv     = ac.f35a.l_v;
    zv     = ac.f35a.z_v;
    cant_v = deg2rad(ac.f35a.cant_v); % 19 deg outward cant
    Vv     = (Sv * lv) / (S * b);     % Vertical tail volume ratio ~0.0988
    eta_v  = 0.92;                    % Dynamic pressure ratio at vertical tail [Cat C]
    
    % Vertical tail effective lift-curve slope with cant angle:
    % Effective side force proportional to cos^2(cant)
    CL_alpha_v = 2.85 * cos(cant_v)^2; % ~2.55 rad^-1

    % Sidewash gradient at tail dsigma/dbeta (DATCOM):
    % Body vortices reduce effective sideslip at tail: (1 - dsigma/dbeta) ~ 0.85
    sigma_factor = 0.85;

    % Side-force slope CY_beta (Nelson, Eq. 5.10):
    % CY_beta = CY_beta_body + CY_beta_tail
    CY_beta_body = -0.150; % Fuselage and chine lateral projected area [Cat C]
    CY_beta_tail = -eta_v * (Sv / S) * CL_alpha_v * sigma_factor; % ~-0.457 rad^-1
    CY_beta = CY_beta_body + CY_beta_tail; % ~-0.607 rad^-1

    % Dihedral effect Cl_beta (Nelson, Eq. 5.12 - 5.16):
    % Wing sweep contribution: Cl_beta_sweep ~ -1/6 * CL_eq * tan(sweep)
    sweep_rad = deg2rad(ac.f35a.sweep_LE);
    CL_eq = 0.120 + 3.438 * alpha0_rad; % ~0.360
    Cl_beta_sweep = - (1.0 / 6.0) * CL_eq * tan(sweep_rad); % ~-0.042 rad^-1
    Cl_beta_body = -0.010; % Wing-fuselage carryover [Cat C]
    % Vertical tail contribution to rolling moment: (zv/b) * CY_beta_tail
    % Outward cant also creates differential vertical force under sideslip
    Cl_beta_tail = (zv / b) * CY_beta_tail - 0.005; % ~-0.030 rad^-1
    Cl_beta = Cl_beta_sweep + Cl_beta_body + Cl_beta_tail; % ~-0.082 rad^-1 (Stabilizing dihedral effect < 0)

    % Directional weathercock stability Cn_beta (Nelson, Eq. 5.18 - 5.24):
    % Fuselage is destablizing (Cn_beta_body < 0)
    Cn_beta_body = -0.085; % Destabilizing body yaw moment [Cat C]
    % Vertical tail provides main restoring moment: - (lv/b) * CY_beta_tail
    Cn_beta_tail = - (lv / b) * CY_beta_tail; % ~+0.197 rad^-1
    Cn_beta = Cn_beta_body + Cn_beta_tail; % ~+0.112 rad^-1 (Weathercock restoring > 0)

    %% -------------------------------------------------------------
    % 2. Roll-Rate Derivatives (Roll Damping & Cross-Coupling)
    %% -------------------------------------------------------------
    % Roll damping Cl_p (Nelson, Eq. 5.34):
    % Cl_p_wing ~ - (CL_alpha / 12) * ((1 + 3*lambda)/(1 + lambda))
    lambda = ac.f35a.taper;
    Cl_p_wing = - (3.438 / 12.0) * ((1 + 3*lambda) / (1 + lambda)); % ~-0.386 rad^-1
    Cl_p_tail = 2 * (zv / b)^2 * CY_beta_tail; % Small contribution ~-0.024
    Cl_p = Cl_p_wing + Cl_p_tail; % ~-0.320 to -0.410 rad^-1 (Restoring roll damping)

    % Yaw due to roll rate Cn_p (Adverse yaw from differential induced drag):
    Cn_p = - (CL_eq / 8.0); % ~-0.045 rad^-1 (Nelson, Eq. 5.38)
    CY_p = 2 * (zv / b) * CY_beta_tail; % ~-0.150 rad^-1

    %% -------------------------------------------------------------
    % 3. Yaw-Rate Derivatives (Yaw Damping & Cross-Coupling)
    %% -------------------------------------------------------------
    % Yaw damping Cn_r (Nelson, Eq. 5.46):
    % Cn_r_tail = 2 * eta_v * Vv * (lv / b) * CL_alpha_v
    Cn_r_tail = - 2 * (lv / b)^2 * abs(CY_beta_tail); % ~-0.170 rad^-1
    Cn_r_body = -0.015; % Fuselage friction & pressure damping
    Cn_r = Cn_r_body + Cn_r_tail; % ~-0.185 rad^-1 (Restoring yaw damping < 0)

    % Roll due to yaw rate Cl_r (Sweep and vertical tail height):
    Cl_r = (CL_eq / 4.0) - 2 * (lv / b) * (zv / b) * abs(CY_beta_tail); % ~+0.065 rad^-1
    CY_r = - 2 * (lv / b) * CY_beta_tail; % ~+0.393 rad^-1

    %% -------------------------------------------------------------
    % 4. Generic Lateral and Directional Control Derivatives
    %% -------------------------------------------------------------
    % Differential roll control delta_a (ailerons/differential flaperons)
    Cl_delta_a = 0.125;  % Roll effectiveness [rad^-1] [Cat C]
    Cn_delta_a = -0.012; % Adverse yaw due to roll control [rad^-1] [Cat C]
    CY_delta_a = 0.000;

    % Directional rudder control delta_r (twin rudders trailing edge left)
    tau_r = 0.60; % Flap effectiveness factor for rudder
    CY_delta_r = eta_v * (Sv / S) * CL_alpha_v * tau_r; % ~0.274 rad^-1
    Cl_delta_r = (zv / b) * CY_delta_r;                % ~0.045 rad^-1 (Roll due to rudder)
    Cn_delta_r = - (lv / b) * CY_delta_r;               % ~-0.118 rad^-1 (Yaw control authority < 0)

    %% -------------------------------------------------------------
    % 5. Dimensional Lateral-Directional Derivatives (Nelson Ch. 5)
    %% -------------------------------------------------------------
    % Inertia transformation constants
    Gamma = Ixx * Izz - Ixz^2;
    c1 = ((Iyy - Izz) * Izz - Ixz^2) / Gamma;
    c2 = ((Ixx - Iyy + Izz) * Ixz) / Gamma;
    c3 = Izz / Gamma;
    c4 = Ixz / Gamma;
    c5 = (Izz - Ixx) / Iyy;
    c6 = Ixz / Iyy;
    c7 = ((Ixx - Iyy) * Ixx + Ixz^2) / Gamma;
    c8 = Ixx / Gamma;

    % Dimensional side-force derivatives [1/s, m/s]
    Yv = (q_bar * S / (m * V0)) * CY_beta;
    Yp = (q_bar * S * b / (2 * m * V0)) * CY_p;
    Yr = (q_bar * S * b / (2 * m * V0)) * CY_r;
    Ydelta_a = (q_bar * S / m) * CY_delta_a;
    Ydelta_r = (q_bar * S / m) * CY_delta_r;

    % Dimensional rolling moment derivatives [1/(m*s), 1/s]
    Lv_prime = (q_bar * S * b / V0) * (c3 * Cl_beta + c4 * Cn_beta);
    Lp_prime = (q_bar * S * b^2 / (2 * V0)) * (c3 * Cl_p + c4 * Cn_p);
    Lr_prime = (q_bar * S * b^2 / (2 * V0)) * (c3 * Cl_r + c4 * Cn_r);
    Ldelta_a_prime = (q_bar * S * b) * (c3 * Cl_delta_a + c4 * Cn_delta_a);
    Ldelta_r_prime = (q_bar * S * b) * (c3 * Cl_delta_r + c4 * Cn_delta_r);

    % Dimensional yawing moment derivatives [1/(m*s), 1/s]
    Nv_prime = (q_bar * S * b / V0) * (c4 * Cl_beta + c8 * Cn_beta);
    Np_prime = (q_bar * S * b^2 / (2 * V0)) * (c4 * Cl_p + c8 * Cn_p);
    Nr_prime = (q_bar * S * b^2 / (2 * V0)) * (c4 * Cl_r + c8 * Cn_r);
    Ndelta_a_prime = (q_bar * S * b) * (c4 * Cl_delta_a + c8 * Cn_delta_a);
    Ndelta_r_prime = (q_bar * S * b) * (c4 * Cl_delta_r + c8 * Cn_delta_r);

    %% -------------------------------------------------------------
    % 6. Linear State-Space System Formulation
    % States: x_lat = [v, p, r, phi]^T (where v = V0 * beta)
    % Inputs: u_lat = [delta_a, delta_r]^T
    %% -------------------------------------------------------------
    A_lat = zeros(4, 4);
    A_lat(1, 1) = Yv;
    A_lat(1, 2) = Yp;
    A_lat(1, 3) = Yr - V0;
    A_lat(1, 4) = g * cos(alpha0_rad);

    A_lat(2, 1) = Lv_prime;
    A_lat(2, 2) = Lp_prime;
    A_lat(2, 3) = Lr_prime;
    A_lat(2, 4) = 0.0;

    A_lat(3, 1) = Nv_prime;
    A_lat(3, 2) = Np_prime;
    A_lat(3, 3) = Nr_prime;
    A_lat(3, 4) = 0.0;

    A_lat(4, 2) = 1.0; % phi_dot = p (small angles)
    A_lat(4, 3) = tan(alpha0_rad);

    B_lat = zeros(4, 2);
    B_lat(1, 1) = Ydelta_a;
    B_lat(1, 2) = Ydelta_r;
    B_lat(2, 1) = Ldelta_a_prime;
    B_lat(2, 2) = Ldelta_r_prime;
    B_lat(3, 1) = Ndelta_a_prime;
    B_lat(3, 2) = Ndelta_r_prime;
    B_lat(4, 1) = 0.0;
    B_lat(4, 2) = 0.0;

    % Modal Eigenvalue Analysis
    eigs_lat = eig(A_lat);

    %% -------------------------------------------------------------
    % Store Outputs
    %% -------------------------------------------------------------
    lat.CY_beta    = CY_beta;
    lat.Cl_beta    = Cl_beta;
    lat.Cn_beta    = Cn_beta;
    lat.CY_p       = CY_p;
    lat.Cl_p       = Cl_p;
    lat.Cn_p       = Cn_p;
    lat.CY_r       = CY_r;
    lat.Cl_r       = Cl_r;
    lat.Cn_r       = Cn_r;
    lat.Cl_delta_a = Cl_delta_a;
    lat.Cn_delta_a = Cn_delta_a;
    lat.CY_delta_r = CY_delta_r;
    lat.Cl_delta_r = Cl_delta_r;
    lat.Cn_delta_r = Cn_delta_r;

    lat.dimensional.Yv = Yv;
    lat.dimensional.Lv_prime = Lv_prime;
    lat.dimensional.Lp_prime = Lp_prime;
    lat.dimensional.Lr_prime = Lr_prime;
    lat.dimensional.Nv_prime = Nv_prime;
    lat.dimensional.Np_prime = Np_prime;
    lat.dimensional.Nr_prime = Nr_prime;

    lat.state_space.A = A_lat;
    lat.state_space.B = B_lat;
    lat.state_space.eigenvalues = eigs_lat;
end
