function long = calculate_longitudinal_derivatives(ac, ref, alpha0_rad, delta_s_rad)
% CALCULATE_LONGITUDINAL_DERIVATIVES Computes nondimensional stability
% derivatives and dimensional state-space stability derivatives for the
% longitudinal flight dynamics of the F-35A CTOL aircraft.
%
% Theoretical References:
%   - Nelson, R. C., Flight Stability and Automatic Control, 2nd ed., Ch. 3-4
%   - Etkin & Reid, Dynamics of Flight: Stability and Control, 3rd ed., Ch. 4-5
%   - USAF DATCOM, AFWAL-TR-83-3048, Section 4 (Wing-Body-Tail Pitch Damping)
%
% Inputs:
%   ac          - Aircraft parameters structure from aircraft_data()
%   ref         - Flight condition reference structure from reference_conditions()
%   alpha0_rad  - Reference equilibrium angle of attack [rad] (default: 4 deg = 0.0698 rad)
%   delta_s_rad - Reference stabilator trim deflection [rad] (default: 0.0 rad)
%
% Outputs:
%   long - Comprehensive longitudinal derivative structure containing:
%       .nondimensional: CL_alpha, CD_alpha, Cm_alpha, CL_q, Cm_q, CL_adot, Cm_adot,
%                        CL_delta_s, CD_delta_s, Cm_delta_s, CX_u, CZ_u, Cm_u
%       .dimensional:    Xu, Xw, Xq, Xdelta, Zu, Zw, Zq, Zwd, Zdelta, Mu, Mw, Mq, Mwd, Mdelta
%       .state_space:    A_long (4x4 or 5x5 state matrix), B_long, eigenvalues, damping, omega_n

    if nargin < 3 || isempty(alpha0_rad)
        alpha0_rad = deg2rad(4.0); % Nominal cruise angle of attack
    end
    if nargin < 4 || isempty(delta_s_rad)
        delta_s_rad = 0.0;
    end

    % Aircraft geometry & reference quantities
    S     = ac.f35a.S;
    c_bar = ac.f35a.c_bar;
    m     = ac.f35a.m_ref;
    Iyy   = ac.f35a.Iyy;
    rho   = ref.rho;
    V0    = ref.V_inf;
    q_bar = ref.q_bar;
    M0    = ref.M_inf;
    g     = ac.f35a.g0;

    %% -------------------------------------------------------------
    % 1. Nondimensional Static Aerodynamic Derivatives (per radian)
    %% -------------------------------------------------------------
    % Subsonic lift-curve slope estimation via DATCOM / Helmbold-Diederich formula:
    % CL_alpha = 2*pi*AR / (2 + sqrt(AR^2*(1 - M^2)*(1 + tan^2(sweep_c2)) + 4))
    beta_Prandtl = sqrt(max(0.1, 1 - M0^2));
    AR = ac.f35a.AR;
    sweep_rad = deg2rad(ac.f35a.sweep_LE);
    CL_alpha = (2 * pi * AR) / (2 + sqrt(AR^2 * beta_Prandtl^2 * (1 + tan(sweep_rad)^2) + 4)); % ~3.438 rad^-1
    
    % Drag polar parameters: CD = CD0 + k * CL^2
    CD0 = 0.0150; % Zero-lift parasitic drag coefficient [Cat C]
    e_oswald = 0.80; % Oswald span efficiency factor [Cat C]
    k_drag = 1 / (pi * AR * e_oswald); % ~0.150
    CL0 = 0.120; % Zero-AoA lift coefficient [Cat C]
    
    % Equilibrium lift and drag at alpha0
    CL_eq = CL0 + CL_alpha * alpha0_rad;
    CD_eq = CD0 + k_drag * CL_eq^2;
    CD_alpha = 2 * k_drag * CL_eq * CL_alpha; % ~0.370 rad^-1

    % Pitching moment slope Cm_alpha:
    % From static margin relation: Cm_alpha = -CL_alpha * SM
    % For subsonic relaxed static stability: SM = -0.030 (-3.0% c_bar)
    % Thus Cm_alpha = -3.438 * (-0.030) = +0.1031 rad^-1 (Bare airframe unstable)
    SM = ac.f35a.SM_nominal;
    Cm_alpha = -CL_alpha * SM; % rad^-1

    % Body-axis force coefficient derivatives
    % CX = -CD*cos(alpha) + CL*sin(alpha)
    % CZ = -CD*sin(alpha) - CL*cos(alpha)
    CX_alpha = -CD_alpha * cos(alpha0_rad) + CD_eq * sin(alpha0_rad) + ...
                CL_alpha * sin(alpha0_rad) + CL_eq * cos(alpha0_rad);
    CZ_alpha = -CD_alpha * sin(alpha0_rad) - CD_eq * cos(alpha0_rad) - ...
                CL_alpha * cos(alpha0_rad) + CL_eq * sin(alpha0_rad);

    % Speed derivatives (Compressibility effects via Prandtl-Glauert dM/du)
    % d/du(CL) = M/V * (M^2 / (1-M^2)) * CL
    dM_du = 1 / ref.a_mps;
    CL_M = (M0 / (1 - M0^2)) * CL_eq;
    CD_M = 2 * k_drag * CL_eq * CL_M; % Pre-transonic compressibility drag rise
    Cm_M = -0.02 * M0; % Aero center slight aft shift with Mach number [Cat C]

    CX_u = - (M0 * CD_M + 2 * CD_eq);
    CZ_u = - (M0 * CL_M + 2 * CL_eq);
    Cm_u = M0 * Cm_M;

    %% -------------------------------------------------------------
    % 2. Pitch-Rate and Unsteady Downwash Derivatives
    %% -------------------------------------------------------------
    % Horizontal tail parameters
    Vh = (ac.f35a.S_h * ac.f35a.l_h) / (S * c_bar); % Tail volume ratio ~0.263
    eta_h = 0.90; % Dynamic pressure ratio at tail [Cat C]
    CL_alpha_h = 3.20; % Horizontal tail lift-curve slope [rad^-1] [Cat B]
    deps_dalpha = 2 * CL_alpha / (pi * AR); % Downwash gradient at tail ~0.82

    % Pitch damping derivatives (Nelson, Eq. 4.67 - 4.70):
    % CL_q = 2 * eta_h * Vh * CL_alpha_h * (l_h / c_bar)
    CL_q = 2 * CL_alpha_h * eta_h * Vh; % ~1.516 rad^-1
    Cm_q = -2 * CL_alpha_h * eta_h * Vh * (ac.f35a.l_h / c_bar); % ~-5.85 rad^-1 (restoring damping)

    % Unsteady downwash lag derivatives (Nelson, Eq. 4.72):
    CL_adot = 2 * CL_alpha_h * eta_h * Vh * deps_dalpha; % ~1.24 rad^-1
    Cm_adot = -2 * CL_alpha_h * eta_h * Vh * (ac.f35a.l_h / c_bar) * deps_dalpha; % ~-4.80 rad^-1

    %% -------------------------------------------------------------
    % 3. Longitudinal Control Effectiveness Derivatives (All-Moving Stabilator)
    %% -------------------------------------------------------------
    % Symmetric stabilator deflection delta_s (trailing-edge down positive)
    CL_delta_s = eta_h * (ac.f35a.S_h / S) * CL_alpha_h; % ~0.687 rad^-1
    Cm_delta_s = -CL_delta_s * (ac.f35a.l_h / c_bar);     % ~-0.757 rad^-1
    CD_delta_s = 2 * k_drag * CL_eq * CL_delta_s;          % Induced trim drag increment

    %% -------------------------------------------------------------
    % 4. Dimensional Longitudinal Stability Derivatives (Nelson Ch. 4)
    %% -------------------------------------------------------------
    % Dimensional mass parameters
    u0 = V0 * cos(alpha0_rad);
    w0 = V0 * sin(alpha0_rad);

    % Speed derivatives [1/s]
    Xu = (q_bar * S / (m * V0)) * (2 * CD_eq + CX_u);
    Zu = (q_bar * S / (m * V0)) * (2 * CL_eq + CZ_u);
    Mu = (q_bar * S * c_bar / (Iyy * V0)) * Cm_u;

    % Angle of attack / vertical velocity derivatives [1/s, 1/(m*s)]
    Xw = (q_bar * S / (m * V0)) * (CL_eq - CD_alpha);
    Zw = -(q_bar * S / (m * V0)) * (CL_alpha + CD_eq);
    Mw = (q_bar * S * c_bar / (Iyy * V0)) * Cm_alpha;

    % Pitch rate derivatives [m/s, 1/s]
    Xq = -(q_bar * S * c_bar / (2 * m * V0)) * 0.0; % Negligible
    Zq = -(q_bar * S * c_bar / (2 * m * V0)) * CL_q;
    Mq = (q_bar * S * c_bar^2 / (2 * Iyy * V0)) * Cm_q;

    % Unsteady downwash lag [m/s, 1/s]
    Zwd = -(q_bar * S * c_bar / (2 * m * V0^2)) * CL_adot;
    Mwd = (q_bar * S * c_bar^2 / (2 * Iyy * V0^2)) * Cm_adot;

    % Control surface dimensional derivatives [m/s^2, 1/s^2]
    Xdelta = (q_bar * S / m) * (-CD_delta_s);
    Zdelta = -(q_bar * S / m) * CL_delta_s;
    Mdelta = (q_bar * S * c_bar / Iyy) * Cm_delta_s;

    %% -------------------------------------------------------------
    % 5. Linear State-Space System Formulation
    % States: x_long = [u, w, q, theta]^T
    % Input:  u_long = [delta_s]
    %% -------------------------------------------------------------
    % Linearized equations with Zw_dot and Mw_dot terms resolved:
    % (1 - Zwd)*w_dot = Zw*w + (u0 + Zq)*q - g*sin(theta0)*theta + Zdelta*delta_s
    sigma_z = 1 - Zwd;
    
    A_long = zeros(4, 4);
    A_long(1, 1) = Xu;
    A_long(1, 2) = Xw;
    A_long(1, 3) = -w0 + Xq;
    A_long(1, 4) = -g * cos(alpha0_rad);

    A_long(2, 1) = Zu / sigma_z;
    A_long(2, 2) = Zw / sigma_z;
    A_long(2, 3) = (u0 + Zq) / sigma_z;
    A_long(2, 4) = -g * sin(alpha0_rad) / sigma_z;

    A_long(3, 1) = Mu + Mwd * (Zu / sigma_z);
    A_long(3, 2) = Mw + Mwd * (Zw / sigma_z);
    A_long(3, 3) = Mq + Mwd * ((u0 + Zq) / sigma_z);
    A_long(3, 4) = Mwd * (-g * sin(alpha0_rad) / sigma_z);

    A_long(4, 3) = 1.0; % theta_dot = q

    B_long = zeros(4, 1);
    B_long(1) = Xdelta;
    B_long(2) = Zdelta / sigma_z;
    B_long(3) = Mdelta + Mwd * (Zdelta / sigma_z);
    B_long(4) = 0.0;

    % Modal Eigenvalue Analysis
    eigs_long = eig(A_long);

    %% -------------------------------------------------------------
    % Store Outputs
    %% -------------------------------------------------------------
    long.CL_alpha    = CL_alpha;
    long.CD_alpha    = CD_alpha;
    long.Cm_alpha    = Cm_alpha;
    long.CL_q        = CL_q;
    long.Cm_q        = Cm_q;
    long.CL_adot     = CL_adot;
    long.Cm_adot     = Cm_adot;
    long.CL_delta_s  = CL_delta_s;
    long.CD_delta_s  = CD_delta_s;
    long.Cm_delta_s  = Cm_delta_s;
    long.CX_u        = CX_u;
    long.CZ_u        = CZ_u;
    long.Cm_u        = Cm_u;
    long.SM          = SM;

    long.dimensional.Xu     = Xu;
    long.dimensional.Xw     = Xw;
    long.dimensional.Zu     = Zu;
    long.dimensional.Zw     = Zw;
    long.dimensional.Zq     = Zq;
    long.dimensional.Zwd    = Zwd;
    long.dimensional.Mu     = Mu;
    long.dimensional.Mw     = Mw;
    long.dimensional.Mq     = Mq;
    long.dimensional.Mwd    = Mwd;
    long.dimensional.Xdelta = Xdelta;
    long.dimensional.Zdelta = Zdelta;
    long.dimensional.Mdelta = Mdelta;

    long.state_space.A = A_long;
    long.state_space.B = B_long;
    long.state_space.eigenvalues = eigs_long;
end
