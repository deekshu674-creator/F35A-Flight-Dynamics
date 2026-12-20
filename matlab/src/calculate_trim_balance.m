function trim = calculate_trim_balance(ac, ref, target_nz, alt_m, V_inf)
% CALCULATE_TRIM_BALANCE Solves simultaneous longitudinal force and moment
% equilibrium equations for lift, drag, pitching moment, and engine thrust.
%
% Equilibrium Equations (Steady Level Flight or Pull-Up):
%   1. L + T * sin(alpha + alpha_T) = m * g * nz
%   2. T * cos(alpha + alpha_T) - D = 0  (Level steady flight)
%   3. M_aero + M_prop = 0
%      q_bar * S * c_bar * (Cm0 + Cm_alpha * alpha + Cm_delta_s * delta_s) + T * z_T = 0
%
% Inputs:
%   ac        - Aircraft parameters structure
%   ref       - Atmospheric reference structure
%   target_nz - Target load factor [g] (default: 1.0)
%   alt_m     - Flight altitude [m]
%   V_inf     - True airspeed [m/s]
%
% Outputs:
%   trim - Structure containing trim alpha, stabilator deflection delta_s,
%          required thrust T_req, and propulsive moment M_prop.

    if nargin < 3 || isempty(target_nz)
        target_nz = 1.0;
    end
    if nargin >= 4 && ~isempty(alt_m)
        ref = reference_conditions(alt_m, V_inf);
    end

    S     = ac.f35a.S;
    c_bar = ac.f35a.c_bar;
    W     = ac.f35a.W_ref;
    q_bar = ref.q_bar;
    z_T   = ac.f35a.z_T; % 0.05 m thrust vertical offset

    % Aerodynamic baseline parameters
    CL0 = 0.120;
    CL_alpha = 3.438; % rad^-1
    CD0 = 0.0150;
    k_drag = 0.150;
    Cm0 = -0.005;
    Cm_alpha = 0.1031; % rad^-1
    CL_delta_s = 0.687; % rad^-1
    Cm_delta_s = -0.757; % rad^-1

    % Required lift for target load factor
    L_req = W * target_nz;
    CL_req = L_req / (q_bar * S);

    % Solve for trim angle of attack (approximate assuming delta_s small contribution to lift)
    alpha_trim_rad = (CL_req - CL0) / CL_alpha;
    alpha_trim_deg = rad2deg(alpha_trim_rad);

    % Required thrust to balance aerodynamic drag
    CD_trim = CD0 + k_drag * CL_req^2;
    D_trim = q_bar * S * CD_trim;
    T_req = D_trim / cos(alpha_trim_rad); % Thrust along engine axis

    % Propulsive pitching moment from thrust line offset:
    % M_prop = T * z_T (positive pitching moment if thrust line below CG)
    M_prop = T_req * z_T;
    Delta_Cm_prop = M_prop / (q_bar * S * c_bar);

    % Solve for trim stabilator deflection delta_s
    % Cm0 + Cm_alpha * alpha + Cm_delta_s * delta_s + Delta_Cm_prop = 0
    delta_s_trim_rad = - (Cm0 + Cm_alpha * alpha_trim_rad + Delta_Cm_prop) / Cm_delta_s;
    delta_s_trim_deg = rad2deg(delta_s_trim_rad);

    % Store results
    trim.target_nz        = target_nz;
    trim.CL_req           = CL_req;
    trim.CD_trim          = CD_trim;
    trim.D_trim_N         = D_trim;
    trim.T_req_N          = T_req;
    trim.M_prop_Nm        = M_prop;
    trim.Delta_Cm_prop    = Delta_Cm_prop;
    trim.alpha_trim_deg   = alpha_trim_deg;
    trim.delta_s_trim_deg = delta_s_trim_deg;
end
