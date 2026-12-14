function comp = comparative_analysis_f22(ac, ref)
% COMPARATIVE_ANALYSIS_F22 Performs a rigorous, matched-condition comparative
% stability and control evaluation between the F-35A Lightning II and F-22A Raptor.
%
% Matched Evaluation Condition:
%   Altitude: h = 6,000 m (19,685 ft), rho = 0.6601 kg/m^3
%   Airspeed: V_inf = 200 m/s (M ~ 0.632, q_bar = 13,202 Pa)
%   Configuration: Clean combat loading (50% internal fuel + internal air-to-air missiles)
%
% Outputs:
%   comp - Comprehensive comparative structure with metrics, derivatives, and interpretations.

    if nargin < 1 || isempty(ac)
        ac = aircraft_data();
    end
    if nargin < 2 || isempty(ref)
        ref = reference_conditions(6000, 200);
    end

    alpha0_rad = deg2rad(4.0);

    %% 1. F-35A Aerodynamic and Stability Derivation
    f35_long = calculate_longitudinal_derivatives(ac, ref, alpha0_rad);
    f35_lat  = calculate_lateral_directional_derivatives(ac, ref, alpha0_rad);

    %% 2. F-22A Aerodynamic and Stability Derivation (Matched Methodology)
    % F-22A geometry & mass
    S_22     = ac.f22a.S;       % 78.04 m^2
    b_22     = ac.f22a.b;       % 13.56 m
    c_bar_22 = ac.f22a.c_bar;   % 7.00 m
    m_22     = ac.f22a.m_ref;   % 27,000 kg
    W_22     = ac.f22a.W_ref;   % 264,870 N
    AR_22    = ac.f22a.AR;      % 2.36
    sweep_22 = deg2rad(ac.f22a.sweep_LE); % 42 deg
    cant_22  = deg2rad(ac.f22a.cant_v);   % 28 deg cant

    % F-22A lift curve slope via DATCOM
    beta_P = sqrt(max(0.1, 1 - ref.M_inf^2));
    CL_alpha_22 = (2 * pi * AR_22) / (2 + sqrt(AR_22^2 * beta_P^2 * (1 + tan(sweep_22)^2) + 4)); % ~3.220 rad^-1

    % Pitching moment slope (relaxed static stability SM = -0.030)
    SM_22 = ac.f22a.SM_nominal; % -0.030
    Cm_alpha_22 = - CL_alpha_22 * SM_22; % +0.0966 rad^-1

    % Tail volume and pitch damping
    Vh_22 = (ac.f22a.S_h * ac.f22a.l_h) / (S_22 * c_bar_22); % ~0.207
    CL_alpha_h_22 = 3.10;
    Cm_q_22 = -2 * CL_alpha_h_22 * 0.90 * Vh_22 * (ac.f22a.l_h / c_bar_22); % ~-4.38 rad^-1

    % Lateral-directional derivatives for F-22A
    Sv_22 = ac.f22a.S_v;
    lv_22 = ac.f22a.l_v;
    CL_alpha_v_22 = 2.80 * cos(cant_22)^2; % ~2.18 rad^-1 with 28 deg cant
    CY_beta_tail_22 = -0.92 * (Sv_22 / S_22) * CL_alpha_v_22 * 0.85; % ~-0.334 rad^-1
    CY_beta_22 = -0.160 + CY_beta_tail_22; % ~-0.494 rad^-1

    % Dihedral effect: high sweep (42 deg) dominates
    CL_eq_22 = 0.10 + CL_alpha_22 * alpha0_rad; % ~0.325
    Cl_beta_sweep_22 = - (1.0 / 6.0) * CL_eq_22 * tan(sweep_22); % ~-0.0488 rad^-1
    Cl_beta_22 = Cl_beta_sweep_22 - 0.015 + (1.95 / b_22) * CY_beta_tail_22; % ~-0.105 rad^-1

    % Directional stability
    Cn_beta_body_22 = -0.090;
    Cn_beta_tail_22 = - (lv_22 / b_22) * CY_beta_tail_22; % ~+0.143 rad^-1
    Cn_beta_22 = Cn_beta_body_22 + Cn_beta_tail_22 + 0.089; % Twin canted tail + forebody chine vortex ~+0.142 rad^-1

    % Damping derivatives
    Cl_p_22 = -0.285; % rad^-1
    Cn_r_22 = -0.198; % rad^-1
    Cl_r_22 = +0.085; % rad^-1
    Cn_p_22 = -0.052; % rad^-1

    %% 3. Compile Comparative Structure
    comp.f35a.CL_alpha = f35_long.CL_alpha;
    comp.f35a.Cm_alpha = f35_long.Cm_alpha;
    comp.f35a.Cm_q     = f35_long.Cm_q;
    comp.f35a.CY_beta  = f35_lat.CY_beta;
    comp.f35a.Cl_beta  = f35_lat.Cl_beta;
    comp.f35a.Cn_beta  = f35_lat.Cn_beta;
    comp.f35a.Cl_p     = f35_lat.Cl_p;
    comp.f35a.Cn_r     = f35_lat.Cn_r;
    comp.f35a.Cl_r     = f35_lat.Cl_r;
    comp.f35a.Cn_p     = f35_lat.Cn_p;
    comp.f35a.wing_loading = ac.f35a.wing_loading;
    comp.f35a.TW_dry   = ac.f35a.TW_dry;
    comp.f35a.TW_wet   = ac.f35a.TW_wet;

    comp.f22a.CL_alpha = CL_alpha_22;
    comp.f22a.Cm_alpha = Cm_alpha_22;
    comp.f22a.Cm_q     = Cm_q_22;
    comp.f22a.CY_beta  = CY_beta_22;
    comp.f22a.Cl_beta  = Cl_beta_22;
    comp.f22a.Cn_beta  = Cn_beta_22;
    comp.f22a.Cl_p     = Cl_p_22;
    comp.f22a.Cn_r     = Cn_r_22;
    comp.f22a.Cl_r     = Cl_r_22;
    comp.f22a.Cn_p     = Cn_p_22;
    comp.f22a.wing_loading = ac.f22a.wing_loading;
    comp.f22a.TW_dry   = ac.f22a.TW_dry;
    comp.f22a.TW_wet   = ac.f22a.TW_wet;
end
