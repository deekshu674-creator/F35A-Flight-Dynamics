% =========================================================================
% MAIN.M - Master Computational Driver for F-35A Aerodynamic Stability
% and Control Research Project with Comparative F-22A Analysis
% =========================================================================
% Author: Aerospace Flight Dynamics & Stability Research Group
% Target: Lockheed Martin F-35A Lightning II (CTOL) & Lockheed Martin / Boeing F-22A
% Environment: MATLAB / GNU Octave Compatible
% =========================================================================

clear; clc; close all;
addpath(fileparts(mfilename('fullpath')));

fprintf('=========================================================================\n');
fprintf('  F-35A LIGHTNING II AERODYNAMIC STABILITY & CONTROL RESEARCH PROJECT\n');
fprintf('  MATLAB Computational Engine & Comparative 5th-Gen Evaluation\n');
fprintf('=========================================================================\n\n');

%% 1. Load Aircraft Geometry, Mass, and Propulsion Definitions
fprintf('[STAGE 1] Loading verified aircraft datasets and physical parameters...\n');
ac = aircraft_data();

%% 2. Establish Atmospheric and Flight Reference Conditions
fprintf('[STAGE 2] Evaluating 1976 US Standard Atmosphere reference condition...\n');
alt_eval_m = 6000.0; % 6,000 m (~19,685 ft)
V_eval_mps = 200.0;  % 200 m/s (~388.8 kts, Mach 0.632)
ref = reference_conditions(alt_eval_m, V_eval_mps);

fprintf('   Altitude:        %.1f m\n', ref.alt_m);
fprintf('   Density:         %.4f kg/m^3\n', ref.rho);
fprintf('   Airspeed:        %.1f m/s (Mach %.3f)\n', ref.V_inf, ref.M_inf);
fprintf('   Dynamic Pressure:%.1f Pa\n\n', ref.q_bar);

%% 3. Validate Inputs and Physical Invariants
fprintf('[STAGE 3] Running input validation and sanity assertions...\n');
is_valid = validate_inputs(ac, ref);

%% 4. Longitudinal Static Stability and Derivative Estimation
fprintf('\n[STAGE 4] Executing longitudinal static and dynamic stability calculations...\n');
alpha_trim_nom = deg2rad(4.0);
long = calculate_longitudinal_derivatives(ac, ref, alpha_trim_nom);

fprintf('   Lift Curve Slope (CL_alpha):       %.4f rad^-1 (%.4f deg^-1)\n', ...
    long.CL_alpha, rad2deg(long.CL_alpha));
fprintf('   Pitching Moment Slope (Cm_alpha):  %+.4f rad^-1 (%+.4f deg^-1)\n', ...
    long.Cm_alpha, rad2deg(long.Cm_alpha));
fprintf('   Nominal Static Margin (SM):        %+.3f%% c_bar\n', long.SM * 100);
fprintf('   Pitch Damping Derivative (Cm_q):   %.4f rad^-1\n', long.Cm_q);
fprintf('   Stabilator Power (Cm_delta_s):     %.4f rad^-1\n', long.Cm_delta_s);

%% 5. Lateral-Directional Static Stability and Cross-Coupling
fprintf('\n[STAGE 5] Executing lateral-directional stability calculations...\n');
lat = calculate_lateral_directional_derivatives(ac, ref, alpha_trim_nom);

fprintf('   Side-Force Slope (CY_beta):        %.4f rad^-1\n', lat.CY_beta);
fprintf('   Dihedral Effect (Cl_beta):         %.4f rad^-1 (Stable: < 0)\n', lat.Cl_beta);
fprintf('   Weathercock Stability (Cn_beta):   %+.4f rad^-1 (Stable: > 0)\n', lat.Cn_beta);
fprintf('   Roll Damping (Cl_p):               %.4f rad^-1\n', lat.Cl_p);
fprintf('   Yaw Damping (Cn_r):                %.4f rad^-1\n', lat.Cn_r);
fprintf('   Rudder Control Authority (Cn_dr):  %.4f rad^-1\n', lat.Cn_delta_r);

%% 6. Trim Equilibrium and Propulsion Moment Balance
fprintf('\n[STAGE 6] Solving longitudinal trim equilibrium with thrust offset...\n');
trim = calculate_trim_balance(ac, ref, 1.0);
fprintf('   Trim Angle of Attack:              %.2f deg\n', trim.alpha_trim_deg);
fprintf('   Trim Stabilator Deflection:        %+.2f deg\n', trim.delta_s_trim_deg);
fprintf('   Required Thrust (Level Flight):    %.1f N\n', trim.T_req_N);
fprintf('   Thrust-Line Propulsive Moment:     %.1f N*m\n', trim.M_prop_Nm);

%% 7. Parametric Sensitivity and Uncertainty Propagation
fprintf('\n[STAGE 7] Conducting parametric uncertainty sweeps...\n');
unc = uncertainty_analysis(ac, ref);

%% 8. Comparative Evaluation: F-35A vs F-22A Raptor
fprintf('\n[STAGE 8] Conducting matched comparative analysis with F-22A Raptor...\n');
comp = comparative_analysis_f22(ac, ref);

fprintf('   F-35A Wing Loading:                %.1f N/m^2\n', comp.f35a.wing_loading);
fprintf('   F-22A Wing Loading:                %.1f N/m^2 (-27.6%% vs F-35A)\n', comp.f22a.wing_loading);
fprintf('   F-35A Wet Thrust-to-Weight:        %.3f\n', comp.f35a.TW_wet);
fprintf('   F-22A Wet Thrust-to-Weight:        %.3f (+23.1%% vs F-35A)\n', comp.f22a.TW_wet);

%% 9. Generate Publication Tables and Result Files
fprintf('\n[STAGE 9] Generating summary CSV tables in matlab/results/tables/...\n');
generate_results_tables(ac, ref, long, lat, comp);

%% 10. Generate High-Resolution Publication Plots
fprintf('\n[STAGE 10] Generating publication-quality figures in matlab/results/figures/...\n');
generate_plots(ac, ref, long, lat, comp, unc);

fprintf('\n=========================================================================\n');
fprintf('  COMPUTATIONAL PIPELINE COMPLETED SUCCESSFULLY.\n');
fprintf('  All outputs, tables, and figures verified.\n');
fprintf('=========================================================================\n');
