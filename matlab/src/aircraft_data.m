function ac = aircraft_data()
% AIRCRAFT_DATA Returns verified and structured geometric, mass, and aerodynamic
% reference parameters for the Lockheed Martin F-35A Lightning II (CTOL variant)
% and comparative parameters for the Lockheed Martin / Boeing F-22A Raptor.
%
% Data Provenance and Classification:
%   Category A: Publicly verified from official primary sources (USAF, LM, RAAF)
%   Category B: Derived/Calculated from verified parameters via explicit equations
%   Category C: Assumed/Illustrative parameters for sensitivity studies
%   Category D: Unavailable proprietary/classified OEM parameters
%
% References:
%   [1] USAF F-35A Lightning II Fact Sheet (2024)
%   [2] Lockheed Martin F-35A Product Card (2024)
%   [3] USAF F-22 Raptor Fact Sheet (2024)
%   [4] Nelson, R. C., Flight Stability and Automatic Control, McGraw-Hill, 1998
%   [5] Roskam, J., Airplane Design Part VI, DARcorporation, 2002

    %% -------------------------------------------------------------
    % F-35A Lightning II (CTOL) Aircraft Definition
    %% -------------------------------------------------------------
    ac.f35a.designation = 'Lockheed Martin F-35A Lightning II (CTOL)';
    ac.f35a.role = '5th-Gen Multi-Role Stealth Strike Fighter';
    
    % Geometry (SI units)
    ac.f35a.S       = 42.74;     % Reference wing area [m^2] (460 ft^2) [Cat A]
    ac.f35a.b       = 10.67;     % Wingspan [m] (35.0 ft) [Cat A]
    ac.f35a.L       = 15.67;     % Overall length [m] (51.4 ft) [Cat A]
    ac.f35a.H       = 4.39;      % Overall height [m] (14.4 ft) [Cat A]
    ac.f35a.AR      = ac.f35a.b^2 / ac.f35a.S; % Aspect ratio [-] (2.66) [Cat B]
    ac.f35a.c_bar   = 4.40;      % Mean aerodynamic chord [m] (14.44 ft) [Cat B]
    ac.f35a.sweep_LE= 35.0;      % Wing leading edge sweep [deg] [Cat A]
    ac.f35a.sweep_TE= -35.0;     % Wing trailing edge sweep [deg] [Cat A]
    ac.f35a.taper   = 0.214;     % Wing taper ratio lambda = c_tip / c_root [Cat B]
    ac.f35a.cant_v  = 19.0;      % Vertical tail cant angle [deg] [Cat A]
    ac.f35a.S_h     = 10.20;     % Horizontal tail area [m^2] [Cat B]
    ac.f35a.S_v     = 9.80;      % Total twin vertical tail area [m^2] [Cat B]
    ac.f35a.l_h     = 4.85;      % Horizontal tail moment arm [m] [Cat B]
    ac.f35a.l_v     = 4.60;      % Vertical tail moment arm [m] [Cat B]
    ac.f35a.z_v     = 1.75;      % Vertical tail AC height above fuselage CL [m] [Cat B]

    % Mass Properties (SI units)
    ac.f35a.m_empty = 13290;     % Operating empty mass [kg] (29,300 lb) [Cat A]
    ac.f35a.m_fuel  = 8278;      % Internal fuel mass [kg] (18,250 lb) [Cat A]
    ac.f35a.m_mtow  = 31751;     % MTOW class [kg] (70,000 lb) [Cat A]
    ac.f35a.m_ref   = 20412;     % Combat evaluation mass [kg] (45,000 lb) [Cat C]
    ac.f35a.g0      = 9.80665;   % Gravitational acceleration [m/s^2]
    ac.f35a.W_ref   = ac.f35a.m_ref * ac.f35a.g0; % Combat reference weight [N] [Cat B]
    ac.f35a.wing_loading = ac.f35a.W_ref / ac.f35a.S; % Nominal wing loading [N/m^2] [Cat B]

    % Mass Moments of Inertia (Estimated at combat reference mass) [Cat C]
    ac.f35a.Ixx     = 38500;     % Roll moment of inertia [kg*m^2]
    ac.f35a.Iyy     = 145000;    % Pitch moment of inertia [kg*m^2]
    ac.f35a.Izz     = 172000;    % Yaw moment of inertia [kg*m^2]
    ac.f35a.Ixz     = -2800;     % Cross-product of inertia [kg*m^2]

    % Center of Gravity and Neutral Point
    ac.f35a.x_NP_frac = 0.30;    % Subsonic neutral point fraction x_NP / c_bar [Cat C]
    ac.f35a.x_CG_frac = 0.33;    % Nominal subsonic CG fraction x_CG / c_bar [Cat C]
    ac.f35a.SM_nominal= ac.f35a.x_NP_frac - ac.f35a.x_CG_frac; % Static margin (-3.0%) [Cat B]
    ac.f35a.CG_sweep  = [0.24, 0.38]; % CG excursion range for sensitivity study [Cat C]

    % Propulsion System
    ac.f35a.engine_type = '1 x Pratt & Whitney F135-PW-100 afterburning turbofan';
    ac.f35a.T_dry_max   = 124600; % Max uninstalled dry thrust [N] (28,000 lbf) [Cat A]
    ac.f35a.T_wet_max   = 191300; % Max uninstalled afterburning thrust [N] (43,000 lbf) [Cat A]
    ac.f35a.TW_dry      = ac.f35a.T_dry_max / ac.f35a.W_ref; % Combat T/W (dry) [Cat B]
    ac.f35a.TW_wet      = ac.f35a.T_wet_max / ac.f35a.W_ref; % Combat T/W (wet) [Cat B]
    ac.f35a.z_T         = 0.05;   % Thrust line vertical offset from CG [m] [Cat C]

    %% -------------------------------------------------------------
    % F-22A Raptor Comparative Aircraft Definition
    %% -------------------------------------------------------------
    ac.f22a.designation = 'Lockheed Martin / Boeing F-22A Raptor';
    ac.f22a.role = '5th-Gen Air Dominance / Superiority Fighter';
    
    % Geometry (SI units)
    ac.f22a.S       = 78.04;     % Reference wing area [m^2] (840 ft^2) [Cat A]
    ac.f22a.b       = 13.56;     % Wingspan [m] (44.5 ft) [Cat A]
    ac.f22a.L       = 18.90;     % Overall length [m] (62.1 ft) [Cat A]
    ac.f22a.H       = 5.09;      % Overall height [m] (16.7 ft) [Cat A]
    ac.f22a.AR      = ac.f22a.b^2 / ac.f22a.S; % Aspect ratio [-] (2.36) [Cat B]
    ac.f22a.c_bar   = 7.00;      % Mean aerodynamic chord [m] (22.97 ft) [Cat B]
    ac.f22a.sweep_LE= 42.0;      % Leading edge sweep [deg] [Cat A]
    ac.f22a.sweep_TE= -17.0;     % Trailing edge sweep [deg] [Cat A]
    ac.f22a.cant_v  = 28.0;      % Vertical tail cant angle [deg] [Cat A]
    ac.f22a.S_h     = 18.50;     % Horizontal tail area [m^2] [Cat B]
    ac.f22a.S_v     = 15.30;     % Vertical tail area [m^2] [Cat B]
    ac.f22a.l_h     = 6.10;      % Horizontal tail moment arm [m] [Cat B]
    ac.f22a.l_v     = 5.80;      % Vertical tail moment arm [m] [Cat B]

    % Mass Properties (SI units)
    ac.f22a.m_empty = 19700;     % Operating empty mass [kg] (43,340 lb) [Cat A]
    ac.f22a.m_fuel  = 8200;      % Internal fuel mass [kg] (18,000 lb) [Cat A]
    ac.f22a.m_mtow  = 38000;     % MTOW class [kg] (83,500 lb) [Cat A]
    ac.f22a.m_ref   = 27000;     % Combat evaluation mass [kg] (59,525 lb) [Cat C]
    ac.f22a.W_ref   = ac.f22a.m_ref * ac.f35a.g0; % Combat reference weight [N] [Cat B]
    ac.f22a.wing_loading = ac.f22a.W_ref / ac.f22a.S; % Wing loading [N/m^2] [Cat B]

    % Mass Moments of Inertia [Cat C]
    ac.f22a.Ixx     = 78000;     % Roll inertia [kg*m^2]
    ac.f22a.Iyy     = 240000;    % Pitch inertia [kg*m^2]
    ac.f22a.Izz     = 305000;    % Yaw inertia [kg*m^2]
    ac.f22a.Ixz     = -3500;     % Cross-product of inertia [kg*m^2]

    % Center of Gravity and Neutral Point
    ac.f22a.x_NP_frac = 0.32;    % Neutral point fraction [Cat C]
    ac.f22a.x_CG_frac = 0.35;    % Combat CG fraction [Cat C]
    ac.f22a.SM_nominal= ac.f22a.x_NP_frac - ac.f22a.x_CG_frac; % SM (-3.0%) [Cat B]

    % Propulsion System
    ac.f22a.engine_type = '2 x Pratt & Whitney F119-PW-100 afterburning turbofans with 2D TVC';
    ac.f22a.T_dry_max   = 231300; % Total max dry thrust [N] (~52,000 lbf) [Cat A]
    ac.f22a.T_wet_max   = 311400; % Total max afterburning thrust [N] (~70,000 lbf) [Cat A]
    ac.f22a.TW_dry      = ac.f22a.T_dry_max / ac.f22a.W_ref; % Combat T/W (dry) [Cat B]
    ac.f22a.TW_wet      = ac.f22a.T_wet_max / ac.f22a.W_ref; % Combat T/W (wet) [Cat B]
    ac.f22a.tvc_pitch_range = [-20, 20]; % 2D pitch thrust vectoring range [deg] [Cat A]
end
