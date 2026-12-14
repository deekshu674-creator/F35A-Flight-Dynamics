function test_sign_conventions()
% TEST_SIGN_CONVENTIONS Verifies mathematical and aerodynamic sign
% consistency across all stability derivative families.
    fprintf('Running test_sign_conventions...\n');

    ac = aircraft_data();
    ref = reference_conditions();
    long = calculate_longitudinal_derivatives(ac, ref);
    lat = calculate_lateral_directional_derivatives(ac, ref);

    % Longitudinal checks
    assert(long.CL_alpha > 0, 'Sign Error: CL_alpha must be positive.');
    assert(long.CD_alpha > 0, 'Sign Error: CD_alpha must be positive for positive lift.');
    % RSS airframe: Cm_alpha > 0 (subsonic relaxed static stability)
    assert(long.Cm_alpha > 0, 'Sign Error: F-35A bare-airframe Cm_alpha should be positive (RSS).');
    assert(long.Cm_q < 0, 'Sign Error: Pitch damping Cm_q must be negative (restoring).');
    assert(long.Cm_delta_s < 0, 'Sign Error: Stabilator control power Cm_delta_s must be negative.');

    % Lateral-directional checks
    assert(lat.CY_beta < 0, 'Sign Error: Side-force slope CY_beta must be negative.');
    assert(lat.Cl_beta < 0, 'Sign Error: Dihedral effect Cl_beta must be negative for stabilizing roll.');
    assert(lat.Cn_beta > 0, 'Sign Error: Directional weathercock stability Cn_beta must be positive.');
    assert(lat.Cl_p < 0, 'Sign Error: Roll damping Cl_p must be negative (restoring).');
    assert(lat.Cn_r < 0, 'Sign Error: Yaw damping Cn_r must be negative (restoring).');
    assert(lat.Cl_delta_a > 0, 'Sign Error: Roll control power Cl_delta_a must be positive.');
    assert(lat.Cn_delta_r < 0, 'Sign Error: Rudder yaw control power Cn_delta_r must be negative.');

    fprintf('  PASSED: test_sign_conventions completed with 0 errors.\n');
end
