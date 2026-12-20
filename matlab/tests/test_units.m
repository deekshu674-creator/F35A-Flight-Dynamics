function test_units()
% TEST_UNITS Verifies unit conversions and dimensional consistency.
    fprintf('Running test_units...\n');
    
    % Test angle conversions
    assert(abs(deg2rad(180) - pi) < 1e-12, 'Unit Error: deg2rad failed.');
    assert(abs(rad2deg(pi) - 180) < 1e-12, 'Unit Error: rad2deg failed.');

    % Test length conversions: 1 ft = 0.3048 m exactly
    b_ft = 35.0;
    b_m = b_ft * 0.3048;
    assert(abs(b_m - 10.668) < 1e-6, 'Unit Error: Foot to meter conversion mismatch.');

    % Test area conversions: 1 ft^2 = 0.3048^2 m^2 = 0.09290304 m^2
    S_ft2 = 460.0;
    S_m2 = S_ft2 * 0.09290304;
    assert(abs(S_m2 - 42.7354) < 1e-3, 'Unit Error: Area conversion mismatch.');

    % Test force conversions: 1 lbf = 4.4482216152605 N
    T_lbf = 43000.0;
    T_N = T_lbf * 4.4482216152605;
    assert(abs(T_N - 191273.5) < 10.0, 'Unit Error: Force conversion mismatch.');

    fprintf('  PASSED: test_units completed with 0 errors.\n');
end
