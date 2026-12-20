function test_input_validation()
% TEST_INPUT_VALIDATION Tests assertion triggers on invalid aircraft inputs.
    fprintf('Running test_input_validation...\n');

    ac = aircraft_data();
    ref = reference_conditions();

    % Valid inputs should pass without error
    try
        validate_inputs(ac, ref);
    catch ME
        error('Validation Error: Legitimate input data failed validation: %s', ME.message);
    end

    % Invalid negative wing area should throw assertion
    ac_bad = ac;
    ac_bad.f35a.S = -10.0;
    passed = false;
    try
        validate_inputs(ac_bad, ref);
    catch
        passed = true;
    end
    assert(passed, 'Validation Error: Failed to catch negative wing area.');

    fprintf('  PASSED: test_input_validation correctly rejects malformed data.\n');
end
