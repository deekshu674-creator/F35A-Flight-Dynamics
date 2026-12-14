function run_all_tests()
% RUN_ALL_TESTS Master test suite runner executing all automated unit,
% derivative, sign convention, and validation tests.
    clc;
    fprintf('=========================================================================\n');
    fprintf('  RUNNING AUTOMATED TEST SUITE: F-35A STABILITY & CONTROL PROJECT\n');
    fprintf('=========================================================================\n\n');

    addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'));

    n_passed = 0;
    n_total = 4;

    try
        test_units();
        n_passed = n_passed + 1;
    catch ME
        fprintf('  FAILED: test_units with error: %s\n', ME.message);
    end

    try
        test_sign_conventions();
        n_passed = n_passed + 1;
    catch ME
        fprintf('  FAILED: test_sign_conventions with error: %s\n', ME.message);
    end

    try
        test_derivative_calculations();
        n_passed = n_passed + 1;
    catch ME
        fprintf('  FAILED: test_derivative_calculations with error: %s\n', ME.message);
    end

    try
        test_input_validation();
        n_passed = n_passed + 1;
    catch ME
        fprintf('  FAILED: test_input_validation with error: %s\n', ME.message);
    end

    fprintf('\n=========================================================================\n');
    fprintf('  TEST SUMMARY: %d / %d test suites PASSED successfully.\n', n_passed, n_total);
    fprintf('=========================================================================\n');
end
