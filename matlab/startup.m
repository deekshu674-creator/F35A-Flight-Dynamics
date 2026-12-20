function startup()
% STARTUP Configures MATLAB search paths for the F-35A Flight Dynamics engine.
%
% Usage from repository root:
%   run('matlab/startup.m');
%   run_all_tests;
%   main;

    matlab_root = fileparts(mfilename('fullpath'));
    src_dir     = fullfile(matlab_root, 'src');
    tests_dir   = fullfile(matlab_root, 'tests');

    addpath(src_dir);
    addpath(tests_dir);

    fprintf('[F35A-Flight-Dynamics] Added MATLAB engine paths:\n');
    fprintf('  src:   %s\n', src_dir);
    fprintf('  tests: %s\n', tests_dir);
end
