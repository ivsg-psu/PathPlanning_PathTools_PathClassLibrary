% script_test_fcn_Path_convertStToXY_DEPRECATED.m
% This is a script to exercise the function:
% fcn_Path_convertStToXY_DEPRECATED.m
% This script was written on 2026_12_26 by S. Brennan (drafted with Claude)
% Questions or comments? sbrennan@psu.edu

% Revision history:
% 2026_12_26 - S. Brennan (drafted with Claude)
% - wrote the code

close all;

%% BUG case 90001 - the function runs, and matches the one that replaces it
% Before the 2026_12_26 fix, it always stopped with an error
path = [0 0; 10 0; 10 10];
St_points = [5 1; 10 -1; 15 2];
for flag_rounding_type = 1:4
    [X, Y] = fcn_Path_convertStToXY_DEPRECATED(path, St_points, flag_rounding_type, -1);
    assert(isequal([X Y], fcn_Path_convertSt2XY(path, St_points, flag_rounding_type, -1)));
end
[X, Y] = fcn_Path_convertStToXY_DEPRECATED(path, St_points(1,:));
assert(isequal([X Y],[5 1]));
