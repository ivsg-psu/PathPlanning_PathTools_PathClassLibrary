% script_test_fcn_Path_findOrthoScatterFromPathToPaths.m
% tests fcn_Path_findOrthoScatterFromPathToPaths.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_27 - S. Brennan (drafted with Claude)
% - first write of the code

% TO-DO:
%
% (none)


%% Set up the workspace
close all

%% Code demos start here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   _____                              ____   __    _____          _
%  |  __ \                            / __ \ / _|  / ____|        | |
%  | |  | | ___ _ __ ___   ___  ___  | |  | | |_  | |     ___   __| | ___
%  | |  | |/ _ \ '_ ` _ \ / _ \/ __| | |  | |  _| | |    / _ \ / _` |/ _ \
%  | |__| |  __/ | | | | | (_) \__ \ | |__| | |   | |___| (_) | (_| |  __/
%  |_____/ \___|_| |_| |_|\___/|___/  \____/|_|    \_____\___/ \__,_|\___|
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Demos%20Of%20Code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 1
%
% Each DEMO case is written to be copied: the call is on its own line,
% exactly as a person would type it, with a comment explaining each input.
% Anything only the test needs is marked "For automatic testing only".
% Checks that need captured output (evalc) or hidden setup go in the TEST
% cases below, never here.

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: How far the sample paths are from the second one
figNum = 10001;
titleString = sprintf('DEMO case: How far the sample paths are from the second one');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

paths = fcn_Path_fillSamplePaths;   % a cell array of paths, each a list of [X Y] points
stations = (0:10:200)';             % every 10 meters along the reference path
flag_rounding_type = 3;             % at a corner, average the directions of both segments
search_radius = 7;                  % look up to 7 meters to each side

% The call, exactly as you would type it:
%   stations           - where to look from, in meters along the reference path
%   paths{2}           - the reference path
%   paths              - the paths to look for, in a cell array
%   flag_rounding_type - which way is sideways at a corner; [] for the default
%   search_radius      - how far to look; [] for the default
%   figNum             - a figure to show it in
[closestXs, closestYs, closestDistances] = fcn_Path_findOrthoScatterFromPathToPaths(stations, paths{2}, paths, flag_rounding_type, search_radius, figNum);

% For automatic testing only: check the results
expectedSize = [numel(stations) numel(paths)];
assert(isequal(size(closestXs),expectedSize));
assert(isequal(size(closestYs),expectedSize));
assert(isequal(size(closestDistances),expectedSize));
assert(max(abs(closestDistances(:,2)))<1E-6); % The reference path hits itself

% Make sure plot opened up
assert(~isempty(findall(groot,'Type','figure','Number',figNum)));

%% DEMO case: Heights of a nearby 3D path
figNum = 10002;
titleString = sprintf('DEMO case: Heights of a nearby 3D path');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

reference_path = [0 0; 20 0];         % points of the reference path, [X Y] in meters
nearby_path    = [0 2 0; 20 2 10];    % points of a path that climbs, [X Y Z] in meters

% The call, exactly as you would type it:
%   [5; 10]        - two stations, in meters along the reference path
%   reference_path - the reference path
%   {nearby_path}  - the path to look for. One path needs to be in a cell too
%   [], []         - use the default rounding type and search radius
%   figNum         - a figure to show it in
[closestXs, closestYs, closestDistances, closestZs] = fcn_Path_findOrthoScatterFromPathToPaths([5; 10], reference_path, {nearby_path}, [], [], figNum);

% For automatic testing only: check the results
assert(max(abs([closestXs closestYs closestDistances closestZs] - [5 2 2 2.5; 10 2 2 5]),[],'all')<1E-9);

% Make sure plot opened up
assert(~isempty(findall(groot,'Type','figure','Number',figNum)));


%% Check assertions for basic path operations and function testing
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                              _   _
%      /\                     | | (_)
%     /  \   ___ ___  ___ _ __| |_ _  ___  _ __  ___
%    / /\ \ / __/ __|/ _ \ '__| __| |/ _ \| '_ \/ __|
%   / ____ \\__ \__ \  __/ |  | |_| | (_) | | | \__ \
%  /_/    \_\___/___/\___|_|   \__|_|\___/|_| |_|___/
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Assertions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST cases\n');

%% TEST case: Left, right and a miss, worked out by hand
figNum = 20001;
titleString = sprintf('TEST case: Left, right and a miss, worked out by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The third path starts at X = 5, so the station at 1 m misses it
all_paths = {[0 2; 10 2], [0 -3; 10 -3], [5 1; 10 1]};
[closestXs, closestYs, closestDistances, closestZs] = ...
    fcn_Path_findOrthoScatterFromPathToPaths([1; 6], [0 0; 10 0], all_paths, [], [], figNum);
assert(isequaln(round(closestXs,9),        [1 1 NaN; 6 6 6]));
assert(isequaln(round(closestYs,9),        [2 -3 NaN; 2 -3 1]));
assert(isequaln(round(closestDistances,9), [2 -3 NaN; 2 -3 1]));
assert(isempty(closestZs)); % The paths have no heights

% Make sure plot opened up
assert(~isempty(findall(groot,'Type','figure','Number',figNum)));

%% TEST case: Same as the traversal version for the sample paths
figNum = 20002;
titleString = sprintf('TEST case: Same as the traversal version for the sample paths');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

paths = fcn_Path_fillSamplePaths;
clear nearby_traversals
for ith_path = 1:numel(paths)
    nearby_traversals.traversal{ith_path} = fcn_Path_convertPathToTraversalStructure(paths{ith_path},-1);
end
reference_traversal = nearby_traversals.traversal{2};

% The stations of the points of the path are included, since the rounding
% types differ only there
stations = unique([(0:20:reference_traversal.Station(end))'; reference_traversal.Station]);
for flag_rounding_type = 1:4
    for search_radius = {7, []}
        [expectedXs, expectedYs, expectedDistances] = fcn_Path_findOrthoScatterFromTraversalToTraversals(...
            stations, reference_traversal, nearby_traversals, flag_rounding_type, search_radius{1}, -1);
        [closestXs, closestYs, closestDistances] = fcn_Path_findOrthoScatterFromPathToPaths(...
            stations, paths{2}, paths, flag_rounding_type, search_radius{1}, -1);
        assert(any(~isnan(expectedXs),'all'));
        fcn_INTERNAL_assertSame(closestXs, expectedXs);
        fcn_INTERNAL_assertSame(closestYs, expectedYs);
        fcn_INTERNAL_assertSame(closestDistances, expectedDistances);
    end
end

%% TEST case: Same as the traversal version for a hand-made case
figNum = 20003;
titleString = sprintf('TEST case: Same as the traversal version for a hand-made case');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% A reference path with a corner, one path to each side, and one that is
% partly missed. Some stations are outside the path
reference_path = [0 0; 10 0; 10 10];
paths = {[-1 2; 8 2; 8 11], [-1 -1; 11 -1; 11 11], [12 4; 12 7]};
clear nearby_traversals
for ith_path = 1:numel(paths)
    nearby_traversals.traversal{ith_path} = fcn_Path_convertPathToTraversalStructure(paths{ith_path},-1);
end
reference_traversal = fcn_Path_convertPathToTraversalStructure(reference_path,-1);
stations = [-1; 0; 3; 10; 15; 20; 25];
for flag_rounding_type = 1:4
    [expectedXs, expectedYs, expectedDistances] = fcn_Path_findOrthoScatterFromTraversalToTraversals(...
        stations, reference_traversal, nearby_traversals, flag_rounding_type, 5, -1);
    [closestXs, closestYs, closestDistances] = fcn_Path_findOrthoScatterFromPathToPaths(...
        stations, reference_path, paths, flag_rounding_type, 5, -1);
    fcn_INTERNAL_assertSame(closestXs, expectedXs);
    fcn_INTERNAL_assertSame(closestYs, expectedYs);
    fcn_INTERNAL_assertSame(closestDistances, expectedDistances);
end

%% TEST case: The default search radius is 3 times the length of the reference path
figNum = 20004;
titleString = sprintf('TEST case: The default search radius is 3 times the length of the reference path');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The reference path is 10 m long: a path at 29 m is found, one at 31 m is
% not. The nearby paths are much longer, which must not matter
reference_path = [0 0; 10 0];
paths = {[-100 29; 100 29], [-100 31; 100 31]};
[~, ~, closestDistances] = fcn_Path_findOrthoScatterFromPathToPaths(5, reference_path, paths);
assert(isequaln(round(closestDistances,9), [29 NaN]));

% The traversal version does the same
clear nearby_traversals
for ith_path = 1:numel(paths)
    nearby_traversals.traversal{ith_path} = fcn_Path_convertPathToTraversalStructure(paths{ith_path},-1);
end
[~, ~, expectedDistances] = fcn_Path_findOrthoScatterFromTraversalToTraversals(...
    5, fcn_Path_convertPathToTraversalStructure(reference_path,-1), nearby_traversals);
fcn_INTERNAL_assertSame(closestDistances, expectedDistances);

%% TEST case: Wrong inputs are errors
figNum = 20005;
titleString = sprintf('TEST case: Wrong inputs are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

goodPath = [0 0; 10 0];
badCases = {
    {[1 2], goodPath, {goodPath}},          'Path:findOrthoScatterFromPathToPaths:badStations';
    {[], goodPath, {goodPath}},             'Path:findOrthoScatterFromPathToPaths:badStations';
    {1, [0 0], {goodPath}},                 'Path:findOrthoScatterFromPathToPaths:badPath';
    {1, goodPath, goodPath},                'Path:findOrthoScatterFromPathToPaths:notCell';
    {1, goodPath, {goodPath, [0 0]}},       'Path:findOrthoScatterFromPathToPaths:badPath'};
for ith_case = 1:size(badCases,1)
    flag_errored = false;
    try
        fcn_Path_findOrthoScatterFromPathToPaths(badCases{ith_case,1}{:});
    catch ME
        flag_errored = true;
        assert(strcmp(ME.identifier, badCases{ith_case,2}));
    end
    assert(flag_errored);
end


%% Fast Mode Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ______        _     __  __           _        _______        _
% |  ____|      | |   |  \/  |         | |      |__   __|      | |
% | |__ __ _ ___| |_  | \  / | ___   __| | ___     | | ___  ___| |_ ___
% |  __/ _` / __| __| | |\/| |/ _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | | | (_| \__ \ |_  | |  | | (_) | (_| |  __/    | |  __/\__ \ |_\__ \
% |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|    |_|\___||___/\__|___/
%
%
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Fast%20Mode%20Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 8

close all;
fprintf(1,'Figure: 8XXXXXX: FAST mode cases\n');

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty figNum\n',figNum);

figuresBefore = findall(groot,'Type','figure');
closestXs = fcn_Path_findOrthoScatterFromPathToPaths([1; 5], [0 2; 6 2], {[0 0; 6 0], [0 4; 6 4]}, 3, 5, []);
assert(isequal(round(closestXs,9), [1 1; 5 5]));
assert(isequal(numel(findall(groot,'Type','figure')), numel(figuresBefore)));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);

figuresBefore = findall(groot,'Type','figure');
stations = [1; 5];
reference_path = [0 2 0; 6 2 0];
all_paths = {[0 0 1; 6 0 1], [0 4 2; 6 4 5]};
[normalXs, normalYs, normalDistances, normalZs] = fcn_Path_findOrthoScatterFromPathToPaths(stations, reference_path, all_paths, 3, 5, []);
[fastXs, fastYs, fastDistances, fastZs] = fcn_Path_findOrthoScatterFromPathToPaths(stations, reference_path, all_paths, 3, 5, -1);
assert(isequal(normalXs,fastXs) && isequal(normalYs,fastYs));
assert(isequal(normalDistances,fastDistances) && isequal(normalZs,fastZs));
assert(isequal(numel(findall(groot,'Type','figure')), numel(figuresBefore)));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);

Niterations = 20;
all_paths = {[0 0; 6 0], [0 4; 6 4]};

normalTimer = tic;
for ith_test = 1:Niterations
    fcn_Path_findOrthoScatterFromPathToPaths([1; 5], [0 2; 6 2], all_paths, 3, 5, []);
end
slow_method = toc(normalTimer);

fastTimer = tic;
for ith_test = 1:Niterations
    fcn_Path_findOrthoScatterFromPathToPaths([1; 5], [0 2; 6 2], all_paths, 3, 5, -1);
end
fast_method = toc(fastTimer);
fprintf(1,'Average time per call (ms): normal %.3f, fast mode %.3f\n',[slow_method fast_method]*1000/Niterations);


%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ____  _    _  _____
% |  _ \| |  | |/ ____|
% | |_) | |  | | |  __    ___ __ _ ___  ___  ___
% |  _ <| |  | | | |_ |  / __/ _` / __|/ _ \/ __|
% | |_) | |__| | |__| | | (_| (_| \__ \  __/\__ \
% |____/ \____/ \_____|  \___\__,_|___/\___||___/
%
% See: http://patorjk.com/software/taag/#p=display&v=0&f=Big&t=BUG%20cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% All bug case figures start with the number 9

% close all;

%% BUG case 90001 - 3D paths, worked out by hand
figNum = 90001;
fprintf(1,'Figure: %.0f: 3D paths\n',figNum);

% The first segment of the reference path goes 4 m east and 3 m up, so it is
% 5 m long: station 2.5 is at X = 2, and station 7 is at X = 6. The first
% nearby path climbs 1 m per meter of X; the second is level, at 10 m, and
% ends at X = 5, so station 7 misses it
reference_path = [0 0 0; 4 0 3; 8 0 3];
all_paths = {[0 1 0; 8 1 8], [0 -2 10; 5 -2 10]};
[closestXs, closestYs, closestDistances, closestZs] = ...
    fcn_Path_findOrthoScatterFromPathToPaths([2.5; 7], reference_path, all_paths, [], [], figNum);
fcn_INTERNAL_assertSame(closestXs,        [2  2; 6 NaN]);
fcn_INTERNAL_assertSame(closestYs,        [1 -2; 1 NaN]);
fcn_INTERNAL_assertSame(closestDistances, [1 -2; 1 NaN]);
fcn_INTERNAL_assertSame(closestZs,        [2 10; 6 NaN]);

%% BUG case 90002 - heights are given only if all nearby paths are 3D
figNum = 90002;
fprintf(1,'Figure: %.0f: mixed 2D and 3D paths\n',figNum);

% One nearby path is 2D: no heights
[closestXs, ~, ~, closestZs] = fcn_Path_findOrthoScatterFromPathToPaths(...
    5, [0 0 0; 10 0 0], {[0 1 4; 10 1 4], [0 2; 10 2]}, [], [], figNum);
assert(isequal(round(closestXs,9), [5 5]));
assert(isempty(closestZs));

% Only the reference path is 2D: heights are given
[~, ~, ~, closestZs] = fcn_Path_findOrthoScatterFromPathToPaths(...
    5, [0 0; 10 0], {[0 1 4; 10 1 4]}, [], [], figNum);
fcn_INTERNAL_assertSame(closestZs, 4);

%% BUG case 90003 - level 3D paths give exactly the same XY as 2D paths
figNum = 90003;
fprintf(1,'Figure: %.0f: level 3D paths\n',figNum);

paths2D = fcn_Path_fillSamplePaths;
paths3D = cell(size(paths2D));
for ith_path = 1:numel(paths2D)
    paths2D{ith_path} = paths2D{ith_path}(:,1:2);
    paths3D{ith_path} = [paths2D{ith_path} 5*ones(size(paths2D{ith_path},1),1)];
end
stations = (0:20:200)';
for flag_rounding_type = 1:4
    [Xs2D, Ys2D, distances2D] = fcn_Path_findOrthoScatterFromPathToPaths(stations, paths2D{2}, paths2D, flag_rounding_type, 7, -1);
    [Xs3D, Ys3D, distances3D, Zs3D] = fcn_Path_findOrthoScatterFromPathToPaths(stations, paths3D{2}, paths3D, flag_rounding_type, 7, -1);
    assert(isequaln(Xs3D,Xs2D) && isequaln(Ys3D,Ys2D) && isequaln(distances3D,distances2D));
    assert(isequal(isnan(Zs3D),isnan(Xs3D)));
    assert(all(abs(Zs3D(~isnan(Zs3D))-5)<1E-9));
end

%% Fail conditions
if 1==0

    %% Fails because all_paths must be a cell array, also for one path
    fcn_Path_findOrthoScatterFromPathToPaths(5, [0 0; 10 0], [0 1; 10 1]);

end


%% Functions follow
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   ______                _   _
%  |  ____|              | | (_)
%  | |__ _   _ _ __   ___| |_ _  ___  _ __  ___
%  |  __| | | | '_ \ / __| __| |/ _ \| '_ \/ __|
%  | |  | |_| | | | | (__| |_| | (_) | | | \__ \
%  |_|   \__,_|_| |_|\___|\__|_|\___/|_| |_|___/
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% fcn_INTERNAL_assertSame
function fcn_INTERNAL_assertSame(actual, expected)
% Checks that two matrices have the same size, NaN in the same places, and
% the same values elsewhere (to 1E-9)
assert(isequal(size(actual),size(expected)));
assert(isequal(isnan(actual),isnan(expected)));
assert(all(abs(actual(~isnan(actual)) - expected(~isnan(expected)))<1E-9));
end % Ends fcn_INTERNAL_assertSame
