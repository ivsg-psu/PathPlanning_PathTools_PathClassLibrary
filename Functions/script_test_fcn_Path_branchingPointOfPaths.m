% script_test_fcn_Path_branchingPointOfPaths.m
% tests fcn_Path_branchingPointOfPaths.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of the code
%
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Added BUG case 90001, for the heights and stations of 3D paths
% - Changed test case 20007, which checked that heights were left out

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

%% DEMO case: Where one road leaves another
figNum = 10001;
titleString = sprintf('DEMO case: Where one road leaves another');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

X = (0:200)';
path_1 = [X, 0*X];                    % goes straight on
path_2 = [X, max(X-100,0).^2/400];    % leaves it to the left, after X = 100

% The call, exactly as you would type it:
%   path_1, path_2 - the two paths, [X Y] in meters
%   GapLimit       - the gap at which they count as split, in meters
%   FigNum         - a figure to show it in
branchingPoint = fcn_Path_branchingPointOfPaths(path_1, path_2, GapLimit=1.5, FigNum=figNum);

% For automatic testing only: the gap d^2/400 is 1.5 at d = 24.5 meters
assert(isequal(size(branchingPoint),[1 2]));
assert(abs(branchingPoint(1)-124.5)<0.2 && abs(branchingPoint(2)-0.75)<0.02);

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

%% TEST case: An arc of known radius, in every direction and to both sides
figNum = 20001;
titleString = sprintf('TEST case: An arc of known radius, in every direction and to both sides');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The distance from path 1 to an arc of radius 200, d meters after the
% split, is sqrt(d^2+200^2)-200. It is 1.5 at:
expectedDistance = sqrt(201.5^2-200^2);
for headingDegrees = [0 30 90 135 180 270]
    for sideOfFork = [1 -1]
        [straightPath, arcPath, splitPoint, directionAhead] = fcn_INTERNAL_arcFork(headingDegrees, sideOfFork);
        [branchingPoints, stations1, stations2, sides] = fcn_Path_branchingPointOfPaths(straightPath, arcPath);
        assert(isequal(size(branchingPoints),[1 2]));
        assert(abs(stations1-(100+expectedDistance))<0.05);
        assert(abs((branchingPoints-splitPoint)*directionAhead' - expectedDistance)<0.2);
        assert(abs(stations2-stations1)<0.5);
        assert(isequal(sides,[sideOfFork -sideOfFork]));
    end
end

%% TEST case: The result does not depend on how closely the points are spaced
figNum = 20002;
titleString = sprintf('TEST case: The result does not depend on how closely the points are spaced');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

path_2 = [(0:0.25:200)', max((0:0.25:200)'-100,0).^2/400];
for spacing = [0.5 1 2 5]
    X = (0:spacing:200)';
    branchingPoints = fcn_Path_branchingPointOfPaths([X 0*X], path_2);
    assert(isequal(size(branchingPoints),[1 2]) && abs(branchingPoints(1)-124.5)<0.3);
end

%% TEST case: The order of the paths, and the direction of path 2
figNum = 20003;
titleString = sprintf('TEST case: The order of the paths, and the direction of path 2');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[straightPath, arcPath] = fcn_INTERNAL_arcFork(0, 1);
branchingPoint = fcn_Path_branchingPointOfPaths(straightPath, arcPath);
swappedPoint   = fcn_Path_branchingPointOfPaths(arcPath, straightPath);
assert(norm(branchingPoint-swappedPoint)<0.5);

% Path 2 driven the other way: the same place, but path 1 is now on its
% other side
[reversedPoint, ~, ~, sides] = fcn_Path_branchingPointOfPaths(straightPath, flipud(arcPath));
assert(norm(branchingPoint-reversedPoint)<0.01);
assert(isequal(sides,[1 1]));

%% TEST case: Two splits, with the paths together in between
figNum = 20004;
titleString = sprintf('TEST case: Two splits, with the paths together in between');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[path_1, path_2] = fcn_INTERNAL_twoForks;
[branchingPoints, stations1] = fcn_Path_branchingPointOfPaths(path_1, path_2, FigNum=figNum);
assert(size(branchingPoints,1)==2);
assert(stations1(1)>100 && stations1(1)<150 && abs(stations1(2)-424.5)<0.3);

%% TEST case: No split
figNum = 20005;
titleString = sprintf('TEST case: No split');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

X = (0:200)';
straightPath = [X 0*X];
% The gap wavers about the limit, but never really grows
wavyPath = [X 1.5+0.4*sin(X/5)];
[branchingPoints, stations1, stations2, sides] = fcn_Path_branchingPointOfPaths(straightPath, wavyPath);
assert(isequal(size(branchingPoints),[0 2]) && isequal(size(sides),[0 2]));
assert(isequal(size(stations1),[0 1]) && isequal(size(stations2),[0 1]));
% The same path twice, and paths that are never together
assert(isempty(fcn_Path_branchingPointOfPaths(straightPath, straightPath)));
assert(isempty(fcn_Path_branchingPointOfPaths(straightPath, straightPath+[0 20])));
% Path 2 ends while they are together, and path 1 then turns away
turningPath = [X max(X-100,0).^2/400];
assert(isempty(fcn_Path_branchingPointOfPaths(turningPath, [0 0; 90 0])));

%% TEST case: Paths that cross count as together at the crossing
figNum = 20006;
titleString = sprintf('TEST case: Paths that cross count as together at the crossing');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

X = (0:100)';
branchingPoints = fcn_Path_branchingPointOfPaths([X 0*X], [50 -50; 50 50]);
assert(size(branchingPoints,1)==1 && abs(branchingPoints(1)-50.75)<0.01 && abs(branchingPoints(2))<1E-9);

%% TEST case: Heights do not move the branching point, as seen from above
figNum = 20007;
titleString = sprintf('TEST case: Heights do not move the branching point, as seen from above');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[straightPath, arcPath] = fcn_INTERNAL_arcFork(0, 1);
branchingPoint2D = fcn_Path_branchingPointOfPaths(straightPath, arcPath);
branchingPoint3D = fcn_Path_branchingPointOfPaths([straightPath straightPath(:,1)/10], [arcPath 0*arcPath(:,1)]);
assert(isequal(size(branchingPoint3D),[1 3]) && isequal(branchingPoint2D, branchingPoint3D(1:2)));

% Level paths: the stations are the same as in 2D also
[~, stations1_2D, stations2_2D, sides2D] = fcn_Path_branchingPointOfPaths(straightPath, arcPath);
[levelPoint, stations1, stations2, sides] = fcn_Path_branchingPointOfPaths([straightPath 0*straightPath(:,1)+5], [arcPath 0*arcPath(:,1)+9]);
assert(isequal(levelPoint,[branchingPoint2D 5]) && isequal(sides,sides2D));
assert(abs(stations1-stations1_2D)<1E-9 && abs(stations2-stations2_2D)<1E-9);

%% TEST case: Wrong inputs are errors
figNum = 20008;
titleString = sprintf('TEST case: Wrong inputs are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

goodPath = [0 0; 10 0];
badCases = {
    {[0 0], goodPath},                         'Path:branchingPointOfPaths:badPath';
    {goodPath, 'text'},                        'Path:branchingPointOfPaths:badPath';
    {goodPath, goodPath, 'GapLimit', 0},       'Path:branchingPointOfPaths:badOption'};
for ith_case = 1:size(badCases,1)
    flag_errored = false;
    try
        fcn_Path_branchingPointOfPaths(badCases{ith_case,1}{:});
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

resultNormal = fcn_Path_branchingPointOfPaths([0 0; 10 0; 20 0; 30 0], [0 0; 10 0; 20 3; 30 9], FigNum=[]);
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);

resultNormal = fcn_Path_branchingPointOfPaths([0 0; 10 0; 20 0; 30 0], [0 0; 10 0; 20 3; 30 9], FigNum=[]);
resultFast = fcn_Path_branchingPointOfPaths([0 0; 10 0; 20 0; 30 0], [0 0; 10 0; 20 3; 30 9], FigNum=-1);
assert(isequal(resultNormal,resultFast));
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);

Niterations = 20;

normalTimer = tic;
for ith_test = 1:Niterations
    fcn_Path_branchingPointOfPaths([0 0; 10 0; 20 0; 30 0], [0 0; 10 0; 20 3; 30 9], FigNum=[]);
end
slow_method = toc(normalTimer);

fastTimer = tic;
for ith_test = 1:Niterations
    fcn_Path_branchingPointOfPaths([0 0; 10 0; 20 0; 30 0], [0 0; 10 0; 20 3; 30 9], FigNum=-1);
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

%% BUG case 90001 - 3D paths give heights, and stations along the slope
% Before the 2026_12_27 fix, heights were left out, and stations were as seen
% from above
figNum = 90001;
fprintf(1,'Figure %.0f: BUG case: 3D paths give heights, and stations along the slope\n',figNum);

% Path 2 crosses path 1 at X = 4, so the gap after it is X-4. It is 1.5 at
% X = 5.5, which is 0.375 of the way along the last segment of path 1. That
% segment is 5 long (4 ahead, 3 up). Path 2 is 20 long (16 ahead, 12 up), and
% is crossed halfway.
path_1 = [0 0 0; 4 0 0; 8 0 3];
path_2 = [4 -8 0; 4 8 12];
[branchingPoint, stations1, stations2, sides] = fcn_Path_branchingPointOfPaths(path_1, path_2, FigNum=figNum);
assert(max(abs(branchingPoint - [4.75 0 0.375*3]))<1E-9);
assert(abs(stations1 - (4+0.375*5))<1E-9 && abs(stations2 - 10)<1E-9);

% The same in 2D: the same place, with stations as seen from above
[branchingPoint2D, stations1, stations2, sides2D] = fcn_Path_branchingPointOfPaths(path_1(:,1:2), path_2(:,1:2));
assert(isequal(branchingPoint2D,branchingPoint(1:2)) && isequal(sides2D,sides));
assert(abs(stations1 - 5.5)<1E-9 && abs(stations2 - 8)<1E-9);

% Only one path is 3D: no height, but its station is along its slope
[branchingPoint, stations1, stations2] = fcn_Path_branchingPointOfPaths(path_1, path_2(:,1:2));
assert(isequal(branchingPoint,branchingPoint2D) && abs(stations1 - 5.875)<1E-9 && abs(stations2 - 8)<1E-9);
[branchingPoint, stations1, stations2] = fcn_Path_branchingPointOfPaths(path_1(:,1:2), path_2);
assert(isequal(branchingPoint,branchingPoint2D) && abs(stations1 - 5.5)<1E-9 && abs(stations2 - 10)<1E-9);

% No split: empty, as in 2D
assert(isequal(size(fcn_Path_branchingPointOfPaths(path_1, path_1)),[0 2]));

%% Fail conditions
if 1==0

    %% Fails because a path needs at least 2 points
    fcn_Path_branchingPointOfPaths([0 0], [0 0; 10 0]);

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

%% fcn_INTERNAL_arcFork
function [straightPath, arcPath, splitPoint, directionAhead] = fcn_INTERNAL_arcFork(headingDegrees, sideOfFork)
% A path of 200 meters that goes straight on, and one that leaves it after
% 100 meters on an arc of radius 200 meters, to the left (1) or right (-1)
stations = (0:200)';
afterSplit = max(stations-100,0);
straightPath = [stations, 0*stations];
arcPath = [min(stations,100) + 200*sin(afterSplit/200), sideOfFork*200*(1-cos(afterSplit/200))];
directionAhead = [cosd(headingDegrees) sind(headingDegrees)];
rotation = [directionAhead; -directionAhead(2) directionAhead(1)];
straightPath = straightPath*rotation + [1200 50];
arcPath = arcPath*rotation + [1200 50];
splitPoint = straightPath(101,:);
end % Ends fcn_INTERNAL_arcFork

%% fcn_INTERNAL_twoForks
function [path_1, path_2] = fcn_INTERNAL_twoForks
% Path 2 leaves path 1 at X = 100, is back at X = 300, and leaves it for good
% at X = 400
X = (0:500)';
path_1 = [X, 0*X];
sideStep = 5*(1-cos(2*pi*(X-100)/200)).*(X>100 & X<300);
path_2 = [X, sideStep + max(X-400,0).^2/400];
end % Ends fcn_INTERNAL_twoForks
