% script_test_fcn_Path_calculateDecisionPoint.m
% tests fcn_Path_calculateDecisionPoint.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of the code
%
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Added BUG case 90001, for the heights of 3D paths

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

%% DEMO case: Where a driver must have chosen between two routes
figNum = 10001;
titleString = sprintf('DEMO case: Where a driver must have chosen between two routes');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

X = (0:200)';
path_1  = [X, 0*X];                   % route 1 goes straight on
path_2  = [X, max(X-100,0).^2/400];   % route 2 leaves it to the left, after X = 100
sigma_1 = 0.5;                        % the drives vary by 0.5 meters about each route
sigma_2 = 0.5;

% The call, exactly as you would type it:
%   path_1, sigma_1 - route 1, and how much the drives vary about it
%   path_2, sigma_2 - the same for route 2
%   FigNum          - a figure to show it in
[decisionPoint, metersPerSigma, branchingPoint] = fcn_Path_calculateDecisionPoint(...
    path_1, sigma_1, path_2, sigma_2, FigNum=figNum);

% For automatic testing only: after the split, and before the branching point
assert(isequal(size(decisionPoint),[1 2]) && isscalar(metersPerSigma));
assert(decisionPoint(1)>100 && decisionPoint(1)<branchingPoint(1));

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

% The PVIPs are 20*sqrt(m) meters after the split, and 0.5*m meters to the
% side, for m standard deviations (see the test of fcn_Path_obtainPVIPs).
% The decision point is where the line fitted to these reaches m = 0.
multiples = (0.5:0.5:5)';
lineAhead = polyfit(multiples, 20*sqrt(multiples), 1);
for headingDegrees = [0 30 90 135 180 270]
    for sideOfFork = [1 -1]
        [straightPath, arcPath, splitPoint, directionAhead] = fcn_INTERNAL_arcFork(headingDegrees, sideOfFork);
        [decisionPoint, metersPerSigma] = fcn_Path_calculateDecisionPoint(straightPath, 0.5, arcPath, 0.5);
        assert(norm(decisionPoint - (splitPoint + lineAhead(2)*directionAhead))<0.05);
        assert(abs(metersPerSigma - norm([lineAhead(1) 0.5]))<0.05);
    end
end

%% TEST case: Moving both paths moves the decision point by the same amount
figNum = 20002;
titleString = sprintf('TEST case: Moving both paths moves the decision point by the same amount');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The thesis function measured from X = 1053, and was wrong west of it
[straightPath, arcPath] = fcn_INTERNAL_arcFork(30, 1);
decisionPoint = fcn_Path_calculateDecisionPoint(straightPath, 0.5, arcPath, 0.5);
movedPoint = fcn_Path_calculateDecisionPoint(straightPath+[-3000 700], 0.5, arcPath+[-3000 700], 0.5);
assert(norm(movedPoint - decisionPoint - [-3000 700])<1E-6);

%% TEST case: The same place as the thesis function
figNum = 20003;
titleString = sprintf('TEST case: The same place as the thesis function');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The thesis function (OLD_CODE_TO_ADD/Code/fcn_calculateDecisionPoint.m)
% was run on this fork on 2026_12_26. It gave a point 13.73 meters
% after the split.
[straightPath, arcPath, splitPoint, directionAhead] = fcn_INTERNAL_arcFork(30, 1);
decisionPoint = fcn_Path_calculateDecisionPoint(straightPath, 0.5, arcPath, 0.5);
assert(abs((decisionPoint-splitPoint)*directionAhead' - 13.73)<0.2);

%% TEST case: Two forks
figNum = 20004;
titleString = sprintf('TEST case: Two forks');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[path_1, path_2] = fcn_INTERNAL_twoForks;
[decisionPoints, metersPerSigma, branchingPoints] = fcn_Path_calculateDecisionPoint(path_1, 0.5, path_2, 0.5, FigNum=figNum);
assert(isequal(size(decisionPoints),[2 2]) && isequal(size(metersPerSigma),[2 1]));
assert(all(decisionPoints(:,1)<branchingPoints(:,1)));
assert(decisionPoints(1,1)>100 && decisionPoints(2,1)>400);

%% TEST case: Too little to go on
figNum = 20005;
titleString = sprintf('TEST case: Too little to go on');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% No fork: nothing is returned
[straightPath, arcPath] = fcn_INTERNAL_arcFork(0, 1);
[decisionPoints, metersPerSigma, branchingPoints] = fcn_Path_calculateDecisionPoint(straightPath, 0.5, straightPath, 0.5);
assert(isequal(size(decisionPoints),[0 2]) && isequal(size(metersPerSigma),[0 1]) && isequal(size(branchingPoints),[0 2]));
% One band width: a line cannot be fitted, so the row is NaN
[decisionPoints, metersPerSigma] = fcn_Path_calculateDecisionPoint(straightPath, 0.5, arcPath, 0.5, SigmaMultiples=1, FigNum=figNum);
assert(isequal(size(decisionPoints),[1 2]) && all(isnan(decisionPoints)) && isnan(metersPerSigma));

%% TEST case: Wrong inputs are errors
figNum = 20006;
titleString = sprintf('TEST case: Wrong inputs are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The inputs are checked by fcn_Path_obtainPVIPs
flag_errored = false;
try
    fcn_Path_calculateDecisionPoint([0 0; 10 0], 1, [0 0; 10 0], [1; 2; 3]);
catch ME
    flag_errored = true;
    assert(strcmp(ME.identifier,'Path:obtainPVIPs:badSigma'));
end
assert(flag_errored);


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

resultNormal = fcn_Path_calculateDecisionPoint([0 0; 10 0; 20 0; 30 0], 0.5, [0 0; 10 0; 20 3; 30 9], 0.5, FigNum=[]);
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);

resultNormal = fcn_Path_calculateDecisionPoint([0 0; 10 0; 20 0; 30 0], 0.5, [0 0; 10 0; 20 3; 30 9], 0.5, FigNum=[]);
resultFast = fcn_Path_calculateDecisionPoint([0 0; 10 0; 20 0; 30 0], 0.5, [0 0; 10 0; 20 3; 30 9], 0.5, FigNum=-1);
assert(isequal(resultNormal,resultFast));
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);

Niterations = 20;

normalTimer = tic;
for ith_test = 1:Niterations
    fcn_Path_calculateDecisionPoint([0 0; 10 0; 20 0; 30 0], 0.5, [0 0; 10 0; 20 3; 30 9], 0.5, FigNum=[]);
end
slow_method = toc(normalTimer);

fastTimer = tic;
for ith_test = 1:Niterations
    fcn_Path_calculateDecisionPoint([0 0; 10 0; 20 0; 30 0], 0.5, [0 0; 10 0; 20 3; 30 9], 0.5, FigNum=-1);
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

%% BUG case 90001 - 3D paths give the height of the decision point
% The heights were left out before the 2026_12_27 fix
figNum = 90001;
fprintf(1,'Figure %.0f: BUG case: 3D paths give the height of the decision point\n',figNum);

% The PVIPs are [4+0.5*m, 0.5*m] for m standard deviations (see the test of
% fcn_Path_obtainPVIPs), so the decision point is where the paths cross, at
% [4 0]. Path 1 is 0 high there and path 2 is 6 high: the mean is 3.
path_1 = [0 0 0; 4 0 0; 8 0 3];
path_2 = [4 -8 0; 4 8 12];
[decisionPoint, metersPerSigma, branchingPoint] = ...
    fcn_Path_calculateDecisionPoint(path_1, 0.5, path_2, 0.5, SigmaMultiples=[1; 2; 3], FigNum=figNum);
assert(max(abs(decisionPoint - [4 0 3]))<1E-9);
assert(abs(metersPerSigma - norm([0.5 0.5]))<1E-9); % as seen from above
assert(max(abs(branchingPoint - [4.75 0 1.125]))<1E-9);

% The same place as in 2D. If only one path is 3D, there is no height
decisionPoint2D = fcn_Path_calculateDecisionPoint(path_1(:,1:2), 0.5, path_2(:,1:2), 0.5, SigmaMultiples=[1; 2; 3]);
assert(isequal(decisionPoint2D,decisionPoint(1:2)));
assert(isequal(decisionPoint2D,fcn_Path_calculateDecisionPoint(path_1(:,1:2), 0.5, path_2, 0.5, SigmaMultiples=[1; 2; 3])));

% One band width gives NaN in all three columns, and no split gives nothing
decisionPoint = fcn_Path_calculateDecisionPoint(path_1, 0.5, path_2, 0.5, SigmaMultiples=1, FigNum=figNum);
assert(isequal(size(decisionPoint),[1 3]) && all(isnan(decisionPoint)));
assert(isequal(size(fcn_Path_calculateDecisionPoint(path_1, 0.5, path_1, 0.5)),[0 2]));

%% Fail conditions
if 1==0

    %% Fails because sigma_2 needs one number, or one for each point
    fcn_Path_calculateDecisionPoint([0 0; 10 0], 1, [0 0; 10 0], [1; 2; 3]);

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
