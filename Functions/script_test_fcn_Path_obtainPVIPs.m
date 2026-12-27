% script_test_fcn_Path_obtainPVIPs.m
% tests fcn_Path_obtainPVIPs.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of the code
%
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Added BUG cases 90001 and 90002, for 3D paths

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

%% DEMO case: Where the bands around two routes stop overlapping
figNum = 10001;
titleString = sprintf('DEMO case: Where the bands around two routes stop overlapping');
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
[PVIPs, forkNumbers, sigmaMultiples] = fcn_Path_obtainPVIPs(path_1, sigma_1, path_2, sigma_2, FigNum=figNum);

% For automatic testing only: ten widths, one fork, each PVIP further along
assert(isequal(size(PVIPs),[10 2]) && all(forkNumbers==1));
assert(isequal(sigmaMultiples,(0.5:0.5:5)') && all(diff(PVIPs(:,1))>0));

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

% The edges are a line, m*0.5 to the side of path 1, and an arc of radius
% 200 + m*0.5 about the same center as path 2. They cross at a distance
% sqrt(800*m*0.5) = 20*sqrt(m) after the split.
multiples = (0.5:0.5:5)';
for headingDegrees = [0 30 90 135 180 270]
    for sideOfFork = [1 -1]
        [straightPath, arcPath, splitPoint, directionAhead] = fcn_INTERNAL_arcFork(headingDegrees, sideOfFork);
        directionLeft = [-directionAhead(2) directionAhead(1)];
        [PVIPs, forkNumbers, sigmaMultiples] = fcn_Path_obtainPVIPs(straightPath, 0.5, arcPath, 0.5);
        assert(isequal(sigmaMultiples,multiples) && all(forkNumbers==1));
        assert(max(abs((PVIPs-splitPoint)*directionAhead' - 20*sqrt(multiples)))<0.1);
        assert(max(abs((PVIPs-splitPoint)*directionLeft' - sideOfFork*0.5*multiples))<0.01);
    end
end

%% TEST case: A standard deviation for each point, and two different ones
figNum = 20002;
titleString = sprintf('TEST case: A standard deviation for each point, and two different ones');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[straightPath, arcPath, splitPoint] = fcn_INTERNAL_arcFork(0, 1);
Npoints = size(straightPath,1);
[PVIPsFromNumbers] = fcn_Path_obtainPVIPs(straightPath, 0.2, arcPath, 0.8);
[PVIPsFromColumns] = fcn_Path_obtainPVIPs(straightPath, 0.2*ones(Npoints,1), arcPath, 0.8*ones(Npoints,1));
assert(isequal(PVIPsFromNumbers,PVIPsFromColumns));
% Each PVIP is on the edge of path 1's band, which is straight here
assert(max(abs(PVIPsFromNumbers(:,2)-splitPoint(2)-0.2*(0.5:0.5:5)'))<1E-6);

%% TEST case: The order of the paths, and the direction of path 2
figNum = 20003;
titleString = sprintf('TEST case: The order of the paths, and the direction of path 2');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[straightPath, arcPath] = fcn_INTERNAL_arcFork(0, 1);
PVIPs = fcn_Path_obtainPVIPs(straightPath, 0.5, arcPath, 0.5);
assert(max(abs(PVIPs - fcn_Path_obtainPVIPs(arcPath, 0.5, straightPath, 0.5)),[],'all')<1E-6);
assert(max(abs(PVIPs - fcn_Path_obtainPVIPs(straightPath, 0.5, flipud(arcPath), 0.5)),[],'all')<1E-6);

%% TEST case: Two forks
figNum = 20004;
titleString = sprintf('TEST case: Two forks');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[path_1, path_2] = fcn_INTERNAL_twoForks;
[PVIPs, forkNumbers, ~, branchingPoints] = fcn_Path_obtainPVIPs(path_1, 0.5, path_2, 0.5, FigNum=figNum);
assert(size(branchingPoints,1)==2);
assert(sum(forkNumbers==1)==10 && sum(forkNumbers==2)==10);
assert(all(PVIPs(forkNumbers==1,1)<200) && all(PVIPs(forkNumbers==2,1)>400));

%% TEST case: SearchDistance leaves out what is too far, and no fork gives nothing
figNum = 20005;
titleString = sprintf('TEST case: SearchDistance leaves out what is too far, and no fork gives nothing');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[straightPath, arcPath] = fcn_INTERNAL_arcFork(0, 1);
[~, ~, sigmaMultiples] = fcn_Path_obtainPVIPs(straightPath, 0.5, arcPath, 0.5, SearchDistance=10);
% The branching point is 24.5 meters after the split, so PVIPs from 14.5 to
% 34.5 meters are kept: 20*sqrt(m) for m = 1 to 2.5 (and the ends round)
assert(all(sigmaMultiples>=0.5 & sigmaMultiples<=3) && numel(sigmaMultiples)<10);
[PVIPs, forkNumbers, sigmaMultiples, branchingPoints] = fcn_Path_obtainPVIPs(straightPath, 0.5, straightPath, 0.5);
assert(isequal(size(PVIPs),[0 2]) && isequal(size(forkNumbers),[0 1]));
assert(isequal(size(sigmaMultiples),[0 1]) && isequal(size(branchingPoints),[0 2]));

%% TEST case: Wrong inputs are errors
figNum = 20006;
titleString = sprintf('TEST case: Wrong inputs are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

goodPath = [0 0; 10 0];
badCases = {
    {[0 0], 1, goodPath, 1},                            'Path:obtainPVIPs:badPath';
    {goodPath, 1, goodPath, [1; 2; 3]},                 'Path:obtainPVIPs:badSigma';
    {goodPath, -1, goodPath, 1},                        'Path:obtainPVIPs:badSigma';
    {goodPath, 1, goodPath, 1, 'SigmaMultiples', 0},    'Path:obtainPVIPs:badOption';
    {goodPath, 1, goodPath, 1, 'GapLimit', -1},         'Path:obtainPVIPs:badOption';
    {goodPath, 1, goodPath, 1, 'SearchDistance', 0},    'Path:obtainPVIPs:badOption'};
for ith_case = 1:size(badCases,1)
    flag_errored = false;
    try
        fcn_Path_obtainPVIPs(badCases{ith_case,1}{:});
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

resultNormal = fcn_Path_obtainPVIPs([0 0; 10 0; 20 0; 30 0], 0.5, [0 0; 10 0; 20 3; 30 9], 0.5, FigNum=[]);
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);

resultNormal = fcn_Path_obtainPVIPs([0 0; 10 0; 20 0; 30 0], 0.5, [0 0; 10 0; 20 3; 30 9], 0.5, FigNum=[]);
resultFast = fcn_Path_obtainPVIPs([0 0; 10 0; 20 0; 30 0], 0.5, [0 0; 10 0; 20 3; 30 9], 0.5, FigNum=-1);
assert(isequal(resultNormal,resultFast));
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);

Niterations = 20;

normalTimer = tic;
for ith_test = 1:Niterations
    fcn_Path_obtainPVIPs([0 0; 10 0; 20 0; 30 0], 0.5, [0 0; 10 0; 20 3; 30 9], 0.5, FigNum=[]);
end
slow_method = toc(normalTimer);

fastTimer = tic;
for ith_test = 1:Niterations
    fcn_Path_obtainPVIPs([0 0; 10 0; 20 0; 30 0], 0.5, [0 0; 10 0; 20 3; 30 9], 0.5, FigNum=-1);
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

%% BUG case 90001 - 3D paths give the heights of the PVIPs
% The heights were left out before the 2026_12_27 fix
figNum = 90001;
fprintf(1,'Figure %.0f: BUG case: 3D paths give the heights of the PVIPs\n',figNum);

% Path 2 crosses path 1 at X = 4. With a band of 0.5 meters for each standard
% deviation, the edges facing each other are Y = 0.5*m and X = 4 + 0.5*m, so
% they cross at [4.5 0.5] and [5 1] for m = 1 and 2.
%   Path 1 rises 3 in 4 after X = 4, so its heights there are 0.375 and 0.75.
%   Path 2 is 6 high at Y = 0 and rises 3 in 4: 6.375 and 6.75.
% The means are 3.375 and 3.75.
path_1 = [0 0 0; 4 0 0; 8 0 3];
path_2 = [4 -8 0; 4 8 12];
[PVIPs, forkNumbers, sigmaMultiples, branchingPoints] = ...
    fcn_Path_obtainPVIPs(path_1, 0.5, path_2, 0.5, SigmaMultiples=[1; 2], FigNum=figNum);
assert(max(abs(PVIPs - [4.5 0.5 3.375; 5 1 3.75]),[],'all')<1E-9);
assert(isequal(forkNumbers,[1; 1]) && isequal(sigmaMultiples,[1; 2]));
assert(max(abs(branchingPoints - [4.75 0 1.125]))<1E-9);

% The same places as in 2D. If only one path is 3D, there are no heights
PVIPs2D = fcn_Path_obtainPVIPs(path_1(:,1:2), 0.5, path_2(:,1:2), 0.5, SigmaMultiples=[1; 2]);
assert(isequal(PVIPs2D,PVIPs(:,1:2)));
assert(isequal(PVIPs2D,fcn_Path_obtainPVIPs(path_1, 0.5, path_2(:,1:2), 0.5, SigmaMultiples=[1; 2])));

% No split: empty, as in 2D
assert(isequal(size(fcn_Path_obtainPVIPs(path_1, 0.5, path_1, 0.5)),[0 2]));

%% BUG case 90002 - SearchDistance is measured along the slope of 3D paths
% It was as seen from above before the 2026_12_27 fix
figNum = 90002;
fprintf(1,'Figure %.0f: BUG case: SearchDistance is measured along the slope of 3D paths\n',figNum);

% The fork is at X = 5.5. The end of path 1, at X = 8, is 2.5 meters after it
% as seen from above, and 0.625*5 = 3.125 meters along the slope.
path_1 = [0 0 0; 4 0 0; 8 0 3];
path_2 = [4 -8 0; 4 0 6; 4 2 7.5; 4 8 12];
PVIPs2D = fcn_Path_obtainPVIPs(path_1(:,1:2), 0.5, path_2(:,1:2), 0.5, SigmaMultiples=1, SearchDistance=3);
assert(max(abs(PVIPs2D - [4.5 0.5]))<1E-9);
assert(isempty(fcn_Path_obtainPVIPs(path_1, 0.5, path_2, 0.5, SigmaMultiples=1, SearchDistance=3)));
PVIPs3D = fcn_Path_obtainPVIPs(path_1, 0.5, path_2, 0.5, SigmaMultiples=1, SearchDistance=3.2);
assert(max(abs(PVIPs3D - [4.5 0.5 3.375]))<1E-9);

%% Fail conditions
if 1==0

    %% Fails because sigma_2 needs one number, or one for each point
    fcn_Path_obtainPVIPs([0 0; 10 0], 1, [0 0; 10 0], [1; 2; 3]);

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
