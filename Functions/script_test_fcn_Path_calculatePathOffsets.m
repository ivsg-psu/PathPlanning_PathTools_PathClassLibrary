% script_test_fcn_Path_calculatePathOffsets.m
% tests fcn_Path_calculatePathOffsets.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of the code
%
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Added BUG case 90001, for the heights of 3D paths
% - Changed test case 20003, which checked that heights were left out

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

%% DEMO case: A band that widens along a path
figNum = 10001;
titleString = sprintf('DEMO case: A band that widens along a path');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

path  = [0 0; 20 0; 35 10; 35 30]; % points of the path, [X Y] in meters
sigma = [0.5; 1; 1.5; 2];          % standard deviation at each point, in meters

% The call, exactly as you would type it:
%   path          - the path
%   sigma         - its standard deviation at each point
%   SigmaMultiple - how many standard deviations wide, to each side
%   FigNum        - a figure to show it in
[pathLeft, pathRight] = fcn_Path_calculatePathOffsets(path, sigma, SigmaMultiple=2, FigNum=figNum);

% For automatic testing only: check the results
assert(isequal(size(pathLeft),[4 2]) && isequal(size(pathRight),[4 2]));
assert(max(abs(vecnorm(pathLeft-path,2,2) - 2*sigma))<1E-9);
assert(max(abs(vecnorm(pathRight-path,2,2) - 2*sigma))<1E-9);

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

%% TEST case: Left and right, worked out by hand
figNum = 20001;
titleString = sprintf('TEST case: Left and right, worked out by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[pathLeft, pathRight] = fcn_Path_calculatePathOffsets([0 0; 10 0; 20 0], [1; 2; 3]);
assert(max(abs(pathLeft  - [0  1; 10  2; 20  3]),[],'all')<1E-9);
assert(max(abs(pathRight - [0 -1; 10 -2; 20 -3]),[],'all')<1E-9);

% The other way along the same line, left and right change places
[pathLeft, pathRight] = fcn_Path_calculatePathOffsets([20 0; 10 0; 0 0], [3; 2; 1]);
assert(max(abs(pathLeft  - [20 -3; 10 -2; 0 -1]),[],'all')<1E-9);
assert(max(abs(pathRight - [20  3; 10  2; 0  1]),[],'all')<1E-9);

%% TEST case: Same as fcn_Path_fillOffsetPathsAboutPath for a constant distance
figNum = 20002;
titleString = sprintf('TEST case: Same as fcn_Path_fillOffsetPathsAboutPath for a constant distance');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

paths = fcn_Path_fillSamplePaths;
for flagRoundingType = 1:4
    [pathLeft, pathRight] = fcn_Path_calculatePathOffsets(paths{1}, 0.8, SigmaMultiple=2.5, FlagRoundingType=flagRoundingType);
    offsetPaths = fcn_Path_fillOffsetPathsAboutPath(paths{1}, [2; -2], flagRoundingType, -1);
    assert(max(abs(pathLeft  - offsetPaths{1}),[],'all')<1E-9);
    assert(max(abs(pathRight - offsetPaths{2}),[],'all')<1E-9);
end

%% TEST case: Heights do not change the band, and a zero width gives the path back
figNum = 20003;
titleString = sprintf('TEST case: Heights do not change the band, and a zero width gives the path back');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

path3D = [0 0 5; 10 0 9; 10 10 2];
[left3D, right3D] = fcn_Path_calculatePathOffsets(path3D, 1);
[left2D, right2D] = fcn_Path_calculatePathOffsets(path3D(:,1:2), 1);
assert(isequal(left3D,[left2D path3D(:,3)]) && isequal(right3D,[right2D path3D(:,3)]));
[pathLeft, pathRight] = fcn_Path_calculatePathOffsets(path3D, 1, SigmaMultiple=0);
assert(isequal(pathLeft,path3D) && isequal(pathRight,path3D));

%% TEST case: Wrong inputs are errors
figNum = 20004;
titleString = sprintf('TEST case: Wrong inputs are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

goodPath = [0 0; 10 0; 20 0];
badCases = {
    {[0 0], 1},                                'Path:calculatePathOffsets:badPath';
    {[0 0; NaN 0], 1},                         'Path:calculatePathOffsets:badPath';
    {goodPath, [1; 2]},                        'Path:calculatePathOffsets:badSigma';
    {goodPath, -1},                            'Path:calculatePathOffsets:badSigma';
    {goodPath, 1, 'SigmaMultiple', -1},        'Path:calculatePathOffsets:badOption';
    {goodPath, 1, 'FlagRoundingType', 5},      'Path:calculatePathOffsets:badOption'};
for ith_case = 1:size(badCases,1)
    flag_errored = false;
    try
        fcn_Path_calculatePathOffsets(badCases{ith_case,1}{:});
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

resultNormal = fcn_Path_calculatePathOffsets([0 0; 10 0; 20 5], 1, FigNum=[]);
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);

resultNormal = fcn_Path_calculatePathOffsets([0 0; 10 0; 20 5], 1, FigNum=[]);
resultFast = fcn_Path_calculatePathOffsets([0 0; 10 0; 20 5], 1, FigNum=-1);
assert(isequal(resultNormal,resultFast));
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);

Niterations = 20;

normalTimer = tic;
for ith_test = 1:Niterations
    fcn_Path_calculatePathOffsets([0 0; 10 0; 20 5], 1, FigNum=[]);
end
slow_method = toc(normalTimer);

fastTimer = tic;
for ith_test = 1:Niterations
    fcn_Path_calculatePathOffsets([0 0; 10 0; 20 5], 1, FigNum=-1);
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

%% BUG case 90001 - the edges of a 3D path have its heights
% The heights were left out before the 2026_12_27 fix
figNum = 90001;
fprintf(1,'Figure %.0f: BUG case: the edges of a 3D path have its heights\n',figNum);

[pathLeft, pathRight] = fcn_Path_calculatePathOffsets([0 0 0; 4 0 3; 8 0 3], [1; 2; 3], FigNum=figNum);
assert(max(abs(pathLeft  - [0  1 0; 4  2 3; 8  3 3]),[],'all')<1E-9);
assert(max(abs(pathRight - [0 -1 0; 4 -2 3; 8 -3 3]),[],'all')<1E-9);

% Every rounding type gives the same band as in 2D, seen from above
bentPath = [0 0 0; 4 0 3; 4 4 6; 0 4 6];
for flagRoundingType = 1:4
    [left3D, right3D] = fcn_Path_calculatePathOffsets(bentPath, 0.5, FlagRoundingType=flagRoundingType);
    [left2D, right2D] = fcn_Path_calculatePathOffsets(bentPath(:,1:2), 0.5, FlagRoundingType=flagRoundingType);
    assert(isequal(left3D,[left2D bentPath(:,3)]) && isequal(right3D,[right2D bentPath(:,3)]));
end

%% Fail conditions
if 1==0

    %% Fails because sigma needs one number, or one for each point
    fcn_Path_calculatePathOffsets([0 0; 10 0; 20 0], [1; 2]);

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
% (none)
