% script_test_fcn_Path_spatialLowPassFilter.m
% tests fcn_Path_spatialLowPassFilter.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_27 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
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

%% DEMO case: Smooth random sideways offsets
figNum = 10001;
titleString = sprintf('DEMO case: Smooth random sideways offsets');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

offsets = randn(400,2); % offsets for two paths, one per column, every half meter

% The call, exactly as you would type it:
%   offsets         - the data, one row for each place along the path
%   5               - the smoothing distance: waves shorter than about 4
%                     times this, 20 meters, fade
%   SamplesPerMeter - rows of data per meter of path
%   FigNum          - a figure to show it in
smoothedOffsets = fcn_Path_spatialLowPassFilter(offsets, 5, SamplesPerMeter=2, FigNum=figNum);

% For automatic testing only: check the results
assert(isequal(size(smoothedOffsets),[400 2]));
assert(all(std(diff(smoothedOffsets)) < 0.2*std(diff(offsets)))); % Much less jumpy

% Make sure plot opened up
assert(~isempty(findall(groot,'Type','figure','Number',figNum)));

%% DEMO case: Smooth a path that was measured with noise
figNum = 10002;
titleString = sprintf('DEMO case: Smooth a path that was measured with noise');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

angles    = (0:0.02:pi/2)';                      % a quarter circle
truePath  = 50*[sin(angles) 1-cos(angles)];      % with a radius of 50 meters
noisyPath = truePath + 0.1*randn(size(truePath)); % measured with noise

% The call, exactly as you would type it:
%   noisyPath - the path, points about evenly spaced
%   3         - the smoothing distance, in meters
%   FigNum    - a figure to show it in
smoothedPath = fcn_Path_spatialLowPassFilter(noisyPath, 3, FigNum=figNum);

% For automatic testing only: away from the ends, the noise is less
assert(isequal(size(smoothedPath),size(noisyPath)));
middle = 15:length(angles)-15;
assert(std(vecnorm(smoothedPath(middle,:)-[0 50],2,2)) < std(vecnorm(noisyPath(middle,:)-[0 50],2,2)));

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

%% TEST case: A wave 4 times the smoothing distance keeps half its height
figNum = 20001;
titleString = sprintf('TEST case: A wave 4 times the smoothing distance keeps half its height');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% At the cutoff, this filter keeps 1/sqrt(2) of a wave. It runs twice,
% forward and backward, which leaves 1/2. Short waves are nearly gone, long
% ones nearly unchanged. Only the middle is checked, away from the ends.
smoothingDistance = 10;
for samplesPerMeter = [1 4]
    distances = (0:1/samplesPerMeter:800)';
    waves = [sin(2*pi*distances/40) sin(2*pi*distances/10) sin(2*pi*distances/400)];
    smoothedWaves = fcn_Path_spatialLowPassFilter(waves, smoothingDistance, SamplesPerMeter=samplesPerMeter);
    middle = distances>200 & distances<600;
    assert(max(abs(smoothedWaves(middle,1) - 0.5*waves(middle,1)))<1E-3); % Not shifted, either
    assert(max(abs(smoothedWaves(middle,2)))<0.01);
    assert(max(abs(smoothedWaves(middle,3) - waves(middle,3)))<0.01);
end

%% TEST case: Constant data does not change, and columns are independent
figNum = 20002;
titleString = sprintf('TEST case: Constant data does not change, and columns are independent');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

wiggle = mod((1:50)',3);
smoothedData = fcn_Path_spatialLowPassFilter([7*ones(50,1) wiggle], 4, SamplesPerMeter=1);
assert(max(abs(smoothedData(:,1)-7))<1E-9);
assert(isequal(smoothedData(:,2), fcn_Path_spatialLowPassFilter(wiggle, 4, SamplesPerMeter=1)));

%% TEST case: Samples per meter found from a path, 2D and 3D
figNum = 20003;
titleString = sprintf('TEST case: Samples per meter found from a path, 2D and 3D');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% 21 points, 4 meters apart in X: 80 meters long, so 21/80 samples per meter
path2D = [(0:4:80)' zeros(21,1)];
assert(isequal(fcn_Path_spatialLowPassFilter(path2D, 5), ...
    fcn_Path_spatialLowPassFilter(path2D, 5, SamplesPerMeter=21/80)));

% Climbing 3 meters for every 4 of X, each step is 5 meters long: 21/100
path3D = [(0:4:80)' zeros(21,1) (0:3:60)'];
smoothedPath = fcn_Path_spatialLowPassFilter(path3D, 5);
assert(isequal(size(smoothedPath),[21 3]));
assert(max(abs(smoothedPath - fcn_Path_spatialLowPassFilter(path3D, 5, SamplesPerMeter=21/100)),[],'all')<1E-9);

%% TEST case: Six points or fewer are returned unchanged
figNum = 20004;
titleString = sprintf('TEST case: Six points or fewer are returned unchanged');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

sevenRows = [0; 1; 0; 1; 0; 1; 0];
assert(isequal(fcn_Path_spatialLowPassFilter(sevenRows(1:6), 5, SamplesPerMeter=1), sevenRows(1:6)));
assert(~isequal(fcn_Path_spatialLowPassFilter(sevenRows, 5, SamplesPerMeter=1), sevenRows));

%% TEST case: Too short a smoothing distance gives a warning, and no smoothing
figNum = 20005;
titleString = sprintf('TEST case: Too short a smoothing distance gives a warning, and no smoothing');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% At 1 sample per meter, half the spacing is 0.5 meters
wiggle = mod((1:50)',3);
lastwarn('');
messages = evalc('smoothedData = fcn_Path_spatialLowPassFilter(wiggle, 0.5, SamplesPerMeter=1);');
assert(isequal(smoothedData,wiggle));
assert(contains(messages,'0.50 meters') && ~isempty(lastwarn));

lastwarn('');
smoothedData = fcn_Path_spatialLowPassFilter(wiggle, 0.6, SamplesPerMeter=1);
assert(~isequal(smoothedData,wiggle) && isempty(lastwarn));

%% TEST case: How far the end points of a path move
figNum = 20006;
titleString = sprintf('TEST case: How far the end points of a path move');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% A straight path does not change, whatever its slope or the smoothing
straightPath = [(0:300)' 0.5*(0:300)' 0.1*(0:300)'];
for smoothingDistance = [2 10 100]
    smoothedPath = fcn_Path_spatialLowPassFilter(straightPath, smoothingDistance);
    assert(max(abs(smoothedPath - straightPath),[],'all')<1E-9);
end

% A quarter circle: these are the numbers in the header of the function
angles = (0:1/50:pi/2)';
bendingPath = 50*[sin(angles) 1-cos(angles)];
smoothingDistances = [2 5 10 20];
expectedMovements  = [0.04 0.23 2.6 7.7];
for ith_distance = 1:length(smoothingDistances)
    smoothedPath = fcn_Path_spatialLowPassFilter(bendingPath, smoothingDistances(ith_distance));
    movements = vecnorm(smoothedPath([1 end],:) - bendingPath([1 end],:),2,2);
    fprintf(1,'Smoothing distance %.0f m: the ends move %.3f and %.3f m\n',smoothingDistances(ith_distance),movements);
    assert(abs(max(movements)/expectedMovements(ith_distance) - 1)<0.1);
end

%% TEST case: Wrong inputs are errors
figNum = 20007;
titleString = sprintf('TEST case: Wrong inputs are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

goodData = (1:10)';
badCases = {
    {[1; NaN; 3], 1, 'SamplesPerMeter', 1},    'Path:spatialLowPassFilter:badData';
    {'text', 1, 'SamplesPerMeter', 1},         'Path:spatialLowPassFilter:badData';
    {goodData, 0, 'SamplesPerMeter', 1},       'Path:spatialLowPassFilter:badSmoothingDistance';
    {goodData, [1 2], 'SamplesPerMeter', 1},   'Path:spatialLowPassFilter:badSmoothingDistance';
    {goodData, 1},                             'Path:spatialLowPassFilter:badPath';
    {ones(10,2), 1},                           'Path:spatialLowPassFilter:badPath';
    {goodData, 1, 'SamplesPerMeter', -1},      'Path:spatialLowPassFilter:badOption'};
for ith_case = 1:size(badCases,1)
    flag_errored = false;
    try
        fcn_Path_spatialLowPassFilter(badCases{ith_case,1}{:});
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

resultNormal = fcn_Path_spatialLowPassFilter(mod((1:50)',3), 4, SamplesPerMeter=1, FigNum=[]);
assert(isequal(size(resultNormal),[50 1]));
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);

resultNormal = fcn_Path_spatialLowPassFilter(mod((1:50)',3), 4, SamplesPerMeter=1, FigNum=[]);
resultFast = fcn_Path_spatialLowPassFilter(mod((1:50)',3), 4, SamplesPerMeter=1, FigNum=-1);
assert(isequal(resultNormal,resultFast));
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);

Niterations = 20;

normalTimer = tic;
for ith_test = 1:Niterations
    fcn_Path_spatialLowPassFilter(mod((1:50)',3), 4, SamplesPerMeter=1, FigNum=[]);
end
slow_method = toc(normalTimer);

fastTimer = tic;
for ith_test = 1:Niterations
    fcn_Path_spatialLowPassFilter(mod((1:50)',3), 4, SamplesPerMeter=1, FigNum=-1);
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

%% BUG
% (none yet)
%% Fail conditions
if 1==0

    %% Fails because data that is not a path needs SamplesPerMeter
    fcn_Path_spatialLowPassFilter(randn(100,1), 5);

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
