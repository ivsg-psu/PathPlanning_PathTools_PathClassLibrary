% script_test_fcn_Path_plotPathsYaw.m
% tests fcn_Path_plotPathsYaw.m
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

%% DEMO case: Yaw of the sample paths
figNum = 10001;
titleString = sprintf('DEMO case: Yaw of the sample paths');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

paths = fcn_Path_fillSamplePaths; % a cell array of paths, each a list of [X Y] points

% The call, exactly as you would type it:
%   paths  - the paths, in a cell array
%   figNum - a figure to show them in
h = fcn_Path_plotPathsYaw(paths, figNum);

% For automatic testing only: check the results
assert(isequal(size(h),[numel(paths) 1]) && all(ishghandle(h)));

% Make sure plot opened up
assert(~isempty(findall(groot,'Type','figure','Number',figNum)));

%% DEMO case: Yaw of one path
figNum = 10002;
titleString = sprintf('DEMO case: Yaw of one path');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

path = [0 0; 10 0; 10 10; 0 10]; % east, then north, then west

% The call, exactly as you would type it:
%   path   - the path. One path does not need to be in a cell array
%   figNum - a figure to show it in
h = fcn_Path_plotPathsYaw(path, figNum);

% For automatic testing only: check the results
assert(isequal(size(h),[1 1]) && ishghandle(h));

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

%% TEST case: Yaw and station, worked out by hand
figNum = 20001;
titleString = sprintf('TEST case: Yaw and station, worked out by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The first path goes east 10 m, north 5 m, then west. The second has only
% one segment, so only one yaw angle
h = fcn_Path_plotPathsYaw({[0 0; 10 0; 10 5; 0 5], [0 0; 3 3]}, figNum);
assert(max(abs(get(h(1),'XData') - [0 10 15]))<1E-9);
assert(max(abs(get(h(1),'YData') - [0 90 180]))<1E-9);
assert(abs(get(h(2),'XData') - 0)<1E-9);
assert(abs(get(h(2),'YData') - 45)<1E-9);

%% TEST case: Same as fcn_Path_plotTraversalsYaw for the sample paths
figNum = 20002;
titleString = sprintf('TEST case: Same as fcn_Path_plotTraversalsYaw for the sample paths');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

paths = fcn_Path_fillSamplePaths;
clear data
for ith_path = 1:numel(paths)
    data.traversal{ith_path} = fcn_Path_convertPathToTraversalStructure(paths{ith_path},-1);
end
hPaths = fcn_Path_plotPathsYaw(paths, figNum);
hTraversals = fcn_Path_plotTraversalsYaw(data, figNum+10000);
assert(isequal(size(hPaths),size(hTraversals)));
for ith_path = 1:numel(paths)
    assert(max(abs(get(hPaths(ith_path),'XData') - get(hTraversals(ith_path),'XData')))<1E-9);
    assert(max(abs(get(hPaths(ith_path),'YData') - get(hTraversals(ith_path),'YData')))<1E-9);
end

%% TEST case: Same as fcn_Path_plotTraversalsYaw for hand-made paths
figNum = 20003;
titleString = sprintf('TEST case: Same as fcn_Path_plotTraversalsYaw for hand-made paths');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% A loop that turns more than one full circle, and a sloped 3D path
paths = {[0 0; 10 0; 10 10; 0 10; 0 1; 9 1; 9 9], [0 0 0; 4 0 3; 4 4 3; 8 8 0]};
clear data
for ith_path = 1:numel(paths)
    data.traversal{ith_path} = fcn_Path_convertPathToTraversalStructure(paths{ith_path},-1);
end
hPaths = fcn_Path_plotPathsYaw(paths, figNum);
hTraversals = fcn_Path_plotTraversalsYaw(data, figNum+10000);
for ith_path = 1:numel(paths)
    assert(max(abs(get(hPaths(ith_path),'XData') - get(hTraversals(ith_path),'XData')))<1E-9);
    assert(max(abs(get(hPaths(ith_path),'YData') - get(hTraversals(ith_path),'YData')))<1E-9);
end

%% TEST case: One path gives the same with and without a cell array
figNum = 20004;
titleString = sprintf('TEST case: One path gives the same with and without a cell array');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

path = [0 0; 10 0; 10 5];
hInCell = fcn_Path_plotPathsYaw({path}, figNum);
hAlone  = fcn_Path_plotPathsYaw(path, figNum);
assert(isequal(get(hInCell,'XData'), get(hAlone,'XData')));
assert(isequal(get(hInCell,'YData'), get(hAlone,'YData')));

%% TEST case: Plots into the current axes, and leaves hold as it was
figNum = 20005;
titleString = sprintf('TEST case: Plots into the current axes, and leaves hold as it was');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

figHandle = figure(figNum);
clf(figHandle);
axesTop    = subplot(2,1,1,'Parent',figHandle);
axesBottom = subplot(2,1,2,'Parent',figHandle);
set(figHandle,'CurrentAxes',axesTop);
h = fcn_Path_plotPathsYaw({[0 0; 10 0; 10 5]}, figNum);
assert(isequal(ancestor(h,'axes'), axesTop));
assert(isempty(get(axesBottom,'Children')));
assert(~ishold(axesTop));

hold(axesTop,'on');
fcn_Path_plotPathsYaw({[0 0; 0 10; 10 10]}, figNum);
assert(ishold(axesTop));
assert(2==numel(findobj(axesTop,'Type','line')));

%% TEST case: No figure number opens a new figure
figNum = 20006;
titleString = sprintf('TEST case: No figure number opens a new figure');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

figuresBefore = findall(groot,'Type','figure');
hNotGiven = fcn_Path_plotPathsYaw({[0 0; 10 0]});
hEmpty    = fcn_Path_plotPathsYaw({[0 0; 10 0]}, []);
assert(numel(findall(groot,'Type','figure')) == numel(figuresBefore)+2);
close(ancestor(hNotGiven,'figure'));
close(ancestor(hEmpty,'figure'));

%% TEST case: Wrong inputs are errors
figNum = 20007;
titleString = sprintf('TEST case: Wrong inputs are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badCases = {[0 0], {[0 0; 1 0], [0 0]}, [0; 1; 2], {'abc'}, {[0 0 0 0; 1 1 1 1]}};
for ith_case = 1:numel(badCases)
    flag_errored = false;
    try
        fcn_Path_plotPathsYaw(badCases{ith_case}, figNum);
    catch ME
        flag_errored = true;
        assert(strcmp(ME.identifier, 'Path:plotPathsYaw:badPath'));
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
%
% An empty figNum is not here: this function then opens a new figure, as
% fcn_Path_plotPathsXY does (TEST case 20006)

close all;
fprintf(1,'Figure: 8XXXXXX: FAST mode cases\n');

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);

figuresBefore = findall(groot,'Type','figure');
h = fcn_Path_plotPathsYaw({[0 0; 10 0; 10 5]}, -1);
assert(isempty(h));
assert(isequal(numel(findall(groot,'Type','figure')), numel(figuresBefore)));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);

Niterations = 20;

normalTimer = tic;
for ith_test = 1:Niterations
    fcn_Path_plotPathsYaw({[0 0; 10 0; 10 5]}, figNum);
end
slow_method = toc(normalTimer);

fastTimer = tic;
for ith_test = 1:Niterations
    fcn_Path_plotPathsYaw({[0 0; 10 0; 10 5]}, -1);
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

%% BUG case 90001 - 3D paths: station along the slope, yaw from above
figNum = 90001;
fprintf(1,'Figure: %.0f: 3D paths\n',figNum);

% The first segment goes 4 m east and 3 m up, so it is 5 m long. The second
% goes 4 m north, level. The 2D path beside it is the same as seen from above
h = fcn_Path_plotPathsYaw({[0 0 0; 4 0 3; 4 4 3], [0 0; 4 0; 4 4]}, figNum);
assert(max(abs(get(h(1),'XData') - [0 5]))<1E-9);
assert(max(abs(get(h(1),'YData') - [0 90]))<1E-9);
assert(max(abs(get(h(2),'XData') - [0 4]))<1E-9);
assert(max(abs(get(h(2),'YData') - [0 90]))<1E-9);

% A level 3D path gives exactly the same as the 2D path
h = fcn_Path_plotPathsYaw({[0 0 7; 4 0 7; 4 4 7], [0 0; 4 0; 4 4]}, figNum);
assert(isequal(get(h(1),'XData'), get(h(2),'XData')));
assert(isequal(get(h(1),'YData'), get(h(2),'YData')));

%% Fail conditions
if 1==0

    %% Fails because a path needs at least 2 points
    fcn_Path_plotPathsYaw({[0 0]}, 1);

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
