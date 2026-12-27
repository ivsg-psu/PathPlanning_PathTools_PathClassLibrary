% script_test_fcn_Path_findClosestPointsToPath.m
% This is a script to exercise the function: fcn_Path_findClosestPointsToPath.m
% This function was written on 2020_11_15 by S. Brennan
%     Modified on 2020_11_15 to prep for Path class
% Questions or comments? sbrennan@psu.edu

% Here is the function format:
% function [closestXs,closestYs,closestZs,closestYaws] = ...
% fcn_Path_findClosestPointsToPath(...
% reference_path,cellArrayOfPaths,flag_yaw,flag_3D)

% Revision history
% 2021_01_09
% - added more comments
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Added BUG cases 90004 and 90005, for 3D paths
% 2026_12_27 by S. Brennan (drafted with Claude)
% - Added TEST case 29001, for inputs that no case had tried


close all;

%% BASIC example - parallel lines, query is in middle area
figNum = 10001;
titleString = sprintf('BASIC example - parallel lines, query is in middle area');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Create a dummy central path and convert it to a traversal
central_path = [0 0; 2 0];  

nearby_path = [0 4; 2 4];

clear cellArrayOfPaths
cellArrayOfPaths{1} = nearby_path;
flag_yaw = 0;
flag_3D = 0;

% Calculate the closest point and distance on the nearby path
[closestXs,closestYs,closestZs,closestYaws] = ...
    fcn_Path_findClosestPointsToPath(central_path,cellArrayOfPaths,flag_yaw,flag_3D,figNum); %#ok<*ASGLU>

title(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(closestXs));
assert(isnumeric(closestYs));
assert(isnumeric(closestZs));
assert(isnumeric(closestYaws));

% Check variable sizes
NreferenceTraversal = length(central_path(:,1));
assert(isequal(size(closestXs),[NreferenceTraversal 1]));
assert(isequal(size(closestYs),[NreferenceTraversal 1]));
assert(isequal(size(closestZs),[NreferenceTraversal 1]));
assert(isequal(size(closestYaws),[NreferenceTraversal 1]));

% Check variable values
assert(isequal(closestXs,[0; 2]));
assert(isequal(closestYs,[4; 4]));
assert(isequal(closestZs,[0; 0]));
assert(isequal(closestYaws,[0; 0]));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC example - angled line segment adjacent to endpoint query
figNum = 10002;
titleString = sprintf('BASIC example - angled line segment adjacent to endpoint query');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Create a dummy central path and convert it to a traversal
central_path = [0 0; 2 0];  


nearby_path = [0 4; 2 7];

clear cellArrayOfPaths
cellArrayOfPaths{1} = nearby_path;
flag_yaw = 0;
flag_3D = 0;

% Calculate the closest point and distance on the nearby path
[closestXs,closestYs,closestZs,closestYaws] = ...
    fcn_Path_findClosestPointsToPath(central_path,cellArrayOfPaths,flag_yaw,flag_3D,figNum);

title(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(closestXs));
assert(isnumeric(closestYs));
assert(isnumeric(closestZs));
assert(isnumeric(closestYaws));

% Check variable sizes
NreferenceTraversal = length(central_path(:,1));
assert(isequal(size(closestXs),[NreferenceTraversal 1]));
assert(isequal(size(closestYs),[NreferenceTraversal 1]));
assert(isequal(size(closestZs),[NreferenceTraversal 1]));
assert(isequal(size(closestYaws),[NreferenceTraversal 1]));

% Check variable values
assert(isequal(closestXs,[0; 0]));
assert(isequal(closestYs,[4; 4]));
assert(isequal(closestZs,[0; 0]));
assert(isequal(closestYaws,[0; 0]));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC example - angled line segment adjacent to endpoint query but near-miss
figNum = 10003;
titleString = sprintf('BASIC example - angled line segment adjacent to endpoint query but near-miss');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Create a dummy central path and convert it to a traversal
central_path = [0 0; 10 0];
nearby_path = [0 4; 10 7];

clear cellArrayOfPaths
cellArrayOfPaths{1} = nearby_path;
flag_yaw = 0;
flag_3D = 0;

% Calculate the closest point and distance on the nearby path
[closestXs,closestYs,closestZs,closestYaws] = ...
    fcn_Path_findClosestPointsToPath(central_path,cellArrayOfPaths,flag_yaw,flag_3D,figNum);

title(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(closestXs));
assert(isnumeric(closestYs));
assert(isnumeric(closestZs));
assert(isnumeric(closestYaws));

% Check variable sizes
NreferenceTraversal = length(central_path(:,1));
assert(isequal(size(closestXs),[NreferenceTraversal 1]));
assert(isequal(size(closestYs),[NreferenceTraversal 1]));
assert(isequal(size(closestZs),[NreferenceTraversal 1]));
assert(isequal(size(closestYaws),[NreferenceTraversal 1]));

% Check variable values
% assert(isequal(closestXs,[0; 2]));
% assert(isequal(closestYs,[4; 4]));
% assert(isequal(closestZs,[0; 0]));
% assert(isequal(closestYaws,[0; 0]));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));
%% BASIC example - angled line segment adjacent to startpoint query
figNum = 10004;
titleString = sprintf('BASIC example - angled line segment adjacent to startpoint query');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

central_path = [0 0; 10 0];

nearby_path = [-1 4; 12 7];

clear cellArrayOfPaths
cellArrayOfPaths{1} = nearby_path;
flag_yaw = 0;
flag_3D = 0;

% Calculate the closest point and distance on the nearby path
[closestXs,closestYs,closestZs,closestYaws] = ...
    fcn_Path_findClosestPointsToPath(central_path,cellArrayOfPaths,flag_yaw,flag_3D,figNum);

title(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(closestXs));
assert(isnumeric(closestYs));
assert(isnumeric(closestZs));
assert(isnumeric(closestYaws));

% Check variable sizes
NreferenceTraversal = length(central_path(:,1));
assert(isequal(size(closestXs),[NreferenceTraversal 1]));
assert(isequal(size(closestYs),[NreferenceTraversal 1]));
assert(isequal(size(closestZs),[NreferenceTraversal 1]));
assert(isequal(size(closestYaws),[NreferenceTraversal 1]));

% Check variable values
% assert(isequal(closestXs,[0; 2]));
% assert(isequal(closestYs,[4; 4]));
% assert(isequal(closestZs,[0; 0]));
% assert(isequal(closestYaws,[0; 0]));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));
%% BASIC example - parallel line segment adjacent to startpoint query but near-miss
figNum = 10005;
titleString = sprintf('BASIC example - parallel line segment adjacent to startpoint query but near-miss');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Create a dummy central path and convert it to a traversal
central_path = [0 0; 10 0];

nearby_path = [0 4; 10 4];

clear cellArrayOfPaths
cellArrayOfPaths{1} = nearby_path;
flag_yaw = 0;
flag_3D = 0;

% Calculate the closest point and distance on the nearby path
[closestXs,closestYs,closestZs,closestYaws] = ...
    fcn_Path_findClosestPointsToPath(central_path,cellArrayOfPaths,flag_yaw,flag_3D,figNum);

title(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(closestXs));
assert(isnumeric(closestYs));
assert(isnumeric(closestZs));
assert(isnumeric(closestYaws));

% Check variable sizes
NreferenceTraversal = length(central_path(:,1));
assert(isequal(size(closestXs),[NreferenceTraversal 1]));
assert(isequal(size(closestYs),[NreferenceTraversal 1]));
assert(isequal(size(closestZs),[NreferenceTraversal 1]));
assert(isequal(size(closestYaws),[NreferenceTraversal 1]));

% Check variable values
assert(isequal(closestXs,[0; 10]));
assert(isequal(closestYs,[4; 4]));
assert(isequal(closestZs,[0; 0]));
assert(isequal(closestYaws,[0; 0]));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% AVERAGING examples - default setting
figNum = 20001;
titleString = sprintf('AVERAGING examples - default setting');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Set up cellArrayOfPaths
close all
central_path = [0 0; 1 1; 2 0];

nearby_path = [-1 0.5; 0.5 2; 1.5 2; 3 0.5];

clear cellArrayOfPaths
cellArrayOfPaths{1} = nearby_path;
flag_yaw = 0;
flag_3D = 0;

% Calculate the closest point and distance on the nearby path
[closestXs,closestYs,closestZs,closestYaws] = ...
    fcn_Path_findClosestPointsToPath(central_path,cellArrayOfPaths,flag_yaw,flag_3D,figNum);

title(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(closestXs));
assert(isnumeric(closestYs));
assert(isnumeric(closestZs));
assert(isnumeric(closestYaws));

% Check variable sizes
NreferenceTraversal = length(central_path(:,1));
assert(isequal(size(closestXs),[NreferenceTraversal 1]));
assert(isequal(size(closestYs),[NreferenceTraversal 1]));
assert(isequal(size(closestZs),[NreferenceTraversal 1]));
assert(isequal(size(closestYaws),[NreferenceTraversal 1]));

% Check variable values
% assert(isequal(closestXs,[0; 2]));
% assert(isequal(closestYs,[4; 4]));
% assert(isequal(closestZs,[0; 0]));
% assert(isequal(closestYaws,[0; 0]));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));
%%

close all;

%% NEGATIVE examples - default setting
figNum = 30001;
titleString = sprintf('NEGATIVE examples - default setting');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Prep the example
central_path = [-2 1; 1 4; 3 2];

nearby_path = [-1 0.5; 0.5 2; 1.5 2; 3 0.5];

clear cellArrayOfPaths
cellArrayOfPaths{1} = nearby_path;
flag_yaw = 0;
flag_3D = 0;

% Calculate the closest point and distance on the nearby path
[closestXs,closestYs,closestZs,closestYaws] = ...
    fcn_Path_findClosestPointsToPath(central_path,cellArrayOfPaths,flag_yaw,flag_3D,figNum);

title(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(closestXs));
assert(isnumeric(closestYs));
assert(isnumeric(closestZs));
assert(isnumeric(closestYaws));

% Check variable sizes
NreferenceTraversal = length(central_path(:,1));
assert(isequal(size(closestXs),[NreferenceTraversal 1]));
assert(isequal(size(closestYs),[NreferenceTraversal 1]));
assert(isequal(size(closestZs),[NreferenceTraversal 1]));
assert(isequal(size(closestYaws),[NreferenceTraversal 1]));

% Check variable values
% assert(isequal(closestXs,[0; 2]));
% assert(isequal(closestYs,[4; 4]));
% assert(isequal(closestZs,[0; 0]));
% assert(isequal(closestYaws,[0; 0]));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));
%%

close all;


%% MULTICROSS examples - default setting
figNum = 40001;
titleString = sprintf('MULTICROSS examples - default setting');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Setup
central_path = [-2 1; 1 4; 3 2; 5 2; 6 3; 7 2];

nearby_path = [-1 0.5; 0.5 2; 1.5 2; 3 0.5; 4 3; 5 4; 6 3; 7 1];

clear cellArrayOfPaths
cellArrayOfPaths{1} = nearby_path;
flag_yaw = 0;
flag_3D = 0;

% Calculate the closest point and distance on the nearby path
[closestXs,closestYs,closestZs,closestYaws] = ...
    fcn_Path_findClosestPointsToPath(central_path,cellArrayOfPaths,flag_yaw,flag_3D,figNum);

title(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(closestXs));
assert(isnumeric(closestYs));
assert(isnumeric(closestZs));
assert(isnumeric(closestYaws));

% Check variable sizes
NreferenceTraversal = length(central_path(:,1));
assert(isequal(size(closestXs),[NreferenceTraversal 1]));
assert(isequal(size(closestYs),[NreferenceTraversal 1]));
assert(isequal(size(closestZs),[NreferenceTraversal 1]));
assert(isequal(size(closestYaws),[NreferenceTraversal 1]));

% Check variable values
% assert(isequal(closestXs,[0; 2]));
% assert(isequal(closestYs,[4; 4]));
% assert(isequal(closestZs,[0; 0]));
% assert(isequal(closestYaws,[0; 0]));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));
%%

close all;

%% REAL path example
figNum = 40001;
titleString = sprintf('REAL path example');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

flag_yaw = 0;
flag_3D = 0;

% Fill in some dummy cellArrayOfPaths
paths_array = fcn_Path_fillSamplePaths;

% Convert paths to traversal structures
Ntraversals = 3;
clear cellArrayOfPaths
cellArrayOfPaths = cell(3,1);
for i_Path = 1:Ntraversals
    cellArrayOfPaths{i_Path,1} = paths_array{i_Path};
end

% Calculate the closest point and distance on the nearby path
central_path = cellArrayOfPaths{1};
[closestXs,closestYs,closestZs,closestYaws] = ...
    fcn_Path_findClosestPointsToPath(central_path,cellArrayOfPaths,flag_yaw,flag_3D,figNum);

title(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(closestXs));
assert(isnumeric(closestYs));
assert(isnumeric(closestZs));
assert(isnumeric(closestYaws));

% Check variable sizes
NreferenceTraversal = length(central_path(:,1));
assert(isequal(size(closestXs),[NreferenceTraversal Ntraversals]));
assert(isequal(size(closestYs),[NreferenceTraversal Ntraversals]));
assert(isequal(size(closestZs),[NreferenceTraversal Ntraversals]));
assert(isequal(size(closestYaws),[NreferenceTraversal Ntraversals]));

% Check variable values
% assert(isequal(closestXs,[0; 2]));
% assert(isequal(closestYs,[4; 4]));
% assert(isequal(closestZs,[0; 0]));
% assert(isequal(closestYaws,[0; 0]));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% TEST case 29001 - wrong inputs give a clear message
% Each row: a call with a wrong input, and a part of the message it must give
wrong_calls = {
    @() fcn_Path_findClosestPointsToPath([0 0; 10 0],[0 1; 10 1]), 'must be a cell type';
    @() fcn_Path_findClosestPointsToPath([0 0; 10 0],{[0 1 0; 10 1 0]},0,1), 'all paths must be 3D'};
for ith_call = 1:size(wrong_calls,1)
    errorMessage = '';
    try
        wrong_calls{ith_call,1}();
    catch ME
        errorMessage = ME.message;
    end
    assert(contains(errorMessage,wrong_calls{ith_call,2}));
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
fprintf(1,'Figure: 8XXXXXX: Demo of fast mode cases\n');

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: Demo of fast mode, empty figNum\n',figNum);
figure(figNum); close(figNum);


% Setup
central_path = [-2 1; 1 4; 3 2; 5 2; 6 3; 7 2];

nearby_path = [-1 0.5; 0.5 2; 1.5 2; 3 0.5; 4 3; 5 4; 6 3; 7 1];

clear cellArrayOfPaths
cellArrayOfPaths{1} = nearby_path;
flag_yaw = 0;
flag_3D = 0;

% Calculate the closest point and distance on the nearby path
[closestXs,closestYs,closestZs,closestYaws] = ...
    fcn_Path_findClosestPointsToPath(central_path,cellArrayOfPaths,flag_yaw,flag_3D,([]));

% Check variable types
assert(isnumeric(closestXs));
assert(isnumeric(closestYs));
assert(isnumeric(closestZs));
assert(isnumeric(closestYaws));

% Check variable sizes
NreferenceTraversal = length(central_path(:,1));
assert(isequal(size(closestXs),[NreferenceTraversal 1]));
assert(isequal(size(closestYs),[NreferenceTraversal 1]));
assert(isequal(size(closestZs),[NreferenceTraversal 1]));
assert(isequal(size(closestYaws),[NreferenceTraversal 1]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: Demo of fast mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);


% Setup
central_path = [-2 1; 1 4; 3 2; 5 2; 6 3; 7 2];

nearby_path = [-1 0.5; 0.5 2; 1.5 2; 3 0.5; 4 3; 5 4; 6 3; 7 1];

clear cellArrayOfPaths
cellArrayOfPaths{1} = nearby_path;
flag_yaw = 0;
flag_3D = 0;

% Calculate the closest point and distance on the nearby path
[closestXs,closestYs,closestZs,closestYaws] = ...
    fcn_Path_findClosestPointsToPath(central_path,cellArrayOfPaths,flag_yaw,flag_3D,(-1));

% Check variable types
assert(isnumeric(closestXs));
assert(isnumeric(closestYs));
assert(isnumeric(closestZs));
assert(isnumeric(closestYaws));

% Check variable sizes
NreferenceTraversal = length(central_path(:,1));
assert(isequal(size(closestXs),[NreferenceTraversal 1]));
assert(isequal(size(closestYs),[NreferenceTraversal 1]));
assert(isequal(size(closestZs),[NreferenceTraversal 1]));
assert(isequal(size(closestYaws),[NreferenceTraversal 1]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: Fast mode comparisons\n',figNum);
figure(figNum);
close(figNum);


% Setup
central_path = [-2 1; 1 4; 3 2; 5 2; 6 3; 7 2];

nearby_path = [-1 0.5; 0.5 2; 1.5 2; 3 0.5; 4 3; 5 4; 6 3; 7 1];

clear cellArrayOfPaths
cellArrayOfPaths{1} = nearby_path;
flag_yaw = 0;
flag_3D = 0;

Niterations = 100;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    [closestXs,closestYs,closestZs,closestYaws] = ...
        fcn_Path_findClosestPointsToPath(central_path,cellArrayOfPaths,flag_yaw,flag_3D,([]));

end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    [closestXs,closestYs,closestZs,closestYaws] = ...
        fcn_Path_findClosestPointsToPath(central_path,cellArrayOfPaths,flag_yaw,flag_3D,(-1));

end
fast_method = toc;

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

% Plot results as bar chart
figure(373737);
clf;
hold on;

X = categorical({'Normal mode','Fast mode'});
X = reordercats(X,{'Normal mode','Fast mode'}); % Forces bars to appear in this exact order, not alphabetized
Y = [slow_method fast_method ]*1000/Niterations;
bar(X,Y)
ylabel('Execution time (Milliseconds)')


% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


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



%% BUG case 90001 - several paths of equal length
% These stopped with an error before the 2026_12_26 fix
[closestXs, closestYs] = fcn_Path_findClosestPointsToPath([0 0; 10 0],{[0 1; 10 1],[0 2; 10 2]});
assert(isequal(closestXs,[0 0; 10 10]) && isequal(closestYs,[1 2; 1 2]));
[closestXs, closestYs] = fcn_Path_findClosestPointsToPath([0 0; 3 0; 10 0],{[0 1; 5 1; 10 1],[0 2; 8 2; 10 2]});
assert(max(abs(closestXs - [0 0; 3 3; 10 10]),[],'all')<1E-12 && isequal(closestYs,[1 2; 1 2; 1 2]));

%% BUG case 90002 - yaw on 3D paths does not include the slope
% It was 0.7854 on the climb before the 2026_12_26 fix
climbing_path = [0 0 0; 10 0 0; 20 0 10];
[closestXs, ~, closestZs, closestYaws] = fcn_Path_findClosestPointsToPath([15 1 0; 16 1 0],{climbing_path},1,0);
assert(max(abs(closestXs - [15; 16]))<1E-10 && max(abs(closestZs - [5; 6]))<1E-10 && max(abs(closestYaws))<1E-10);

%% BUG case 90003 - flag_3D = 1 finds the closest point by the 3D distance
% This stopped with "not yet implemented" before the 2026_12_26 fix. On a
% 3-4-5 ramp, a point 5 m above its start is closest to a place 3 m up.
figNum = 90003;
fprintf(1,'Figure: %.0f: closest points in 3D\n',figNum);
figure(figNum); clf;
[closestXs, closestYs, closestZs] = fcn_Path_findClosestPointsToPath([0 0 5; 1 0 5],{[0 0 0; 40 0 30]},0,1,figNum);
assert(max(abs([closestXs(1) closestYs(1) closestZs(1)] - [2.4 0 1.8]))<1E-10);

%% BUG case 90004 - several 3D paths that climb at different places
% The reference climbs over its first 100 m, the paths beside it over their
% last 100 m. Before the 2026_12_27 fix, the search was in the wrong part of
% the paths: at X = 100, it found X = 119.
X = (0:200)';
reference3D = [X 0*X 0.75*min(X,100)];
beside3D    = [X 0*X+1 0.75*max(X-100,0)];
[closestXs, closestYs, closestZs] = fcn_Path_findClosestPointsToPath(reference3D,{beside3D, beside3D});
assert(max(abs(closestXs - [X X]),[],'all')<1E-9 && max(abs(closestYs - 1),[],'all')<1E-9);
assert(max(abs(closestZs - beside3D(:,[3 3])),[],'all')<1E-9);

%% BUG case 90005 - a 2D and a 3D path together
% This stopped with an error before the 2026_12_27 fix. The 2D path has 0 as
% its height
[~, ~, closestZs] = fcn_Path_findClosestPointsToPath([0 0; 5 0; 10 0],{[0 1 4; 10 1 6], [0 2; 10 2]});
assert(max(abs(closestZs - [4 0; 5 0; 6 0]),[],'all')<1E-9);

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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%§
