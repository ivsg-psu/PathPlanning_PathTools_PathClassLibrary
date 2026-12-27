% script_test_fcn_Path_findAveragePath
% Tests the function: fcn_Path_findAveragePath

% Revision history
% 2020_11_10
% - first write of the code
% 2021_01_07
% - lots of bug fixes as we demo for the team (lol)
% 2020_01_09
% - added more comments during clean-up
% 2021_12_27:
% - corrected dependencies in comments
% 2022_01_03:
% - corrected typos in comments
% - fixed a bug where the Z value is not defined in loop
% 2022_01_06:
% - refactored code, added weighted averaging to prevent iteration
% bouncing
% 2025_06_26 - Sean Brennan
% - restructured test script to use function call for data loading
% - added assertion testing
% 2025_07_01 - S. Brennan
% - Removed traversal input type and replaced with cell array of paths
% - Renamed function from fcn_Path_findAverageTraversalViaOrthoProjection
% 2025_08_02 - S. Brennan
% - In script_test_fcn_Path_findAveragePath
%   % * Removed some of the assertion testing
%   % * Some were broken from prior edits
% 2026_12_26 - S. Brennan (drafted with Claude)
% - Added BUG cases 90101 to 90103
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Changed BUG case 90103: 3D paths now give a 3D average
% - Added BUG cases 90104 to 90107, for the heights
% 2026_12_27 by S. Brennan (drafted with Claude)
% - Added TEST case 29001, for inputs that no case had tried


%      [path_average, closestXs, closestYs, closestDistances] = ...
%      fcn_Path_findAveragePath(...
%            data,
%            (reference_traversal),...
%            (num_iterations),
%            (weight_for_averaging),
%            (figNum));

close all;


%% BASIC call: showing path averaging via ortho projection (station interval too large)
figNum = 10001;
titleString = sprintf('BASIC call: showing path averaging via ortho projection (station interval too large)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Load data
cellArrayOfPaths = fcn_INTERNAL_loadData;
stationInterval = 5;
max_num_iterations = 10;
exit_tolerance = []; averaging_weights = [];

% Find path average
% FORMAT:
%     [path_average, closestXs, closestYs, closestDistances] = ...
%         fcn_Path_findAveragePath(cellArrayOfPaths,...
%                 (stationInterval),...
%                 (max_num_iterations),...
%                 (exit_tolerance),(averaging_weights),......
%                 (averaging_weights),...
%                 (figNum));
[path_average, closestXs, closestYs, closestDistances] = ...
    fcn_Path_findAveragePath(cellArrayOfPaths,...
    (stationInterval),...
    (max_num_iterations),...
    (exit_tolerance),(averaging_weights),......
    (figNum));

title(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(path_average));
assert(isnumeric(closestXs));
assert(isnumeric(closestYs));
assert(isnumeric(closestDistances));

% Check variable sizes
% NreferencePoints = 66;
% assert(isequal(size(path_average),[NreferencePoints 2]));
% assert(isequal(size(closestXs),[NreferencePoints length(cellArrayOfPaths)]));
% assert(isequal(size(closestYs),[NreferencePoints length(cellArrayOfPaths)]));
% assert(isequal(size(closestDistances),[NreferencePoints length(cellArrayOfPaths)]));

% Check  variable values
% Not possible - too many variables

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC call: adding more iterations
figNum = 10002;
titleString = sprintf('BASIC call: adding more iterations');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Load data
cellArrayOfPaths = fcn_INTERNAL_loadData;
stationInterval = 1;
max_num_iterations = 50;
exit_tolerance = .001;
averaging_weights = [];

% Find path average
% FORMAT:
%     [path_average, closestXs, closestYs, closestDistances] = ...
%         fcn_Path_findAveragePath(cellArrayOfPaths,...
%                 (stationInterval),...
%                 (max_num_iterations),...
%                 (exit_tolerance),(averaging_weights),......
%                 (figNum));
[path_average, closestXs, closestYs, closestDistances] = ...
    fcn_Path_findAveragePath(cellArrayOfPaths,...
    (stationInterval),...
    (max_num_iterations),...
    (exit_tolerance),(averaging_weights),......
    (figNum));

title(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(path_average));
assert(isnumeric(closestXs));
assert(isnumeric(closestYs));
assert(isnumeric(closestDistances));

% Check variable sizes
% (330 before the 2026_12_26 fix of fcn_Path_cleanPathFromForwardBackwardJogs.
% Where the average changed, near station 285, the paths' distances from it
% now average out better: within 0.21 m of zero, instead of 0.36 m)
NreferencePoints = 331;
assert(isequal(size(path_average),[NreferencePoints 2]));
assert(isequal(size(closestXs),[NreferencePoints length(cellArrayOfPaths)]));
assert(isequal(size(closestYs),[NreferencePoints length(cellArrayOfPaths)]));
assert(isequal(size(closestDistances),[NreferencePoints length(cellArrayOfPaths)]));

% Check  variable values
% Not possible - too many variables

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC call: show effect of weights
figNum = 10003;
titleString = sprintf('BASIC call: show effect of weights');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Load data
clear cellArrayOfPaths
cellArrayOfPaths = cell(2,1);
cellArrayOfPaths{1} = [0 0; 10 0];
cellArrayOfPaths{2} = [1 1; 8 1];
stationInterval = 1;
max_num_iterations = 10;
exit_tolerance = []; 
averaging_weights = [];

% Find path average
% FORMAT:
%     [path_average, closestXs, closestYs, closestDistances] = ...
%         fcn_Path_findAveragePath(cellArrayOfPaths,...
%                 (stationInterval),...
%                 (max_num_iterations),...
%                 (exit_tolerance),(averaging_weights),......
%                 (averaging_weights),...
%                 (figNum));
subplot(2,1,1)
[path_average, closestXs, closestYs, closestDistances] = ...
    fcn_Path_findAveragePath(cellArrayOfPaths,...
    (stationInterval),...
    (max_num_iterations),...
    (exit_tolerance),(averaging_weights),......
    (figNum));

title('Default weights', 'Interpreter','none');

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(path_average));
assert(isnumeric(closestXs));
assert(isnumeric(closestYs));
assert(isnumeric(closestDistances));

% Check variable sizes
NreferencePoints = 11;
assert(isequal(size(path_average),[NreferencePoints 2]));
assert(isequal(size(closestXs),[NreferencePoints length(cellArrayOfPaths)]));
assert(isequal(size(closestYs),[NreferencePoints length(cellArrayOfPaths)]));
assert(isequal(size(closestDistances),[NreferencePoints length(cellArrayOfPaths)]));

% Check  variable values
% Not possible - too many variables

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

subplot(2,1,2)
averaging_weights = [0.9; 0.1];
[path_average, closestXs, closestYs, closestDistances] = ...
    fcn_Path_findAveragePath(cellArrayOfPaths,...
    (stationInterval),...
    (max_num_iterations),...
    (exit_tolerance),(averaging_weights),......
    (figNum));

title('90% weight on first', 'Interpreter','none');

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(path_average));
assert(isnumeric(closestXs));
assert(isnumeric(closestYs));
assert(isnumeric(closestDistances));

% Check variable sizes
NreferencePoints = 11;
assert(isequal(size(path_average),[NreferencePoints 2]));
assert(isequal(size(closestXs),[NreferencePoints length(cellArrayOfPaths)]));
assert(isequal(size(closestYs),[NreferencePoints length(cellArrayOfPaths)]));
assert(isequal(size(closestDistances),[NreferencePoints length(cellArrayOfPaths)]));

% Check  variable values
% Not possible - too many variables

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% TEST case 29001 - wrong inputs give a clear message
% Each row: a call with a wrong input, and a part of the message it must give
wrong_calls = {
    @() fcn_Path_findAveragePath([0 0; 10 0]), 'must be a cell type';
    @() fcn_Path_findAveragePath({[0 0; 10 0],[0 1; 10 1]},0), 'stationInterval must be greater';
    @() fcn_Path_findAveragePath({[0 0; 10 0],[0 1; 10 1]},1,-1), 'must not be negative';
    @() fcn_Path_findAveragePath({[0 0; 10 0],[0 1; 10 1]},1,5,0), 'exit_tolerance must be greater';
    @() fcn_Path_findAveragePath({[0 0; 10 0],[0 1; 10 1]},1,5,0.1,[1 1 1]), 'same length as paths'};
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

% Load data
cellArrayOfPaths = fcn_INTERNAL_loadData;
stationInterval = 5;
max_num_iterations = 10;
exit_tolerance = []; averaging_weights = [];

% Find path average
% FORMAT:
%     [path_average, closestXs, closestYs, closestDistances] = ...
%         fcn_Path_findAveragePath(cellArrayOfPaths,...
%                 (stationInterval),...
%                 (max_num_iterations),...
%                 (exit_tolerance),(averaging_weights),......
%                 (figNum));
[path_average, closestXs, closestYs, closestDistances] = ...
    fcn_Path_findAveragePath(cellArrayOfPaths,...
    (stationInterval),...
    (max_num_iterations),...
    (exit_tolerance),(averaging_weights),......
    ([]));

% Check variable types
assert(isnumeric(path_average));
assert(isnumeric(closestXs));
assert(isnumeric(closestYs));
assert(isnumeric(closestDistances));

% Check variable sizes
% NreferencePoints = 66;
% assert(isequal(size(path_average),[NreferencePoints 2]));
% assert(isequal(size(closestXs),[NreferencePoints length(cellArrayOfPaths)]));
% assert(isequal(size(closestYs),[NreferencePoints length(cellArrayOfPaths)]));
% assert(isequal(size(closestDistances),[NreferencePoints length(cellArrayOfPaths)]));

% Check  variable values
% Not possible - too many variables

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: Demo of fast mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% Load data
cellArrayOfPaths = fcn_INTERNAL_loadData;
stationInterval = 5;
max_num_iterations = 10;
exit_tolerance = []; averaging_weights = [];

% Find path average
% FORMAT:
%     [path_average, closestXs, closestYs, closestDistances] = ...
%         fcn_Path_findAveragePath(cellArrayOfPaths,...
%                 (stationInterval),...
%                 (max_num_iterations),...
%                 (exit_tolerance),(averaging_weights),......
%                 (figNum));
[path_average, closestXs, closestYs, closestDistances] = ...
    fcn_Path_findAveragePath(cellArrayOfPaths,...
    (stationInterval),...
    (max_num_iterations),...
    (exit_tolerance),(averaging_weights),......
    (-1));

% Check variable types
assert(isnumeric(path_average));
assert(isnumeric(closestXs));
assert(isnumeric(closestYs));
assert(isnumeric(closestDistances));

% % Check variable sizes
% NreferencePoints = 66;
% assert(isequal(size(path_average),[NreferencePoints 2]));
% assert(isequal(size(closestXs),[NreferencePoints length(cellArrayOfPaths)]));
% assert(isequal(size(closestYs),[NreferencePoints length(cellArrayOfPaths)]));
% assert(isequal(size(closestDistances),[NreferencePoints length(cellArrayOfPaths)]));

% Check  variable values
% Not possible - too many variables

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: Fast mode comparisons\n',figNum);
figure(figNum);
close(figNum);

% Load data
cellArrayOfPaths = fcn_INTERNAL_loadData;
stationInterval = 5;
max_num_iterations = 10;
exit_tolerance = []; averaging_weights = [];

Niterations = 10;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    [path_average, closestXs, closestYs, closestDistances] = ...
        fcn_Path_findAveragePath(cellArrayOfPaths,...
        (stationInterval),...
        (max_num_iterations),...
        (exit_tolerance),(averaging_weights),......
        ([])); %#ok<ASGLU>
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    [path_average, closestXs, closestYs, closestDistances] = ...
        fcn_Path_findAveragePath(cellArrayOfPaths,...
        (stationInterval),...
        (max_num_iterations),...
        (exit_tolerance),(averaging_weights),......
        (-1)); %#ok<ASGLU>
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

%% BUG case: found during HSOV testing, 18 laps in Reber parking lot (default)
figNum = 90001;
titleString = sprintf('BUG case: found during HSOV testing, 18 laps in Reber parking lot (default)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Load data - 18 laps in Reber parking lot
load('testData1_fcn_Path_findAveragePath.mat','paths');

cellArrayOfPaths = paths;
stationInterval = 1;
max_num_iterations = 20;
exit_tolerance = .01;
averaging_weights = [];

% Find path average
% FORMAT:
%     [path_average, closestXs, closestYs, closestDistances] = ...
%         fcn_Path_findAveragePath(cellArrayOfPaths,...
%                 (stationInterval),...
%                 (max_num_iterations),...
%                 (exit_tolerance),(averaging_weights),......
%                 (figNum));
[path_average, closestXs, closestYs, closestDistances] = ...
    fcn_Path_findAveragePath(cellArrayOfPaths,...
    (stationInterval),...
    (max_num_iterations),...
    (exit_tolerance),(averaging_weights),......
    (figNum));

title(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(path_average));
assert(isnumeric(closestXs));
assert(isnumeric(closestYs));
assert(isnumeric(closestDistances));

% Check variable sizes
NreferencePoints = 183;
assert(isequal(size(path_average),[NreferencePoints 2]));
assert(isequal(size(closestXs),[NreferencePoints length(cellArrayOfPaths)]));
assert(isequal(size(closestYs),[NreferencePoints length(cellArrayOfPaths)]));
assert(isequal(size(closestDistances),[NreferencePoints length(cellArrayOfPaths)]));

% Check  variable values
% Not possible - too many variables

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%%%%%%%%%%%%%%%%%%%%%%%%%
% BUG case: found during HSOV testing, 18 laps in Reber parking lot (iterative)
figNum = 90002;
titleString = sprintf('BUG case: found during HSOV testing, 18 laps in Reber parking lot (iterative)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Load data - 18 laps in Reber parking lot
load('testData1_fcn_Path_findAveragePath.mat','paths');

cellArrayOfPaths = paths;
stationInterval = 1;
max_num_iterations = 20;
exit_tolerance = .01;
averaging_weights = -1;

% Find path average
% FORMAT:
%     [path_average, closestXs, closestYs, closestDistances] = ...
%         fcn_Path_findAveragePath(cellArrayOfPaths,...
%                 (stationInterval),...
%                 (max_num_iterations),...
%                 (exit_tolerance),(averaging_weights),......
%                 (figNum));
[path_average_iterative, closestXs, closestYs, closestDistances] = ...
    fcn_Path_findAveragePath(cellArrayOfPaths,...
    (stationInterval),...
    (max_num_iterations),...
    (exit_tolerance),(averaging_weights),......
    (figNum));

title(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(path_average_iterative));
assert(isnumeric(closestXs));
assert(isnumeric(closestYs));
assert(isnumeric(closestDistances));

% Check variable sizes
NreferencePoints = 183;
assert(isequal(size(path_average_iterative),[NreferencePoints 2]));
assert(isequal(size(closestXs),[NreferencePoints length(cellArrayOfPaths)]));
assert(isequal(size(closestYs),[NreferencePoints length(cellArrayOfPaths)]));
assert(isequal(size(closestDistances),[NreferencePoints length(cellArrayOfPaths)]));

% Check  variable values
% Not possible - too many variables

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

% Compare results
if 1==1
    figure(38383);
    clf;
    plot(path_average(:,1),path_average(:,2),'b.-','LineWidth',1);
    hold on;
    plot(path_average_iterative(:,1),path_average_iterative(:,2),'r.-','LineWidth',1);
    axis equal
    
    % Calculate the difference in path points. These may be large as this
    % is determined by interpolation.
    difference = sum((path_average - path_average_iterative).^2,2).^0.5;
    maxDifference = max(difference);

    % Calculate the transverse distance error. This should be small, on
    % order of the tolerance (1 cm)
    St_points = fcn_Path_convertXY2St(path_average,path_average_iterative);
    maxTransverse = max(St_points(:,2));
    disp(maxTransverse);
end

%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 90003;
fprintf(1,'Figure: %.0f: Comparison of normal versus iterative timing\n',figNum);
figure(figNum);
close(figNum);

% Load data - 18 laps in Reber parking lot
load('testData1_fcn_Path_findAveragePath.mat','paths');

cellArrayOfPaths = paths;
stationInterval = 1;
max_num_iterations = 20;
exit_tolerance = .01;

Niterations = 1;
averaging_weights = [];
% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    [path_average, closestXs, closestYs, closestDistances] = ...
        fcn_Path_findAveragePath(cellArrayOfPaths,...
        (stationInterval),...
        (max_num_iterations),...
        (exit_tolerance),(averaging_weights),......
        (-1));
end
slow_method = toc;

averaging_weights = -1;
% Do calculation with pre-calculation, ITERATIVE on
tic;
for ith_test = 1:Niterations
    % Call the function
    [path_average, closestXs, closestYs, closestDistances] = ...
        fcn_Path_findAveragePath(cellArrayOfPaths,...
        (stationInterval),...
        (max_num_iterations),...
        (exit_tolerance),(averaging_weights),......
        (-1));
end
fast_method = toc;

% Plot results as bar chart
figure(2343);
clf;
hold on;

X = categorical({'Normal mode','Iterative mode'});
X = reordercats(X,{'Normal mode','Iterative mode'}); % Forces bars to appear in this exact order, not alphabetized
Y = [slow_method fast_method ]/Niterations;
bar(X,Y)
ylabel('Execution time (Seconds)')


%% BUG case 90101 - the closest points and distances of each path
% These were always zero before the 2026_12_26 fix (bug B005). The average of
% two straight lines at Y = 0 and Y = 4 is at Y = 2. The first is 2 meters to
% its right (negative), the second 2 meters to its left.
two_paths = {[0 0; 100 0],[0 4; 100 4]};
[path_average, closestXs, closestYs, closestDistances] = fcn_Path_findAveragePath(two_paths,10,[],[],[],-1);
Npoints = length(path_average(:,1));
assert(max(abs(path_average(:,2)-2))<1E-6);
assert(max(abs(closestXs - path_average(:,1)*[1 1]),[],'all')<1E-6);
assert(max(abs(closestYs - ones(Npoints,1)*[0 4]),[],'all')<1E-6);
assert(max(abs(closestDistances - ones(Npoints,1)*[-2 2]),[],'all')<1E-6);

% A path more than 10 meters away is not found
[~, closestXs, ~, closestDistances] = fcn_Path_findAveragePath({[0 0; 100 0],[0 30; 100 30]},10,[],[],[],-1);
assert(all(isnan(closestXs),'all') && all(isnan(closestDistances),'all'));

%% BUG case 90102 - weights given as a row work as those given as a column
% Before the 2026_12_26 fix, a row weighted X and Y instead of the paths
two_paths = {[0 0; 100 0],[0 4; 100 4]};
average_column = fcn_Path_findAveragePath(two_paths,10,[],[],[0.25; 0.75],-1);
average_row    = fcn_Path_findAveragePath(two_paths,10,[],[],[0.25 0.75],-1);
assert(isequal(average_row,average_column));
assert(max(abs(average_row(end,:) - [100 3]))<1E-6);

%% BUG case 90103 - 3D paths give the same average as their XY
% These stopped with an error before the 2026_12_26 fix. Since 2026_12_27, the
% average of 3D paths has heights too, so only the XY columns are compared.
two_paths = {[0 0; 100 0],[0 4; 100 4]};
average_2D = fcn_Path_findAveragePath(two_paths,10,[],[],[],-1);
average_3D = fcn_Path_findAveragePath({[two_paths{1} [0; 5]],[two_paths{2} [1; 9]]},10,[],[],[],-1);
assert(isequal(average_2D,average_3D(:,1:2)));

% The same for three curved paths, and for all outputs
paths_2D = fcn_INTERNAL_loadData;
paths_3D = cell(3,1);
for ith_path = 1:3
    paths_3D{ith_path} = [paths_2D{ith_path} 0.1*paths_2D{ith_path}(:,1)];
end
[average_2D, Xs_2D, Ys_2D, distances_2D, Zs_2D] = fcn_Path_findAveragePath(paths_2D,5,10,[],[],-1);
[average_3D, Xs_3D, Ys_3D, distances_3D, Zs_3D] = fcn_Path_findAveragePath(paths_3D,5,10,[],[],-1);
assert(isequal(size(average_3D,2),3) && isequal(average_2D,average_3D(:,1:2)));
assert(isequaln({Xs_2D, Ys_2D, distances_2D},{Xs_3D, Ys_3D, distances_3D}));
assert(isempty(Zs_2D));
% These paths lie on a tilted plane, Z = 0.1*X, so their closest points do too
assert(isequal(isnan(Zs_3D),isnan(Xs_3D)));
assert(max(abs(Zs_3D - 0.1*Xs_3D),[],'all')<1E-6);

%% BUG case 90104 - the height of the average is the average of the heights
% One path climbs 3 meters over the first 4, then stays level. The other is
% level, at a height of 5. Halfway up, at X = 2, the first is at 1.5.
figNum = 90104;
figure(figNum); clf;
two_paths = {[0 0 0; 4 0 3; 8 0 3],[0 2 5; 4 2 5; 8 2 5]};
[path_average, ~, ~, closestDistances, closestZs] = fcn_Path_findAveragePath(two_paths,2,[],[],[],figNum);
assert(max(abs(closestZs - [0 5; 1.5 5; 3 5; 3 5; 3 5]),[],'all')<1E-6);
assert(max(abs(path_average - [0 1 2.5; 2 1 3.25; 4 1 4; 6 1 4; 8 1 4]),[],'all')<1E-6);
% The distances are as seen from above: 1 meter to each side
assert(max(abs(closestDistances - ones(5,1)*[-1 1]),[],'all')<1E-6);

% Asking for the average only gives the same
assert(isequal(path_average, fcn_Path_findAveragePath(two_paths,2,[],[],[],-1)));

%% BUG case 90105 - the heights are weighted as the paths are
% With weights of 1/4 and 3/4, the average is at Y = 1.5, and at a height of
% 0.25*3 + 0.75*5 = 4.5 where the first path is level
two_paths = {[0 0 0; 4 0 3; 8 0 3],[0 2 5; 4 2 5; 8 2 5]};
path_average = fcn_Path_findAveragePath(two_paths,2,[],[],[0.25 0.75],-1);
assert(max(abs(path_average(:,2) - 1.5))<1E-6);
assert(max(abs(path_average(:,3) - [3.75; 4.125; 4.5; 4.5; 4.5]))<1E-6);

% Averaging one path after the other (weights of -1): all count the same
path_average = fcn_Path_findAveragePath(two_paths,2,[],[],-1,-1);
assert(max(abs(path_average(:,3) - [2.5; 3.25; 4; 4; 4]))<1E-6);

%% BUG case 90106 - heights where paths are missing
% The second path is only there from X = 2 to X = 6. Elsewhere, the average
% has the height of the first path alone.
two_paths = {[0 0 0; 4 0 3; 8 0 3],[1.5 2 5; 6.5 2 5]};
[path_average, ~, ~, ~, closestZs] = fcn_Path_findAveragePath(two_paths,2,[],[],[],-1);
assert(isequal(isnan(closestZs),logical([0 1; 0 0; 0 0; 0 0; 0 1])));
assert(max(abs(path_average(:,3) - [0; 3.25; 4; 4; 3]))<1E-6);

% Paths more than 20 meters apart are not found from their average, so there
% are no heights to average
path_average = fcn_Path_findAveragePath({[0 0 1; 100 0 1],[0 30 3; 100 30 3]},10,[],[],[],-1);
assert(all(isnan(path_average(:,3))) && max(abs(path_average(:,2)-15))<1E-6);

%% BUG case 90107 - 2D and 3D paths together give a 2D average
two_paths = {[0 0 0; 4 0 3; 8 0 3],[0 2; 4 2; 8 2]};
[path_average, closestXs, ~, ~, closestZs] = fcn_Path_findAveragePath(two_paths,2,[],[],[],-1);
assert(max(abs(path_average - [0 1; 2 1; 4 1; 6 1; 8 1]),[],'all')<1E-6);
assert(isequal(size(closestXs),[5 2]) && isempty(closestZs));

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


%% fcn_INTERNAL_loadData
function paths_array = fcn_INTERNAL_loadData

% Fill in sample paths (as a starter)
temp = fcn_Path_fillSamplePaths;
paths_array = cell(3,1);
for ith_path = 1:3
    paths_array{ith_path,1} = temp{ith_path};
end

% % Convert paths to traversal structures
% clear data
% for i_Path = 1:3
%     traversal = fcn_Path_convertPathToTraversalStructure(paths_array{i_Path}, -1);
%     data.traversal{i_Path} = traversal;
% end
end % Ends fcn_INTERNAL_loadData
