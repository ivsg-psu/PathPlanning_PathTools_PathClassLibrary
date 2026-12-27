% script_test_fcn_Path_fillRandomPathsAboutPath.m
% Tests fcn_Path_fillRandomPathsAboutPath
       
% Revision history:
% 2021_01_03
% - first write of the code
% 2021_01_07
% - cleared up function calls for traversals vs paths
% 2021_01_09
% - cleared up a few function names in the script
% 2025_07_01 - S. Brennan
% - Removed traversal input type and replaced with cell array of paths
% 2026_12_26 - S. Brennan (drafted with Claude)
% - Added BUG cases 90001 and 90002
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Added BUG cases 90003 and 90004, for 3D reference paths
% - Changed BUG case 90001: a 3D reference path now gives a 3D path
close all





%% Test case: basic call for one trajectory
figNum = 10001;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

% Fill in sample paths (as a starter)
paths_array = fcn_Path_fillSamplePaths;



emtpy_value = [];

random_paths = ...
    fcn_Path_fillRandomPathsAboutPath(paths_array{1},...
    emtpy_value,... % (std_deviation),...
    emtpy_value,... % (num_paths),...
    emtpy_value,... % (num_points),...
    emtpy_value,... % (flag_generate_random_stations),...
    emtpy_value,... % (spatial_smoothness),...
    figNum);

% Check variable types
assert(iscell(random_paths));

% Check variable sizes
NreferencePoints = length(paths_array{1}(:,1));
assert(length(random_paths)==1); %#ok<ISCL>
for ith_path = 1:length(random_paths)
    assert(isequal(size(random_paths{1}),[NreferencePoints 2]));
end

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% Test case: advanced call for one trajectory - specify figure
figNum = 10002;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

% Fill in sample paths (as a starter)
paths_array = fcn_Path_fillSamplePaths;
emtpy_value = [];

random_paths = ...
    fcn_Path_fillRandomPathsAboutPath(paths_array{1},...
    emtpy_value,... % (std_deviation),...
    emtpy_value,... % (num_paths),...
    emtpy_value,... % (num_points),...
    emtpy_value,... % (flag_generate_random_stations),...
    emtpy_value,... % (spatial_smoothness),...
    figNum);

% Check variable types
assert(iscell(random_paths));

% Check variable sizes
NreferencePoints = length(paths_array{1}(:,1));
assert(length(random_paths)==1); %#ok<ISCL>
for ith_path = 1:length(random_paths)
    assert(isequal(size(random_paths{1}),[NreferencePoints 2]));
end

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% Test case: use same station points
figNum = 10003;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;


% Fill in sample paths (as a starter)
paths_array = fcn_Path_fillSamplePaths;
emtpy_value = [];

flag_generate_random_stations = 0;
random_paths = ...
    fcn_Path_fillRandomPathsAboutPath(paths_array{1},...
    emtpy_value,... % (std_deviation),...
    emtpy_value,... % (num_paths),...
    emtpy_value,... % (num_points),...
    flag_generate_random_stations,... % (flag_generate_random_stations),...
    emtpy_value,... % (spatial_smoothness),...
    figNum);

% Check variable types
assert(iscell(random_paths));

% Check variable sizes
NreferencePoints = length(paths_array{1}(:,1));
assert(length(random_paths)==1); %#ok<ISCL>
for ith_path = 1:length(random_paths)
    assert(isequal(size(random_paths{1}),[NreferencePoints 2]));
end

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% Test case: show effects of spatial smoothness with many trajectories
figNum = 10004;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

% Fill in sample paths (as a starter)
paths_array = fcn_Path_fillSamplePaths;
emtpy_value = [];
flag_generate_random_stations = 0;
num_paths = 5;

subplot(2,2,1);
spatial_smoothness = 4;  % Units are meters
random_paths = ...
    fcn_Path_fillRandomPathsAboutPath(paths_array{1},...
    emtpy_value,... % (std_deviation),...
    num_paths,... % (num_paths),...
    emtpy_value,... % (num_points),...
    flag_generate_random_stations,... % (flag_generate_random_stations),...
    spatial_smoothness,... % (spatial_smoothness),...
    figNum);
title('Spatial smoothness: 4 meters (below 3 generates warning)');

% Check variable types
assert(iscell(random_paths));

% Check variable sizes
NreferencePoints = length(paths_array{1}(:,1));
assert(length(random_paths)==num_paths); 
for ith_path = 1:length(random_paths)
    assert(isequal(size(random_paths{1}),[NreferencePoints 2]));
end

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

subplot(2,2,2);
spatial_smoothness = 8;  % Units are meters
random_paths = ...
    fcn_Path_fillRandomPathsAboutPath(paths_array{1},...
    emtpy_value,... % (std_deviation),...
    num_paths,... % (num_paths),...
    emtpy_value,... % (num_points),...
    flag_generate_random_stations,... % (flag_generate_random_stations),...
    spatial_smoothness,... % (spatial_smoothness),...
    figNum);
title(sprintf('Spatial smoothness: %.0d meters',spatial_smoothness));

% Check variable types
assert(iscell(random_paths));

% Check variable sizes
NreferencePoints = length(paths_array{1}(:,1));
assert(length(random_paths)==num_paths); 
for ith_path = 1:length(random_paths)
    assert(isequal(size(random_paths{1}),[NreferencePoints 2]));
end

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

subplot(2,2,3);
spatial_smoothness = 20;  % Units are meters
random_paths = ...
    fcn_Path_fillRandomPathsAboutPath(paths_array{1},...
    emtpy_value,... % (std_deviation),...
    num_paths,... % (num_paths),...
    emtpy_value,... % (num_points),...
    flag_generate_random_stations,... % (flag_generate_random_stations),...
    spatial_smoothness,... % (spatial_smoothness),...
    figNum);
title(sprintf('Spatial smoothness: %.0d meters',spatial_smoothness));
% Check variable types
assert(iscell(random_paths));

% Check variable sizes
NreferencePoints = length(paths_array{1}(:,1));
assert(length(random_paths)==num_paths); 
for ith_path = 1:length(random_paths)
    assert(isequal(size(random_paths{1}),[NreferencePoints 2]));
end

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

subplot(2,2,4);
spatial_smoothness = 40;  % Units are meters
random_paths = ...
    fcn_Path_fillRandomPathsAboutPath(paths_array{1},...
    emtpy_value,... % (std_deviation),...
    num_paths,... % (num_paths),...
    emtpy_value,... % (num_points),...
    flag_generate_random_stations,... % (flag_generate_random_stations),...
    spatial_smoothness,... % (spatial_smoothness),...
    figNum);
title(sprintf('Spatial smoothness: %.0d meters',spatial_smoothness));
% Check variable types
assert(iscell(random_paths));

% Check variable sizes
NreferencePoints = length(paths_array{1}(:,1));
assert(length(random_paths)==num_paths); 
for ith_path = 1:length(random_paths)
    assert(isequal(size(random_paths{1}),[NreferencePoints 2]));
end

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% Test case: show effects of standard deviation
figNum = 10005;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;


% Fill in sample paths (as a starter)
paths_array = fcn_Path_fillSamplePaths;
emtpy_value = [];
flag_generate_random_stations = 0;
num_paths = 5;
spatial_smoothness = 7;  % Units are meters

subplot(3,1,1)
std_deviation = 1;  % Units are meters
random_paths = ...
    fcn_Path_fillRandomPathsAboutPath(paths_array{1},...
    std_deviation,... % (std_deviation),...
    num_paths,... % (num_paths),...
    emtpy_value,... % (num_points),...
    flag_generate_random_stations,... % (flag_generate_random_stations),...
    spatial_smoothness,... % (spatial_smoothness),...
    figNum);
title(sprintf('Standard deviation: %.0d meters',std_deviation));

% Check variable types
assert(iscell(random_paths));

% Check variable sizes
NreferencePoints = length(paths_array{1}(:,1));
assert(length(random_paths)==num_paths); 
for ith_path = 1:length(random_paths)
    assert(isequal(size(random_paths{1}),[NreferencePoints 2]));
end

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

subplot(3,1,2)
std_deviation = 2;  % Units are meters
random_paths = ...
    fcn_Path_fillRandomPathsAboutPath(paths_array{1},...
    std_deviation,... % (std_deviation),...
    num_paths,... % (num_paths),...
    emtpy_value,... % (num_points),...
    flag_generate_random_stations,... % (flag_generate_random_stations),...
    spatial_smoothness,... % (spatial_smoothness),...
    figNum);
title(sprintf('Standard deviation: %.0d meters',std_deviation));

% Check variable types
assert(iscell(random_paths));

% Check variable sizes
NreferencePoints = length(paths_array{1}(:,1));
assert(length(random_paths)==num_paths); 
for ith_path = 1:length(random_paths)
    assert(isequal(size(random_paths{1}),[NreferencePoints 2]));
end

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));



subplot(3,1,3)
std_deviation = 5;  % Units are meters
random_paths = ...
    fcn_Path_fillRandomPathsAboutPath(paths_array{1},...
    std_deviation,... % (std_deviation),...
    num_paths,... % (num_paths),...
    emtpy_value,... % (num_points),...
    flag_generate_random_stations,... % (flag_generate_random_stations),...
    spatial_smoothness,... % (spatial_smoothness),...
    figNum);
title(sprintf('Standard deviation: %.0d meters',std_deviation));

% Check variable types
assert(iscell(random_paths));

% Check variable sizes
NreferencePoints = length(paths_array{1}(:,1));
assert(length(random_paths)==num_paths); 
for ith_path = 1:length(random_paths)
    assert(isequal(size(random_paths{1}),[NreferencePoints 2]));
end

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));



%% Test case: show effects of num_points
figNum = 10006;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

% Fill in sample paths (as a starter)
paths_array = fcn_Path_fillSamplePaths;
emtpy_value = [];
flag_generate_random_stations = 1;
num_paths = 5;
spatial_smoothness = 10;  % Units are meters

subplot(3,1,1);
num_points = 10;
random_paths = ...
    fcn_Path_fillRandomPathsAboutPath(paths_array{1},...
    emtpy_value,... % (std_deviation),...
    num_paths,... % (num_paths),...
    num_points,... % (num_points),...
    flag_generate_random_stations,... % (flag_generate_random_stations),...
    spatial_smoothness,... % (spatial_smoothness),...
    figNum);
title(sprintf('num points: %.0d',num_points));

% Check variable types
assert(iscell(random_paths));

% Check variable sizes
NreferencePoints = num_points; %length(paths_array{1}(:,1));
assert(length(random_paths)==num_paths); 
for ith_path = 1:length(random_paths)
    assert(isequal(size(random_paths{1}),[NreferencePoints 2]));
end

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));



subplot(3,1,2);
num_points = 50;
random_paths = ...
    fcn_Path_fillRandomPathsAboutPath(paths_array{1},...
    emtpy_value,... % (std_deviation),...
    num_paths,... % (num_paths),...
    num_points,... % (num_points),...
    flag_generate_random_stations,... % (flag_generate_random_stations),...
    spatial_smoothness,... % (spatial_smoothness),...
    figNum);
title(sprintf('num points: %.0d',num_points));

% Check variable types
assert(iscell(random_paths));

% Check variable sizes
NreferencePoints = num_points; %length(paths_array{1}(:,1));
assert(length(random_paths)==num_paths); 
for ith_path = 1:length(random_paths)
    assert(isequal(size(random_paths{1}),[NreferencePoints 2]));
end

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


subplot(3,1,3);
num_points = 200;
random_paths = ...
    fcn_Path_fillRandomPathsAboutPath(paths_array{1},...
    emtpy_value,... % (std_deviation),...
    num_paths,... % (num_paths),...
    num_points,... % (num_points),...
    flag_generate_random_stations,... % (flag_generate_random_stations),...
    spatial_smoothness,... % (spatial_smoothness),...
    figNum);
title(sprintf('num points: %.0d',num_points));

% Check variable types
assert(iscell(random_paths));

% Check variable sizes
NreferencePoints = num_points; %length(paths_array{1}(:,1));
assert(length(random_paths)==num_paths); 
for ith_path = 1:length(random_paths)
    assert(isequal(size(random_paths{1}),[NreferencePoints 2]));
end

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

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
% Fill in sample paths (as a starter)
paths_array = fcn_Path_fillSamplePaths;



emtpy_value = [];

random_paths = ...
    fcn_Path_fillRandomPathsAboutPath(paths_array{1},...
    emtpy_value,... % (std_deviation),...
    emtpy_value,... % (num_paths),...
    emtpy_value,... % (num_points),...
    emtpy_value,... % (flag_generate_random_stations),...
    emtpy_value,... % (spatial_smoothness),...
    []);

% Check variable types
assert(iscell(random_paths));

% Check variable sizes
NreferencePoints = length(paths_array{1}(:,1));
assert(length(random_paths)==1); %#ok<ISCL>
for ith_path = 1:length(random_paths)
    assert(isequal(size(random_paths{1}),[NreferencePoints 2]));
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: Demo of fast mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% Fill in sample paths (as a starter)
paths_array = fcn_Path_fillSamplePaths;
emtpy_value = [];

random_paths = ...
    fcn_Path_fillRandomPathsAboutPath(paths_array{1},...
    emtpy_value,... % (std_deviation),...
    emtpy_value,... % (num_paths),...
    emtpy_value,... % (num_points),...
    emtpy_value,... % (flag_generate_random_stations),...
    emtpy_value,... % (spatial_smoothness),...
    -1);

% Check variable types
assert(iscell(random_paths));

% Check variable sizes
NreferencePoints = length(paths_array{1}(:,1));
assert(length(random_paths)==1); %#ok<ISCL>
for ith_path = 1:length(random_paths)
    assert(isequal(size(random_paths{1}),[NreferencePoints 2]));
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: Fast mode comparisons\n',figNum);
figure(figNum);
close(figNum);

% Fill in sample paths (as a starter)
paths_array = fcn_Path_fillSamplePaths;
emtpy_value = [];

Niterations = 20;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    random_paths = ...
        fcn_Path_fillRandomPathsAboutPath(paths_array{1},...
        emtpy_value,... % (std_deviation),...
        emtpy_value,... % (num_paths),...
        emtpy_value,... % (num_points),...
        emtpy_value,... % (flag_generate_random_stations),...
        emtpy_value,... % (spatial_smoothness),...
        []);
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    random_paths = ...
        fcn_Path_fillRandomPathsAboutPath(paths_array{1},...
        emtpy_value,... % (std_deviation),...
        emtpy_value,... % (num_paths),...
        emtpy_value,... % (num_points),...
        emtpy_value,... % (flag_generate_random_stations),...
        emtpy_value,... % (spatial_smoothness),...
        -1);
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



%% BUG case 90001 - references that gave NaN or stopped with an error
% Before the 2026_12_26 fix: straight (NaN), 2 to 6 points, 3D, and
% num_points given while the reference's own stations are used
straightPath = [(0:10:100)' zeros(11,1)];
random_paths = fcn_Path_fillRandomPathsAboutPath(straightPath);
assert(~any(isnan(random_paths{1}),'all') && max(abs(random_paths{1}(:,2)))<1E-12);
for Npoints = 2:7
    random_paths = fcn_Path_fillRandomPathsAboutPath([(1:Npoints)'*50 mod((1:Npoints)',2)],1,3);
    for ith_path = 1:3
        assert(isequal(size(random_paths{ith_path}),[Npoints 2]) && ~any(isnan(random_paths{ith_path}),'all'));
    end
end
random_paths = fcn_Path_fillRandomPathsAboutPath([straightPath straightPath(:,1)/10],1);
assert(isequal(size(random_paths{1}),[11 3]) && ~any(isnan(random_paths{1}),'all'));
random_paths = fcn_Path_fillRandomPathsAboutPath(straightPath,1,1,20,0);
assert(isequal(size(random_paths{1}),[11 2]));

%% BUG case 90002 - all points move sideways, also near the start and end
% Before the 2026_12_26 fix, offsets near the ends moved points along the
% path, which gave a hook there. Beside a straight path along X, sideways
% offsets leave X unchanged, whether its own stations are used or random ones.
straightPath = [(0:10:100)' zeros(11,1)];
random_paths = fcn_Path_fillRandomPathsAboutPath(straightPath,1,5,[],0);
for ith_path = 1:5
    assert(max(abs(random_paths{ith_path}(:,1) - straightPath(:,1)))<1E-10);
end
random_paths = fcn_Path_fillRandomPathsAboutPath(straightPath,1,5,200,1);
for ith_path = 1:5
    X_values = random_paths{ith_path}(:,1);
    assert(all(diff(X_values)>=-1E-10) && abs(X_values(1))<1E-10 && abs(X_values(end)-100)<1E-10);
end

%% BUG case 90003 - a sloped 3D reference path keeps its heights
% Before the 2026_12_27 fix, the heights were left out. The path climbs 3
% meters over its first 4 meters of X, then is level. As seen from above it
% is a straight line along X, so swerving changes only Y, and the height at
% any X is 3/4 of X, but no more than 3
slopedPath = [0 0 0; 4 0 3; 8 0 3];
random_paths = fcn_Path_fillRandomPathsAboutPath(slopedPath,1,3,[],0); % At the vertices
for ith_path = 1:3
    assert(max(abs(random_paths{ith_path}(:,[1 3]) - [0 0; 4 3; 8 3]),[],'all')<1E-10);
end
random_paths = fcn_Path_fillRandomPathsAboutPath(slopedPath,1,3,50,1); % At random stations
for ith_path = 1:3
    assert(isequal(size(random_paths{ith_path}),[50 3]));
    assert(max(abs(random_paths{ith_path}(:,3) - min(3,0.75*random_paths{ith_path}(:,1))))<1E-10);
    assert(std(random_paths{ith_path}(:,2))>0.1); % It does swerve
end

%% BUG case 90004 - a level 3D reference gives the same XY as a 2D one
paths_array = fcn_Path_fillSamplePaths;
path2D = paths_array{1};
Npoints = length(path2D(:,1));
oldRandomState = rng;
for flag_generate_random_stations = 0:1
    rng(7); % The same random numbers for both calls
    random_paths_2D = fcn_Path_fillRandomPathsAboutPath(path2D,2,3,[],flag_generate_random_stations,10);
    rng(7);
    random_paths_level = fcn_Path_fillRandomPathsAboutPath([path2D 7*ones(Npoints,1)],2,3,[],flag_generate_random_stations,10);
    for ith_path = 1:3
        assert(isequal(random_paths_level{ith_path}(:,1:2),random_paths_2D{ith_path}));
        assert(max(abs(random_paths_level{ith_path}(:,3) - 7))<1E-10);
    end
end
rng(oldRandomState);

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
