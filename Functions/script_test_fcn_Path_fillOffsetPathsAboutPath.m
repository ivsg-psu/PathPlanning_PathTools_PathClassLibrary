% script_test_fcn_Path_fillOffsetPathsAboutPath
% Tests fcn_Path_fillOffsetPathsAboutPath
       
% Revision history:
% 2021_01_24
% - first write of the code
% 2025_07_01 - S. Brennan
% - removed traversal type to convert function to path type, using
% OffsetTraversalsABoutTraversal as template
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Added BUG cases 90001 and 90002, for 3D reference paths

close all


%% Test case: basic call for one trajectory
% NOTE: the function itself does not plot since not given a figure number
figNum = 10001;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

% Fill in sample paths (as a starter)
paths_array = fcn_Path_fillSamplePaths;

offsets = 2; 
offset_paths = fcn_Path_fillOffsetPathsAboutPath(paths_array{1}, offsets, [], figNum);

% Check variable types
assert(iscell(offset_paths));

% Check variable sizes
NreferencePoints = length(paths_array{1}(:,1));
Noffsets = length(offsets);
assert(isequal(length(offset_paths),Noffsets));
for ith_path = 1:Noffsets
    assert(isequal(size(offset_paths{ith_path}),[NreferencePoints 2]));
end

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% Test case: basic call for one trajectory - specify figure
figNum = 10002;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

% Fill in sample paths (as a starter)
paths_array = fcn_Path_fillSamplePaths;

offsets = 2; 
flag_rounding_type = [];
offset_paths = fcn_Path_fillOffsetPathsAboutPath(paths_array{1}, offsets, flag_rounding_type, figNum);

% Check variable types
assert(iscell(offset_paths));

% Check variable sizes
NreferencePoints = length(paths_array{1}(:,1));
Noffsets = length(offsets);
assert(isequal(length(offset_paths),Noffsets));
for ith_path = 1:Noffsets
    assert(isequal(size(offset_paths{ith_path}),[NreferencePoints 2]));
end

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% Test case: basic call for two trajectories 
figNum = 10003;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;


% Fill in sample paths (as a starter)
paths_array = fcn_Path_fillSamplePaths;

% Pick first path 1s paths_array{1} structure


offsets = [2; -2]; 
flag_rounding_type = [];
offset_paths = fcn_Path_fillOffsetPathsAboutPath(paths_array{1}, offsets,  flag_rounding_type, figNum);

% Check variable types
assert(iscell(offset_paths));

% Check variable sizes
NreferencePoints = length(paths_array{1}(:,1));
Noffsets = length(offsets);
assert(isequal(length(offset_paths),Noffsets));
for ith_path = 1:Noffsets
    assert(isequal(size(offset_paths{ith_path}),[NreferencePoints 2]));
end

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% Test case: show how "pinching" can happen
figNum = 10004;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;


% Fill in sample paths (as a starter)
paths_array = fcn_Path_fillSamplePaths;

flag_rounding_type = [];
% Grab the "curve" of the path
path_curve = paths_array{1}(13:20,:);
offsets = (-10:1:10)'; 
offset_paths = fcn_Path_fillOffsetPathsAboutPath(paths_array{1}, offsets, flag_rounding_type,  figNum);
axis equal;

% Check variable types
assert(iscell(offset_paths));

% Check variable sizes
NreferencePoints = length(paths_array{1}(:,1));
Noffsets = length(offsets);
assert(isequal(length(offset_paths),Noffsets));
for ith_path = 1:Noffsets
    assert(isequal(size(offset_paths{ith_path}),[NreferencePoints 2]));
end

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% Test case: Show how offsets can link lane markers
figNum = 10005;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;


% Fill in sample paths (as a starter)
paths_array = fcn_Path_fillSamplePaths;

flag_rounding_type = [];
paths_incurve = paths_array{1}(30:end,:);
path2 = [30 10; 25 44];

offsets = 2; 
offset_paths = fcn_Path_fillOffsetPathsAboutPath(paths_incurve, offsets, flag_rounding_type,  figNum);

offsets_2 = [2; -2]; 
offset_traversal_2 = fcn_Path_fillOffsetPathsAboutPath(path2, offsets_2, flag_rounding_type,  figNum);

% % Find intersections
% [right_intersection_points,...
%     ~,...
%     ~] = ...
%     fcn_Path_findIntersectionsBetweenTraversals(...
%     offset_paths.traversal{1},...
%     offset_traversal_2.traversal{1});
% plot(right_intersection_points(:,1),right_intersection_points(:,2),'ro','Markersize',10);
% 
% [left_intersection_points,...
%     ~,...
%     ~] = ...
%     fcn_Path_findIntersectionsBetweenTraversals(...
%     offset_paths.traversal{1},...
%     offset_traversal_2.traversal{2});
% plot(left_intersection_points(:,1),left_intersection_points(:,2),'bo','Markersize',10);
% title('Illustration of how to use offsets to link lane edge designations');


% Check variable types
assert(iscell(offset_paths));

% Check variable sizes
NreferencePoints = length(paths_incurve(:,1));
Noffsets = length(offsets);
assert(isequal(length(offset_paths),Noffsets));
for ith_path = 1:Noffsets
    assert(isequal(size(offset_paths{ith_path}),[NreferencePoints 2]));
end

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% Demonstration of effect of flag_rounding_type
figNum = 10006;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

angles = (-45:45)'*pi/180;
path = 20*[cos(angles) sin(angles)];

offsets = [2; -2]; 

for flag_rounding_type = 1:4
    subplot(2,2,flag_rounding_type);
    hold on;
    grid on;
    axis equal;
    offset_paths = fcn_Path_fillOffsetPathsAboutPath(path, offsets, flag_rounding_type,  figNum);
    title(sprintf('flag_rounding_type: %.0d',flag_rounding_type),'Interpreter','none');
end
sgtitle('Effect of flag_rounding_type','Interpreter','none');


% Check variable types
assert(iscell(offset_paths));

% Check variable sizes
NreferencePoints = length(path(:,1));
Noffsets = length(offsets);
assert(isequal(length(offset_paths),Noffsets));
for ith_path = 1:Noffsets
    assert(isequal(size(offset_paths{ith_path}),[NreferencePoints 2]));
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

% Pick first path 1s paths_array{1} structure


offsets = [2; -2]; 
flag_rounding_type = [];
offset_paths = fcn_Path_fillOffsetPathsAboutPath(paths_array{1}, offsets,  flag_rounding_type, []);


% Check variable types
assert(iscell(offset_paths));

% Check variable sizes
NreferencePoints = length(paths_array{1}(:,1));
Noffsets = length(offsets);
assert(isequal(length(offset_paths),Noffsets));
for ith_path = 1:Noffsets
    assert(isequal(size(offset_paths{ith_path}),[NreferencePoints 2]));
end

% Make sure plot opened up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: Demo of fast mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% Fill in sample paths (as a starter)
paths_array = fcn_Path_fillSamplePaths;

% Pick first path 1s paths_array{1} structure


offsets = [2; -2]; 
flag_rounding_type = [];
offset_paths = fcn_Path_fillOffsetPathsAboutPath(paths_array{1}, offsets,  flag_rounding_type, -1);


% Check variable types
assert(iscell(offset_paths));

% Check variable sizes
NreferencePoints = length(paths_array{1}(:,1));
Noffsets = length(offsets);
assert(isequal(length(offset_paths),Noffsets));
for ith_path = 1:Noffsets
    assert(isequal(size(offset_paths{ith_path}),[NreferencePoints 2]));
end

% Make sure plot opened up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: Fast mode comparisons\n',figNum);
figure(figNum);
close(figNum);

% Fill in sample paths (as a starter)
paths_array = fcn_Path_fillSamplePaths;

% Pick first path 1s paths_array{1} structure


offsets = [2; -2]; 
flag_rounding_type = [];

Niterations = 20;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    offset_paths = fcn_Path_fillOffsetPathsAboutPath(paths_array{1}, offsets,  flag_rounding_type, []);

end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    offset_paths = fcn_Path_fillOffsetPathsAboutPath(paths_array{1}, offsets,  flag_rounding_type, -1);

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


close all


% %% Test case: basic call for one trajectory
% % NOTE: the function itself does not plot since not given a figure number
% figNum = 10001;
% fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
% figure(figNum); clf;
% 
% % Fill in sample paths (as a starter)
% paths_array = fcn_Path_fillSamplePaths;
% 
% % Pick first path 1s paths_array{1} structure
% 
% 
% offsets = 2; 
% offset_paths = fcn_Path_fillOffsetPathsAboutPath(paths_array{1}, offsets, [], figNum);
% 
% % Check variable types
% assert(isstruct(offset_paths));
% assert(isfield(offset_paths,'traversal'));
% assert(isfield(offset_paths.traversal{1},'X'))
% assert(isfield(offset_paths.traversal{1},'Y'))
% assert(isfield(offset_paths.traversal{1},'Z'))
% assert(isfield(offset_paths.traversal{1},'Diff'))
% assert(isfield(offset_paths.traversal{1},'Station'))
% assert(isfield(offset_paths.traversal{1},'Yaw'))
% 
% % Check variable sizes
% NreferencePoints = length(paths_array{1}.X);
% Noffsets = length(offsets);
% assert(isequal(length(offset_paths.traversal),Noffsets));
% assert(isequal(size(offset_paths.traversal{1}.X),[NreferencePoints 1]));
% assert(isequal(size(offset_paths.traversal{1}.Y),[NreferencePoints 1]));
% assert(isequal(size(offset_paths.traversal{1}.Z),[NreferencePoints 1]));
% assert(isequal(size(offset_paths.traversal{1}.Diff),[NreferencePoints 2]));
% assert(isequal(size(offset_paths.traversal{1}.Station),[NreferencePoints 1]));
% assert(isequal(size(offset_paths.traversal{1}.Yaw),[NreferencePoints-1 1]));
% 
% % Make sure plot opened up
% assert(isequal(get(gcf,'Number'),figNum));
% 
% %% Test case: basic call for one trajectory - specify figure
% figNum = 10002;
% fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
% figure(figNum); clf;
% 
% % Fill in sample paths (as a starter)
% paths_array = fcn_Path_fillSamplePaths;
% 
% % Pick first path 1s paths_array{1} structure
% 
% 
% offsets = 2; 
% flag_rounding_type = [];
% offset_paths = fcn_Path_fillOffsetPathsAboutPath(paths_array{1}, offsets, flag_rounding_type, figNum); %#ok<*NASGU>
% 
% % Check variable types
% assert(isstruct(offset_paths));
% assert(isfield(offset_paths,'traversal'));
% assert(isfield(offset_paths.traversal{1},'X'))
% assert(isfield(offset_paths.traversal{1},'Y'))
% assert(isfield(offset_paths.traversal{1},'Z'))
% assert(isfield(offset_paths.traversal{1},'Diff'))
% assert(isfield(offset_paths.traversal{1},'Station'))
% assert(isfield(offset_paths.traversal{1},'Yaw'))
% 
% % Check variable sizes
% NreferencePoints = length(paths_array{1}.X);
% Noffsets = length(offsets);
% assert(isequal(length(offset_paths.traversal),Noffsets));
% assert(isequal(size(offset_paths.traversal{1}.X),[NreferencePoints 1]));
% assert(isequal(size(offset_paths.traversal{1}.Y),[NreferencePoints 1]));
% assert(isequal(size(offset_paths.traversal{1}.Z),[NreferencePoints 1]));
% assert(isequal(size(offset_paths.traversal{1}.Diff),[NreferencePoints 2]));
% assert(isequal(size(offset_paths.traversal{1}.Station),[NreferencePoints 1]));
% assert(isequal(size(offset_paths.traversal{1}.Yaw),[NreferencePoints-1 1]));
% 
% % Make sure plot opened up
% assert(isequal(get(gcf,'Number'),figNum));
% 
% %% Test case: basic call for two trajectories 
% figNum = 10003;
% fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
% figure(figNum); clf;
% 
% 
% % Fill in sample paths (as a starter)
% paths_array = fcn_Path_fillSamplePaths;
% 
% % Pick first path 1s paths_array{1} structure
% 
% 
% offsets = [2; -2]; 
% flag_rounding_type = [];
% offset_paths = fcn_Path_fillOffsetPathsAboutPath(paths_array{1}, offsets,  flag_rounding_type, figNum);
% 
% % Check variable types
% assert(isstruct(offset_paths));
% assert(isfield(offset_paths,'traversal'));
% assert(isfield(offset_paths.traversal{1},'X'))
% assert(isfield(offset_paths.traversal{1},'Y'))
% assert(isfield(offset_paths.traversal{1},'Z'))
% assert(isfield(offset_paths.traversal{1},'Diff'))
% assert(isfield(offset_paths.traversal{1},'Station'))
% assert(isfield(offset_paths.traversal{1},'Yaw'))
% 
% % Check variable sizes
% NreferencePoints = length(paths_array{1}.X);
% Noffsets = length(offsets);
% assert(isequal(length(offset_paths.traversal),Noffsets));
% assert(isequal(size(offset_paths.traversal{1}.X),[NreferencePoints 1]));
% assert(isequal(size(offset_paths.traversal{1}.Y),[NreferencePoints 1]));
% assert(isequal(size(offset_paths.traversal{1}.Z),[NreferencePoints 1]));
% assert(isequal(size(offset_paths.traversal{1}.Diff),[NreferencePoints 2]));
% assert(isequal(size(offset_paths.traversal{1}.Station),[NreferencePoints 1]));
% assert(isequal(size(offset_paths.traversal{1}.Yaw),[NreferencePoints-1 1]));
% 
% % Make sure plot opened up
% assert(isequal(get(gcf,'Number'),figNum));
% 
% %% Test case: show how "pinching" can happen
% figNum = 10004;
% fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
% figure(figNum); clf;
% 
% 
% % Fill in sample paths (as a starter)
% paths_array = fcn_Path_fillSamplePaths;
% 
% % Pick first path 1s paths_array{1} structure
% 
% 
% flag_rounding_type = [];
% % Grab the "curve" of the path
% paths_array{1} = fcn_Path_convertPathToTraversalStructure(paths_array{1}(13:20,:));
% offsets = (-10:1:10)'; 
% offset_paths = fcn_Path_fillOffsetPathsAboutPath(paths_array{1}, offsets, flag_rounding_type,  figNum);
% axis equal;
% 
% % Check variable types
% assert(isstruct(offset_paths));
% assert(isfield(offset_paths,'traversal'));
% assert(isfield(offset_paths.traversal{1},'X'))
% assert(isfield(offset_paths.traversal{1},'Y'))
% assert(isfield(offset_paths.traversal{1},'Z'))
% assert(isfield(offset_paths.traversal{1},'Diff'))
% assert(isfield(offset_paths.traversal{1},'Station'))
% assert(isfield(offset_paths.traversal{1},'Yaw'))
% 
% % Check variable sizes
% NreferencePoints = length(paths_array{1}.X);
% Noffsets = length(offsets);
% assert(isequal(length(offset_paths.traversal),Noffsets));
% assert(isequal(size(offset_paths.traversal{1}.X),[NreferencePoints 1]));
% assert(isequal(size(offset_paths.traversal{1}.Y),[NreferencePoints 1]));
% assert(isequal(size(offset_paths.traversal{1}.Z),[NreferencePoints 1]));
% assert(isequal(size(offset_paths.traversal{1}.Diff),[NreferencePoints 2]));
% assert(isequal(size(offset_paths.traversal{1}.Station),[NreferencePoints 1]));
% assert(isequal(size(offset_paths.traversal{1}.Yaw),[NreferencePoints-1 1]));
% 
% % Make sure plot opened up
% assert(isequal(get(gcf,'Number'),figNum));
% 
% %% Test case: Show how offsets can link lane markers
% figNum = 10005;
% fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
% figure(figNum); clf;
% 
% 
% % Fill in sample paths (as a starter)
% paths_array = fcn_Path_fillSamplePaths;
% 
% % Pick first path 1s paths_array{1} structure
% 
% 
% flag_rounding_type = [];
% paths_array{1} = fcn_Path_convertPathToTraversalStructure(paths_array{1}(30:end,:));
% path2 = [30 10; 25 44];
% second_traversal = fcn_Path_convertPathToTraversalStructure(path2);
% 
% offsets = 2; 
% offset_paths = fcn_Path_fillOffsetPathsAboutPath(paths_array{1}, offsets, flag_rounding_type,  figNum);
% 
% offsets_2 = [2; -2]; 
% offset_traversal_2 = fcn_Path_fillOffsetPathsAboutPath(second_traversal, offsets_2, flag_rounding_type,  figNum);
% 
% % Find intersections
% [right_intersection_points,...
%     ~,...
%     ~] = ...
%     fcn_Path_findIntersectionsBetweenTraversals(...
%     offset_paths.traversal{1},...
%     offset_traversal_2.traversal{1});
% plot(right_intersection_points(:,1),right_intersection_points(:,2),'ro','Markersize',10);
% 
% [left_intersection_points,...
%     ~,...
%     ~] = ...
%     fcn_Path_findIntersectionsBetweenTraversals(...
%     offset_paths.traversal{1},...
%     offset_traversal_2.traversal{2});
% plot(left_intersection_points(:,1),left_intersection_points(:,2),'bo','Markersize',10);
% title('Illustration of how to use offsets to link lane edge designations');
% 
% % Check variable types
% assert(isstruct(offset_paths));
% assert(isfield(offset_paths,'traversal'));
% assert(isfield(offset_paths.traversal{1},'X'))
% assert(isfield(offset_paths.traversal{1},'Y'))
% assert(isfield(offset_paths.traversal{1},'Z'))
% assert(isfield(offset_paths.traversal{1},'Diff'))
% assert(isfield(offset_paths.traversal{1},'Station'))
% assert(isfield(offset_paths.traversal{1},'Yaw'))
% 
% % Check variable sizes
% NreferencePoints = length(paths_array{1}.X);
% Noffsets = length(offsets);
% assert(isequal(length(offset_paths.traversal),Noffsets));
% assert(isequal(size(offset_paths.traversal{1}.X),[NreferencePoints 1]));
% assert(isequal(size(offset_paths.traversal{1}.Y),[NreferencePoints 1]));
% assert(isequal(size(offset_paths.traversal{1}.Z),[NreferencePoints 1]));
% assert(isequal(size(offset_paths.traversal{1}.Diff),[NreferencePoints 2]));
% assert(isequal(size(offset_paths.traversal{1}.Station),[NreferencePoints 1]));
% assert(isequal(size(offset_paths.traversal{1}.Yaw),[NreferencePoints-1 1]));
% 
% % Make sure plot opened up
% assert(isequal(get(gcf,'Number'),figNum));
% 
% 
% %% Demonstration of effect of flag_rounding_type
% figNum = 10006;
% fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
% figure(figNum); clf;
% 
% angles = (-45:45)'*pi/180;
% path = 20*[cos(angles) sin(angles)];
% 
% paths_array{1} = fcn_Path_convertPathToTraversalStructure(path);
% 
% offsets = [2; -2]; 
% 
% for flag_rounding_type = 1:4
%     subplot(2,2,flag_rounding_type);
%     hold on;
%     grid on;
%     axis equal;
%     offset_paths = fcn_Path_fillOffsetPathsAboutPath(paths_array{1}, offsets, flag_rounding_type,  figNum);
%     title(sprintf('flag_rounding_type: %.0d',flag_rounding_type),'Interpreter','none');
% end
% sgtitle('Effect of flag_rounding_type','Interpreter','none');
% 
% 
% % Check variable types
% assert(isstruct(offset_paths));
% assert(isfield(offset_paths,'traversal'));
% assert(isfield(offset_paths.traversal{1},'X'))
% assert(isfield(offset_paths.traversal{1},'Y'))
% assert(isfield(offset_paths.traversal{1},'Z'))
% assert(isfield(offset_paths.traversal{1},'Diff'))
% assert(isfield(offset_paths.traversal{1},'Station'))
% assert(isfield(offset_paths.traversal{1},'Yaw'))
% 
% % Check variable sizes
% NreferencePoints = length(paths_array{1}.X);
% Noffsets = length(offsets);
% assert(isequal(length(offset_paths.traversal),Noffsets));
% assert(isequal(size(offset_paths.traversal{1}.X),[NreferencePoints 1]));
% assert(isequal(size(offset_paths.traversal{1}.Y),[NreferencePoints 1]));
% assert(isequal(size(offset_paths.traversal{1}.Z),[NreferencePoints 1]));
% assert(isequal(size(offset_paths.traversal{1}.Diff),[NreferencePoints 2]));
% assert(isequal(size(offset_paths.traversal{1}.Station),[NreferencePoints 1]));
% assert(isequal(size(offset_paths.traversal{1}.Yaw),[NreferencePoints-1 1]));
% 
% % Make sure plot opened up
% assert(isequal(get(gcf,'Number'),figNum));
% 
% %% Fast Mode Tests
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% %
% %  ______        _     __  __           _        _______        _
% % |  ____|      | |   |  \/  |         | |      |__   __|      | |
% % | |__ __ _ ___| |_  | \  / | ___   __| | ___     | | ___  ___| |_ ___
% % |  __/ _` / __| __| | |\/| |/ _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% % | | | (_| \__ \ |_  | |  | | (_) | (_| |  __/    | |  __/\__ \ |_\__ \
% % |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|    |_|\___||___/\__|___/
% %
% %
% % See: http://patorjk.com/software/taag/#p=display&f=Big&t=Fast%20Mode%20Tests
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% % Figures start with 8
% 
% close all;
% fprintf(1,'Figure: 8XXXXXX: Demo of fast mode cases\n');
% 
% %% Basic example - NO FIGURE
% figNum = 80001;
% fprintf(1,'Figure: %.0f: Demo of fast mode, empty figNum\n',figNum);
% figure(figNum); close(figNum);
% 
% % Fill in sample paths (as a starter)
% paths_array = fcn_Path_fillSamplePaths;
% 
% % Pick first path 1s paths_array{1} structure
% 
% 
% offsets = [2; -2]; 
% flag_rounding_type = [];
% offset_paths = fcn_Path_fillOffsetPathsAboutPath(paths_array{1}, offsets,  flag_rounding_type, []);
% 
% % Check variable types
% assert(isstruct(offset_paths));
% assert(isfield(offset_paths,'traversal'));
% assert(isfield(offset_paths.traversal{1},'X'))
% assert(isfield(offset_paths.traversal{1},'Y'))
% assert(isfield(offset_paths.traversal{1},'Z'))
% assert(isfield(offset_paths.traversal{1},'Diff'))
% assert(isfield(offset_paths.traversal{1},'Station'))
% assert(isfield(offset_paths.traversal{1},'Yaw'))
% 
% % Check variable sizes
% NreferencePoints = length(paths_array{1}.X);
% Noffsets = length(offsets);
% assert(isequal(length(offset_paths.traversal),Noffsets));
% assert(isequal(size(offset_paths.traversal{1}.X),[NreferencePoints 1]));
% assert(isequal(size(offset_paths.traversal{1}.Y),[NreferencePoints 1]));
% assert(isequal(size(offset_paths.traversal{1}.Z),[NreferencePoints 1]));
% assert(isequal(size(offset_paths.traversal{1}.Diff),[NreferencePoints 2]));
% assert(isequal(size(offset_paths.traversal{1}.Station),[NreferencePoints 1]));
% assert(isequal(size(offset_paths.traversal{1}.Yaw),[NreferencePoints-1 1]));
% 
% % Make sure plot opened up
% figHandles = get(groot, 'Children');
% assert(~any(figHandles==figNum));
% 
% 
% %% Basic fast mode - NO FIGURE, FAST MODE
% figNum = 80002;
% fprintf(1,'Figure: %.0f: Demo of fast mode, figNum=-1\n',figNum);
% figure(figNum); close(figNum);
% 
% % Fill in sample paths (as a starter)
% paths_array = fcn_Path_fillSamplePaths;
% 
% % Pick first path 1s paths_array{1} structure
% 
% 
% offsets = [2; -2]; 
% flag_rounding_type = [];
% offset_paths = fcn_Path_fillOffsetPathsAboutPath(paths_array{1}, offsets,  flag_rounding_type, -1);
% 
% % Check variable types
% assert(isstruct(offset_paths));
% assert(isfield(offset_paths,'traversal'));
% assert(isfield(offset_paths.traversal{1},'X'))
% assert(isfield(offset_paths.traversal{1},'Y'))
% assert(isfield(offset_paths.traversal{1},'Z'))
% assert(isfield(offset_paths.traversal{1},'Diff'))
% assert(isfield(offset_paths.traversal{1},'Station'))
% assert(isfield(offset_paths.traversal{1},'Yaw'))
% 
% % Check variable sizes
% NreferencePoints = length(paths_array{1}.X);
% Noffsets = length(offsets);
% assert(isequal(length(offset_paths.traversal),Noffsets));
% assert(isequal(size(offset_paths.traversal{1}.X),[NreferencePoints 1]));
% assert(isequal(size(offset_paths.traversal{1}.Y),[NreferencePoints 1]));
% assert(isequal(size(offset_paths.traversal{1}.Z),[NreferencePoints 1]));
% assert(isequal(size(offset_paths.traversal{1}.Diff),[NreferencePoints 2]));
% assert(isequal(size(offset_paths.traversal{1}.Station),[NreferencePoints 1]));
% assert(isequal(size(offset_paths.traversal{1}.Yaw),[NreferencePoints-1 1]));
% 
% % Make sure plot opened up
% figHandles = get(groot, 'Children');
% assert(~any(figHandles==figNum));
% 
% 
% %% Compare speeds of pre-calculation versus post-calculation versus a fast variant
% figNum = 80003;
% fprintf(1,'Figure: %.0f: Fast mode comparisons\n',figNum);
% figure(figNum);
% close(figNum);
% 
% % Fill in sample paths (as a starter)
% paths_array = fcn_Path_fillSamplePaths;
% 
% % Pick first path 1s paths_array{1} structure
% 
% 
% offsets = [2; -2]; 
% flag_rounding_type = [];
% 
% Niterations = 20;
% 
% % Do calculation without pre-calculation
% tic;
% for ith_test = 1:Niterations
%     % Call the function
%     offset_paths = fcn_Path_fillOffsetPathsAboutPath(paths_array{1}, offsets,  flag_rounding_type, []);
% 
% end
% slow_method = toc;
% 
% % Do calculation with pre-calculation, FAST_MODE on
% tic;
% for ith_test = 1:Niterations
%     % Call the function
%     offset_paths = fcn_Path_fillOffsetPathsAboutPath(paths_array{1}, offsets,  flag_rounding_type, -1);
% 
% end
% fast_method = toc;
% 
% % Make sure plot did NOT open up
% figHandles = get(groot, 'Children');
% assert(~any(figHandles==figNum));
% 
% % Plot results as bar chart
% figure(373737);
% clf;
% hold on;
% 
% X = categorical({'Normal mode','Fast mode'});
% X = reordercats(X,{'Normal mode','Fast mode'}); % Forces bars to appear in this exact order, not alphabetized
% Y = [slow_method fast_method ]*1000/Niterations;
% bar(X,Y)
% ylabel('Execution time (Milliseconds)')
% 
% 
% % Make sure plot did NOT open up
% figHandles = get(groot, 'Children');
% assert(~any(figHandles==figNum));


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

%% BUG case 90001 - a sloped 3D reference path keeps its heights
% Before the 2026_12_27 fix, the heights were left out. The path climbs 3
% meters over its first segment, then is level. As seen from above it is a
% straight line along X, so an offset of 2 only changes Y, to the left
slopedPath = [0 0 0; 4 0 3; 8 0 3];
for flag_rounding_type = 1:3
    offset_paths = fcn_Path_fillOffsetPathsAboutPath(slopedPath, [2; -2], flag_rounding_type, []);
    assert(isequal(size(offset_paths),[2 1]));
    assert(max(abs(offset_paths{1} - [0  2 0; 4  2 3; 8  2 3]),[],'all')<1E-10);
    assert(max(abs(offset_paths{2} - [0 -2 0; 4 -2 3; 8 -2 3]),[],'all')<1E-10);
end

%% BUG case 90002 - 3D references give the same XY as 2D ones, plus heights
% The points are at the vertices of the reference path, so XY matches for a
% level path and for a hilly one
paths_array = fcn_Path_fillSamplePaths;
path2D = paths_array{1};
Npoints = length(path2D(:,1));
offsets = [2; -1.5];
offset_paths_2D = fcn_Path_fillOffsetPathsAboutPath(path2D, offsets);
offset_paths_level = fcn_Path_fillOffsetPathsAboutPath([path2D 7*ones(Npoints,1)], offsets);
hills = 3*sin((1:Npoints)'/4);
offset_paths_hilly = fcn_Path_fillOffsetPathsAboutPath([path2D hills], offsets);
for ith_path = 1:2
    assert(isequal(offset_paths_level{ith_path},[offset_paths_2D{ith_path} 7*ones(Npoints,1)]));
    assert(max(abs(offset_paths_hilly{ith_path} - [offset_paths_2D{ith_path} hills]),[],'all')<1E-9);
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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%§
