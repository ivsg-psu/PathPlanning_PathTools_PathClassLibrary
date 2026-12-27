% script_test_fcn_Path_findIntersectionsBetweenPaths.m
% This is a script to exercise the function: fcn_Path_findIntersectionsBetweenPaths
% This function was written on 2020_11_14 by S. Brennan
% Questions or comments? sbrennan@psu.edu

% Revision history:
% 2021_01_23:
% - first write of the code
% 2025_07_01 - S. Brennan
% - Removed traversal input type and replaced with cell array of paths
% - Renamed function from fcn_Path_findIntersectionsBetweenTraversals
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Case 90101 now expects the height of a 3D path 1, which was left out
% - Added cases 90102 and 90103, for the heights of 3D paths
% 2026_12_27 by S. Brennan (drafted with Claude)
% - Added TEST case 29001, for inputs that no case had tried

close all;


% FORMAT:
% [intersection_points,...
%     s_coordinates_in_path_1,...
%     s_coordinates_in_path_2] = ...
%     fcn_Path_findIntersectionsBetweenPaths(...
%     path_1,...
%     path_2, ...
%     figNum)

%% BASIC example 1 - perpendicular lines, intersection in middle
figNum = 10001;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;


% Create a dummy path and convert it to path_1
path_1 = [0 0; 10 0];


% Create a dummy path and convert it to path_2
path_2 = [5 -5; 5 5];


% Calculate the function output
[intersection_points,...
    s_coordinates_in_path_1,...
    s_coordinates_in_path_2] = ...
    fcn_Path_findIntersectionsBetweenPaths(...
    path_1,...
    path_2, ...
    figNum);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

print_results(intersection_points,s_coordinates_in_path_1,s_coordinates_in_path_2);


%% BASIC example 2 - perpendicular lines, intersection in middle
figNum = 10002;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;


% Create a dummy path and convert it to path_1
path_1 = [0 0; 10 0];


% Create a dummy path and convert it to path_2
path_2 = [5 -1; 5 1];


% Calculate the function output
[intersection_points,...
    s_coordinates_in_path_1,...
    s_coordinates_in_path_2] = ...
    fcn_Path_findIntersectionsBetweenPaths(...
    path_1,...
    path_2, ...
    figNum);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

print_results(intersection_points,s_coordinates_in_path_1,s_coordinates_in_path_2);


%% BASIC example 3 - parallel lines, no intersection
figNum = 3;

% Create a dummy path and convert it to path_1
path_1 = [0 0; 10 0];


% Create a dummy path and convert it to path_2
path_2 = [0 5; 10 5];



% Calculate the function output
[intersection_points,...
    s_coordinates_in_path_1,...
    s_coordinates_in_path_2] = ...
    fcn_Path_findIntersectionsBetweenPaths(...
    path_1,...
    path_2, ...
    figNum);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

print_results(intersection_points,s_coordinates_in_path_1,s_coordinates_in_path_2);


%% BASIC example 4 - two crossings of 2 onto 1
figNum = 4;

% Create a dummy path and convert it to path_1
path_1 = [0 0; 7 2];


% Create a dummy path and convert it to path_2
path_2 = [0 -1; 2 2;  5 -3];



% Calculate the function output
[intersection_points,...
    s_coordinates_in_path_1,...
    s_coordinates_in_path_2] = ...
    fcn_Path_findIntersectionsBetweenPaths(...
    path_1,...
    path_2, ...
    figNum);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

print_results(intersection_points,s_coordinates_in_path_1,s_coordinates_in_path_2);


%% BASIC example 3 - two crossings of 1 onto 2
figNum = 10003;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;


% Create a dummy path and convert it to path_1
path_1 = [0 -1; 2 2;  5 -3];


% Create a dummy path and convert it to path_2
path_2 = [0 0; 7 2];



% Calculate the function output
[intersection_points,...
    s_coordinates_in_path_1,...
    s_coordinates_in_path_2] = ...
    fcn_Path_findIntersectionsBetweenPaths(...
    path_1,...
    path_2, ...
    figNum);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

print_results(intersection_points,s_coordinates_in_path_1,s_coordinates_in_path_2);


%% BASIC example - intersection at vertex of one traversal
figNum = 10004;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

% Create a dummy path and convert it to path_1
path_1 = [0 2; 7 2];


% Create a dummy path and convert it to path_2
path_2 = [0 -1; 2 2;  5 -3];



% Calculate the function output
[intersection_points,...
    s_coordinates_in_path_1,...
    s_coordinates_in_path_2] = ...
    fcn_Path_findIntersectionsBetweenPaths(...
    path_1,...
    path_2, ...
    figNum);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

print_results(intersection_points,s_coordinates_in_path_1,s_coordinates_in_path_2);


%% BASIC example - intersection at vertex of both traversals
figNum = 10005;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

% Create a dummy path and convert it to path_1
path_1 = [2 0; 2 2; 7 2];


% Create a dummy path and convert it to path_2
path_2 = [0 -1; 2 2;  5 -3];



% Calculate the function output
[intersection_points,...
    s_coordinates_in_path_1,...
    s_coordinates_in_path_2] = ...
    fcn_Path_findIntersectionsBetweenPaths(...
    path_1,...
    path_2, ...
    figNum);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

print_results(intersection_points,s_coordinates_in_path_1,s_coordinates_in_path_2);


%% BASIC example - intersection at both ends of one traversal
figNum = 10006;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;


% Create a dummy path and convert it to path_1
path_1 = [1 0.5; 3 0.5];


% Create a dummy path and convert it to path_2
path_2 = [0 -1; 2 2;  4 -1];



% Calculate the function output
[intersection_points,...
    s_coordinates_in_path_1,...
    s_coordinates_in_path_2] = ...
    fcn_Path_findIntersectionsBetweenPaths(...
    path_1,...
    path_2, ...
    figNum);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

print_results(intersection_points,s_coordinates_in_path_1,s_coordinates_in_path_2);


%% BASIC example - intersection at both ends of one traversal with two vertices
figNum = 10007;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

% Create a dummy path and convert it to path_1
path_1 = [0 1; 1 0.5; 3 0.5; 3.5 1];


% Create a dummy path and convert it to path_2
path_2 = [0 -1; 2 2;  4 -1];



% Calculate the function output
[intersection_points,...
    s_coordinates_in_path_1,...
    s_coordinates_in_path_2] = ...
    fcn_Path_findIntersectionsBetweenPaths(...
    path_1,...
    path_2, ...
    figNum);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

print_results(intersection_points,s_coordinates_in_path_1,s_coordinates_in_path_2);

%% BASIC example - Loop of traversal 1 over same point twice
figNum = 10008;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

% Create a dummy path and convert it to path_1
path_1 = [0 1; 2 0; 2 1; 0 0];


% Create a dummy path and convert it to path_2
path_2 = [0 -1; 2 2;  4 -1];



% Calculate the function output
[intersection_points,...
    s_coordinates_in_path_1,...
    s_coordinates_in_path_2] = ...
    fcn_Path_findIntersectionsBetweenPaths(...
    path_1,...
    path_2, ...
    figNum);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

print_results(intersection_points,s_coordinates_in_path_1,s_coordinates_in_path_2);


%% BASIC example - Loop of traversal 2 over same point twice
figNum = 10009;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;


% Create a dummy path and convert it to path_1
path_1 = [0 -1; 2 2;  4 -1];


% Create a dummy path and convert it to path_2
path_2 = [0 1; 2 0; 2 1; 0 0];



% Calculate the function output
[intersection_points,...
    s_coordinates_in_path_1,...
    s_coordinates_in_path_2] = ...
    fcn_Path_findIntersectionsBetweenPaths(...
    path_1,...
    path_2, ...
    figNum);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

print_results(intersection_points,s_coordinates_in_path_1,s_coordinates_in_path_2);


%% BASIC example - Traversal 2 is on top of traversal 1 for an area
figNum = 10010;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;


% Create a dummy path and convert it to path_1
path_1 = [0 0; 8 2];


% Create a dummy path and convert it to path_2
path_2 = [1 1; 2 0.5; 4 1; 5 3];



% Calculate the function output
[intersection_points,...
    s_coordinates_in_path_1,...
    s_coordinates_in_path_2] = ...
    fcn_Path_findIntersectionsBetweenPaths(...
    path_1,...
    path_2, ...
    figNum);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

print_results(intersection_points,s_coordinates_in_path_1,s_coordinates_in_path_2);

%% BASIC example - Traversal 1 is on top of traversal 2 for an area
figNum = 10011;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

% Create a dummy path and convert it to path_1
path_1 = [1 1; 2 0.5; 4 1; 5 3];


% Create a dummy path and convert it to path_2
path_2 = [0 0; 8 2];



% Calculate the function output
[intersection_points,...
    s_coordinates_in_path_1,...
    s_coordinates_in_path_2] = ...
    fcn_Path_findIntersectionsBetweenPaths(...
    path_1,...
    path_2, ...
    figNum);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

print_results(intersection_points,s_coordinates_in_path_1,s_coordinates_in_path_2);


%% BASIC example - Traversal 2 is on top of traversal 1 for two areas
figNum = 10012;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;


% Create a dummy path and convert it to path_1
path_1 = [0 0; 8 2];


% Create a dummy path and convert it to path_2
path_2 = [1 1; 2 0.5; 4 1; 5 3; 6 1.5; 7 1.75; 9 1];



% Calculate the function output
[intersection_points,...
    s_coordinates_in_path_1,...
    s_coordinates_in_path_2] = ...
    fcn_Path_findIntersectionsBetweenPaths(...
    path_1,...
    path_2, ...
    figNum);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

print_results(intersection_points,s_coordinates_in_path_1,s_coordinates_in_path_2);

%% BASIC example - Traversal 1 is on top of traversal 2 for two areas
figNum = 10013;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;


% Create a dummy path and convert it to path_1
path_1 = [1 1; 2 0.5; 4 1; 5 3; 6 1.5; 7 1.75; 9 1];


% Create a dummy path and convert it to path_2
path_2 = [0 0; 8 2];



% Calculate the function output
[intersection_points,...
    s_coordinates_in_path_1,...
    s_coordinates_in_path_2] = ...
    fcn_Path_findIntersectionsBetweenPaths(...
    path_1,...
    path_2, ...
    figNum);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

print_results(intersection_points,s_coordinates_in_path_1,s_coordinates_in_path_2);

%% BASIC example - Traversal 1 is same as Traversal 2 for many segments
figNum = 10014;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;


% Create a dummy path and convert it to path_1
path_1 = [1 1; 2 0.5; 4 1; 5 3; 6 1.5; 7 1.75; 9 1];


% Create a dummy path and convert it to path_2
path_2 = [1 1; 2 0.5; 4 1; 5 3; 6 1.5; 7 1.75; 9 1; 10 0];



% Calculate the function output
[intersection_points,...
    s_coordinates_in_path_1,...
    s_coordinates_in_path_2] = ...
    fcn_Path_findIntersectionsBetweenPaths(...
    path_1,...
    path_2, ...
    figNum);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

print_results(intersection_points,s_coordinates_in_path_1,s_coordinates_in_path_2);



%% TEST case 29001 - an intersection exactly on a repeated point
path_with_repeat = [0 0; 5 0; 5 0; 10 0];
crossing_path = [5 -1; 5 1];
assert(isequal(unique(fcn_Path_findIntersectionsBetweenPaths(path_with_repeat,crossing_path),'rows'),[5 0]));
assert(isequal(unique(fcn_Path_findIntersectionsBetweenPaths(crossing_path,path_with_repeat),'rows'),[5 0]));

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

% Create a dummy path and convert it to path_1
path_1 = [0 0; 7 2];


% Create a dummy path and convert it to path_2
path_2 = [0 -1; 2 2;  5 -3];



% Calculate the function output
[intersection_points,...
    s_coordinates_in_path_1,...
    s_coordinates_in_path_2] = ...
    fcn_Path_findIntersectionsBetweenPaths(...
    path_1,...
    path_2, ...
    []);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: Demo of fast mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% Create a dummy path and convert it to path_1
path_1 = [0 0; 7 2];


% Create a dummy path and convert it to path_2
path_2 = [0 -1; 2 2;  5 -3];



% Calculate the function output
[intersection_points,...
    s_coordinates_in_path_1,...
    s_coordinates_in_path_2] = ...
    fcn_Path_findIntersectionsBetweenPaths(...
    path_1,...
    path_2, ...
    -1);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: Fast mode comparisons\n',figNum);
figure(figNum);
close(figNum);

% Create a dummy path and convert it to path_1
path_1 = [0 0; 7 2];


% Create a dummy path and convert it to path_2
path_2 = [0 -1; 2 2;  5 -3];



Niterations = 100;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    [intersection_points,...
        s_coordinates_in_path_1,...
        s_coordinates_in_path_2] = ...
        fcn_Path_findIntersectionsBetweenPaths(...
        path_1,...
        path_2, ...
        []);
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    [intersection_points,...
        s_coordinates_in_path_1,...
        s_coordinates_in_path_2] = ...
        fcn_Path_findIntersectionsBetweenPaths(...
        path_1,...
        path_2, ...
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



%% BUG case 90101 - 3D paths, and repeated points
% Both stopped with an error before the 2026_12_26 fix. The second path is a
% 3-4-5 ramp, crossed halfway: at a station of 5, measured along the slope.
[points, s_1, s_2] = fcn_Path_findIntersectionsBetweenPaths([4 -3 0; 4 3 0],[0 0 0; 8 0 6]);
assert(max(abs([points s_1 s_2] - [4 0 0 3 5]))<1E-12);
[points, s_1, s_2] = fcn_Path_findIntersectionsBetweenPaths([4 -3; 4 -3; 4 3],[0 0; 0 0; 8 0; 8 0]);
assert(max(abs([points s_1 s_2] - [4 0 3 4]))<1E-12);

%% BUG case 90102 - 3D paths that cross at different heights, as at a bridge
% The heights were left out before the 2026_12_27 change. Path 1 is crossed
% halfway up its first segment (length 5, from height 0 to 3). Path 2 is a
% ramp (length 10, from height 10 to 16) that is crossed at its middle.
path_1 = [0 0 0; 4 0 3; 8 0 3];
path_2 = [2 -4 10; 2 4 16];
[points, s_1, s_2] = fcn_Path_findIntersectionsBetweenPaths(path_1,path_2);
assert(max(abs([points s_1 s_2] - [2 0 1.5 2.5 5]))<1E-12);

% The height of path 2, found from its station as the header says
height_2 = interp1(fcn_Path_calcPathStation(path_2,-1), path_2(:,3), s_2);
assert(abs(height_2 - 13)<1E-12);

% The height is that of path 1, so it is given only if path 1 is 3D
assert(isequal(size(fcn_Path_findIntersectionsBetweenPaths(path_1,path_2(:,1:2))),[1 3]));
assert(isequal(size(fcn_Path_findIntersectionsBetweenPaths(path_1(:,1:2),path_2)),[1 2]));

% No crossing: the results are empty, as in 2D
assert(isempty(fcn_Path_findIntersectionsBetweenPaths(path_1,[0 5 0; 8 5 0])));

%% BUG case 90103 - level 3D paths give the same rows, in the same order, as 2D
% Path 1 crosses path 2 several times, also at corners, and lies on top of it
path_1 = [0 0; 10 0; 10 5; 5 5; 5 -5; 0 -5; 0 5];
path_2 = [-2 0; 3 0; 5 0; 12 3; 5 3; 5 -5; -2 -5];
[points_2D, s_1_2D, s_2_2D] = fcn_Path_findIntersectionsBetweenPaths(path_1,path_2);
[points_3D, s_1_3D, s_2_3D] = fcn_Path_findIntersectionsBetweenPaths([path_1 7*ones(7,1)],[path_2 9*ones(7,1)]);
assert(size(points_2D,1)>4);
assert(isequal(points_3D(:,1:2),points_2D) && isequal(s_1_3D,s_1_2D) && isequal(s_2_3D,s_2_2D));
assert(all(points_3D(:,3)==7));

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
function print_results(intersection_points,s_coordinates_in_path_1,s_coordinates_in_path_2)
if 1==0
    N_chars = 25;


    % Print the header
    header_1_str = sprintf('%s','Intersection ID');
    fixed_header_1_str = fcn_DebugTools_debugPrintStringToNCharacters(header_1_str,N_chars);
    header_2_str = sprintf('%s','Location X');
    fixed_header_2_str = fcn_DebugTools_debugPrintStringToNCharacters(header_2_str,N_chars);
    header_3_str = sprintf('%s','Location Y');
    fixed_header_3_str = fcn_DebugTools_debugPrintStringToNCharacters(header_3_str,N_chars);
    header_4_str = sprintf('%s','s-coord in traversal 1');
    fixed_header_4_str = fcn_DebugTools_debugPrintStringToNCharacters(header_4_str,N_chars);
    header_5_str = sprintf('%s','s-coord in traversal 2');
    fixed_header_5_str = fcn_DebugTools_debugPrintStringToNCharacters(header_5_str,N_chars);

    fprintf(1,'\n\n%s %s %s %s %s\n',...
        fixed_header_1_str,...
        fixed_header_2_str,...
        fixed_header_3_str,...
        fixed_header_4_str,...
        fixed_header_5_str);

    % Print the results
    if ~isempty(intersection_points)
        for ith_intersection =1:length(intersection_points(:,1))
            results_1_str = sprintf('%.0d',ith_intersection);
            fixed_results_1_str = fcn_DebugTools_debugPrintStringToNCharacters(results_1_str,N_chars);
            results_2_str = sprintf('%.2f',intersection_points(ith_intersection,1));
            fixed_results_2_str = fcn_DebugTools_debugPrintStringToNCharacters(results_2_str,N_chars);
            results_3_str = sprintf('%.2f',intersection_points(ith_intersection,2));
            fixed_results_3_str = fcn_DebugTools_debugPrintStringToNCharacters(results_3_str,N_chars);
            results_4_str = sprintf('%.2f',s_coordinates_in_path_1(ith_intersection));
            fixed_results_4_str = fcn_DebugTools_debugPrintStringToNCharacters(results_4_str,N_chars);
            results_5_str = sprintf('%.2f',s_coordinates_in_path_2(ith_intersection));
            fixed_results_5_str = fcn_DebugTools_debugPrintStringToNCharacters(results_5_str,N_chars);

            fprintf(1,'%s %s %s %s %s\n',...
                fixed_results_1_str,...
                fixed_results_2_str,...
                fixed_results_3_str,...
                fixed_results_4_str,...
                fixed_results_5_str);

            %         fprintf(1,'\t\t%.0d \t\t\t\t %.2f \t\t\t %.2f \t\t\t\t %.2f \t\t\t\t\t %.2f\n',...
            %             ith_intersection,...
            %             intersection_points(ith_intersection,1),...
            %             intersection_points(ith_intersection,2),...
            %             s_coordinates_in_path_1(ith_intersection),...
            %             s_coordinates_in_path_2(ith_intersection));

        end % Ends for loop
    end % Ends check to see if isempty
end
end % Ends function

