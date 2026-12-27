%% script_demo_Path_walkthrough
% The examples of the old main demo, script_demo_Path, moved here when that
% script got the demo menu (2026_12_25). They show most functions of the
% library one after another. Since 2026_12_27 they use plain paths instead of
% the older traversal structures.
%
% How to run: first run script_demo_Path from the repo root (it puts this
% repo's folders on the path), then run this script. It opens many figures.
%
% This script was written on 2022_08_19 by S. Brennan
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Moved here from script_demo_Path, unchanged. For its earlier history,
%   % see Documents/Documentation_Path_ReleaseNotes.md
%
% 2026_12_27 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - All examples now use paths instead of traversals
% - The examples of station resampling were there twice, for a traversal and
%   % for a path: only the path is left
% - The averaging example now runs (it was switched off as too slow)

% TO-DO:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Show how to load sample paths, fcn_Path_fillSamplePaths  
% Call the function to fill in an array of "path" type
paths_array = fcn_Path_fillSamplePaths;

% We can even save one of these as a single "path"
single_path = paths_array{1};

%% Allow the user to self-select a path, fcn_Path_fillPathViaUserInputs
% fcn_Path_fillPathViaUserInputs
% A function for the user to click on the figure to generate XY path.
% Points are collected and plotted until the user double clicks. If the
% user right-clicks anywhere in the plot, the last point is deleted. Once
% the user double-clicks, the results are output from the function.
%
% FORMAT: 
%
%      pathXY = fcn_Path_fillPathViaUserInputs(fig_num)

%% Show how to calculate the relative angle changes between path segments, fcn_Path_calcDiffAnglesBetweenPathSegments
% Avoids the use of atan function since this breaks near -180 degree point

% Pick the first path
paths_array = fcn_Path_fillSamplePaths;
paths_to_check = paths_array{1};
fig_num = 11111;
diff_angles = fcn_Path_calcDiffAnglesBetweenPathSegments(paths_to_check,fig_num);


%% Show how to calculate the yaw angles along a path, fcn_Path_calcYawFromPathSegments

% Basic call with one path
fig_num = 22222;
yaw_angles = fcn_Path_calcYawFromPathSegments(paths_to_check,fig_num); %#ok<*NASGU>


% Multiple paths
for i_path = 1:length(paths_array)
    path_to_check = paths_array{i_path};
    fig_num = 33333;
    yaw_angles = fcn_Path_calcYawFromPathSegments(path_to_check,fig_num);
end

%% Show how to find the station of each point of a path, fcn_Path_calcPathStation
fig_num = 44444;
stations = fcn_Path_calcPathStation(single_path,fig_num);
fprintf(1,'The path is %.2f meters long\n',stations(end));

%% Show how to plot a path, fcn_Path_plotPathsXY
% The paths are given as a cell array, also if there is only one
fig_num = 55555;
fcn_Path_plotPathsXY({single_path},fig_num);

%% Show how to plot several paths and their yaw angles, fcn_Path_plotPathsYaw

% Fill in some dummy data
paths_array = fcn_Path_fillSamplePaths;

fig_num = 666661;
fcn_Path_plotPathsXY(paths_array,fig_num);

fig_num = 666662;
fcn_Path_plotPathsYaw(paths_array,fig_num);




%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% See http://patorjk.com/software/taag/#p=display&f=Big&t=Basic%20Path%20Operations
%   ____            _        _____      _   _        ____                       _   _                 
%  |  _ \          (_)      |  __ \    | | | |      / __ \                     | | (_)                
%  | |_) | __ _ ___ _  ___  | |__) |_ _| |_| |__   | |  | |_ __   ___ _ __ __ _| |_ _  ___  _ __  ___ 
%  |  _ < / _` / __| |/ __| |  ___/ _` | __| '_ \  | |  | | '_ \ / _ \ '__/ _` | __| |/ _ \| '_ \/ __|
%  | |_) | (_| \__ \ | (__  | |  | (_| | |_| | | | | |__| | |_) |  __/ | | (_| | |_| | (_) | | | \__ \
%  |____/ \__,_|___/_|\___| |_|   \__,_|\__|_| |_|  \____/| .__/ \___|_|  \__,_|\__|_|\___/|_| |_|___/
%                                                         | |                                         
%                                                         |_|                                         
% 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Show how to find intersection of a path onto another path, fcn_Path_findProjectionHitOntoPath
% This is the core function of the entire library
% There are several flag options:
%
%            0: return distance and location of first intersection only if
%            the given sensor_vector overlaps the path (this is the
%            default). Returns NaNs if no intersections are found.
%
%            1: return distane and location of first intersection if any
%            projection of the sensor vector, in any direction, hits the
%            path (in other words, if there is any intersection). Note that
%            distance returned will be negative if the nearest intersection
%            is in the opposite direction of the given sensor vector.
%
%            2: returns distances and locations as M x 1 and M x 2 vectors
%            respectively, where the M rows represent all the detected
%            intersections.
%


% Simple test 3 - multiple intersections
fprintf(1,'Multiple intersections result: \n');
path = [0 10; 10 10; 0 6; 10 6; 0 2];
sensor_vector_start = [0 0]; 
sensor_vector_end   = [5 12];
fig_debugging = 2343;
flag_search_type = 0;
[distance,location] = ...
    fcn_Path_findProjectionHitOntoPath(...
    path,sensor_vector_start,sensor_vector_end,...
    flag_search_type,fig_debugging);
% print_results(distance,location);

% Now we set the flag to 1, which searches in any direction
% Test showing that a sensor pointing away from a path "hits" the path with
% a negative distance
fig_debugging = 2346;
flag_search_type = 1;
[distance,location] = ...
    fcn_Path_findProjectionHitOntoPath(...
    path,sensor_vector_start,sensor_vector_end,...
    flag_search_type,fig_debugging);
% print_results(distance,location);

% Now we set the flag to 2, which will give ALL the intersections
% GIVES:
% Multiple intersections reporting all results: 
% Distance 	 Location X 	 Location Y 
% 10.833 		 4.167 			 10.000
% 7.800 		 3.000 			 7.200
% 6.500 		 2.500 			 6.000
% 2.600 		 1.000 			 2.400

% Advanced test 2 - multiple intersections
fprintf(1,'Multiple intersections reporting all results: \n');
path = [0 10; 10 10; 0 6; 10 6; 0 2];
sensor_vector_start = [0 0]; 
sensor_vector_end   = [5 12];
fig_debugging = 23488;
flag_search_type = 2;
[distance,location] = ...
    fcn_Path_findProjectionHitOntoPath(...
    path,sensor_vector_start,sensor_vector_end,...
    flag_search_type,fig_debugging);
% print_results(distance,location);

% If the sensor and path overlap, thus producing infininite intersections,
% only the first and last overlap points are given
% Advanced Multihit Overlapping  test 10 - partially overlapping colinear 1
fprintf(1,'Partially overlapping colinear result: \n');
path = [0 10; 10 10];
sensor_vector_start = [3 10]; 
sensor_vector_end   = [5 10];
fig_debugging = 2343;
flag_search_type = 2;
[distance,location] = ...
    fcn_Path_findProjectionHitOntoPath(...
    path,sensor_vector_start,sensor_vector_end,...
    flag_search_type,fig_debugging);
% print_results(distance,location);
% % Gives:
% Partially overlapping colinear result: 
% Distance 	 Location X 	 Location Y 
% 0.000 		 3.000 			 10.000
% 2.000 		 5.000 			 10.000

% The algorithm is quite robust to overlapping conditions
% Advanced Multihit Overlapping  test 32 - super overlapping colinear 1 BACKWARDS
fprintf(1,'Super overlapping colinear BACKWARDS result: \n');
path = [0 10; 10 10; 12 8; 14 10; 15 10];  
sensor_vector_end = [-3 10]; 
sensor_vector_start   = [15 10];
fig_debugging = 2343;
flag_search_type = 2;
[distance,location,path_segments] = ...
    fcn_Path_findProjectionHitOntoPath(...
    path,sensor_vector_start,sensor_vector_end,...
    flag_search_type,fig_debugging);
% print_more_results(distance,location,path_segments);
% GIVES:
% Super overlapping colinear BACKWARDS result: 
% Distance 	 Location X 	 Location Y 	 PathSegment 
% 5.000 		 10.000 			 10.000 		 1
% 5.000 		 10.000 			 10.000 		 2
% 1.000 		 14.000 			 10.000 		 3
% 0.000 		 15.000 			 10.000 		 4
% 15.000 		 0.000 		     	 10.000 		 1
% 1.000 		 14.000 			 10.000 		 4

%% Finding the intersection of paths, fcn_Path_findIntersectionsBetweenPaths
% fcn_Path_findIntersectionsBetweenPaths
% Given two paths, finds the intersection points between the paths and
% returns the results as points, station coordinates in 1, and station
% coordinates in 2

% BASIC example 5 - two crossings of 1 onto 2
fig_num = 5;

path_1 = [0 -1; 2 2;  5 -3];
path_2 = [0 0; 7 2];

% Calculate the function output
[intersection_points,...
    s_coordinates_in_path_1,...
    s_coordinates_in_path_2] = ...
    fcn_Path_findIntersectionsBetweenPaths(...
    path_1,...
    path_2, ...
    fig_num);


% BASIC example 14 - Path 2 is on top of path 1 for two areas
fig_num = 14;

path_1 = [0 0; 8 2];
path_2 = [1 1; 2 0.5; 4 1; 5 3; 6 1.5; 7 1.75; 9 1];

% Calculate the function output
[intersection_points,...
    s_coordinates_in_path_1,...
    s_coordinates_in_path_2] = ...
    fcn_Path_findIntersectionsBetweenPaths(...
    path_1,...
    path_2, ...
    fig_num);


%% Show how to snap a point onto a path, fcn_Path_snapPointToPathViaVectors
% This can be tricky when the point is not on a perpendicular projection of
% any path segment. Examples are given in the documentation PPT.

% BASIC example 1.2 - works
point = [1.4 1.3]; % Define the query point
pathXY = [0 0; 0.5 0.2; 0.9 0.9; 1.5 0.6; 3 0]; % Define an XY path
fignum = 112; % Define the figure number
 
% Snap the point onto the path
[closest_path_point,s_coordinate,...
    first_path_point_index,second_path_point_index,...
    percent_along_length] = ...
    fcn_Path_snapPointToPathViaVectors(point, pathXY,fignum);
 
% Print results to the workspace
fprintf(1,'Figure: %d\n',fignum);
fprintf(1,'\t\t Closest point is: %.2f %.2f \n',...
    closest_path_point(1,1),closest_path_point(1,2));
fprintf(1,'\t\t Matched to the path segment given by indices %d and %d, \n',...
    first_path_point_index,second_path_point_index);
fprintf(1,'\t\t S-coordinate is: %.2f, \n',...
        s_coordinate);
fprintf(1,'\t\t percent_along_length is: %.2f\n',percent_along_length);


%% Show how to snap one point onto a path and get its yaw, fcn_Path_snapPointOntoNearestPath
point = [0.5 0.2];
pathXY = [0 0; 1 0; 2 0; 2 1];

fignum = 111;
[closest_path_point,s_coordinate,path_point_yaw,first_path_point_index,...
    second_path_point_index,percent_along_length] = ...
    fcn_Path_snapPointOntoNearestPath(point, pathXY,fignum);
fprintf(1,'Figure: %d,\n\t\t Closest point is: %.2f %.2f \n\t\t Matched to the path segment given by indices %d and %d, \n\t\t S-coordinate is: %.2f, \n\t\t percent_along_length is: %.2f\n',...
    fignum, closest_path_point(1,1),closest_path_point(1,2),...
    first_path_point_index,second_path_point_index, ...
    s_coordinate, percent_along_length);



%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% See http://patorjk.com/software/taag/#p=display&f=Big&t=Basic%20Path%20Operations
% 
%   _______   _                     _                ____                       _   _                 
%  |__   __| (_)                   (_)              / __ \                     | | (_)                
%     | |_ __ _ _ __ ___  _ __ ___  _ _ __   __ _  | |  | |_ __   ___ _ __ __ _| |_ _  ___  _ __  ___ 
%     | | '__| | '_ ` _ \| '_ ` _ \| | '_ \ / _` | | |  | | '_ \ / _ \ '__/ _` | __| |/ _ \| '_ \/ __|
%     | | |  | | | | | | | | | | | | | | | | (_| | | |__| | |_) |  __/ | | (_| | |_| | (_) | | | \__ \
%     |_|_|  |_|_| |_| |_|_| |_| |_|_|_| |_|\__, |  \____/| .__/ \___|_|  \__,_|\__|_|\___/|_| |_|___/
%                                            __/ |        | |                                         
%                                           |___/         |_|                                         
% 
% 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Show how to keep only part of a path, fcn_Path_findPathStationSegment
% This can be tricky when the station coordinates are outside of those
% within the path. See the test function for examples.

% Fill in sample paths (as a starter)
paths_array = fcn_Path_fillSamplePaths;
long_path = paths_array{1};

% BASIC example 1
s_coord_start = 10;
s_coord_end   = 100;
fignum = 111;
[path_segment1,flag_outside_start, flag_outside_end] = ...
    fcn_Path_findPathStationSegment(...
    long_path, s_coord_start,s_coord_end, fignum);
fprintf(1,...
    'Figure: %d, flag_outside_start is: %d, flag_outside_end is: %d \n',...
    fignum, flag_outside_start,flag_outside_end);
title('Normal query - Test case #1');


%% The following function can remove "pinch points", fcn_Path_removePinchPointInPath
% Given a path with a pinch point - an area where the path suddenly bends
% back on itself before continuing - this function removes the pinch point

% Pinch points are where a path crosses back onto itself, creating a loop.
% The minimum distance along the path to go from start to end is to NOT go
% through the loop, but to jump at the "pinch point", thereby avoiding the
% loop or self-crossing area. The resulting path is one without "pinch
% points". This function is very useful to clean up weird polytopes that
% are self-crossing when moving around an edge, or to remove weird jogs
% in data such as when projecting orthogonally.

% Advanced test case 3: show a pinch point in practice
fig_num = 1111;
figure(fig_num);
clf;
axis equal

% Fill in sample paths (as a starter)
paths_array = fcn_Path_fillSamplePaths;

% Grab the "curve" of the first path
reference_path = paths_array{1}(13:20,:);
offsets = (0:1:10)';
flag_rounding_type = 1;
offset_paths = fcn_Path_fillOffsetPathsAboutPath(reference_path, offsets,flag_rounding_type, fig_num);

% Fill in an array of "fixed" paths
fixed_paths = cell(length(offset_paths),1);
for ith_path = 1:length(offset_paths)
    fixed_paths{ith_path} = fcn_Path_removePinchPointInPath(offset_paths{ith_path});
end

% Plot the results
fixed_fig_num = 2222;
figure(fixed_fig_num);
clf;
axis equal
hold on;
plot(reference_path(:,1),reference_path(:,2),'b','Linewidth',3);
fcn_Path_plotPathsXY(fixed_paths,fixed_fig_num);



%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% See http://patorjk.com/software/taag/#p=display&f=Big&t=Projection%20of%20Paths
% 
%   _____           _           _   _                      __   _____      _   _         
%  |  __ \         (_)         | | (_)                    / _| |  __ \    | | | |        
%  | |__) | __ ___  _  ___  ___| |_ _  ___  _ __     ___ | |_  | |__) |_ _| |_| |__  ___ 
%  |  ___/ '__/ _ \| |/ _ \/ __| __| |/ _ \| '_ \   / _ \|  _| |  ___/ _` | __| '_ \/ __|
%  | |   | | | (_) | |  __/ (__| |_| | (_) | | | | | (_) | |   | |  | (_| | |_| | | \__ \
%  |_|   |_|  \___/| |\___|\___|\__|_|\___/|_| |_|  \___/|_|   |_|   \__,_|\__|_| |_|___/
%                 _/ |                                                                   
%                |__/                                                                    
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


%% Project orthogonal vectors at user-defined stations, fcn_Path_findOrthogonalPathVectorsAtStations
% Given a central path and a set of stations along that path,
% finds the unit normal vector on the central path at each station
% point.

% Set up data
close all
central_path = [0 0; 1 1; 2 0];
central_path_stations = fcn_Path_calcPathStation(central_path);
stations = [0; 1; 2^0.5-0.1; 2^0.5; 2^0.5+.1; 2; central_path_stations(end)];

% AVERAGING example 1 - default setting
flag_rounding_type = 1;  % use orthogonal projection of prior segment
% flag_rounding_type = 2;  % use orthogonal projection of following segment
% flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
% flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation

fig_num = 11;  % Define the figure

% Calculate the unit normal vectors at given stations and put results into
% the figure.
[unit_normal_vector_start, unit_normal_vector_end] = ...
    fcn_Path_findOrthogonalPathVectorsAtStations(...
    stations,central_path,flag_rounding_type,fig_num);
title('Vertex projection via prior segment (default, flag=1)');

% AVERAGING example 2 - use following segment
% flag_rounding_type = 1;  % use orthogonal projection of prior segment
flag_rounding_type = 2;  % use orthogonal projection of following segment
% flag_rounding_type = 3;  % use averagae projection of prior and following segment, only at endpoints
% flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation

fig_num = 12;  % Define the figure

% Calculate the unit normal vectors at given stations and put results into
% the figure.
[unit_normal_vector_start, unit_normal_vector_end] = ...
    fcn_Path_findOrthogonalPathVectorsAtStations(...
    stations,central_path,flag_rounding_type,fig_num);
title('Vertex projection via following segment (flag=2)');

% AVERAGING example 3 - use average of both segments
% flag_rounding_type = 1;  % use orthogonal projection of prior segment
% flag_rounding_type = 2;  % use orthogonal projection of following segment
flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
% flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation

fig_num = 13;  % Define the figure

% Calculate the unit normal vectors at given stations and put results into
% the figure.
[unit_normal_vector_start, unit_normal_vector_end] = ...
    fcn_Path_findOrthogonalPathVectorsAtStations(...
    stations,central_path,flag_rounding_type,fig_num);title('Vertex projection via averaging prior and following segment at vertex (flag=3)');

% AVERAGING example 4 - use average always
% flag_rounding_type = 1;  % use orthogonal projection of prior segment
% flag_rounding_type = 2;  % use orthogonal projection of following segment
% flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation

fig_num = 14;  % Define the figure

% Calculate the unit normal vectors at given stations and put results into
% the figure.
[unit_normal_vector_start, unit_normal_vector_end] = ...
    fcn_Path_findOrthogonalPathVectorsAtStations(...
    stations,central_path,flag_rounding_type,fig_num);title('Vertex projection via averaging everywhere (flag=4)');


%% Find how close one path is to another at specific station points, fcn_Path_findOrthogonalHitFromPathToPath
% fcn_Path_findOrthogonalHitFromPathToPath
% Given a central path and a set of stations along that path,
% finds the location on nearby paths that are closest to the central
% path at each station point. Closest is defined via an orthogonal
% projection (or modifications of orthogonal projections) from the central
% path outward toward nearby paths. Both positive and negative
% projections are included. Positive projections are those that, in the
% cross-product between the station direction and sensor
% projection, have a positive result. If a distance is in the positive
% direction, it is reported as positive. In the negative direction, it is
% reported as negative.

%% BASIC example 1 - parallel lines, query is in middle area
stations = 1; % Define the station

% Create a dummy central path
central_path = [0 0; 2 0];  

% Define a "nearby" path
nearby_path = [0 4; 2 4];

% Set default values
flag_rounding_type = 3;
search_radius = 5;
fig_num = 1;

% Calculate the closest point and distance on the nearby path
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromPathToPath(stations,...
    central_path,nearby_path,...
    flag_rounding_type,search_radius,fig_num);

% Make sure function worked
assert(isequal(round(closest_path_point,4),[1     4]));
assert(isequal(round(distances,4),[4])); %#ok<*NBRAK>


% BASIC example 1.5 - parallel lines, negative
stations = 1; % Define the station

% Create a dummy central path
central_path = [0 0; 2 0];  

% Define a "nearby" path
nearby_path = [0 -4; 2 -4];

% Set default values
flag_rounding_type = 3;
search_radius = 5;
fig_num = 1;

% Calculate the closest point and distance on the nearby path
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromPathToPath(stations,...
    central_path,nearby_path,...
    flag_rounding_type,search_radius,fig_num);

% Make sure function worked
assert(isequal(round(closest_path_point,4),[1     -4]));
assert(isequal(round(distances,4),[-4]));




% Example showing effect of flags
% Set up data
central_path = [0 0; 1 1; 2 0];
central_path_stations = fcn_Path_calcPathStation(central_path);
nearby_path = [-1 0.5; 0.5 2; 1.5 2; 3 0.5];
stations = [0; 1; 2^0.5-0.1; 2^0.5; 2^0.5+.1; 2; central_path_stations(end)];
search_radius = 1.5; % Distance to search for nearby segments

% AVERAGING example 1 - default setting
fig_num = 11;
flag_rounding_type = 1;  % use orthogonal projection of prior segment
% flag_rounding_type = 2;  % use orthogonal projection of following segment
% flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
% flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromPathToPath(stations,central_path,nearby_path,flag_rounding_type, search_radius, fig_num); %#ok<*ASGLU>
title('Vertex projection via prior segment (default, flag=1)');

% AVERAGING example 2 - use following segment
fig_num = 12;
% flag_rounding_type = 1;  % use orthogonal projection of prior segment
flag_rounding_type = 2;  % use orthogonal projection of following segment
% flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
% flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromPathToPath(stations,central_path,nearby_path,flag_rounding_type, search_radius, fig_num);
title('Vertex projection via following segment (flag=2)');

% AVERAGING example 3 - use average of both segments
fig_num = 13;
% flag_rounding_type = 1;  % use orthogonal projection of prior segment
% flag_rounding_type = 2;  % use orthogonal projection of following segment
flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
% flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromPathToPath(stations,central_path,nearby_path,flag_rounding_type, search_radius, fig_num);
title('Vertex projection via averaging prior and following segment at vertex (flag=3)');

% AVERAGING example 4 - use average always
fig_num = 14;
% flag_rounding_type = 1;  % use orthogonal projection of prior segment
% flag_rounding_type = 2;  % use orthogonal projection of following segment
% flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromPathToPath(stations,central_path,nearby_path,flag_rounding_type, search_radius, fig_num);
title('Vertex projection via averaging everywhere (flag=4)');

%% Find closest distance of many paths to one central path, fcn_Path_findOrthoScatterFromPathToPaths
% Given a central path and a set of stations along that path, finds the
% locations on the nearby paths that are closest to the central path at
% each station point. Closest is defined via an orthogonal projection (or
% modifications of orthogonal projections) from the central path outward
% toward nearby paths. Note that this function is essentially the
% multi-path version of: fcn_Path_findOrthogonalHitFromPathToPath

% Fill in sample paths (as a starter)
paths_array = fcn_Path_fillSamplePaths;

% Test case 1: basic call
reference_path = paths_array{2};
reference_path_stations = fcn_Path_calcPathStation(reference_path);
reference_station_points = (0:10:reference_path_stations(end))';
flag_rounding_type = 3; % Use average of projections at end points
search_radius = 7;
fig_num = 1;

[closestXs, closestYs, closestDistances] = fcn_Path_findOrthoScatterFromPathToPaths( reference_station_points, reference_path, paths_array, flag_rounding_type,search_radius,fig_num);

figure(11);
histogram([closestDistances(:,1);closestDistances(:,3)],30);
title('Histogram of all orthogonal distance projections');

%% Find offset paths from a path, fcn_Path_fillOffsetPathsAboutPath
% fills in an array of paths about a reference path at user-defined offset
% distances.

% Fill in sample paths (as a starter)
paths_array = fcn_Path_fillSamplePaths;

% Test case 4: show how "pinching" can happen
fig_num = 4;
% Grab the "curve" of the path
reference_path = paths_array{1}(13:20,:);
offsets = (-10:1:10)';
flag_rounding_type = []; % Empty uses the default
offset_paths = fcn_Path_fillOffsetPathsAboutPath(reference_path, offsets, flag_rounding_type, fig_num);
axis equal;

%% Show the sideways distances of paths against the station of a reference path
% fcn_Path_findOrthoScatterFromPathToPaths
% Given a reference path and a set of stations along that path, finds the
% location on each nearby path that is closest to the reference path at
% each station point. Closest is defined via an orthogonal projection (or
% modifications of orthogonal projections) from the reference path outward
% toward nearby paths. Here, the results are plotted as an array of lateral
% offsets, to see the paths as a driver on the reference path would.
%
% NOTE: this shows only the places that are hit from the given stations. To
% convert any XY points to station coordinates, use fcn_Path_convertXY2St.

close all;

% Fill in sample paths (as a starter)
paths_array = fcn_Path_fillSamplePaths;

% Test case 1: basic call
reference_path = paths_array{2};
reference_path_stations = fcn_Path_calcPathStation(reference_path);
reference_station_points = (0:20:reference_path_stations(end))';
flag_rounding_type = 3;
search_radius = 40;
fig_num = 1;

[closestXs, closestYs, closestDistances] = ...
       fcn_Path_findOrthoScatterFromPathToPaths(...
       reference_station_points, reference_path, paths_array,...
       flag_rounding_type,search_radius,fig_num); %#ok<*ASGLU>

figure(101);
clf;
hold on;
grid on;
plot(reference_station_points,closestDistances,'.-','Markersize',15,'Linewidth',3);
xlabel('Station [m]');
ylabel('Sideways distance [m], left is positive');
title('The paths as seen from path 2');

%% Advanced example of sideways distances against station
% Set up data
reference_path = [0 0; 1 1; 2 0];
reference_path_stations = fcn_Path_calcPathStation(reference_path);
reference_station_points = [linspace(0,reference_path_stations(2),11)'; ...
    linspace(reference_path_stations(2),reference_path_stations(end),10)'];
reference_station_points(11) = []; % The corner is in both lists

% Load a test path that is challenging for this reference path
test_path = fcn_Path_fillSamplePaths(4);

% Compare two projection types
search_radius = 40;
for flag_rounding_type = 3:4
    fig_num = 30 + flag_rounding_type;
    [closestXs, closestYs, closestDistances] = ...
        fcn_Path_findOrthoScatterFromPathToPaths(...
        reference_station_points, reference_path, test_path,...
        flag_rounding_type,search_radius,fig_num);

    figure(130 + flag_rounding_type);
    clf;
    plot(reference_station_points,closestDistances,'.-','Markersize',15,'Linewidth',3);
    grid on;
    xlabel('Station [m]');
    ylabel('Sideways distance [m], left is positive');
    title(sprintf('Sideways distances with flag_rounding_type = %.0f',flag_rounding_type),'Interpreter','none');
end


%% Find random paths (with varying smoothness) about a path:
% fcn_Path_fillRandomPathsAboutPath
% fills in random paths about a reference path. Points are generated via
% orthogonal projection using random normal distribution with either a
% default variance or optional user-defined variance. The station points can
% also be user-specified as randomly distributed uniformly, or default to
% the station points in the reference_path if no optional inputs are given.
% The first and last stations are forced to be the same as the
% reference_path to prevent the route from randomly becoming shorter with
% repeated calls to this function.

% Fill in sample paths (as a starter)
paths_array = fcn_Path_fillSamplePaths;

% Pick the first path as reference
reference_path = paths_array{1};

% Test case 1: basic call for one path
random_paths = fcn_Path_fillRandomPathsAboutPath(reference_path);

figure(1212);
plot(random_paths{1}(:,1),random_paths{1}(:,2),'r.-','Linewidth',3);


% Test case 4: show effects of spatial smoothness with many paths
%      random_paths = ...
%      fcn_Path_fillRandomPathsAboutPath(...
%            reference_path,...
%            (std_deviation),...
%            (num_paths),...
%            (num_points),...
%            (flag_generate_random_stations),...
%            (spatial_smoothness),...
%            (fig_num));
empty_value = [];
flag_generate_random_stations = 0;
num_paths = 5;

all_smoothness = [2 5 10 15 25];  % Units are meters. The first gives a warning
for ith_smoothness = 1:length(all_smoothness)
    fig_num = 40 + ith_smoothness;
    spatial_smoothness = all_smoothness(ith_smoothness);
    random_paths = ...
        fcn_Path_fillRandomPathsAboutPath(reference_path,...
        empty_value,... % (std_deviation),...
        num_paths,... % (num_paths),...
        empty_value,... % (num_points),...
        flag_generate_random_stations,... % (flag_generate_random_stations),...
        spatial_smoothness,... % (spatial_smoothness),...
        fig_num);
    title(sprintf('Spatial smoothness: %.0d meters',spatial_smoothness));
end


% Test case 5: show effects of standard deviation
spatial_smoothness = 7;  % Units are meters

all_std_deviations = [1 2 5];  % Units are meters
for ith_std = 1:length(all_std_deviations)
    fig_num = 50 + ith_std;
    std_deviation = all_std_deviations(ith_std);
    random_paths = ...
        fcn_Path_fillRandomPathsAboutPath(reference_path,...
        std_deviation,... % (std_deviation),...
        num_paths,... % (num_paths),...
        empty_value,... % (num_points),...
        flag_generate_random_stations,... % (flag_generate_random_stations),...
        spatial_smoothness,... % (spatial_smoothness),...
        fig_num);
    title(sprintf('Standard deviation: %.0d meters',std_deviation));
end


%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% See http://patorjk.com/software/taag/#p=display&f=Big&t=Statistical%20Analysis%20of%20Paths
%    _____ _        _   _     _   _           _                        _           _              __   _____      _   _         
%   / ____| |      | | (_)   | | (_)         | |     /\               | |         (_)            / _| |  __ \    | | | |        
%  | (___ | |_ __ _| |_ _ ___| |_ _  ___ __ _| |    /  \   _ __   __ _| |_   _ ___ _ ___    ___ | |_  | |__) |_ _| |_| |__  ___ 
%   \___ \| __/ _` | __| / __| __| |/ __/ _` | |   / /\ \ | '_ \ / _` | | | | / __| / __|  / _ \|  _| |  ___/ _` | __| '_ \/ __|
%   ____) | || (_| | |_| \__ \ |_| | (_| (_| | |  / ____ \| | | | (_| | | |_| \__ \ \__ \ | (_) | |   | |  | (_| | |_| | | \__ \
%  |_____/ \__\__,_|\__|_|___/\__|_|\___\__,_|_| /_/    \_\_| |_|\__,_|_|\__, |___/_|___/  \___/|_|   |_|   \__,_|\__|_| |_|___/
%                                                                         __/ |                                                 
%                                                                        |___/                                                  
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Plotting a band around a path, fcn_Path_plotPathXYWithUpperLowerBands
% Plots a path with a band defined by an upper and lower path. All paths
% must have the same number of points.

% Test case 1: basic call for one path
fig_num = 23333;
middle_path = [0 0; 1 1; 4 0; 5 0.5];
upper_path = [0 2; 1 2; 3.9 3; 4.9 1.5];
lower_path = [0 -1; 0.9 0; 4.1 -3; 5.1 0];

fcn_Path_plotPathXYWithUpperLowerBands( middle_path, upper_path, lower_path, fig_num);

%% Approximating the lateral variance of a path, fcn_Path_calcSinglePathStandardDeviation
% fcn_Path_calcSinglePathStandardDeviation
% calculates the standard deviation in the offsets of a single path by
% analyzing the variance in angles along a reference path, then multiplying
% these by the average segment length in the reference path. The resulting
% standard deviation approximates the variance in lateral offset that occurs
% at the end of each segment, versus a line projected from the previous
% segment.

% Fill in sample paths (as a starter)
paths_array = fcn_Path_fillSamplePaths;

% Test case 1: basic call for one path
fig_num = 252525;
std_deviation = fcn_Path_calcSinglePathStandardDeviation(paths_array{1},fig_num);

%% Plotting variance bands about a path, fcn_Path_plotPathXYWithVarianceBands
% fcn_Path_plotPathXYWithVarianceBands
% Plots a path with a variance band around it

% Fill in sample paths (as a starter)
paths = fcn_Path_fillSamplePaths;

% Test case 4: advanced call for multiple paths
fig_num = 444444;
std_deviation = 2;
for i_Path = 1:length(paths)
    fcn_Path_plotPathXYWithVarianceBands(paths{i_Path},...
        std_deviation,fig_num);
end

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% See http://patorjk.com/software/taag/#p=display&f=Big&t=Path%20Averaging%20Methods
%   _____      _   _                                        _               __  __      _   _               _     
%  |  __ \    | | | |         /\                           (_)             |  \/  |    | | | |             | |    
%  | |__) |_ _| |_| |__      /  \__   _____ _ __ __ _  __ _ _ _ __   __ _  | \  / | ___| |_| |__   ___   __| |___ 
%  |  ___/ _` | __| '_ \    / /\ \ \ / / _ \ '__/ _` |/ _` | | '_ \ / _` | | |\/| |/ _ \ __| '_ \ / _ \ / _` / __|
%  | |  | (_| | |_| | | |  / ____ \ V /  __/ | | (_| | (_| | | | | | (_| | | |  | |  __/ |_| | | | (_) | (_| \__ \
%  |_|   \__,_|\__|_| |_| /_/    \_\_/ \___|_|  \__,_|\__, |_|_| |_|\__, | |_|  |_|\___|\__|_| |_|\___/ \__,_|___/
%                                                      __/ |         __/ |                                        
%                                                     |___/         |___/                                         
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


%% Averaging by orthogonal projection, fcn_Path_findAveragePath
% fcn_Path_findAveragePath
% finds the average of several paths, for example several drives along the
% same road.
%
% As additional outputs, for each point in the average, this function also
% finds where each path is beside it via orthogonal projection, and saves
% these points into arrays to denote the closest X and Y coordinates, and
% the distances. These X, Y, and distance arrays have M columns, one for each
% path, and N rows, one for each station in the average.

% Fill in sample paths (as a starter). The first three are drives along the
% same route; the fourth is somewhere else
paths = fcn_Path_fillSamplePaths;
drives = paths(1:3);

fprintf(1,'Averaging three paths (this takes a few seconds)...\n');
stationInterval = 1; % Units are meters
path_average = fcn_Path_findAveragePath(drives, stationInterval);

% Plot the final XY result
path_points_fig = 33333;
figure(path_points_fig);
clf;
fcn_Path_plotPathsXY(drives,path_points_fig);
hold on
plot(path_average(:,1),path_average(:,2),'Linewidth',4);
title('Original paths and final average path via orthogonal projections')
xlabel('X [m]')
ylabel('Y [m]')

%% The following are sub-functions that are used in the averaging methods


%% Find closest points on other paths to a path, fcn_Path_findClosestPointsToPath
% [closestXs,closestYs,closestZs,closestYaws] = fcn_Path_findClosestPointsToPath(...
%    reference_path,cellArrayOfPaths,varargin)
% This function finds the projection point on each path from a reference
% path by snapping each vertex of the reference path onto the nearby paths.
% Each "snap" calculates the nearest point within each other path by
% measuring the orthogonal distance from the nearby path, to the point on
% the reference path.

% Setup
central_path = [-2 1; 1 4; 3 2; 5 2; 6 3; 7 2];
nearby_path = [-1 0.5; 0.5 2; 1.5 2; 3 0.5; 4 3; 5 4; 6 3; 7 1];

% MULTICROSS example 1 - default setting
fig_num = 13425;
flag_yaw = 1;
flag_3D = 0;
[closestXs,closestYs,closestZs] = ...
    fcn_Path_findClosestPointsToPath(central_path,{nearby_path},flag_yaw,flag_3D,fig_num);


%% Finding the path with the most data, fcn_Path_findPathWithMostData
% finds the index of the path with the most points

% Fill in some dummy data
paths_array = fcn_Path_fillSamplePaths;

index_of_longest = fcn_Path_findPathWithMostData(paths_array);
fprintf(1,'The longest path of the %.0d paths was path %.0d with %.0d elements\n',...
    length(paths_array),...
    index_of_longest,...
    length(paths_array{index_of_longest}(:,1)));

%% Generating a new path via station resampling, fcn_Path_newPathByStationResampling
% fcn_Path_newPathByStationResampling
% creates a new path by resampling a given path at given station points.
%
% Note: if the stations are intended to align in space between the
% input path and the new path, then the first station point must be zero.
%
% If the stations are outside the station range of the input path, then
% extrapolation is used to extend the input path linearly outward. This can
% result in bad data if the path is not approximately linear at the
% endpoints.

% Basic example 1 - start at zero
input_path = [0 0; 10 0; 20 0];

fig_num = 23444;

% Redecimate the path at 1-meter increments
interval = 1;
new_stations    = (0:interval:5)';
new_path = fcn_Path_newPathByStationResampling(input_path, new_stations, fig_num);

% ADVANCED EXAMPLE
% Fill in sample paths (as a starter)
paths_array = fcn_Path_fillSamplePaths;
input_path = paths_array{1};
input_path_stations = fcn_Path_calcPathStation(input_path);

fig_num = 23445;

% Redecimate the path at 10-meter increments
interval = 10;
new_stations    = (0:interval:input_path_stations(end))';
new_path = fcn_Path_newPathByStationResampling(input_path, new_stations, fig_num);

%% Remove forward/backward jogs from paths, fcn_Path_cleanPathFromForwardBackwardJogs
% fcn_Path_cleanPathFromForwardBackwardJogs
% Finds and removes situations where the path is jumping forward and
% backward. This is detected by finding situations where the angle between
% segments is more than a threshold (currently pi/4), and then taking these
% segments, and the one before and after, and removing them. It then
% re-scans the path (up to 3 times) to again check for these situations.

% Example 1: Basic call 
fig_num = 61;
path_with_jogs = [0 0; 1 1; 2 2.2; 3.3 3; 2.5 2.7; 3.5 3.6; 5 5];
jogAngleThreshold = []; % Empty uses the default, pi/4 radians
clean_path = fcn_Path_cleanPathFromForwardBackwardJogs...
    (path_with_jogs, jogAngleThreshold, fig_num);

plot(path_with_jogs(:,1), path_with_jogs(:,2),'.-','Linewidth',2,'Markersize',25);
plot(clean_path(:,1), clean_path(:,2),'.-','Linewidth',2,'Markersize',25);
title('Original path with jogs and cleaned path')
xlabel('X [m]')
ylabel('Y [m]')

%% Demonstration of fcn_Path_findCenterlineVoteFromPathToPath
% This function finds the center projected from one path toward another
from_path = [0 0; 1 1; 2 1; 3 4];
to_path   = from_path + ones(length(from_path(:,1)),1)*[0 1];
flag_rounding_type = 1;
search_radius = 10;
flag_project_full_distance = 0; % Set to 1 to do a full distance projection, not halfway
fig_num = fig_num+1;

[centerline_points_projected,unit_vectors_orthogonal] = ...
    fcn_Path_findCenterlineVoteFromPathToPath(...
    from_path,to_path,(flag_rounding_type),(search_radius),(flag_project_full_distance), (fig_num));



%% Demonstration of fcn_Path_findCenterPathBetweenTwoPaths
% This function finds the center projected from one path toward
% another
first_path = [0 0; 1 1; 2 1; 3 2];
second_path   = [0.5 1.5; 1.5 2.1; 4 6];

flag_rounding_type = 1;
search_radius = 10;
fig_num = fig_num+1;

figure(fig_num);
clf;
hold on;
grid on;
axis equal;

center_path = ...
    fcn_Path_findCenterPathBetweenTwoPaths(...
    first_path,second_path,(flag_rounding_type),(search_radius),(fig_num));


%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% See http://patorjk.com/software/taag/#p=display&f=Big&t=Elevated%20Paths
%   ______ _                 _           _   _____      _   _         
%  |  ____| |               | |         | | |  __ \    | | | |        
%  | |__  | | _____   ____ _| |_ ___  __| | | |__) |_ _| |_| |__  ___ 
%  |  __| | |/ _ \ \ / / _` | __/ _ \/ _` | |  ___/ _` | __| '_ \/ __|
%  | |____| |  __/\ V / (_| | ||  __/ (_| | | |  | (_| | |_| | | \__ \
%  |______|_|\___| \_/ \__,_|\__\___|\__,_| |_|   \__,_|\__|_| |_|___/
%                                                                     
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Add elevation to a path by finding 2 nearest neighbors, fcn_Path_addElevationToPath 
% fcn_Path_addElevationToPath
% Adds elevation to the 2-dimensional 'path' based on the nearest neighbors
% in a 3-dimesional 'reference_elevated_path'
% 
% FORMAT:
%
%      elevated_path = fcn_Path_addElevationToPath(path, ...
%                      reference_elevated_path, (fig_num))

% BASIC example 1.3
point = [0.5 0.2; 1.4 1.3]; % Define the query point as an XY
reference_elevated_path = [0 0 0.1; 0.25 0.2 0.2; 0.9 0.9 0.3; 1.1 1.1 0.4; 2.3 2.7 0.5]; % Define an XYZ path
fignum = 113; % Define the figure number

% Snap the point onto the path
% elevated_path = fcn_Path_addElevationToPath(point, reference_elevated_path, fignum);


%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% See http://patorjk.com/software/taag/#p=display&v=0&f=Big&t=XYZ%20%20to%20STH%20%0Aand%20%0ASTH%20%20to%20XYZ%20%20%20%20%0AConversions%0A
%  __   ____     ________   _           _____ _______ _    _     
%  \ \ / /\ \   / /___  /  | |         / ____|__   __| |  | |    
%   \ V /  \ \_/ /   / /   | |_ ___   | (___    | |  | |__| |    
%    > <    \   /   / /    | __/ _ \   \___ \   | |  |  __  |    
%   / . \    | |   / /__   | || (_) |  ____) |  | |  | |  | |    
%  /_/ \_\   |_|  /_____|   \__\___/  |_____/   |_|  |_|  |_|    
%                  | |                                           
%    __ _ _ __   __| |                                           
%   / _` | '_ \ / _` |                                           
%  | (_| | | | | (_| |                                           
%   \__,_|_| |_|\__,_|                                           
%    _____ _______ _    _    _         __   ____     ________    
%   / ____|__   __| |  | |  | |        \ \ / /\ \   / /___  /    
%  | (___    | |  | |__| |  | |_ ___    \ V /  \ \_/ /   / /     
%   \___ \   | |  |  __  |  | __/ _ \    > <    \   /   / /      
%   ____) |  | |  | |  | |  | || (_) |  / . \    | |   / /__     
%  |_____/   |_|  |_|  |_|   \__\___/  /_/ \_\   |_|  /_____|    
%   / ____|                            (_)                       
%  | |     ___  _ ____   _____ _ __ ___ _  ___  _ __  ___        
%  | |    / _ \| '_ \ \ / / _ \ '__/ __| |/ _ \| '_ \/ __|       
%  | |___| (_) | | | \ V /  __/ |  \__ \ | (_) | | | \__ \       
%   \_____\___/|_| |_|\_/ \___|_|  |___/_|\___/|_| |_|___/       
%                                                                
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                                                               
%% fcn_Path_convertXY2St
XY_points = [-2 -1; -1 0; -0.5 0.4; 0 0; 0.5 -0.5; 1 -0.4];
referencePath = [-3 -3; -1 -0.5; 0.5 0; 3 3];
flag_snap_type = 3;

St_points_XY = fcn_Path_convertXY2St(referencePath,XY_points, flag_snap_type);
St_points_ref = fcn_Path_convertXY2St(referencePath,referencePath, flag_snap_type);


fig_num = 999;
figure(fig_num);
clf;

subplot(1,2,1);
hold on;
grid on;
axis equal;

plot(XY_points(:,1),XY_points(:,2),'b.-','LineWidth',3,'MarkerSize',20)
plot(referencePath(:,1),referencePath(:,2),'r.-','LineWidth',3,'MarkerSize',20)
title('XY coordinates');

subplot(1,2,2);
hold on;
grid on;
axis equal;
plot(St_points_XY(:,1),St_points_XY(:,2),'b.-','LineWidth',3,'MarkerSize',20)
plot(St_points_ref(:,1),St_points_ref(:,2),'r.-','LineWidth',3,'MarkerSize',20)
title('St coordinates');


%% fcn_Path_convertSt2XY
St_points = [2 -1; 3 0; 3.5 0.4; 4 0; 4.5 -0.5; 5 -0.4];
referencePath = [-3 -3; -1 -0.5; 0.5 0; 3 3];
flag_snap_type = 1;

St_points_ref   = fcn_Path_convertXY2St(referencePath,referencePath, flag_snap_type);
XY_points_from_St = fcn_Path_convertSt2XY(referencePath,St_points, flag_snap_type);


fig_num = 999;
figure(fig_num);
clf;

subplot(1,2,1);
hold on;
grid on;
axis equal;

plot(St_points(:,1),St_points(:,2),'b.-','LineWidth',3,'MarkerSize',20)
plot(St_points_ref(:,1),St_points_ref(:,2),'r.-','LineWidth',3,'MarkerSize',20)
title('St coordinates');

subplot(1,2,2);
hold on;
grid on;
axis equal;
plot(XY_points_from_St(:,1),XY_points_from_St(:,2),'b.-','LineWidth',3,'MarkerSize',20)
plot(referencePath(:,1),referencePath(:,2),'r.-','LineWidth',3,'MarkerSize',20)
title('XY coordinates');

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% See http://patorjk.com/software/taag/#p=display&f=Big&t=Miscellaneous
%   __  __ _              _ _                                  
%  |  \/  (_)            | | |                                 
%  | \  / |_ ___  ___ ___| | | __ _ _ __   ___  ___  _   _ ___ 
%  | |\/| | / __|/ __/ _ \ | |/ _` | '_ \ / _ \/ _ \| | | / __|
%  | |  | | \__ \ (_|  __/ | | (_| | | | |  __/ (_) | |_| \__ \
%  |_|  |_|_|___/\___\___|_|_|\__,_|_| |_|\___|\___/ \__,_|___/
%
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%                                                            
                                                             




% fcn_Path_debugPrintStringToNCharacters(input_sequence,N)
% fcn_Path_debugPrintStringToNCharacters
% Given a string and an integer N representing the number of characters to
% keep or pad, creates a new string of exactly length N by cropping the
% string or padding it (to the right) with spaces.
%
% NOTE: this function is being deprecated. See the GitHub library that
% hosts debugging tools that includes a better version:
% https://github.com/ivsg-psu/Errata_Tutorials_DebugTools/wiki



