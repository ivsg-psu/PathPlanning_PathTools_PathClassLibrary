% script_test_fcn_Path_findOrthogonalHitFromTraversalToTraversal.m
% This is a script to exercise the function: fcn_Path_findOrthogonalHitFromTraversalToTraversal.m
% This function was written on 2020_11_14 by S. Brennan
% Questions or comments? sbrennan@psu.edu

% Revision history
% 2020_11_10
% - first write of the code
% 2020_11_14
% - prep for Path class
% 2020_12_25
% - include situation where central path and nearby path are the same
% 2021_01_07
% - lots of bug fixes as we demo for the team (lol)
% 2021_01_09
% - added more comments during clean-up
% 2022_01_03
% - added more checks for positive and neg case distances
% - output negative distances if in negative direction

close all;

%% BASIC example: Parallel lines, query is in middle area
figNum = 10001;
fprintf(1,'Figure %.0f: BASIC example: Parallel lines, query is in middle area\n',figNum);
figure(figNum); clf;

stations = 1; % Define the station

% Create a dummy central path and convert it to a traversal
central_path = [0 0; 2 0];  
central_traversal = fcn_Path_convertPathToTraversalStructure(central_path);

% Define a "nearby" path and convert it to a traversal
nearby_path = [0 4; 2 4];
nearby_traversal =  fcn_Path_convertPathToTraversalStructure(nearby_path);

% Set default values
flag_rounding_type = 3;
search_radius = 5;


% Calculate the closest point and distance on the nearby path
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromTraversalToTraversal(stations,...
    central_traversal,nearby_traversal,...
    flag_rounding_type,search_radius,figNum);

% title(titleString, 'Interpreter','none');

print_results(stations,closest_path_point,distances);

% Check variable types
assert(isnumeric(closest_path_point));
assert(isnumeric(distances));

% Check variable sizes
assert(isequal(size(closest_path_point),[1 2]));
assert(isequal(size(distances),[1 1]));

% Check variable values
assert(isequal(round(closest_path_point,4),[1     4]));
assert(isequal(round(distances,4),[4])); %#ok<*NBRAK>

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC example: parallel lines, negative
figNum = 10002;
fprintf(1,'Figure %.0f: BASIC example: parallel lines, negative\n',figNum);
figure(figNum); clf;

stations = 1; % Define the station

% Create a dummy central path and convert it to a traversal
central_path = [0 0; 2 0];  
central_traversal = fcn_Path_convertPathToTraversalStructure(central_path);

% Define a "nearby" path and convert it to a traversal
nearby_path = [0 -4; 2 -4];
nearby_traversal =  fcn_Path_convertPathToTraversalStructure(nearby_path);

% Set default values
flag_rounding_type = 3;
search_radius = 5;

% Calculate the closest point and distance on the nearby path
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromTraversalToTraversal(stations,...
    central_traversal,nearby_traversal,...
    flag_rounding_type,search_radius,figNum);

% title(titleString, 'Interpreter','none');

print_results(stations,closest_path_point,distances);

% Check variable types
assert(isnumeric(closest_path_point));
assert(isnumeric(distances));

% Check variable sizes
assert(isequal(size(closest_path_point),[1 2]));
assert(isequal(size(distances),[1 1]));

% Check variable values
assert(isequal(round(closest_path_point,4),[1     -4]));
assert(isequal(round(distances,4),[-4]));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% BASIC example: angled line segment adjacent to endpoint query
figNum = 10003;
fprintf(1,'Figure %.0f: BASIC example: angled line segment adjacent to endpoint query\n',figNum);
figure(figNum); clf;

stations = 1;
central_path = [0 0; 2 0];
central_traversal = fcn_Path_convertPathToTraversalStructure(central_path);

nearby_path = [0 4; 2 7];
nearby_traversal =  fcn_Path_convertPathToTraversalStructure(nearby_path);

% Set default values
flag_rounding_type = 3;
search_radius = 10;

% Calculate the closest point and distance on the nearby path
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromTraversalToTraversal(stations,...
    central_traversal,nearby_traversal,...
    flag_rounding_type,search_radius,figNum);

% title(titleString, 'Interpreter','none');

print_results(stations,closest_path_point,distances);

% Check variable types
assert(isnumeric(closest_path_point));
assert(isnumeric(distances));

% Check variable sizes
assert(isequal(size(closest_path_point),[1 2]));
assert(isequal(size(distances),[1 1]));

% Check variable values
assert(isequal(round(closest_path_point,4),[1.0000    5.5000]));
assert(isequal(round(distances,4),[5.5000]));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% BASIC example: angled line segment adjacent to endpoint query 
figNum = 10004;
fprintf(1,'Figure %.0f: BASIC example: angled line segment adjacent to endpoint query \n',figNum);
figure(figNum); clf;

stations = 10;
central_path = [0 0; 10 0];
central_traversal = ...
    fcn_Path_convertPathToTraversalStructure(central_path);
nearby_path = [0 4; 10 7];
nearby_traversal = ...
    fcn_Path_convertPathToTraversalStructure(nearby_path);

% Set default values
flag_rounding_type = 3;
search_radius = 20;

% Calculate the closest point and distance on the nearby path
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromTraversalToTraversal(stations,...
    central_traversal,nearby_traversal,...
    flag_rounding_type,search_radius,figNum);

% title(titleString, 'Interpreter','none');

print_results(stations,closest_path_point,distances);

% Check variable types
assert(isnumeric(closest_path_point));
assert(isnumeric(distances));

% Check variable sizes
assert(isequal(size(closest_path_point),[1 2]));
assert(isequal(size(distances),[1 1]));

% Check variable values
assert(isequal(round(closest_path_point,4),[10     7]));
assert(isequal(round(distances,4),[7]));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% BASIC example: Angled line segment adjacent to startpoint query
figNum = 10005;
fprintf(1,'Figure %.0f: BASIC example: Angled line segment adjacent to startpoint query\n',figNum);
figure(figNum); clf;

stations = 0;
central_path = [0 0; 10 0];
central_traversal = fcn_Path_convertPathToTraversalStructure(central_path);

nearby_path = [-1 4; 12 7];
nearby_traversal =  fcn_Path_convertPathToTraversalStructure(nearby_path);

% Set default values
flag_rounding_type = 3;
search_radius = 20;

% Calculate the closest point and distance on the nearby path
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromTraversalToTraversal(stations,...
    central_traversal,nearby_traversal,...
    flag_rounding_type,search_radius,figNum);

% title(titleString, 'Interpreter','none');

print_results(stations,closest_path_point,distances);

% Check variable types
assert(isnumeric(closest_path_point));
assert(isnumeric(distances));

% Check variable sizes
assert(isequal(size(closest_path_point),[1 2]));
assert(isequal(size(distances),[1 1]));

% Check variable values
assert(isequal(round(closest_path_point,4),[0    4.2308]));
assert(isequal(round(distances,4),[4.2308]));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% BASIC example: parallel line segment adjacent to startpoint query
% Query point is right at start, so need to check it will not "miss"
figNum = 10006;
fprintf(1,'Figure %.0f: BASIC example: parallel line segment adjacent to startpoint query\n',figNum);
figure(figNum); clf;

stations = 0;
central_path = [0 0; 10 0];
central_traversal = fcn_Path_convertPathToTraversalStructure(central_path);

nearby_path = [0 4; 10 4];
nearby_traversal =  fcn_Path_convertPathToTraversalStructure(nearby_path);

% Set default values
flag_rounding_type = 3;
search_radius = 20;

% Calculate the closest point and distance on the nearby path
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromTraversalToTraversal(stations,...
    central_traversal,nearby_traversal,...
    flag_rounding_type,search_radius,figNum);

% title(titleString, 'Interpreter','none');

print_results(stations,closest_path_point,distances);

% Check variable types
assert(isnumeric(closest_path_point));
assert(isnumeric(distances));

% Check variable sizes
assert(isequal(size(closest_path_point),[1 2]));
assert(isequal(size(distances),[1 1]));

% Check variable values
assert(isequal(round(closest_path_point,4),[0     4]));
assert(isequal(round(distances,4),[4]));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% BASIC example: central path and nearby path are the same
% We should get that the very first point is the station point
figNum = 10007;
fprintf(1,'Figure %.0f: BASIC example: central path and nearby path are the same\n',figNum);
figure(figNum); clf;

stations = 1;
flag_rounding_type = 3;
search_radius = 10;

central_path = [0 0; 2 2];
central_traversal = fcn_Path_convertPathToTraversalStructure(central_path);

nearby_path = central_path;
nearby_traversal =  fcn_Path_convertPathToTraversalStructure(nearby_path);

% Calculate the closest point and distance on the nearby path
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromTraversalToTraversal(stations,...
    central_traversal,nearby_traversal,...
    flag_rounding_type,search_radius,figNum);

% title(titleString, 'Interpreter','none');

print_results(stations,closest_path_point,distances);

% Check variable types
assert(isnumeric(closest_path_point));
assert(isnumeric(distances));

% Check variable sizes
assert(isequal(size(closest_path_point),[1 2]));
assert(isequal(size(distances),[1 1]));

% Check variable values
assert(isequal(round(closest_path_point,4),[0.7071    0.7071]));
assert(isequal(round(distances,4),[0]));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% BASIC example: central path and query point do not hit anything
% We should get NaN values

figNum = 10008;
fprintf(1,'Figure %.0f: BASIC example: central path and query point do not hit anything\n',figNum);
figure(figNum); clf;

stations = 1;
flag_rounding_type = 3;
search_radius = 10;

central_path = [0 0; 2 0];
central_traversal = fcn_Path_convertPathToTraversalStructure(central_path);

nearby_path = [5 5; 8 5];
nearby_traversal =  fcn_Path_convertPathToTraversalStructure(nearby_path);

% Calculate the closest point and distance on the nearby path
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromTraversalToTraversal(stations,...
    central_traversal,nearby_traversal,...
    flag_rounding_type,search_radius,figNum);

% title(titleString, 'Interpreter','none');

print_results(stations,closest_path_point,distances);

% Check variable types
assert(all(isnan(closest_path_point)));
assert(all(isnan(distances)));

% Check variable sizes
assert(isequal(size(closest_path_point),[1 2]));
assert(isequal(size(distances),[1 1]));

% Check variable values
% assert(isequal(round(closest_path_point,4),[0.7071    0.7071]));
% assert(isequal(round(distances,4),[0]));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));



%% 
close all

%% Showing flag_rounding_type
figNum = 20001;
fprintf(1,'Figure %.0f: Showing flag_rounding_type\n',figNum);
figure(figNum); clf;

% Set up data
central_path = [0 0; 1 1; 2 0];
central_traversal = fcn_Path_convertPathToTraversalStructure(central_path);
nearby_path = [-1 0.5; 0.5 2; 1.5 2; 3 0.5];
nearby_traversal =  fcn_Path_convertPathToTraversalStructure(nearby_path);
stations = [0; 1; 2^0.5-0.1; 2^0.5; 2^0.5+.1; 2; central_traversal.Station(end)];
search_radius = 1.5; % Distance to search for nearby segments

% AVERAGING example 1 - default setting
subplot(2,2,1);
flag_rounding_type = 1;  % use orthogonal projection of prior segment
% flag_rounding_type = 2;  % use orthogonal projection of following segment
% flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
% flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromTraversalToTraversal(stations,central_traversal,nearby_traversal,flag_rounding_type, search_radius, figNum);
print_results(stations,closest_path_point,distances);
title('Vertex projection via prior segment (default, flag=1)');

% AVERAGING example 2 - use following segment
subplot(2,2,2);
% flag_rounding_type = 1;  % use orthogonal projection of prior segment
flag_rounding_type = 2;  % use orthogonal projection of following segment
% flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
% flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromTraversalToTraversal(stations,central_traversal,nearby_traversal,flag_rounding_type, search_radius, figNum);
print_results(stations,closest_path_point,distances);
title('Vertex projection via following segment (flag=2)');

% AVERAGING example 3 - use average of both segments
subplot(2,2,3)
% flag_rounding_type = 1;  % use orthogonal projection of prior segment
% flag_rounding_type = 2;  % use orthogonal projection of following segment
flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
% flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromTraversalToTraversal(stations,central_traversal,nearby_traversal,flag_rounding_type, search_radius, figNum);
print_results(stations,closest_path_point,distances);
title('Vertex projection via averaging prior and following segment at vertex (flag=3)');

% AVERAGING example 4 - use average always
subplot(2,2,4)
% flag_rounding_type = 1;  % use orthogonal projection of prior segment
% flag_rounding_type = 2;  % use orthogonal projection of following segment
% flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromTraversalToTraversal(stations,central_traversal,nearby_traversal,flag_rounding_type, search_radius, figNum);
print_results(stations,closest_path_point,distances);
title('Vertex projection via interpolation (flag=4)');

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% NEGATIVE examples
figNum = 20002;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

% Prep the example and workspace
central_path = [-2 1; 1 4; 3 2];
central_traversal = fcn_Path_convertPathToTraversalStructure(central_path);
nearby_path = [-1 0.5; 0.5 2; 1.5 2; 3 0.5];
nearby_traversal =  fcn_Path_convertPathToTraversalStructure(nearby_path);
stations = [0; 1.5; 3; 3.5; 18^0.5-0.1; 18^0.5; 18^0.5+.1; 5; 5.5; 6.5; central_traversal.Station(end)];
search_radius = 1.5;

% NEGATIVE example 1 - default setting
subplot(2,2,1);
flag_rounding_type = 1;  % use orthogonal projection of prior segment
% flag_rounding_type = 2;  % use orthogonal projection of following segment
% flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
% flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromTraversalToTraversal(stations,central_traversal,nearby_traversal,flag_rounding_type, search_radius, figNum);
print_results(stations,closest_path_point,distances);
title('Vertex projection via prior segment (default, flag=1)');

% NEGATIVE example 2 - using following
subplot(2,2,2);
% flag_rounding_type = 1;  % use orthogonal projection of prior segment
flag_rounding_type = 2;  % use orthogonal projection of following segment
% flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
% flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromTraversalToTraversal(stations,central_traversal,nearby_traversal,flag_rounding_type, search_radius, figNum);
print_results(stations,closest_path_point,distances);
title('Vertex projection via following segment (flag=2)');

% NEGATIVE example 3 - using average at apex only
subplot(2,2,3);
% flag_rounding_type = 1;  % use orthogonal projection of prior segment
% flag_rounding_type = 2;  % use orthogonal projection of following segment
flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
% flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromTraversalToTraversal(stations,central_traversal,nearby_traversal,flag_rounding_type, search_radius, figNum);
print_results(stations,closest_path_point,distances);
title('Vertex projection via averaging prior and following segment at vertex (flag=3)');

% NEGATIVE example 4 - using average always
subplot(2,2,4);
% flag_rounding_type = 1;  % use orthogonal projection of prior segment
% flag_rounding_type = 2;  % use orthogonal projection of following segment
% flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromTraversalToTraversal(stations,central_traversal,nearby_traversal,flag_rounding_type, search_radius, figNum);
print_results(stations,closest_path_point,distances);
title('Vertex projection via averaging everywhere (flag=4)');

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% AVERAGING examples with search radius limitation
figNum = 20003;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

% Set up data
central_path = [0 0; 1 1; 2 0];
central_traversal = fcn_Path_convertPathToTraversalStructure(central_path);
nearby_path = [-1 0.5; 0 2.5; 0.5 2; 1.5 2; 2 1; 3 3; 3 0.5];
nearby_traversal =  fcn_Path_convertPathToTraversalStructure(nearby_path);
stations = [0; 1; 2^0.5-0.1; 2^0.5; 2^0.5+.1; 2; central_traversal.Station(end)];
search_radius = 1.5; % Distance to search for nearby segments

% AVERAGING example 1 - default setting
subplot(2,2,1);
flag_rounding_type = 1;  % use orthogonal projection of prior segment
% flag_rounding_type = 2;  % use orthogonal projection of following segment
% flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
% flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromTraversalToTraversal(stations,central_traversal,nearby_traversal,flag_rounding_type, search_radius, figNum);
print_results(stations,closest_path_point,distances);
title('Vertex projection via prior segment (default, flag=1), search radius limited to 1.5');

% AVERAGING example 2 - use following segment
subplot(2,2,2);
% flag_rounding_type = 1;  % use orthogonal projection of prior segment
flag_rounding_type = 2;  % use orthogonal projection of following segment
% flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
% flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromTraversalToTraversal(stations,central_traversal,nearby_traversal,flag_rounding_type, search_radius, figNum);
print_results(stations,closest_path_point,distances);
title('Vertex projection via following segment (flag=2), search radius limited to 1.5');

% AVERAGING example 3 - use average of both segments
subplot(2,2,3);
% flag_rounding_type = 1;  % use orthogonal projection of prior segment
% flag_rounding_type = 2;  % use orthogonal projection of following segment
flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
% flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromTraversalToTraversal(stations,central_traversal,nearby_traversal,flag_rounding_type, search_radius, figNum);
print_results(stations,closest_path_point,distances);
title('Vertex projection via averaging prior and following segment at vertex (flag=3), search radius limited to 1.5');

% AVERAGING example 4 - use average always
subplot(2,2,4);
% flag_rounding_type = 1;  % use orthogonal projection of prior segment
% flag_rounding_type = 2;  % use orthogonal projection of following segment
% flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromTraversalToTraversal(stations,central_traversal,nearby_traversal,flag_rounding_type, search_radius, figNum);
print_results(stations,closest_path_point,distances);
title('Vertex projection via averaging everywhere (flag=4), search radius limited to 1.5');

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% NEGATIVE examples with search radius limitation
figNum = 20004;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

% Prep the example and workspace
central_path = [-2 1; 1 4; 3 2];
central_traversal = fcn_Path_convertPathToTraversalStructure(central_path);
nearby_path = [-1 0.5; 0.5 2; 1.5 2; 3 0.5];
nearby_traversal =  fcn_Path_convertPathToTraversalStructure(nearby_path);
stations = [0; 1.5; 3; 3.5; 18^0.5-0.1; 18^0.5; 18^0.5+.1; 5; 5.5; 6.5; central_traversal.Station(end)];
search_radius = 1.5;

% NEGATIVE example 1 - default setting
subplot(2,2,1);
flag_rounding_type = 1;  % use orthogonal projection of prior segment
% flag_rounding_type = 2;  % use orthogonal projection of following segment
% flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
% flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromTraversalToTraversal(stations,central_traversal,nearby_traversal,flag_rounding_type, search_radius, figNum);
print_results(stations,closest_path_point,distances);
title('Vertex projection via prior segment (default, flag=1)');

% NEGATIVE example 2 - using following
subplot(2,2,2);
% flag_rounding_type = 1;  % use orthogonal projection of prior segment
flag_rounding_type = 2;  % use orthogonal projection of following segment
% flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
% flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromTraversalToTraversal(stations,central_traversal,nearby_traversal,flag_rounding_type, search_radius, figNum);
print_results(stations,closest_path_point,distances);
title('Vertex projection via following segment (flag=2)');

% NEGATIVE example 3 - using average at apex only
subplot(2,2,3);
% flag_rounding_type = 1;  % use orthogonal projection of prior segment
% flag_rounding_type = 2;  % use orthogonal projection of following segment
flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
% flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromTraversalToTraversal(stations,central_traversal,nearby_traversal,flag_rounding_type, search_radius, figNum);
print_results(stations,closest_path_point,distances);
title('Vertex projection via averaging prior and following segment at vertex (flag=3)');

% NEGATIVE example 4 - using average always
subplot(2,2,4);
% flag_rounding_type = 1;  % use orthogonal projection of prior segment
% flag_rounding_type = 2;  % use orthogonal projection of following segment
% flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromTraversalToTraversal(stations,central_traversal,nearby_traversal,flag_rounding_type, search_radius, figNum);
print_results(stations,closest_path_point,distances);
title('Vertex projection via averaging everywhere (flag=4)');

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%%
close all;

%% MULTICROSS examples
figNum = 30001;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

search_radius = 1.5;

% Setup
central_path = [-2 1; 1 4; 3 2; 5 2; 6 3; 7 2];
central_traversal = fcn_Path_convertPathToTraversalStructure(central_path);
nearby_path = [-1 0.5; 0.5 2; 1.5 2; 3 0.5; 4 3; 5 4; 6 3; 7 1];
nearby_traversal =  fcn_Path_convertPathToTraversalStructure(nearby_path);
step_size = 0.2;
stations = sort([[0:step_size:central_traversal.Station(end)]'; central_traversal.Station]);
stations = unique(stations);

% MULTICROSS example 1 - default setting
subplot(2,2,1);
flag_rounding_type = 1;  % use orthogonal projection of prior segment
% flag_rounding_type = 2;  % use orthogonal projection of following segment
% flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
% flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromTraversalToTraversal(stations,central_traversal,nearby_traversal,flag_rounding_type, search_radius, figNum);
print_results(stations,closest_path_point,distances);
title('Multicross example using projection via prior segment (default)');

% MULTICROSS example 2 - using following
subplot(2,2,2);
% flag_rounding_type = 1;  % use orthogonal projection of prior segment
flag_rounding_type = 2;  % use orthogonal projection of following segment
% flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
% flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromTraversalToTraversal(stations,central_traversal,nearby_traversal,flag_rounding_type, search_radius, figNum);
print_results(stations,closest_path_point,distances);
title('Multicross example using projection via following segment');

% MULTICROSS example 3 - using average at apex only
subplot(2,2,3);
% flag_rounding_type = 1;  % use orthogonal projection of prior segment
% flag_rounding_type = 2;  % use orthogonal projection of following segment
flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
% flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromTraversalToTraversal(stations,central_traversal,nearby_traversal,flag_rounding_type, search_radius, figNum);
print_results(stations,closest_path_point,distances);
title('Multicross example using projection via averaging of prior and following segment only at apex');


% MULTICROSS example 4 - using average always
subplot(2,2,4);
% flag_rounding_type = 1;  % use orthogonal projection of prior segment
% flag_rounding_type = 2;  % use orthogonal projection of following segment
% flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromTraversalToTraversal(stations,central_traversal,nearby_traversal,flag_rounding_type, search_radius, figNum);
print_results(stations,closest_path_point,distances);
title('Multicross example using projection via averaging of prior and following segment always');

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%%

close all;

%% Real path examples
figNum = 40001;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

% Fill in some dummy data
paths_array = fcn_Path_fillSamplePaths;

% Convert paths to traversal structures
for i_Path = 1:length(paths_array)
    traversal = fcn_Path_convertPathToTraversalStructure(paths_array{i_Path});
    data.traversal{i_Path} = traversal;
end

% Call the plot command to show results in XY
flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints

central_traversal = data.traversal{1};
step_size = 10;
% stations = sort([[0:step_size:central_traversal.Station(end)]'; central_traversal.Station]);
stations = [0:step_size:central_traversal.Station(end)]';
stations = unique(stations);

for i_Path = 1:length(paths_array)
    nearby_traversal  = data.traversal{i_Path};

    [closest_path_point,distances] = ...
        fcn_Path_findOrthogonalHitFromTraversalToTraversal(stations,central_traversal,nearby_traversal,flag_rounding_type,30,figNum); %#ok<ASGLU>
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


stations = 1;
central_path = [0 0; 2 0];
central_traversal = fcn_Path_convertPathToTraversalStructure(central_path);

nearby_path = [0 4; 2 7];
nearby_traversal =  fcn_Path_convertPathToTraversalStructure(nearby_path);

% Set default values
flag_rounding_type = 3;
search_radius = 10;

% Calculate the closest point and distance on the nearby path
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromTraversalToTraversal(stations,...
    central_traversal,nearby_traversal,...
    flag_rounding_type,search_radius,[]);

% Check variable types
assert(isnumeric(closest_path_point));
assert(isnumeric(distances));

% Check variable sizes
assert(isequal(size(closest_path_point),[1 2]));
assert(isequal(size(distances),[1 1]));

% Check variable values
assert(isequal(round(closest_path_point,4),[1.0000    5.5000]));
assert(isequal(round(distances,4),[5.5000]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: Demo of fast mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);


stations = 1;
central_path = [0 0; 2 0];
central_traversal = fcn_Path_convertPathToTraversalStructure(central_path);

nearby_path = [0 4; 2 7];
nearby_traversal =  fcn_Path_convertPathToTraversalStructure(nearby_path);

% Set default values
flag_rounding_type = 3;
search_radius = 10;

% Calculate the closest point and distance on the nearby path
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromTraversalToTraversal(stations,...
    central_traversal,nearby_traversal,...
    flag_rounding_type,search_radius,-1);

% Check variable types
assert(isnumeric(closest_path_point));
assert(isnumeric(distances));

% Check variable sizes
assert(isequal(size(closest_path_point),[1 2]));
assert(isequal(size(distances),[1 1]));

% Check variable values
assert(isequal(round(closest_path_point,4),[1.0000    5.5000]));
assert(isequal(round(distances,4),[5.5000]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: Fast mode comparisons\n',figNum);
figure(figNum);
close(figNum);


stations = 1;
central_path = [0 0; 2 0];
central_traversal = fcn_Path_convertPathToTraversalStructure(central_path);

nearby_path = [0 4; 2 7];
nearby_traversal =  fcn_Path_convertPathToTraversalStructure(nearby_path);

% Set default values
flag_rounding_type = 3;
search_radius = 10;

Niterations = 20;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    [closest_path_point,distances] = ...
        fcn_Path_findOrthogonalHitFromTraversalToTraversal(stations,...
        central_traversal,nearby_traversal,...
        flag_rounding_type,search_radius,[]);
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    [closest_path_point,distances] = ...
        fcn_Path_findOrthogonalHitFromTraversalToTraversal(stations,...
        central_traversal,nearby_traversal,...
        flag_rounding_type,search_radius,-1);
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



%% BUG case 90101 - stations outside the traversal, in fast mode
% These gave NaN before the 2026_12_26 fix, while normal mode rounds them
central_traversal = fcn_Path_convertPathToTraversalStructure([0 0; 10 0],-1);
nearby_traversal  = fcn_Path_convertPathToTraversalStructure([0 1; 20 1],-1);
[closest_point, distance] = fcn_Path_findOrthogonalHitFromTraversalToTraversal(12,central_traversal,nearby_traversal,[],[],-1);
assert(isequal(closest_point,[10 1]) && 1==distance);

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

%%
function print_results(stations,closest_path_point,distances)
fprintf(1,'\n\nStation \t Location X \t Location Y \t Distance \n');
for i_station =1:length(stations)
    fprintf(1,'%.2f \t\t %.2f \t\t\t %.2f \t\t\t %.2f\n',stations(i_station),closest_path_point(i_station,1),closest_path_point(i_station,2),distances(i_station));
end
end
