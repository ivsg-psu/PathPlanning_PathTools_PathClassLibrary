% script_test_fcn_Path_snapPointToPathViaVectors.m
% This is a script to exercise the function: fcn_Path_snapPointToPathViaVectors.m
% This function was written on 2020_10_10 by S. Brennan, sbrennan@psu.edu

% Revision history:
% 2023_09_28 - S. Brennan
% - documented bug via test case wherein closest path not correctly found
% in prior snap function, fcn_Path_snapPointOntoNearestPath, and copied the
% test script from fcn_Path_snapPointOntoNearestPath into here.
% 2026_12_24 - S. Brennan (drafted with Claude)
% - Added cases for flag_snap_type = 4
% 2026_12_25 - S. Brennan (drafted with Claude)
% - Added BUG cases 90001 to 90005, for 3D paths and HeightMatching
% 2026_12_27 by S. Brennan (drafted with Claude)
% - Added TEST case 29001, for inputs that no case had tried


close all;

%% Basic Example
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 
%   ____            _        ______                           _      
%  |  _ \          (_)      |  ____|                         | |     
%  | |_) | __ _ ___ _  ___  | |__  __  ____ _ _ __ ___  _ __ | | ___ 
%  |  _ < / _` / __| |/ __| |  __| \ \/ / _` | '_ ` _ \| '_ \| |/ _ \
%  | |_) | (_| \__ \ | (__  | |____ >  < (_| | | | | | | |_) | |  __/
%  |____/ \__,_|___/_|\___| |______/_/\_\__,_|_| |_| |_| .__/|_|\___|
%                                                      | |           
%                                                      |_|          
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Basic%20Example
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%§


%% BASIC example
% A simple line segment, a simple query, zero distance in rear segments
figNum = 10001;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

points = [0.5 0.5];
pathXY = [0 0; 2 2];
flag_snap_type = 1;

[closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length,distance_real,distance_imaginary] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);


% Make sure function worked
true_closest_path_point = [0.5 0.5];
true_s_coordinate = 0.5*(2^0.5);
true_first_path_point_index = 1;
true_second_path_point_index = 2;
true_percent_along_length = 0.25;
true_distance_real = 0;
true_distance_imaginary = 0;

assert(isequal(round(closest_path_point,4),round(true_closest_path_point,4)));
assert(isequal(round(s_coordinate,4),round(true_s_coordinate,4)));
assert(isequal(round(first_path_point_index,4),round(true_first_path_point_index,4)));
assert(isequal(round(second_path_point_index,4),round(true_second_path_point_index,4)));
assert(isequal(round(percent_along_length,4),round(true_percent_along_length,4)));
assert(isequal(round(distance_real,4),round(true_distance_real,4)));
assert(isequal(round(distance_imaginary,4),round(true_distance_imaginary,4)));


fprintf(1,['Figure: %d,\n\t\t Closest point is: %.2f %.2f \n' ...
    '\t\t Matched to the path segment given by indices %d and %d, \n' ...
    '\t\t S-coordinate is: %.2f, \n' ...
    '\t\t percent_along_length is: %.2f\n' ...
    '\t\t real distance is: %.2f\n, ' ...
    '\t\t imag distance is %.2f\n, '],...
    figNum, closest_path_point(1,1),closest_path_point(1,2),...
    first_path_point_index,second_path_point_index, ...
    s_coordinate, percent_along_length,...
    distance_real,distance_imaginary);


% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% HARD one - was not working on 2023-09-29, now fixed
figNum = 10002;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

flag_snap_type = 1;
points = [-2 -1]; 
pathXY = [-1 0; 1 0];


% Snap the point onto the path
[closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length,distance_real,distance_imaginary] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);


% Make sure function worked
true_closest_path_point = [-1 0];
true_s_coordinate = -1;
true_first_path_point_index = 1;
true_second_path_point_index = 1;
true_percent_along_length = -0.50;
true_distance_real = -1;
true_distance_imaginary = 1;

assert(isequal(round(closest_path_point,4),round(true_closest_path_point,4)));
assert(isequal(round(s_coordinate,4),round(true_s_coordinate,4)));
assert(isequal(round(first_path_point_index,4),round(true_first_path_point_index,4)));
assert(isequal(round(second_path_point_index,4),round(true_second_path_point_index,4)));
assert(isequal(round(percent_along_length,4),round(true_percent_along_length,4)));
assert(isequal(round(distance_real,4),round(true_distance_real,4)));
assert(isequal(round(distance_imaginary,4),round(true_distance_imaginary,4)));

% Print results to the workspace
fprintf(1,'Figure: %d\n',figNum);
fprintf(1,'\t\t Closest point is: %.2f %.2f \n',...
    closest_path_point(1,1),closest_path_point(1,2));
fprintf(1,'\t\t Matched to the path segment given by indices %d and %d, \n',...
    first_path_point_index,second_path_point_index);
fprintf(1,'\t\t S-coordinate is: %.2f, \n',...
        s_coordinate);
fprintf(1,'\t\t percent_along_length is: %.2f\n',percent_along_length);


% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% Testing percentage after end
figNum = 10003;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

flag_snap_type = 1;
points = [2 1]; 
pathXY = [-1 0; 1 0];

% Snap the point onto the path
[closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length,distance_real,distance_imaginary] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);


% Make sure function worked
true_closest_path_point = [1 0];
true_s_coordinate = 3;
true_first_path_point_index = 2;
true_second_path_point_index = 2;
true_percent_along_length = 1.50;
true_distance_real = 1;
true_distance_imaginary = -1;

assert(isequal(round(closest_path_point,4),round(true_closest_path_point,4)));
assert(isequal(round(s_coordinate,4),round(true_s_coordinate,4)));
assert(isequal(round(first_path_point_index,4),round(true_first_path_point_index,4)));
assert(isequal(round(second_path_point_index,4),round(true_second_path_point_index,4)));
assert(isequal(round(percent_along_length,4),round(true_percent_along_length,4)));
assert(isequal(round(distance_real,4),round(true_distance_real,4)));
assert(isequal(round(distance_imaginary,4),round(true_distance_imaginary,4)));

% Print results to the workspace
fprintf(1,'Figure: %d\n',figNum);
fprintf(1,'\t\t Closest point is: %.2f %.2f \n',...
    closest_path_point(1,1),closest_path_point(1,2));
fprintf(1,'\t\t Matched to the path segment given by indices %d and %d, \n',...
    first_path_point_index,second_path_point_index);
fprintf(1,'\t\t S-coordinate is: %.2f, \n',...
        s_coordinate);
fprintf(1,'\t\t percent_along_length is: %.2f\n',percent_along_length);

%% HARD one 
% A 90-degree line segment with multiple surrounding queries
%XY_points = XY_points(6,:);
figNum = 10004;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

flag_snap_type = 1;
points = [2 0]; 
pathXY = [-1 0; 1 0; 1 -1];

% Snap the point onto the path
[closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length,distance_real,distance_imaginary] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);


% Make sure function worked
true_closest_path_point = [1 0];
true_s_coordinate = 2;
true_first_path_point_index = 2;
true_second_path_point_index = 2;
true_percent_along_length = 0;
true_distance_real = 0;
true_distance_imaginary = -1;

assert(isequal(round(closest_path_point,4),round(true_closest_path_point,4)));
assert(isequal(round(s_coordinate,4),round(true_s_coordinate,4)));
assert(isequal(round(first_path_point_index,4),round(true_first_path_point_index,4)));
assert(isequal(round(second_path_point_index,4),round(true_second_path_point_index,4)));
assert(isequal(round(percent_along_length,4),round(true_percent_along_length,4)));
assert(isequal(round(distance_real,4),round(true_distance_real,4)));
assert(isequal(round(distance_imaginary,4),round(true_distance_imaginary,4)));

% Print results to the workspace
fprintf(1,'Figure: %d\n',figNum);
fprintf(1,'\t\t Closest point is: %.2f %.2f \n',...
    closest_path_point(1,1),closest_path_point(1,2));
fprintf(1,'\t\t Matched to the path segment given by indices %d and %d, \n',...
    first_path_point_index,second_path_point_index);
fprintf(1,'\t\t S-coordinate is: %.2f, \n',...
        s_coordinate);
fprintf(1,'\t\t percent_along_length is: %.2f\n',percent_along_length);


% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% HARD one - was not working on 2023-08-27, now fixed
figNum = 10005;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

flag_snap_type = 1;
points = [2 0]; 
pathXY = [-1 0; 1 0; 1 -1];

% Snap the point onto the path
[closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length,distance_real,distance_imaginary] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);


% Make sure function worked
true_closest_path_point = [1 0];
true_s_coordinate = 2;
true_first_path_point_index = 2;
true_second_path_point_index = 2;
true_percent_along_length = 0;
true_distance_real = 0;
true_distance_imaginary = -1;

assert(isequal(round(closest_path_point,4),round(true_closest_path_point,4)));
assert(isequal(round(s_coordinate,4),round(true_s_coordinate,4)));
assert(isequal(round(first_path_point_index,4),round(true_first_path_point_index,4)));
assert(isequal(round(second_path_point_index,4),round(true_second_path_point_index,4)));
assert(isequal(round(percent_along_length,4),round(true_percent_along_length,4)));
assert(isequal(round(distance_real,4),round(true_distance_real,4)));
assert(isequal(round(distance_imaginary,4),round(true_distance_imaginary,4)));

% Print results to the workspace
fprintf(1,'Figure: %d\n',figNum);
fprintf(1,'\t\t Closest point is: %.2f %.2f \n',...
    closest_path_point(1,1),closest_path_point(1,2));
fprintf(1,'\t\t Matched to the path segment given by indices %d and %d, \n',...
    first_path_point_index,second_path_point_index);
fprintf(1,'\t\t S-coordinate is: %.2f, \n',...
        s_coordinate);
fprintf(1,'\t\t percent_along_length is: %.2f\n',percent_along_length);


% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% HARD one - was not working on 2023-08-27, now fixed
figNum = 10006;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

flag_snap_type = 2;
points = [1 1]; 
pathXY = [-1 0; 1 0; 1 -1];


% Snap the point onto the path
[closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length,distance_real,distance_imaginary] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);


% Make sure function worked
true_closest_path_point = [1 0];
true_s_coordinate = 2;
true_first_path_point_index = 2;
true_second_path_point_index = 2;
true_percent_along_length = 0;
true_distance_real = 0;
true_distance_imaginary = 1;

assert(isequal(round(closest_path_point,4),round(true_closest_path_point,4)));
assert(isequal(round(s_coordinate,4),round(true_s_coordinate,4)));
assert(isequal(round(first_path_point_index,4),round(true_first_path_point_index,4)));
assert(isequal(round(second_path_point_index,4),round(true_second_path_point_index,4)));
assert(isequal(round(percent_along_length,4),round(true_percent_along_length,4)));
assert(isequal(round(distance_real,4),round(true_distance_real,4)));
assert(isequal(round(distance_imaginary,4),round(true_distance_imaginary,4)));

% Print results to the workspace
fprintf(1,'Figure: %d\n',figNum);
fprintf(1,'\t\t Closest point is: %.2f %.2f \n',...
    closest_path_point(1,1),closest_path_point(1,2));
fprintf(1,'\t\t Matched to the path segment given by indices %d and %d, \n',...
    first_path_point_index,second_path_point_index);
fprintf(1,'\t\t S-coordinate is: %.2f, \n',...
        s_coordinate);
fprintf(1,'\t\t percent_along_length is: %.2f\n',percent_along_length);


% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% Known fail case - requires different function approach
% There is a point ON the path, and yet it is snapping to a different
% portion of the path. This is because the snap function FIRST finds the
% closest vertx point on the path to the query point, and if this closet
% point is on a path segment nearby but NOT the closest, the closest path
% will not be checked.
figNum = 10007;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

flag_snap_type = 1;
points = [1 1]; 
pathXY = [-5 1; 5 1; 5 0; 2 0; 2 2];

% Snap the point onto the path
[closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length,distance_real,distance_imaginary] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);


% Make sure function worked
true_closest_path_point = [1 1];
true_s_coordinate = 6;
true_first_path_point_index = 1;
true_second_path_point_index = 2;
true_percent_along_length = 0.6;
true_distance_real = 0;
true_distance_imaginary = 0;

assert(isequal(round(closest_path_point,4),round(true_closest_path_point,4)));
assert(isequal(round(s_coordinate,4),round(true_s_coordinate,4)));
assert(isequal(round(first_path_point_index,4),round(true_first_path_point_index,4)));
assert(isequal(round(second_path_point_index,4),round(true_second_path_point_index,4)));
assert(isequal(round(percent_along_length,4),round(true_percent_along_length,4)));
assert(isequal(round(distance_real,4),round(true_distance_real,4)));
assert(isequal(round(distance_imaginary,4),round(true_distance_imaginary,4)));

% Print results to the workspace
fprintf(1,'Figure: %d\n',figNum);
fprintf(1,'\t\t Closest point is: %.2f %.2f \n',...
    closest_path_point(1,1),closest_path_point(1,2));
fprintf(1,'\t\t Matched to the path segment given by indices %d and %d, \n',...
    first_path_point_index,second_path_point_index);
fprintf(1,'\t\t S-coordinate is: %.2f, \n',...
        s_coordinate);
fprintf(1,'\t\t percent_along_length is: %.2f\n',percent_along_length);


% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC example 0.1
% A simple line segment, a simple query, zero distance in rear segments,
% negative percent length
figNum = 10008;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

points = [-0.5 -0.5];
pathXY = [0 0;2 2];
flag_snap_type = 1;

[closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length,distance_real,distance_imaginary] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);
fprintf(1,['Figure: %d,\n\t\t Closest point is: %.2f %.2f \n' ...
    '\t\t Matched to the path segment given by indices %d and %d, \n' ...
    '\t\t S-coordinate is: %.2f, \n' ...
    '\t\t percent_along_length is: %.2f\n' ...
    '\t\t real distance is: %.2f\n, ' ...
    '\t\t imag distance is %.2f\n, '],...
    figNum, closest_path_point(1,1),closest_path_point(1,2),...
    first_path_point_index,second_path_point_index, ...
    s_coordinate, percent_along_length,...
    distance_real,distance_imaginary);


% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC example 0.2
% A simple line segment, a simple query, zero distance in rear segments,
% positive percent length over 100%
figNum = 10009;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

points = [3 3];
pathXY = [0 0;2 2];
flag_snap_type = 1;

[closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length,distance_real,distance_imaginary] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);
fprintf(1,['Figure: %d,\n\t\t Closest point is: %.2f %.2f \n' ...
    '\t\t Matched to the path segment given by indices %d and %d, \n' ...
    '\t\t S-coordinate is: %.2f, \n' ...
    '\t\t percent_along_length is: %.2f\n' ...
    '\t\t real distance is: %.2f\n, ' ...
    '\t\t imag distance is %.2f\n, '],...
    figNum, closest_path_point(1,1),closest_path_point(1,2),...
    first_path_point_index,second_path_point_index, ...
    s_coordinate, percent_along_length,...
    distance_real,distance_imaginary);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC example 1
% A simple line segment, a simple query, positive distance in rear segments
figNum = 10010;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

points = [0.5 1.5];
pathXY = [0 0;3 0; 5 2; 8 2];
flag_snap_type = 1;

[closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length,distance_real,distance_imaginary] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);
fprintf(1,['Figure: %d,\n\t\t Closest point is: %.2f %.2f \n' ...
    '\t\t Matched to the path segment given by indices %d and %d, \n' ...
    '\t\t S-coordinate is: %.2f, \n' ...
    '\t\t percent_along_length is: %.2f\n' ...
    '\t\t real distance is: %.2f\n, ' ...
    '\t\t imag distance is %.2f\n, '],...
    figNum, closest_path_point(1,1),closest_path_point(1,2),...
    first_path_point_index,second_path_point_index, ...
    s_coordinate, percent_along_length,...
    distance_real,distance_imaginary);


% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC example 1.1
% A simple line segment, a simple query, negative distance in both front
% and rear segments
figNum = 10011;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;


points = [4.5 1];
pathXY = [0 0;3 0; 5 2; 8 2];

flag_snap_type = 1;

[closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length,distance_real,distance_imaginary] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);
fprintf(1,['Figure: %d,\n\t\t Closest point is: %.2f %.2f \n' ...
    '\t\t Matched to the path segment given by indices %d and %d, \n' ...
    '\t\t S-coordinate is: %.2f, \n' ...
    '\t\t percent_along_length is: %.2f\n' ...
    '\t\t real distance is: %.2f\n, ' ...
    '\t\t imag distance is %.2f\n, '],...
    figNum, closest_path_point(1,1),closest_path_point(1,2),...
    first_path_point_index,second_path_point_index, ...
    s_coordinate, percent_along_length,...
    distance_real,distance_imaginary);


% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC example 1.2
% A simple line segment, a simple query, negative distance in both front
% and rear segments
points = [5.4 1.5];
pathXY = [0 0;3 0; 5 2; 8 2];

flag_snap_type = 1;

figNum = 111;
[closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length,distance_real,distance_imaginary] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);
fprintf(1,['Figure: %d,\n\t\t Closest point is: %.2f %.2f \n' ...
    '\t\t Matched to the path segment given by indices %d and %d, \n' ...
    '\t\t S-coordinate is: %.2f, \n' ...
    '\t\t percent_along_length is: %.2f\n' ...
    '\t\t real distance is: %.2f\n, ' ...
    '\t\t imag distance is %.2f\n, '],...
    figNum, closest_path_point(1,1),closest_path_point(1,2),...
    first_path_point_index,second_path_point_index, ...
    s_coordinate, percent_along_length,...
    distance_real,distance_imaginary);


% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% BASIC example 1.3
% A simple line segment, a simple query, postive distance in both front
% and rear segments
figNum = 10012;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

points = [2 3];
pathXY = [0 0;3 0; 5 2; 8 2];

flag_snap_type = 1;

[closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length,distance_real,distance_imaginary] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);
fprintf(1,['Figure: %d,\n\t\t Closest point is: %.2f %.2f \n' ...
    '\t\t Matched to the path segment given by indices %d and %d, \n' ...
    '\t\t S-coordinate is: %.2f, \n' ...
    '\t\t percent_along_length is: %.2f\n' ...
    '\t\t real distance is: %.2f\n, ' ...
    '\t\t imag distance is %.2f\n, '],...
    figNum, closest_path_point(1,1),closest_path_point(1,2),...
    first_path_point_index,second_path_point_index, ...
    s_coordinate, percent_along_length,...
    distance_real,distance_imaginary);


% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC example 2
% A simple line segment, a simple query, negative distance purely in rear
% segment
figNum = 10013;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

points = [0.5 -1];
pathXY = [0 0;3 0; 5 2; 8 2];

flag_snap_type = 1;

[closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);
fprintf(1,'Figure: %d,\n\t\t Closest point is: %.2f %.2f \n\t\t Matched to the path segment given by indices %d and %d, \n\t\t S-coordinate is: %.2f, \n\t\t percent_along_length is: %.2f\n',...
    figNum, closest_path_point(1,1),closest_path_point(1,2),...
    first_path_point_index,second_path_point_index, ...
    s_coordinate, percent_along_length);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC example 3
% A simple line segment, a pre-start query, positive distance
figNum = 10014;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

points = [-0.5 1];
pathXY = [0 0;3 0; 5 2; 8 2];

flag_snap_type = 1;

[closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);
fprintf(1,'Figure: %d,\n\t\t Closest point is: %.2f %.2f \n\t\t Matched to the path segment given by indices %d and %d, \n\t\t S-coordinate is: %.2f, \n\t\t percent_along_length is: %.2f\n',...
    figNum, closest_path_point(1,1),closest_path_point(1,2),...
    first_path_point_index,second_path_point_index, ...
    s_coordinate, percent_along_length);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC example 4
% A simple line segment, a pre-start query, negative distance
figNum = 10015;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

points = [-0.5 -0.2];
pathXY = [0 0;3 0; 5 2; 8 2];

flag_snap_type = 1;

[closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);
fprintf(1,'Figure: %d,\n\t\t Closest point is: %.2f %.2f \n\t\t Matched to the path segment given by indices %d and %d, \n\t\t S-coordinate is: %.2f, \n\t\t percent_along_length is: %.2f\n',...
    figNum, closest_path_point(1,1),closest_path_point(1,2),...
    first_path_point_index,second_path_point_index, ...
    s_coordinate, percent_along_length);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC example 5
% A simple line segment, a post-end query, positive distance
figNum = 10016;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

points = [9 3];
pathXY = [0 0;3 0; 5 2; 8 2];

flag_snap_type = 1;

[closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);
fprintf(1,'Figure: %d,\n\t\t Closest point is: %.2f %.2f \n\t\t Matched to the path segment given by indices %d and %d, \n\t\t S-coordinate is: %.2f, \n\t\t percent_along_length is: %.2f\n',...
    figNum, closest_path_point(1,1),closest_path_point(1,2),...
    first_path_point_index,second_path_point_index, ...
    s_coordinate, percent_along_length);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC example 6
% A simple line segment, a post-end query, positive distance
figNum = 10017;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

points = [9 1];
pathXY = [0 0;3 0; 5 2; 8 2];

flag_snap_type = 1;

[closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);
fprintf(1,'Figure: %d,\n\t\t Closest point is: %.2f %.2f \n\t\t Matched to the path segment given by indices %d and %d, \n\t\t S-coordinate is: %.2f, \n\t\t percent_along_length is: %.2f\n',...
    figNum, closest_path_point(1,1),closest_path_point(1,2),...
    first_path_point_index,second_path_point_index, ...
    s_coordinate, percent_along_length);



% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC example 7.1
% A right angle, at midpoint in angle
figNum = 10018;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

points = [1 1];
pathXY = [1 0;0 0; 0 1];

flag_snap_type = 1;

[closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);
fprintf(1,'Figure: %d,\n\t\t Closest point is: %.2f %.2f \n\t\t Matched to the path segment given by indices %d and %d, \n\t\t S-coordinate is: %.2f, \n\t\t percent_along_length is: %.2f\n',...
    figNum, closest_path_point(1,1),closest_path_point(1,2),...
    first_path_point_index,second_path_point_index, ...
    s_coordinate, percent_along_length);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC example 7.2
% A right angle, at midpoint in angle
figNum = 10019;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

points = [0.5 0.5];
pathXY = [1 0;0 0; 0 1];

flag_snap_type = 1;

[closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);
fprintf(1,'Figure: %d,\n\t\t Closest point is: %.2f %.2f \n\t\t Matched to the path segment given by indices %d and %d, \n\t\t S-coordinate is: %.2f, \n\t\t percent_along_length is: %.2f\n',...
    figNum, closest_path_point(1,1),closest_path_point(1,2),...
    first_path_point_index,second_path_point_index, ...
    s_coordinate, percent_along_length);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC example 7.2
% A right angle, at nudge from midpoint in angle
figNum = 10020;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

points = [0.40 0.5];
pathXY = [1 0;0 0; 0 1];

flag_snap_type = 1;

[closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);
fprintf(1,'Figure: %d,\n\t\t Closest point is: %.2f %.2f \n\t\t Matched to the path segment given by indices %d and %d, \n\t\t S-coordinate is: %.2f, \n\t\t percent_along_length is: %.2f\n',...
    figNum, closest_path_point(1,1),closest_path_point(1,2),...
    first_path_point_index,second_path_point_index, ...
    s_coordinate, percent_along_length);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC example 7.3
% A right angle, at nudge from midpoint in angle
figNum = 10021;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

points = [0.40 0.5];
pathXY = [1 0;0 0; 0 1];

flag_snap_type = 1;

[closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);
fprintf(1,'Figure: %d,\n\t\t Closest point is: %.2f %.2f \n\t\t Matched to the path segment given by indices %d and %d, \n\t\t S-coordinate is: %.2f, \n\t\t percent_along_length is: %.2f\n',...
    figNum, closest_path_point(1,1),closest_path_point(1,2),...
    first_path_point_index,second_path_point_index, ...
    s_coordinate, percent_along_length);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% Flag Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 
%   ______ _               _______        _       
%  |  ____| |             |__   __|      | |      
%  | |__  | | __ _  __ _     | | ___  ___| |_ ___ 
%  |  __| | |/ _` |/ _` |    | |/ _ \/ __| __/ __|
%  | |    | | (_| | (_| |    | |  __/\__ \ |_\__ \
%  |_|    |_|\__,_|\__, |    |_|\___||___/\__|___/
%                   __/ |                         
%                  |___/                          
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Flag%20Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%§
close all

%% BASIC example 20001
figNum = 20001;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

% Tests the flag_snap_type cases with an outside corner point
points = [2.5 1.3];
pathXY = [1 1; 2 1; 2 0]; % Define an XY path
flags_snap_type = [1; 2; 3];

for ith_flag = 1:length(flags_snap_type(:,1))
    flag_snap_type = flags_snap_type(ith_flag,:);
    temp_figNum = figNum+ith_flag-1;
    figure(temp_figNum); clf;

    [closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length] = ...
        fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,temp_figNum);
    title(sprintf('Flag type: %.0d',flag_snap_type));

    axis([-1 4 -1 3]);
    fprintf(1,'Figure: %d,\n\t\t Closest point is: %.2f %.2f \n\t\t Matched to the path segment given by indices %d and %d, \n\t\t S-coordinate is: %.2f, \n\t\t percent_along_length is: %.2f\n',...
        temp_figNum, closest_path_point(1,1),closest_path_point(1,2),...
        first_path_point_index,second_path_point_index, ...
        s_coordinate, percent_along_length);
end


%% BASIC example 
% Tests the flag_snap_type = 1 case
figNum = 30001;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

points = [0.5 1.5; 1 1.5; 1.5 1.5; 2 1.5; 2.5 2; 2.5 1.5; 2.5 1; 2.5 0.5; 2.5 0; 2.5 -0.5; 2 -0.5; 1.5 -0.5; 1.5 0; 1.5 0.5; 1 0.5; 0.5 0.5; 0.5 1];
pathXY = [1 1; 2 1; 2 0]; % Define an XY path
flag_snap_type = 1;


for ith_point = 1:length(points(:,1))
    point = points(ith_point,:);
    figure(figNum); clf;
    [closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length] = ...
        fcn_Path_snapPointToPathViaVectors(point, pathXY,flag_snap_type,figNum);
    axis([-1 4 -1 3]);
    fprintf(1,'Figure: %d,\n\t\t Closest point is: %.2f %.2f \n\t\t Matched to the path segment given by indices %d and %d, \n\t\t S-coordinate is: %.2f, \n\t\t percent_along_length is: %.2f\n',...
        figNum, closest_path_point(1,1),closest_path_point(1,2),...
        first_path_point_index,second_path_point_index, ...
        s_coordinate, percent_along_length);
end

% Now, call all the points at once to show the function is vectorized
fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum+10);

%% BASIC example 1.02
% Tests the flag_snap_type = 2 case
figNum = 30002;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

points = [0.5 1.5; 1 1.5; 1.5 1.5; 2 1.5; 2.5 2; 2.5 1.5; 2.5 1; 2.5 0.5; 2.5 0; 2.5 -0.5; 2 -0.5; 1.5 -0.5; 1.5 0; 1.5 0.5; 1 0.5; 0.5 0.5; 0.5 1];
pathXY = [1 1; 2 1; 2 0]; % Define an XY path
flag_snap_type = 2;


for ith_point = 1:length(points(:,1))
    point = points(ith_point,:);
    [closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length] = ...
        fcn_Path_snapPointToPathViaVectors(point, pathXY,flag_snap_type,figNum);
    axis([-1 4 -1 3]);
    fprintf(1,'Figure: %d,\n\t\t Closest point is: %.2f %.2f \n\t\t Matched to the path segment given by indices %d and %d, \n\t\t S-coordinate is: %.2f, \n\t\t percent_along_length is: %.2f\n',...
        figNum, closest_path_point(1,1),closest_path_point(1,2),...
        first_path_point_index,second_path_point_index, ...
        s_coordinate, percent_along_length);
end


%% BASIC example 1.03
figNum = 30003;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

% Tests the flag_snap_type = 3 case
points = [0.5 1.5; 1 1.5; 1.5 1.5; 2 1.5; 2.5 2; 2.5 1.5; 2.5 1; 2.5 0.5; 2.5 0; 2.5 -0.5; 2 -0.5; 1.5 -0.5; 1.5 0; 1.5 0.5; 1 0.5; 0.5 0.5; 0.5 1];
pathXY = [1 1; 2 1; 2 0]; % Define an XY path
flag_snap_type = 3;


for ith_point = 1:length(points(:,1))
    point = points(ith_point,:);
    [closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length] = ...
        fcn_Path_snapPointToPathViaVectors(point, pathXY,flag_snap_type,figNum);
    axis([-1 4 -1 3]);
    fprintf(1,'Figure: %d,\n\t\t Closest point is: %.2f %.2f \n\t\t Matched to the path segment given by indices %d and %d, \n\t\t S-coordinate is: %.2f, \n\t\t percent_along_length is: %.2f\n',...
        figNum, closest_path_point(1,1),closest_path_point(1,2),...
        first_path_point_index,second_path_point_index, ...
        s_coordinate, percent_along_length);
end


%% BASIC example 1.04
% Tests the flag_snap_type = 4 case, many points at once. Converting the
% results back into XY must give the original points
figNum = 30004;
fprintf(1,'Figure %.0f: flag_snap_type = 4\n',figNum);
figure(figNum); clf;

points = [0.5 1.5; 1 1.5; 1.5 1.5; 2 1.5; 2.5 2; 2.5 1.5; 2.5 1; 2.5 0.5; 2.5 0; 2.5 -0.5; 2 -0.5; 1.5 -0.5; 1.5 0; 1.5 0.5; 1 0.5; 0.5 0.5; 0.5 1];
pathXY = [1 1; 2 1; 2 0]; % Define an XY path
flag_snap_type = 4;

[~,s_coordinates,~,~,~,distances_real,distances_imaginary] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);
axis([-1 4 -1 3]);

points_from_St = fcn_Path_convertSt2XY(pathXY, [s_coordinates distances_real+1i*distances_imaginary], flag_snap_type, -1);
assert(max(abs(points_from_St-points),[],'all')<1E-10);

%% BASIC example 1.05 - flag 4 on a straight path, values worked out by hand
% The vector turns from pointing backward at the start of the path to
% pointing left at the middle of the segment. Only the vector at station
% sqrt(2) points at [1 1]. At the middle, the snap is straight across.
points = [1 1; 2 1; 1 0];
pathXY = [0 0; 4 0];
flag_snap_type = 4;

[closest_path_points,s_coordinates,first_path_point_indicies,second_path_point_indicies,percent_along_length,distances_real,distances_imaginary] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,[]);

assert(isequal(round(closest_path_points,4),[1.4142 0; 2 0; 1 0]));
assert(isequal(round(s_coordinates,4),[1.4142; 2; 1]));
assert(isequal(first_path_point_indicies,[1; 1; 1]));
assert(isequal(second_path_point_indicies,[2; 2; 2]));
assert(isequal(round(percent_along_length,4),[0.3536; 0.5; 0.25]));
assert(isequal(round(distances_real,4),[1.0824; 1; 0]));
assert(isequal(distances_imaginary,[0; 0; 0]));

%% BASIC example 1.06 - flag 4 at the outside of a corner
% At a joint, the vector is the average of the two neighboring normals, so
% this point is straight out from the corner
points = [2.5 1.5];
pathXY = [1 1; 2 1; 2 0];
flag_snap_type = 4;

[closest_path_points,s_coordinates,first_path_point_indicies,second_path_point_indicies,percent_along_length,distances_real] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,-1);

assert(isequal(round(closest_path_points,4),[2 1]));
assert(isequal(round(s_coordinates,4),1));
assert(isequal([first_path_point_indicies second_path_point_indicies],[2 2]));
assert(isequal(percent_along_length,0));
assert(isequal(round(distances_real,4),0.7071));

%% BASIC example 1.07 - flag 4 with a repeated path point
% The repeated point must not change the result, and the indicies must
% still refer to the path as it was given
points = [2.5 0.3];
pathXY = [1 1; 2 1; 2 1; 2 0];
flag_snap_type = 4;

[~,s_repeated,first_path_point_indicies,second_path_point_indicies,~,distance_repeated] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,-1);
[~,s_single,~,~,~,distance_single] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY([1 2 4],:),flag_snap_type,-1);

assert(isequal(round([s_repeated distance_repeated],10),round([s_single distance_single],10)));
assert(isequal([first_path_point_indicies second_path_point_indicies],[3 4]));

%% BASIC example 1.08 - flag 4, where no vector points at some of the points
% These have an imaginary distance. All points must still convert back
[X,Y] = meshgrid(linspace(-5,13,25),linspace(-9,11,25));
points = [X(:) Y(:)];
pathXY = [0 0;3 0; 5 2; 8 2];
flag_snap_type = 4;

[~,s_coordinates,~,~,~,distances_real,distances_imaginary] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,-1);
assert(any(distances_imaginary~=0));

points_from_St = fcn_Path_convertSt2XY(pathXY, [s_coordinates distances_real+1i*distances_imaginary], flag_snap_type, -1);
assert(max(abs(points_from_St-points),[],'all')<1E-10);

%%

close all;

%% BASIC example 1.01
figNum = 40001;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

% Tests the before start case
flag_snap_type = 1;
points = [0.4 0.2];
pathXY = [0.5 0.2; 0.9 0.9; 1 0.4]; % Define an XY path

[closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);
fprintf(1,'Figure: %d,\n\t\t Closest point is: %.2f %.2f \n\t\t Matched to the path segment given by indices %d and %d, \n\t\t S-coordinate is: %.2f, \n\t\t percent_along_length is: %.2f\n',...
    figNum, closest_path_point(1,1),closest_path_point(1,2),...
    first_path_point_index,second_path_point_index, ...
    s_coordinate, percent_along_length);

%% BASIC example 1.02
% Tests the after end case
figNum = 40002;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

flag_snap_type = 1;
points = [1.1 0.4];
pathXY = [0.5 0.2; 0.9 0.9; 1 0.4]; % Define an XY path

[closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);
fprintf(1,'Figure: %d,\n\t\t Closest point is: %.2f %.2f \n\t\t Matched to the path segment given by indices %d and %d, \n\t\t S-coordinate is: %.2f, \n\t\t percent_along_length is: %.2f\n',...
    figNum, closest_path_point(1,1),closest_path_point(1,2),...
    first_path_point_index,second_path_point_index, ...
    s_coordinate, percent_along_length);


%% BASIC example 1.03
% Tests the after back and before front case
figNum = 40003;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;


flag_snap_type = 1;
points = [0.9 1];
pathXY = [0.5 0.2; 0.9 0.9; 1 0.4]; % Define an XY path

[closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);
fprintf(1,'Figure: %d,\n\t\t Closest point is: %.2f %.2f \n\t\t Matched to the path segment given by indices %d and %d, \n\t\t S-coordinate is: %.2f, \n\t\t percent_along_length is: %.2f\n',...
    figNum, closest_path_point(1,1),closest_path_point(1,2),...
    first_path_point_index,second_path_point_index, ...
    s_coordinate, percent_along_length);


%% BASIC example 1.04
% Tests the after back and in front case
figNum = 40004;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

flag_snap_type = 1;
points = [1.2 0.9];
pathXY = [0.5 0.2; 0.9 0.9; 1 0.4]; % Define an XY path

[closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);
fprintf(1,'Figure: %d,\n\t\t Closest point is: %.2f %.2f \n\t\t Matched to the path segment given by indices %d and %d, \n\t\t S-coordinate is: %.2f, \n\t\t percent_along_length is: %.2f\n',...
    figNum, closest_path_point(1,1),closest_path_point(1,2),...
    first_path_point_index,second_path_point_index, ...
    s_coordinate, percent_along_length);

%% BASIC example 1.05
% Tests the in back and before front case
figNum = 40005;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

flag_snap_type = 1;
points = [0.6 0.9];
pathXY = [0.5 0.2; 0.9 0.9; 1 0.4]; % Define an XY path

[closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);
fprintf(1,'Figure: %d,\n\t\t Closest point is: %.2f %.2f \n\t\t Matched to the path segment given by indices %d and %d, \n\t\t S-coordinate is: %.2f, \n\t\t percent_along_length is: %.2f\n',...
    figNum, closest_path_point(1,1),closest_path_point(1,2),...
    first_path_point_index,second_path_point_index, ...
    s_coordinate, percent_along_length);


%% BASIC example 1.06
% Tests the in back and in front case, where back wins
figNum = 40006;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

flag_snap_type = 1;
points = [0.8 0.7];
pathXY = [0.5 0.2; 0.9 0.9; 1 0.4]; % Define an XY path

[closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);
fprintf(1,'Figure: %d,\n\t\t Closest point is: %.2f %.2f \n\t\t Matched to the path segment given by indices %d and %d, \n\t\t S-coordinate is: %.2f, \n\t\t percent_along_length is: %.2f\n',...
    figNum, closest_path_point(1,1),closest_path_point(1,2),...
    first_path_point_index,second_path_point_index, ...
    s_coordinate, percent_along_length);


%% BASIC example 1.07
% Tests the in back and in front case, where front wins
figNum = 40007;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

flag_snap_type = 1;
points = [0.9 0.7];
pathXY = [0.5 0.2; 0.9 0.9; 1 0.4]; % Define an XY path

[closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);
fprintf(1,'Figure: %d,\n\t\t Closest point is: %.2f %.2f \n\t\t Matched to the path segment given by indices %d and %d, \n\t\t S-coordinate is: %.2f, \n\t\t percent_along_length is: %.2f\n',...
    figNum, closest_path_point(1,1),closest_path_point(1,2),...
    first_path_point_index,second_path_point_index, ...
    s_coordinate, percent_along_length);

%% BASIC example 1.01
figNum = 40008;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

flag_snap_type = 1;
points = [0.5 0.5];
pathXY = [0.5 0.2; 0.9 0.9; 1.5 0.6]; % Define an XY path

[closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);
fprintf(1,'Figure: %d,\n\t\t Closest point is: %.2f %.2f \n\t\t Matched to the path segment given by indices %d and %d, \n\t\t S-coordinate is: %.2f, \n\t\t percent_along_length is: %.2f\n',...
    figNum, closest_path_point(1,1),closest_path_point(1,2),...
    first_path_point_index,second_path_point_index, ...
    s_coordinate, percent_along_length);

%% BASIC example 1.2 - works
figNum = 40009;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

flag_snap_type = 1;
points = [1.4 1.3]; % Define the query point
pathXY = [0 0; 0.5 0.2; 0.9 0.9; 1.5 0.6; 3 0]; % Define an XY path

% Snap the point onto the path
[closest_path_point,s_coordinate,...
    first_path_point_index,second_path_point_index,...
    percent_along_length] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);

% Print results to the workspace
fprintf(1,'Figure: %d\n',figNum);
fprintf(1,'\t\t Closest point is: %.2f %.2f \n',...
    closest_path_point(1,1),closest_path_point(1,2));
fprintf(1,'\t\t Matched to the path segment given by indices %d and %d, \n',...
    first_path_point_index,second_path_point_index);
fprintf(1,'\t\t S-coordinate is: %.2f, \n',...
        s_coordinate);
fprintf(1,'\t\t percent_along_length is: %.2f\n',percent_along_length);

%% BASIC example 1.21 - works
figNum = 40010;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

flag_snap_type = 1;
points = [0.5 0.75]; % Define the query point
pathXY = [0 0; 0.5 0.2; 0.9 0.9; 1.5 0.6; 3 0]; % Define an XY path

% Snap the point onto the path
[closest_path_point,s_coordinate,...
    first_path_point_index,second_path_point_index,...
    percent_along_length] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);

% Print results to the workspace
fprintf(1,'Figure: %d\n',figNum);
fprintf(1,'\t\t Closest point is: %.2f %.2f \n',...
    closest_path_point(1,1),closest_path_point(1,2));
fprintf(1,'\t\t Matched to the path segment given by indices %d and %d, \n',...
    first_path_point_index,second_path_point_index);
fprintf(1,'\t\t S-coordinate is: %.2f, \n',...
        s_coordinate);
fprintf(1,'\t\t percent_along_length is: %.2f\n',percent_along_length);


%% BASIC example 1.3 - works
figNum = 40011;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

flag_snap_type = 1;
points = [1.5 1];
% pathXY = [0 0; 0.5 0.2; 0.9 0.9; 3 0];
pathXY = [0 0; 0.5 0.2; 0.9 0.9; 3 0];

% Snap the point onto the path
[closest_path_point,s_coordinate,...
    first_path_point_index,second_path_point_index,...
    percent_along_length] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);

% Print results to the workspace
fprintf(1,'Figure: %d\n',figNum);
fprintf(1,'\t\t Closest point is: %.2f %.2f \n',...
    closest_path_point(1,1),closest_path_point(1,2));
fprintf(1,'\t\t Matched to the path segment given by indices %d and %d, \n',...
    first_path_point_index,second_path_point_index);
fprintf(1,'\t\t S-coordinate is: %.2f, \n',...
        s_coordinate);
fprintf(1,'\t\t percent_along_length is: %.2f\n',percent_along_length);


%% BASIC example 1.4 - works, but shows that it is on neither segement
figNum = 40012;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

flag_snap_type = 1;
points = [0.9 1.4]; 
pathXY = [0 0; 0.5 0.2; 0.9 0.9; 1.5 0.6; 3 0]; % Define an XY path

% Snap the point onto the path
[closest_path_point,s_coordinate,...
    first_path_point_index,second_path_point_index,...
    percent_along_length] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);

% Print results to the workspace
fprintf(1,'Figure: %d\n',figNum);
fprintf(1,'\t\t Closest point is: %.2f %.2f \n',...
    closest_path_point(1,1),closest_path_point(1,2));
fprintf(1,'\t\t Matched to the path segment given by indices %d and %d, \n',...
    first_path_point_index,second_path_point_index);
fprintf(1,'\t\t S-coordinate is: %.2f, \n',...
        s_coordinate);
fprintf(1,'\t\t percent_along_length is: %.2f\n',percent_along_length);

%% BASIC example 1.5 - works, but is on BOTH segments
figNum = 40013;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

flag_snap_type = 1;
points = [1 0.5]; 
pathXY = [0 0; 0.5 0.2; 0.9 0.9; 1.5 0.6; 3 0]; % Define an XY path

% Snap the point onto the path
[closest_path_point,s_coordinate,...
    first_path_point_index,second_path_point_index,...
    percent_along_length] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);

% Print results to the workspace
fprintf(1,'Figure: %d\n',figNum);
fprintf(1,'\t\t Closest point is: %.2f %.2f \n',...
    closest_path_point(1,1),closest_path_point(1,2));
fprintf(1,'\t\t Matched to the path segment given by indices %d and %d, \n',...
    first_path_point_index,second_path_point_index);
fprintf(1,'\t\t S-coordinate is: %.2f, \n',...
        s_coordinate);
fprintf(1,'\t\t percent_along_length is: %.2f\n',percent_along_length);

%% BASIC example 1.5 - works, but is on BOTH segments
figNum = 40014;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

flag_snap_type = 1;
points = [1 0.5]; 
pathXY = [0 0; 0.5 0.2; 0.9 0.9; 1.5 0.6; 3 0]; % Define an XY path

% Snap the point onto the path
[closest_path_point,s_coordinate,...
    first_path_point_index,second_path_point_index,...
    percent_along_length] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);

% Print results to the workspace
fprintf(1,'Figure: %d\n',figNum);
fprintf(1,'\t\t Closest point is: %.2f %.2f \n',...
    closest_path_point(1,1),closest_path_point(1,2));
fprintf(1,'\t\t Matched to the path segment given by indices %d and %d, \n',...
    first_path_point_index,second_path_point_index);
fprintf(1,'\t\t S-coordinate is: %.2f, \n',...
        s_coordinate);
fprintf(1,'\t\t percent_along_length is: %.2f\n',percent_along_length);

%% BASIC example 1.6 - all points
figNum = 40015;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

flag_snap_type = 1;
%pathXY = [0 0; 0.5 0.2; 0.9 0.9; 1.5 0.6; 3 0]; % Define an XY path
pathXY = [0.5 0.2; 0.9 0.9; 1.5 0.6]; % Define an XY path
% pathXY = [0 0; 1 1]; 

x_range = linspace(-4,4,100);
y_range = linspace(-0.5,1.5,100);

[X,Y] = meshgrid(x_range,y_range);
Z = zeros(size(X));
S = Z;
first_point = Z;
second_point = Z;
Percent = Z;

for ith_row = 1:length(X(:,1))
    for jth_col = 1:length(X(1,:))
        query_point = [X(ith_row,jth_col) Y(ith_row,jth_col)];
        [closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length] = ...
            fcn_Path_snapPointToPathViaVectors(query_point, pathXY);
        
        distance = sum((query_point-closest_path_point).^2,2).^0.5;
        Z(ith_row,jth_col) = distance;
        S(ith_row,jth_col) = s_coordinate;
        first_point(ith_row,jth_col) = first_path_point_index;
        second_point(ith_row,jth_col) = second_path_point_index;
        Percent(ith_row,jth_col) = percent_along_length;
    end
end
figure(figNum); 
clf;
hold on;
surfc(X,Y,Z-0.2);
plot(pathXY(:,1),pathXY(:,2),'r-','LineWidth',3);
view(30,50)
title('Distance');


figure(figNum*10); 
clf;
hold on;
surfc(X,Y,S);
plot(pathXY(:,1),pathXY(:,2),'r-','LineWidth',3);
view(30,50)
title('Station');


figure(figNum*10+1); 
clf;
hold on;
surfc(X,Y,first_point);
plot(pathXY(:,1),pathXY(:,2),'r-','LineWidth',3);
view(30,50)
title('First point');


figure(figNum*10+2); 
clf;
hold on;
surfc(X,Y,second_point);
plot(pathXY(:,1),pathXY(:,2),'r-','LineWidth',3);
view(30,50)
title('Second point');

figure(figNum*10+3); 
clf;
hold on;
surfc(X,Y,Percent);
plot(pathXY(:,1),pathXY(:,2),'r-','LineWidth',3);
view(30,50)
title('Percent along path');

%%

close all

%% BASIC example 3 - positive s-coords (after path ends)
figNum = 50001;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;


flag_snap_type = 1;

points = [4 0.2];
pathXY = [0 0; 1 0; 2 0];

% [closest_path_point,s_coordinate] = ...
%     fcn_Path_snapPointToPathViaVectors(point, path,flag_snap_type,fignum);
% fprintf(1,'Figure: %d, Closest point is: %.2f %.2f, S-coordinate is: %.2f \n',fignum, closest_path_point(1,1),closest_path_point(1,2), s_coordinate);

[closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);
fprintf(1,'Figure: %d,\n\t\t Closest point is: %.2f %.2f \n\t\t Matched to the path segment given by indices %d and %d, \n\t\t S-coordinate is: %.2f, \n\t\t percent_along_length is: %.2f\n',...
    figNum, closest_path_point(1,1),closest_path_point(1,2),...
    first_path_point_index,second_path_point_index, ...
    s_coordinate, percent_along_length);

%% BASIC example 4 - an example of percentage along segment greater than 100% even though "inside" path
figNum = 50002;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

points = [0.8 1.3];
pathXY = [0 0; 0.5 0.2; 0.9 0.9; 3 0];
flag_snap_type = 1;

% [closest_path_point,s_coordinate] = ...
%     fcn_Path_snapPointToPathViaVectors(point, path,flag_snap_type,fignum);
% fprintf(1,'Figure: %d, Closest point is: %.2f %.2f, S-coordinate is: %.2f \n',fignum, closest_path_point(1,1),closest_path_point(1,2), s_coordinate);

[closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,figNum);
fprintf(1,'Figure: %d,\n\t\t Closest point is: %.2f %.2f \n\t\t Matched to the path segment given by indices %d and %d, \n\t\t S-coordinate is: %.2f, \n\t\t percent_along_length is: %.2f\n',...
    figNum, closest_path_point(1,1),closest_path_point(1,2),...
    first_path_point_index,second_path_point_index, ...
    s_coordinate, percent_along_length);



%% ADVANCED example
figNum = 60001;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

% Create some paths:
path1 = [
    8.1797    8.6006
    8.4101   15.8892
    10.0230   25.5102
    10.4839   39.7959
    10.7143   50.8746
    10.9447   61.9534
    13.0184   73.6152
    16.7051   82.9446
    24.7696   89.3586
    35.3687   91.1079
    42.5115   91.3994
    52.8802   89.3586
    58.1797   85.2770
    60.9447   78.5714
    57.9493   72.1574
    57.2581   63.7026
    59.1014   58.1633
    63.0184   57.2886
    67.3963   56.9971
    69.9309   56.7055
    74.3088   56.1224
    78.6866   54.0816
    80.9908   51.4577
    82.3733   49.1254
    84.6774   40.6706
    84.6774   34.5481
    82.8341   28.7172
    80.0691   26.9679
    76.3825   25.2187
    69.2396   20.2624
    65.5530   18.2216
    60.9447   18.8047
    57.4885   22.0117
    50.5760   28.1341
    47.1198   30.7580
    43.8940   34.8397
    39.7465   37.7551
    37.6728   40.9621
    32.6037   42.7114
    30.0691   43.0029
    28.2258   43.2945
    26.3825   43.2945
    24.5392   44.4606
    20.8525   47.3761
    19.2396   49.7085
    16.7051   53.2070
    14.1705   58.1633
    13.0184   62.2449
    10.0230   70.1166
    8.6406   74.4898
    7.7189   79.7376
    6.5668   82.9446
    5.1843   86.7347
    4.2627   88.4840
    3.8018   89.0671];

figure(111); plot(path1(:,1),path1(:,2),'r-o');
text(path1(1,1),path1(1,2),'Start');

% Create a query
points = [75 45];
flag_snap_type = 1;
[closest_path_point,s_coordinate] = ...
    fcn_Path_snapPointToPathViaVectors(points, path1,flag_snap_type,figNum);
fprintf(1,'Figure: %d, Closest point is: %.2f %.2f, S-coordinate is: %.2f \n',figNum, closest_path_point(1,1),closest_path_point(1,2), s_coordinate);


%% ADVANCED example - more complicated path
figNum = 60002;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

npoints = 20;
Ntests = 10;
seeds{Ntests} = 0;
flag_snap_type = 1;
for i_test = 1:Ntests
    seeds{i_test} = rng;    
    rng(seeds{i_test});
    rand_x = rand(npoints,1);
    rand_y = rand(npoints,1);
    
    pathXY = [cumsum(rand_x),cumsum(rand_y)];
    points = mean(pathXY,1);
    
    temp_figNum = figNum+i_test-1;
    [closest_path_point,s_coordinate] = ...
        fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,temp_figNum);
    fprintf(1,'Figure: %d, Closest point is: %.2f %.2f, S-coordinate is: %.2f \n',temp_figNum, closest_path_point(1,1),closest_path_point(1,2), s_coordinate);
end


%% TEST case 29001 - wrong inputs give a clear message
% Each row: a call with a wrong input, and a part of the message it must give
wrong_calls = {
    @() fcn_Path_snapPointToPathViaVectors([1 1 1],[0 0; 10 0]), 'must match the dimension';
    @() fcn_Path_snapPointToPathViaVectors([1 1],[2 2; 2 2]), 'All points of the path are the same';
    @() fcn_Path_snapPointToPathViaVectors([12 -1],[0 0; 10 0; 10 10],7), 'Unknown flag_rounding_type';
    @() fcn_Path_snapPointToPathViaVectors([1 1 1],[0 0 0; 10 0 1],4,HeightMatching='full3D'), 'does not work with HeightMatching';
    @() fcn_Path_snapPointToPathViaVectors([1 1],[0 0; 10 0],'Height','full3D'), 'Unknown option';
    @() fcn_Path_snapPointToPathViaVectors([1 1],[0 0; 10 0],HeightMatching='3D'), 'fromAbove';
    @() fcn_Path_snapPointToPathViaVectors([1 0 0],[0 0 0; 2 0 0; 2 0 1; 4 0 1]), 'vertical segment'};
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

points = [0.5 0.5];
pathXY = [0 0; 2 2];
flag_snap_type = 1;

[closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length,distance_real,distance_imaginary] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,[]);


% Make sure function worked
true_closest_path_point = [0.5 0.5];
true_s_coordinate = 0.5*(2^0.5);
true_first_path_point_index = 1;
true_second_path_point_index = 2;
true_percent_along_length = 0.25;
true_distance_real = 0;
true_distance_imaginary = 0;

assert(isequal(round(closest_path_point,4),round(true_closest_path_point,4)));
assert(isequal(round(s_coordinate,4),round(true_s_coordinate,4)));
assert(isequal(round(first_path_point_index,4),round(true_first_path_point_index,4)));
assert(isequal(round(second_path_point_index,4),round(true_second_path_point_index,4)));
assert(isequal(round(percent_along_length,4),round(true_percent_along_length,4)));
assert(isequal(round(distance_real,4),round(true_distance_real,4)));
assert(isequal(round(distance_imaginary,4),round(true_distance_imaginary,4)));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: Demo of fast mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

points = [0.5 0.5];
pathXY = [0 0; 2 2];
flag_snap_type = 1;

[closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length,distance_real,distance_imaginary] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,-1);


% Make sure function worked
true_closest_path_point = [0.5 0.5];
true_s_coordinate = 0.5*(2^0.5);
true_first_path_point_index = 1;
true_second_path_point_index = 2;
true_percent_along_length = 0.25;
true_distance_real = 0;
true_distance_imaginary = 0;

assert(isequal(round(closest_path_point,4),round(true_closest_path_point,4)));
assert(isequal(round(s_coordinate,4),round(true_s_coordinate,4)));
assert(isequal(round(first_path_point_index,4),round(true_first_path_point_index,4)));
assert(isequal(round(second_path_point_index,4),round(true_second_path_point_index,4)));
assert(isequal(round(percent_along_length,4),round(true_percent_along_length,4)));
assert(isequal(round(distance_real,4),round(true_distance_real,4)));
assert(isequal(round(distance_imaginary,4),round(true_distance_imaginary,4)));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: Fast mode comparisons\n',figNum);
figure(figNum);
close(figNum);

% Fill in sample paths (as a starter)
points = [0.5 0.5];
pathXY = [0 0; 2 2];
flag_snap_type = 1;

Niterations = 100;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    [closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length,distance_real,distance_imaginary] = ...
        fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,[]);
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    [closest_path_point,s_coordinate,first_path_point_index,second_path_point_index,percent_along_length,distance_real,distance_imaginary] = ...
        fcn_Path_snapPointToPathViaVectors(points, pathXY,flag_snap_type,-1);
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

%% BUG case 90001 - 3D paths, matched from above (the default)
% A 3-4-5 ramp, then a level part. Before the 2026_12_25 fix, a point on the
% ramp did not snap to itself, and stations had the wrong sign.
points = [2 0 1.5; 2 1 0; -4 0 0; 5 2 9; 5 -1 1];
pathXYZ = [0 0 0; 4 0 3; 4 4 3];
flag_snap_type = 1;

[closest_path_points,s_coordinates,first_path_point_indicies,second_path_point_indicies,percent_along_length,distances_real] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXYZ,flag_snap_type,-1);

assert(isequal(round(closest_path_points,4),[2 0 1.5; 2 0 1.5; 0 0 0; 4 2 3; 4 0 3]));
assert(isequal(round(s_coordinates,4),[2.5; 2.5; -5; 7; 5]));
assert(isequal([first_path_point_indicies second_path_point_indicies],[1 2; 1 2; 1 1; 2 3; 2 2]));
assert(isequal(round(percent_along_length,4),[0.5; 0.5; -1; 0.5; 0]));
assert(isequal(round(distances_real,4),[0; 1; 0; -1; -1]));

%% BUG case 90002 - on a flat 3D path, all results match the 2D results
figNum = 90002;
fprintf(1,'Figure: %.0f: flat 3D path\n',figNum);
figure(figNum); clf;

[X,Y] = meshgrid(linspace(-5,13,10),linspace(-9,11,10));
points = [X(:) Y(:)];
pathXY = [0 0;3 0; 5 2; 8 2];
zeros_points = zeros(length(points(:,1)),1);
for flag_snap_type = 1:4
    results_2D = cell(1,7);
    results_3D = cell(1,7);
    [results_2D{:}] = fcn_Path_snapPointToPathViaVectors(points, pathXY, flag_snap_type, -1);
    [results_3D{:}] = fcn_Path_snapPointToPathViaVectors([points zeros_points], [pathXY zeros(4,1)], flag_snap_type, figNum);
    assert(isequal(results_3D{1}(:,3),zeros_points));
    results_3D{1} = results_3D{1}(:,1:2);
    for ith_result = 1:7
        assert(max(abs(results_2D{ith_result}-results_3D{ith_result}),[],'all')<1E-10);
    end
end

%% BUG case 90003 - HeightMatching at a bridge
% The path goes along X on the ground, loops, and crosses above itself at a
% height of 6 meters, along Y. The point is on the bridge, 1 m to its side.
points = [5 0 6];
pathXYZ = [0 0.5 0; 10 0.5 0; 20 0.5 3; 20 10 6; 6 10 6; 6 -10 6];

% From above, the road on the ground is closest: 0.5 m away on the map
closest_from_above = fcn_Path_snapPointToPathViaVectors(points, pathXYZ);
assert(isequal(round(closest_from_above,4),[5 0.5 0]));

% In full 3D, the bridge is closest
[closest_in_3D,~,first_path_point_index] = fcn_Path_snapPointToPathViaVectors(points, pathXYZ, HeightMatching='full3D');
assert(isequal(round(closest_in_3D,4),[6 0 6]));
assert(isequal(first_path_point_index,5));

%% BUG case 90004 - HeightMatching='full3D' on a slope, worked out by hand
% The point is 5 m straight above the start of a 3-4-5 ramp. The nearest
% place in 3D is 3 m up the slope. All positions of the optional inputs work.
points = [0 0 5];
pathXYZ = [0 0 0; 8 0 6];

[closest_in_3D,s_coordinate,~,~,percent_along_length,distance_real,distance_imaginary] = ...
    fcn_Path_snapPointToPathViaVectors(points, pathXYZ, 1, -1, 'HeightMatching', 'full3D');
assert(isequal(round(closest_in_3D,4),[2.4 0 1.8]));
assert(isequal(round([s_coordinate percent_along_length],4),[3 0.3]));
assert(isequal(round([distance_real distance_imaginary],4),[0 2.4]));
assert(isequal(round(fcn_Path_snapPointToPathViaVectors(points, pathXYZ, 1, HeightMatching='full3D'),4),[2.4 0 1.8]));
assert(isequal(round(fcn_Path_snapPointToPathViaVectors(points, pathXYZ, 1, [], HeightMatching='full3D'),4),[2.4 0 1.8]));
assert(isequal(round(fcn_Path_snapPointToPathViaVectors(points, pathXYZ),4),[0 0 0]));

%% BUG case 90005 - HeightMatching='full3D', compared with a fine search
% The nearest of 20001 places along the path must never be closer than the
% result, and must be nearly as close
rng(1);
pathXYZ = [0 0 0; 4 0 3; 4 4 3; 0 4 6; 0 -2 8];
points = -4 + 14*rand(50,3);
closest_in_3D = fcn_Path_snapPointToPathViaVectors(points, pathXYZ, HeightMatching='full3D');
stations = fcn_Path_calcPathStation(pathXYZ,-1);
fine_places = interp1(stations,pathXYZ,linspace(0,stations(end),20001)');
for ith_point = 1:length(points(:,1))
    distance_found = sum((points(ith_point,:)-closest_in_3D(ith_point,:)).^2,2).^0.5;
    distance_searched = min(sum((points(ith_point,:)-fine_places).^2,2).^0.5);
    assert(distance_found<=distance_searched+1E-10);
    assert(distance_searched-distance_found<1E-3);
end

%% Fail conditions
if 1==0
    %% A vertical segment has no direction on a map
    fcn_Path_snapPointToPathViaVectors([1 1 1], [0 0 0; 1 0 0; 1 0 5]);

    %% A value that does not exist
    fcn_Path_snapPointToPathViaVectors([1 1 1], [0 0 0; 1 0 0], HeightMatching='sideways');

    %% Rounding type 4 does not work with matching in full 3D
    fcn_Path_snapPointToPathViaVectors([1 1 1], [0 0 0; 1 0 0], 4, HeightMatching='full3D');
end

%% BUG case 90006 - repeated path points do not change the results
% Before the 2026_12_26 fix, they gave NaN or wrong stations. The same path
% without the repeats must give the same places, stations and distances.
rng(1);
path_once     = [0 0 0; 4 0 3; 4 4 3; 0 4 6];
path_repeated = path_once([1 1 2 2 2 3 4 4],:);
rows_repeated = [1; 3; 6; 7]; % Where each point of path_once first appears
points = -4 + 12*rand(300,3);
for ith_case = 1:8
    if ith_case<=4      % 2D, all rounding types
        columns = 1:2; options = {ith_case, -1};
    elseif ith_case<=7  % Full 3D, rounding types 1 to 3
        columns = 1:3; options = {ith_case-4, -1, 'HeightMatching', 'full3D'};
    else                % 3D from above
        columns = 1:3; options = {1, -1};
    end
    results_once     = cell(1,7);
    results_repeated = cell(1,7);
    [results_once{:}]     = fcn_Path_snapPointToPathViaVectors(points(:,columns), path_once(:,columns), options{:});
    [results_repeated{:}] = fcn_Path_snapPointToPathViaVectors(points(:,columns), path_repeated(:,columns), options{:});
    for ith_result = [1 2 5 6 7]
        assert(max(abs(results_once{ith_result} - results_repeated{ith_result}),[],'all')<1E-10);
    end
    assert(isequal(results_repeated{4}, rows_repeated(results_once{4})));
    assert(isequal(results_repeated{4}-results_repeated{3}, results_once{4}-results_once{3}));
end

%% BUG case 90007 - a path that turns straight back on itself
% Beyond the turn, rounding type 3 gave NaN before the 2026_12_26 fix
for flag_rounding_type = 1:4
    [~, s_coordinate, ~, ~, ~, distance_real, distance_imaginary] = ...
        fcn_Path_snapPointToPathViaVectors([1.5 0.2], [0 0; 1 0; 0 0], flag_rounding_type, -1);
    assert(all(isfinite([s_coordinate distance_real distance_imaginary])));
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

