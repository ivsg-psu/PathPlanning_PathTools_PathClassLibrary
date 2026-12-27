% script_test_fcn_Path_convertTraversalToPath.m
% tests fcn_Path_convertTraversalToPath.m

% REVISION HISTORY:
%
% 2026_12_27 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of the code

% TO-DO:
%
% (none)

%% Set up the workspace
close all

%% DEMO case 10001: a traversal and back to its path
path2D = [0 0; 3 4; 3 10];
traversal = fcn_Path_convertPathToTraversalStructure(path2D,-1);

% The call, exactly as you would type it:
%   traversal - the traversal to convert
path = fcn_Path_convertTraversalToPath(traversal);

assert(isequal(path,path2D));

%% TEST case 20001: heights are kept, if there are any
path3D = [0 0 1; 4 0 4];
assert(isequal(fcn_Path_convertTraversalToPath(fcn_Path_convertPathToTraversalStructure(path3D,-1)),path3D));

%% TEST case 20002: usual stations are not changed at all
traversal = fcn_Path_convertPathToTraversalStructure([0 0; 1 2; 5 3; 7 9],-1);
[~, stationsToPath, stationsToTraversal] = fcn_Path_convertTraversalToPath(traversal);
stations = [-1; 0.1; traversal.Station; 99];
assert(isequal(stationsToPath(stations),stations) && isequal(stationsToTraversal(stations),stations));

%% TEST case 20003: a resampled traversal that cuts a corner
% The road goes 3 m east, then 4 m north. The new points are its start and
% end only, 5 m apart, but the traversal stores the 7 m of the road
road = fcn_Path_convertPathToTraversalStructure([0 0; 3 0; 3 4],-1);
traversal = fcn_Path_newTraversalByStationResampling(road,[0; 7],-1);
[path, stationsToPath, stationsToTraversal] = fcn_Path_convertTraversalToPath(traversal);
assert(isequal(path,[0 0; 3 4]));
assert(max(abs(stationsToPath([0; 3.5; 7]) - [0; 2.5; 5]))<1E-12);
assert(max(abs(stationsToTraversal([0; 2.5; 5]) - [0; 3.5; 7]))<1E-12);

% Stations outside stay outside; a station at a point is exactly there
assert(all(stationsToPath([-0.1; 7.1]) < [0; inf]) && stationsToPath(7.1)>5 && stationsToPath(-0.1)<0);
assert(stationsToPath(7)==5 && stationsToPath(0)==0);
assert(isempty(stationsToTraversal([])));
