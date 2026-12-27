function [path, stationsToPath, stationsToTraversal] = fcn_Path_convertTraversalToPath(traversal)
% fcn_Path_convertTraversalToPath
% Converts a traversal to a plain path, and gives two functions that convert
% stations between them. It is a helper for the traversal functions that are
% now wrappers around path functions. New code should use paths from the
% start, and does not need it.
%
% Why stations need converting: a traversal stores its own stations, in its
% Station field. Usually these are the distances along its points, as for a
% path. But fcn_Path_newTraversalByStationResampling stores the stations of
% the original road. Where the new points cut a corner, these are longer
% than the distances between the points.
%
% FORMAT:
%
%       [path, stationsToPath, stationsToTraversal] = fcn_Path_convertTraversalToPath(traversal)
%
% INPUTS:
%
%      traversal: a structure with the fields X, Y and Station, and perhaps
%      Z, each N x 1 (see fcn_Path_convertPathToTraversalStructure)
%
% OUTPUTS:
%
%      path: an N x 2 list of [X Y] points, or N x 3 list of [X Y Z] points
%      if the traversal has heights: a Z field that is not all zero
%
%      stationsToPath: a function that changes stations of the traversal
%      into stations of the path, for example
%           pathStations = stationsToPath(traversalStations);
%      Stations before the start or after the end stay outside. If the
%      stations of the two are the same, or some are NaN, it returns its
%      input unchanged.
%
%      stationsToTraversal: the same, the other way round
%
% DEPENDENCIES:
%
%      fcn_Path_calcPathStation
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_Path_convertTraversalToPath for a full test suite.
%
% This function was written on 2026_12_27 by S. Brennan (drafted with Claude)
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_27 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of the code

% TO-DO:
%
% (none)

% This helper has no input checks, plots or debug mode of its own: it is
% called by functions that have checked the traversal already, also inside
% loops, so it must be fast.

path = [traversal.X traversal.Y];
if isfield(traversal,'Z') && any(traversal.Z~=0)
    path = [path traversal.Z];
end

if nargout>1
    traversalStations = traversal.Station;
    pathStations = fcn_Path_calcPathStation(path,-1);
    if isequaln(traversalStations, pathStations) || any(isnan([traversalStations; pathStations]))
        % The same, or not known everywhere (NaN), so nothing to convert
        stationsToPath      = @(stations) stations;
        stationsToTraversal = @(stations) stations;
    else
        stationsToPath      = @(stations) fcn_INTERNAL_convertStations(stations, traversalStations, pathStations);
        stationsToTraversal = @(stations) fcn_INTERNAL_convertStations(stations, pathStations, traversalStations);
    end
end
end % Ends main function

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

%% fcn_INTERNAL_convertStations
function newStations = fcn_INTERNAL_convertStations(stations, fromStations, toStations)
% Both lists have one station for each point. Between two points, the
% stations are in proportion.
newStations = stations;
if isempty(stations)
    return
end

% Interpolation needs stations that increase, so leave out repeated ones
[fromStations, indices] = unique(fromStations,'stable');
toStations = toStations(indices);
newStations = interp1(fromStations, toStations, stations, 'linear', 'extrap');

% A station exactly at a point must stay exactly there: which direction is
% sideways depends on it
[flags_at_points, point_numbers] = ismember(stations, fromStations);
newStations(flags_at_points) = toStations(point_numbers(flags_at_points));
end % Ends fcn_INTERNAL_convertStations
