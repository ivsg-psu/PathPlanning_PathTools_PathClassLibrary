function [closest_path_points,closest_distances] = ...
    fcn_Path_findOrthogonalHitFromTraversalToTraversal(...
    query_stations,...
    central_traversal,...
    nearby_traversal, ...
    varargin)

MATLABFLAG_PATH_FLAG_WARN_FINDORTHOGONALHIT = getenv("MATLABFLAG_PATH_FLAG_WARN_FINDORTHOGONALHIT");

if isempty(MATLABFLAG_PATH_FLAG_WARN_FINDORTHOGONALHIT)

    warning('on','backtrace');
    warning(['The function fcn_Path_findOrthogonalHitFromTraversalToTraversal is being deprecated. ' ...
        'Please use fcn_Path_findOrthogonalHitFromPathToPath instead.']);


    setenv('MATLABFLAG_PATH_FLAG_WARN_FINDORTHOGONALHIT','1');
end

% fcn_Path_findOrthogonalHitFromTraversalToTraversal
% Given a central traversal and a set of stations along that traversal,
% finds the location on nearby traversals that are closest to the central
% traveral at each station point. Closest is defined via an orthogonal
% projection (or modifications of orthogonal projections) from the central
% traversal outward toward nearby traversals. Both positive and negative
% projections are included. Positive projections are those that, in the
% cross-product between the station direction and sensor
% projection, have a positive result. If a distance is in the positive
% direction, it is reported as positive. In the negative direction, it is
% reported as negative. If the projection does not hit anything, returns
% NaN values.
%
% FORMAT:
%
%      [closest_path_points,s_coordinate] = ...
%        fcn_Path_findOrthogonalHitFromTraversalToTraversal(...
%        query_stations,central_traversal,nearby_traversal,...
%        (flag_rounding_type),(search_radius),(figNum));
%
% INPUTS:
%
%      query_stations: an N x 1 vector, with N>=1, containing the station
%      on the central traversal where the projections should take place
%
%      central_traversal: a traversal structure that specifies the path
%      where projections to other paths are taking place.
%
%      nearby_traversal: a traversal structure that specifies the path
%      where intersections from the central_traversal would hit.
%
%      (OPTIONAL INPUTS)
%      flag_rounding_type: a flag to indicate which type of projection is
%      used, especially when stations are located at the end-points of
%      segments within the nearby_traversal. Except for flag option 4, the
%      very first point uses projections from the following segement, and
%      the very last point always uses the prior. The flag determines
%      behaviors for endpoints of internal segments. The options include:
%
%          flag_rounding_type = 1;  % This is the default, and indicates that
%          the orthogonal projection of an endpoint is created by the PRIOR
%          segment leading up to each station query point.
%
%          flag_rounding_type = 2;  % This indicates that the orthogonal
%          projection of an endpoint is created by the FOLLOWING segment
%          after each station query point.
%
%          flag_rounding_type = 3;  % This indicates that the orthogonal
%          projection, ONLY if the station query falls at the joining point
%          between two segments (e.g. is on the "joint"), then the
%          projection is created by averaging the vector projections
%          created from the PRIOR segment and FOLLOWING segment.
%
%          flag_rounding_type = 4;  % This indicates that the orthogonal
%          projections along segments should be calculated at the midpoints
%          of each segment, and then for each station query, the vector
%          projections are interpolated from their prior and subsequent
%          vectors. For the very first and last points, the projections are
%          aligned with the segments so that they are collinear, not
%          orthogonal.
%
%      search_radius: how far nearby the search points to look (default is
%      3 times the length of the total station length in the
%      central_trajectory)
%
%     figNum: a figure number to plot results. If set to -1, skips any
%     input checking or debugging, no figures will be generated, and sets
%     up code to maximize speed. As well, if given, this forces the
%     variable types to be displayed as output and as well makes the input
%     check process verbose.
%
% OUTPUTS:
%
%      closest_path_points: a vector of coordinates (N x 2) containing the
%      [X Y] locations of the nearest points on the target trajectory with
%      projections from the central trajectory.
%
%      closest_distances: a vector of scalars (Nx1) representing the
%      distances from the central trajectory to the target trajectory
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%      fcn_Path_findOrthogonalHitFromPathToPath
%      fcn_Path_convertTraversalToPath
%
% EXAMPLES:
%
% See the script: script_test_fcn_Path_findOrthogonalHitFromTraversalToTraversal
% for a full test suite.
%
% This function was written on 2020_11_14 by S. Brennan
% Questions or comments? sbrennan@psu.edu

% Revision history:
% 2020_11_14:
% - first write of the code
% 2020_12_25:
% - changed plot style for situation where query overlaps the central
% path (so have different line styles)
% - fixed a bug where the index was being used, instead of station, to
% define a search area
% - isolated plotting functionality from debugging functionality
% 2021_01_07
% - updated the name to fix path notation to traversal or traversals
% 2021_01_09
% - added input argument checking
% - converted all internal SXY variables to traversals
% - updated dependencies
% 2021_12_27
% - changed name to singular traversal since code only works with one
% traversal at a time
% 2022_01_03
% - found a bug in the constrainted search functionality,
% - updated plotting function to show both positive and neg vectors
% - fixed typo in variable name
% - fixed inequality which was cause of bug
% - made distance outputs positive and neg, based on directionality
% 2025_06_23 - S. Brennan
% - Updated debugging and input checks
% - Fixed bug where empty input arguments do not use defaults
% 2026_12_26 - S. Brennan (drafted with Claude)
% - Fixed fast mode for stations outside the traversal: it gave NaN, while
%   % normal mode rounds to the closest station. Now both round
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Now a thin wrapper around the path version:
%   % fcn_Path_findOrthogonalHitFromPathToPath,
%   % with the same results

% TO-DO
% (none)

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figNum variable input
% argument (varargin) is given a number of -1, which is not a valid figure
% number.
MAX_NARGIN = 6; % The largest Number of argument inputs to the function
flag_max_speed = 0;
if (nargin==MAX_NARGIN && isequal(varargin{end},-1))
    flag_do_debug = 0; % % % % Flag to plot the results for debugging
    flag_check_inputs = 0; % Flag to perform input checking
    flag_max_speed = 1;
else
    % Check to see if we are externally setting debug mode to be "on"
    flag_do_debug = 0; % % % % Flag to plot the results for debugging
    flag_check_inputs = 1; % Flag to perform input checking
    MATLABFLAG_PATH_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_PATH_FLAG_CHECK_INPUTS");
    MATLABFLAG_PATH_FLAG_DO_DEBUG = getenv("MATLABFLAG_PATH_FLAG_DO_DEBUG");
    if ~isempty(MATLABFLAG_PATH_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_PATH_FLAG_DO_DEBUG)
        flag_do_debug = str2double(MATLABFLAG_PATH_FLAG_DO_DEBUG);
        flag_check_inputs  = str2double(MATLABFLAG_PATH_FLAG_CHECK_INPUTS);
    end
end

% flag_do_debug = 1;

if flag_do_debug
    st = dbstack; %#ok<*UNRCH>
    fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
    debug_figNum = 999978; %#ok<NASGU>
else
    debug_figNum = []; %#ok<NASGU>
end

%% check input arguments?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____                   _
%  |_   _|                 | |
%    | |  _ __  _ __  _   _| |_ ___
%    | | | '_ \| '_ \| | | | __/ __|
%   _| |_| | | | |_) | |_| | |_\__ \
%  |_____|_| |_| .__/ \__,_|\__|___/
%              | |
%              |_|
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Inputs
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if 0==flag_max_speed
    if flag_check_inputs
        % Are there the right number of inputs?
        narginchk(3,MAX_NARGIN);

        % Check the query_stations input
        fcn_DebugTools_checkInputsToFunctions(query_stations, 'station');

        % Check the central_traversal input
        fcn_DebugTools_checkInputsToFunctions(central_traversal, 'traversal');


        % Check the nearby_traversal input
        fcn_DebugTools_checkInputsToFunctions(nearby_traversal, 'traversal');

        % Check cases specific to this function
        if any(query_stations<central_traversal.Station(1,1)) || any(query_stations>central_traversal.Station(end,1))
            fprintf(1,'Min of central_traversal stations: %.2f\n',central_traversal.Station(1));
            fprintf(1,'Min of query stations: %.2f\n',min(query_stations));
            fprintf(1,'Max of central_traversal stations: %.2f\n',central_traversal.Station(end,1));
            fprintf(1,'Max of query stations: %.2f\n',max(query_stations));
            warning('The station query locations should be within the full range of stations within the central_traversal. Rounding to closest station.');
        end
    end
end

% The figure number is passed on as it was given
figNum = [];
if MAX_NARGIN == nargin
    figNum = varargin{end};
end

%% Main code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% This function is a thin wrapper: it converts traversals to paths, and calls
% the path version, which does the calculation and the plotting

% Round stations outside the traversal to its first or last station
query_stations = min(max(query_stations, central_traversal.Station(1,1)), central_traversal.Station(end,1));

% Does the user want to give a rounding type?
flag_rounding_type = []; % Default is that of the path version
if 4 <= nargin
    flag_rounding_type = varargin{1};
end

% Define search radius?
search_radius = central_traversal.Station(end)*3;
if 5 <= nargin
    temp = varargin{2};
    if ~isempty(temp) % Did the user NOT give an empty value?
        search_radius = temp;
    end
end

% The nearby traversal is given as [X Y], so the points found are [X Y] too,
% as before
[central_path, stationsToPath] = fcn_Path_convertTraversalToPath(central_traversal);
[closest_path_points, closest_distances] = ...
    fcn_Path_findOrthogonalHitFromPathToPath(...
    stationsToPath(query_stations), central_path, ...
    [nearby_traversal.X nearby_traversal.Y], ...
    flag_rounding_type, search_radius, figNum);

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends the function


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
