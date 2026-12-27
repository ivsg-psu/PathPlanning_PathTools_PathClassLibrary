function [closestXs, closestYs, closestDistances] = ...
    fcn_Path_findOrthoScatterFromTraversalToTraversals(...
    reference_station_points, reference_traversal, ...
    all_traversals, varargin)

MATLABFLAG_PATH_FLAG_WARN_FINDORTHOSCATTER = getenv("MATLABFLAG_PATH_FLAG_WARN_FINDORTHOSCATTER");

if isempty(MATLABFLAG_PATH_FLAG_WARN_FINDORTHOSCATTER)

    warning('on','backtrace');
    warning(['The function fcn_Path_findOrthoScatterFromTraversalToTraversals is being deprecated. ' ...
        'Please use fcn_Path_findOrthoScatterFromPathToPaths instead.']);

    setenv('MATLABFLAG_PATH_FLAG_WARN_FINDORTHOSCATTER','1');
end

% fcn_Path_findOrthoScatterFromTraversalToTraversals
% Given a central traversal and a set of stations along that traversal,
% finds the locations on the nearby traversals that are closest to the central
% traveral at each station point. Closest is defined via an orthogonal
% projection (or modifications of orthogonal projections) from the central
% traversal outward toward nearby traversals. Note that this function is
% essentially the multi-traversal version of:
% fcn_Path_findOrthogonalHitFromTraversalToTraversal, which is called
% internally over/over for each traversal.
%
% FORMAT:
%
%      [closestXs, closestYs, closestDistances] = ...
%        fcn_Path_findOrthoScatterFromTraversalToTraversals(...
%        reference_station_points, reference_traversal, all_traversals,...
%        (flag_rounding_type), (search_radius), (figNum));
%
% INPUTS:
%
%      reference_station_points: an N x 1 vector containing the stations on
%      the reference_traversal where the orthogonal projections should take
%      place
%
%      reference_traversal: a traversal structure that specifies the
%      traversal where projections to other traversals are taking place.
%
%      all_traversals: a traversals type data structure containing a cell
%      array of traversal structures that specifies the traversals where
%      intersections from the reference_traversal would hit.
%
%      (OPTIONAL INPUTS)
%      flag_rounding_type: a flag to indicate which type of projection is
%      used, especially when stations are located at the end-points of
%      segments within the nearby_traversal. Note that the very first point
%      always uses projections from the following segement, and the very
%      last point always uses the prior. The flag determines behaviors for
%      endpoints of internal segments. The options include:
%
%          flag_rounding_type = 1;  % This is the default, and indicates
%          that the orthogonal projection of an endpoint is created by the
%          PRIOR segment leading up to each station query point.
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
%          of each segment, and then for each station qeuary, the vector
%          projections are interpolated from their prior and subsequent
%          vectors. Note that this can generate non-orthogonal results.
%
%      search_radius: how far in station distance for the search points to
%      look (default is 3 times the differences in station lengths within
%      all_traversals )
%
%     figNum: a figure number to plot results. If set to -1, skips any
%     input checking or debugging, no figures will be generated, and sets
%     up code to maximize speed. As well, if given, this forces the
%     variable types to be displayed as output and as well makes the input
%     check process verbose.
%
% OUTPUTS:
%
%      closestXs:  a NxM vector containing the [X] location of
%      the nearest points at the N stations projected orthogonally to the M
%      trajectories with all_traversals
%
%      closestYs:  a NxM vector containing the [Y] location of
%      the nearest points at the N stations projected orthogonally to the M
%      trajectories with all_traversals
%
%      closestDistancess:  a NxM vector containing the distance of
%      the nearest points at the N stations projected orthogonally to the M
%      trajectories with all_traversals. Note that positive distances are
%      those whose cross product from the reference_trajectory to the
%      intersection is positive, negative distances are in the opposite
%      direction
%
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%      fcn_Path_findOrthoScatterFromPathToPaths
%      fcn_Path_convertTraversalToPath
%
% EXAMPLES:
%
% See the script: script_test_fcn_Path_findOrthoScatterFromTraversalToTraversals
% for a full test suite.
%
% This function was written on 2021_01_02 by S. Brennan
% Questions or comments? sbrennan@psu.edu

% Revision history:
% 2021_01_02:
% - first write of the code moving this functionality out of
% fcn_Path_findAveragePathViaOrthogonalProjection.m
% 2021_01_07:
% - renamed function to clarify paths versus traversals
% 2021_01_09:
% - corrected terminology in comments
% 2021_12_27:
% - corrected dependencies in comments
% - fixed name fcn_Path_findOrthogonalHitFromTraversalToTraversal
% 2022_01_03
% - found a bug in the constrainted search functionality,
% fcn_Path_findOrthogonalHitFromTraversalToTraversal, fixed it!
% - in the case of single traversal queries, added printing of the
% distance to the hit
% 2025_06_23 - S. Brennan
% - Updated debugging and input checks
% 2026_12_26 - S. Brennan (drafted with Claude)
% - Fixed plotting with an empty search radius, which stopped with an error
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Added a warning, once per session, that this function is being deprecated
% - Now a thin wrapper around the path version:
%   % fcn_Path_findOrthoScatterFromPathToPaths,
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

        % Check the station input
        fcn_DebugTools_checkInputsToFunctions(reference_station_points, 'station');

        % Check the reference_traversal input
        fcn_DebugTools_checkInputsToFunctions(reference_traversal, 'traversal');

        % Check the all_traversals input
        fcn_DebugTools_checkInputsToFunctions(all_traversals, 'traversals');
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
reference_station_points = min(max(reference_station_points, reference_traversal.Station(1,1)), reference_traversal.Station(end,1));

% Does the user want to give a rounding type?
flag_rounding_type = []; % Default is that of the path version
if 4 <= nargin
    flag_rounding_type = varargin{1};
end

% Define search radius?
search_radius = max(reference_traversal.Station)*3;
if 5 <= nargin
    temp = varargin{2};
    if ~isempty(temp)
        search_radius = temp;
    end
end

[reference_path, stationsToPath] = fcn_Path_convertTraversalToPath(reference_traversal);
all_paths = cell(length(all_traversals.traversal),1);
for ith_path = 1:length(all_paths)
    all_paths{ith_path} = fcn_Path_convertTraversalToPath(all_traversals.traversal{ith_path});
end
[closestXs, closestYs, closestDistances] = ...
    fcn_Path_findOrthoScatterFromPathToPaths(...
    stationsToPath(reference_station_points), reference_path, all_paths, ...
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
