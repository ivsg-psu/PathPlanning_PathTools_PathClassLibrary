function [closest_path_point,s_coordinate,path_point_yaw,....
    first_path_point_index,...
    second_path_point_index,...
    percent_along_length] = ...
    fcn_Path_snapPointOntoNearestTraversal(point, traversal, varargin)

MATLABFLAG_PATH_FLAG_WARN_SNAPPOINTONT = getenv("MATLABFLAG_PATH_FLAG_WARN_SNAPPOINTONT");

if isempty(MATLABFLAG_PATH_FLAG_WARN_SNAPPOINTONT)

    warning('on','backtrace');
    warning(['The function fcn_Path_snapPointOntoNearestTraversal is being deprecated. ' ...
        'Please use fcn_Path_snapPointOntoNearestPath instead.']);

    setenv('MATLABFLAG_PATH_FLAG_WARN_SNAPPOINTONT','1');
end

% fcn_Path_snapPointOntoNearestTraversal
% Finds location on a traversal that is closest to a given point,
% e.g. snapping the point onto the traversal.
% This function usually finds the orthogonal point on the path.
% At times, the orthogonal point lies off the path at corners. In such
% cases, the nearest neigbour is taken as the corner.
% 'path_point_yaw' gives orientation of the path at
% 'first_path_point_index'.
%
% FORMAT:
%
%      [closest_path_point,s_coordinate,path_point_yaw,....
%      first_path_point_index,...
%      second_path_point_index,...
%      percent_along_length] = ...
%      fcn_Path_snapPointOntoNearestTraversal(point, traversal, (figNum))
%
% INPUTS:
%
%      point: a 1x2 vector containing the [X Y] location of the point
%
%      traversal: a structure with X, Y, and Station, and that each has an
%      N x 1 vector within all of same length. Further, the Station field
%      must be strictly increasing.
%
%     (OPTIONAL INPUTS)
%
%     figNum: a figure number to plot results. If set to -1, skips any
%     input checking or debugging, no figures will be generated, and sets
%     up code to maximize speed. As well, if given, this forces the
%     variable types to be displayed as output and as well makes the input
%     check process verbose.
%
% OUTPUTS:
%
%      closest_path_point: a 1x2 vector containing the [X Y] location of
%      the nearest point on the traversal
%
%      s_coordinate: a scalar (1x1) representing the s-coordinate distance
%      along the traversal
%
%      path_point_yaw: a scalar (1x1) representing the yaw angle (rad) of
%      the path segment in the traversal to which the point snapped.
%
%      first_path_point_index: (1x1) scalar integer which is the index of
%      starting the path segment to which the point snapped
%
%      second_path_point_index: (1x1) scalar integer which is the index of
%      the ending point of the path segment to which the point snapped.
%
%      percent_along_length: (1x1) scalar representing the fraction (from 0
%      to 1) along the path segment to which the point snapped
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%      fcn_Path_snapPointOntoNearestPath
%
% EXAMPLES:
%
% See the script: script_test_fcn_Path_snapPointOntoNearestTraversal
% for a full test suite.
%
% This function was written on 2021_01_29 by Satya Prasad based on
% fcn_snapPointOntoNearestPath written by S. Brennan
% Questions or comments? szm888@psu.edu

% Revision history:
% 2020_01_29 - first write of the code
% 2021_12_27 - improved the comments, fixed input argument comments
% 2023_04_24 - sbrennan@psu.edu
% - converted code to a nested call to fcn_Path_snapPointOntoNearestPath
% - fixed debug plotting to match fcn_Path_snapPointOntoNearestPath
% 2023_09_29 - sbrennan@psu.edu
% - updated code to use fcn_Path_snapPointToPathViaVectors
% - fixed bug where it can call a yaw value larger than the array
% 2025_06_23 - S. Brennan
% - Updated debugging and input checks
% 2026_12_26 - S. Brennan (drafted with Claude)
% - Fixed stations on 3D traversals, which ignored the slope
% - The Yaw field is no longer required, as the header says
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Now a thin wrapper, with the same results, around the path version:
%   % fcn_Path_snapPointOntoNearestPath

% TO-DO
% Allow multiple points, e.g.
%      point: a Nx2 vector where N is the number of points, but at least 1.


%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figNum variable input
% argument (varargin) is given a number of -1, which is not a valid figure
% number.
MAX_NARGIN = 3; % The largest Number of argument inputs to the function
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
        narginchk(2,MAX_NARGIN);

        % Check the Path variables
        fcn_DebugTools_checkInputsToFunctions(traversal, 'traversal');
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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% This function is a thin wrapper: it converts traversals to paths, and calls
% the path version, which does the calculation and the plotting

% The path version gives [X Y Z] for traversals with heights. This function
% gives [X Y] only, as it always has
[closest_path_point,s_coordinate,path_point_yaw,...
    first_path_point_index,...
    second_path_point_index,...
    percent_along_length] = ...
    fcn_Path_snapPointOntoNearestPath(point, fcn_INTERNAL_convertTraversalToPath(traversal), figNum);
closest_path_point = closest_path_point(:,1:2);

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

%% fcn_INTERNAL_convertTraversalToPath
function path = fcn_INTERNAL_convertTraversalToPath(traversal)
% The points of a traversal, as [X Y], or [X Y Z] if it has heights
path = [traversal.X traversal.Y];
if isfield(traversal,'Z') && any(traversal.Z~=0)
    path = [path traversal.Z];
end
end % Ends fcn_INTERNAL_convertTraversalToPath
