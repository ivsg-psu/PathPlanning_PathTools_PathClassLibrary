function [intersection_points,...
    s_coordinates_in_traversal_1,...
    s_coordinates_in_traversal_2] = ...
    fcn_Path_findIntersectionsBetweenTraversals(...
    traversal_1,...
    traversal_2, ...
    varargin)

MATLABFLAG_PATH_FLAG_WARN_FINDINTERSECTIONSBETWEENTRAV = getenv("MATLABFLAG_PATH_FLAG_WARN_FINDINTERSECTIONSBETWEENTRAV");

if isempty(MATLABFLAG_PATH_FLAG_WARN_FINDINTERSECTIONSBETWEENTRAV)

    warning('on','backtrace');
    warning(['The function fcn_Path_findIntersectionsBetweenTraversals is being deprecated. ' ...
        'Please use fcn_Path_findIntersectionsBetweenPaths instead.']);

    setenv('MATLABFLAG_PATH_FLAG_WARN_FINDINTERSECTIONSBETWEENTRAV','1');
end

% fcn_Path_findIntersectionsBetweenTraversals
% Given two traversals, finds the intersection points between the traverals
% and returns the results as points, station coordinates in 1, and station
% coordinates in 2
%
% FORMAT:
%
%      [intersection_points,...
%       s_coordinates_in_traversal_1,...
%       s_coordinates_in_traversal_2] = ...
%        fcn_Path_findIntersectionsBetweenTraversals(...
%        traversal_1,traversal_2,...
%        (figNum));
%
% INPUTS:
%
%      traversal_1: a traversal structure that specifies the path,
%      s-coordinates, etc of the first traveral
%
%      traversal_2: a traversal structure that specifies the path,
%      s-coordinates, etc of the second traveral
%
%      (OPTIONAL INPUTS)
%
%     figNum: a figure number to plot results. If set to -1, skips any
%     input checking or debugging, no figures will be generated, and sets
%     up code to maximize speed. As well, if given, this forces the
%     variable types to be displayed as output and as well makes the input
%     check process verbose.
%
% OUTPUTS:
%
%      intersection_points: a Mx2 vector containing the [X Y] locations of
%      the M intersections between two traversals. Returns an empty matrix
%      if there are no intersections
%
%      s_coordinates_in_traversal_1: a scalar (1x1) representing the
%      s-coordinate distance along the first traversal where the
%      intersection(s) take place
%
%      s_coordinates_in_traversal_2: a scalar (1x1) representing the
%      s-coordinate distance along the second traversal where the
%      intersection(s) take place
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%      fcn_Path_findIntersectionsBetweenPaths
%      fcn_Path_convertTraversalToPath
%
% EXAMPLES:
%
% See the script: script_test_fcn_Path_findIntersectionsBetweenTraversals
% for a full test suite.
%
% This function was written on 2021_01_23 by S. Brennan
% Questions or comments? sbrennan@psu.edu

% Revision history:
% 2021_01_23:
% - first write of the code
% 2025_06_23 - S. Brennan
% - Updated debugging and input checks
% 2026_12_26 - S. Brennan (drafted with Claude)
% - Fixed stations on traversal_2 if it is 3D, which ignored the slope
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Now a thin wrapper around the path version:
%   % fcn_Path_findIntersectionsBetweenPaths,
%   % with the same results

% TO-DO
% (none)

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

        % Check the traversal_1 input
        fcn_DebugTools_checkInputsToFunctions(traversal_1, 'traversal');

        % Check the traversal_2 input
        fcn_DebugTools_checkInputsToFunctions(traversal_2, 'traversal');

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

[path_1, ~, stationsToTraversal_1] = fcn_Path_convertTraversalToPath(traversal_1);
[path_2, ~, stationsToTraversal_2] = fcn_Path_convertTraversalToPath(traversal_2);
[intersection_points, s_coordinates_in_path_1, s_coordinates_in_path_2] = ...
    fcn_Path_findIntersectionsBetweenPaths(path_1, path_2, figNum);

% The path version adds heights for 3D paths. This function gives [X Y] only,
% as it always has
if ~isempty(intersection_points)
    intersection_points = intersection_points(:,1:2);
end
s_coordinates_in_traversal_1 = stationsToTraversal_1(s_coordinates_in_path_1);
s_coordinates_in_traversal_2 = stationsToTraversal_2(s_coordinates_in_path_2);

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
