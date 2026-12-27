function [closestXs,closestYs,closestZs,closestYaws] = ...
    fcn_Path_findClosestPointsToTraversal(...
    reference_traversal,data,varargin)

MATLABFLAG_PATH_FLAG_WARN_FINDCLOSESTPOINTS = getenv("MATLABFLAG_PATH_FLAG_WARN_FINDCLOSESTPOINTS");

if isempty(MATLABFLAG_PATH_FLAG_WARN_FINDCLOSESTPOINTS)

    warning('on','backtrace');
    warning('The function fcn_Path_findClosestPointsToTraversal is being deprecated. Please use fcn_Path_findClosestPointsToPath instead.');


    setenv('MATLABFLAG_PATH_FLAG_WARN_FINDCLOSESTPOINTS','1');
end

% This function finds the projection point on each traversal from a
% reference path by snapping each vertex of the reference traversal onto
% the nearby traversals. Each "snap" calculates the nearest point within
% each other traversal by measuring the orthogonal distance from the nearby
% traversal, to the point on the reference_traversal. Thus, the "snap
% points" are always orthogonal to each nearby traversal, and represent the
% closest that traversal gets to the reference_traversal when measured at
% the reference_traversal points.
%
% FORMAT:
%
%      [closestXs,closestYs,closestZs,closestYaws] = ...
%      fcn_Path_findClosestPointsToTraversal(path, data,...
%        (flag_yaw), (flag_3D), (figNum))
%
% INPUTS:
%
%      reference_traversal: a traversal structure that specifies the
%      traversal where projections to other paths are taking place.
%
%      data: a traversals type data structure, namely a structure
%      containing a cell array of traversals, each with subfields of X, Y,
%      etc. in the following form
%           data.traversal{i_path}.X
%      Note that i_path denotes an index into a different traversal.
%      This array of traversals specifies the traversals where
%      intersections from the reference_traversal would hit. Each traversal
%      will be compared separately.
%
%      (OPTIONAL INPUTS)
%
%      (flag_yaw)     = set to 1 to interplate the yaw
%
%      (flag_3D)      = set to 1 to process 3D data (e.g. X, Y, and Z)
%
%     figNum: a figure number to plot results. If set to -1, skips any
%     input checking or debugging, no figures will be generated, and sets
%     up code to maximize speed. As well, if given, this forces the
%     variable types to be displayed as output and as well makes the input
%     check process verbose.
%
% OUTPUTS:
%
%      [closestXs,closestYs,closestZs,closestYaws]  = ...
%          the lane type of each lane, format:table
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%      fcn_Path_findClosestPointsToPath
%      fcn_Path_convertTraversalToPath
%
% EXAMPLES:
%
% See the script: script_test_fcn_Path_findClosestPointsToTraversal
% for a full test suite.
%
% Author:             Liming Gao and S. Brennan (sbrennan@psu.edu)
% Created Date:       2020-07-21

% Revision History
% 2020_02_22 - S. Brennan
% - take yaw into account
% 2020_11_12 - S. Brennan
% - (SNB) added more comments
% 2021_01_07 - S. Brennan
% - Added more comments
% - Updated name to reflect change from path to traverals
% 2021_01_09 - S. Brennan
% - corrected terminology in comments
% - updated dependencies
% - fixed snap function name (it was wrong)
% - added input checking
% 2025_06_23 - S. Brennan
% - Updated debugging and input checks
% 2026_12_26 - S. Brennan (drafted with Claude)
% - Fixed several traversals of (nearly) equal length, which stopped with an
%   % error
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Now a thin wrapper around the path version:
%   % fcn_Path_findClosestPointsToPath,
%   % which fixes several 3D traversals that climb at different places

% TO-DO
% (none)

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figNum variable input
% argument (varargin) is given a number of -1, which is not a valid figure
% number.
MAX_NARGIN = 5; % The largest Number of argument inputs to the function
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

        % Check the reference_traversal input
        fcn_DebugTools_checkInputsToFunctions(reference_traversal, 'traversal');

        % Check the data input
        fcn_DebugTools_checkInputsToFunctions(data, 'traversals');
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

% Does user want to specify flag_yaw or flag_3D?
flags = {0, 0}; % flag_yaw, flag_3D
N_flags = min(length(varargin),2);
flags(1:N_flags) = varargin(1:N_flags);

cellArrayOfPaths = cell(length(data.traversal),1);
for ith_path = 1:length(data.traversal)
    cellArrayOfPaths{ith_path} = fcn_Path_convertTraversalToPath(data.traversal{ith_path});
end
[closestXs, closestYs, closestZs, closestYaws] = ...
    fcn_Path_findClosestPointsToPath(...
    fcn_Path_convertTraversalToPath(reference_traversal), cellArrayOfPaths, ...
    flags{:}, figNum);

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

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
