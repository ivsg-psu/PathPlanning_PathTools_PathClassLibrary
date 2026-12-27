function [traversal_trimmed,flag_outside_start, flag_outside_end] = ...
    fcn_Path_findTraversalStationSegment(...
    long_traversal, s_coord_start,s_coord_end, varargin)

MATLABFLAG_PATH_FLAG_WARN_FINDTRAVERSALSTATION = getenv("MATLABFLAG_PATH_FLAG_WARN_FINDTRAVERSALSTATION");

if isempty(MATLABFLAG_PATH_FLAG_WARN_FINDTRAVERSALSTATION)

    warning('on','backtrace');
    warning(['The function fcn_Path_findTraversalStationSegment is being deprecated. ' ...
        'Please use fcn_Path_findPathStationSegment instead.']);


    setenv('MATLABFLAG_PATH_FLAG_WARN_FINDTRAVERSALSTATION','1');
end

% fcn_Path_findTraversalStationSegment
% Finds portion of a long_traversal that contains the given s_coordinates,
% starting from s_coord_start to s_coord_end, and returns that portion as
% another traversal "trimmed" out of the original by finding the path
% segments within the long traversal closest to the queried s-coordinates.
% If the s-coordinates are outside those of the long_traversal, then flags
% are set to 1 for either flag_outside_start, flag_outside_end; otherwise,
% these flags are zero. The end station of the trimemd traversal will round
% up to end of whatever segment is cut by s_coord_end.
%
% Note that this function always returns at least 2 points representing the
% closest path segment, even if both s-point queries are outside the given
% path.
%
% 
% FORMAT: 
%
%      [traversal_trimmed,flag_outside_start, flag_outside_end] = ...
%      fcn_Path_findTraversalStationSegment(...
%      long_traversal, s_coord_start,s_coord_end, 
%      (figNum))
%
% INPUTS:
%
%      long_traversal:  the traversal that is being used for trimming by
%      the given station coordinates.
%
%      s_coord_start: a 1x1 (scalar) indicating the s-coordinate location
%      at which the query starts. The path segment output will start at
%      previous s-value to this station.
%
%      s_coord_end: a 1x1 (scalar) indicating the s-coordinate location
%      at which the query ends. The path segment output will end at
%      subsequent s-value to this station.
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
%      traversal_trimmed: a traversal output trimmed out of the original
%      traversal. 
%
%      flag_outside_start, flag_outside_end: flags that are set equal to 1
%      if the query is outside the s-distance within the given path at
%      either the start, the end, or both
%
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%      fcn_Path_findPathStationSegment
%      fcn_Path_convertTraversalToPath
%      fcn_Path_convertPathToTraversalStructure
%
% EXAMPLES:
%      
% See the script: 
% script_test_fcn_Path_findTraversalStationSegment.m
% for a full test suite.
%
% This function was written on 2020_10_14 by S. Brennan
% Questions or comments? sbrennan@psu.edu 

% Revision history:
% 2020_10_14:
% - first write of the code
% 2020_11_15:
% - changed the name to prep for Paths class
% 2021_01_08
% - started updating for new class
% 2021_01_09
% - updated name and types to take traversal inputs
% - added input checking
% - added flag_do_plots
% 2025_06_23 - S. Brennan
% - Updated debugging and input checks
% 2026_12_26 - S. Brennan (drafted with Claude)
% - Fixed the flags: a query exactly at the first or last station was
%   % reported as outside
% - Fixed heights of 3D traversals, which became zero
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Now a thin wrapper around the path version:
%   % fcn_Path_findPathStationSegment,
%   % with the same results

% TO-DO
% (none)

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figNum variable input
% argument (varargin) is given a number of -1, which is not a valid figure
% number.
MAX_NARGIN = 4; % The largest Number of argument inputs to the function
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

        % Check the long_traversal input
        fcn_DebugTools_checkInputsToFunctions(long_traversal, 'traversal');

        % Check the s_coord_start input
        fcn_DebugTools_checkInputsToFunctions(s_coord_start, 'station');

        % Check the s_coord_end input
        fcn_DebugTools_checkInputsToFunctions(s_coord_end, 'station');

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

[long_path, stationsToPath] = fcn_Path_convertTraversalToPath(long_traversal);
[path_trimmed, flag_outside_start, flag_outside_end] = ...
    fcn_Path_findPathStationSegment(long_path, ...
    stationsToPath(s_coord_start), stationsToPath(s_coord_end), figNum);
traversal_trimmed = fcn_Path_convertPathToTraversalStructure(path_trimmed, -1);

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
