function new_traversal = ...
    fcn_Path_newTraversalByStationResampling(input_traversal, new_stations, varargin)

MATLABFLAG_PATH_FLAG_WARN_NEWTRAVERSALBYSTATIONRESAMPLING = getenv("MATLABFLAG_PATH_FLAG_WARN_NEWTRAVERSALBYSTATIONRESAMPLING");

if isempty(MATLABFLAG_PATH_FLAG_WARN_NEWTRAVERSALBYSTATIONRESAMPLING)

    warning('on','backtrace');
    warning(['The function fcn_Path_newTraversalByStationResampling is being deprecated. ' ...
        'Please use fcn_Path_newPathByStationResampling instead.']);


    setenv('MATLABFLAG_PATH_FLAG_WARN_NEWTRAVERSALBYSTATIONRESAMPLING','1');
end

% fcn_Path_newTraversalByStationResampling
% creates a new traversal by resampling a given traversal at given station
% points.
%
% Note: if the stations are intended to align in space between the
% input_traversal and new_traversal traversals, then the first station
% point must be zero.
%
% If the stations are outside the station range of the input traversal,
% then extraploation is used to extend the input_traversal linearly
% outward. This can result in bad data if the path is not approximately
% linear at the endpoints.
%
% FORMAT:
%
%      [new_traversal] = ...
%      fcn_Path_newTraversalByStationResampling(...
%            input_traversal,
%            new_stations,
%            (figNum));
%
% INPUTS:
%
%      input_traversal: a traversal type data structure, namely a structure
%      with subfields of X, Y, Station, etc. in the following form
%           traversal.X
%
%      new_stations: an N x 1 column of stations that contain the locations
%      where the input traversal is to be estimated, with N>=1.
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
%      new_traversal: the resulting traversal representing the resampled
%      result. If new_stations starts at zero, its Station field is
%      new_stations itself: distances along the INPUT traversal. Where the
%      new points cut a corner, they are closer together than that.
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%      fcn_Path_newPathByStationResampling
%      fcn_Path_convertTraversalToPath
%      fcn_Path_convertPathToTraversalStructure
%
% EXAMPLES:
%
%     See the script:
%     script_test_fcn_Path_newTraversalByStationResampling
%     for a full test suite.
%
% This function was written on 2022_01_05 by S. Brennan
% Questions or comments? sbrennan@psu.edu

% Revision history:
% 2022_01_05:
% - wrote the code originally 
% 2025_06_23 - S. Brennan
% - Updated debugging and input checks
% 2026_12_26 - S. Brennan (drafted with Claude)
% - Fixed heights of 3D traversals, which became zero
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Now a thin wrapper around the path version:
%   % fcn_Path_newPathByStationResampling,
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

        % Check the input_traversal input
        fcn_DebugTools_checkInputsToFunctions(input_traversal, 'traversal');

        % Check the new_stations input
        fcn_DebugTools_checkInputsToFunctions(new_stations, 'station');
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

[input_path, stationsToPath] = fcn_Path_convertTraversalToPath(input_traversal);
new_path = fcn_Path_newPathByStationResampling(input_path, stationsToPath(new_stations), figNum);
new_traversal = fcn_Path_convertPathToTraversalStructure(new_path, -1);

% If the stations start at zero, keep them as they were given: distances
% along the INPUT traversal
if 0==new_stations(1,1)
    new_traversal.Station = new_stations;
end

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end
end % End of function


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
