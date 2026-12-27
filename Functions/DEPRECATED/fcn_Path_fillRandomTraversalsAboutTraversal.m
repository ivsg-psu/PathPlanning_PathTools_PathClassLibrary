function random_traversals = fcn_Path_fillRandomTraversalsAboutTraversal(reference_traversal, varargin)

MATLABFLAG_PATH_FLAG_WARN_FILLRANDOMTRAVERSALS = getenv("MATLABFLAG_PATH_FLAG_WARN_FILLRANDOMTRAVERSALS");

if isempty(MATLABFLAG_PATH_FLAG_WARN_FILLRANDOMTRAVERSALS)

    warning('on','backtrace');
    warning(['The function fcn_Path_fillRandomTraversalsAboutTraversal is being deprecated. ' ...
        'Please use fcn_Path_fillRandomPathsAboutPath instead.']);


    setenv('MATLABFLAG_PATH_FLAG_WARN_FILLRANDOMTRAVERSALS','1');
end

% fcn_Path_fillRandomTraversalsAboutTraversal
% fills in random traversals about a reference traversal. Points are
% generated via orthogonal projection using random normal distribution with
% either a default variance or optional user-defined variance. The station
% points can also be user-specified as randomly distributed uniformly, or
% default to the station points in the reference_traversal if no optional
% inputs are given. The first and last stations are forced to be the same
% as the reference_traversal to prevent the route from randomly becoming
% shorter with repeated calls to this function.
%
% FORMAT:
%
%      random_traversals = ...
%      fcn_Path_fillRandomTraversalsAboutTraversal(...
%            reference_traversal,...
%            (std_deviation),...
%            (num_trajectories),...
%            (num_points),...
%            (flag_generate_random_stations),...
%            (spatial_smoothness),...
%            (figNum));
%
% INPUTS:
%
%      reference_traversal: the traversal that is being used for randomly
%      generating all the other traversals
%
%      (OPTIONAL INPUTS)
%
%      std_deviation: a positive value representing the standard deviation
%      to use in calculating the deviation distance (default is to use the
%      variance in angles along the reference_traversal multiplied by the
%      average segment length in the reference traversal)
%
%      num_trajectories: an integer to specify how many trajectories to
%      generate. (default is 1)
%
%      num_points: an integer to specify the number of points to produce in
%      each random trajectory. (default is same as the reference_trajectory)
%      Note: num_points is not used if flag_generate_random_stations is
%      equal to 0, as this flag forces the station points and their number
%      to match the reference.
%
%      flag_generate_random_stations: a flag to specify whether or not to
%      use random stations along the reference trajectory. Options include:
%            1: Use random station distances (default)
%            0: Use the station distances projected at vertices of the
%            reference traversal
%
%      spatial_smoothness: a distance that sets how smooth the random
%      swerving is. Swerves shorter than about 4 times this distance are
%      increasingly rare. For example: if the spatial smoothness is 20
%      meters, then swerves shorter than about 80 meters (from one side to
%      the other and back) would be increasingly rare. This smoothness is implemented via a zero-phase
%      filtering of the random output that maintains the desired standard
%      deviation. Default value is 40 meters. Note: if the reference
%      trajectory is too corsely sampled for a desired spatial smoothness,
%      a warning will be given.
%
%     figNum: a figure number to plot results. If set to -1, skips any
%     input checking or debugging, no figures will be generated, and sets
%     up code to maximize speed. As well, if given, this forces the
%     variable types to be displayed as output and as well makes the input
%     check process verbose.
%
% OUTPUTS:
%
%      random_trajectories: a structure containing the resulting traversals
%      that are randomly generated about the reference_traversal. If it has
%      heights, so do they: each point has the height of the reference at
%      its station
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%      fcn_Path_fillRandomPathsAboutPath
%      fcn_Path_convertTraversalToPath
%      fcn_Path_convertPathToTraversalStructure
%      fcn_Path_calcSingleTraversalStandardDeviation
%      fcn_Path_calcPathStation
%
% EXAMPLES:
%
%     See the script: script_test_fcn_Path_fillRandomTraversalsAboutTraversal
%     for a full test suite.
%
% This function was written on 2021_01_03 by S. Brennan
% Questions or comments? sbrennan@psu.edu

% Revision history:
% 2021_01_03:
% - wrote the code originally
% 2021_01_07
% - added functionalized input checking
% - fixed typos in comments, plotting at end
% 2021_01_09
% - fixed function calls that were misnamed due to class edits
% - updated dependencies
% 2025_06_23 - S. Brennan
% - Updated debugging and input checks
% 2026_12_26 - S. Brennan (drafted with Claude)
% - Fixed straight references, which gave NaN with the default deviation
% - Fixed errors for references of 6 points or fewer (not smoothed), and for
%   % num_points given with flag_generate_random_stations = 0
% - Fixed the hooks at the start and end, where offsets moved points along
%   % the reference instead of sideways
% - Corrected the header: the results are about 4 times smoother than it said
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Now a thin wrapper around the path version:
%   % fcn_Path_fillRandomPathsAboutPath,
%   % 3D references now give traversals with heights

% TO-DO
% (none)

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figNum variable input
% argument (varargin) is given a number of -1, which is not a valid figure
% number.
MAX_NARGIN = 7; % The largest Number of argument inputs to the function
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
        narginchk(1,MAX_NARGIN);

        % Check the reference_traversal variables
        fcn_DebugTools_checkInputsToFunctions(reference_traversal, 'traversal');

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

% The options that are not given are empty, so the path version uses its
% defaults, which are the same
options = cell(1,5); % std_deviation, num_trajectories, num_points, flag_generate_random_stations, spatial_smoothness
N_options = min(length(varargin),5);
options(1:N_options) = varargin(1:N_options);

% Resampled traversals store longer stations than the distances between
% their points (see fcn_Path_convertTraversalToPath). The defaults below keep
% using the stored ones, so that the random traversals look as before
reference_path = fcn_Path_convertTraversalToPath(reference_traversal);
path_stations = fcn_Path_calcPathStation(reference_path, -1);
if isempty(options{1})
    options{1} = fcn_Path_calcSingleTraversalStandardDeviation(reference_traversal, -1);
end
if isempty(options{5})
    options{5} = 40; % the default spatial smoothness. Units are meters
end
options{5} = options{5}*path_stations(end)/reference_traversal.Station(end);

random_paths = fcn_Path_fillRandomPathsAboutPath(reference_path, options{:}, figNum);

% Convert the resulting paths to traversals
for ith_path = 1:length(random_paths)
    random_traversals.traversal{ith_path} = fcn_Path_convertPathToTraversalStructure(random_paths{ith_path}, -1);
end

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%§
