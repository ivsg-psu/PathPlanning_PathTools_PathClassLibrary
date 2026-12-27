function [traversal_average, closestXs, closestYs, closestDistances] = ...
    fcn_Path_findAverageTraversalViaOrthoProjection(data,varargin)

MATLABFLAG_PATH_FLAG_WARN_FINDAVERAGETRAVERSALVIAORTHO = getenv("MATLABFLAG_PATH_FLAG_WARN_FINDAVERAGETRAVERSALVIAORTHO");

if isempty(MATLABFLAG_PATH_FLAG_WARN_FINDAVERAGETRAVERSALVIAORTHO)

    warning('on','backtrace');
    warning(['The function fcn_Path_findAverageTraversalViaOrthoProjection is being deprecated. ' ...
        'Please use fcn_Path_findAveragePath instead.']);


    setenv('MATLABFLAG_PATH_FLAG_WARN_FINDAVERAGETRAVERSALVIAORTHO','1');
end

% fcn_Path_findAverageTraversalViaOrthoProjection
% finds the average traversal of several traversals by taking a reference
% traversal or, if of a referemce traversal is not given, it uses as a
% reference the traversal with longest number of points. 
%
% As additional outputs, for each point in the traversal, this function
% also finds the intersection point in other traversals via orthogonal
% projection, and saves these points into arrays to denote the closest X
% and Y coordinates, and the distances. These X, Y, and distance arrays
% have M columns, one for each traversal, and N rows, one for each station
% in the reference traversal.
%
% FORMAT: 
%     [path_average, closestXs, closestYs, closestDistances] = ...
%         fcn_Path_findAverageTraversalViaOrthoProjection(data,... 
%                 (stationInterval),...
%                 (max_num_iterations),...
%                 (exit_tolerance),...
%                 (figNum));
%
% INPUTS:
%
%      data: a traversals type data structure, namely a structure
%      containing a cell array of traversals, each with subfields of X, Y,
%      etc. in the following form
%           data.traversal{i_path}.X
%      Note that i_path denotes an index into a different traversal. Each
%      traversal will be compared separately. It is assumed there are M
%      traversals, with M >=1.
%
%      (OPTIONAL INPUTS)
%
%      stationInterval: the station distance interval of the resulting
%      average path, in meters. Default is: stationInterval = 1; % units are meters 
%
%      max_num_iterations: an integer to specify the maximum number of
%      iterations to perform in the path averaging, where the solution of
%      the first processing step serves as the starting paths for
%      the second iteration, etc. Usually, convergence occurs
%      within 3 to 10 iterations (the default is 40). Note that, within the
%      function, a debug flag can be set to plot and analyze convergence.
%
%      exit_tolerance: the allowable tolerance to make the looping exit
%      before the max_num_iterations is reached. Default is 0.1 meters.
%
%     figNum: a figure number to plot results. If set to -1, skips any
%     input checking or debugging, no figures will be generated, and sets
%     up code to maximize speed. As well, if given, this forces the
%     variable types to be displayed as output and as well makes the input
%     check process verbose.
%
% OUTPUTS:
%
%      path_average: the resulting path representing the average
%      path. Usually, it is decimated at an even spacing which is currently
%      set to 1 meter.
%
%      closestXs:  a N x M vector containing the [X] location of
%      the nearest points at the N average stations projected orthogonally
%      to the M trajectories within all_traversals
%
%      closestYs:  a N x M vector containing the [Y] location of
%      the nearest points at the N average stations projected orthogonally
%      to the M trajectories within all_traversals
%
%      closestDistancess:  a N x M vector containing the distance of
%      the nearest points at the N average stations projected orthogonally
%      to the M trajectories within all_traversals. Note that positive
%      distances are those whose cross product from the
%      reference_trajectory to the intersection is positive, negative
%      distances are in the opposite direction
%
%      For the last three outputs, a traversal is searched for up to 10
%      meters to each side of the average. Where none is found, the values
%      are NaN.
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%      fcn_Path_findAveragePath
%      fcn_Path_convertPathToTraversalStructure
%
% EXAMPLES:
%      
%     See the script: 
%     script_test_fcn_Path_findAverageTraversalViaOrthoProjection
%     script_demo_fcn_Path_findAverageTraversal
%     for a full test suite and demonstration.
%
% This function was written on 2020_11_15 by S. Brennan
% Questions or comments? sbrennan@psu.edu 

% Revision history:
%     
% 2020_11_15  - S. Brennan
% - wrote the code originally - lots of bugs
% 2020_12_25  - S. Brennan
% - added more comments
% 2021_01_01  - S. Brennan
% - fixed the errors with interpolation
% - fixed the bug with the end point truncating toward start
% 2021_01_06  - S. Brennan
% - added functions for input checking
% 2021_01_07  - S. Brennan
% - deleted unused functions
% - renamed function to reflect the traversal output, not path
% 2021_01_09:  - S. Brennan
% - corrected terminology in comments
% - fixed the input argument notation to be traversals
% 2021_12_27:  - S. Brennan
% - corrected dependencies in comments
% 2022_01_03:  - S. Brennan
% - corrected typos in comments
% - fixed a bug where the Z value is not defined in loop
% 2022_01_06:  - S. Brennan
% - refactored code, added weighted averaging to prevent iteration
%     bouncing
% 2022_01_10:  - S. Brennan
% - shut off debugging commentsclose
% 2024_03_14 - S. Brennan
% - shut off traversal_average.Station calculation as it is giving wrong
% length
% 2025_06_23 - S. Brennan
% - Updated debugging and input checks
% - Added use of fcn_Path_equalizePathLengths to fix lengths
% - Updated the input definition list
% - Full rewrite of the function
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Now a thin wrapper around the path version:
%   % fcn_Path_findAveragePath,
%   % the closest points are now looked for up to 10 m to each side

% TO DO
% Need to clean up the code - lots of code "lint"

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figNum variable input
% argument (varargin) is given a number of -1, which is not a valid figure
% number.
MAX_NARGIN = 5; % The largest Number of argument inputs to the function
flag_max_speed = 0;
if (nargin==MAX_NARGIN && isequal(varargin{end},-1))
    flag_do_debug = 0; % Flag to plot the results for debugging
    flag_check_inputs = 0; % Flag to perform input checking
    flag_max_speed = 1;
else
    % Check to see if we are externally setting debug mode to be "on"
    flag_do_debug = 0; % Flag to plot the results for debugging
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
    debug_figNum = 999978; 
else
    debug_figNum = []; 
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

% The options that are not given are empty, so the path version uses its
% defaults, which are the same
options = cell(1,3); % stationInterval, max_num_iterations, exit_tolerance
N_options = min(length(varargin),3);
options(1:N_options) = varargin(1:N_options);
averaging_weights = []; % All traversals count the same

% Only XY is used, so the average has no heights, as before
cellArrayOfPaths = cell(length(data.traversal),1);
for ith_path = 1:length(data.traversal)
    cellArrayOfPaths{ith_path} = [data.traversal{ith_path}.X data.traversal{ith_path}.Y];
end
[path_average, closestXs, closestYs, closestDistances] = ...
    fcn_Path_findAveragePath(cellArrayOfPaths, options{:}, averaging_weights, figNum);
traversal_average = fcn_Path_convertPathToTraversalStructure(path_average, -1);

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
