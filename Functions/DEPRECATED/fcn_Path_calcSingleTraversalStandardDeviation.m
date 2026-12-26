function std_deviation = fcn_Path_calcSingleTraversalStandardDeviation(reference_traversal, varargin)

MATLABFLAG_PATH_FLAG_WARN_CALCSINGLETRAVERSALSTD = getenv("MATLABFLAG_PATH_FLAG_WARN_CALCSINGLETRAVERSALSTD");

if isempty(MATLABFLAG_PATH_FLAG_WARN_CALCSINGLETRAVERSALSTD)

    warning('on','backtrace');
    warning(['The function fcn_Path_calcSingleTraversalStandardDeviation is being deprecated. ' ...
        'Please use fcn_Path_calcSinglePathStandardDeviation instead.']);

    setenv('MATLABFLAG_PATH_FLAG_WARN_CALCSINGLETRAVERSALSTD','1');
end

% fcn_Path_calcSingleTraversalStandardDeviation
% calculates the standard deviation in the offsets of a single traversal by
% analyzing the variance in angles along a reference_traversal, then
% multiplying these by the average segment length in the reference
% traversal. The resulting standard deviation approximates the
% variance in lateral offset that occurs at the end of each segment, versus
% a line projected from the previous segment.
%
% FORMAT:
%
%      std_deviation = ...
%      fcn_Path_calcSingleTraversalStandardDeviation(...
%            reference_traversal,...
%            (figNum));
%
% INPUTS:
%
%      reference_traversal: the traversal that is being used for randomly
%      generating all the other traversals
%
%     (OPTIONAL INPUTS)
%
%     figNum: a figure number to plot results. If set to -1, skips any
%     input checking or debugging, no figures will be generated, and sets
%     up code to maximize speed. As well, if given, this forces the
%     variable types to be displayed as output and as well makes the input
%     check process verbose..
%
% OUTPUTS:
%
%      std_deviation: the standard deviation in the offset of the traversal
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%      fcn_Path_calcDiffAnglesBetweenPathSegments
%      fcn_Path_plotTraversalXYWithVarianceBands
%
% EXAMPLES:
%
%     See the script: script_test_fcn_Path_calcSingleTraversalStandardDeviation
%     for a full test suite.
%
% This function was written on 2021_01_05 by S. Brennan
% Questions or comments? sbrennan@psu.edu

% Revision history:
% 2021_01_05:
% - wrote the code originally
% 2021_01_06:
% - added functions for input checking
% 2021_01_07:
% - fixed typos in comments, and in header
% 2025_06_23 - S. Brennan
% - Updated debugging and input checks
% 2026_12_26 - S. Brennan (drafted with Claude)
% - Fixed traversals with 2 points, which stopped with an error

% TO-DO
% (none)

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figNum variable input
% argument (varargin) is given a number of -1, which is not a valid figure
% number.
MAX_NARGIN = 2; % The largest Number of argument inputs to the function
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

        % Check the reference_traversal input
        fcn_DebugTools_checkInputsToFunctions(reference_traversal, 'traversal');
    end
end

% Does user want to show the plots?
flag_do_plots = 0; % Default is to NOT show plots
if (0==flag_max_speed) && (MAX_NARGIN == nargin) 
    temp = varargin{end};
    if ~isempty(temp) % Did the user NOT give an empty figure number?
        figNum = temp;
        figure(figNum);
        flag_do_plots = 1;
    end
else
    if flag_do_debug
        fig = figure;  
        figNum = fig.Number;
        flag_do_plots = 1;
    end
end


%% Main code starts here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Standard deviation: this is calculated by the standard deviation in path
% angles times the mean segment length. The reason for this is that this
% distance represents the average deviation laterally, right or left, of
% each segment. This is a good first guess to produce paths of similar
% curviness to the original path.

% FIll in useful variables
X_reference = reference_traversal.X;
Y_reference = reference_traversal.Y;
Station_reference = reference_traversal.Station;
reference_path = [X_reference Y_reference];

% Calculate angle changes between points
if length(reference_path(:,1))>2
    diff_angles = fcn_Path_calcDiffAnglesBetweenPathSegments(reference_path,-1);
    std_angles = std(diff_angles);
else
    std_angles = 0; % A traversal with only 2 points is one straight line
end
mean_segment_length = mean(diff(Station_reference));
std_deviation = std_angles*mean_segment_length;


%% Plot the results (for debugging)?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____       _
%  |  __ \     | |
%  | |  | | ___| |__  _   _  __ _
%  | |  | |/ _ \ '_ \| | | |/ _` |
%  | |__| |  __/ |_) | |_| | (_| |
%  |_____/ \___|_.__/ \__,_|\__, |
%                            __/ |
%                           |___/
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if flag_do_plots

    % Plot the results
    fcn_Path_plotTraversalXYWithVarianceBands(reference_traversal,...
    std_deviation,figNum);
    title(sprintf('Standard deviation found to be: %.2f',std_deviation));
    xlabel('X [m]');
    ylabel('Y [m]'); 
    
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
