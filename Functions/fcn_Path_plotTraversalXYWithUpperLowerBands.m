function fcn_Path_plotTraversalXYWithUpperLowerBands(middle_traversal, upper_traversal, lower_traversal, varargin)

MATLABFLAG_PATH_FLAG_WARN_PLOTTRAVERSALXYUPPERLOWER = getenv("MATLABFLAG_PATH_FLAG_WARN_PLOTTRAVERSALXYUPPERLOWER");

if isempty(MATLABFLAG_PATH_FLAG_WARN_PLOTTRAVERSALXYUPPERLOWER)

    warning('on','backtrace');
    warning(['The function fcn_Path_plotTraversalXYWithUpperLowerBands is being deprecated. ' ...
        'Please use fcn_Path_plotPathXYWithUpperLowerBands instead.']);

    setenv('MATLABFLAG_PATH_FLAG_WARN_PLOTTRAVERSALXYUPPERLOWER','1');
end

% fcn_Path_plotTraversalXYWithUpperLowerBands
% Plots a traversal with a band defined by an upper and lower traversal.
% All traversals must have the same data length.
%
% FORMAT:
%
%      fcn_Path_plotTraversalXYWithUpperLowerBands(...
%            middle_traversal,...
%            upper_traversal,...
%            lower_traversal,...
%            (figNum));
%
% INPUTS:
%
%      middle_traversal: the traversal that is being used for the middle
%      plot
%
%      upper_traversal: the traversal that is being used to define the
%      upper band
%
%      lower_traversal: the traversal that is being used to define the
%      lower band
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
%      (none)
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%      fcn_Path_plotPathXYWithUpperLowerBands
%
% EXAMPLES:
%
%     See the script: script_test_fcn_Path_plotTraversalXYWithUpperLowerBands
%     for a full test suite.
%
% This function was written on 2022_01_03 by S. Brennan
% Questions or comments? sbrennan@psu.edu

% Revision history:
% 2022_01_03:
% - wrote the code originally, using fcn_Path_plotTraversalXYWithVarianceBands
% 2025_06_23 - S. Brennan
% - Updated debugging and input checks
% 2026_12_26 - S. Brennan (drafted with Claude)
% - Fixed figNum = -1, which opened a figure although the header says not to
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Added a warning, once per session, that this function is being deprecated
% - Now a thin wrapper, with the same results, around the path version:
%   % fcn_Path_plotPathXYWithUpperLowerBands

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

        % Check the middle_traversal input
        fcn_DebugTools_checkInputsToFunctions(middle_traversal, 'traversal');

        % Check the middle_traversal input
        fcn_DebugTools_checkInputsToFunctions(upper_traversal, 'traversal');

        % Check the middle_traversal input
        fcn_DebugTools_checkInputsToFunctions(lower_traversal, 'traversal');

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

fcn_Path_plotPathXYWithUpperLowerBands(...
    [middle_traversal.X middle_traversal.Y], ...
    [upper_traversal.X upper_traversal.Y], ...
    [lower_traversal.X lower_traversal.Y], figNum);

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
