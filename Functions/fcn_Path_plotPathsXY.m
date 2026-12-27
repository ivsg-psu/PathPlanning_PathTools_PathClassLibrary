function h = fcn_Path_plotPathsXY(cellArrayOfPaths,varargin)
% fcn_Path_plotPathsXY
% Plots the XY positions of all paths existing in a data structure
%
% FORMAT:
%
%       h = fcn_Path_plotPathsXY(cellArrayOfPaths,(figNum))
%
% INPUTS:
%
%      cellArrayOfPaths: a cell array of paths to plot, with each path being a N x 2
%      or N x 3 set of coordinates representing the [X Y] or [X Y Z]
%      coordinates, in sequence, of a path. A row of NaN leaves a gap in the
%      line.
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
%      h: a handle to the resulting figure
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%       See the script: script_test_fcn_Path_plotPathsXY.m for a full test
%       suite.
%
% This function was written on 2020_11_12 by S. Brennan
% Questions or comments? sbrennan@psu.edu

% Revision history:
% 2020_11_12
% - wrote the code
% 2021_01_06
% - added functions for input checking
% 2021_01_07
% - renamed function to show that cellArrayOfPaths being used, not paths
% 2021_12_10
% - updated header for clarity
% 2025_06_23 - S. Brennan
% - Updated debugging and input checks
% 2025_07_01 - S. Brennan
% - removed traversal type to convert function to path type, using
% fcn_Path_plotTraversalsXY as template
% 2026_12_26 - S. Brennan (drafted with Claude)
% - Fixed figNum = -1, which opened a figure although the header says not to
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Paths with NaN values are now accepted, and plotted with gaps (Sean, Q022)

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

        % Check the cellArrayOfPaths input
        if ~iscell(cellArrayOfPaths)
            error('cellArrayOfPaths input must be a cell type');
        end
        % NaN values are allowed: they leave a gap in the line. So is a path
        % with only one point
        for ith_cell = 1:length(cellArrayOfPaths)
            thisPath = cellArrayOfPaths{ith_cell};
            if ~isnumeric(thisPath) || ~ismatrix(thisPath) || ~any(size(thisPath,2)==[2 3])
                error('Path:plotPathsXY:badPath','Each path must be an N x 2 or N x 3 list of points. Path %.0f is not.',ith_cell);
            end
        end
    end
end

% Does user want to show the plots?
flag_do_plots = 1; % Default is to make a plot
figNum = [];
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
if flag_max_speed
    flag_do_plots = 0; % Fast mode makes no figures
    h = [];
elseif isempty(figNum)
    temp = figure;
    figNum = temp.Number;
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




%% Any debugging?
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
    figure(figNum);

    % Check to see if hold is already on. If it is not, set a flag to turn it
    % off after this function is over so it doesn't affect future plotting
    flag_shut_hold_off = 0;
    if ~ishold
        flag_shut_hold_off = 1;
        hold on
    end

    NumPaths = length(cellArrayOfPaths);
    h = zeros(NumPaths,1);
    for i_path= 1:NumPaths
        h(i_path) = plot(cellArrayOfPaths{i_path}(:,1),cellArrayOfPaths{i_path}(:,2),'-o');
    end

    % Shut the hold off?
    if flag_shut_hold_off
        hold off;
    end

    % Add labels
    title('X vs Y')
    xlabel('X [m]')
    ylabel('Y [m]')
end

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
