function h = fcn_Path_plotPathsYaw(cellArrayOfPaths, figNum)
% fcn_Path_plotPathsYaw
% Plots the yaw angle, in degrees, against the station for one or more
% paths. A path with N points has N-1 segments, so it has N-1 yaw angles.
% Each angle is plotted at the station where its segment starts.
%
% This is the path version of fcn_Path_plotTraversalsYaw. Its inputs are
% given by position, not by name, so that callers can move from that
% function, or from fcn_Path_plotPathsXY, by changing only the data.
%
% FORMAT:
%
%       h = fcn_Path_plotPathsYaw(cellArrayOfPaths, (figNum))
%
% INPUTS:
%
%      cellArrayOfPaths: a cell array of paths to plot, with each path being
%      an N x 2 or N x 3 list of [X Y] or [X Y Z] points, in sequence, with
%      N>=2. A single path, not in a cell array, is also accepted. 2D and 3D
%      paths can be mixed.
%
%      For a 3D path, the station is measured along its slope, and the yaw is
%      the direction as seen from above.
%
%     (OPTIONAL INPUTS)
%
%      figNum: a figure number to plot the results in. The lines are added to
%      the current axes of that figure. If not given, or [], a new figure is
%      opened. If set to -1, skips any input checking or debugging, makes no
%      figure, and gives h = [].
%
% OUTPUTS:
%
%      h: an M x 1 column of handles, one for the line of each of the M paths
%
% DEPENDENCIES:
%
%      fcn_Path_calcPathStation
%      fcn_Path_calcYawFromPathSegments
%
% EXAMPLES:
%
%       % A path that goes east, then north: the yaw is 0, then 90 degrees
%       h = fcn_Path_plotPathsYaw({[0 0; 10 0; 10 10]}, 1);
%
%       See the script:
%       script_test_fcn_Path_plotPathsYaw for a full test suite.
%
% This function was written on 2026_12_27 by S. Brennan (drafted with
% Claude), after fcn_Path_plotTraversalsYaw
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Wrote the code, using fcn_Path_plotTraversalsYaw as template, for plain
%   % paths instead of traversals

% TO-DO:
%
% (none)


% Declare the inputs. This block only names the inputs and sets the
% defaults: it has no class, size, or validator checks, so it adds little
% time to each call. The real input checks are in the gated section below,
% which can be skipped with figNum = -1 or with the
% MATLABFLAG_PATH_FLAG_CHECK_INPUTS environment variable.
arguments
    cellArrayOfPaths
    figNum = []     % Figure to plot in; [] for a new one, -1 for fast mode
end

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figNum input is given a
% value of -1, which is not a valid figure number.
flag_max_speed = 0; % The default. This runs code with all error checking
if isequal(figNum,-1)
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

if flag_do_debug % If debugging is on, print on entry/exit to the function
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

% A single path is treated as a cell array with one path in it
if ~iscell(cellArrayOfPaths)
    cellArrayOfPaths = {cellArrayOfPaths};
end

if 0==flag_max_speed
    if flag_check_inputs
        for ith_path = 1:numel(cellArrayOfPaths)
            thisPath = cellArrayOfPaths{ith_path};
            if ~isnumeric(thisPath) || ~ismatrix(thisPath) || ~any(size(thisPath,2)==[2 3]) || size(thisPath,1)<2
                error('Path:plotPathsYaw:badPath','Each path must be an N x 2 or N x 3 list of points, with N at least 2. Path %.0f is not.',ith_path);
            end
        end
    end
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

% The only work of this function is the plot, below
h = [];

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
flag_do_plots = (0==flag_max_speed); % Fast mode makes no figures
if flag_do_plots
    if isempty(figNum)
        figHandle = figure;
    else
        figHandle = figure(figNum);
    end

    % Use the current axes of the figure, such as a subplot, if it has any
    axesHandle = get(figHandle,'CurrentAxes');
    if isempty(axesHandle)
        axesHandle = axes(figHandle);
    end

    % Check to see if hold is already on. If it is not, set a flag to turn it
    % off after this function is over so it doesn't affect future plotting
    flag_shut_hold_off = ~ishold(axesHandle);
    hold(axesHandle,'on');

    Npaths = numel(cellArrayOfPaths);
    h = zeros(Npaths,1);
    for ith_path = 1:Npaths
        thisPath = cellArrayOfPaths{ith_path};
        stations = fcn_Path_calcPathStation(thisPath,-1);
        yawAngles = fcn_Path_calcYawFromPathSegments(thisPath(:,1:2),-1);

        % The markers make a path with only one segment visible: it has only
        % one yaw angle, so there is no line to draw
        h(ith_path) = plot(axesHandle, stations(1:end-1,1), yawAngles*180/pi, '-o');
    end

    % Shut the hold off?
    if flag_shut_hold_off
        hold(axesHandle,'off');
    end

    % Add labels
    title(axesHandle,'Station vs Yaw');
    xlabel(axesHandle,'Station [m]');
    ylabel(axesHandle,'Yaw [degree]');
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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% (none)
