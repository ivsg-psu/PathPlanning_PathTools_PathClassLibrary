function [pathLeft, pathRight] = fcn_Path_calculatePathOffsets(path, sigma, options)
% fcn_Path_calculatePathOffsets
% Finds the left and right edges of the band around a path that is a given
% number of standard deviations wide to each side. The standard deviation
% can be different at each point of the path. (For the same distance
% everywhere, fcn_Path_fillOffsetPathsAboutPath does the same.)
%
% This is the function fcn_calculatePathOffsets of an earlier student
% thesis, which keeps its name. It is now a short function around
% fcn_Path_findOrthogonalPathVectorsAtStations.
%
% FORMAT:
%
%       [pathLeft, pathRight] = fcn_Path_calculatePathOffsets(path, sigma, ...
%           (SigmaMultiple=sigmaMultiple), ...
%           (FlagRoundingType=flagRoundingType), (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      inputs, in any order. Any option not given takes its default.
%
% INPUTS:
%
%      path: an N x 2 list of [X Y] points, or N x 3 list of [X Y Z]
%      points, with N>=2.
%
%      sigma: the standard deviation of the sideways position, in meters:
%      an N x 1 column, one for each point of the path, or one number for
%      the whole path.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      SigmaMultiple: how many standard deviations wide the band is, to
%      each side. Default is 1.
%
%      FlagRoundingType: which way is sideways at a corner of the path, 1,
%      2, 3 or 4, as in fcn_Path_findOrthogonalPathVectorsAtStations.
%      Default is 3, the average of the two segments. With 4, the edges
%      come together at the start and end of the path.
%
%      FigNum: a figure number to plot the results in. Default is [] (no
%      figure). If set to -1, skips any input checking or debugging.
%
% OUTPUTS:
%
%      pathLeft: an N x 2 list of [X Y] points, the edge to the left of the
%      direction of travel
%
%      pathRight: the same, for the edge to the right
%
%      If the path is 3D, both edges are N x 3, [X Y Z]. The band is level:
%      its width is measured as seen from above, and each edge point has the
%      height of its point of the path.
%
% DEPENDENCIES:
%
%      fcn_Path_calcPathStation
%      fcn_Path_findOrthogonalPathVectorsAtStations
%
% EXAMPLES:
%
%       % A band that widens from 1 to 3 meters along a straight path
%       [pathLeft, pathRight] = fcn_Path_calculatePathOffsets([0 0; 10 0; 20 0], [1; 2; 3], FigNum=1);
%
%       See the script:
%       script_test_fcn_Path_calculatePathOffsets for a full test suite.
%
% This function was written on 2026_12_26 by S. Brennan (drafted with
% Claude), after a function of the same name from an earlier student thesis
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Brought into the library from OLD_CODE_TO_ADD, for plain paths. Every
%   % point of the path now has its edge points: the old code left some out
%
% 2026_12_27 - S. Brennan (drafted with Claude)
% - 3D paths now give 3D edges; the heights were left out before

% TO-DO:
%
% (none)


% Declare the inputs. This block only names the inputs and sets the
% option defaults: it has no class, size, or validator checks, so it
% adds little time to each call. The real input checks are in the
% gated section below, which can be skipped with FigNum=-1 or with
% the MATLABFLAG_PATH_FLAG_CHECK_INPUTS environment variable.
arguments
    path
    sigma
    options.SigmaMultiple = 1       % Standard deviations to each side
    options.FlagRoundingType = 3    % Which way is sideways at a corner
    options.FigNum = []             % Figure to plot in; [] for none, -1 for fast mode
end

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the FigNum option is given
% a value of -1, which is not a valid figure number.
flag_max_speed = 0; % The default. This runs code with all error checking
if isequal(options.FigNum,-1)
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
if 0==flag_max_speed
    if flag_check_inputs
        if ~isnumeric(path) || ~any(size(path,2)==[2 3]) || size(path,1)<2 || any(isnan(path),'all')
            error('Path:calculatePathOffsets:badPath','The path input must be an N x 2 or N x 3 list of points, with N at least 2 and no NaN values.');
        end
        if ~isnumeric(sigma) || ~(isscalar(sigma) || isequal(size(sigma),[size(path,1) 1])) || ~all(sigma>=0)
            error('Path:calculatePathOffsets:badSigma','The sigma input must be one number, or a column with one number for each point of the path, 0 or more.');
        end
        if ~isnumeric(options.SigmaMultiple) || ~isscalar(options.SigmaMultiple) || ~(options.SigmaMultiple>=0)
            error('Path:calculatePathOffsets:badOption','The SigmaMultiple option must be one number, 0 or more.');
        end
        if ~isscalar(options.FlagRoundingType) || ~any(options.FlagRoundingType==1:4)
            error('Path:calculatePathOffsets:badOption','The FlagRoundingType option must be 1, 2, 3 or 4.');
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

pathXY = path(:,1:2);

% Find the sideways direction, 1 meter to the left, at each point
stations = fcn_Path_calcPathStation(pathXY,-1);
[vectorStarts, vectorEnds] = ...
    fcn_Path_findOrthogonalPathVectorsAtStations(stations, pathXY, options.FlagRoundingType, -1);
vectorsLeft = vectorEnds - vectorStarts;

% Move each point sideways, by its own distance
distances = options.SigmaMultiple*sigma;
pathLeft  = pathXY + vectorsLeft.*distances;
pathRight = pathXY - vectorsLeft.*distances;

% For a 3D path, each edge point has the height of its point of the path. (For
% a 2D path, path(:,3:end) has no columns, so nothing is added.)
pathLeft  = [pathLeft  path(:,3:end)];
pathRight = [pathRight path(:,3:end)];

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
flag_do_plots = ~isempty(options.FigNum) && ~isequal(options.FigNum,-1);
if flag_do_plots
    figHandle = figure(options.FigNum);
    clf(figHandle);
    axesHandle = axes(figHandle);
    hold(axesHandle,'on');
    grid(axesHandle,'on');
    axis(axesHandle,'equal');
    plot(axesHandle, pathXY(:,1), pathXY(:,2), '.-', 'Color',[0 0.45 0.74], 'LineWidth',3, 'MarkerSize',18, 'DisplayName','Path');
    plot(axesHandle, pathLeft(:,1), pathLeft(:,2), '.-', 'Color',[0.47 0.67 0.19], 'LineWidth',1.5, 'MarkerSize',10, 'DisplayName','Left edge');
    plot(axesHandle, pathRight(:,1), pathRight(:,2), '.-', 'Color',[0.85 0.33 0.1], 'LineWidth',1.5, 'MarkerSize',10, 'DisplayName','Right edge');
    xlabel(axesHandle,'X [m]');
    ylabel(axesHandle,'Y [m]');
    title(axesHandle, sprintf('Band of %.4g standard deviations to each side', options.SigmaMultiple));
    legend(axesHandle,'Location','southoutside','NumColumns',3);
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
