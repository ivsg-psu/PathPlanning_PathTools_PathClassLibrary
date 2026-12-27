function [decisionPoints, metersPerSigma, branchingPoints] = fcn_Path_calculateDecisionPoint(path_1, sigma_1, path_2, sigma_2, options)
% fcn_Path_calculateDecisionPoint
% Finds where a driver must have decided between two routes that share a road
% and then split. Each route is given as the average path of many drives,
% with the standard deviation of the drives about it. The decision point is
% usually before the place where the routes are visibly apart.
%
% This is the function fcn_calculateDecisionPoint of an earlier student
% thesis, which keeps its name. The method is as follows:
%  1. Find the Path Variance Intersection Points (PVIPs): where the bands
%  around the two paths stop overlapping, for bands of 0.5 to 5 standard
%  deviations. See fcn_Path_obtainPVIPs.
%  2. Wider bands stop overlapping later. Fit a straight line to how the
%  PVIPs move as the bands get wider.
%  3. Follow that line back to bands of no width at all. That place is the
%  decision point.
%
% FORMAT:
%
%       [decisionPoints, metersPerSigma, branchingPoints] = ...
%           fcn_Path_calculateDecisionPoint(path_1, sigma_1, path_2, sigma_2, ...
%           (SigmaMultiples=sigmaMultiples), (GapLimit=gapLimit), ...
%           (SearchDistance=searchDistance), (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      inputs, in any order. Any option not given takes its default.
%
% INPUTS:
%
%      path_1: an N x 2 list of [X Y] points, or N x 3 list of [X Y Z]
%      points, with N>=2. The decision point is found as seen from above,
%      whatever the heights.
%
%      sigma_1: the standard deviation of the drives' sideways position
%      about path_1, in meters: an N x 1 column, one for each point, or one
%      number for the whole path
%
%      path_2, sigma_2: the same, for the other route. It may have a
%      different number of points.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      SigmaMultiples, GapLimit, SearchDistance: see fcn_Path_obtainPVIPs.
%      Defaults are 0.5, 1, ... 5 standard deviations, 1.5 meters, and 100
%      meters.
%
%      FigNum: a figure number to plot the results in. Default is [] (no
%      figure). If set to -1, skips any input checking or debugging.
%
% OUTPUTS:
%
%      decisionPoints: a K x 2 list of [X Y] points, one for each fork, in
%      the order of path_1. A row is NaN if its fork has PVIPs for fewer
%      than two band widths. Empty (0 x 2) if the routes never split.
%      If both paths are 3D, the list is K x 3, [X Y Z], where Z is the mean
%      of the heights of the two paths, each at the place closest to the
%      decision point as seen from above. If only one path is 3D, the list
%      is K x 2.
%
%      metersPerSigma: a K x 1 column: how far the place where the bands
%      stop overlapping moves for each standard deviation, in meters. It
%      tells how sharply the decision point is defined: small for a sharp
%      turn, large for a gentle split. The plot shows it as a circle. It is
%      measured as seen from above.
%
%      branchingPoints: a K x 2 list of [X Y] points, or K x 3 if both paths
%      are 3D, where the gap between the routes reaches GapLimit (see
%      fcn_Path_branchingPointOfPaths)
%
% DEPENDENCIES:
%
%      fcn_Path_calculatePathOffsets (for plotting)
%      fcn_Path_obtainPVIPs
%      fcn_Path_snapPointToPathViaVectors (for 3D paths)
%
% EXAMPLES:
%
%       % Path 2 leaves path 1 on an arc, after 100 meters
%       X = (0:200)';
%       path_1 = [X 0*X];
%       path_2 = [X max(X-100,0).^2/400];
%       decisionPoints = fcn_Path_calculateDecisionPoint(path_1, 0.5, path_2, 0.5, FigNum=1);
%
%       See the script:
%       script_test_fcn_Path_calculateDecisionPoint for a full test suite.
%
% This function was written on 2026_12_26 by S. Brennan (drafted with
% Claude), after a function of the same name from an earlier student thesis
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Brought into the library from OLD_CODE_TO_ADD, for plain paths
%   % * No longer measures from a fixed place at X = 1053 meters, so it works
%   %   % anywhere and in any direction
%   % * Finds the forks by itself: the number of forks is no longer an input
%   % * Plots only when asked. The circle has the radius metersPerSigma, as
%   %   % the thesis circle for 1 standard deviation
%
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Two 3D paths now give 3D points; the heights were left out before

% TO-DO:
%
% (none)


% Declare the inputs. This block only names the inputs and sets the
% option defaults: it has no class, size, or validator checks, so it
% adds little time to each call. The real input checks are in the
% gated section below, which can be skipped with FigNum=-1 or with
% the MATLABFLAG_PATH_FLAG_CHECK_INPUTS environment variable.
arguments
    path_1
    sigma_1
    path_2
    sigma_2
    options.SigmaMultiples = (0.5:0.5:5)'   % Widths of the bands, in standard deviations
    options.GapLimit = 1.5                  % Gap at which the paths count as split, meters
    options.SearchDistance = 100            % How far from each fork to look, meters
    options.FigNum = []                     % Figure to plot in; [] for none, -1 for fast mode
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
% The inputs are checked in fcn_Path_obtainPVIPs, which takes all of them
if flag_check_inputs
    figNumForPVIPs = []; % check the inputs
else
    figNumForPVIPs = -1; % skip the checks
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

[PVIPs, forkNumbers, sigmaMultiples, branchingPoints] = fcn_Path_obtainPVIPs(...
    path_1, sigma_1, path_2, sigma_2, SigmaMultiples=options.SigmaMultiples, ...
    GapLimit=options.GapLimit, SearchDistance=options.SearchDistance, FigNum=figNumForPVIPs);
numForks = size(branchingPoints,1);

decisionPoints = nan(numForks,2);
metersPerSigma = nan(numForks,1);
for ith_fork = 1:numForks
    flagsThisFork = forkNumbers==ith_fork;
    theseMultiples = sigmaMultiples(flagsThisFork);
    if length(unique(theseMultiples))<2
        continue % A line needs two different widths
    end
    % Fit PVIP = decisionPoint + sigmaMultiple * movement, for X and Y
    fitted = [ones(size(theseMultiples)) theseMultiples]\PVIPs(flagsThisFork,1:2);
    decisionPoints(ith_fork,:) = fitted(1,:);
    metersPerSigma(ith_fork,1) = norm(fitted(2,:));
end

% If both paths are 3D, add the heights: the mean of the two paths. Forks
% with no decision point have NaN in all columns.
if size(path_1,2)==3 && size(path_2,2)==3 && numForks>0
    heights = nan(numForks,1);
    flagsFound = ~isnan(decisionPoints(:,1));
    if any(flagsFound)
        heights1 = fcn_INTERNAL_heightAtClosestPlace(decisionPoints(flagsFound,:), path_1);
        heights2 = fcn_INTERNAL_heightAtClosestPlace(decisionPoints(flagsFound,:), path_2);
        heights(flagsFound) = (heights1 + heights2)/2;
    end
    decisionPoints = [decisionPoints heights];
end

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
    allPaths = {path_1(:,1:2), path_2(:,1:2)};
    allSigmas = {sigma_1, sigma_2};
    allColors = {[0 0.45 0.74], [0.85 0.33 0.1]};
    lineWidths = [4 2];
    for ith_path = 1:2
        [pathLeft, pathRight] = fcn_Path_calculatePathOffsets(allPaths{ith_path}, allSigmas{ith_path}, FigNum=-1);
        plot(axesHandle, allPaths{ith_path}(:,1), allPaths{ith_path}(:,2), '-', 'Color',allColors{ith_path}, 'LineWidth',lineWidths(ith_path), ...
            'DisplayName',sprintf('Path %.0f, with its band of 1 standard deviation',ith_path));
        plot(axesHandle, pathLeft(:,1), pathLeft(:,2), '-', 'Color',allColors{ith_path}, 'LineWidth',0.75, 'HandleVisibility','off');
        plot(axesHandle, pathRight(:,1), pathRight(:,2), '-', 'Color',allColors{ith_path}, 'LineWidth',0.75, 'HandleVisibility','off');
    end
    plot(axesHandle, PVIPs(:,1), PVIPs(:,2), '.', 'Color',[0.6 0 0.6], 'MarkerSize',18, 'DisplayName','PVIPs');
    plot(axesHandle, branchingPoints(:,1), branchingPoints(:,2), 'ko', 'MarkerSize',10, 'LineWidth',2, 'DisplayName','Branching points');
    plot(axesHandle, decisionPoints(:,1), decisionPoints(:,2), 'p', 'Color',[0 0 0], 'MarkerFaceColor',[1 0.85 0], 'MarkerSize',16, 'DisplayName','Decision points');
    angles = linspace(0,2*pi,100)';
    for ith_fork = 1:numForks
        circleXY = decisionPoints(ith_fork,1:2) + metersPerSigma(ith_fork)*[cos(angles) sin(angles)];
        plot(axesHandle, circleXY(:,1), circleXY(:,2), '-', 'Color',[0.5 0.5 0.5], 'LineWidth',1, 'HandleVisibility','off');
    end
    xlabel(axesHandle,'X [m]');
    ylabel(axesHandle,'Y [m]');
    title(axesHandle,'Decision points between two routes');
    legend(axesHandle,'Location','southoutside','NumColumns',2);
    if ~isempty(PVIPs)
        % Look closer: all the marked points, with some space around
        shownPoints = [PVIPs(:,1:2); branchingPoints(:,1:2); decisionPoints(~isnan(decisionPoints(:,1)),1:2)];
        margin = 0.25*max([max(shownPoints) - min(shownPoints), 20]);
        axis(axesHandle, [min(shownPoints(:,1))-margin, max(shownPoints(:,1))+margin, min(shownPoints(:,2))-margin, max(shownPoints(:,2))+margin]);
    end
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

%% fcn_INTERNAL_heightAtClosestPlace
function heights = fcn_INTERNAL_heightAtClosestPlace(pointsXY, path3D)
% The height of a 3D path at the place closest to each point, as seen from
% above. Points before the start or after the end get the height of that end.
% (fcn_Path_obtainPVIPs has the same helper.)
[~, ~, firstRows, secondRows, fractions] = ...
    fcn_Path_snapPointToPathViaVectors(pointsXY, path3D(:,1:2), 1, -1);
heights = path3D(firstRows,3) + fractions.*(path3D(secondRows,3) - path3D(firstRows,3));
end % Ends fcn_INTERNAL_heightAtClosestPlace
