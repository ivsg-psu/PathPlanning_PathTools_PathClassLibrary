function [PVIPs, forkNumbers, sigmaMultiples, branchingPoints] = fcn_Path_obtainPVIPs(path_1, sigma_1, path_2, sigma_2, options)
% fcn_Path_obtainPVIPs
% Finds the Path Variance Intersection Points (PVIPs) of two paths that
% split apart. Each path is the average of many drives, and has a band
% around it that shows how much the drives vary. Where the paths run
% together, the bands overlap. A PVIP is where the overlap ends: where the
% edges of the bands that face each other cross. Wider bands (more standard
% deviations) stop overlapping later, so each width gives its own PVIP.
%
% This is the function fcn_obtainPVIPs of an earlier student thesis, which
% keeps its name. fcn_Path_calculateDecisionPoint uses it.
%
% FORMAT:
%
%       [PVIPs, forkNumbers, sigmaMultiples, branchingPoints] = ...
%           fcn_Path_obtainPVIPs(path_1, sigma_1, path_2, sigma_2, ...
%           (SigmaMultiples=sigmaMultiples), (GapLimit=gapLimit), ...
%           (SearchDistance=searchDistance), (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      inputs, in any order. Any option not given takes its default.
%
% INPUTS:
%
%      path_1: an N x 2 list of [X Y] points, or N x 3 list of [X Y Z]
%      points, with N>=2. The bands and their crossings are found as seen
%      from above, whatever the heights.
%
%      sigma_1: the standard deviation of the drives' sideways position
%      about path_1, in meters: an N x 1 column, one for each point, or one
%      number for the whole path
%
%      path_2, sigma_2: the same, for the other path. It may have a
%      different number of points. The order of the two paths does not
%      matter much: see fcn_Path_branchingPointOfPaths.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      SigmaMultiples: the widths of the bands to use, in standard
%      deviations to each side. Default is 0.5, 1, 1.5, ... 5.
%
%      GapLimit: the gap at which the paths count as split, in meters. See
%      fcn_Path_branchingPointOfPaths. Default is 1.5.
%
%      SearchDistance: how far along the paths to look for PVIPs, before
%      and after each branching point, in meters. Default is 100. (The
%      thesis used 30, which misses PVIPs where paths split gently.) On a
%      3D path, this is measured along the slope, as stations are.
%
%      FigNum: a figure number to plot the results in. Default is [] (no
%      figure). If set to -1, skips any input checking or debugging.
%
% OUTPUTS:
%
%      PVIPs: an M x 2 list of [X Y] points, at most one for each width at
%      each fork. Empty (0 x 2) if there are none.
%      If both paths are 3D, the list is M x 3, [X Y Z]. A PVIP lies between
%      the two paths, so Z is the mean of their heights, each at the place
%      closest to the PVIP as seen from above. If only one path is 3D, the
%      list is M x 2.
%
%      forkNumbers: an M x 1 column, the fork that each PVIP belongs to: a
%      row number of branchingPoints
%
%      sigmaMultiples: an M x 1 column, the width that gives each PVIP, in
%      standard deviations
%
%      branchingPoints: a K x 2 list of [X Y] points, or K x 3 if both paths
%      are 3D, from fcn_Path_branchingPointOfPaths
%
% DEPENDENCIES:
%
%      fcn_Path_branchingPointOfPaths
%      fcn_Path_calcPathStation
%      fcn_Path_calculatePathOffsets
%      fcn_Path_findIntersectionsBetweenPaths
%      fcn_Path_snapPointToPathViaVectors
%
% EXAMPLES:
%
%       % Path 2 leaves path 1 on an arc, after 100 meters
%       X = (0:200)';
%       path_1 = [X 0*X];
%       path_2 = [X max(X-100,0).^2/400];
%       PVIPs = fcn_Path_obtainPVIPs(path_1, 0.5, path_2, 0.5, FigNum=1);
%
%       See the script:
%       script_test_fcn_Path_obtainPVIPs for a full test suite.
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
%   % * Works for forks to either side, and in any direction of travel
%   % * Finds the forks by itself: the number of forks is no longer an input
%   % * Needs no toolboxes (was: Mapping, and Statistics)
%
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Two 3D paths now give 3D points; the heights were left out before
% - SearchDistance is now measured along the slope of 3D paths, as stations are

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
if 0==flag_max_speed
    if flag_check_inputs
        bothPaths = {path_1, path_2};
        bothSigmas = {sigma_1, sigma_2};
        for ith_path = 1:2
            thisPath = bothPaths{ith_path};
            thisSigma = bothSigmas{ith_path};
            if ~isnumeric(thisPath) || ~any(size(thisPath,2)==[2 3]) || size(thisPath,1)<2 || any(isnan(thisPath),'all')
                error('Path:obtainPVIPs:badPath','The path_%.0f input must be an N x 2 or N x 3 list of points, with N at least 2 and no NaN values.', ith_path);
            end
            if ~isnumeric(thisSigma) || ~(isscalar(thisSigma) || isequal(size(thisSigma),[size(thisPath,1) 1])) || ~all(thisSigma>=0)
                error('Path:obtainPVIPs:badSigma','The sigma_%.0f input must be one number, or a column with one number for each point of path_%.0f, 0 or more.', ith_path, ith_path);
            end
        end
        if ~isnumeric(options.SigmaMultiples) || ~isvector(options.SigmaMultiples) || ~all(options.SigmaMultiples>0)
            error('Path:obtainPVIPs:badOption','The SigmaMultiples option must be a list of numbers larger than 0.');
        end
        if ~isnumeric(options.GapLimit) || ~isscalar(options.GapLimit) || ~(options.GapLimit>0)
            error('Path:obtainPVIPs:badOption','The GapLimit option must be one number larger than 0, in meters.');
        end
        if ~isnumeric(options.SearchDistance) || ~isscalar(options.SearchDistance) || ~(options.SearchDistance>0)
            error('Path:obtainPVIPs:badOption','The SearchDistance option must be one number larger than 0, in meters.');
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

path1XY = path_1(:,1:2);
path2XY = path_2(:,1:2);

% Where do the paths split?
[branchingPoints, branchStations1, branchStations2, sides] = ...
    fcn_Path_branchingPointOfPaths(path_1, path_2, GapLimit=options.GapLimit, FigNum=-1);
numForks = size(branchingPoints,1);

% Use only the parts of the paths near each fork. Stations of 3D paths are
% along the slope, here and in fcn_Path_branchingPointOfPaths.
stations1 = fcn_Path_calcPathStation(path_1,-1);
stations2 = fcn_Path_calcPathStation(path_2,-1);

PVIPs = zeros(0,2);
forkNumbers = zeros(0,1);
sigmaMultiples = zeros(0,1);
allMultiples = options.SigmaMultiples(:);
for ith_multiple = 1:length(allMultiples)
    thisMultiple = allMultiples(ith_multiple);
    [left1, right1] = fcn_Path_calculatePathOffsets(path1XY, sigma_1, SigmaMultiple=thisMultiple, FigNum=-1);
    [left2, right2] = fcn_Path_calculatePathOffsets(path2XY, sigma_2, SigmaMultiple=thisMultiple, FigNum=-1);

    for ith_fork = 1:numForks
        % The edges that face each other: path 1's edge on the side of path
        % 2, and path 2's edge on the side of path 1
        edge1 = fcn_INTERNAL_pickSide(left1, right1, sides(ith_fork,1));
        edge2 = fcn_INTERNAL_pickSide(left2, right2, sides(ith_fork,2));
        edge1 = edge1(abs(stations1 - branchStations1(ith_fork))<=options.SearchDistance,:);
        edge2 = edge2(abs(stations2 - branchStations2(ith_fork))<=options.SearchDistance,:);
        if size(edge1,1)<2 || size(edge2,1)<2
            continue
        end

        crossings = fcn_Path_findIntersectionsBetweenPaths(edge1, edge2, -1);
        if isempty(crossings) || any(isnan(crossings),'all')
            continue
        end

        % Keep the crossing closest to this fork, unless it is closer to
        % another fork
        distancesToForks = hypot(crossings(:,1) - branchingPoints(:,1)', crossings(:,2) - branchingPoints(:,2)');
        [~, closestCrossing] = min(distancesToForks(:,ith_fork));
        if distancesToForks(closestCrossing,ith_fork) > min(distancesToForks(closestCrossing,:))
            continue
        end
        PVIPs(end+1,:) = crossings(closestCrossing,:); %#ok<AGROW>
        forkNumbers(end+1,1) = ith_fork; %#ok<AGROW>
        sigmaMultiples(end+1,1) = thisMultiple; %#ok<AGROW>
    end
end

% List the PVIPs fork by fork
[~, newOrder] = sortrows([forkNumbers sigmaMultiples]);
PVIPs = PVIPs(newOrder,:);
forkNumbers = forkNumbers(newOrder,:);
sigmaMultiples = sigmaMultiples(newOrder,:);

% If both paths are 3D, add the heights: the mean of the two paths
if size(path_1,2)==3 && size(path_2,2)==3 && ~isempty(PVIPs)
    heights1 = fcn_INTERNAL_heightAtClosestPlace(PVIPs, path_1);
    heights2 = fcn_INTERNAL_heightAtClosestPlace(PVIPs, path_2);
    PVIPs = [PVIPs (heights1 + heights2)/2];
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
    color1 = [0 0.45 0.74];
    color2 = [0.85 0.33 0.1];
    plot(axesHandle, path1XY(:,1), path1XY(:,2), '-', 'Color',color1, 'LineWidth',4, 'DisplayName','Path 1');
    plot(axesHandle, path2XY(:,1), path2XY(:,2), '-', 'Color',color2, 'LineWidth',2, 'DisplayName','Path 2');

    % Show the edges of the bands that were used, only near the forks
    usedMultiples = unique(sigmaMultiples)';
    for thisMultiple = usedMultiples
        [left1, right1] = fcn_Path_calculatePathOffsets(path1XY, sigma_1, SigmaMultiple=thisMultiple, FigNum=-1);
        [left2, right2] = fcn_Path_calculatePathOffsets(path2XY, sigma_2, SigmaMultiple=thisMultiple, FigNum=-1);
        for ith_fork = unique(forkNumbers)'
            edge1 = fcn_INTERNAL_pickSide(left1, right1, sides(ith_fork,1));
            edge2 = fcn_INTERNAL_pickSide(left2, right2, sides(ith_fork,2));
            edge1 = edge1(abs(stations1 - branchStations1(ith_fork))<=options.SearchDistance,:);
            edge2 = edge2(abs(stations2 - branchStations2(ith_fork))<=options.SearchDistance,:);
            plot(axesHandle, edge1(:,1), edge1(:,2), '-', 'Color',[color1 0.4], 'LineWidth',0.75, 'HandleVisibility','off');
            plot(axesHandle, edge2(:,1), edge2(:,2), '-', 'Color',[color2 0.4], 'LineWidth',0.75, 'HandleVisibility','off');
        end
    end
    plot(axesHandle, PVIPs(:,1), PVIPs(:,2), '.', 'Color',[0.6 0 0.6], 'MarkerSize',20, 'DisplayName','PVIPs');
    plot(axesHandle, branchingPoints(:,1), branchingPoints(:,2), 'ko', 'MarkerSize',10, 'LineWidth',2, 'DisplayName','Branching points');
    xlabel(axesHandle,'X [m]');
    ylabel(axesHandle,'Y [m]');
    title(axesHandle,'Path Variance Intersection Points (PVIPs)');
    legend(axesHandle,'Location','southoutside','NumColumns',2);
    if ~isempty(PVIPs)
        % Look closer: the PVIPs and branching points, with some space around
        shownPoints = [PVIPs(:,1:2); branchingPoints(:,1:2)];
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

%% fcn_INTERNAL_pickSide
function edgePath = fcn_INTERNAL_pickSide(leftEdge, rightEdge, side)
% The left edge for side = 1, the right edge for side = -1
if side>0
    edgePath = leftEdge;
else
    edgePath = rightEdge;
end
end % Ends fcn_INTERNAL_pickSide

%% fcn_INTERNAL_heightAtClosestPlace
function heights = fcn_INTERNAL_heightAtClosestPlace(pointsXY, path3D)
% The height of a 3D path at the place closest to each point, as seen from
% above. Points before the start or after the end get the height of that end.
[~, ~, firstRows, secondRows, fractions] = ...
    fcn_Path_snapPointToPathViaVectors(pointsXY, path3D(:,1:2), 1, -1);
heights = path3D(firstRows,3) + fractions.*(path3D(secondRows,3) - path3D(firstRows,3));
end % Ends fcn_INTERNAL_heightAtClosestPlace
