function [branchingPoints, stationsOnPath1, stationsOnPath2, sides] = fcn_Path_branchingPointOfPaths(path_1, path_2, options)
% fcn_Path_branchingPointOfPaths
% Finds the places where two paths that run together split apart, such as
% two routes that share a road up to an intersection. Following path_1, a
% branching point is where the gap to path_2 grows past a limit (1.5 meters
% by default) and the two paths then really separate.
%
% This is the function fcn_branchingPointOfPaths of an earlier student
% thesis, which keeps its name. The method is as follows:
%  1. At each point of path_1, find the distance to the closest place on
%  path_2.
%  2. Find where this gap grows from below the limit to above it. The exact
%  place is found by interpolating between the points of path_1.
%  3. Keep it only if the gap then reaches twice the limit before the paths
%  come back together. So two paths whose gap wavers about the limit do not
%  split again and again.
%
% The thesis function checked only every 10th point, so its branching
% points come up to 10 points later than these.
%
% FORMAT:
%
%       [branchingPoints, stationsOnPath1, stationsOnPath2, sides] = ...
%           fcn_Path_branchingPointOfPaths(path_1, path_2, ...
%           (GapLimit=gapLimit), (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      inputs, in any order. Any option not given takes its default.
%
% INPUTS:
%
%      path_1: an N x 2 list of [X Y] points, or N x 3 list of [X Y Z]
%      points, with N>=2. The gap between the paths is measured as seen from
%      above, whatever their heights. The points should be closer together
%      than the length of the shortest split to be found.
%
%      path_2: the same, for the other path. It may have a different number
%      of points, and may run in either direction.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      GapLimit: the gap at which the paths count as split, in meters.
%      Default is 1.5.
%
%      FigNum: a figure number to plot the results in. Default is [] (no
%      figure). If set to -1, skips any input checking or debugging.
%
% OUTPUTS:
%
%      branchingPoints: a K x 2 list of [X Y] points, one for each split in
%      the order of path_1, halfway between the two paths. Empty (0 x 2) if
%      the paths never split. Paths that only cross each other also count:
%      they are together at the crossing, and split after it.
%      If both paths are 3D, the list is K x 3, [X Y Z], where Z is the
%      height of path_1 at the station given in stationsOnPath1. If only one
%      path is 3D, it is K x 2.
%
%      stationsOnPath1, stationsOnPath2: K x 1 columns, the station of each
%      branching point along each path. Stations of a 3D path are measured
%      along its slope.
%
%      sides: a K x 2 list. The first column is 1 where path_2 leaves to
%      the left of path_1, and -1 where it leaves to the right. The second
%      column is the side of path_2 on which path_1 lies, in the same way.
%
% DEPENDENCIES:
%
%      fcn_Path_calcPathStation
%      fcn_Path_findOrthogonalPathVectorsAtStations
%      fcn_Path_newPathByStationResampling
%      fcn_Path_snapPointToPathViaVectors
%
% EXAMPLES:
%
%       % A path goes straight on, and another leaves it to the left
%       path_1 = [0 0; 10 0; 20 0; 30 0; 40 0];
%       path_2 = [0 0; 10 0; 20 0; 30 4; 40 12];
%       branchingPoints = fcn_Path_branchingPointOfPaths(path_1, path_2, FigNum=1);
%
%       See the script:
%       script_test_fcn_Path_branchingPointOfPaths for a full test suite.
%
% This function was written on 2026_12_26 by S. Brennan (drafted with
% Claude), after a function of the same name from an earlier student thesis
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Brought into the library from OLD_CODE_TO_ADD, for plain paths. The
%   % point is now exactly where the gap reaches the limit (Sean, Q017), and
%   % the limit can be chosen
%
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Two 3D paths now give 3D branching points; the heights were left out before
% - Stations of 3D paths are now measured along the slope, as in the rest of
%   % the library (were: as seen from above)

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
    path_2
    options.GapLimit = 1.5     % Gap at which the paths count as split, meters
    options.FigNum = []        % Figure to plot in; [] for none, -1 for fast mode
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
        for ith_path = 1:2
            thisPath = bothPaths{ith_path};
            if ~isnumeric(thisPath) || ~any(size(thisPath,2)==[2 3]) || size(thisPath,1)<2 || any(isnan(thisPath),'all')
                error('Path:branchingPointOfPaths:badPath','The path_%.0f input must be an N x 2 or N x 3 list of points, with N at least 2 and no NaN values.', ith_path);
            end
        end
        if ~isnumeric(options.GapLimit) || ~isscalar(options.GapLimit) || ~(options.GapLimit>0)
            error('Path:branchingPointOfPaths:badOption','The GapLimit option must be one number larger than 0, in meters.');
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
gapLimit = options.GapLimit;

% How far is each point of path 1 from path 2?
stations1 = fcn_Path_calcPathStation(path1XY,-1);
stations2 = fcn_Path_calcPathStation(path2XY,-1);
[closestPoints, closestStations, ~, ~, ~, distancesReal, distancesImaginary] = ...
    fcn_Path_snapPointToPathViaVectors(path1XY, path2XY, 1, -1);
gaps = hypot(distancesReal, distancesImaginary);

% Points of path 1 before the start or after the end of path 2 are not
% beside it: a gap there does not mean that the paths split
smallDistance = 1E-6; % meters
flagsBeside = closestStations>=-smallDistance & closestStations<=stations2(end)+smallDistance;

% Follow path 1, and keep each place where the gap grows past the limit and
% then reaches twice the limit
splitIndices = zeros(0,1); % index of the first point past the limit
candidateIndex = 0;        % 0: no split has started
for ith_point = 2:length(gaps)
    if ~flagsBeside(ith_point) || gaps(ith_point)<=gapLimit
        candidateIndex = 0;
    elseif flagsBeside(ith_point-1) && gaps(ith_point-1)<=gapLimit
        candidateIndex = ith_point;
    end
    if candidateIndex>0 && gaps(ith_point)>=2*gapLimit
        splitIndices(end+1,1) = candidateIndex; %#ok<AGROW>
        candidateIndex = 0;
    end
end

branchingPoints = zeros(0,2);
stationsOnPath1 = zeros(0,1);
stationsOnPath2 = zeros(0,1);
sides = zeros(0,2);
if ~isempty(splitIndices)
    % Interpolate to the place on path 1 where the gap equals the limit
    fractions = (gapLimit - gaps(splitIndices-1))./(gaps(splitIndices) - gaps(splitIndices-1));
    stationsOnPath1 = stations1(splitIndices-1) + fractions.*(stations1(splitIndices) - stations1(splitIndices-1));
    pointsOnPath1 = fcn_Path_newPathByStationResampling(path1XY, stationsOnPath1, -1);

    % The branching point is halfway to path 2
    [pointsOnPath2, stationsOnPath2, firstRows, secondRows, fractionsOnPath2] = ...
        fcn_Path_snapPointToPathViaVectors(pointsOnPath1, path2XY, 1, -1);
    branchingPoints = (pointsOnPath1 + pointsOnPath2)/2;

    % For 3D paths, change the stations from "as seen from above" to "along
    % the slope". The fraction along a segment is the same in both.
    if size(path_1,2)==3
        slopeStations1 = fcn_Path_calcPathStation(path_1,-1);
        stationsOnPath1 = slopeStations1(splitIndices-1) + fractions.*(slopeStations1(splitIndices) - slopeStations1(splitIndices-1));
    end
    if size(path_2,2)==3
        slopeStations2 = fcn_Path_calcPathStation(path_2,-1);
        stationsOnPath2 = slopeStations2(firstRows) + fractionsOnPath2.*(slopeStations2(secondRows) - slopeStations2(firstRows));
    end

    % If both paths are 3D, add the height of path 1 at this place
    if size(path_1,2)==3 && size(path_2,2)==3
        heights = path_1(splitIndices-1,3) + fractions.*(path_1(splitIndices,3) - path_1(splitIndices-1,3));
        branchingPoints = [branchingPoints heights];
    end

    % On which side of path 1 is path 2, and the other way round? This is
    % found from the first point past the limit.
    [vectorStarts, vectorEnds] = fcn_Path_findOrthogonalPathVectorsAtStations(stations1(splitIndices), path1XY, 3, -1);
    towardPath2 = closestPoints(splitIndices,:) - path1XY(splitIndices,:);
    sides = ones(length(splitIndices),2);
    sides(sum(towardPath2.*(vectorEnds - vectorStarts),2)<0, 1) = -1;
    sides(distancesReal(splitIndices)<0, 2) = -1;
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
    plot(axesHandle, path1XY(:,1), path1XY(:,2), '-', 'Color',[0 0.45 0.74], 'LineWidth',4, 'DisplayName','Path 1');
    plot(axesHandle, path2XY(:,1), path2XY(:,2), '-', 'Color',[0.85 0.33 0.1], 'LineWidth',2, 'DisplayName','Path 2');
    plot(axesHandle, branchingPoints(:,1), branchingPoints(:,2), 'ko', 'MarkerSize',10, 'LineWidth',2, 'DisplayName','Branching points');
    xlabel(axesHandle,'X [m]');
    ylabel(axesHandle,'Y [m]');
    title(axesHandle, sprintf('%.0f branching point(s), at a gap of %.4g m', size(branchingPoints,1), gapLimit));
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
