function [closestXs, closestYs, closestDistances, closestZs] = ...
    fcn_Path_findOrthoScatterFromPathToPaths(...
    reference_station_points, reference_path, all_paths, ...
    flag_rounding_type, search_radius, figNum)
% fcn_Path_findOrthoScatterFromPathToPaths
% Given a reference path and a set of stations along that path, finds the
% locations on the nearby paths that are closest to the reference path at
% each station. Closest is defined via an orthogonal projection (or
% modifications of orthogonal projections) from the reference path outward,
% to both sides, toward the nearby paths. This function calls
% fcn_Path_findOrthogonalHitFromPathToPath once for each nearby path.
%
% This is the path version of
% fcn_Path_findOrthoScatterFromTraversalToTraversals. Its inputs are given by
% position, not by name, so that callers can move from that function by
% changing only the data.
%
% FORMAT:
%
%      [closestXs, closestYs, closestDistances, closestZs] = ...
%        fcn_Path_findOrthoScatterFromPathToPaths(...
%        reference_station_points, reference_path, all_paths,...
%        (flag_rounding_type), (search_radius), (figNum));
%
% INPUTS:
%
%      reference_station_points: an N x 1 vector, with N>=1, containing the
%      stations on the reference_path where the orthogonal projections should
%      take place. Stations outside the path are rounded to its first or last
%      station. The stations of a 3D path are measured along its slope.
%
%      reference_path: a list of [X Y] or [X Y Z] points, in sequence, with at
%      least 2 points: the path where the projections start.
%
%      all_paths: a cell array of M paths, each a list of [X Y] or [X Y Z]
%      points: the paths that the projections would hit.
%
%      (OPTIONAL INPUTS)
%      flag_rounding_type: a flag to indicate which type of projection is
%      used at the stations where two segments of the reference_path meet.
%      Except for option 4, the very first point always uses the following
%      segment, and the very last point always uses the prior one:
%
%          flag_rounding_type = 1;  % This is the default, and uses the
%          PRIOR segment, leading up to the station.
%
%          flag_rounding_type = 2;  % This uses the FOLLOWING segment, after
%          the station.
%
%          flag_rounding_type = 3;  % This averages the projections of the
%          PRIOR and the FOLLOWING segment.
%
%          flag_rounding_type = 4;  % This calculates the projections at the
%          midpoint of each segment, and interpolates between them at each
%          station. Note that this can generate non-orthogonal results. At
%          the very first and last points, the projections are along the
%          segments, not orthogonal.
%
%      search_radius: how far to each side to look, in meters. The default is
%      3 times the length of the reference_path.
%
%      figNum: a figure number to plot the results in, as seen from above. The
%      plot is added to what the figure already shows. Default is [] (no
%      figure). If set to -1, skips any input checking or debugging, and makes
%      no figure.
%
% OUTPUTS:
%
%      closestXs: an N x M matrix containing the X location of the nearest
%      points, one row for each of the N stations and one column for each of
%      the M paths. It is NaN where the projection does not hit the path.
%
%      closestYs: the same, for the Y location
%
%      closestDistances: the same, for the distance from the reference_path,
%      as seen from above (also for 3D paths). It is positive to the left of
%      the direction of travel, and negative to the right.
%
%      closestZs: the same, for the Z location: the height of the nearby path
%      at the nearest point. It is empty, [], unless all the paths in
%      all_paths are 3D. The reference_path can be 2D or 3D.
%
% DEPENDENCIES:
%
%      fcn_Path_calcPathStation
%      fcn_Path_findOrthogonalHitFromPathToPath
%      fcn_Path_findOrthogonalPathVectorsAtStations
%
% EXAMPLES:
%
%       % One path 2 meters to the left, and one 1 meter to the right
%       [closestXs, closestYs, closestDistances] = ...
%           fcn_Path_findOrthoScatterFromPathToPaths([3; 7], [0 0; 10 0], ...
%           {[0 2; 10 2], [0 -1; 10 -1]}, [], [], 1);
%
%       See the script:
%       script_test_fcn_Path_findOrthoScatterFromPathToPaths for a full test
%       suite.
%
% This function was written on 2026_12_27 by S. Brennan (drafted with
% Claude), after fcn_Path_findOrthoScatterFromTraversalToTraversals
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Wrote the code, using fcn_Path_findOrthoScatterFromTraversalToTraversals
%   % as template, for plain paths instead of traversals
% - Added the output closestZs, for 3D paths

% TO-DO:
%
% (none)


% Declare the inputs. This block only names the inputs and sets the
% defaults: it has no class, size, or validator checks, so it adds little
% time to each call. The real input checks are in the gated section below,
% which can be skipped with figNum = -1 or with the
% MATLABFLAG_PATH_FLAG_CHECK_INPUTS environment variable.
arguments
    reference_station_points
    reference_path
    all_paths
    flag_rounding_type = []  % Which projection at a corner; [] for the default, 1
    search_radius = []       % How far to look; [] for 3 times the path's length
    figNum = []              % Figure to plot in; [] for none, -1 for fast mode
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
if 0==flag_max_speed
    if flag_check_inputs
        if ~isnumeric(reference_station_points) || ~iscolumn(reference_station_points) || isempty(reference_station_points)
            error('Path:findOrthoScatterFromPathToPaths:badStations','The reference_station_points input must be a column of numbers, with at least one station.');
        end
        if ~fcn_INTERNAL_isPath(reference_path)
            error('Path:findOrthoScatterFromPathToPaths:badPath','The reference_path input must be an N x 2 or N x 3 list of points, with N at least 2.');
        end
        if ~iscell(all_paths)
            error('Path:findOrthoScatterFromPathToPaths:notCell','The all_paths input must be a cell array of paths. For one path, use {path}.');
        end
        for ith_path = 1:numel(all_paths)
            if ~fcn_INTERNAL_isPath(all_paths{ith_path})
                error('Path:findOrthoScatterFromPathToPaths:badPath','Each path in all_paths must be an N x 2 or N x 3 list of points, with N at least 2. Path %.0f is not.',ith_path);
            end
        end
    end
end

% Does the user want to give a rounding type?
if isempty(flag_rounding_type)
    flag_rounding_type = 1;
end

% Define search radius?
reference_path_Station = fcn_Path_calcPathStation(reference_path,-1);
if isempty(search_radius)
    search_radius = reference_path_Station(end,1)*3;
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

Nstations = length(reference_station_points(:,1));
Npaths    = numel(all_paths);

% Heights are given only if every nearby path has them
flag_all3D = Npaths>0 && all(cellfun(@(onePath) size(onePath,2)==3, all_paths(:)));

closestXs = zeros(Nstations,Npaths);
closestYs = zeros(Nstations,Npaths);
closestDistances = zeros(Nstations,Npaths);
closestZs = [];
if flag_all3D
    closestZs = zeros(Nstations,Npaths);
end

% For each nearby path, project from the reference path orthogonally
for ith_path = 1:Npaths
    [closest_path_points, closest_distances] = ...
        fcn_Path_findOrthogonalHitFromPathToPath(...
        reference_station_points, reference_path, all_paths{ith_path}, ...
        flag_rounding_type, search_radius, -1);

    closestXs(:,ith_path) = closest_path_points(:,1);
    closestYs(:,ith_path) = closest_path_points(:,2);
    closestDistances(:,ith_path) = closest_distances;
    if flag_all3D
        closestZs(:,ith_path) = closest_path_points(:,3); %#ok<AGROW>
    end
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
flag_do_plots = ~isempty(figNum) && (0==flag_max_speed);
if flag_do_plots
    figHandle = figure(figNum);

    % Use the current axes of the figure, such as a subplot, if it has any
    axesHandle = get(figHandle,'CurrentAxes');
    if isempty(axesHandle)
        axesHandle = axes(figHandle);

        % Fit new axes to the paths and hits, with 30 percent added around
        % them. The sensor vectors can be much longer, so they are cut off.
        allPointsXY = [reference_path(:,1:2); closestXs(:) closestYs(:)];
        minXY = min(allPointsXY,[],1);
        maxXY = max(allPointsXY,[],1);
        margins = 0.3*(maxXY - minXY);
        margins(margins==0) = 2;
        axis(axesHandle, [minXY(1)-margins(1) maxXY(1)+margins(1) minXY(2)-margins(2) maxXY(2)+margins(2)]);
    end

    hold(axesHandle,'on');
    grid(axesHandle,'on');
    axis(axesHandle,'equal');

    % Plot the reference path
    plot(axesHandle, reference_path(:,1), reference_path(:,2), 'k.-', 'LineWidth',3, 'MarkerSize',25, 'DisplayName','Reference path');

    % Plot the nearby paths
    for ith_path = 1:Npaths
        plot(axesHandle, all_paths{ith_path}(:,1), all_paths{ith_path}(:,2), '-o', 'DisplayName',sprintf('Path %.0f',ith_path));
    end
    xlabel(axesHandle,'X [m]');
    ylabel(axesHandle,'Y [m]');

    % Find the sideways vector, 1 meter to the left, at each of the stations
    stations_on_path = min(max(reference_station_points, reference_path_Station(1,1)), reference_path_Station(end,1));
    [vector_starts, vector_ends] = ...
        fcn_Path_findOrthogonalPathVectorsAtStations(...
        stations_on_path, reference_path, flag_rounding_type, -1);
    vector_starts = vector_starts(:,1:2);
    unit_vectors  = vector_ends(:,1:2) - vector_starts;
    sensor_vectors = unit_vectors*search_radius;

    % Plot the stations as green dots, and how far the search goes as green
    % (left) and cyan (right) arrows. The 0 prevents scaling of the arrows.
    plot(axesHandle, vector_starts(:,1), vector_starts(:,2), 'g.', 'MarkerSize',35, 'DisplayName','Station query points');
    quiver(axesHandle, vector_starts(:,1), vector_starts(:,2), ...
        sensor_vectors(:,1), sensor_vectors(:,2), 0, 'g', 'LineWidth',3, 'DisplayName','Sensor vectors (+)');
    quiver(axesHandle, vector_starts(:,1), vector_starts(:,2), ...
        -sensor_vectors(:,1), -sensor_vectors(:,2), 0, 'c', 'LineWidth',3, 'DisplayName','Sensor vectors (-)');

    % Plot the hits as red circles, joining those of the same station. A NaN
    % after each station separates its line from the next one.
    [hitXs, hitYs] = fcn_INTERNAL_joinHitsByStation(closestXs, closestYs);
    plot(axesHandle, hitXs, hitYs, 'ro-', 'MarkerSize',15, 'LineWidth',3, 'DisplayName','Hit locations');

    % If there is only one nearby path, add a legend and print the distances
    if 1==Npaths
        legend(axesHandle,'show');
        text_locations = vector_starts + unit_vectors.*closestDistances/2;
        for ith_station = 1:Nstations
            text(axesHandle, text_locations(ith_station,1), text_locations(ith_station,2), ...
                sprintf('%.2f',closestDistances(ith_station,1)), 'Color',[1 0 0]);
        end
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

%% fcn_INTERNAL_isPath
function flag_isPath = fcn_INTERNAL_isPath(candidate)
% True if the input is an N x 2 or N x 3 list of numbers, with N at least 2
flag_isPath = isnumeric(candidate) && ismatrix(candidate) && ...
    any(size(candidate,2)==[2 3]) && size(candidate,1)>=2;
end % Ends fcn_INTERNAL_isPath

%% fcn_INTERNAL_joinHitsByStation
function [hitXs, hitYs] = fcn_INTERNAL_joinHitsByStation(closestXs, closestYs)
% Puts the hits into one column, station by station, with a NaN after each
% station. Misses are left out, so that the hits on both sides of a miss are
% still joined.
hitXs = [];
hitYs = [];
for ith_station = 1:size(closestXs,1)
    flags_hit = ~isnan(closestXs(ith_station,:));
    hitXs = [hitXs; closestXs(ith_station,flags_hit)'; NaN]; %#ok<AGROW>
    hitYs = [hitYs; closestYs(ith_station,flags_hit)'; NaN]; %#ok<AGROW>
end
end % Ends fcn_INTERNAL_joinHitsByStation
