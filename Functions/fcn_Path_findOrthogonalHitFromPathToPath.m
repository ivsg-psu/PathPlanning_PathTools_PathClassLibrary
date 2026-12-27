function [closest_path_points,closest_distances] = ...
    fcn_Path_findOrthogonalHitFromPathToPath(...
    query_stations,...
    central_path,...
    nearby_path, ...
    varargin)
% fcn_Path_findOrthogonalHitFromPathToPath
% Given a central path and a set of stations along that path,
% finds the location on nearby paths that are closest to the central
% path at each station point. Closest is defined via an orthogonal
% projection (or modifications of orthogonal projections) from the central
% path outward toward nearby paths. Both positive and negative
% projections are included. Positive projections are those that, in the
% cross-product between the station direction and sensor
% projection, have a positive result. If a distance is in the positive
% direction, it is reported as positive. In the negative direction, it is
% reported as negative. If the projection does not hit anything, returns
% NaN values.
%
% FORMAT:
%
%      [closest_path_points,s_coordinate] = ...
%        fcn_Path_findOrthogonalHitFromPathToPath(...
%        query_stations,central_path,nearby_path,...
%        (flag_rounding_type),(search_radius),(figNum));
%
% INPUTS:
%
%      query_stations: an N x 1 vector, with N>=1, containing the station
%      on the central path where the projections should take place
%
%      central_path: a N x 2 or N x 3 set of coordinates
%      representing the [X Y] or [X Y Z] coordinates, in sequence, of a
%      path.
%
%      nearby_path: a N x 2 or N x 3 set of coordinates
%      representing the [X Y] or [X Y Z] coordinates, in sequence, of a
%      path where intersections from the central_path would hit.
%
%      (OPTIONAL INPUTS)
%      flag_rounding_type: a flag to indicate which type of projection is
%      used, especially when stations are located at the end-points of
%      segments within the nearby_path. Except for flag option 4, the
%      very first point uses projections from the following segement, and
%      the very last point always uses the prior. The flag determines
%      behaviors for endpoints of internal segments. The options include:
%
%          flag_rounding_type = 1;  % This is the default, and indicates that
%          the orthogonal projection of an endpoint is created by the PRIOR
%          segment leading up to each station query point.
%
%          flag_rounding_type = 2;  % This indicates that the orthogonal
%          projection of an endpoint is created by the FOLLOWING segment
%          after each station query point.
%
%          flag_rounding_type = 3;  % This indicates that the orthogonal
%          projection, ONLY if the station query falls at the joining point
%          between two segments (e.g. is on the "joint"), then the
%          projection is created by averaging the vector projections
%          created from the PRIOR segment and FOLLOWING segment.
%
%          flag_rounding_type = 4;  % This indicates that the orthogonal
%          projections along segments should be calculated at the midpoints
%          of each segment, and then for each station query, the vector
%          projections are interpolated from their prior and subsequent
%          vectors. For the very first and last points, the projections are
%          aligned with the segments so that they are collinear, not
%          orthogonal.
%
%      search_radius: how far nearby the search points to look (default is
%      3 times the length of the total station length in the
%      central_trajectory)
%
%     figNum: a figure number to plot results. If set to -1, skips any
%     input checking or debugging, no figures will be generated, and sets
%     up code to maximize speed. As well, if given, this forces the
%     variable types to be displayed as output and as well makes the input
%     check process verbose.
%
% OUTPUTS:
%
%      closest_path_points: a vector of coordinates (N x 2) containing the
%      [X Y] locations of the nearest points on the target trajectory with
%      projections from the central trajectory. If nearby_path is 3D, the
%      points are N x 3, [X Y Z], where Z is the height of nearby_path there.
%
%      closest_distances: a vector of scalars (Nx1) representing the
%      distances from the central trajectory to the target trajectory. They
%      are measured as seen from above, also for 3D paths.
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%      fcn_Path_findOrthogonalPathVectorsAtStations
%      fcn_Path_findPathStationSegment
%      fcn_Path_findProjectionHitOntoPath
%
% EXAMPLES:
%
% See the script: script_test_fcn_Path_findOrthogonalHitFromPathToPath
% for a full test suite.
%
% This function was written on 2020_11_14 by S. Brennan
% Questions or comments? sbrennan@psu.edu

% Revision history:
% 2020_11_14:
% - first write of the code
% 2020_12_25:
% - changed plot style for situation where query overlaps the central
% path (so have different line styles)
% - fixed a bug where the index was being used, instead of station, to
% define a search area
% - isolated plotting functionality from debugging functionality
% 2021_01_07
% - updated the name to fix path notation to traversal or traversals
% 2021_01_09
% - added input argument checking
% - converted all internal SXY variables to traversals
% - updated dependencies
% 2021_12_27
% - changed name to singular traversal since code only works with one
% traversal at a time
% 2022_01_03
% - found a bug in the constrainted search functionality,
% - updated plotting function to show both positive and neg vectors
% - fixed typo in variable name
% - fixed inequality which was cause of bug
% - made distance outputs positive and neg, based on directionality
% 2025_06_23 - S. Brennan
% - Updated debugging and input checks
% - Fixed bug where empty input arguments do not use defaults
% 2025_07_01 - S. Brennan
% - Removed traversal input type and replaced with cell array of paths
% - Renamed function from
% fcn_Path_findOrthogonalHitFromTraversalToTraversal
% 2026_12_26 - S. Brennan (drafted with Claude)
% - Fixed fast mode for stations outside the path: it gave NaN, while normal
%   % mode rounds to the closest station. Now both round
% 2026_12_27 - S. Brennan (drafted with Claude)
% - 3D nearby paths now give 3D points; the heights were left out before

% TO-DO
% (none)

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figNum variable input
% argument (varargin) is given a number of -1, which is not a valid figure
% number.
MAX_NARGIN = 6; % The largest Number of argument inputs to the function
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

        % Check the query_stations input
        fcn_DebugTools_checkInputsToFunctions(query_stations, 'station');

        % Check the central_path input
        fcn_DebugTools_checkInputsToFunctions(central_path, 'path2or3D');

        % Check the nearby_path input
        fcn_DebugTools_checkInputsToFunctions(nearby_path, 'path2or3D');

        % Check the query_stations input
        fcn_DebugTools_checkInputsToFunctions(query_stations, 'station');

        [central_path_Station, ~] = fcn_Path_calcPathStation(central_path,-1);

        if any(query_stations<central_path_Station(1,1)) || any(query_stations>central_path_Station(end,1))
            fprintf(1,'Min of central_path stations: %.2f\n',central_path_Station(1));
            fprintf(1,'Min of query stations: %.2f\n',min(query_stations));
            fprintf(1,'Max of central_path stations: %.2f\n',central_path_Station(end,1));
            fprintf(1,'Max of query stations: %.2f\n',max(query_stations));
            warning('The station query locations should be within the full range of stations within the central_path. Rounding to closest station.');
        end
    end
end

% Does the user want to give a rounding type?
flag_rounding_type = 1;
if 4 <= nargin
    temp = varargin{1};
    if ~isempty(temp) % Did the user NOT give an empty value?
        flag_rounding_type = temp;
    end
end

% Define search radius?
[central_path_Station, ~] = fcn_Path_calcPathStation(central_path,-1);

% Round stations outside the path to its first or last station (also in fast
% mode, so that both modes give the same results)
query_stations(query_stations<central_path_Station(1,1))   = central_path_Station(1,1);
query_stations(query_stations>central_path_Station(end,1)) = central_path_Station(end,1);

search_radius = central_path_Station(end)*3;
if 5 <= nargin
    temp = varargin{2};
    if ~isempty(temp) % Did the user NOT give an empty value?
        search_radius = temp;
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
end

if flag_do_debug
    fig_debug = 2345;
end

%% Start of main code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
flag_limit_station_range = 0; % Flag that limits the range of stations to search

Nstations = length(query_stations(:,1));

%% Find the unit normal vectors at each of the station points
[unit_normal_vector_start, unit_normal_vector_end] = ...
    fcn_Path_findOrthogonalPathVectorsAtStations(...
    query_stations,central_path,flag_rounding_type,-1);

% The search is done as seen from above, also for 3D paths
unit_normal_vector_start = unit_normal_vector_start(:,1:2);
unit_normal_vector_end   = unit_normal_vector_end(:,1:2);
unit_vector_displacement = unit_normal_vector_end - unit_normal_vector_start;

%% Define the sensor vector from the unit vector
sensor_vector_start = unit_normal_vector_start;
positive_sensor_vector_end = unit_normal_vector_start + unit_vector_displacement*search_radius;
negative_sensor_vector_end = unit_normal_vector_start - unit_vector_displacement*search_radius;


%% Define the path we are searching from the nearby traversal
% Need to constrain this to be only within a small range of the s-distance?
path_to_check = nearby_path;

% Initialize the location of the hits to zeros. The hits are on the nearby
% path, so they are 3D if that path is
Ndimensions = length(nearby_path(1,:));
locations_of_hits = zeros(Nstations,Ndimensions);
distances_of_hits = zeros(Nstations,1);

%% Loop through all the stations, finding the hit points at each station
for i_station=1:Nstations

    % Check flag to see if we need to limit the station search range
    if flag_limit_station_range
        % Define the query station
        query_station = query_stations(i_station,1);

        % Define the search region by trimming it down?
        s_coord_start = query_station - search_radius;
        s_coord_end = query_station + search_radius;

        % Format: [pathSXY_segment,flag_outside_start, flag_outside_end] = ...
        [path_segment, ~, ~] = ...
            fcn_Path_findPathStationSegment(path_to_check, s_coord_start,s_coord_end,-1);

        path_segment_to_check = path_segment;
    else
        path_segment_to_check = path_to_check;
    end

    if flag_do_debug
        % Find results in the search region, plotting results
        [positive_distance,positive_location] = ...
            fcn_Path_findProjectionHitOntoPath(...
            path_segment_to_check,...
            sensor_vector_start(i_station,:),...
            positive_sensor_vector_end(i_station,:),0,fig_debug);

        [negative_distance,negative_location] = ...
            fcn_Path_findProjectionHitOntoPath(...
            path_segment_to_check,...
            sensor_vector_start(i_station,:),...
            negative_sensor_vector_end(i_station,:),0,fig_debug);

    else
        % Find results in the search region, no plotting
        [positive_distance,positive_location] = ...
            fcn_Path_findProjectionHitOntoPath(...
            path_segment_to_check,...
            sensor_vector_start(i_station,:),...
            positive_sensor_vector_end(i_station,:),0,-1);
        [negative_distance,negative_location] = ...
            fcn_Path_findProjectionHitOntoPath(...
            path_segment_to_check,...
            sensor_vector_start(i_station,:),...
            negative_sensor_vector_end(i_station,:),0,-1);
    end

    % make distance outputs positive and neg, based on directionality
    negative_distance = -1*negative_distance;

    % Check that the distances are not NaN values
    if all(isnan(positive_distance))
        positive_location = nan(1,Ndimensions);
        positive_distance = nan;
    end
    if all(isnan(negative_distance))
        negative_location = nan(1,Ndimensions);
        negative_distance = nan;
    end

    % Fill in distances
    if ~isnan(positive_distance) && ~isnan(negative_distance)
        % Both positive and negative distances are real values
        if abs(positive_distance) <= abs(negative_distance)  % Positive side is closer
            locations_of_hits(i_station,:) = positive_location;
            distances_of_hits(i_station,1) = positive_distance;
        else % Negative side is closer
            locations_of_hits(i_station,:) = negative_location;
            distances_of_hits(i_station,1) = negative_distance;
        end
    elseif ~isnan(positive_distance) && isnan(negative_distance)
        locations_of_hits(i_station,:) = positive_location;
        distances_of_hits(i_station,1) = positive_distance;
    elseif isnan(positive_distance) && ~isnan(negative_distance)
        locations_of_hits(i_station,:) = negative_location;
        distances_of_hits(i_station,1) = negative_distance;
    elseif isnan(positive_distance) && isnan(negative_distance)
        locations_of_hits(i_station,:) = nan;
        distances_of_hits(i_station,1) = nan;
    else
        error('should not enter here!');
    end
end


closest_path_points = locations_of_hits;
closest_distances = distances_of_hits;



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
    % Prep the figure for plotting
    temp_h = figure(figNum);
    flag_rescale_axis = 0;
    if isempty(get(temp_h,'Children'))
        flag_rescale_axis = 1;
    end


    hold on;
    grid on;

    % Plot the central traversal
    plot(central_path(:,1),central_path(:,2),'k','Linewidth',3,'DisplayName','Central Path');

    % Plot the path
    % plot(path_to_check(:,1),path_to_check(:,2),'bo-','Linewidth',2);
    plot(path_to_check(:,1),path_to_check(:,2),'o-','Linewidth',2,'DisplayName','Path to Check');


    axis equal;

    % Plot the station points that originate the query
    plot(unit_normal_vector_start(:,1),unit_normal_vector_start(:,2),'k.','Markersize',35,'DisplayName','Station Points');

    if flag_do_debug
        % Add text to indicate station values
        text_locations = sensor_vector_start;
        for ith_station = 1:length(query_stations(:,1))
            text(text_locations(ith_station,1),text_locations(ith_station,2),sprintf('%.0f',query_stations(ith_station,1)),'Color',[0 0 0]);
        end
    end

    %     % Show the unit vectors
    %     normal_unit_vectors_at_stations = ...
    %         unit_normal_vector_end - unit_normal_vector_start;
    %     quiver(unit_normal_vector_start(:,1),unit_normal_vector_start(:,2),...
    %         normal_unit_vectors_at_stations(:,1),normal_unit_vectors_at_stations(:,2),0,'g','Linewidth',3);
    %
    %
    %     legend('Central traversal','Path to check','Station query points','Hit locations','Unit vectors');


    % Show the sensor vectors
    positive_sensor_vector = positive_sensor_vector_end - sensor_vector_start;
    negative_sensor_vector = negative_sensor_vector_end - sensor_vector_start;

    quiver(sensor_vector_start(:,1),sensor_vector_start(:,2),...
        positive_sensor_vector(:,1),positive_sensor_vector(:,2),0,'g','Linewidth',3,'DisplayName','Sensor vectors (+)');
    quiver(sensor_vector_start(:,1),sensor_vector_start(:,2),...
        negative_sensor_vector(:,1),negative_sensor_vector(:,2),0,'c','Linewidth',3,'DisplayName','Sensor vectors (-)');

    % Plot hit locations
    plot(locations_of_hits(:,1),locations_of_hits(:,2),'r.','Markersize',30,'DisplayName','Hit locations');

    % Add a legend
    legend

    % Add text to indicate distance result
    text_locations = sensor_vector_start + unit_vector_displacement.*closest_distances/2;
    for ith_distance = 1:length(closest_distances)
        text(text_locations(ith_distance,1),text_locations(ith_distance,2),sprintf('%.2f',closest_distances(ith_distance,1)),'Color',[1 0 0]);
    end

    % Make axis slightly larger?
    if flag_rescale_axis
        temp = axis;
        axis_range_x = temp(2)-temp(1);
        axis_range_y = temp(4)-temp(3);
        percent_larger = 0.3;
        axis([temp(1)-percent_larger*axis_range_x, temp(2)+percent_larger*axis_range_x,  temp(3)-percent_larger*axis_range_y, temp(4)+percent_larger*axis_range_y]);
    end


end % Ends the flag_do_plot if statement

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends the function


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
