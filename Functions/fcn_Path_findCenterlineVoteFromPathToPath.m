function [centerline_points_projected,unit_vectors_orthogonal] = ...
    fcn_Path_findCenterlineVoteFromPathToPath(...
    from_path,to_path,varargin)

%% fcn_Path_findCenterlineVoteFromPathToPath
% Given a "from" path and a "to" path, the method is to
% orthogonally project from the "from" path to find the distance to
% the "to" path at each station in the "from" path. For
% situations where the projection does not hit anything, the nearest
% neighbor is used that has a hit. Thes projection distances are then
% divided in half to find the apparent centerline measured via the "from"
% path. As well, the orthogonal unit vectors for each projection are
% returned. The function allows the user to specify the flag_rounding_type
% and search_radius.
%
% FORMAT:
%
%    [centerline_points_projected,unit_vectors_orthogonal] = ...
%     fcn_Path_findCenterlineVoteFromPathToPath(...
%     from_path,to_path, ...
%     (flag_rounding_type),(search_radius), (flag_project_full_distance), (figNum))
%
% INPUTS:
%
%      from_path: a N x 2 or N x 3 set of coordinates
%      representing the [X Y] or [X Y Z] coordinates, in sequence, of a
%      path wherein the projections are calculated "from".
%
%      to_path: a N x 2 or N x 3 set of coordinates
%      representing the [X Y] or [X Y Z] coordinates, in sequence, of a
%      path wherein the projections are calculated "to", to determine the
%      distances "from".
%
%      (OPTIONAL INPUTS)
%      flag_rounding_type: a flag to indicate which type of projection is
%      used, especially when stations are located at the end-points of
%      segments within the nearby_path. When stations are at the
%      end-points of segments, the normal vector is undefined as it depends
%      on whether to use the prior or subsequent segment, or some
%      combination of these.
%
%      Note that the very first point always uses projections from the
%      following segement, and the very last point always uses the prior.
%      Otherwise, the flag determines behaviors for endpoints of internal
%      segments. The options include:
%
%          flag_rounding_type = 1;  % This is the default, and indicates
%          that the orthogonal projection of an endpoint is created by the
%          PRIOR segment leading up to each station query point.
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
%          of each segment, and then for each station qeuary, the vector
%          projections are interpolated from their prior and subsequent
%          vectors. For the endpoints - the start and end - the vectors are
%          aligned with the endpoints in the negative and positive
%          directions, respectively.
%
%      search_radius: the distance to project "from" to search for
%      intersections with the "to" path (default is 10 meters).
%
%      flag_project_full_distance: this is a flag to determine whether the
%      projection is to the halfway distance between 1 and 2. For the
%      following values:
%
%          flag_project_full_distance = 0 (default): In this case, the returned path
%          is the halfway distance from 1 to 2, resulting in
%          the function returning the centerline between 1 and 2 as
%          measured from path 1.
%
%          flag_project_full_distance = 1: In this case, the returned path
%          is the full distance between 1 and 2, resulting in the function
%          returning the projection of path 1 onto 2.
%
%     figNum: a figure number to plot results. If set to -1, skips any
%     input checking or debugging, no figures will be generated, and sets
%     up code to maximize speed. As well, if given, this forces the
%     variable types to be displayed as output and as well makes the input
%     check process verbose.
%
% OUTPUTS:
%
%      centerline_points_projected: a Mx2 vector containing the [X Y]
%      locations of the projected centerline, one for each station
%      point in the "from" path. If both paths are 3D, it is Mx3, [X Y Z]:
%      Z is the average of the heights of the two paths there, or, if
%      flag_project_full_distance = 1, the height of the "to" path. Where the
%      projection does not hit anything, the nearest neighbor's difference in
%      height is used, as is its distance. If only one path is 3D, only
%      [X Y] is given. Projections and distances are as seen from above.
%
%      unit_vectors_orthogonal: vectors at each centerline point that are
%      unit vectors orthogonal to the projection used in the "from"
%      path. If the "from" path is 3D, they are Mx3. They are level, so the
%      third column is 0.
%
% EXAMPLES:
%
% See the script: script_test_fcn_Path_findCenterlineVoteFromPathToPath
% for a full test suite.
%
% DEPENDENCIES:
%
%     fcn_DebugTools_checkInputsToFunctions
%     fcn_Path_findOrthogonalHitFromPathToPath
%     fcn_Path_findOrthogonalPathVectorsAtStations
%
% This function was written on 2023_09_04 by S. Brennan
% Questions or comments? sbrennan@psu.edu

% Revision history:
% 2023_09_04 by S. Brennan
% - first write of the code
% 2023_09_06 by S. Brennan
% - minor typo fix and better comments, including corrections in the
% header
% 2023_09_15 by S. Brennan
% - added flag_project_full_distance to allow full distance projections
% 2025_06_23 - S. Brennan
% - Updated debugging and input checks
% 2025_07_01 - S. Brennan
% - Removed traversal input type and replaced with cell array of paths
% - Renamed function from
% fcn_Path_findCenterlineVoteFromTraversalToTraversal
% 2026_12_26 - S. Brennan (drafted with Claude)
% - Fixed 3D paths, which stopped with an error
% 2026_12_27 - S. Brennan (drafted with Claude)
% - 3D paths now give 3D outputs; the heights were left out before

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
        narginchk(2,MAX_NARGIN);

        % Check from_path input
        fcn_DebugTools_checkInputsToFunctions(from_path, 'path2or3D');

        % Check to_path input
        fcn_DebugTools_checkInputsToFunctions(to_path, 'path2or3D');

    end

end

% Does user want to specify the rounding type?
flag_rounding_type = 1; % Default
if 3 <= nargin
    temp = varargin{1};
    if ~isempty(temp)
        flag_rounding_type=temp;
    end
end

% Does user want to specify the search_radius?
search_radius = 10; % Default
if 4 <= nargin
    temp = varargin{2};
    if ~isempty(temp)
        search_radius=temp;
    end
end

% Does user want to specify flag_project_full_distance?
flag_project_full_distance = 0; % Default
if 5 <= nargin
    temp = varargin{3};
    if ~isempty(temp)
        flag_project_full_distance=temp;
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
        fig_debug = 4848; %#ok<NASGU>
    end
end




%% Find the closest point
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Calculate the closest point and distances from right side to left
% FORMAT:
%
%      [closest_path_points,s_coordinate] = ...
%        fcn_Path_findOrthogonalHitFromPathToPath(...
%        query_stations,central_path,nearby_path,...
%        (flag_rounding_type),(search_radius),(figNum));

from_Stations = fcn_Path_calcPathStation(from_path,-1);

[hit_points,distances_between] = ...
    fcn_Path_findOrthogonalHitFromPathToPath(...
    from_Stations,...
    from_path,to_path,...
    flag_rounding_type,search_radius, -1);

full_distances_between = fillmissing(distances_between, 'nearest');

% Find the centerline points:
% FORMAT:
%
%      [unit_normal_vector_start, unit_normal_vector_end] = ...
%        fcn_Path_findOrthogonalPathVectorsAtStations(...
%        station_queries,central_path,...
%        (flag_rounding_type),(figNum));
[unit_normal_vector_start, unit_normal_vector_end] = ...
    fcn_Path_findOrthogonalPathVectorsAtStations(...
    from_Stations,...
    from_path,...
    flag_rounding_type, -1);
% The projections are as seen from above, also for 3D paths
unit_vectors = unit_normal_vector_end(:,1:2) - unit_normal_vector_start(:,1:2);

if 0==flag_project_full_distance
    centerline_points_projected = from_path(:,1:2)  + (unit_vectors/2).*full_distances_between;
else
    centerline_points_projected = from_path(:,1:2)  + (unit_vectors).*full_distances_between;
end

unit_vectors_orthogonal = unit_vectors*[0 -1; 1 0];

% If both paths are 3D, add the heights. The difference in height is treated
% as the distance is: where nothing was hit, the nearest neighbor's is used
if size(from_path,2)==3 && size(to_path,2)==3
    height_differences = fillmissing(hit_points(:,3) - from_path(:,3), 'nearest');
    if 0==flag_project_full_distance
        height_differences = height_differences/2;
    end
    centerline_points_projected = [centerline_points_projected, from_path(:,3) + height_differences];
end

% Sideways vectors are level, so they have no height
if size(from_path,2)==3
    unit_vectors_orthogonal = [unit_vectors_orthogonal, zeros(size(unit_vectors_orthogonal,1),1)];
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
if flag_do_plots
    figure(figNum);
    clf;
    hold on;
    grid on;
    axis equal;

    % Plot the input paths
    plot(from_path(:,1),from_path(:,2),'.-', 'Color',[0 1 0],'Linewidth',5,'MarkerSize',20);
    plot(to_path(:,1),to_path(:,2),'.-', 'Color',[0 0 1],'Linewidth',5,'MarkerSize',20);

    % Plot the centerline_points_right_to_left and centerline_points_left_to_right
    plot(centerline_points_projected(:,1), centerline_points_projected(:,2), '.-','Linewidth',3,'MarkerSize',20,'Color',[1 0 0]*0.7);

    % Show the unit vectors at the stations
    quiver(centerline_points_projected(:,1),centerline_points_projected(:,2),...
        unit_vectors_orthogonal(:,1),...
        unit_vectors_orthogonal(:,2),...
        0,'Color',[1 0 1],'Linewidth',2);

    legend('From path', 'To path','Calculated result','Unit vectors of calculated result');

    % Make axis slightly larger
    temp = axis;
    axis_range_x = temp(2)-temp(1);
    axis_range_y = temp(4)-temp(3);
    percent_larger = 0.3;
    axis([temp(1)-percent_larger*axis_range_x, temp(2)+percent_larger*axis_range_x,  temp(3)-percent_larger*axis_range_y, temp(4)+percent_larger*axis_range_y]);

end % Ends the flag_do_debug if statement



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
