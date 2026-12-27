function [center_path, first_path_resampled, second_path_resampled] = ...
    fcn_Path_findCenterPathBetweenTwoPaths(...
    first_path,second_path,varargin)

%% fcn_Path_findCenterPathBetweenTwoPaths
% Given two paths, finds the path that is geometrically inbetween both.
% Will also return the centerline projection back onto the first and second
% paths, as resampled versions of both.
%
% The method is to orthogonally project from the first_path to find
% the distance to the second_path at each station in the
% first_path. For situations where the projection does not hit
% anything, the nearest neighbor is used that has a hit. The projection
% distances are then divided in half to find the apparent centerline
% measured via the first_path. The process is then repeated,
% projecting from the second_path to the first_path, again
% finding the centerline measured from the second_path. The two lists of
% centerline points are then merged into one composite centerline: each list
% keeps its own order, and the way through all points is the shortest
% possible.
% In most cases, the composite centerline will have M + N points where M is
% the number of points in the first path, and N is the number of points in
% the second path. However, in cases where both paths give exactly the same
% centerline votes, the repeated votes are eliminated when calculating the
% resampled projections back onto the first and second paths.
%
% FORMAT:
%
%    [center_path, first_path_resampled, second_path_resampled] = ...
%     fcn_Path_findCenterPathBetweenTwoPaths(...
%     first_path,second_path,(flag_rounding_type),(search_radius),(figNum))
%
% INPUTS:
%
%      first_path: the first path defining one edge of the
%      boundary, as N x 2 [X Y] or N x 3 [X Y Z] points.
%
%      second_path: the second path defining the other edge of
%      the boundary, as N x 2 [X Y] or N x 3 [X Y Z] points.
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
%     figNum: a figure number to plot results. If set to -1, skips any
%     input checking or debugging, no figures will be generated, and sets
%     up code to maximize speed. As well, if given, this forces the
%     variable types to be displayed as output and as well makes the input
%     check process verbose.
%
% OUTPUTS:
%
%      center_path: a Mx2 vector containing the [X Y] points
%      that bisect the two paths.
%
%      first_path_resampled: a Mx2 vector containing the [X Y]
%      points of the first path that correspond to the same stations as the
%      center_path
%
%      second_path_resampled: a Mx2 vector containing the [X Y]
%      points of the second path that correspond to the same stations as
%      the center_path
%
%      If both paths are 3D, all three outputs are Mx3, [X Y Z]. The center
%      is found as seen from above, so its XY is the same as for the XY of the
%      two paths. The height of the center_path is the average of the heights
%      of the two paths, and the resampled paths have the heights of their
%      own paths. If only one path is 3D, only [X Y] is given.
%
%
% EXAMPLES:
%
% See the script: script_test_fcn_Path_findCenterPathBetweenTwoPaths
% for a full test suite.
%
% DEPENDENCIES:
%
%     fcn_DebugTools_checkInputsToFunctions
%     fcn_Path_findCenterlineVoteFromPathToPath
%     fcn_Path_convertXY2St
%     fcn_Path_convertSt2XY
%
% This function was written on 2023_09_04 by S. Brennan
% Questions or comments? sbrennan@psu.edu

% Revision history:
% 2023_09_04 by S. Brennan
% - first write of the code
% 2023_09_10 by S. Brennan
% - rewrote to allow for projections that miss each other, for example
% cases where a short segment is adjacent to a long segment. uses ST2XY
% and XY2ST methods.
% 2025_06_23 - S. Brennan
% - Updated debugging and input checks
% 2026_12_26 - S. Brennan (drafted with Claude)
% - Fixed a short path beside a long one, if they have different numbers of
%   % points: it stopped with an error
% - Corrected the header: paths are 2D only
% 2026_12_27 - S. Brennan (drafted with Claude)
% - 3D paths are accepted, and give 3D outputs
% - Fixed the order of the center points around sharp bends, where the center
%   % jumped ahead and back. The points are now merged along the shortest way
% - Fixed debug mode, which stopped if a figure number was given

% TO-DO
% (none)

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figNum variable input
% argument (varargin) is given a number of -1, which is not a valid figure
% number.
MAX_NARGIN = 5; % The largest Number of argument inputs to the function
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

        % Check the first_path input
        fcn_DebugTools_checkInputsToFunctions(first_path, 'path2or3D');

        % Check the second_path input
        fcn_DebugTools_checkInputsToFunctions(second_path, 'path2or3D');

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
    fig_debug = 888;
end

% Are there enough points?
if size(first_path,1)<2
    error('first_path must have at least 2 points.')
end
if size(second_path,1)<2
    error('second_path must have at least 2 points.')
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

% Heights are used only if both paths have them
if size(first_path,2)~=size(second_path,2)
    first_path  = first_path(:,1:2);
    second_path = second_path(:,1:2);
end


%% Check alignment of input paths
% All directions and distances in this function are as seen from above
successive_dot_products = fcn_INTERNAL_calculateSuccessiveDotProducts(first_path(:,1:2));
if any(successive_dot_products<0)
    if flag_do_debug
        figure(fig_debug);
        clf;
        hold on;
        grid on;

        indicies = find(successive_dot_products<0);
        plot(first_path(:,1),first_path(:,2),'.-','Color',[0.5 1 0.5],'Markersize',30);
        plot(first_path(indicies,1),first_path(indicies,2),'o','Color',[1 0 0],'Markersize',30);

        disp([first_path, [0; 0; successive_dot_products]]);
    end
    warning('Misaligned vectors found in first_path - this indicates a path that points back toward itself at successive points. This can produce errors in calculation of centerlines.');
end

successive_dot_products = fcn_INTERNAL_calculateSuccessiveDotProducts(second_path(:,1:2));
if any(successive_dot_products<0)
    if flag_do_debug
        figure(fig_debug);

        clf;
        hold on;
        grid on;

        indicies = find(successive_dot_products<0);
        plot(second_path(:,1),second_path(:,2),'.-','Color',[0.5 1 0.5],'Markersize',30);
        plot(second_path(indicies,1),second_path(indicies,2),'o','Color',[1 0 0],'Markersize',30);

        disp([first_path, [0; 0; successive_dot_products]]);
    end
    warning('Misaligned vectors found in second_path - this indicates a path that points back toward itself at successive points. This can produce errors in calculation of centerlines.');
end

%% Obtain the projections from the paths toward each other
flag_project_full_distance = 0;
centerline_points_first_to_second = ...
    fcn_Path_findCenterlineVoteFromPathToPath(...
    first_path,second_path,...
    (flag_rounding_type),(search_radius),(flag_project_full_distance), -1);

centerline_points_second_to_first = ...
    fcn_Path_findCenterlineVoteFromPathToPath(...
    second_path,first_path,...
    (flag_rounding_type),(search_radius),(flag_project_full_distance), -1);

%% Check for non-intersecting situations
if all(isnan(centerline_points_first_to_second),'all') && all(isnan(centerline_points_second_to_first),'all')
    if flag_do_debug
        figure(fig_debug);

        plot(first_path(:,1),first_path(:,2),'.-','Color',[1 0.5 0.5],'Markersize',30);
        plot(second_path(:,1),second_path(:,2),'.-','Color',[0.5 0.5 1],'Markersize',30);

        [~,centerline_unit_vectors_orthogonal] = ...
            fcn_INTERNAL_fillCenterlinePointsAndVectorFromPath(first_path);
        quiver(first_path(:,1),first_path(:,2),centerline_unit_vectors_orthogonal(:,1),centerline_unit_vectors_orthogonal(:,2),0,'-','LineWidth',3,'ShowArrowHead','on','Color',[1 0 0],'MaxHeadSize',4)

        [~,centerline_unit_vectors_orthogonal] = ...
            fcn_INTERNAL_fillCenterlinePointsAndVectorFromPath(second_path);
        quiver(second_path(:,1),second_path(:,2),centerline_unit_vectors_orthogonal(:,1),centerline_unit_vectors_orthogonal(:,2),0,'-','LineWidth',3,'ShowArrowHead','on','Color',[0 0 1],'MaxHeadSize',4)

    end
    error('The paths are not aligned with each other - cannot find a center for paths that are not co-aligned at any locations.')
end

if any(isnan(centerline_points_first_to_second),'all') || any(isnan(centerline_points_second_to_first),'all')
    % There are missing interesections from either one to each other. To
    % solve this, we use XY to ST conversion, and then keep the ST
    % coordinates, converting them back into XY

    % Move each point of path 1 halfway to path 2, and each point of path 2
    % halfway to path 1
    XY_points_halfway_from1_to2 = fcn_INTERNAL_moveHalfwayToPath(first_path, second_path, flag_rounding_type);
    XY_points_halfway_from2_to1 = fcn_INTERNAL_moveHalfwayToPath(second_path, first_path, flag_rounding_type);

    % Plot the situation, for debugging?
    if flag_do_debug
        figure(fig_debug);

        plot(first_path(:,1),first_path(:,2),'.-','Color',[1 0.5 0.5],'Markersize',30);
        plot(second_path(:,1),second_path(:,2),'.-','Color',[0.5 0.5 1],'Markersize',30);
        plot(XY_points_halfway_from1_to2(:,1),XY_points_halfway_from1_to2(:,2),'.-','Color',[1 0 0],'Markersize',30);
        plot(XY_points_halfway_from2_to1(:,1),XY_points_halfway_from2_to1(:,2),'.-','Color',[0 0 1],'Markersize',30);

    end

    % Transfer results to centerline points
    centerline_points_first_to_second = XY_points_halfway_from1_to2;
    centerline_points_second_to_first = XY_points_halfway_from2_to1;

end

%% Merge the two lists of centerline points to create a center path
% Each list keeps its own order, and the way through all points, as seen from
% above, is the shortest possible
all_centerline_points = [centerline_points_first_to_second; centerline_points_second_to_first];
center_path = all_centerline_points(fcn_INTERNAL_mergeAlongShortestWay(...
    centerline_points_first_to_second(:,1:2), centerline_points_second_to_first(:,1:2)),:);

%% Finally, check direcitonality
% - are all the vectors aligned with each other?
if flag_do_debug
    successive_dot_products = fcn_INTERNAL_calculateSuccessiveDotProducts(center_path(:,1:2));
    if any(successive_dot_products<0)
        indicies = find(successive_dot_products<0);
        plot(center_path(:,1),center_path(:,2),'.-','Color',[0.5 1 0.5],'Markersize',30);
        plot(center_path(indicies,1),center_path(indicies,2),'o','Color',[1 0 0],'Markersize',30);

        disp([center_path, [0; 0; successive_dot_products]]);
        warning('Misaligned vectors found - this may indicate a strange result usually caused by 2 centerline points very close to each other.');
    end
    angles = acos(successive_dot_products)*180/pi;
    fprintf('Mean misalignment in angle is: %.3f degrees.\n',mean(angles));
    fprintf('Standard deviation in misalignment in angle is: %.3f degrees.\n',std(angles));
    fprintf('Max misalignment angle is: %.3f degrees.\n',max(angles));
end

%% Obtain the projections from the central path back toward 1st and 2nd paths
% Points that repeat the one just before them, as seen from above, are left out
rounded_center_path = round(center_path,8);
center_path_no_repeats = rounded_center_path([true; any(diff(rounded_center_path(:,1:2),1,1)~=0,2)],:);

flag_project_full_distance = 1;
[first_path_resampled,~] = ...
    fcn_Path_findCenterlineVoteFromPathToPath(...
    center_path_no_repeats,first_path,...
    (flag_rounding_type),(search_radius),(flag_project_full_distance), -1);
[second_path_resampled,~] = ...
    fcn_Path_findCenterlineVoteFromPathToPath(...
    center_path_no_repeats,second_path,...
    (flag_rounding_type),(search_radius),(flag_project_full_distance), -1);


if any(isnan(first_path_resampled),'all') && any(isnan(second_path_resampled),'all')
    error('No projections found from centerline back onto either path that created the centerline.');
end

if any(isnan(first_path_resampled),'all')
    % There are missing interesections from centerline onto path. To
    % solve this, we use XY to ST conversion, and then keep the ST
    % coordinates, converting them back into XY

    % Find vectors from first path to centerline
    vectors_path2_to_centerline = center_path_no_repeats - second_path_resampled;

    % Multiply this by 2 to get the second resampled path
    first_path_resampled = second_path_resampled + 2*vectors_path2_to_centerline;
end


if any(isnan(second_path_resampled),'all')
    % There are missing interesections from centerline onto path. To
    % solve this, we use XY to ST conversion, and then keep the ST
    % coordinates, converting them back into XY

    % Find vectors from first path to centerline
    vectors_path1_to_centerline = center_path_no_repeats - first_path_resampled;

    % Multiply this by 2 to get the second resampled path
    second_path_resampled = first_path_resampled + 2*vectors_path1_to_centerline;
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
    % Prep the figure for plotting
    temp_h = figure(figNum);
    flag_rescale_axis = 0;
    if isempty(get(temp_h,'Children'))
        flag_rescale_axis = 1;
    end
    % The plot is as seen from above, also for 3D paths
    dimension_of_points = 2;

    % Find size of plotting domain
    allPointsBeingPlotted = [first_path(:,1:2); second_path(:,1:2); center_path(:,1:2); first_path_resampled(:,1:2); second_path_resampled(:,1:2)];
    max_plotValues = max(allPointsBeingPlotted);
    min_plotValues = min(allPointsBeingPlotted);
    sizePlot = max(max_plotValues) - min(min_plotValues);
    nudge = sizePlot*0.006; %#ok<NASGU>


    % Find size of plotting domain
    if flag_rescale_axis
        percent_larger = 0.3;
        axis_range = max_plotValues - min_plotValues;
        if (0==axis_range(1,1))
            axis_range(1,1) = 2/percent_larger;
        end
        if (0==axis_range(1,2))
            axis_range(1,2) = 2/percent_larger;
        end
        if dimension_of_points==3 && (0==axis_range(1,3))
            axis_range(1,3) = 2/percent_larger;
        end

        % Force the axis to be equal?
        if 1==0
            min_valuesInPlot = min(min_plotValues);
            max_valuesInPlot = max(max_plotValues);
        else
            min_valuesInPlot = min_plotValues;
            max_valuesInPlot = max_plotValues;
        end

        % Stretch the axes
        stretched_min_vertexValues = min_valuesInPlot - percent_larger.*axis_range;
        stretched_max_vertexValues = max_valuesInPlot + percent_larger.*axis_range;
        axesTogether = [stretched_min_vertexValues; stretched_max_vertexValues];
        newAxis = reshape(axesTogether, 1, []);
        axis(newAxis);

    end
    % goodAxis = axis;

    hold on;
    grid on;
    grid minor;
    axis equal;

    xlabel('X [m]')
    ylabel('Y [m]')

    % Plot the input paths
    plot(first_path(:,1),first_path(:,2),'r.-','Linewidth',3,'MarkerSize',30);
    plot(second_path(:,1),second_path(:,2),'b.-','Linewidth',3,'MarkerSize',30);

    % Plot the center_path results
    plot_color = [0 1 0];
    line_width = 3;

    sizeOfMarkers = 10;
    plot(center_path(:,1),center_path(:,2), '-','Color',plot_color,'Linewidth',line_width,'Markersize',sizeOfMarkers);
    plot(center_path(:,1),center_path(:,2), '.','Color',plot_color,'Linewidth',line_width,'Markersize',round(sizeOfMarkers*2));
    plot(center_path(:,1),center_path(:,2), '.','Color',[0 0 0],'Linewidth',line_width,'Markersize',round(sizeOfMarkers*0.5));

    % Plot the resampled results
    plot_color = [0 1 0];
    line_width = 1;
    plot(first_path_resampled(:,1),first_path_resampled(:,2), '.-','Color',plot_color,'Linewidth',line_width,'Markersize',sizeOfMarkers);
    plot(second_path_resampled(:,1),second_path_resampled(:,2), '.-','Color',plot_color,'Linewidth',line_width,'Markersize',sizeOfMarkers);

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

%% fcn_INTERNAL_moveHalfwayToPath
function halfway_points = fcn_INTERNAL_moveHalfwayToPath(points_to_move, reference_path, flag_rounding_type)
% Moves each point halfway toward its own closest place on the reference
% path, by halving its transverse offset, t, in station coordinates. This is
% done as seen from above; the heights of 3D points are added at the end.
reference_path_XY = reference_path(:,1:2);
St_points = fcn_Path_convertXY2St(reference_path_XY, points_to_move(:,1:2), flag_rounding_type, -1);
reference_stations = fcn_Path_calcPathStation(reference_path_XY,-1);
offsets = St_points(:,2)/2;

% Before the start and after the end of the reference path, the imaginary
% part of t is the distance along the path's direction. Keep this, so that
% the point moves straight sideways.
stations = real(St_points(:,1));
flags_beyond_ends = stations<=0 | stations>=reference_stations(end);
offsets(flags_beyond_ends) = real(offsets(flags_beyond_ends)) + 1i*imag(St_points(flags_beyond_ends,2));

halfway_points = real(fcn_Path_convertSt2XY(reference_path_XY, [St_points(:,1) offsets], flag_rounding_type, -1));

% In 3D, the height is the average of the height of the point and the height
% of the reference path at its closest place
if size(reference_path,2)==3
    [unique_stations, unique_indicies] = unique(reference_stations,'stable');
    stations_on_path = min(max(stations,0),reference_stations(end));
    reference_heights = interp1(unique_stations, reference_path(unique_indicies,3), stations_on_path, 'linear');
    halfway_points = [halfway_points, (points_to_move(:,3) + reference_heights)/2];
end
end % Ends fcn_INTERNAL_moveHalfwayToPath

%% fcn_INTERNAL_mergeAlongShortestWay
function merged_order = fcn_INTERNAL_mergeAlongShortestWay(points_A, points_B)
% Merges two lists of XY points into one. Each list keeps its own order, and
% the way through all points is the shortest possible. The output has the row
% numbers of the points in the list [points_A; points_B].
%
% Method: suppose that i points of A and j points of B were visited, ending in
% A or in B. The shortest way to there is found from the shortest ways with one
% point less, so a table is filled row by row, for i = 0 to N_A. (This is called
% dynamic programming.) For each place in the table, a flag keeps whether the
% point before the last was in B. Following these flags back from the end gives
% the order.
N_A = size(points_A,1);
N_B = size(points_B,1);
steps_A = [0; sum(diff(points_A,1,1).^2,2).^0.5]; % length of the step to each point
steps_B = [0; sum(diff(points_B,1,1).^2,2).^0.5];

% Column j+1 is for j visited points of B
lengths_ending_in_A = inf(1,N_B+1);
lengths_ending_in_B = inf(1,N_B+1);
flags_A_came_from_B = false(N_A+1,N_B+1);
flags_B_came_from_B = false(N_A+1,N_B+1);

for i = 0:N_A
    prior_ending_in_A = lengths_ending_in_A;
    prior_ending_in_B = lengths_ending_in_B;
    lengths_ending_in_A = inf(1,N_B+1);
    lengths_ending_in_B = inf(1,N_B+1);
    if i>0
        distances = [0; ((points_B(:,1)-points_A(i,1)).^2 + (points_B(:,2)-points_A(i,2)).^2).^0.5]; % from A(i) to each B(j)
    end
    for j = 0:N_B
        % Ways that end in point i of A
        if i>0
            from_A = prior_ending_in_A(j+1) + steps_A(i);
            if i==1 && j==0
                from_A = 0; % This is the very first point
            end
            from_B = prior_ending_in_B(j+1) + distances(j+1);
            flags_A_came_from_B(i+1,j+1) = from_B<from_A;
            lengths_ending_in_A(j+1) = min(from_A,from_B);
        end

        % Ways that end in point j of B
        if j>0
            from_B = lengths_ending_in_B(j) + steps_B(j);
            if i==0 && j==1
                from_B = 0; % This is the very first point
            end
            from_A = inf;
            if i>0
                from_A = lengths_ending_in_A(j) + distances(j+1);
            end
            flags_B_came_from_B(i+1,j+1) = from_B<=from_A;
            lengths_ending_in_B(j+1) = min(from_A,from_B);
        end
    end
end

% Follow the flags back from the end
merged_order = zeros(N_A+N_B,1);
i = N_A;
j = N_B;
flag_in_B = lengths_ending_in_B(end)<lengths_ending_in_A(end);
for ith_point = (N_A+N_B):-1:1
    if flag_in_B
        merged_order(ith_point) = N_A + j;
        flag_in_B = flags_B_came_from_B(i+1,j+1);
        j = j-1;
    else
        merged_order(ith_point) = i;
        flag_in_B = flags_A_came_from_B(i+1,j+1);
        i = i-1;
    end
end
end % Ends fcn_INTERNAL_mergeAlongShortestWay

%% fcn_INTERNAL_calculateSuccessiveDotProducts
function successive_dot_products = fcn_INTERNAL_calculateSuccessiveDotProducts(center_path)
centerline_final_vectors = center_path(2:end,:)-center_path(1:end-1,:);
mag_centerline_final_vectors = sum(centerline_final_vectors.^2,2).^0.5;
unit_centerline_final_vectors = centerline_final_vectors./mag_centerline_final_vectors;

successive_dot_products = sum((unit_centerline_final_vectors(1:end-1,:).*unit_centerline_final_vectors(2:end,:)),2);
end % ends fcn_INTERNAL_calculateSuccessiveDotProducts


%% fcn_INTERNAL_fillCenterlinePointsAndVectorFromPath
function [centerline_points,centerline_unit_vectors_orthogonal] = ...
    fcn_INTERNAL_fillCenterlinePointsAndVectorFromPath(path_points)
% Fill in the output points
centerline_points = path_points;

% Calculate centerline vectors, as seen from above
vectors_centerline = diff(path_points(:,1:2));
% Fill in the last vector with the prior segment's vector
vectors_centerline = [vectors_centerline;vectors_centerline(end,:)];
magnitude_vectors_centerline = sum(vectors_centerline.^2,2).^0.5;
centerline_unit_vectors_orthogonal = vectors_centerline./magnitude_vectors_centerline;
end
