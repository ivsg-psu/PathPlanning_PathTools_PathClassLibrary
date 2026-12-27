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
% finding the centerline measured from the second_path. For each
% centerline point, the orthogonal vector is kept for that centerline
% point. The resulting points are then sorted using the points and the
% orthogonal vectors, taking the first point as the start point in either
% the first_path or second_path that has no point behind it as
% measured via a dot-product with the centerline vector. Every point
% thereafter is sorted by the projections to create a composite centerline.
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
else
    if flag_do_debug
        fig_debug = 888;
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

% Heights are used only if both paths have them
if size(first_path,2)~=size(second_path,2)
    first_path  = first_path(:,1:2);
    second_path = second_path(:,1:2);
end
N_dimensions = size(first_path,2);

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
[centerline_points_first_to_second,centerline_points_first_to_second_unit_vectors_orthogonal] = ...
    fcn_Path_findCenterlineVoteFromPathToPath(...
    first_path,second_path,...
    (flag_rounding_type),(search_radius),(flag_project_full_distance), -1);

[centerline_points_second_to_first,centerline_points_second_to_first_unit_vectors_orthogonal] = ...
    fcn_Path_findCenterlineVoteFromPathToPath(...
    second_path,first_path,...
    (flag_rounding_type),(search_radius),(flag_project_full_distance), -1);

% The vectors are level, so only their XY is needed to sort the points
centerline_points_first_to_second_unit_vectors_orthogonal = centerline_points_first_to_second_unit_vectors_orthogonal(:,1:2);
centerline_points_second_to_first_unit_vectors_orthogonal = centerline_points_second_to_first_unit_vectors_orthogonal(:,1:2);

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
    [centerline_points_first_to_second,centerline_points_first_to_second_unit_vectors_orthogonal] =...
        fcn_INTERNAL_fillCenterlinePointsAndVectorFromPath(XY_points_halfway_from1_to2);

    [centerline_points_second_to_first,centerline_points_second_to_first_unit_vectors_orthogonal] = ...
        fcn_INTERNAL_fillCenterlinePointsAndVectorFromPath(XY_points_halfway_from2_to1);

end

%% Find which point is "first" in the sorting order
startfirst_to_startsecond_vector = second_path(1,1:2) - first_path(1,1:2);
% Check dot product - positive means that right side is first, negative
% means left
first_path_starts = sum(startfirst_to_startsecond_vector.*centerline_points_first_to_second_unit_vectors_orthogonal(1,:),2)>0;

N_firstPath = length(first_path(:,1));
N_secondPath  = length(second_path(:,1));
N_centerPath = N_firstPath+N_secondPath;

if N_firstPath<2
    error('first_path must have at least 2 points.')
end

if N_secondPath<2
    error('first_path must have at least 2 points.')
end


% Initialize all the points that need to be sorted
firstPath_points_remaining  = ones(1,N_firstPath);
secondPath_points_remaining = ones(1,N_centerPath);
firstPath_nextPointIndex = 1;
secondPath_nextPointIndex = 1;


% Tag the first point as "not remaining"
if first_path_starts
    firstPath_points_remaining(1) = 0;
    firstPath_nextPointIndex = 2;
    next_point = centerline_points_first_to_second(1,:);
    next_orthoginal_vector = centerline_points_first_to_second_unit_vectors_orthogonal(1,:);
else
    secondPath_points_remaining(1) = 0;
    secondPath_nextPointIndex = 2;
    next_point = centerline_points_second_to_first(1,:);
    next_orthoginal_vector = centerline_points_second_to_first_unit_vectors_orthogonal(1,:);
end



%% Sort all the centerline points to create a center path

% Initialize the center path
center_path = nan(N_centerPath,N_dimensions);
current_point_count = 1;
center_path(current_point_count,:) = next_point;
previous_distance = inf;

% Initialize the points to search
next_firstPathPoint  = centerline_points_first_to_second(firstPath_nextPointIndex,:);
next_secondPathPoint = centerline_points_second_to_first(secondPath_nextPointIndex,:);
points_to_search = [next_firstPathPoint; next_secondPathPoint];

% Check if next_point is empty
if isempty(next_point)
    disp('stop here');
end

% Loop through the points until none are left
while any(~isnan(points_to_search))

    % Plot the situation, for debugging?
    if flag_do_debug
        figure(fig_debug);

        plot(first_path(:,1),first_path(:,2),'.-','Color',[1 1 1]*0.2,'Markersize',30);
        plot(second_path(:,1),second_path(:,2),'.-','Color',[1 1 1]*0.2,'Markersize',30);


        plot(centerline_points_first_to_second(:,1),centerline_points_first_to_second(:,2),'.-','Color',[0.5 0.5 0.5],'Markersize',30);
        plot(centerline_points_second_to_first(:,1),centerline_points_second_to_first(:,2),'.-','Color',[0.5 0.5 0.5],'Markersize',30);
        plot(points_to_search(:,1),points_to_search(:,2),'.','Color',[1 0 0],'Markersize',30);
        plot(next_point(:,1),next_point(:,2),'.','Color',[0 1 0],'Markersize',40);
        quiver(next_point(:,1),next_point(:,2),next_orthoginal_vector(1,1),next_orthoginal_vector(1,2),0,'-','LineWidth',3,'ShowArrowHead','on','Color',[0 1 0],'MaxHeadSize',4)
    end

    % Create a vector from current point to all remaining points
    vectors_to_search_points =  points_to_search - next_point;

    % Do dot products
    dot_products = sum((next_orthoginal_vector.*vectors_to_search_points(:,1:2)),2);

    % Check that we don't have any negatives (this is an error)
    if any(dot_products<-1*previous_distance)
        % error('A dot product was found further negative than the previous distance - this should never happen!');
        disp('Weird output here');
    end

    % Find the smallest distance, and keep the index for that point
    [~,closest_index] = min(dot_products);
    previous_distance = dot_products(closest_index);

    % Which path was closest?
    if 1==closest_index
        firstPath_points_remaining(firstPath_nextPointIndex) = 0;
        next_point = centerline_points_first_to_second(firstPath_nextPointIndex,:);
        next_orthoginal_vector = centerline_points_first_to_second_unit_vectors_orthogonal(firstPath_nextPointIndex,:);

        firstPath_nextPointIndex = firstPath_nextPointIndex+1;
        if firstPath_nextPointIndex>N_firstPath
            firstPath_nextPointIndex = [];
        end


    elseif 2 == closest_index

        secondPath_points_remaining(secondPath_nextPointIndex) = 0;
        next_point = centerline_points_second_to_first(secondPath_nextPointIndex,:);
        next_orthoginal_vector = centerline_points_second_to_first_unit_vectors_orthogonal(secondPath_nextPointIndex,:);

        secondPath_nextPointIndex = secondPath_nextPointIndex+1;
        if secondPath_nextPointIndex>N_secondPath
            secondPath_nextPointIndex = [];
        end


    else
        error('strange situation encountered where neither path 1 nor path 2 is closest - should not happen!');
    end


    % Plot the situation, for debugging?
    if flag_do_debug
        plot(next_point(:,1),next_point(:,2),'o','Color',[0 0 1],'Markersize',30);
    end

    % Check if next_point is empty
    if isempty(next_point)
        disp('stop here');
    end

    % Save the result
    current_point_count = current_point_count+1;
    center_path(current_point_count,:) = next_point;

    % What is the next point to search in each of the centerline paths?
    if ~isempty(firstPath_nextPointIndex)
        next_firstPathPoint  = centerline_points_first_to_second(firstPath_nextPointIndex,:);
    else
        next_firstPathPoint = nan(1,N_dimensions);
    end

    if ~isempty(secondPath_nextPointIndex)
        next_secondPathPoint = centerline_points_second_to_first(secondPath_nextPointIndex,:);
    else
        next_secondPathPoint = nan(1,N_dimensions);
    end

    % Set the points to search as the next ones on the list
    points_to_search = [next_firstPathPoint; next_secondPathPoint];
end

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
