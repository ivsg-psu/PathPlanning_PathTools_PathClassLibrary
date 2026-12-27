function [intersection_points,...
    s_coordinates_in_path_1,...
    s_coordinates_in_path_2] = ...
    fcn_Path_findIntersectionsBetweenPaths(...
    path_1,...
    path_2, ...
    varargin)
% fcn_Path_findIntersectionsBetweenPaths
% Given two paths, finds the intersection points between the traverals
% and returns the results as points, station coordinates in 1, and station
% coordinates in 2
%
% FORMAT:
%
%      [intersection_points,...
%       s_coordinates_in_path_1,...
%       s_coordinates_in_path_2] = ...
%        fcn_Path_findIntersectionsBetweenPaths(...
%        path_1,path_2,...
%        (figNum));
%
% INPUTS:
%
%      path_1: a N x 2 or N x 3 set of coordinates
%      representing the [X Y] or [X Y Z] coordinates, in sequence, that
%      specifies the first path
%
%      path_2: a N x 2 or N x 3 set of coordinates
%      representing the [X Y] or [X Y Z] coordinates, in sequence, that
%      specifies the second path
%
%      (OPTIONAL INPUTS)
%
%     figNum: a figure number to plot results. If set to -1, skips any
%     input checking or debugging, no figures will be generated, and sets
%     up code to maximize speed. As well, if given, this forces the
%     variable types to be displayed as output and as well makes the input
%     check process verbose.
%
% OUTPUTS:
%
%      intersection_points: a Mx2 vector containing the [X Y] locations of
%      the M intersections between two paths. Returns an empty matrix
%      if there are no intersections. The paths are intersected as seen from
%      above, so 3D paths may cross at different heights, as at a bridge. If
%      path_1 is 3D, the result is Mx3, [X Y Z], where Z is the height of
%      path_1 there. The height of path_2, if it is 3D, is found from its
%      station (if path_2 has no repeated points):
%         interp1(fcn_Path_calcPathStation(path_2,-1), path_2(:,3), s_coordinates_in_path_2)
%
%      s_coordinates_in_path_1: a scalar (1x1) representing the
%      s-coordinate distance along the first path where the
%      intersection(s) take place
%
%      s_coordinates_in_path_2: a scalar (1x1) representing the
%      s-coordinate distance along the second path where the
%      intersection(s) take place
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%      fcn_Path_snapPointToPathViaVectors
%      fcn_Path_plotPathsXY
%
% EXAMPLES:
%
% See the script: script_test_fcn_Path_findIntersectionsBetweenPaths
% for a full test suite.
%
% This function was written on 2021_01_23 by S. Brennan
% Questions or comments? sbrennan@psu.edu

% Revision history:
% 2021_01_23:
% - first write of the code
% 2025_06_23 - S. Brennan
% - Updated debugging and input checks
% 2025_07_01 - S. Brennan
% - Removed traversal input type and replaced with cell array of paths
% - Renamed function from fcn_Path_findIntersectionsBetweenTraversals
% 2026_12_26 - S. Brennan (drafted with Claude)
% - Fixed 3D paths, and paths with repeated points, which stopped with an
%   % error
% 2026_12_27 - S. Brennan (drafted with Claude)
% - A 3D path_1 now gives 3D intersection points; the heights were left out
%   % before

% TO-DO
% (none)

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figNum variable input
% argument (varargin) is given a number of -1, which is not a valid figure
% number.
MAX_NARGIN = 3; % The largest Number of argument inputs to the function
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

        % Check the path_1 input
        fcn_DebugTools_checkInputsToFunctions(path_1, 'path2or3D');

        % Check the path_2 input
        fcn_DebugTools_checkInputsToFunctions(path_2, 'path2or3D');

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
        fig = figure;  
        figNum = fig.Number;
        flag_do_plots = 1;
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

% Loop through all the segments in path 1, checking each for
% intersections with path 2

% Set the flag to indicate that we will allow multiple crossings and
% request all this information
flag_search_type = 2;

% Initialize values
raw_intersection_points = [];
raw_s_coordinates_in_path_1 = [];
raw_s_coordinates_in_path_2 = [];
raw_all_path_segments_1 = [];
raw_all_path_segments_2 = [];

% The paths are intersected as seen from above. Stations are measured along
% the paths, so for 3D paths, along their slopes
path_1_Station = fcn_Path_calcPathStation(path_1,-1);
path_2_Station = fcn_Path_calcPathStation(path_2,-1);
path_1_XY = path_1(:,1:2);
path_2_XY = path_2(:,1:2);

for i_segment_path_1 = 2:length(path_1(:,1))
    sensor_vector_start = path_1_XY(i_segment_path_1-1,:);
    sensor_vector_end   = path_1_XY(i_segment_path_1,:);

    % Skip repeated points: the segments on each side include them
    if isequal(sensor_vector_start,sensor_vector_end)
        continue
    end

    % Check to see if there are intersections
    [distance,location,path_segments] = ...
        fcn_Path_findProjectionHitOntoPath(...
        path_2_XY,...
        sensor_vector_start,sensor_vector_end,...
        flag_search_type, -1);
    
    % Did we hit anything? If so, save it
    if ~isempty(distance) && ~all(isnan(distance))
        raw_intersection_points = [raw_intersection_points; location];  %#ok<*AGROW>
        raw_all_path_segments_1 = [raw_all_path_segments_1; (i_segment_path_1-1)*ones(length(path_segments(:,1)),1)];
        raw_all_path_segments_2 = [raw_all_path_segments_2; path_segments];
        
        % For each of the hits, find the s-coordinates of the hits
        for ith_hit = 1:length(location(:,1))
            point = location(ith_hit,:);
            
            % Interpolate the s-coordinate in 1
            s_diff_1_this_hit = ...
                path_1_Station(i_segment_path_1) - ...
                path_1_Station(i_segment_path_1-1);
            s_diff_calc = sum((sensor_vector_end - sensor_vector_start).^2,2).^0.5;
            
            %             if s_diff_1_this_hit ~= s_diff_calc(1,1)
            %                 warning('S-coordiantes in trajectory 1 do not appear to match distances between points');
            %             end
            
            % Percent along length
            travel = sum((point - sensor_vector_start).^2,2).^0.5;
            percent_along_length = travel/s_diff_calc;
            
            s_coordinate_1_this_hit_interp = ...
                path_1_Station(i_segment_path_1 - 1) + ...
                s_diff_1_this_hit * percent_along_length;
        
            %             if (s_coordinate_1_this_hit_interp ~= s_coordinate_1_this_hit)
            %                 warning('Interpolated and calculated s-coordinate distances did not match. This usually indicates a poorly formed path or a situation where a path loops back onto itself.');
            %             end
            
            % Update the s-coordinates for path 1
            raw_s_coordinates_in_path_1 = [...
                raw_s_coordinates_in_path_1;
                s_coordinate_1_this_hit_interp];
            

            % Interpolate the s-coordinate in 2
            s_diff_2_this_hit = ...
                path_2_Station(path_segments(ith_hit)+1) - ...
                path_2_Station(path_segments(ith_hit));            
            
            % Find where the second point started
            second_point = path_2_XY(path_segments(ith_hit),:);
            second_point_end = path_2_XY(path_segments(ith_hit)+1,:);

            % Percent along length
            travel = sum((point - second_point).^2,2).^0.5;
            segment_length = sum((second_point_end - second_point).^2,2).^0.5;
            if segment_length>0
                percent_along_length = travel/segment_length;
            else
                percent_along_length = 0; % A repeated point
            end

            % Interpolate the s-coordinate
            s_coordinate_2_this_hit_interp = ...
                path_2_Station(path_segments(ith_hit)) + ...
                s_diff_2_this_hit * percent_along_length;
            
            %             % Do they match?
            %             if (s_coordinate_2_this_hit_interp ~= s_coordinate_2_this_hit)
            %                 warning('Interpolated and calculated s-coordinate distances did not match. This usually indicates a poorly formed path or a situation where a path loops back onto itself.');
            %             end
            
            % Update the s-coordinates for path 2
            raw_s_coordinates_in_path_2 = [...
                raw_s_coordinates_in_path_2;
                s_coordinate_2_this_hit_interp];

            
        end % Ends for loop through the points that were "hits"
        
    end % Ends check to see if distance is empty
        
end % Ends looping through segments

% Remove repeats
if ~isempty(raw_intersection_points)
    % USE THIS IF WE HAVE TO USE THE SEGMENT NUMBERS AS OUTPUT.
    % We don't do this yet, but might have a situation where we need to
    % know which segments are intersecting in each path. If that's the
    % case, we'll need the outputs of path_segments_1 and path_segments_2
    %     all_data = [raw_intersection_points ...
    %         raw_s_coordinates_in_path_1 ...
    %         raw_s_coordinates_in_path_2 ...
    %         raw_all_path_segments_1 ...
    %         raw_all_path_segments_2];
    %
    all_data = [raw_intersection_points ...
        raw_s_coordinates_in_path_1 ...
        raw_s_coordinates_in_path_2];
    
    % Keep only the data that is unique, and sort it too
    [cleaned_data,indices_original,~] = unique(all_data,'rows','sorted');
    %  [cleaned_data,~,~] = unique(all_data,'rows','sorted');
    
    % Pull out data
    intersection_points          = cleaned_data(:,1:2);
    s_coordinates_in_path_1 = cleaned_data(:,3);
    s_coordinates_in_path_2 = cleaned_data(:,4);
    all_path_segments_1          = raw_all_path_segments_1(indices_original,1);
    all_path_segments_2          = raw_all_path_segments_2(indices_original,1);

    % If path 1 is 3D, add its height at each point, found from how far the
    % point is along its segment as seen from above. This is done after the
    % sorting, so that heights do not change which points are kept
    if size(path_1,2)==3
        segment_starts  = path_1(all_path_segments_1,:);
        segment_ends    = path_1(all_path_segments_1+1,:);
        segment_lengths = sum((segment_ends(:,1:2) - segment_starts(:,1:2)).^2,2).^0.5;
        fractions       = sum((intersection_points - segment_starts(:,1:2)).^2,2).^0.5./segment_lengths;
        intersection_points = [intersection_points, segment_starts(:,3) + fractions.*(segment_ends(:,3) - segment_starts(:,3))];
    end

    %     % USE THIS IF KEEPING SEGMENT NUMBERS AS OUTPUTS
    %     all_path_segments_1          = cleaned_data(:,5);
    %     all_path_segments_2          = cleaned_data(:,6);
    %
else
    intersection_points          = [];
    s_coordinates_in_path_1 = [];
    s_coordinates_in_path_2 = [];
    all_path_segments_1          = [];
    all_path_segments_2          = [];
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
    
    % Plot the two paths
    clear data
    data{1} = path_1;
    data{2} = path_2;       
    fcn_Path_plotPathsXY(data,figNum);
    
    if ~isempty(intersection_points)
        % Plot the hit points
        plot(intersection_points(:,1),intersection_points(:,2),'ro','Markersize',20,'DisplayName','Intersections');
        
        % Label the points
        for ith_hit = 1:length(intersection_points(:,1))
            text(intersection_points(ith_hit,1),intersection_points(ith_hit,2),sprintf(...
                '%.0d: S1 is %.1f in segment %.0d, S2 is %.1f in segment %.0d',...
                ith_hit, ...
                s_coordinates_in_path_1(ith_hit),...
                all_path_segments_1(ith_hit),...
                s_coordinates_in_path_2(ith_hit),...
                all_path_segments_2(ith_hit)));
        end
        
        
        legend('path 1','path 2','Intersections');
        title(sprintf('%.0d intersections total',length(intersection_points(:,1))));
    else
        legend('path 1','path 2');
        title('No intersections detected');
    end
    
    % % Label the points with distances?
    % for i_point = 1:length(path(:,1))
    %     text(path(i_point,2),path(i_point,3),sprintf('%.2f',distances_point_to_path(i_point)));
    % end
    
    
    
    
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
