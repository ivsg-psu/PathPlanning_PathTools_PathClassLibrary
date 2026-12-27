function [cellArrayOfEqualizedPaths, leastExtensionIndex, bestStartIndex, bestEndIndex] = ...
    fcn_Path_equalizePathLengths(cellArrayOfUnequalPaths,varargin)
% fcn_Path_equalizePathLengths
% given a cell array of paths that are nominally following the same average
% path, extends the starts and ends of arrays of "short" paths such that
% the projection is fully defined for the "longest" path. The longest path
% is the one whose correction lengths - how much must be added to the
% beginning and end - is smallest before corrections are added.
%
% FORMAT: 
%      [cellArrayOfEqualizedPaths, leastExtensionIndex, bestStartIndex, bestEndIndex] = ...
%      fcn_Path_equalizePathLengths(...
%            cellArrayOfUnequalPaths,...
%            (figNum));
%
% INPUTS:
%
%     cellArrayOfUnequalPaths: a cell array of paths, with each path
%     containing Nx2 or Nx3 vectors containing [X, Y] or [X, Y, Z]
%     positions. Note, the value of N may be different for each entry in the
%     cell array. Lengths, extensions and cuts are as seen from above (XY),
%     so roads on different levels, such as on and under a bridge, cannot be
%     told apart.
%
%     (OPTIONAL INPUTS)
%
%     figNum: a figure number to plot results. If set to -1, skips any
%     input checking or debugging, no figures will be generated, and sets
%     up code to maximize speed. As well, if given, this forces the
%     variable types to be displayed as output and as well makes the input
%     check process verbose.
%
% OUTPUTS:
%
%     cellArrayOfEqualizedPaths: a cell array of paths, with each path
%     containing Nx2 vectors containing [X, Y] positions. Note, the value
%     of N may be different for each entry in the cell array. A path given
%     as Nx3 comes back as Nx3, also if others are Nx2. The height of a new
%     end is that of the path itself: where a path is cut, it is the height
%     of the path at the cut. Where a path is extended, the new piece goes
%     straight on with the slope of the segment it extends. If that segment
%     is very short, a small error in its heights gives a steep extension.
%
%     leastExtensionIndex: the index of the path that had the least amount
%     of extension. This is useful to identify which path is likely the
%     best 'reference' to the others.
%
%     bestStartIndex: the index of the path that had the least amount
%     of extension at start. This is useful to identify which path is best
%     to align start values
%
%     bestEndIndex: the index of the path that had the least amount
%     of extension at end. This is useful to identify which path is best
%     to align end values
%
% DEPENDENCIES:
%
%     fcn_DebugTools_checkInputsToFunctions
%     fcn_Path_findOrthogonalHitFromPathToPath
%     fcn_Path_findSensorHitOnWall
%
% EXAMPLES:
%      
%     See the script: 
%     script_test_fcn_Path_equalizePathLengths
%     for a full test suite and demonstration.
%
% This function was written on 2020_11_15 by S. Brennan
% Questions or comments? sbrennan@psu.edu 

% Revision history:
%     
% 2025_06_26  - S. Brennan
% - wrote the code originally
% 2026_12_26 - S. Brennan (drafted with Claude)
% - Fixed paths that must be shortened: they got a new end behind their old
%   % one, so they doubled back. They are now cut at the new end
% - Fixed closed loops, which lost their closing point
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Now takes 3D paths too, which stopped with an error before: the work is
%   % done as seen from above, and the new ends get a height
% - Added a warning if paths do not overlap at all
% - The debug plot's legend says path, not traversal

% TO DO
% (none)

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figNum variable input
% argument (varargin) is given a number of -1, which is not a valid figure
% number.
MAX_NARGIN = 2; % The largest Number of argument inputs to the function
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
        narginchk(1,MAX_NARGIN);

        % Check the cellArrayOfUnequalPaths input
        % fcn_DebugTools_checkInputsToFunctions(cellArrayOfUnequalPaths, 'traversals');

    end
end

% Does user want to show the plots?
flag_do_plots = 0; % Default is to NOT show plots
if (0==flag_max_speed) && (MAX_NARGIN == nargin) 
    temp = varargin{end};
    if ~isempty(temp) % Did the user NOT give an empty figure number?
        figNum = temp;
        flag_do_plots = 1;
    end
end

if flag_do_debug
    fig_debug = 78787; 
end



%% Main code starts here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _       
%  |  \/  |     (_)      
%  | \  / | __ _ _ _ __  
%  | |\/| |/ _` | | '_ \ 
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
% 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Define preliminaries and set up debugging
Npaths = length(cellArrayOfUnequalPaths); % the number of traversals we will be averaging

if flag_do_debug
    figure(fig_debug)
    clf;
    hold on;
    axis equal

    colorsPerData = zeros(Npaths,3);
    for ith_data = 1:Npaths
        h_plot = plot(cellArrayOfUnequalPaths{ith_data}(:,1), cellArrayOfUnequalPaths{ith_data}(:,2),...
            '.-','LineWidth',5,'MarkerSize',20, 'DisplayName',sprintf('Path %.0f',ith_data));
        colorsPerData(ith_data,:) = get(h_plot,'Color');
    end
    legend
end  

% Remove any points that repeat the one just before them. (Points that are
% visited again later, such as the end of a closed loop, are kept.) Only XY is
% compared: from above, two heights at one place are the same point.
goodCellArrayOfUnequalPaths = cell(Npaths,1);
for ith_path = 1:Npaths
    thisPath = cellArrayOfUnequalPaths{ith_path};
    goodCellArrayOfUnequalPaths{ith_path,1} = thisPath([true; any(diff(thisPath(:,1:2),1,1)~=0,2)],:);
end

% Project paths to be exactly as long as the longest one
[cellArrayOfEqualizedEnds, distanceExtendedEnds] = fcn_INTERNAL_extendPaths(goodCellArrayOfUnequalPaths);

if flag_do_debug
    for ith_data = 1:Npaths
        plot(cellArrayOfEqualizedEnds{ith_data}(:,1), cellArrayOfEqualizedEnds{ith_data}(:,2),'.-',...
            'LineWidth',2,'MarkerSize',10,'Color',colorsPerData(ith_data,:)*0.8, 'DisplayName',sprintf('Resampled %.0f',ith_data));
    end
end    

% Flip all the data upside down, so starts become ends
cellArrayOfUnequalStarts = cell(Npaths,1);
for ith_data = 1:Npaths
    cellArrayOfUnequalStarts{ith_data} = flipud(cellArrayOfEqualizedEnds{ith_data});
end

[cellArrayOfEqualizedStarts, distanceExtendedStarts] = fcn_INTERNAL_extendPaths(cellArrayOfUnequalStarts);

% Flip all the data upside down, so starts are at start again
cellArrayOfEqualizedPaths = cell(Npaths,1);
for ith_data = 1:Npaths
    cellArrayOfEqualizedPaths{ith_data} = flipud(cellArrayOfEqualizedStarts{ith_data});
end

if flag_do_debug
    for ith_data = 1:Npaths
        plot(cellArrayOfEqualizedPaths{ith_data}(:,1), cellArrayOfEqualizedPaths{ith_data}(:,2),'.-',...
            'LineWidth',2,'MarkerSize',10,'Color',colorsPerData(ith_data,:)*0.8, 'DisplayName',sprintf('Resampled %.0f',ith_data));
    end
end    

totalExtensions = distanceExtendedStarts + distanceExtendedEnds;
[~,leastExtensionIndex] = min(totalExtensions);
[~,bestStartIndex] = min(distanceExtendedStarts);
[~,bestEndIndex] = min(distanceExtendedEnds);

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
    % plot the final XY result

    % Prep the figure for plotting
    temp_h = figure(figNum);
    flag_rescale_axis = 0;
    if isempty(get(temp_h,'Children'))
        flag_rescale_axis = 1;
    end
    
    % The plot is drawn as seen from above, also for 3D paths
    dimension_of_points = 2;

    % Find size of plotting domain
    allPointsBeingPlotted = [];
    for ith_data = 1:Npaths
        allPointsBeingPlotted = [allPointsBeingPlotted; cellArrayOfUnequalPaths{ith_data}(:,1:2); cellArrayOfEqualizedPaths{ith_data}(:,1:2)]; %#ok<AGROW>
    end
    max_plotValues = max(allPointsBeingPlotted);
    min_plotValues = min(allPointsBeingPlotted);
    sizePlot = max(max_plotValues) - min(min_plotValues);
    nudge = sizePlot*0.006; 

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
        if 1==1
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
    xlabel('X [m]');
    ylabel('Y [m]');

    % Plot the inputs
    colorsPerData = zeros(Npaths,3);
    for ith_data = 1:Npaths
        h_plot = plot(cellArrayOfUnequalPaths{ith_data}(:,1), cellArrayOfUnequalPaths{ith_data}(:,2),...
            '.-','LineWidth',5,'MarkerSize',20, 'DisplayName',sprintf('Path %.0f',ith_data));
        colorsPerData(ith_data,:) = get(h_plot,'Color');
    end

    % Plot the results
    for ith_data = 1:Npaths
        plot(cellArrayOfEqualizedPaths{ith_data}(:,1), cellArrayOfEqualizedPaths{ith_data}(:,2),'.-',...
            'LineWidth',2,'MarkerSize',10,'Color',colorsPerData(ith_data,:)*0.8, 'DisplayName',sprintf('Extended %.0f',ith_data));
    end

    legend;

    % Label the leastExtensionIndex path
    textLocationBestStart    = cellArrayOfEqualizedPaths{bestStartIndex}(1,:);
    textLocationBestEnd    = cellArrayOfEqualizedPaths{bestEndIndex}(end,:);
    textLocationLeastChanged = cellArrayOfEqualizedPaths{leastExtensionIndex}(end,:);
    
    text(textLocationBestStart(1,1)+nudge,textLocationBestStart(1,2),'<-- Best start');
    if bestEndIndex~=leastExtensionIndex
        text(textLocationLeastChanged(1,1)+nudge,textLocationLeastChanged(1,2),'<-- Least changed');
        text(textLocationBestEnd(1,1)+nudge,textLocationBestEnd(1,2),'<-- Best end');
    else
        text(textLocationLeastChanged(1,1)+nudge,textLocationLeastChanged(1,2),'<-- Best end, least changed');
    end
        

end

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file); 
end
end % End of function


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
%% fcn_INTERNAL_getLastPointAndLastVector
function [allEndPositions, allEndVectors] = fcn_INTERNAL_getLastPointAndLastVector(cellArrayOfPaths)
Npaths = length(cellArrayOfPaths); % the number of paths we will be checking
allEndPositions   = nan(Npaths,2); % Initialize variables
allEndVectors     = nan(Npaths,2); % Initialize vectors

for ith_path = 1:Npaths
    allEndPositions(ith_path,:) = cellArrayOfPaths{ith_path}(end,:);
    allEndVectors(ith_path,:)   = cellArrayOfPaths{ith_path}(end,:) - cellArrayOfPaths{ith_path}(end-1,:);
end
end % Ends fcn_INTERNAL_getLastPointAndLastVector

%% fcn_INTERNAL_findMaxTailDistanceDisparity
function longestDistance = fcn_INTERNAL_findMaxTailDistanceDisparity(allEndPositions)
% Finds longest distance from one path's end to another
% note: do the square-root calculation only once at end, rather than at
% every iteration, since this is slow.

Npaths = length(allEndPositions(:,1)); % the number of paths we will be checking

longestDistance = -inf;
for ith_traversal = 1:Npaths
    for jth_traversal = 1:Npaths
        if jth_traversal~=ith_traversal
            testDistance = sum((allEndPositions(jth_traversal,:)-allEndPositions(ith_traversal,:)).^2,2);
            if testDistance>longestDistance
                longestDistance = testDistance;
            end
        end
    end
end
longestDistance = longestDistance^0.5;

end % Ends fcn_INTERNAL_findMaxTailDistanceDisparity

%% fcn_INTERNAL_findPathThatSticksOutMost
function [index_of_longest, flag_ExtendPaths] = fcn_INTERNAL_findPathThatSticksOutMost(cellArrayOfUnequalPaths, longestDistance)

Npaths = length(cellArrayOfUnequalPaths); % the number of paths

% Using the longest distance, see which traversal extends out the
% furthest from the others. This can done by projecting, orthogonally,
% from each traversal's end point and checking if anything was hit,
% using a projection of the longest distance. NOTE: this may not work
% if the trajectories loop back onto each other.

pathIndicesNoHits = zeros(Npaths,1);

allEndPoints = nan(Npaths,2);
for ith_testPath = 1:Npaths
    current_testPath = cellArrayOfUnequalPaths{ith_testPath};    
    current_testPath_Station = fcn_Path_calcPathStation(current_testPath,-1);
    endStation = current_testPath_Station(end);

    % Save endStation in case we need it in future
    allEndPoints(ith_testPath,:) = current_testPath(end,:);

    all_orthogonalProjectionHits = nan(Npaths,1);
    for jth_adjacentPath = 1:Npaths
        if jth_adjacentPath~=ith_testPath

            nearby_path = cellArrayOfUnequalPaths{jth_adjacentPath};            

            % Calculate the closest point and distance on the nearby path
            % FORMAT:
            % [closest_path_point,distances] = ...
            %     fcn_Path_findOrthogonalHitFromPathToPath(stations,...
            %     central_path,nearby_path,...
            %     flag_rounding_type,search_radius,figNum);

            [~, distance] = ...
                fcn_Path_findOrthogonalHitFromPathToPath(endStation,...
                current_testPath,nearby_path,...
                [], longestDistance, -1);

            all_orthogonalProjectionHits(jth_adjacentPath,1) = distance;
        end
    end
    if all(isnan(all_orthogonalProjectionHits))
        pathIndicesNoHits(ith_testPath) = 1;
    end
end
flag_ExtendPaths = pathIndicesNoHits;

index_of_longest = find(pathIndicesNoHits);
flag_calculate_middlemost = 0;
if isempty(index_of_longest)
    flag_calculate_middlemost = 1;
    % warning('on','backtrace');
    % warning('No path found that does not intersect the others. This should not happen');
elseif length(index_of_longest)>1
    flag_calculate_middlemost = 1;
    % warning('on','backtrace');
    % warning('Multiple paths found that stick out beyond all others.');
    % warning('This usually only occurs when paths are severely mis-aligned.');
    % warning('This suggests a poor set of paths used for path averaging.');
    % warning('The first "stick out" path found will be used, path number: %.0f ',index_of_longest(1));
    % warning('but caution should be used in accepting the results.');
end

% Calculate middle-most?
if 1==flag_calculate_middlemost
    meanEndPoint = mean(allEndPoints,1);
    if isempty(index_of_longest)
        % All hit each other
        contenders = (1:Npaths)';
    elseif length(index_of_longest)==Npaths
        % None of them hit each other
        contenders = index_of_longest;
    else
        % Some of them hit, some did not
        contenders = index_of_longest;
    end
    Ncontenders = length(contenders);
    distancesSquaredToMean = sum((allEndPoints(contenders,:)-ones(Ncontenders,1)*meanEndPoint).^2,2);
    [~, closest] = min(distancesSquaredToMean);
    index_of_longest = contenders(closest);
else
    % Force only one index to be kept. This is the typical operation, e.g.
    % one of the segments is longer than all others
    index_of_longest = index_of_longest(1);
    flag_ExtendPaths = ones(Npaths,1); % Force all paths to be extended
end
end % Ends fcn_INTERNAL_findPathThatSticksOutMost

%% fcn_INTERNAL_extendPaths
function [cellArrayOfEqualizedPaths, distanceExtended] = fcn_INTERNAL_extendPaths(cellArrayOfUnequalPaths)

% Where each path must end is decided as seen from above, so with XY only
cellArrayOfXYPaths = cellfun(@(thisPath) thisPath(:,1:2), cellArrayOfUnequalPaths, 'UniformOutput', false);

% Find all the endPoints and endVectors of all the traversals
[allEndPositions, allEndVectors] = fcn_INTERNAL_getLastPointAndLastVector(cellArrayOfXYPaths);

% Find the longest distance from one path's tail to another
longestDistance = fcn_INTERNAL_findMaxTailDistanceDisparity(allEndPositions);
 
% Using the longest distance, see which traversal extends out the
% furthest from the others. 
[index_of_longest, flag_ExtendPaths] = fcn_INTERNAL_findPathThatSticksOutMost(cellArrayOfXYPaths, longestDistance);

% Project paths to be exactly as long as the longest one?

Npaths = length(cellArrayOfUnequalPaths); % the number of traversals we will be averaging

% To do this, we calculate the vector projection of each end point that
% would push the end point to align with the longest
longest_pathPoint = allEndPositions(index_of_longest,:);
longest_pathVector = allEndVectors(index_of_longest,:);
orthoToEnd = longest_pathVector*[0 1; -1 0];

% Intersect each path's ending vector with the orthogonal projection of the
% longest path. 

% We do this with the sensor hit method:
% FORMAT:
%      [distance, location, wall_segment, t, u] = ...
%         fcn_Path_findSensorHitOnWall(...
%         wall_start, wall_end,...
%         sensor_vector_start,sensor_vector_end,...
%         (flag_search_return_type), (flag_search_range_type), ...
%         (tolerance), (figNum))

[~, newEndLocations, wall_segment, ~, ~] = ...
    fcn_Path_findSensorHitOnWall(...
    allEndPositions-allEndVectors, allEndPositions,...
    longest_pathPoint,longest_pathPoint+orthoToEnd,...
    (1), (3), ...
    ([]), (-1));

cellArrayOfEqualizedPaths = cell(Npaths,1);
for ith_wall = 1:Npaths
    this_wall = wall_segment(ith_wall);

    % Does the path already reach past the new end line? If so, cut it where
    % it crosses that line. Adding the new end would make it double back.
    if ith_wall~=index_of_longest
        [cutPath, flag_was_cut] = fcn_INTERNAL_cutAtLine(cellArrayOfUnequalPaths{this_wall}, longest_pathPoint, longest_pathVector);
        if flag_was_cut
            cellArrayOfEqualizedPaths{this_wall} = cutPath;
            newEndLocations(this_wall,:) = cutPath(end,1:2);
            continue
        end
    end

    % The new end of this path, with a height if the path is 3D
    newEnd = fcn_INTERNAL_addHeightToNewEnd(cellArrayOfUnequalPaths{this_wall}, newEndLocations(this_wall,:));

    % Make path longer? or replace end?
    % If flag_ExtendPaths is equal to 1, then we need to make the path
    % longer. If it is equal to 0, we're cutting the path down.
    if 1==flag_ExtendPaths(ith_wall,1)
        % Make path longer
        if ith_wall~=index_of_longest
            cellArrayOfEqualizedPaths{this_wall} = [cellArrayOfUnequalPaths{this_wall}; newEnd];
        else
            % Keep original path
            cellArrayOfEqualizedPaths{this_wall} = cellArrayOfUnequalPaths{this_wall};
        end
    else
        % Replace end
        if ith_wall~=index_of_longest
            cellArrayOfEqualizedPaths{this_wall} = cellArrayOfUnequalPaths{this_wall};
            cellArrayOfEqualizedPaths{this_wall}(end,:) = newEnd;
        else
            % Keep original path
            cellArrayOfEqualizedPaths{this_wall} = cellArrayOfUnequalPaths{this_wall};
        end
    end
end

distanceExtended = sum((allEndPositions-newEndLocations).^2,2).^0.5;
end % Ends fcn_INTERNAL_extendPaths

%% fcn_INTERNAL_addHeightToNewEnd
function newEnd = fcn_INTERNAL_addHeightToNewEnd(path, newEndXY)
% The new end lies on the straight line through the last segment of the path.
% If the path is 3D, adds the height of that line at the new end.
newEnd = newEndXY;
if 3==size(path,2)
    lastVector = path(end,:) - path(end-1,:);

    % How far the new end is past the old one, as a fraction of the length of
    % the last segment, seen from above (negative: before the old end)
    fraction = ((newEndXY-path(end,1:2))*lastVector(1,1:2)')/sum(lastVector(1,1:2).^2);
    newEnd = [newEndXY, path(end,3) + fraction*lastVector(1,3)];
end
end % Ends fcn_INTERNAL_addHeightToNewEnd

%% fcn_INTERNAL_cutAtLine
function [cutPath, flag_was_cut] = fcn_INTERNAL_cutAtLine(path, linePoint, forwardVector)
% If the end of the path is past a line, cuts the path at the place, nearest
% to its end, where it crosses the line. The line goes through linePoint, at
% a right angle to forwardVector. Both are XY. A 3D path is cut as seen from
% above, and gets its own height at the cut.
cutPath = path;
flag_was_cut = false;

% How far each point is ahead of the line (negative: before it)
aheadOfLine = (path(:,1:2)-linePoint)*forwardVector';
if aheadOfLine(end)<=0
    return % The end is not past the line
end

lastPointBefore = find(aheadOfLine<=0,1,'last');
if isempty(lastPointBefore)
    warning('A path lies completely beyond the end of another one. It cannot be cut to the same length, so its new end is behind its old one.');
    return % The path never crosses the line
end
fraction = -aheadOfLine(lastPointBefore)/(aheadOfLine(lastPointBefore+1)-aheadOfLine(lastPointBefore));
crossing = path(lastPointBefore,:) + fraction*(path(lastPointBefore+1,:)-path(lastPointBefore,:));
if fraction>0
    cutPath = [path(1:lastPointBefore,:); crossing];
else
    cutPath = path(1:lastPointBefore,:); % The crossing is a point of the path
end
if length(cutPath(:,1))<2
    cutPath = path; % Too little would be left
    return
end
flag_was_cut = true;
end % Ends fcn_INTERNAL_cutAtLine
