function [path_average, closestXs, closestYs, closestDistances, closestZs] = ...
    fcn_Path_findAveragePath(cellArrayOfPaths,varargin)
% fcn_Path_findAveragePath
% finds the average path of several paths. 
% Obtains average by projecting each input path in a cell array to each
% other, and taking these projected distances and projecting each path
% toward these projected distances. The result is that each path "moves"
% toward each other. After each move, any "kinks" in the path are removed,
% and the path is resampled. The user can define the stationInterval for
% resampling, the maximum number of iterations allowed, and the exit
% tolerance where, if the station length difference from the longest to
% shortest "averaged" path is less than exit_tolerance, the function will
% exit.
%
% As additional outputs, for each point in the path, this function also
% finds the intersection point in other paths via orthogonal projection of
% the final path_average, and saves these points into arrays to denote the
% closest X and Y coordinates, and the distances. These X, Y, and distance
% arrays have M columns, one for each path, and N rows, one for each
% station in the final path_average. If the paths are 3D, so is the average,
% and the closest Z coordinates are given too.
%
% FORMAT:
%     [path_average, closestXs, closestYs, closestDistances, closestZs] = ...
%         fcn_Path_findAveragePath(cellArrayOfPaths,... 
%                 (stationInterval),...
%                 (max_num_iterations),...
%                 (exit_tolerance),...
%                 (averaging_weights),...
%                 (figNum));
%
% INPUTS:
%
%      cellArrayOfPaths: a cell array of paths to be averaged with each
%      other. Each path is a N x 2 or N x 3 set of coordinates
%      representing the [X Y] or [X Y Z] coordinates, in sequence, of a
%      path. The averaging works best if each path starts and stops in
%      approximately the same area and with similar orientations. The paths
%      are averaged as seen from above, so roads on different levels, such
%      as on and under a bridge, cannot be told apart. Heights are averaged
%      only if every path is N x 3 (see path_average).
%
%      (OPTIONAL INPUTS)
%
%      stationInterval: the station distance interval of the resulting
%      average path, in meters. Default is: stationInterval = 1; % units are meters 
%
%      max_num_iterations: an integer to specify the maximum number of
%      iterations to perform in the path averaging, where the solution of
%      the first processing step serves as the starting paths for
%      the second iteration, etc. Usually, convergence occurs
%      within 3 to 10 iterations (the default is 40). Note that, within the
%      function, a debug flag can be set to plot and analyze convergence.
%
%      exit_tolerance: the allowable tolerance to make the looping exit
%      before the max_num_iterations is reached. Default is 0.1 meters.
%
%      averaging_weights: a set of weighted averages to apply to weight
%      the path averaging process. Default is that all paths get weight of
%      1/Npaths where Npaths is the length of cellArrayOfPaths.
%      NOTE: if averaging_weights set to -1, forces code to enter special
%      case where groups of paths are iteratively averaged, rather than all
%      at once. This process takes only 20% of the time as normal averaging
%      for large data sets. However, the results will have more error.
%
%     figNum: a figure number to plot results. If set to -1, skips any
%     input checking or debugging, no figures will be generated, and sets
%     up code to maximize speed. As well, if given, this forces the
%     variable types to be displayed as output and as well makes the input
%     check process verbose.
%
% OUTPUTS:
%
%      path_average: the resulting path representing the average
%      path. Usually, it is decimated at an even spacing which is currently
%      set to 1 meter. The spacing is as seen from above.
%
%      It is N x 2, [X Y], if any path is 2D. If every path is 3D, it is
%      N x 3, [X Y Z], with the same X and Y as for 2D paths. Z is the
%      average of the heights in closestZs, weighted by averaging_weights.
%      Where some of the paths are not found, Z is the average of the
%      others, so it can step up or down where a path starts or ends. Where
%      none is found, Z is interpolated from the nearest average points that
%      have a height (before the first and after the last of these, their
%      height is used). If no path is found anywhere, Z is NaN.
%
%      closestXs:  a N x M vector containing the [X] location of
%      the nearest points at the N average stations projected orthogonally
%      to the M trajectories within cellArrayOfPaths
%
%      closestYs:  a N x M vector containing the [Y] location of
%      the nearest points at the N average stations projected orthogonally
%      to the M trajectories within cellArrayOfPaths
%
%      closestDistancess:  a N x M vector containing the distance of
%      the nearest points at the N average stations projected orthogonally
%      to the M trajectories within cellArrayOfPaths. Note that positive
%      distances are those whose cross product from the
%      reference_trajectory to the intersection is positive, negative
%      distances are in the opposite direction. They are measured as seen
%      from above, also for 3D paths.
%
%      closestZs:  a N x M vector containing the [Z] location, the height,
%      of the same nearest points. Empty if any path is 2D.
%
%      For the last four outputs, a path is searched for up to 10 meters
%      to each side of the average. Where none is found, the values are NaN.
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%      fcn_Path_equalizePathLengths
%      fcn_Path_calcPathStation
%      fcn_Path_convertXY2St
%      fcn_Path_findOrthogonalHitFromPathToPath
%      fcn_Path_cleanPathFromForwardBackwardJogs
%
% EXAMPLES:
%      
%     See the script: 
%     script_test_fcn_Path_findAveragePath
%     for a full test suite and demonstration.
%
% This function was written on 2020_11_15 by S. Brennan
% Questions or comments? sbrennan@psu.edu 

% Revision history:
%     
% 2020_11_15  - S. Brennan
% - wrote the code originally - lots of bugs
% 2020_12_25  - S. Brennan
% - added more comments
% 2021_01_01  - S. Brennan
% - fixed the errors with interpolation
% - fixed the bug with the end point truncating toward start
% 2021_01_06  - S. Brennan
% - added functions for input checking
% 2021_01_07  - S. Brennan
% - deleted unused functions
% - renamed function to reflect the traversal output, not path
% 2021_01_09:  - S. Brennan
% - corrected terminology in comments
% - fixed the input argument notation to be traversals
% 2021_12_27:  - S. Brennan
% - corrected dependencies in comments
% 2022_01_03:  - S. Brennan
% - corrected typos in comments
% - fixed a bug where the Z value is not defined in loop
% 2022_01_06:  - S. Brennan
% - refactored code, added weighted averaging to prevent iteration
%     bouncing
% 2022_01_10:  - S. Brennan
% - shut off debugging commentsclose
% 2024_03_14 - S. Brennan
% - shut off traversal_average.Station calculation as it is giving wrong
% length
% 2025_06_23 - S. Brennan
% - Updated debugging and input checks
% - Added use of fcn_Path_equalizePathLengths to fix lengths
% - Updated the input definition list
% - Full rewrite of the function
% 2025_07_01 - S. Brennan
% - Removed traversal input type and replaced with cell array of paths
% - Renamed function from fcn_Path_findAverageTraversalViaOrthoProjection
% 2025_07_05 - S. Brennan
% - Forced path to have unique values
% - Added averaging weights input and iteration
% - Improved functionalization of code (slightly)
% 2026_12_26 - S. Brennan (drafted with Claude)
% - Fixed closestXs, closestYs and closestDistances, which were always zero
% - Fixed averaging_weights given as a row, which weighted X and Y instead of
%   % the paths
% - Fixed 3D paths, which stopped with an error: their XY is averaged
% 2026_12_27 - S. Brennan (drafted with Claude)
% - 3D paths now give a 3D average; its XY is the same as before
% - Added closestZs as the last output
% 2026_12_27 by S. Brennan (drafted with Claude)
% - Fixed a message: 0 iterations are allowed, negative ones are not

% TO DO
% Need to clean up the code - lots of code "lint"

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figNum variable input
% argument (varargin) is given a number of -1, which is not a valid figure
% number.
MAX_NARGIN = 6; % The largest Number of argument inputs to the function
flag_max_speed = 0;
if (nargin==MAX_NARGIN && isequal(varargin{end},-1))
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

if flag_do_debug
    st = dbstack; %#ok<*UNRCH>
    fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
    debug_figNum = 999978; 
else
    debug_figNum = []; 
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

        % Check the cellArrayOfPaths input
        if ~iscell(cellArrayOfPaths)
            error('cellArrayOfPaths input must be a cell type');
        end
        for ith_cell = 1:length(cellArrayOfPaths)
            fcn_DebugTools_checkInputsToFunctions(cellArrayOfPaths{ith_cell}, 'path2or3D');
        end
    end
end

% Check to see if user wants to specify stationInterval?
stationInterval = 1; % units are meters
if nargin >= 2
    temp = varargin{1};
    if ~isempty(temp)
        stationInterval = temp;
        if  1==flag_check_inputs && stationInterval<=0
            error('stationInterval must be greater than zero');
        end
    end
end

% Check to see if the number of iterations was specified?
max_num_iterations = 40;  % the default number of iteration to find the average path 
if nargin >= 3
    temp = varargin{2};
    if ~isempty(temp)
        max_num_iterations = temp+1;
        if 1==flag_check_inputs && max_num_iterations<1
            error('Number of iterations must not be negative');
        end
    end
end

% Check to see if user wants to specify exit_tolerance?
exit_tolerance = 0.1;
if nargin>=4
    temp = varargin{3};
    if ~isempty(temp)
        exit_tolerance = temp;
        if 1==flag_check_inputs && exit_tolerance <= 0
            error('exit_tolerance must be greater than zero');
        end
    end
end

% Check to see if user wants to specify averaging_weights?
averaging_weights = [];
flag_solveIteratively = 0;
if nargin>=5
    temp = varargin{4};
    if ~isempty(temp)
        averaging_weights = temp;
        if averaging_weights == -1
            flag_solveIteratively = 1;
        else
            if 1==flag_check_inputs && (length(averaging_weights)~=length(cellArrayOfPaths))
                error('averaging_weights must have same length as paths');
            end
            averaging_weights = averaging_weights(:); % Rows work as columns do
        end
    end
end
if isempty(averaging_weights)
    averaging_weights = ones(length(cellArrayOfPaths),1)*(1/length(cellArrayOfPaths));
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

% Set decimation interval and averaging type
Npaths = length(cellArrayOfPaths); % the number of paths we will be averaging

% The averaging is done as seen from above, so only XY is used. The paths as
% given are kept to find the heights at the end, if every path has them.
cellArrayOfGivenPaths = cellArrayOfPaths;
flag_all_paths_are_3D = all(cellfun(@(thisPath) 3==size(thisPath,2), cellArrayOfPaths),'all');
for ith_path = 1:Npaths
    cellArrayOfPaths{ith_path} = cellArrayOfPaths{ith_path}(:,1:2);
end

% Set up debug figure by plotting the inputs
if flag_do_debug
    figure(debug_figNum)
    clf;
    hold on;
    axis equal

    colorsPerData = zeros(Npaths,3);
    for ith_path = 1:Npaths
        h_plot = plot(cellArrayOfPaths{ith_path}(:,1),cellArrayOfPaths{ith_path}(:,2),'.-','LineWidth',5,'MarkerSize',20, 'DisplayName',sprintf('Path %.0f',ith_path));
        colorsPerData(ith_path,:) = get(h_plot,'Color');
        set(h_plot,'Color',(colorsPerData(ith_path,:)*0.4 + 0.6*[1 1 1]))
    end

    h_StartStop(1) = plot(nan, nan,'.',...
            'LineWidth',2,'MarkerSize',30,'Color',[0 1 0], 'DisplayName',sprintf('Locked Start'));
    h_StartStop(2) = plot(nan, nan,'.',...
            'LineWidth',2,'MarkerSize',30,'Color',[1 0 0], 'DisplayName',sprintf('Locked End'));

    h_updatedPlots = zeros(Npaths,1);
    for ith_path = 1:Npaths
        h_updatedPlots(ith_path,1) = plot(nan, nan,'.-',...
            'LineWidth',2,'MarkerSize',10,'Color',colorsPerData(ith_path,:)*0.8, 'DisplayName',sprintf('Resampled %.0f',ith_path));
    end

    legend
else
    h_StartStop = [];
    h_updatedPlots = [];
end  

%% Make sure all paths start/stop alongside each other
% As well, grab index of the one that requires least modification

% FORMAT: 
%      [cellArrayOfEqualizedPaths, leastExtensionIndex, bestStartIndex, bestEndIndex] = ...
%      fcn_Path_equalizePathLengths(...
%            cellArrayOfUnequalPaths,...
%            (figNum));
[cellArrayOfEqualizedPaths, ~, ~, ~] = fcn_Path_equalizePathLengths(cellArrayOfPaths,(-1));


%% Perform iterations to seek an average path
if 0==flag_solveIteratively
    % This does not iterate, but does all path options at once. This is
    % very slow as it is an N^3 operation
    path_average = fcn_INTERNAL_iterateTowardAverage( ...
        cellArrayOfEqualizedPaths, ...
        stationInterval, ...
        max_num_iterations, exit_tolerance, ...
        averaging_weights, flag_do_plots, flag_do_debug, debug_figNum, h_StartStop, h_updatedPlots);
else
    % This averages the paths iteratively. It's about 4 times faster than
    % the above method, but not very accurate in situations where path
    % changes (curves, jogs, etc.). This is a good first method to try, and
    % future work may figure out ways to integrate both.
    if flag_do_debug
        for ith_path = 1:Npaths
            set(h_updatedPlots(ith_path,1),'Xdata',nan,'Ydata',nan);
        end
    end
    path_average = cellArrayOfEqualizedPaths{1};
    for ith_dataSet = 2:length(cellArrayOfEqualizedPaths)
        if flag_do_plots
            fprintf(1,'\n ITERATING on path: %.0d\n', ith_dataSet);
            title(sprintf('ITERATING on path: %.0d\n', ith_dataSet));
        end
        weightedPaths = cell(2,1);
        weightedPaths{1,1} = path_average;
        weightedPaths{2,1} = cellArrayOfEqualizedPaths{ith_dataSet};
        weights = [(ith_dataSet-1)/ith_dataSet;  1/ith_dataSet];
        path_average = fcn_INTERNAL_iterateTowardAverage( ...
            weightedPaths, ...
            stationInterval, ...
            max_num_iterations, exit_tolerance, ...
            weights, flag_do_plots, flag_do_debug, debug_figNum,h_StartStop, h_updatedPlots);

    end
end

% Find where each path is, looking straight sideways from each point of the
% average. This takes time, so it is only done if the outputs are used, or if
% they are needed for the heights of a 3D average.
closestZs = []; % Stays empty if any path is 2D
if nargout>1 || flag_all_paths_are_3D
    searchDistance = 10; % meters, to each side
    flag_rounding_type = 3; % At a corner, look along the average direction
    averageStations = fcn_Path_calcPathStation(path_average,-1);
    NaverageStations = length(averageStations);
    closestXs = nan(NaverageStations,Npaths);
    closestYs = nan(NaverageStations,Npaths);
    closestDistances = nan(NaverageStations,Npaths);
    if flag_all_paths_are_3D
        closestZs = nan(NaverageStations,Npaths);
    end
    for ith_path = 1:Npaths
        % The search is done as seen from above. The points found on a 3D
        % path also have its height there, in a third column.
        [closestPoints, closestDistances(:,ith_path)] = ...
            fcn_Path_findOrthogonalHitFromPathToPath(averageStations, path_average, ...
            cellArrayOfGivenPaths{ith_path}, flag_rounding_type, searchDistance, -1);
        closestXs(:,ith_path) = closestPoints(:,1);
        closestYs(:,ith_path) = closestPoints(:,2);
        if flag_all_paths_are_3D
            closestZs(:,ith_path) = closestPoints(:,3);
        end
    end

    % Give the average its heights
    if flag_all_paths_are_3D
        averageZ = fcn_INTERNAL_averageHeights(closestZs, averaging_weights, averageStations);
        path_average = [path_average, averageZ];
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
    allPointsBeingPlotted = cellArrayOfEqualizedPaths{1};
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
    for ith_path = 1:Npaths
        h_plot = plot(cellArrayOfPaths{ith_path}(:,1),cellArrayOfPaths{ith_path}(:,2),'.-','LineWidth',5,'MarkerSize',20, 'DisplayName',sprintf('Path %.0f',ith_path));
        colorsPerData(ith_path,:) = get(h_plot,'Color');
        set(h_plot,'Color',(colorsPerData(ith_path,:)*0.4 + 0.6*[1 1 1]))
    end

    % Plot the average
    plot(path_average(:,1), path_average(:,2),'.-',...
             'LineWidth',2,'MarkerSize',10,'Color',colorsPerData(1,:)*0.8, 'DisplayName',sprintf('Average from path %.0f',1));

    % h_updatedPlots = zeros(Npaths,1);
    % for ith_path = 1:Npaths
    %     h_updatedPlots(ith_path,1) = plot(cellArrayOfEquidistantPaths{ith_path}(:,1), cellArrayOfEquidistantPaths{ith_path}(:,2),'.-',...
    %         'LineWidth',2,'MarkerSize',10,'Color',colorsPerData(ith_path,:)*0.8, 'DisplayName',sprintf('Resampled %.0f',ith_path));
    % end

    legend
   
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

%% fcn_INTERNAL_averageHeights
function averageZ = fcn_INTERNAL_averageHeights(closestZs, averaging_weights, averageStations)
% Averages the heights of the paths at each point of the average path. Each
% row of closestZs is one point, each column one path (NaN: path not found).

if isequal(averaging_weights,-1)
    % The paths were averaged one after the other. They all count the same.
    averaging_weights = ones(size(closestZs,2),1);
end

% Paths that are not found get no weight. Dividing by the sum of the weights
% that are left gives the average of the paths that are found.
flag_found = ~isnan(closestZs);
heights = closestZs;
heights(~flag_found) = 0;
averageZ = (heights*averaging_weights)./(flag_found*averaging_weights);

% Where no path is found, the line above gives 0/0, which is NaN. Fill these
% in from the neighbors.
if any(isnan(averageZ))
    averageZ = fillmissing(averageZ,'linear','SamplePoints',averageStations,'EndValues','nearest');
end
end % Ends fcn_INTERNAL_averageHeights

%% fcn_INTERNAL_calcStationError
function stationError = fcn_INTERNAL_calcStationError(cellArrayOfEquidistantStations)
Npaths = length(cellArrayOfEquidistantStations);

% Calculate the total error via station variation at end of each array
finalStations = zeros(Npaths,1);
for ith_path = 1:Npaths
    finalStations(ith_path,1) = cellArrayOfEquidistantStations{ith_path}(end,1);
end
stationError = max(finalStations) - min(finalStations);

end % Ends fcn_INTERNAL_calcStationError

%% fcn_INTERNAL_findTransverseDistances
function [distanceMatrix, allDistances] = fcn_INTERNAL_findTransverseDistances(reference_path, cellArrayOfPaths)
Npaths = length(cellArrayOfPaths);
allDistances = cell(Npaths,1);
for jth_path = 1:Npaths
    % FORMAT:
    %    St_points = fcn_Path_convertXY2St(referencePath,XY_points,...
    %    (flag_rounding_type), (figNum));
    St_points = fcn_Path_convertXY2St(reference_path,cellArrayOfPaths{jth_path},...
        ([]), (-1));
    allDistances{jth_path} = real(St_points(:,2));
end
distanceMatrix = cell2mat(allDistances);
end % Ends fcn_INTERNAL_findTransverseDistances  cellArrayOfPaths

%% fcn_INTERNAL_resamplePaths
function [cellArrayOfEquidistantPaths, cellArrayOfEquidistantStations] = fcn_INTERNAL_resamplePaths(cellArrayOfEqualizedPaths, interval)

% Find the station values for each path
cellArrayOfEqualizedStations = fcn_Path_calcPathStation(cellArrayOfEqualizedPaths,-1);

% cellArrayOfEquidistantStations = cellArrayOfEqualizedStations;
% cellArrayOfEquidistantPaths    = cellArrayOfEqualizedPaths;

Npaths = length(cellArrayOfEqualizedPaths);

% Sets up all the paths to have user-defined station interval
cellArrayOfEquidistantPaths = cell(Npaths,1);
cellArrayOfEquidistantStations = cell(Npaths,1);
for ith_path = 1:Npaths
    % What X, Y, and Station values do we have?
    current_X = cellArrayOfEqualizedPaths{ith_path}(:,1);
    current_Y = cellArrayOfEqualizedPaths{ith_path}(:,2);
    current_Station = cellArrayOfEqualizedStations{ith_path};
    current_StationEnd = current_Station(end);

    % Define the stations we want
    reference_station_points    = (0:interval:current_StationEnd)';
    if ~isequal(reference_station_points(end),current_StationEnd)
        longer_reference_station_points    = [reference_station_points; current_StationEnd];
    else
        longer_reference_station_points = reference_station_points;
    end

    % Find X and Y points at wanted stations
    interp_X       = interp1(current_Station,current_X,longer_reference_station_points,'linear','extrap');
    interp_Y       = interp1(current_Station,current_Y,longer_reference_station_points,'linear','extrap');

    % Save results
    cellArrayOfEquidistantPaths{ith_path} = [interp_X, interp_Y];
    cellArrayOfEquidistantStations{ith_path} = longer_reference_station_points;


end
end % fcn_INTERNAL_resamplePaths

%% fcn_INTERNAL_calculateApproximateStationEquivalence
function [cellArrayOfPercentStations, longestStation] = fcn_INTERNAL_calculateApproximateStationEquivalence(cellArrayOfStations)
% Produces a station cell array such that all the input stations have the
% same total path length (unit length)
flag_doDebug = 0;
if 1==flag_doDebug
    figure(48484);
    clf;
    hold on;
end

Npaths = length(cellArrayOfStations);
cellArrayOfPercentStations = cell(Npaths,1);
longestStation = -inf; % Initialize longest path value
for ith_path = 1:Npaths

    % Normalize the path
    cellArrayOfPercentStations{ith_path,1} = cellArrayOfStations{ith_path}./cellArrayOfStations{ith_path}(end,1);

    % Save longest path
    if cellArrayOfStations{ith_path}(end,1)>longestStation
        longestStation = cellArrayOfStations{ith_path}(end,1);
    end
    if 1==flag_doDebug
        figure(48484);
        subplot(2,1,1);
        hold on;
        plot(cellArrayOfStations{ith_path},'-');
        subplot(2,1,2);
        hold on;
        plot(cellArrayOfPercentStations{ith_path},'-');

    end
end

end % Ends fcn_INTERNAL_calculateApproximateStationEquivalence

%% fcn_INTERNAL_findTransverseDistancesAlongStation
function allTransverseDistances = fcn_INTERNAL_findTransverseDistancesAlongStation(cellArrayOfInputPaths, cellArrayOfPercentStations)
Npaths = length(cellArrayOfInputPaths);

% allTransverseDistances is a cell array organized by the "measured" path
% index. Each cell contains NstationsxNpath vectors, where Nstation is the
% number of stations in the "measured" path, and the columns represent each of
% the "from" reference locations. For example, if path 2 is measured as
% distances relative to each of the paths 1, 2, 3, then the results appear
% in cell{2,1} in columns 1, 2, and 3 respectively.

flag_doDebug = 0;
if 1==flag_doDebug
    figure(23457);
    clf;
    hold on;
    axis equal;

    colorsPerData = zeros(Npaths,3);
    h_plotsLocalSearch = zeros(Npaths,1);
    h_plotsLocalReference = zeros(Npaths,1);

    for ith_path = 1:Npaths
        h_plot = plot(cellArrayOfInputPaths{ith_path}(:,1),cellArrayOfInputPaths{ith_path}(:,2),'.-',...
            'LineWidth',5,'MarkerSize',20, 'DisplayName',sprintf('Path %.0f',ith_path));
        colorsPerData(ith_path,:) = get(h_plot,'Color');
        set(h_plot,'Color',(colorsPerData(ith_path,:)*0.4 + 0.6*[1 1 1]))
        
        h_plot = plot(cellArrayOfInputPaths{ith_path}(:,1),cellArrayOfInputPaths{ith_path}(:,2),'.-',...
            'LineWidth',2,'MarkerSize',20, 'DisplayName',sprintf('Focused %.0f',ith_path),'Color',colorsPerData(ith_path,:));
        h_plotsLocalSearch(ith_path,1) = h_plot;

        h_plot = plot(cellArrayOfInputPaths{ith_path}(:,1),cellArrayOfInputPaths{ith_path}(:,2),'-',...
            'LineWidth',1,'MarkerSize',20, 'DisplayName',sprintf('Reference %.0f',ith_path),'Color',colorsPerData(ith_path,:)*0.8);
        h_plotsLocalReference(ith_path,1) = h_plot;
    end

    legend

end

% Find the variation in station distances
allStations = cell2mat(cellArrayOfPercentStations);
stationDifference = diff(allStations);
stationDifference = stationDifference(stationDifference>0);
maxDifference = max(stationDifference);
percentStationRange = 2*maxDifference;

% Initialize distances
allTransverseDistances = cell(Npaths,1);
for ith_path = 1:Npaths
    allTransverseDistances{ith_path,1} = cellArrayOfPercentStations{ith_path}*nan(1,Npaths);
end

stationSteps = (0:percentStationRange:1)';

for jth_station = 1:length(stationSteps)
    thisStation = stationSteps(jth_station);
    startSearch = max(0,thisStation);
    endSearch   = min(1,thisStation+percentStationRange);

    % Fill in search areas for all paths, relative to this start and end
    % station. NOTE: the local reference paths must be larger than this
    % start/end cycle, otherwise it's possible for the hit to be "missed"
    cellArrayOfSearchableAreas = cell(Npaths,1);
    cellArrayOfSearchableIndices = cell(Npaths,1);
    cellArrayOfLocalReferencePath = cell(Npaths,1);

    extendedStartSearch = max(0,thisStation-5*percentStationRange);
    extendedEndSearch = min(1,thisStation+5*percentStationRange);

    for ith_path = 1:Npaths
        thisPath = cellArrayOfInputPaths{ith_path};

        searchStations = cellArrayOfPercentStations{ith_path,1};
        indicesGood = find((searchStations>=startSearch) .* (searchStations<=endSearch));
        cellArrayOfSearchableIndices{ith_path,1} = indicesGood;
        goodPath = thisPath(indicesGood,:); 
        cellArrayOfSearchableAreas{ith_path,1} = goodPath;

        % Find the extended references
        indicesGood = find((searchStations>=extendedStartSearch) .* (searchStations<=extendedEndSearch));
        goodPath = thisPath(indicesGood,:); %#ok<FNDSB>
        cellArrayOfLocalReferencePath{ith_path,1} = goodPath;
    
    end

    if 1==flag_doDebug
        figure(23457);
        for ith_path = 1:Npaths
            set(h_plotsLocalSearch(ith_path,1),'XData',cellArrayOfSearchableAreas{ith_path,1}(:,1),'YData',cellArrayOfSearchableAreas{ith_path,1}(:,2));
            set(h_plotsLocalReference(ith_path,1),'XData',cellArrayOfLocalReferencePath{ith_path,1}(:,1),'YData',cellArrayOfLocalReferencePath{ith_path,1}(:,2));
            pause(0.01);
        end
    end

    % For each path, project from reference orthogonally to the others
    % The allTransverseDistances array is organized as
    % (referenceIndex,toIndex)

    % Loop through each reference path, saving the distances of each of the
    % OTHER paths relative to this reference.
    for ith_pathReference = 1:Npaths
        % Find distance from this path to the others
        [~, tDistance] = fcn_INTERNAL_findTransverseDistances(cellArrayOfLocalReferencePath{ith_pathReference}, cellArrayOfSearchableAreas);

        % Save results of each of the others
        % allTransverseDistances is a cell array organized by the "measured" path
        % index. Each cell contains NstationsxNpath vectors, where Nstation is the
        % number of stations in the "measured" path, and the columns represent each of
        % the "from" reference locations. For example, if path 2 is measured as
        % distances relative to each of the paths 1, 2, 3, then the results appear
        % in cell{2,1} in columns 1, 2, and 3 respectively.
        for jth_targetPath = 1:Npaths
            indicesSearched = cellArrayOfSearchableIndices{jth_targetPath};
            allTransverseDistances{jth_targetPath}(indicesSearched, ith_pathReference) = tDistance{jth_targetPath};
        end
    end
end

end % Ends fcn_INTERNAL_findTransverseDistancesAlongStation

%% 
function path_average = fcn_INTERNAL_iterateTowardAverage( ...
    cellArrayOfEqualizedPaths, ...
    stationInterval, ...
    max_num_iterations, exit_tolerance, ...
    averaging_weights, flag_do_plots, flag_do_debug, debug_figNum, h_StartStop, h_updatedPlots)


% Perform iterations to seek an average path
% * Project from the reference path to nearby trajectories to find projections
% * Average projections to find new average path. 
% * Clean up average and store results for next iteration or exit

Npaths = length(cellArrayOfEqualizedPaths);

%%%%
% Find locked start/end points
allStarts = nan(Npaths,2);
allEnds   = nan(Npaths,2);
for ith_path = 1:Npaths
    allStarts(ith_path,:) = cellArrayOfEqualizedPaths{ith_path}(1,:);
    allEnds(ith_path,:)   = cellArrayOfEqualizedPaths{ith_path}(end,:);
end

lockedStart = sum(averaging_weights.*allStarts,1);
lockedEnd   = sum(averaging_weights.*allEnds,1);

if flag_do_debug
   set(h_StartStop(1),'Xdata',lockedStart(1,1), 'Ydata', lockedStart(1,2));
   set(h_StartStop(2),'Xdata',lockedEnd(1,1), 'Ydata', lockedEnd(1,2));
end  


%%%%% 
% Set up all the paths to have same station interval
[cellArrayOfEquidistantPaths, cellArrayOfEquidistantStations] = fcn_INTERNAL_resamplePaths(cellArrayOfEqualizedPaths, stationInterval); 

if flag_do_debug
    figure(debug_figNum)
    for ith_path = 1:Npaths
        set(h_updatedPlots(ith_path,1),'Xdata',cellArrayOfEquidistantPaths{ith_path}(:,1),'Ydata',cellArrayOfEquidistantPaths{ith_path}(:,2));
    end
end    


%%%%% 
% Find approximate equivalence in station distances
[cellArrayOfPercentStations, ~] = fcn_INTERNAL_calculateApproximateStationEquivalence(cellArrayOfEquidistantStations);


stationError = nan(max_num_iterations, 1);
stationError(1,1) = fcn_INTERNAL_calcStationError(cellArrayOfEquidistantStations);

% Initialize variables to hold results
averagePathForPlotting = cell(max_num_iterations,Npaths);
% Set iteration 1 values
for ith_path = 1:Npaths
    averagePathForPlotting{1,ith_path} = cellArrayOfEquidistantPaths{ith_path};
end

% Start iterations - at each iteration, find orthogonal projections,
% average results, then recalculate the reference traversal
for ith_iteration =2:max_num_iterations 

    % Show user what we are doing?        
    if flag_do_plots
        fprintf(1,'Averaging paths via iteration: %.0d / %.0d \n',ith_iteration,max_num_iterations);
        fprintf(1,'\t Previous station error: %.4f  \n',stationError(ith_iteration-1,1));    
        % fprintf(1,'\tOld search radius: %.2f  \n',search_radius);
    end
    
    %% For each path, project from reference orthogonally to the others
    % The allTransverseDistances array is organized as
    % (referenceIndex,toIndex)
    allTransverseDistances = fcn_INTERNAL_findTransverseDistancesAlongStation(cellArrayOfEquidistantPaths, cellArrayOfPercentStations);


    %% Sum the corrections
    pathCorrections = cell(Npaths,1);
    for ith_referencePath = 1:Npaths
        for jth_targetPath = 1:Npaths
            if jth_targetPath == 1
                pathCorrections{ith_referencePath,1} = -averaging_weights(jth_targetPath) .* allTransverseDistances{ith_referencePath}(:,jth_targetPath);
            else
                pathCorrections{ith_referencePath,1} = pathCorrections{ith_referencePath,1} - averaging_weights(jth_targetPath) .* allTransverseDistances{ith_referencePath}(:,jth_targetPath);
             end
        end
    end

    %% Update each path
    newPaths = cell(Npaths,1);
    for ith_path = 1:Npaths
        thisPath = cellArrayOfEquidistantPaths{ith_path};
        thisCorrection = pathCorrections{ith_path,1};
        orthoProjectionVectors = diff(thisPath,1,1)*[0 1; -1 0];
        mag_orthoProjectionVectors = sum(orthoProjectionVectors.^2,2).^0.5;
        unit_orthoProjectionVectors = orthoProjectionVectors./mag_orthoProjectionVectors;

        updatedPath = [lockedStart; thisPath(2:end-1,:)+thisCorrection(2:end-1,:).*unit_orthoProjectionVectors(1:end-1,:); lockedEnd];
        newPaths{ith_path,1} = updatedPath;

        if flag_do_debug
            set(h_updatedPlots(ith_path,1),'Xdata',updatedPath(:,1),'Ydata',updatedPath(:,2));
            pause(0.02);
        end
    end


    %% Call a special function to remove back-tracking behavior
    % Sometimes averaging can produce results that bounce forward and
    % backward. This function removes these "jumps"
    newPathsNoJogs = cell(Npaths,1);
    for ith_path = 1:Npaths
        rawPath = newPaths{ith_path,1};
        rawPathNoJogs = fcn_Path_cleanPathFromForwardBackwardJogs(rawPath, [], -1);
        newPathsNoJogs{ith_path,1} = rawPathNoJogs;
        if flag_do_debug
            set(h_updatedPlots(ith_path,1),'Xdata',rawPathNoJogs(:,1),'Ydata',rawPathNoJogs(:,2));
        end
    end
    
    
    %% Set up all the paths to have same station interval
    [cellArrayOfEquidistantPaths, cellArrayOfEquidistantStations] = fcn_INTERNAL_resamplePaths(newPathsNoJogs, stationInterval);

    % Find approximate equivalence in station distances
    [cellArrayOfPercentStations, ~] = fcn_INTERNAL_calculateApproximateStationEquivalence(cellArrayOfEquidistantStations);

    % Save results (for later plotting)
    for ith_path = 1:Npaths
        averagePathForPlotting{ith_iteration,ith_path} = cellArrayOfEquidistantPaths{ith_path};
    end

    if flag_do_debug
        for ith_path = 1:Npaths
            finalPath = cellArrayOfEquidistantPaths{ith_path};
            set(h_updatedPlots(ith_path,1),'Xdata',finalPath(:,1),'Ydata',finalPath(:,2));
        end
    end
    
    % Calculate the station error between the paths
    stationError(ith_iteration,1) = fcn_INTERNAL_calcStationError(cellArrayOfEquidistantStations);
    
    % Show results?
    if flag_do_plots
        fprintf(1,'\t Station differences from iteration %.0d to %.0d: %.3f \n',ith_iteration-1, ith_iteration,stationError(ith_iteration,1));
    end

    if exit_tolerance>stationError(ith_iteration,1)
        if flag_do_plots
            fprintf(1,'\t Station differences from iteration %.0d to %.0d: %.3f, this meets tolerance of: %.4f \n',ith_iteration-1, ith_iteration,stationError(ith_iteration,1), exit_tolerance);
        end
        break;
    end

end

lastIteration = find(isnan(stationError),1)-1;
if isempty(lastIteration)
    lastIteration = max_num_iterations;
end

% Use final average path to define "true" s-coordinates of the original trajectories, using projection
path_average = cellArrayOfEquidistantPaths{1};


if 1==0 % flag_do_debug
    % Plot the path convergence
    figure(debug_figNum);
    goodAxis = axis;

    figure(2255);
    clf;
    hold on;
    axis(goodAxis);
    xlabel('X [m]')
    ylabel('Y [m]')

    % Plot the inputs
    colorsPerData = zeros(Npaths,3);
    for ith_path = 1:Npaths
        h_plot = plot(cellArrayOfEqualizedPaths{ith_path}(:,1),cellArrayOfEqualizedPaths{ith_path}(:,2),'.-','LineWidth',5,'MarkerSize',20, 'DisplayName',sprintf('Path %.0f',ith_path));
        colorsPerData(ith_path,:) = get(h_plot,'Color');
        set(h_plot,'Color',(colorsPerData(ith_path,:)*0.4 + 0.6*[1 1 1]))
    end

    % Plot the results to create handles
    h_updatedPlots = zeros(Npaths,1);
    for ith_path = 1:Npaths
        h_updatedPlots(ith_path,1) = plot(cellArrayOfEquidistantPaths{ith_path}(:,1), cellArrayOfEquidistantPaths{ith_path}(:,2),'.-',...
            'LineWidth',2,'MarkerSize',10,'Color',colorsPerData(ith_path,:)*0.8, 'DisplayName',sprintf('Resampled %.0f',ith_path));
    end

    % Animate the results
    for ith_iteration = 1:lastIteration
        title(sprintf('Iteration %.0d of %.0d',ith_iteration,ith_iteration));

        for ith_path = 1:Npaths
            finalPath = averagePathForPlotting{ith_iteration,ith_path};
            set(h_updatedPlots(ith_path,1),'Xdata',finalPath(:,1),'Ydata',finalPath(:,2));
        end
        drawnow;
        pause(0.1);
    end

    % % Plot the error convergence
    % figure(2233);
    % clf;
    % hold on;
    % xlabel('Index')
    % ylabel('Position change between iterations [m]')
    % for ith_iteration = 1:length(iteration_error_X)
    %     title(sprintf('Iteration %.0d of %.0d',ith_iteration,length(iteration_error_X)));
    %     plot(total_error{ith_iteration});
    %     pause(0.1);
    % end
    %

    % Plot the error convergence
    figure(2244);
    clf;

    semilogy(1:length(stationError),stationError,'.-','Markersize',30);
    xlabel('Iteration')
    ylabel('Change in total station')
    grid on

end

end


