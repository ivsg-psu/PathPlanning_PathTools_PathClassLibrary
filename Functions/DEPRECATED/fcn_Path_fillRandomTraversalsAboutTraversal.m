function random_traversals = fcn_Path_fillRandomTraversalsAboutTraversal(reference_traversal, varargin)

MATLABFLAG_PATH_FLAG_WARN_FILLRANDOMTRAVERSALS = getenv("MATLABFLAG_PATH_FLAG_WARN_FILLRANDOMTRAVERSALS");

if isempty(MATLABFLAG_PATH_FLAG_WARN_FILLRANDOMTRAVERSALS)

    warning('on','backtrace');
    warning(['The function fcn_Path_fillRandomTraversalsAboutTraversal is being deprecated. ' ...
        'Please use fcn_Path_fillRandomPathsAboutPath instead.']);


    setenv('MATLABFLAG_PATH_FLAG_WARN_FILLRANDOMTRAVERSALS','1');
end

% fcn_Path_fillRandomTraversalsAboutTraversal
% fills in random traversals about a reference traversal. Points are
% generated via orthogonal projection using random normal distribution with
% either a default variance or optional user-defined variance. The station
% points can also be user-specified as randomly distributed uniformly, or
% default to the station points in the reference_traversal if no optional
% inputs are given. The first and last stations are forced to be the same
% as the reference_traversal to prevent the route from randomly becoming
% shorter with repeated calls to this function.
%
% FORMAT:
%
%      random_traversals = ...
%      fcn_Path_fillRandomTraversalsAboutTraversal(...
%            reference_traversal,...
%            (std_deviation),...
%            (num_trajectories),...
%            (num_points),...
%            (flag_generate_random_stations),...
%            (spatial_smoothness),...
%            (figNum));
%
% INPUTS:
%
%      reference_traversal: the traversal that is being used for randomly
%      generating all the other traversals
%
%      (OPTIONAL INPUTS)
%
%      std_deviation: a positive value representing the standard deviation
%      to use in calculating the deviation distance (default is to use the
%      variance in angles along the reference_traversal multiplied by the
%      average segment length in the reference traversal)
%
%      num_trajectories: an integer to specify how many trajectories to
%      generate. (default is 1)
%
%      num_points: an integer to specify the number of points to produce in
%      each random trajectory. (default is same as the reference_trajectory)
%      Note: num_points is not used if flag_generate_random_stations is
%      equal to 0, as this flag forces the station points and their number
%      to match the reference.
%
%      flag_generate_random_stations: a flag to specify whether or not to
%      use random stations along the reference trajectory. Options include:
%            1: Use random station distances (default)
%            0: Use the station distances projected at vertices of the
%            reference traversal
%
%      spatial_smoothness: a distance that sets how smooth the random
%      swerving is. Swerves shorter than about 4 times this distance are
%      increasingly rare. For example: if the spatial smoothness is 20
%      meters, then swerves shorter than about 80 meters (from one side to
%      the other and back) would be increasingly rare. This smoothness is implemented via a zero-phase
%      filtering of the random output that maintains the desired standard
%      deviation. Default value is 40 meters. Note: if the reference
%      trajectory is too corsely sampled for a desired spatial smoothness,
%      a warning will be given.
%
%     figNum: a figure number to plot results. If set to -1, skips any
%     input checking or debugging, no figures will be generated, and sets
%     up code to maximize speed. As well, if given, this forces the
%     variable types to be displayed as output and as well makes the input
%     check process verbose.
%
% OUTPUTS:
%
%      random_trajectories: a structure containing the resulting traversals
%      that are randomly generated about the reference_traversal
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%      fcn_Path_calcSingleTraversalStandardDeviation
%      fcn_Path_findOrthogonalTraversalVectorsAtStations
%      fcn_Path_convertPathToTraversalStructure
%      fcn_Path_plotTraversalsXY
%
% EXAMPLES:
%
%     See the script: script_test_fcn_Path_fillRandomTraversalsAboutTraversal
%     for a full test suite.
%
% This function was written on 2021_01_03 by S. Brennan
% Questions or comments? sbrennan@psu.edu

% Revision history:
% 2021_01_03:
% - wrote the code originally
% 2021_01_07
% - added functionalized input checking
% - fixed typos in comments, plotting at end
% 2021_01_09
% - fixed function calls that were misnamed due to class edits
% - updated dependencies
% 2025_06_23 - S. Brennan
% - Updated debugging and input checks
% 2026_12_26 - S. Brennan (drafted with Claude)
% - Fixed straight references, which gave NaN with the default deviation
% - Fixed errors for references of 6 points or fewer (not smoothed), and for
%   % num_points given with flag_generate_random_stations = 0
% - Fixed the hooks at the start and end, where offsets moved points along
%   % the reference instead of sideways
% - Corrected the header: the results are about 4 times smoother than it said

% TO-DO
% (none)

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figNum variable input
% argument (varargin) is given a number of -1, which is not a valid figure
% number.
MAX_NARGIN = 7; % The largest Number of argument inputs to the function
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

        % Check the reference_traversal variables
        fcn_DebugTools_checkInputsToFunctions(reference_traversal, 'traversal');

    end
end

%      random_trajectories = ...
%      fcn_Path_fillRandomTraversalsAboutTraversal(...
%            reference_traversal,...
%            (std_deviation),...
%            (num_trajectories),...
%            (num_points),...
%            (flag_generate_random_stations),...
%            (spatial_smoothness),...
%            (figNum));

% Does the user want to specify standard deviation?
std_deviation = fcn_Path_calcSingleTraversalStandardDeviation(reference_traversal, -1); % the default standard deviation
if 2 <= nargin
    temp = varargin{1};
    if ~isempty(temp)
        std_deviation = temp;
    end
end


% Does the user want to specify num_trajectories?
num_trajectories = 1; % the default number of trajectories to use
if 3 <= nargin
    temp = varargin{2};
    if ~isempty(temp)
        num_trajectories = temp;
    end
end

% Does the user want to specify num_points?
Station_reference = reference_traversal.Station;
Nstations = length(Station_reference);
num_points = Nstations; % the default number of points to use
if 4 <= nargin
    temp = varargin{3};
    if ~isempty(temp)
        num_points = temp;
    end
end

% Does the user want to specify flag_generate_random_stations?
flag_generate_random_stations = 1; % the default on generating random station locations
if 5 <= nargin
    temp = varargin{4};
    if ~isempty(temp)
        flag_generate_random_stations = temp;
    end
end
if ~flag_generate_random_stations
    num_points = Nstations; % The stations of the reference are used
end

% Does user want to specify spatial_smoothness?
spatial_smoothness = 40; % the default spatial smoothness Units are meters
if 6 <= nargin
    temp = varargin{5};
    if ~isempty(temp)
        spatial_smoothness = temp;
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
    fig_debug = 34324; %#ok<NASGU>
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

% Define useful variables used in several sections below
maxStation = Station_reference(end);

%% Fill in the array of reference station points
% Each column corresponds to one trajectory.

if flag_generate_random_stations
    % Randomize the station reference points
    reference_station_points = maxStation*rand(num_points,num_trajectories);
    % Sort the stations
    reference_station_points = sort(reference_station_points,1);
else
    % Duplicate the station reference points across all trajectories
    reference_station_points = Station_reference*ones(1,num_trajectories);
end

% Force the first and last points to be the same as the reference traversal
reference_station_points(1,:) = Station_reference(1);
reference_station_points(end,:) = Station_reference(end);

%% Fill in the array of offset distances.
% Each column corresponds to one trajectory.
offsets_from_reference = std_deviation*randn(num_points,num_trajectories);

%% Spatially smooth the offsets
spatial_sampling_frequency = Nstations/maxStation; % Units are samples/meter
spatial_smoothness_frequency = 1/spatial_smoothness;  % Units are 1/meter
freq_ratio = spatial_smoothness_frequency/(2*spatial_sampling_frequency);
if num_points<=6
    % The filter needs more than 6 points, so the offsets are not smoothed
elseif freq_ratio>=1
    fprintf(1,'Spatial smoothness not possible with this reference trajectory,\n');
    fprintf(1,'which has a Nyquist sampling equivalent to a spatial smoothness \n');
    fprintf(1,'calculated to be approximately: %.2f meters.\n',1/(2*spatial_sampling_frequency));
    fprintf(1,'User-requested smoothness was: %.2f meters \n',spatial_smoothness);
    fprintf(1,'The smoothing of random variations is not possible \n');
    fprintf(1,'if requested smoothness is lower than Nyquist sampling smoothness.\n');
    warning('The resulting random trajectories may be very irregular.');
else
    % Design a filter
    [B,A] = butter(2,freq_ratio);

    % Loop through each trajectory's offset column
    for ith_trajectory =1:num_trajectories
        % Grab the raw offsets
        raw_offsets = offsets_from_reference(:,ith_trajectory);
        raw_offsets(1) = 0;
        raw_offsets(end) = 0;

        % Smooth the offsets
        filtered_offsets = filtfilt(B,A,raw_offsets);

        % Fix the amplitude to match desired standard deviation
        filt_std = std(filtered_offsets);
        if filt_std>0 % It is zero if the desired standard deviation is zero
            filtered_offsets = std_deviation/filt_std * filtered_offsets;
        end

        % Save results
        offsets_from_reference(:,ith_trajectory) = filtered_offsets;

        % For debugging:
        if 1==0
            figure(33737);
            clf; hold on;
            plot(raw_offsets,'r');
            plot(filtered_offsets,'b');
            disp('Pause here');
        end
    end
end


%% Perform iterations over trajectories

for ith_trajectory =1:num_trajectories
    % Show user what we are doing?
    if flag_do_debug
        fprintf(1,'Generating random trajectory: %.0d / %.0d \n',ith_trajectory,num_trajectories);
    end


    %% For each traversal, project from reference orthogonally
    % Set the projection type (see help in function below for details)
    flag_rounding_type = 4; % This averages the projection vectors along segments

    % Find the unit normal vectors at each of the station points
    [unit_normal_vector_start, unit_normal_vector_end] = ...
        fcn_Path_findOrthogonalTraversalVectorsAtStations(...
        reference_station_points(:,ith_trajectory),reference_traversal,flag_rounding_type, -1);
    unit_vectors = unit_normal_vector_end - unit_normal_vector_start;

    % From the middle of the first segment back to the start, and from the
    % middle of the last segment to the end, the vectors of this rounding
    % type turn until they point along the path. An offset would then move
    % points along the path, not sideways. So use the segment's own sideways
    % vector there. (At the middle of a segment, the two are the same.)
    these_stations = reference_station_points(:,ith_trajectory);
    flags_near_ends = these_stations<=mean(Station_reference(1:2)) | these_stations>=mean(Station_reference(end-1:end));
    [segment_vector_start, segment_vector_end] = ...
        fcn_Path_findOrthogonalTraversalVectorsAtStations(these_stations(flags_near_ends),reference_traversal,1, -1);
    unit_vectors(flags_near_ends,:) = segment_vector_end - segment_vector_start;

    %% Calculate random path and traversal and save into final structure
    random_path = unit_normal_vector_start + unit_vectors.*offsets_from_reference(:,ith_trajectory);
    random_traversal = fcn_Path_convertPathToTraversalStructure(random_path, -1);
    random_traversals.traversal{ith_trajectory} = random_traversal;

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
    figure(figNum);
    hold on;

    % Plot the reference trajectory first
    plot(reference_traversal.X,reference_traversal.Y,'b.-','Linewidth',4,'Markersize',20);

    % Plot the random results
    fcn_Path_plotTraversalsXY(random_traversals,figNum);
    title('Reference traversal and random traversals');
    xlabel('X [m]');
    ylabel('Y [m]');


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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%§
