function smoothedData = fcn_Path_spatialLowPassFilter(data, smoothingDistance, options)
% fcn_Path_spatialLowPassFilter
% Smooths data that is sampled along a path, such as sideways offsets or the
% points of the path itself, by removing waves that are short compared to a
% given distance. The filter runs forward and then backward over the data
% (zero phase), so the waves that remain are not shifted along the path.
%
% FORMAT:
%
%       smoothedData = fcn_Path_spatialLowPassFilter(data, smoothingDistance, ...
%           (SamplesPerMeter=samplesPerMeter), (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      inputs, in any order. Any option not given takes its default.
%
% INPUTS:
%
%      data: an N x M list of numbers, one row for each place along the
%      path. Each column is smoothed on its own. Examples: sideways offsets,
%      with one column for each path; or a path, N x 2 [X Y] or N x 3
%      [X Y Z]. The rows are assumed to be evenly spaced along the path. If
%      they are not, the smoothing is stronger where the points are far
%      apart, and weaker where they are close together.
%
%      smoothingDistance: a distance that sets how smooth the result is, in
%      meters. Waves shorter than about 4 times this distance fade. For
%      example, with 20 meters, a wave that is 80 meters long (from one side
%      to the other and back) keeps half of its height, longer waves keep
%      more, and shorter waves keep less.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      SamplesPerMeter: how many rows of data there are per meter of path.
%      Default is [], and then the data must be a path, N x 2 or N x 3: the
%      number of points divided by the length of the path is used.
%
%      FigNum: a figure number to plot the results in. Default is [] (no
%      figure). If set to -1, skips any input checking or debugging. If
%      SamplesPerMeter is empty, the path is plotted from above; otherwise
%      each column is plotted against the distance along the path.
%
% OUTPUTS:
%
%      smoothedData: the smoothed data, the same size as data. The data is
%      returned unchanged in two cases:
%        * It has 6 rows or fewer, which is too short for the filter.
%        * The smoothing distance is too short for the spacing of the data:
%          half the spacing or less. A message and a warning are then given.
%
%      NOTE: a straight path does not change, but smoothing a path that
%      bends near its ends moves its end points, and more so the longer the
%      smoothing distance is. Measured on a quarter circle with a radius of
%      50 meters and points 1 meter apart, the larger movement of the two
%      ends was:
%        smoothing distance [m]:   2      5      10     20
%        end point moves [m]:      0.04   0.23   2.6    7.7
%      If the ends must stay where they are, smooth the sideways offsets
%      from a reference path instead of the path itself.
%
% DEPENDENCIES:
%
%      fcn_Path_calcPathStation
%      butter and filtfilt, from MATLAB's Signal Processing Toolbox
%
% EXAMPLES:
%
%       % Smooth sideways offsets that are measured every half meter
%       offsets = randn(200,1);
%       smoothedOffsets = fcn_Path_spatialLowPassFilter(offsets, 5, SamplesPerMeter=2, FigNum=1);
%
%       See the script:
%       script_test_fcn_Path_spatialLowPassFilter for a full test suite.
%
% This function was written on 2026_12_27 by S. Brennan (drafted with
% Claude), from the smoothing inside fcn_Path_fillRandomPathsAboutPath
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_27 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Moved the smoothing out of fcn_Path_fillRandomPathsAboutPath into this
%   % function. Offsets that start and end at zero give the same results

% TO-DO:
%
% (none)


% Declare the inputs. This block only names the inputs and sets the
% option defaults: it has no class, size, or validator checks, so it
% adds little time to each call. The real input checks are in the
% gated section below, which can be skipped with FigNum=-1 or with
% the MATLABFLAG_PATH_FLAG_CHECK_INPUTS environment variable.
arguments
    data
    smoothingDistance
    options.SamplesPerMeter = []    % Rows of data per meter; [] to find it from the path
    options.FigNum = []             % Figure to plot in; [] for none, -1 for fast mode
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
        if ~isnumeric(data) || ~ismatrix(data) || isempty(data) || ~all(isfinite(data),'all')
            error('Path:spatialLowPassFilter:badData','The data input must be an N x M list of numbers, with no NaN or infinite values.');
        end
        if ~isnumeric(smoothingDistance) || ~isscalar(smoothingDistance) || ~(smoothingDistance>0) || isinf(smoothingDistance)
            error('Path:spatialLowPassFilter:badSmoothingDistance','The smoothingDistance input must be one number, larger than 0.');
        end
        if isempty(options.SamplesPerMeter)
            if ~any(size(data,2)==[2 3]) || size(data,1)<2 || all(data==data(1,:),'all')
                error('Path:spatialLowPassFilter:badPath','Without the SamplesPerMeter option, the data must be a path: an N x 2 or N x 3 list of points, with N at least 2, that are not all the same.');
            end
        elseif ~isnumeric(options.SamplesPerMeter) || ~isscalar(options.SamplesPerMeter) || ~(options.SamplesPerMeter>0) || isinf(options.SamplesPerMeter)
            error('Path:spatialLowPassFilter:badOption','The SamplesPerMeter option must be one number, larger than 0.');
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

Nrows = size(data,1);

% How closely is the data sampled?
flag_data_is_path = isempty(options.SamplesPerMeter);
if flag_data_is_path
    stations = fcn_Path_calcPathStation(data,-1);
    samplesPerMeter = Nrows/stations(end);
else
    samplesPerMeter = options.SamplesPerMeter;
end

% The filter's cutoff, as butter wants it: a fraction of the highest
% frequency that the samples can show, which is samplesPerMeter/2. So the
% cutoff is at 1/(4*smoothingDistance) waves per meter, which is a wave 4
% times as long as the smoothing distance. (Kept so by decision D006.)
freq_ratio = (1/smoothingDistance)/(2*samplesPerMeter);

smoothedData = data;
if Nrows<=6
    % The filter needs more than 6 points, so the data is not smoothed
elseif freq_ratio>=1
    fprintf(1,'Spatial smoothness not possible with this reference trajectory,\n');
    fprintf(1,'which has a Nyquist sampling equivalent to a spatial smoothness \n');
    fprintf(1,'calculated to be approximately: %.2f meters.\n',1/(2*samplesPerMeter));
    fprintf(1,'User-requested smoothness was: %.2f meters \n',smoothingDistance);
    fprintf(1,'The smoothing of random variations is not possible \n');
    fprintf(1,'if requested smoothness is lower than Nyquist sampling smoothness.\n');
    warning('The resulting random paths may be very irregular.');
else
    % Design a filter
    [B,A] = butter(2,freq_ratio);

    % Smooth only what differs from a straight line between the first and last
    % rows, then add the line back. Without this, filtfilt starts and ends
    % badly on data that keeps growing, such as the X of a path: the ends of
    % a path moved by many meters. (A straight line has no waves to remove, so
    % this does not change the smoothing. For offsets that start and end at
    % zero, the line is zero.)
    straightLine = data(1,:) + ((0:Nrows-1)'/(Nrows-1)).*(data(end,:) - data(1,:));

    % Smooth each column, forward and backward
    for ith_column = 1:size(data,2)
        smoothedData(:,ith_column) = straightLine(:,ith_column) + ...
            filtfilt(B,A,data(:,ith_column) - straightLine(:,ith_column));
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
flag_do_plots = ~isempty(options.FigNum) && ~isequal(options.FigNum,-1);
if flag_do_plots
    figHandle = figure(options.FigNum);
    clf(figHandle);
    axesHandle = axes(figHandle);
    hold(axesHandle,'on');
    grid(axesHandle,'on');
    if flag_data_is_path
        axis(axesHandle,'equal');
        dataHandles     = plot(axesHandle, data(:,1), data(:,2), '.-', 'Color',[0.6 0.6 0.6], 'LineWidth',1, 'MarkerSize',10);
        smoothedHandles = plot(axesHandle, smoothedData(:,1), smoothedData(:,2), '-', 'Color',[0 0.45 0.74], 'LineWidth',2);
        xlabel(axesHandle,'X [m]');
        ylabel(axesHandle,'Y [m]');
    else
        distances = (0:Nrows-1)'/samplesPerMeter;
        dataHandles     = plot(axesHandle, distances, data, '.-', 'Color',[0.6 0.6 0.6], 'LineWidth',1, 'MarkerSize',10);
        smoothedHandles = plot(axesHandle, distances, smoothedData, '-', 'LineWidth',2);
        xlabel(axesHandle,'Distance along the path [m]');
        ylabel(axesHandle,'Data');
    end
    title(axesHandle, sprintf('Smoothing distance: %.4g m', smoothingDistance));
    legend(axesHandle, [dataHandles(1) smoothedHandles(1)], {'Data','Smoothed data'}, 'Location','southoutside','NumColumns',2);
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
