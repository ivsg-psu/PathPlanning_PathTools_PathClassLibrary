function [unit_normal_vector_start, unit_normal_vector_end] = ...
    fcn_Path_findOrthogonalTraversalVectorsAtStations(station_queries,central_traversal, varargin)

MATLABFLAG_PATH_FLAG_WARN_FINDORTHOTRAVERSALVECTORS = getenv("MATLABFLAG_PATH_FLAG_WARN_FINDORTHOTRAVERSALVECTORS");

if isempty(MATLABFLAG_PATH_FLAG_WARN_FINDORTHOTRAVERSALVECTORS)

    warning('on','backtrace');
    warning(['The function fcn_Path_findOrthogonalTraversalVectorsAtStations is being deprecated. ' ...
        'Please use fcn_Path_findOrthogonalPathVectorsAtStations instead.']);

    setenv('MATLABFLAG_PATH_FLAG_WARN_FINDORTHOTRAVERSALVECTORS','1');
end

% fcn_Path_findOrthogonalTraversalVectorsAtStations
% Given a central traversal and a set of stations along that traversal,
% finds the unit normal vector on the central traveral at each station
% point.
%
% FORMAT:
%
%      [unit_normal_vector_start, unit_normal_vector_end] = ...
%        fcn_Path_findOrthogonalTraversalVectorsAtStations(...
%        station_queries,central_traversal,...
%        (flag_rounding_type),(figNum));
%
% INPUTS:
%
%      station_queries: an N x 1 vector containing the station on the
%      central traversal where the projections should take place
%
%      central_traversal: a traversal structure that specifies the path
%      where projections to other paths are taking place.
%
%      (OPTIONAL INPUTS)
%      flag_rounding_type: a flag to indicate which type of projection is
%      used, especially when stations are located at the end-points of
%      segments within the nearby_traversal. When stations are at the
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
%          of each segment, and then for each station query, the vector
%          projections are interpolated from their prior and subsequent
%          vectors.
%
%     figNum: a figure number to plot results. If set to -1, skips any
%     input checking or debugging, no figures will be generated, and sets
%     up code to maximize speed. As well, if given, this forces the
%     variable types to be displayed as output and makes the input
%     check process verbose.
%
% OUTPUTS:
%
%      unit_normal_vector start: a Nx2 vector containing [X1 Y1]
%      coordinates as columns, where the [X1 Y1] represents the location of
%      the start point of the vector, on the path.
%
%      unit_normal_vector_end: a Nx2 vector containing the [X2 Y2] location
%      of the end point of the unit vector. On both outputs, there are N
%      rows, one row for each station.
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%      fcn_Path_findOrthogonalPathVectorsAtStations
%      fcn_Path_convertTraversalToPath
%
% EXAMPLES:
%
% See the script: script_test_fcn_Path_findOrthogonalTraversalVectorsAtStations
% for a full test suite.
%
% This function was written on 2020_12_31 by S. Brennan
% Questions or comments? sbrennan@psu.edu

% Revision history:
% 2020_12_31:
% - first write of the code via modification from
% fcn_Path_FindOrthogonalHitFromPathToPath
% 2021_01_07
% - renamed to transition from path to traversal notation
% 2021_12_27:
% - corrected dependencies in comments
% 2023_04_29:
% - added capability for interpolated results at endpoints that are
% undefined, using imaginary inputs. See flag type 5.
% 2023_08_27:
% - fixed bug when many points are filled with the first or last
% vector, when previous version of code could only handle one point
% - Cleaned up input checking a bit, allowing empty inputs and using
% narginchk
% 2025_06_23 - S. Brennan
% - Updated debugging and input checks
% 2025_07_01 - S. Brennan
% - Typo fixes in docstrings
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Now a thin wrapper around the path version:
%   % fcn_Path_findOrthogonalPathVectorsAtStations,
%   % with the same results

% TO-DO
% Define search radius - need to let user define this as an input!


%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figNum variable input
% argument (varargin) is given a number of -1, which is not a valid figure
% number.
MAX_NARGIN = 4; % The largest Number of argument inputs to the function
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

        % Check the station_queries input
        fcn_DebugTools_checkInputsToFunctions(station_queries, 'station');

        % Check the central_traversal input
        fcn_DebugTools_checkInputsToFunctions(central_traversal, 'traversal');

        if any(station_queries<central_traversal.Station(1)) || any(station_queries>central_traversal.Station(end))
            error('The station query locations must be within the range of stations within the central_traversal');
        end

        if ~issorted(central_traversal.Station,'strictascend')
            error('The station field on the central traversal must be increasing and contain no duplicates');
        end
    end
end

% The figure number is passed on as it was given
figNum = [];
if MAX_NARGIN == nargin
    figNum = varargin{end};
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

% This function is a thin wrapper: it converts traversals to paths, and calls
% the path version, which does the calculation and the plotting

% Does user want to specify the rounding type?
flag_rounding_type = []; % Default is that of the path version
if 3 <= nargin
    flag_rounding_type = varargin{1};
end

[central_path, stationsToPath] = fcn_Path_convertTraversalToPath(central_traversal);
[unit_normal_vector_start, unit_normal_vector_end] = ...
    fcn_Path_findOrthogonalPathVectorsAtStations(...
    stationsToPath(station_queries), central_path, flag_rounding_type, figNum);

% The path version adds heights for 3D paths. This function gives [X Y] only,
% as it always has
unit_normal_vector_start = unit_normal_vector_start(:,1:2);
unit_normal_vector_end   = unit_normal_vector_end(:,1:2);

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
