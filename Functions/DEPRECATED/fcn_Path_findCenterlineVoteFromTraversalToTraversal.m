function [centerline_points_projected,unit_vectors_orthogonal] = ...
    fcn_Path_findCenterlineVoteFromTraversalToTraversal(...
    from_traversal,to_traversal,varargin)

MATLABFLAG_PATH_FLAG_WARN_FINDCENTERLINEVOTE = getenv("MATLABFLAG_PATH_FLAG_WARN_FINDCENTERLINEVOTE");

if isempty(MATLABFLAG_PATH_FLAG_WARN_FINDCENTERLINEVOTE)

    warning('on','backtrace');
    warning(['The function fcn_Path_findCenterlineVoteFromTraversalToTraversal is being deprecated. ' ...
        'Please use fcn_Path_findCenterlineVoteFromPathToPath instead.']);


    setenv('MATLABFLAG_PATH_FLAG_WARN_FINDCENTERLINEVOTE','1');
end

%% fcn_Path_findCenterlineVoteFromTraversalToTraversal
% Given a "from" traversal and a "to" traversal, the method is to
% orthogonally project from the "from" traversal to find the distance to
% the "to" traversal at each station in the "from" traversal. For
% situations where the projection does not hit anything, the nearest
% neighbor is used that has a hit. Thes projection distances are then
% divided in half to find the apparent centerline measured via the "from"
% traversal. As well, the orthogonal unit vectors for each projection are
% returned. The function allows the user to specify the flag_rounding_type
% and search_radius.
%
% FORMAT:
%
%    [centerline_points_projected,unit_vectors_orthogonal] = ...
%     fcn_Path_findCenterlineVoteFromTraversalToTraversal(...
%     from_traversal,to_traversal, ...
%     (flag_rounding_type),(search_radius), (flag_project_full_distance), (figNum))
%
% INPUTS:
%
%      from_traversal: a traversal type wherein the projections are
%      calculated "from".
%
%      to_traversal: a traversal type wherein the projections are
%      calculated "to", to determine the distances "from".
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
%          of each segment, and then for each station qeuary, the vector
%          projections are interpolated from their prior and subsequent
%          vectors. For the endpoints - the start and end - the vectors are
%          aligned with the endpoints in the negative and positive
%          directions, respectively.
%
%      search_radius: the distance to project "from" to search for
%      intersections with the "to" traversal (default is 10 meters).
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
%      centerline_points_projected: a Mx2 or Mx3 vector containing the [X
%      Y (Z)] locations of the projected centerline, one for each station
%      point in the "from" traversal.
%
%      unit_vectors_orthogonal: vectors at each centerline point that are
%      unit vectors orthogonal to the projection used in the "from"
%      traversal.
%
% EXAMPLES:
%
% See the script: script_test_fcn_Path_findCenterlineVoteFromTraversalToTraversal
% for a full test suite.
%
% DEPENDENCIES:
%
%      fcn_Path_findCenterlineVoteFromPathToPath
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
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Now a thin wrapper, with the same results, around the path version:
%   % fcn_Path_findCenterlineVoteFromPathToPath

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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% This function is a thin wrapper: it converts traversals to paths, and calls
% the path version, which does the calculation and the plotting

% The options that are not given are empty, so the path version uses its
% defaults, which are the same
options = cell(1,3); % flag_rounding_type, search_radius, flag_project_full_distance
N_options = min(length(varargin),3);
options(1:N_options) = varargin(1:N_options);

% Only XY is used, so the results have no heights, as before
[centerline_points_projected,unit_vectors_orthogonal] = ...
    fcn_Path_findCenterlineVoteFromPathToPath(...
    [from_traversal.X from_traversal.Y], [to_traversal.X to_traversal.Y], ...
    options{:}, figNum);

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
