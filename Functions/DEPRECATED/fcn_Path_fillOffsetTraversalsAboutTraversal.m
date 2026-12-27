function offset_traversals = fcn_Path_fillOffsetTraversalsAboutTraversal(reference_traversal, offsets, varargin)

MATLABFLAG_PATH_FLAG_WARN_FILLOFFSETTRAVERSALSABOUT = getenv("MATLABFLAG_PATH_FLAG_WARN_FILLOFFSETTRAVERSALSABOUT");

if isempty(MATLABFLAG_PATH_FLAG_WARN_FILLOFFSETTRAVERSALSABOUT)

    warning('on','backtrace');
    warning(['The function fcn_Path_fillOffsetTraversalsAboutTraversal is being deprecated. ' ...
        'Please use fcn_Path_fillOffsetPathsAboutPath instead.']);


    setenv('MATLABFLAG_PATH_FLAG_WARN_FILLOFFSETTRAVERSALSABOUT','1');
end

% fcn_Path_fillOffsetTraversalsAboutTraversal
% fills in an array of traversals about a reference traversal at
% user-defined offset distances.
%
% FORMAT:
%
%      offset_traversals = ...
%      fcn_Path_fillOffsetTraversalsAboutTraversal(...
%            reference_traversal,...
%            offsets,...
%            (flag_rounding_type),
%            (figNum));
%
% INPUTS:
%
%      reference_traversal: the traversal that is being used for randomly
%      generating all the other traversals
%
%      offsets: a scalar value or Mx1 array representing the offsets to be
%      used in calculating the resulting traversal producing one traversal
%      per offset value. Positive values follow the cross-product notation,
%      namely if a traversal is running from left-to-right, then a positive
%      offset would be above it, negative would be below.
%
%      (OPTIONAL INPUTS)
%
%      flag_rounding_type: determines type of projection, and is passed
%      into fcn_Path_findOrthogonalTraversalVectorsAtStations. See that
%      function for more explanation. Default (empty) is used unless
%      changed via this input.
%
%     figNum: a figure number to plot results. If set to -1, skips any
%     input checking or debugging, no figures will be generated, and sets
%     up code to maximize speed. As well, if given, this forces the
%     variable types to be displayed as output and as well makes the input
%     check process verbose.
%
%
% OUTPUTS:
%
%      offset_traversals: a structure containing the resulting traversals
%      that are generated, one for each given offset. Heights are not
%      included: Z is zero, also if the reference traversal has heights
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%      fcn_Path_fillOffsetPathsAboutPath
%      fcn_Path_convertPathToTraversalStructure
%
% EXAMPLES:
%
%     See the script: script_test_fcn_Path_fillOffsetTraversalsAboutTraversal
%     for a full test suite.
%
% This function was written on 2021_01_03 by S. Brennan
% Questions or comments? sbrennan@psu.edu

% Revision history:
% 2021_01_24
% - first write of the code, using
% fcn_Path_fillRandomTraversalsAboutTraversal as a template
% 2022_01_03
% - minor updates to comments
% 2022_08_20
% - allow empty figure argument to avoid plotting
% 2023_09_17 by S. Brennan
% - added flag_rounding_type to inputs
% - fixed some comments
% 2025_06_23 - S. Brennan
% - Updated debugging and input checks
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Now a thin wrapper, with the same results, around the path version:
%   % fcn_Path_fillOffsetPathsAboutPath


% TO-DO
% (none)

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

        % Check the reference_traversal input
        fcn_DebugTools_checkInputsToFunctions(reference_traversal, 'traversal');

        % Check the offsets input (looks like a station type)
        fcn_DebugTools_checkInputsToFunctions(offsets, 'station');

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

% Does user want to specify flag_rounding_type?
flag_rounding_type = []; % Default is that of the path version
if 3 <= nargin
    flag_rounding_type = varargin{1};
end

% Only XY is used, so the results have no heights, as before
offset_paths = fcn_Path_fillOffsetPathsAboutPath([reference_traversal.X reference_traversal.Y], ...
    offsets, flag_rounding_type, figNum);

% Convert the resulting paths to traversals
for ith_path = 1:length(offset_paths)
    offset_traversals.traversal{ith_path} = fcn_Path_convertPathToTraversalStructure(offset_paths{ith_path}, -1);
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
