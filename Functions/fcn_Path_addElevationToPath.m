function elevated_path = fcn_Path_addElevationToPath(path, ...
                         reference_elevated_path, varargin)
% fcn_Path_addElevationToPath
% Adds elevation to the 2-dimensional 'path' based on the nearest neighbors
% in a 3-dimesional 'reference_elevated_path'
% 
% FORMAT:
%
%      elevated_path = fcn_Path_addElevationToPath(path, ...
%                      reference_elevated_path, (figNum))
%
% INPUTS:
%
%      path: a Nx2 vector of [X Y] path points, where N is the number of
%      points on the path, N >= 2.
%      reference_elevated_path: a Nx3 vector of [X Y Z] path points, where 
%      N is the number of points on the path, N >= 2.
%
%      (optional inputs)
%
%      figure_number: figure number where results are plotted
%
% OUTPUTS:
%
%      elevated_path: a Nx3 vector of [X Y Z] path points, where N is the 
%      number of points on the path, N >= 2.
%
% EXAMPLES:
% 
% See the script: script_test_fcn_Path_addElevationToPath for a full test 
% suite.
%
% DEPENDENCIES:
%
%     fcn_Path_snapPointToPathViaVectors
%     fcn_DebugTools_checkInputsToFunctions
%
% This function was written on 2021_03_06 by Satya Prasd
% Questions or comments? sbrennan@psu.edu

% Revision history:
% 2021_03_06 - S. Brennan
% - wrote the code
% 2022_01_07 - S. Brennan
% - updated header to fix input definitions
% 2022_08_20 - S. Brennan
% - allow empty figure argument to avoid plotting
% 2024_03_14 - S. Brennan
% - defaulted plotting view to 3D
% 2025_06_23 - S. Brennan
% - Updated debugging and input checks
% 2026_12_24 - S. Brennan (drafted with Claude)
% - Fixed wrong heights on sloped reference paths. Points were matched to
%   % the reference in 3D from a height of zero. They are now matched in
%   % XY, and the height is interpolated along the matched segment
% - Removed the for loop, as the snap function takes many points at once
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Plot: arrows instead of dashed lines show where each height comes from

% TO-DO
% 2025_06_23 - S. Brennan
% - Transition code to use fcn_Path_findSensorHitOnWall instead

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

        % Check the data inputs
        fcn_DebugTools_checkInputsToFunctions(path, 'path');
        fcn_DebugTools_checkInputsToFunctions(reference_elevated_path, 'elevated_path');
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

%% Add elevation to the path
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _       
%  |  \/  |     (_)      
%  | \  / | __ _ _ _ __  
%  | |\/| |/ _` | | '_ \ 
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
% 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
Npoints = length(path(:,1)); % number of points in the path
Ndimensions = length(path(1,:));
if 2 ~= Ndimensions && 3 ~= Ndimensions
    error('Number of columns in the path must be 2 or 3, e.g. for 2D points or 3D points');
end

% Match each point to the reference path in XY only. The reference's own
% height must not change which place on it is closest.
[closest_XY_on_reference_path, ~, first_path_point_indicies, ...
    second_path_point_indicies, percent_along_length] ...
    = fcn_Path_snapPointToPathViaVectors(path(:,1:2), reference_elevated_path(:,1:2));

% When a point snaps to a single reference point (a corner, or the start or
% end of the reference), use the height of that reference point
percent_along_length(first_path_point_indicies==second_path_point_indicies) = 0;

% Interpolate the height between the two reference points on either side
elevation = (1-percent_along_length).*reference_elevated_path(first_path_point_indicies,3) + ...
    percent_along_length.*reference_elevated_path(second_path_point_indicies,3);

closest_point_on_reference_path = [closest_XY_on_reference_path, elevation];
elevated_path = [path, elevation];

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
    figure(figNum)
    grid on
    hold on
    % Plot the path
    plot3(reference_elevated_path(:,1),reference_elevated_path(:,2),...
          reference_elevated_path(:,3),'r.-','Linewidth',2,'Markersize',20);
    plot3(path(:,1),path(:,2),zeros(Npoints,1),'b.-','Linewidth',2,'Markersize',20);
    plot3(elevated_path(:,1),elevated_path(:,2),elevated_path(:,3),'g.-',...
        'Linewidth',2,'Markersize',20);
    plot3(...
        closest_point_on_reference_path(:,1),...
        closest_point_on_reference_path(:,2),...
        closest_point_on_reference_path(:,3),'k.',...
        'Linewidth',2,'Markersize',20);
    
    
    % Plot arrows from the path up (or down) to the elevated path
    quiver3(path(:,1), path(:,2), zeros(Npoints,1),...
        zeros(Npoints,1), zeros(Npoints,1), elevation,...
        0,'Color',[0.4 0.4 0.4],'Linewidth',1.5,'MaxHeadSize',0.08);

    % Plot arrows from the reference, where the height was read, to the
    % elevated path
    reference_to_elevated = elevated_path(:,[1 2 end]) - closest_point_on_reference_path;
    quiver3(closest_point_on_reference_path(:,1), closest_point_on_reference_path(:,2), closest_point_on_reference_path(:,3),...
        reference_to_elevated(:,1), reference_to_elevated(:,2), reference_to_elevated(:,3),...
        0,'Color',[0 0 0],'Linewidth',1.5,'MaxHeadSize',0.08);

    legend('Reference Path', 'Input Path', 'Elevated Path')
    xlabel('xEast')
    ylabel('yNorth')
    zlabel('zUp')

    view(3);
end % Ends the flag_do_debug if statement

end % Ends the main function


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

