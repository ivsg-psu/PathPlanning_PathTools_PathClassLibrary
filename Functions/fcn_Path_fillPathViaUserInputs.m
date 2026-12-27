function pathXY = fcn_Path_fillPathViaUserInputs(figNum, varargin)
% fcn_Path_fillPathViaUserInputs
% A function for the user to click on the figure to generate XY path.
% Points are collected and plotted until the user double clicks. If the
% user right-clicks anywhere in the plot, the last point is deleted. Once
% the user double-clicks, the results are output from the function.
%
% FORMAT: 
%
%      pathXY = fcn_Path_fillPathViaUserInputs(figNum)
%
% INPUTS:
%
%     figNum: the number of the figure to click on. There is no fast mode
%     (-1) here, as this function needs its figure.
%
% OUTPUTS:
%      pathXY: matrix (Nx2) representing the X and Y points that the user
%      clicked on the map
%
% EXAMPLES:
%      
%      % BASIC example
%      pathXY = fcn_Path_fillPathViaUserInputs(1)
% 
% See the script: script_test_fcn_Path_fillPathViaUserInputs
% for a full test suite.
%
% This function was written on 2020_10_15 by S. Brennan
% Questions or comments? sbrennan@psu.edu 

% Revision history:
% 2020_10_15
% - wrote the code
% 2021_01_10
% - added interactive capability
% - added ability to call the plot repeatedly
% - allow points to be deleted
% 2025_06_23 - S. Brennan
% - Updated debugging and input checks
% 2026_12_24 - S. Brennan (drafted with Claude)
% - Fixed a missing "end" that stopped the function from running at all
% 2026_12_26 - S. Brennan (drafted with Claude)
% - Corrected the header, which offered a figure number of -1
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Fixed the clicks: they went to the current figure, which can be another
%   % one than the figure clicked on
% - Fixed moving the mouse, which gave an error if no title was given

% TO-DO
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
    end
end
 
% % Does user want to show the plots?
flag_do_plots = 0; % Default is to NOT show plots
if (0==flag_max_speed) && (MAX_NARGIN == nargin) 
%     temp = varargin{end};
%     if ~isempty(temp) % Did the user NOT give an empty figure number?
%         figNum = temp;
%         figure(figNum);
%         flag_do_plots = 1;
%     end
% end
% 
% if flag_do_debug
%     fig_debug = 9585;
% end
end


callback_type = '';
% Is this a call-back?
if 2 == nargin
    callback_details = varargin{1};    
    callback_type = callback_details.EventName; 
end


%% Solve for the circle
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _       
%  |  \/  |     (_)      
%  | \  / | __ _ _ _ __  
%  | |\/| |/ _` | | '_ \ 
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
% 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if isempty(callback_type)
    % Make a new figure, initializing all data and handles within
    figHandle = fcn_Path_fillPathViaUserInputs_startPlot(figNum);
    UserData = get(figHandle,'UserData');
    while UserData.flag_is_done == 0
        % Wait for the figure to be done
        pause(0.15);
        UserData = get(figHandle,'UserData');
    end
    current_point = UserData.next_point;
    pathXY = UserData.data(1:current_point-1,:);
    
else
    % Work in the figure where the mouse was used. The current figure (gcf) can
    % be another one, if other figures are open
    figHandle  = callback_details.Source;
    axesHandle = get(figHandle,'CurrentAxes');
    switch callback_type
        case {'WindowMouseMotion'}
            UserData = get(figHandle,'UserData');
            prompt = 'Path';
            if isfield(UserData,'title_header') % The user may give a title in UserData
                prompt = UserData.title_header;
            end
            
            % Mouse was moved
            C = get(axesHandle, 'CurrentPoint');
            title_string = sprintf('%s, (X,Y) = %.1f, %.1f',prompt,C(1,1),C(1,2));
            title(axesHandle, title_string);
        case {'WindowMousePress'}            
            % Mouse was clicked - find the location
            mousePos = get(axesHandle, 'CurrentPoint');
            
            % Find the type of click
            source   = callback_details.Source;
            mouseType = get(source, 'SelectionType');
            
            switch mouseType
                case {'normal'}  % Typical left-click - adds a point
                    if flag_do_debug
                        fprintf(1,'Left clicked -  X: %.1f, y: %.1f\n',mousePos(1),mousePos(2));
                    end
                                        
                    % Grab the data out of the figure so we can update the plot
                    UserData = get(figHandle,'UserData');
                    num_points = UserData.num_points;
                    data = UserData.data;
                    
                    % Fill in the current point
                    current_point = UserData.next_point;
                    data(current_point,1) = mousePos(1,1);
                    data(current_point,2) = mousePos(1,2);
                    
                    % Find the point after the current point, and shift data down if "full"
                    next_point = current_point+1;
                    if next_point == (num_points+1)
                        data(1:end-1,:) = data(2:end,:);
                        next_point = num_points;
                    end
                    
                    % Update the plot
                    set(UserData.h_plot,'XData',data(:,1),'YData',data(:,2));
                    
                    %UserData.num_points = num_points;
                    UserData.data = data;
                    UserData.next_point = next_point;
                    
                    % Save the results
                    set(figHandle,'UserData',UserData);
                case {'alt'}  % Typical right-click - subtracts a point
                    if flag_do_debug
                         fprintf(1,'Right clicked -  X: %.1f, y: %.1f\n',mousePos(1),mousePos(2));
                    end
                                        
                    % Grab the data out of the figure so we can update the plot
                    UserData = get(figHandle,'UserData');
                    % num_points = UserData.num_points;
                    data = UserData.data;
                    
                    % Go backwards
                    UserData.next_point = max(UserData.next_point - 1,1);
                    
                    % Fill in the current point
                    current_point = UserData.next_point;
                    data(current_point,1) = nan;
                    data(current_point,2) = nan;
                                       
                    % Update the plot
                    set(UserData.h_plot,'XData',data(:,1),'YData',data(:,2));
                    
                    % Update the data
                    UserData.data = data;
                    
                    % Save the results
                    set(figHandle,'UserData',UserData);
                    
                    
                case {'open'} % Typical double click - ends the routine
                    if flag_do_debug
                        fprintf(1,'Double clicked -  X: %.1f, y: %.1f\n',mousePos(1),mousePos(2));
                    end
                        
                    % Shut off callbacks
                    set(figHandle, ...
                        'WindowButtonMotionFcn',{}, ...
                        'WindowButtonDownFcn',{});
                    
                    % Grab the data out of the figure so we can update it
                    UserData = get(figHandle,'UserData');                    
                    
                    % Set the flag that we are done
                    UserData.flag_is_done = 1;
                    
                    % Save the results
                    set(figHandle,'UserData',UserData);                 
                    
                    if flag_do_debug
                        disp('DONE');
                    end
                        
                otherwise
                    fprintf(1,'Unknown mouse click type: %s\n',mouseType);
            end
            
            

        otherwise
            fprintf(1,'unknown callback type: %s\n',callback_type);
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
    %     figure(figNum);
    %     hold on;
    %     grid on;
    %     plot(pathXY(:,1),pathXY(:,2),'r.','Markersize',20);
    %     plot(pathXY(:,1),pathXY(:,2),'r-','Linewidth',3);
       
end

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end
end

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

function figHandle = fcn_Path_fillPathViaUserInputs_startPlot(figNum)
% Decide the number of points to use (maximum), initialize data and values
num_points = 1000;
data = nan*ones(num_points,2);
next_point = 1;
% pathXY = [0 0; 0 1];

% Set up the figure
figHandle = figure(figNum);

% Plot empty data
axesHandle = get(figHandle,'CurrentAxes');
if isempty(axesHandle)
    axesHandle = axes('Parent',figHandle);
end
h_plot = plot(axesHandle,data(:,1),data(:,2),'.-','Markersize',20,'Linewidth',2);
xlim(axesHandle,[0 100]);
ylim(axesHandle,[0 100]);

% Grab the data out of the figure so we can update it
UserData = get(figHandle,'UserData');

% Fill in a UserData structure
UserData.num_points = num_points;
UserData.data = data;
UserData.next_point = next_point;
UserData.h_plot = h_plot;
UserData.flag_is_done = 0;

% Save Userdata to the figure
set(figHandle,'UserData',UserData);

% Save user data into the current figure, associating movement and clicking
% functions to specific functions
set(figHandle, 'WindowButtonMotionFcn',...
    @fcn_Path_fillPathViaUserInputs, ...
    'WindowButtonDownFcn',@fcn_Path_fillPathViaUserInputs);
end



