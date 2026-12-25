% script_test_fcn_Path_fillPathViaUserInputs
% This is a script to exercise the function:
% fcn_Path_fillPathViaUserInputs.m
% This function was written on 2020_10_15 by S. Brennan
% Questions or comments? sbrennan@psu.edu 

% Revisions
% 2020_10_15
% - First write of the code
% 2021_01_11
% - Modified to make the code reentrant for stand-alone operation
% 2021_01_20
% - Fixed minor error in character being used as a number, and missing
% argument on fprintf function
% 2026_12_24 by S. Brennan (drafted with Claude)
% - Added cases 20001 and 20002, which run without a mouse. A timer makes
%   % the clicks, so the function is tested in automatic runs too

close all;

%% TEST case 20001 - three left clicks, one right click, then a double click
% The right click deletes the last point, so two points must remain
figNum = 20001;
fprintf(1,'Figure: %.0f: simulated clicks, one deleted\n',figNum);

clickTimer = fcn_INTERNAL_startSimulatedClicks(figNum, {'normal','normal','normal','alt','open'}); % for automatic testing only
pathXY = fcn_Path_fillPathViaUserInputs(figNum);
delete(clickTimer);

assert(isequal(size(pathXY),[2 2]));
assert(~any(isnan(pathXY),'all'));

%% TEST case 20002 - more right clicks than points, then one left click
% Deleting from an empty path must not cause an error
figNum = 20002;
fprintf(1,'Figure: %.0f: simulated clicks, deleting from an empty path\n',figNum);

clickTimer = fcn_INTERNAL_startSimulatedClicks(figNum, {'alt','alt','normal','open'}); % for automatic testing only
pathXY = fcn_Path_fillPathViaUserInputs(figNum);
delete(clickTimer);

assert(isequal(size(pathXY),[1 2]));
assert(~any(isnan(pathXY),'all'));

close all;

%% BASIC example 1
if 1==0 % Intentionally comment this out so that doesn't autorun. Forces user to read the script!
    
    %% Code starts here
    figNum = 1;
    h = figure(figNum);
    hold on;
    
    num_iterations = input('How many paths do you want to draw? [Hit enter for default of 3]:','s');
    if isempty(num_iterations)
        num_iterations = 3;
    else
        num_iterations = str2double(num_iterations);
    end
    fprintf(1,'\n Filling in %.0d paths.\n',num_iterations);
    fprintf(1,'Instructions: \n');
    fprintf(1,'Left click on the plot to create points. \n');
    fprintf(1,'Right click on the plot to remove points \n');
    fprintf(1,'Double click on the plot to end the path creation. \n');
    fprintf(1,'When the last path is completed, another plot will be created to show results. \n');
    
    
    % Initialize the paths_array
    clear paths_array
    paths_array{num_iterations} = [0 0];
    for i_path = 1:num_iterations
        
        % Set the title header
        UserData.title_header = sprintf('Path %.0d of %.0d',i_path,num_iterations);
        
        % Save the results
        set(gcf,'UserData',UserData);
        
        pathXY = fcn_Path_fillPathViaUserInputs(figNum);
        paths_array{i_path} = pathXY;
    end
    
    % Plot the results
    clear data;
    % Convert paths to traversal structures
    for i_Path = 1:length(paths_array)
        traversal = fcn_Path_convertPathToTraversalStructure(paths_array{i_Path});
        data.traversal{i_Path} = traversal;
    end
    
    % Plot the results
    figNum = 12;
    fcn_Path_plotTraversalsYaw(data,figNum);
    figNum = 13;
    fcn_Path_plotTraversalsXY(data,figNum);

end

%% Functions follow

%% fcn_INTERNAL_startSimulatedClicks
function clickTimer = fcn_INTERNAL_startSimulatedClicks(figNum, clickTypes)
% Starts a timer that makes one click after another in the given figure.
% The click types are the ones MATLAB uses: 'normal' is a left click, 'alt'
% is a right click, and 'open' is a double click.
clickTimer = timer('StartDelay',1,'Period',0.2,'ExecutionMode','fixedSpacing',...
    'TasksToExecute',length(clickTypes),...
    'TimerFcn',@(thisTimer,~) fcn_INTERNAL_simulateClick(figNum, clickTypes{thisTimer.TasksExecuted}));
start(clickTimer);
end % Ends fcn_INTERNAL_startSimulatedClicks

%% fcn_INTERNAL_simulateClick
function fcn_INTERNAL_simulateClick(figNum, clickType)
% Makes one click, by calling the function the way MATLAB does for a click
figHandle = findall(groot,'Type','figure','Number',figNum);
try
    set(figHandle,'SelectionType',clickType);
    clickDetails = struct('EventName','WindowMousePress','Source',figHandle);
    fcn_Path_fillPathViaUserInputs(figHandle, clickDetails);
catch ME
    % Tell the waiting function to stop, so that a failed click cannot make
    % the test wait forever
    UserData = get(figHandle,'UserData');
    UserData.flag_is_done = 1;
    set(figHandle,'UserData',UserData);
    rethrow(ME);
end
end % Ends fcn_INTERNAL_simulateClick
