% script_test_fcn_fcn_Path_calcYawFromPathSegments
% Tests fcn_Path_calcYawFromPathSegments
       
% Revision history:
%      2021_01_06
%      -- first write of the code
%      2021_01_07
%      -- updated function calls to reflect paths vs traversals
%      -- minor comment clean-ups
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Added BUG case 90002, for 3D paths

close all

%% Test case 1: Basic call with one path
figNum = 10001;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

% Fill in sample paths (as a starter)
paths_array = fcn_Path_fillSamplePaths;
% Pick first path as reference_traversal structure
path_to_check = paths_array{1};

yaw_angles = fcn_Path_calcYawFromPathSegments(path_to_check,figNum); 

% Check the variable type
assert(isnumeric(yaw_angles));

% Check the variable size
assert(isequal(size(yaw_angles),[length(path_to_check(:,1))-1 1]));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% Test case 2: Multiple paths
figNum = 10002;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;
figure(figNum*10); clf;


% Fill in sample paths (as a starter)
paths_array = fcn_Path_fillSamplePaths;
clear test_paths
for ith_path = 1:3
    % Pick first path as reference_traversal structure
    path_to_check = paths_array{ith_path};
    
    yaw_angles = fcn_Path_calcYawFromPathSegments(path_to_check,figNum);

    % Check the variable type
    assert(isnumeric(yaw_angles));

    % Check the variable size
    assert(isequal(size(yaw_angles),[length(path_to_check(:,1))-1 1]));
end

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% Test case 3: basic call with degenerate path
figNum = 10003;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;


path_to_check = [1 1; 0 0];
yaw_angles = fcn_Path_calcYawFromPathSegments(path_to_check,figNum);

% Check the variable type
assert(isnumeric(yaw_angles));

% Check the variable size
assert(isequal(size(yaw_angles),[length(path_to_check(:,1))-1 1]));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% Fast Mode Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ______        _     __  __           _        _______        _
% |  ____|      | |   |  \/  |         | |      |__   __|      | |
% | |__ __ _ ___| |_  | \  / | ___   __| | ___     | | ___  ___| |_ ___
% |  __/ _` / __| __| | |\/| |/ _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | | | (_| \__ \ |_  | |  | | (_) | (_| |  __/    | |  __/\__ \ |_\__ \
% |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|    |_|\___||___/\__|___/
%
%
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Fast%20Mode%20Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 8

close all;
fprintf(1,'Figure: 8XXXXXX: Demo of fast mode cases\n');

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: Demo of fast mode, empty figNum\n',figNum);
figure(figNum); close(figNum);

% Fill in sample paths (as a starter)
paths_array = fcn_Path_fillSamplePaths;
% Pick first path as reference_traversal structure
path_to_check = paths_array{1};

yaw_angles = fcn_Path_calcYawFromPathSegments(path_to_check,[]); 

% Check the variable type
assert(isnumeric(yaw_angles));

% Check the variable size
assert(isequal(size(yaw_angles),[length(path_to_check(:,1))-1 1]));


% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: Demo of fast mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% Fill in sample paths (as a starter)
paths_array = fcn_Path_fillSamplePaths;
% Pick first path as reference_traversal structure
path_to_check = paths_array{1};

yaw_angles = fcn_Path_calcYawFromPathSegments(path_to_check,-1); 

% Check the variable type
assert(isnumeric(yaw_angles));

% Check the variable size
assert(isequal(size(yaw_angles),[length(path_to_check(:,1))-1 1]));


% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: Fast mode comparisons\n',figNum);
figure(figNum);
close(figNum);

% Fill in sample paths (as a starter)
paths_array = fcn_Path_fillSamplePaths;
% Pick first path as reference_traversal structure
path_to_check = paths_array{1};


Niterations = 100;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    yaw_angles = fcn_Path_calcYawFromPathSegments(path_to_check,[]); 
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    yaw_angles = fcn_Path_calcYawFromPathSegments(path_to_check,-1); 
end
fast_method = toc;

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

% Plot results as bar chart
figure(373737);
clf;
hold on;

X = categorical({'Normal mode','Fast mode'});
X = reordercats(X,{'Normal mode','Fast mode'}); % Forces bars to appear in this exact order, not alphabetized
Y = [slow_method fast_method ]*1000/Niterations;
bar(X,Y)
ylabel('Execution time (Milliseconds)')


% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ____  _    _  _____
% |  _ \| |  | |/ ____|
% | |_) | |  | | |  __    ___ __ _ ___  ___  ___
% |  _ <| |  | | | |_ |  / __/ _` / __|/ _ \/ __|
% | |_) | |__| | |__| | | (_| (_| \__ \  __/\__ \
% |____/ \____/ \_____|  \___\__,_|___/\___||___/
%
% See: http://patorjk.com/software/taag/#p=display&v=0&f=Big&t=BUG%20cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% All bug case figures start with the number 9

% close all;

%% BUG case 90001 - repeated points keep the angle of the segment before them
% All angles after a repeated point were NaN before the 2026_12_26 fix
yaw_angles = fcn_Path_calcYawFromPathSegments([0 0; 0 1; 0 1; 0 2; 1 2],-1);
assert(max(abs(yaw_angles - [pi/2; pi/2; pi/2; 0]))<1E-12);

% If the first point is repeated, the first real segment sets the angle
yaw_angles = fcn_Path_calcYawFromPathSegments([0 0; 0 0; 0 1],-1);
assert(max(abs(yaw_angles - [pi/2; pi/2]))<1E-12);

%% BUG case 90002 - 3D paths give the heading, as seen from above
% These stopped at the input check before the 2026_12_27 fix
figNum = 90002;
fprintf(1,'Figure %.0f: BUG case: 3D paths give the heading\n',figNum);
slopedPath = [0 0 0; 4 0 3; 4 4 3; 0 4 10];
yaw_angles = fcn_Path_calcYawFromPathSegments(slopedPath,figNum);
assert(max(abs(yaw_angles - [0; pi/2; pi]))<1E-12);
assert(isequal(yaw_angles, fcn_Path_calcYawFromPathSegments(slopedPath(:,1:2),-1)));
assert(isequal(yaw_angles, fcn_Path_calcYawFromPathSegments(slopedPath,-1)));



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

