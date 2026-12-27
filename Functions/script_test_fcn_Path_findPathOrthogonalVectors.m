% script_test_fcn_Path_findPathOrthogonalVectors
% This is a script to exercise the function: fcn_Path_findPathOrthogonalVectors
% This function was written on 2023_08_27 by S. Brennan
% Questions or comments? sbrennan@psu.edu

% Revision history
%     2023_08_27
%     -- first write of the code
%     2026_12_25 by S. Brennan (drafted with Claude)
%     -- added BUG case 90001, for 3D paths
%     2026_12_27 by S. Brennan (drafted with Claude)
%     -- added BUG case 90003, for repeated points and vertical steps

close all;

%% BASIC example 1 - simple horizontal line, default flag (1), no figure
figNum = 10001;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

path = [0 0; 4 0]; 

% Call the function
[normal_unit_vectors_at_midpoints, normal_unit_vectors_at_joints] = ...
    fcn_Path_findPathOrthogonalVectors(path, [], figNum);

% Make sure function worked
assert(isequal(round(normal_unit_vectors_at_midpoints,4),[0 1]));
assert(isequal(round(normal_unit_vectors_at_joints,4),[0 1; 0 1]));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC example - simple horizontal line, default flag (1), with figure
figNum = 10002;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

path = [0 0; 4 0];  
flag_rounding_type = 1; % Define the rounding type

% Call the function
[normal_unit_vectors_at_midpoints, normal_unit_vectors_at_joints] = ...
    fcn_Path_findPathOrthogonalVectors(path,flag_rounding_type, figNum);

% Make sure function worked
assert(isequal(round(normal_unit_vectors_at_midpoints,4),[0 1]));
assert(isequal(round(normal_unit_vectors_at_joints,4),[0 1; 0 1]));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC example - right-angled line segment - flag tests
figNum = 10003;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;


path = [0 0; 2 0; 2 -2];

% Flag = 1
subplot(1,4,1);
flag_rounding_type = 1; % Define the rounding type

% Call the function
[normal_unit_vectors_at_midpoints, normal_unit_vectors_at_joints] = ...
    fcn_Path_findPathOrthogonalVectors(path,flag_rounding_type, figNum);
title('flag_rounding_type = 1','Interpreter','none');

% Make sure function worked
assert(isequal(round(normal_unit_vectors_at_midpoints,4),[0 1; 1 0]));
assert(isequal(round(normal_unit_vectors_at_joints,4),[0 1; 0 1; 1 0]));

% Flag = 2
subplot(1,4,2);
flag_rounding_type = 2; % Define the rounding type

% Call the function
[normal_unit_vectors_at_midpoints, normal_unit_vectors_at_joints] = ...
    fcn_Path_findPathOrthogonalVectors(path,flag_rounding_type, figNum);
title('flag_rounding_type = 2','Interpreter','none');

% Make sure function worked
assert(isequal(round(normal_unit_vectors_at_midpoints,4),[0 1; 1 0]));
assert(isequal(round(normal_unit_vectors_at_joints,4),[0 1; 1 0; 1 0]));

% Flag = 3
subplot(1,4,3);
flag_rounding_type = 3; % Define the rounding type

% Call the function
[normal_unit_vectors_at_midpoints, normal_unit_vectors_at_joints] = ...
    fcn_Path_findPathOrthogonalVectors(path,flag_rounding_type, figNum);
title('flag_rounding_type = 3','Interpreter','none');

% Make sure function worked
assert(isequal(round(normal_unit_vectors_at_midpoints,4),[0 1; 1 0]));
assert(isequal(round(normal_unit_vectors_at_joints,4),[0 1; round([1 1]./(2^0.5),4); 1 0]));

% Flag = 4
subplot(1,4,4);
flag_rounding_type = 4; % Define the rounding type

% Call the function
[normal_unit_vectors_at_midpoints, normal_unit_vectors_at_joints] = ...
    fcn_Path_findPathOrthogonalVectors(path,flag_rounding_type, figNum);
title('flag_rounding_type = 4','Interpreter','none');

% Make sure function worked
assert(isequal(round(normal_unit_vectors_at_midpoints,4),[0 1; 1 0]));
assert(isequal(round(normal_unit_vectors_at_joints,4),[-1 0; round([1 1]./(2^0.5),4); 0 -1]));

sgtitle('Function: fcn_Path_findPathOrthogonalVectors, showing effect of flag_rounding_type','Interpreter','none')


% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% Real path examples
figNum = 10004;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

flag_rounding_type = 1; % Define the rounding type

% Fill in some dummy data
paths = fcn_Path_fillSamplePaths;


for i_Path = 1:3
    temp_figNum = figNum + i_Path - 1;  % Define the figure
    figure(temp_figNum);
    clf;
    
    % Call the function
    [~, ~] = ...
        fcn_Path_findPathOrthogonalVectors(paths{i_Path},flag_rounding_type, temp_figNum);
end



%% TEST case 29001 - wrong inputs give a clear message
% Each row: a call with a wrong input, and a part of the message it must give
wrong_calls = {
    @() fcn_Path_findPathOrthogonalVectors([0 0; 10 0],5), 'Unrecognized method';
    @() fcn_Path_findPathOrthogonalVectors([0 0 0 0; 1 0 0 0],1,-1), '2D or 3D vector'};
for ith_call = 1:size(wrong_calls,1)
    errorMessage = '';
    try
        wrong_calls{ith_call,1}();
    catch ME
        errorMessage = ME.message;
    end
    assert(contains(errorMessage,wrong_calls{ith_call,2}));
end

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

path = [0 0; 4 0];  
flag_rounding_type = 1; % Define the rounding type

% Call the function
[normal_unit_vectors_at_midpoints, normal_unit_vectors_at_joints] = ...
    fcn_Path_findPathOrthogonalVectors(path,flag_rounding_type, []);

% Make sure function worked
assert(isequal(round(normal_unit_vectors_at_midpoints,4),[0 1]));
assert(isequal(round(normal_unit_vectors_at_joints,4),[0 1; 0 1]));


% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: Demo of fast mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

path = [0 0; 4 0];  
flag_rounding_type = 1; % Define the rounding type

% Call the function
[normal_unit_vectors_at_midpoints, normal_unit_vectors_at_joints] = ...
    fcn_Path_findPathOrthogonalVectors(path,flag_rounding_type, -1);

% Make sure function worked
assert(isequal(round(normal_unit_vectors_at_midpoints,4),[0 1]));
assert(isequal(round(normal_unit_vectors_at_joints,4),[0 1; 0 1]));


% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: Fast mode comparisons\n',figNum);
figure(figNum);
close(figNum);

path = [0 0; 4 0];  
flag_rounding_type = 1; % Define the rounding type

Niterations = 100;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    [normal_unit_vectors_at_midpoints, normal_unit_vectors_at_joints] = ...
        fcn_Path_findPathOrthogonalVectors(path,flag_rounding_type, []);

end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    [normal_unit_vectors_at_midpoints, normal_unit_vectors_at_joints] = ...
        fcn_Path_findPathOrthogonalVectors(path,flag_rounding_type, -1);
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

%% BUG case 90001 - a sloped 3D path gives the same vectors as from above
% The z-component must be zero. Before the 2026_12_25 fix, the vectors kept
% the slope of the path, and flag 4 gave an error.
pathXYZ = [0 0 0; 4 0 3; 4 4 3; 0 4 6];
for flag_rounding_type = 1:4
    [midpoints_2D, joints_2D] = fcn_Path_findPathOrthogonalVectors(pathXYZ(:,1:2),flag_rounding_type,-1);
    [midpoints_3D, joints_3D] = fcn_Path_findPathOrthogonalVectors(pathXYZ,flag_rounding_type,-1);
    assert(isequal(midpoints_3D,[midpoints_2D zeros(3,1)]));
    assert(isequal(joints_3D,[joints_2D zeros(4,1)]));
end

%% BUG case 90002 - a path that turns straight back on itself
% The two normals cancel, so their average has no direction. Before the
% 2026_12_26 fix, the result was NaN. Now the prior segment's vector is used.
for flag_rounding_type = 3:4
    [~, joints] = fcn_Path_findPathOrthogonalVectors([0 0; 1 0; 0 0],flag_rounding_type,-1);
    assert(isequal(joints(2,:),[0 1]));
end

%% BUG case 90003 - repeated points, and vertical steps of a 3D path
% These have no direction as seen from above. Before the 2026_12_27 fix, the
% vectors there were NaN. Now they are those of the segment before the step, or,
% at the start, of the first segment that has a length.
step_in_middle = [0 0 0; 2 0 0; 2 0 1; 2 0 2; 2 4 2];
step_at_start  = [0 0 0; 0 0 1; 0 4 1];
step_at_end    = [0 0 0; 4 0 0; 4 0 1];
[midpoints, joints] = fcn_Path_findPathOrthogonalVectors(step_in_middle);
assert(isequal(midpoints,[0 1 0; 0 1 0; 0 1 0; -1 0 0]));
assert(isequal(joints,[0 1 0; 0 1 0; 0 1 0; 0 1 0; -1 0 0]));
assert(isequal(fcn_Path_findPathOrthogonalVectors(step_at_start),[-1 0 0; -1 0 0]));
assert(isequal(fcn_Path_findPathOrthogonalVectors(step_at_end),[0 1 0; 0 1 0]));
assert(isequal(fcn_Path_findPathOrthogonalVectors(step_in_middle(:,1:2)),midpoints(:,1:2))); % repeated points in 2D
for flag_rounding_type = 1:4
    [midpoints, joints] = fcn_Path_findPathOrthogonalVectors(step_in_middle,flag_rounding_type,-1);
    assert(~any(isnan([midpoints; joints]),'all'));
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
