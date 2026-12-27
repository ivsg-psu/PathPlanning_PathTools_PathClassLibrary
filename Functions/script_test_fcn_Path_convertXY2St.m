% script_test_fcn_Path_convertXY2St.m
% This is a script to exercise the function: fcn_Path_convertXY2St.m
% This function was written on 2023_08_26 by S. Brennan, sbrennan@psu.edu

% Revision history:
% 2023_08_26 by S. Brennan
% - first write of the code
% 2026_12_25 by S. Brennan (drafted with Claude)
% - Added BUG cases 90001 to 90003, for 3D points
% 2026_12_27 by S. Brennan (drafted with Claude)
% - Added TEST case 29001, for inputs that no case had tried



close all;

%% Basic Example
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 
%   ____            _        ______                           _      
%  |  _ \          (_)      |  ____|                         | |     
%  | |_) | __ _ ___ _  ___  | |__  __  ____ _ _ __ ___  _ __ | | ___ 
%  |  _ < / _` / __| |/ __| |  __| \ \/ / _` | '_ ` _ \| '_ \| |/ _ \
%  | |_) | (_| \__ \ | (__  | |____ >  < (_| | | | | | | |_) | |  __/
%  |____/ \__,_|___/_|\___| |______/_/\_\__,_|_| |_| |_| .__/|_|\___|
%                                                      | |           
%                                                      |_|          
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Basic%20Example
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%§

%% BASIC example
% A simple line segment, a simple query, zero distance in rear segments
figNum = 10001;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

XY_points = [0 1];
referencePath = [-1 0; 1 0];
flag_snap_type = 1;

St_points = fcn_Path_convertXY2St(referencePath,XY_points, flag_snap_type,figNum);
expected_solution = [1 1];
assert(abs(sum((St_points - expected_solution).^2,2))<1E-10);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC example 
% A simple line segment, a simple query, zero distance in rear segments
figNum = 10002;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

XY_points = [0 1];
referencePath = [0 0; 2 2];
flag_snap_type = 1;

St_points = fcn_Path_convertXY2St(referencePath,XY_points, flag_snap_type,figNum);
expected_solution = [1 1]./(2^0.5);
assert(abs(sum((St_points - expected_solution).^2,2))<1E-10);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC example
% A simple line segment, a simple query, zero distance in rear segments
figNum = 10003;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

XY_points = [0 -1];
referencePath = [-1 0; 1 0];
flag_snap_type = 1;

St_points = fcn_Path_convertXY2St(referencePath,XY_points, flag_snap_type,figNum);
expected_solution = [1 -1];
assert(abs(sum((St_points - expected_solution).^2,2))<1E-10);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC example
% A simple line segment, a complex number in rear segments
figNum = 10004;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

XY_points = [-2 -1];
referencePath = [-1 0; 1 0];
flag_snap_type = 1;

St_points = fcn_Path_convertXY2St(referencePath,XY_points, flag_snap_type,figNum);
expected_solution = [-1 -1+1i];
assert(abs(sum((St_points - expected_solution).^2,2))<1E-10);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC example 
% A simple line egment, a complex number in front segments
figNum = 10005;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

XY_points = [2 1];
referencePath = [-1 0; 1 0];
flag_snap_type = 1;

St_points = fcn_Path_convertXY2St(referencePath,XY_points, flag_snap_type,figNum);
expected_solution = [3 1-1i];
assert(abs(sum((St_points - expected_solution).^2,2))<1E-10);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC example - many points
% A 90-degree line segment with multiple surrounding queries
figNum = 10006;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

XY_points = [-2 1; -1 1; 0 1; 1 1; 2 1; 2 0; 2 -1; 2 -2; 1 -2; 0 -2; 0 -1; -1 -1; -2 -1; -2 0];
referencePath = [-1 0; 1 0; 1 -1];
flag_snap_type = 1;

St_points = fcn_Path_convertXY2St(referencePath,XY_points, flag_snap_type,figNum);
assert(length(St_points(:,1))==length(XY_points(:,1)));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC example 6 - FLAG 1, use the prior segment
% A 90-degree line segment, a simple query, zero distance in rear segments
figNum = 10007;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

XY_points = [ 2 1];
referencePath = [-1 0; 1 0; 1 -1];
flag_snap_type = 1;

St_points = fcn_Path_convertXY2St(referencePath,XY_points, flag_snap_type,figNum);
expected_solution = [2 1-1i];
assert(abs(sum((St_points - expected_solution).^2,2))<1E-10);

%% BASIC example - FLAG 2
% A 90-degree line segment, a simple query, zero distance in rear segments
figNum = 10008;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

XY_points = [ 2 1];
referencePath = [-1 0; 1 0; 1 -1];
flag_snap_type = 2;

St_points = fcn_Path_convertXY2St(referencePath,XY_points, flag_snap_type,figNum);
expected_solution = [2 1+1i];
assert(abs(sum((St_points - expected_solution).^2,2))<1E-10);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC example - FLAG 3
% A 90-degree line segment, a simple query, zero distance in rear segments
figNum = 10009;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

XY_points = [ 2 1];
referencePath = [-1 0; 1 0; 1 -1];
flag_snap_type = 3;

St_points = fcn_Path_convertXY2St(referencePath,XY_points, flag_snap_type,figNum);
expected_solution = [2 2^0.5];
assert(abs(sum((St_points - expected_solution).^2,2))<1E-10);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% Illustrative example of fcn_Path_convertXY2St
figNum = 10010;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;


XY_points = [-2 -1; -1 0; -0.5 0.4; 0 0; 0.5 -0.5; 1 -0.4];
referencePath = [-3 -3; -1 -0.5; 0.5 0; 3 3];
flag_snap_type = 3;

St_points_XY = fcn_Path_convertXY2St(referencePath,XY_points, flag_snap_type);
St_points_ref = fcn_Path_convertXY2St(referencePath,referencePath, flag_snap_type);

subplot(1,2,1);
hold on;
grid on;
axis equal;

plot(XY_points(:,1),XY_points(:,2),'b.-','LineWidth',3,'MarkerSize',20)
plot(referencePath(:,1),referencePath(:,2),'r.-','LineWidth',3,'MarkerSize',20)
title('XY coordinates');

subplot(1,2,2);
hold on;
grid on;
axis equal;
plot(St_points_XY(:,1),St_points_XY(:,2),'b.-','LineWidth',3,'MarkerSize',20)
plot(St_points_ref(:,1),St_points_ref(:,2),'r.-','LineWidth',3,'MarkerSize',20)
title('St coordinates');

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% TEST case 29001 - wrong inputs give a clear message
% Each row: a call with a wrong input, and a part of the message it must give
wrong_calls = {
    @() fcn_Path_convertXY2St([0 0; 10 0],[1 0 0]), 'must match the dimension';
    @() fcn_Path_convertXY2St([0 0; 10 0],[1 0],'Height','full3D'), 'Unknown option';
    @() fcn_Path_convertXY2St([0 0; 10 0],[1 0],HeightMatching='3D'), 'fromAbove'};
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

XY_points = [0 1];
referencePath = [0 0; 2 2];
flag_snap_type = 1;

St_points = fcn_Path_convertXY2St(referencePath,XY_points, flag_snap_type,[]);
expected_solution = [1 1]./(2^0.5);
assert(abs(sum((St_points - expected_solution).^2,2))<1E-10);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: Demo of fast mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

XY_points = [0 1];
referencePath = [0 0; 2 2];
flag_snap_type = 1;

St_points = fcn_Path_convertXY2St(referencePath,XY_points, flag_snap_type,(-1));
expected_solution = [1 1]./(2^0.5);
assert(abs(sum((St_points - expected_solution).^2,2))<1E-10);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: Fast mode comparisons\n',figNum);
figure(figNum);
close(figNum);


XY_points = [0 1];
referencePath = [0 0; 2 2];
flag_snap_type = 1;

Niterations = 20;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    St_points = fcn_Path_convertXY2St(referencePath,XY_points, flag_snap_type,[]);
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    St_points = fcn_Path_convertXY2St(referencePath,XY_points, flag_snap_type,-1);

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

%% BUG case 90001 - 3D points give [S t h]
% The height was missing from the output before the 2026_12_25 fix. The
% path is a 3-4-5 ramp, then a level part.
XY_points = [2 1 4; 5 2 2; 2 0 1.5];
referencePath = [0 0 0; 4 0 3; 4 4 3];
flag_snap_type = 1;

St_points = fcn_Path_convertXY2St(referencePath, XY_points, flag_snap_type, -1);
assert(isequal(round(St_points,4),[2.5 1 2.5; 7 -1 -1; 2.5 0 0]));

%% BUG case 90002 - 3D points convert to St and back, for all options
rng(1);
referencePath = [0 0 0; 4 0 3; 4 4 3; 0 4 6; -3 9 6];
XY_points = -5 + 16*rand(200,3);
for flag_snap_type = 1:4
    St_points = fcn_Path_convertXY2St(referencePath, XY_points, flag_snap_type, -1);
    XY_points_calculated = fcn_Path_convertSt2XY(referencePath, St_points, flag_snap_type, -1);
    assert(max(abs(XY_points_calculated - XY_points),[],'all')<1E-10);
end
for flag_snap_type = 1:3
    St_points = fcn_Path_convertXY2St(referencePath, XY_points, flag_snap_type, -1, HeightMatching='full3D');
    XY_points_calculated = fcn_Path_convertSt2XY(referencePath, St_points, flag_snap_type, -1);
    assert(max(abs(XY_points_calculated - XY_points),[],'all')<1E-10);
end

%% BUG case 90003 - 3D points, with plotting
figNum = 90003;
fprintf(1,'Figure: %.0f: 3D points\n',figNum);
figure(figNum); clf;

St_points = fcn_Path_convertXY2St([0 0 0; 4 0 3; 4 4 3], [2 1 4; 5 2 2], 1, figNum, HeightMatching='fromAbove');
assert(isequal(size(St_points),[2 3]));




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

