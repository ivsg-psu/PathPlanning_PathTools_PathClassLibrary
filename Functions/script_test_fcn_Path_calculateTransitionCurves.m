% script_test_fcn_Path_calculateTransitionCurves
% Tests fcn_Path_calculateTransitionCurves
       
% Revision history:
%  2023_07_17
%  -- first write of the code by V. Wagh (vbw5054@psu.edu)
%  2023_07_31 by S. Brennan (sbrennan@psu.edu)
%  -- added assertions
%  -- slight reformatting, including renaming segments to paths
% 2023_08_09 by S. Brennan
% - Converted this function over to Path library from LoadWZ librar
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Added cases 90103 and 90104, for 3D paths
% - Added case 90105, for paths that no curve can join
% - Added case 90106, for a path that starts exactly on the other

%% clear the workspace
close all


% Clear any old variables
clear test_traversals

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
%% Basic example 1: simple line segment with straight lines and positive radius
figNum = 10001;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

path_1 = [0 0; 4 4];
path_2 = [4 1; 1 4];
radius_of_curve = 1;
plot_color = [];
plot_line_width = [];
plot_text = '';
number_of_points_on_curve = 50;

[ TransitionCurves, ...
    closest_path_point1, closest_path_point2,...
    angle_point1_radians,angle_point2_radians] = ...
    fcn_Path_calculateTransitionCurves(...
    path_1, ...
    path_2,...
    radius_of_curve, ...
    number_of_points_on_curve,...
    plot_color,...
    plot_line_width,...
    plot_text,...
    figNum);

% Check the size of the vectors
assert(length(TransitionCurves(:,1))==number_of_points_on_curve);
assert(isscalar(closest_path_point1(:,1)));
assert(isscalar(closest_path_point2(:,1)));

% Check the angles
assert(isequal(round(angle_point1_radians,4),round(-pi/4,4)));
assert(abs(angle_point2_radians - pi/4)<eps*1000);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% Basic example 2: simple line segment with straight lines and negative radius
figNum = 10002;
fprintf(1,'Figure %.0f: basic demo 2\n',figNum);
figure(figNum); clf;


path_1 = [0 0; 4 4];
path_2 = flipud([4 1; 1 4]);  % <--- note direction change
radius_of_curve = 1;
plot_color = [];
plot_line_width = [];
plot_text = '';
number_of_points_on_curve = 50;

[ TransitionCurves, ...
    closest_path_point1, closest_path_point2,...
    angle_point1_radians,angle_point2_radians] = ...
    fcn_Path_calculateTransitionCurves(...
    path_1, ...
    path_2,...
    radius_of_curve, ...
    number_of_points_on_curve,...
    plot_color,...
    plot_line_width,...
    plot_text,...
    figNum);

% Check the size of the vectors
assert(length(TransitionCurves(:,1))==number_of_points_on_curve);
assert(isscalar(closest_path_point1(:,1)));
assert(isscalar(closest_path_point2(:,1)));
assert(isscalar(angle_point1_radians(:,1)));
assert(isscalar(angle_point2_radians(:,1)));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% Basic example 3: simple line segment with line changing direction 
figNum = 10003;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

path_1 = flipud([0 0; 4 4]); % <--- note direction change
path_2 = flipud([4 1; 1 4]);  % <--- note direction change
radius_of_curve = 1;
plot_color = [];
plot_line_width = [];
plot_text = '';
number_of_points_on_curve = 50;

[ TransitionCurves, ...
    closest_path_point1, closest_path_point2,...
    angle_point1_radians,angle_point2_radians] = ...
    fcn_Path_calculateTransitionCurves(...
    path_1, ...
    path_2,...
    radius_of_curve, ...
    number_of_points_on_curve,...
    plot_color,...
    plot_line_width,...
    plot_text,...
    figNum);

% Check the size of the vectors
assert(length(TransitionCurves(:,1))==number_of_points_on_curve);
assert(isscalar(closest_path_point1(:,1)));
assert(isscalar(closest_path_point2(:,1)));
assert(isscalar(angle_point1_radians(:,1)));
assert(isscalar(angle_point2_radians(:,1)));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% Basic example 4: simple line segment with line changing direction 
figNum = 10004;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

path_1 = flipud([0 0; 4 4]); % <--- note direction change
path_2 = [4 1; 1 4]; 
radius_of_curve = 1;
plot_color = [];
plot_line_width = [];
plot_text = '';
number_of_points_on_curve = 50;

[ TransitionCurves, ...
    closest_path_point1, closest_path_point2,...
    angle_point1_radians,angle_point2_radians] = ...
    fcn_Path_calculateTransitionCurves(...
    path_1, ...
    path_2,...
    radius_of_curve, ...
    number_of_points_on_curve,...
    plot_color,...
    plot_line_width,...
    plot_text,...
    figNum);

% Check the size of the vectors
assert(length(TransitionCurves(:,1))==number_of_points_on_curve);
assert(isscalar(closest_path_point1(:,1)));
assert(isscalar(closest_path_point2(:,1)));
assert(isscalar(angle_point1_radians(:,1)));
assert(isscalar(angle_point2_radians(:,1)));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% Basic example 5a: simple curve, outside fit
figNum = 100051;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;


th = linspace( pi/2, -pi/2, 100);
Radius = 10;  %or whatever radius you want
semi_circle_x = Radius*cos(th) + 5;
semi_circle_y = Radius*sin(th) + 4;
path_1 = [semi_circle_x', semi_circle_y'];
path_2 = [5 0; 30 0];
radius_of_curve = 6;
number_of_points_on_curve = 50;
plot_color = [];
plot_line_width = 3;
plot_text = 'Transition_Curve';

[ TransitionCurves, ...
    closest_path_point1, closest_path_point2,...
    angle_point1_radians,angle_point2_radians] = ...
    fcn_Path_calculateTransitionCurves(...
    path_1, ...
    path_2,...
    radius_of_curve, ...
    number_of_points_on_curve,...
    plot_color,...
    plot_line_width,...
    plot_text,...
    figNum);

% Check the size of the vectors
assert(length(TransitionCurves(:,1))==number_of_points_on_curve);
assert(isscalar(closest_path_point1(:,1)));
assert(isscalar(closest_path_point2(:,1)));
assert(isscalar(angle_point1_radians(:,1)));
assert(isscalar(angle_point2_radians(:,1)));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% Basic example 5b: simple curve, inside fit
figNum = 100052;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;


figure(figNum);
clf;
hold on;
grid on;


th = linspace( pi/2, -pi/2, 100);
Radius = 10;  %or whatever radius you want
semi_circle_x = Radius*cos(th) + 5;
semi_circle_y = Radius*sin(th) + 4;
path_1 = [semi_circle_x', semi_circle_y'];
path_2 = [5 0; 30 0];
radius_of_curve = 2;
number_of_points_on_curve = 50;
plot_color = [];
plot_line_width = 3;
plot_text = 'Transition_Curve';

[ TransitionCurves, ...
    closest_path_point1, closest_path_point2,...
    angle_point1_radians,angle_point2_radians] = ...
    fcn_Path_calculateTransitionCurves(...
    path_2, ...
    path_1,...
    radius_of_curve, ...
    number_of_points_on_curve,...
    plot_color,...
    plot_line_width,...
    plot_text,...
    figNum);

% Check the size of the vectors
assert(length(TransitionCurves(:,1))==number_of_points_on_curve);
assert(isscalar(closest_path_point1(:,1)));
assert(isscalar(closest_path_point2(:,1)));
assert(isscalar(angle_point1_radians(:,1)));
assert(isscalar(angle_point2_radians(:,1)));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% Basic example 5c: simple curve, inside fit, other direction
figNum = 100053;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;


figure(figNum);
clf;
hold on;
grid on;


th = linspace( pi/2, -pi/2, 100);
Radius = 10;  %or whatever radius you want
semi_circle_x = Radius*cos(th) + 5;
semi_circle_y = Radius*sin(th) + 4;
path_1 = [semi_circle_x', semi_circle_y'];
path_2 = [5 0; 30 0];
radius_of_curve = 2;
number_of_points_on_curve = 50;
plot_color = [];
plot_line_width = 3;
plot_text = 'Transition_Curve';

[ TransitionCurves, ...
    closest_path_point1, closest_path_point2,...
    angle_point1_radians,angle_point2_radians] = ...
    fcn_Path_calculateTransitionCurves(...
    path_2, ...
    flipud(path_1),...
    radius_of_curve, ...
    number_of_points_on_curve,...
    plot_color,...
    plot_line_width,...
    plot_text,...
    figNum);

% Check the size of the vectors
assert(length(TransitionCurves(:,1))==number_of_points_on_curve);
assert(isscalar(closest_path_point1(:,1)));
assert(isscalar(closest_path_point2(:,1)));
assert(isscalar(angle_point1_radians(:,1)));
assert(isscalar(angle_point2_radians(:,1)));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% Basic example 5d: simple curve, inside fit, other direction, coarse
figNum = 100054;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

th = linspace( pi/2, -pi/2, 5);
Radius = 10;  %or whatever radius you want
semi_circle_x = Radius*cos(th) + 5;
semi_circle_y = Radius*sin(th) + 4;
path_1 = [semi_circle_x', semi_circle_y'];
path_2 = [5 0; 30 0];
radius_of_curve = 5;
number_of_points_on_curve = 50;
plot_color = [];
plot_line_width = 3;
plot_text = 'Transition_Curve';

[ TransitionCurves, ...
    closest_path_point1, closest_path_point2,...
    angle_point1_radians,angle_point2_radians] = ...
    fcn_Path_calculateTransitionCurves(...
    path_2, ...
    flipud(path_1),...
    radius_of_curve, ...
    number_of_points_on_curve,...
    plot_color,...
    plot_line_width,...
    plot_text,...
    figNum);

% Check the size of the vectors
assert(length(TransitionCurves(:,1))==number_of_points_on_curve);
assert(isscalar(closest_path_point1(:,1)));
assert(isscalar(closest_path_point2(:,1)));
assert(isscalar(angle_point1_radians(:,1)));
assert(isscalar(angle_point2_radians(:,1)));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%%  Basic example 6a: multiple intersections between the line segments 
figNum = 100061;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;


path_1 = [2 2; 5 8];
path_2 = [3 2; 3 6; 5 6];
radius_of_curve = 2;

plot_color = [];
plot_line_width = [];
plot_text = [];

number_of_points_on_curve = 50;
[ TransitionCurves, ...
    closest_path_point1, closest_path_point2,...
    angle_point1_radians,angle_point2_radians] = ...
    fcn_Path_calculateTransitionCurves(...
    path_1, ...
    path_2,...
    radius_of_curve, ...
    number_of_points_on_curve,...
    plot_color,...
    plot_line_width,...
    plot_text,...
    figNum);

% Check the size of the vectors
assert(length(TransitionCurves(:,1))==number_of_points_on_curve);
assert(isscalar(closest_path_point1(:,1)));
assert(isscalar(closest_path_point2(:,1)));
assert(isscalar(angle_point1_radians(:,1)));
assert(isscalar(angle_point2_radians(:,1)));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%%  Basic example 6b: multiple intersections between the line segments 
figNum = 100062;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;


path_1 = [2 2; 5 8];
path_2 = [5 2; 2 6; 5 6];
radius_of_curve = 2;

plot_color = [];
plot_line_width = [];
plot_text = [];

number_of_points_on_curve = 50;
[ TransitionCurves, ...
    closest_path_point1, closest_path_point2,...
    angle_point1_radians,angle_point2_radians] = ...
    fcn_Path_calculateTransitionCurves(...
    path_1, ...
    path_2,...
    radius_of_curve, ...
    number_of_points_on_curve,...
    plot_color,...
    plot_line_width,...
    plot_text,...
    figNum);

% Check the size of the vectors
assert(length(TransitionCurves(:,1))==number_of_points_on_curve);
assert(isscalar(closest_path_point1(:,1)));
assert(isscalar(closest_path_point2(:,1)));
assert(isscalar(angle_point1_radians(:,1)));
assert(isscalar(angle_point2_radians(:,1)));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%%  Basic example 7: multiple intersections between the line segments 
figNum = 10007;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;


path_1 = [2 2; 5 8];
path_2 = [5 2; 2 6; 5 6];
radius_of_curve = 2;
number_of_points_on_curve = 50;

plot_color = [];
plot_line_width = [];
plot_text = '';

[ TransitionCurves, ...
    closest_path_point1, closest_path_point2,...
    angle_point1_radians,angle_point2_radians] = ...
    fcn_Path_calculateTransitionCurves(...
    path_1, ...
    path_2,...
    radius_of_curve, ...
    number_of_points_on_curve,...
    plot_color,...
    plot_line_width,...
    plot_text,...
    figNum);

% Check the size of the vectors
assert(length(TransitionCurves(:,1))==number_of_points_on_curve);
assert(isscalar(closest_path_point1(:,1)));
assert(isscalar(closest_path_point2(:,1)));
assert(isscalar(angle_point1_radians(:,1)));
assert(isscalar(angle_point2_radians(:,1)));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% HARD example 8: line segments have infinite intersections for a period
% figNum = 10008;
% fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
% figure(figNum); clf;
% 
% 
% path_1 = [0 0; 4 4; 6 6; 10 5];
% path_2 = [4 1; 4 3; 5 5; 7 7; 5 10];
% radius_of_curve = 1;
% 
% plot_color = [];
% plot_line_width = [];
% plot_text = '';
% 
% number_of_points_on_curve = 50;
% 
% [ TransitionCurves, ...
%     closest_path_point1, closest_path_point2,...
%     angle_point1_radians,angle_point2_radians] = ...
%     fcn_Path_calculateTransitionCurves(...
%     path_1, ...
%     path_2,...
%     radius_of_curve, ...
%     number_of_points_on_curve,...
%     plot_color,...
%     plot_line_width,...
%     plot_text,...
%     figNum);
% 
% % Check the size of the vectors
% assert(length(TransitionCurves(:,1))==number_of_points_on_curve);
% assert(length(closest_path_point1(:,1))==1);
% assert(length(closest_path_point2(:,1))==1);
% assert(length(angle_point1_radians(:,1))==1);
% assert(length(angle_point2_radians(:,1))==1);
% 
% % Make sure plot opened up
% assert(isequal(get(gcf,'Number'),figNum));


%% Example for which code breaks
% should get error: Lines are collinear, curve is not possible between them

% figNum = 10009;
% fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
% figure(figNum); clf;
% 
% 
% path_1 = [4 9; 4 5; 2 2];
% path_2 = [4 9; 4 2];
% radius_of_curve = 2;
% number_of_points_on_curve = 50;
% 
% plot_color = [];
% plot_line_width = [];
% plot_text = '';
% 
% [ TransitionCurves, ...
%     closest_path_point1, closest_path_point2,...
%     angle_point1_radians,angle_point2_radians] = ...
%     fcn_Path_calculateTransitionCurves(...
%     path_1, ...
%     path_2,...
%     radius_of_curve, ...
%     number_of_points_on_curve,...
%     plot_color,...
%     plot_line_width,...
%     plot_text,...
%     figNum);
% 
% % Check the size of the vectors
% assert(length(TransitionCurves(:,1))==number_of_points_on_curve);
% assert(length(closest_path_point1(:,1))==1);
% assert(length(closest_path_point2(:,1))==1);
% assert(length(angle_point1_radians(:,1))==1);
% assert(length(angle_point2_radians(:,1))==1);
% 
% % Make sure plot opened up
% assert(isequal(get(gcf,'Number'),figNum));


%% TEST case 29001 - wrong inputs give a clear message
% Each row: a call with a wrong input, and a part of the message it must give
wrong_calls = {
    @() fcn_Path_calculateTransitionCurves([0 0; 10 0],[10 5; 10 -5],1,1), 'greater than or equal to 2'};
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

path_1 = [0 0; 4 4];
path_2 = [4 1; 1 4];
radius_of_curve = 1;
plot_color = [];
plot_line_width = [];
plot_text = '';
number_of_points_on_curve = 50;

[ TransitionCurves, ...
    closest_path_point1, closest_path_point2,...
    angle_point1_radians,angle_point2_radians] = ...
    fcn_Path_calculateTransitionCurves(...
    path_1, ...
    path_2,...
    radius_of_curve, ...
    number_of_points_on_curve,...
    plot_color,...
    plot_line_width,...
    plot_text,...
    []);

% Check the size of the vectors
assert(length(TransitionCurves(:,1))==number_of_points_on_curve);
assert(isscalar(closest_path_point1(:,1)));
assert(isscalar(closest_path_point2(:,1)));

% Check the angles
assert(isequal(round(angle_point1_radians,4),round(-pi/4,4)));
assert(abs(angle_point2_radians - pi/4)<eps*1000);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: Demo of fast mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

path_1 = [0 0; 4 4];
path_2 = [4 1; 1 4];
radius_of_curve = 1;
plot_color = [];
plot_line_width = [];
plot_text = '';
number_of_points_on_curve = 50;

[ TransitionCurves, ...
    closest_path_point1, closest_path_point2,...
    angle_point1_radians,angle_point2_radians] = ...
    fcn_Path_calculateTransitionCurves(...
    path_1, ...
    path_2,...
    radius_of_curve, ...
    number_of_points_on_curve,...
    plot_color,...
    plot_line_width,...
    plot_text,...
    -1);

% Check the size of the vectors
assert(length(TransitionCurves(:,1))==number_of_points_on_curve);
assert(isscalar(closest_path_point1(:,1)));
assert(isscalar(closest_path_point2(:,1)));

% Check the angles
assert(isequal(round(angle_point1_radians,4),round(-pi/4,4)));
assert(abs(angle_point2_radians - pi/4)<eps*1000);
% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: Fast mode comparisons\n',figNum);
figure(figNum);
close(figNum);

path_1 = [0 0; 4 4];
path_2 = [4 1; 1 4];
radius_of_curve = 1;
plot_color = [];
plot_line_width = [];
plot_text = '';
number_of_points_on_curve = 50;

Niterations = 10;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    [ TransitionCurves, ...
        closest_path_point1, closest_path_point2,...
        angle_point1_radians,angle_point2_radians] = ...
        fcn_Path_calculateTransitionCurves(...
        path_1, ...
        path_2,...
        radius_of_curve, ...
        number_of_points_on_curve,...
        plot_color,...
        plot_line_width,...
        plot_text,...
        []);

end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    [ TransitionCurves, ...
        closest_path_point1, closest_path_point2,...
        angle_point1_radians,angle_point2_radians] = ...
        fcn_Path_calculateTransitionCurves(...
        path_1, ...
        path_2,...
        radius_of_curve, ...
        number_of_points_on_curve,...
        plot_color,...
        plot_line_width,...
        plot_text,...
        -1);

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

%% BUG 

%% FAIL CASES
if 1==0
    %% Case where paths completely overlap
    figNum = 4500;
    path_1 = [0 0; 4 4];
    path_2 = path_1;
    radius_of_curve = 1;
    plot_color = [];
    plot_line_width = [];
    plot_text = '';
    number_of_points_on_curve = 50;
    [ TransitionCurves, ...
        closest_path_point1, closest_path_point2,...
        angle_point1_radians,angle_point2_radians] = ...
        fcn_Path_calculateTransitionCurves(...
        path_1, ...
        path_2,...
        radius_of_curve, ...
        number_of_points_on_curve,...
        plot_color,...
        plot_line_width,...
        plot_text,...
        figNum);
end


%% BUG case 90101 - paths that cross more than once
% Path 1 goes to the left, and crosses path 2 first at X = 8, then at X = 2.
% Before the 2026_12_26 fix, the crossing with the smallest X was used.
[transition_curve, curve_start, curve_end] = fcn_Path_calculateTransitionCurves([10 0; 0 0],[8 -5; 8 5; 2 5; 2 -5],1);
assert(max(abs(curve_start - [9 0]))<1E-10 && max(abs(curve_end - [8 1]))<1E-10);
assert(max(abs(sum((transition_curve - [9 1]).^2,2).^0.5 - 1))<1E-10); % on the circle around [9 1]

%% BUG case 90102 - a negative radius, for a right turn
% This stopped with an error before the 2026_12_26 fix, although the header
% asks for it
[curve_negative, curve_start, curve_end] = fcn_Path_calculateTransitionCurves([0 0; 10 0],[10 5; 10 -5],-2);
curve_positive = fcn_Path_calculateTransitionCurves([0 0; 10 0],[10 5; 10 -5],2);
assert(max(abs(curve_start - [8 0]))<1E-10 && max(abs(curve_end - [10 -2]))<1E-10);
assert(isequal(curve_negative,curve_positive));

%% BUG case 90103 - 3D paths
% These were refused before the 2026_12_27 change. The curve leaves path 1 at
% X = 8, where its height is 8, and meets path 2 at Y = -2, where its height
% is 6. Five points on the curve have evenly spaced heights between these.
figNum = 90103;
path_1 = [0 0 0; 10 0 10];
path_2 = [10 5 20; 10 -5 0];
[curve_3D, start_3D, end_3D, angle_1_3D, angle_2_3D] = fcn_Path_calculateTransitionCurves(path_1,path_2,2,5,[],[],'',figNum);
[curve_2D, start_2D, end_2D, angle_1_2D, angle_2_2D] = fcn_Path_calculateTransitionCurves(path_1(:,1:2),path_2(:,1:2),2,5);
assert(max(abs(start_3D - [8 0 8]))<1E-10 && max(abs(end_3D - [10 -2 6]))<1E-10);
assert(max(abs(curve_3D(:,3) - [8; 7.5; 7; 6.5; 6]))<1E-10);

% Seen from above, the results are those of the 2D paths
assert(isequal(curve_3D(:,1:2),curve_2D) && isequal(start_3D(1:2),start_2D) && isequal(end_3D(1:2),end_2D));
assert(isequal([angle_1_3D angle_2_3D],[angle_1_2D angle_2_2D]));

% If only one path is 3D, only XY is given
assert(isequal(fcn_Path_calculateTransitionCurves(path_1,path_2(:,1:2),2,5),curve_2D));

%% BUG case 90104 - a 3D curve that starts and ends beyond the ends of the paths
% The curve starts at X = 3, just after the end of path 1, which climbs 1 for
% each 1 along X. It ends at Y = 2, just before the start of path 2, which
% climbs 2 for each 1 along Y: 0.1 before its start, it is 0.2 lower.
[curve_3D, start_3D, end_3D] = fcn_Path_calculateTransitionCurves([0 0 0; 2.9 0 2.9],[5 2.1 10; 5 6.1 18],2);
assert(max(abs(start_3D - [3 0 3]))<1E-10 && max(abs(end_3D - [5 2 9.8]))<1E-10);
assert(max(abs(curve_3D([1 end],:) - [start_3D; end_3D]),[],'all')<1E-10);

%% BUG case 90105 - paths that no curve can join give a clear message
% Before the 2026_12_27 fix, paths that never cross stopped with "Index in
% position 2 exceeds array bounds", and paths on one line with "Inputs must be
% scalars"
cases = {
    [0 0; 10 0],     [0 5; 10 5],     1,   'Paths never intersect';    % parallel
    [0 0 0; 10 0 1], [0 5 0; 10 5 1], 1,   'Paths never intersect';    % parallel, 3D
    [0 0; 1 0],      [50 5; 50 10],   1,   'Paths never intersect';    % too far apart
    [0 0; 10 0],     [0 0; 10 0],     1,   'Paths are collinear';      % the same path
    [0 0; 10 0],     [5 0; 20 0],     1,   'Paths are collinear';      % on one line, same direction
    [0 0; 10 0],     [20 0; 5 0],     1,   'Paths are collinear';      % on one line, opposite direction
    [0 0; 10 0; 10 1], [8 -1; 8 1; 9 1], 500, 'No intersections found'}; % the radius is too large
for ith_case = 1:size(cases,1)
    for flag_fast = 0:1
        figNum = [];
        if flag_fast
            figNum = -1;
        end
        errorMessage = '';
        try
            fcn_Path_calculateTransitionCurves(cases{ith_case,1},cases{ith_case,2},cases{ith_case,3},[],[],[],[],figNum);
        catch ME
            errorMessage = ME.message;
        end
        assert(startsWith(errorMessage,cases{ith_case,4}));
    end
end

%% BUG case 90106 - path 2 starts exactly on path 1, then bends back
% Path 2 leaves to the left, so the curve goes around [9.5 0.5]. Before the
% 2026_12_27 fix, the direction of its second segment was used, which points to
% the right, and the curve was on the wrong side.
[transition_curve, curve_start, curve_end] = fcn_Path_calculateTransitionCurves([0 0; 10 0],[10 0; 10 2; 20 -20],0.5);
assert(max(abs(curve_start - [9.5 0]))<1E-10 && max(abs(curve_end - [10 0.5]))<1E-10);
assert(max(abs(sum((transition_curve - [9.5 0.5]).^2,2).^0.5 - 0.5))<1E-10); % on the circle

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


