% script_test_fcn_Path_findCenterPathBetweenTwoPaths
% Tests the following:
%    center_path = ...
%     fcn_Path_findCenterPathBetweenTwoPaths(...
%     first_path,second_path,(flag_rounding_type),(search_radius),(figNum))

% Revision history:
% 2023_09_04 by S. Brennan
% - first write of the code
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Added cases 90102 to 90104, for 3D paths
% 2026_12_27 by S. Brennan (drafted with Claude)
% - Added TEST case 29001, for inputs that no case had tried
% - Added BUG case 90105, for a sharp bend

close all;



%% Basic demo 
figNum = 10001;
titleString = sprintf('Basic demonstration of fcn_Path_findCenterPathBetweenTwoPaths');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

first_path = [0 0; 1 1; 2 1; 3 2];
second_path   = [0.5 1.5; 1.5 2.1; 4 6];

flag_rounding_type = 1;
search_radius = 10;

center_path = ...
    fcn_Path_findCenterPathBetweenTwoPaths(...
    first_path,second_path,(flag_rounding_type),(search_radius),(figNum));
title(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(center_path));

% Check variable sizes
assert(length(center_path(:,1)) == (length(first_path(:,1)) + length(second_path(:,1))));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% Demonstration of fcn_Path_findCenterPathBetweenTwoPaths
figNum = 10002;
titleString = sprintf('Slightly different example');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

first_path = [0 0; 1 1; 2 1; 3 4];
second_path   = first_path + ones(length(first_path(:,1)),1)*[0 1];

flag_rounding_type = 1;
search_radius = 10;

center_path = ...
    fcn_Path_findCenterPathBetweenTwoPaths(...
    first_path,second_path,(flag_rounding_type),(search_radius),(figNum));
title(titleString, 'Interpreter','none');


% Check variable types
assert(isnumeric(center_path));

% Check variable sizes
assert(length(center_path(:,1)) == (length(first_path(:,1)) + length(second_path(:,1))));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% Demonstration of effect of flag_rounding_type
titleString = sprintf('effect of flag_rounding_type');
figNum = 10003;
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

first_path = [0 0; 1 1; 2 1; 3 2];
second_path   = [0.5 1.5; 1.5 2.1; 4 6];

search_radius = 10;


for flag_rounding_type = 1:3
    subplot(2,2,flag_rounding_type);
    hold on;
    grid on;
    axis equal;
    center_path = ...
        fcn_Path_findCenterPathBetweenTwoPaths(...
        first_path,second_path,(flag_rounding_type),(search_radius),(figNum));
    title(sprintf('flag_rounding_type: %.0d',flag_rounding_type),'Interpreter','none');
end
sgtitle(titleString,'Interpreter','none');

% Check variable types
assert(isnumeric(center_path));

% Check variable sizes
assert(length(center_path(:,1)) == (length(first_path(:,1)) + length(second_path(:,1))));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% Test case where first path is not intersecting second path with any projections
figNum = 10004;
titleString = sprintf('first path is not intersecting second path with any projections');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

first_path = [0 0; 10 0];
second_path   = [1 1; 9 1];

flag_rounding_type = 1;
search_radius = 10;

center_path = ...
    fcn_Path_findCenterPathBetweenTwoPaths(...
    first_path,second_path,(flag_rounding_type),(search_radius),(figNum));
title(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(center_path));

% Check variable sizes
assert(length(center_path(:,1)) == (length(first_path(:,1)) + length(second_path(:,1))));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% Test case where second path is not intersecting first path with any projections
figNum = 10005;
titleString = sprintf('second path is not intersecting first path with any projections');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

second_path = [0 0; 10 0];
first_path   = [1 1; 9 1];

flag_rounding_type = 1;
search_radius = 10;

center_path = ...
    fcn_Path_findCenterPathBetweenTwoPaths(...
    first_path,second_path,(flag_rounding_type),(search_radius),(figNum));
title(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(center_path));

% Check variable sizes
assert(length(center_path(:,1)) == (length(first_path(:,1)) + length(second_path(:,1))));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% Test case where first path and second path splay
figNum = 10006;
titleString = sprintf('first path and second path splay');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

first_path = [-5 0; 0 0; 10 0; 30 0];
second_path   = [-5 5; 1 5; 11 11; 30 11];

flag_rounding_type = 1;
search_radius = 20;

center_path = ...
    fcn_Path_findCenterPathBetweenTwoPaths(...
    first_path,second_path,(flag_rounding_type),(search_radius),(figNum));
title(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(center_path));

% Check variable sizes
assert(length(center_path(:,1)) == (length(first_path(:,1)) + length(second_path(:,1))));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% Call the center calculation using a real-world path
figNum = 10007;
titleString = sprintf('center calculation using a real-world path');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

paths = fcn_Path_fillSamplePaths;
first_path = paths{1};
second_path = paths{2};

flag_rounding_type = 1;
search_radius = 10;

center_path = ...
    fcn_Path_findCenterPathBetweenTwoPaths(...
    first_path,second_path,(flag_rounding_type),(search_radius),(figNum));
title(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(center_path));

% Check variable sizes
assert(length(center_path(:,1)) == (length(first_path(:,1)) + length(second_path(:,1))));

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

first_path = [0 0; 1 1; 2 1; 3 2];
second_path   = [0.5 1.5; 1.5 2.1; 4 6];

flag_rounding_type = 1;
search_radius = 10;

center_path = ...
    fcn_Path_findCenterPathBetweenTwoPaths(...
    first_path,second_path,(flag_rounding_type),(search_radius),([]));

% Check variable types
assert(isnumeric(center_path));

% Check variable sizes
assert(length(center_path(:,1)) == (length(first_path(:,1)) + length(second_path(:,1))));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: Demo of fast mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

first_path = [0 0; 1 1; 2 1; 3 2];
second_path   = [0.5 1.5; 1.5 2.1; 4 6];

flag_rounding_type = 1;
search_radius = 10;

center_path = ...
    fcn_Path_findCenterPathBetweenTwoPaths(...
    first_path,second_path,(flag_rounding_type),(search_radius),(-1));

% Check variable types
assert(isnumeric(center_path));

% Check variable sizes
assert(length(center_path(:,1)) == (length(first_path(:,1)) + length(second_path(:,1))));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: Fast mode comparisons\n',figNum);
figure(figNum);
close(figNum);

first_path = [0 0; 1 1; 2 1; 3 2];
second_path   = [0.5 1.5; 1.5 2.1; 4 6];

flag_rounding_type = 1;
search_radius = 10;

Niterations = 100;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    center_path = ...
        fcn_Path_findCenterPathBetweenTwoPaths(...
        first_path,second_path,(flag_rounding_type),(search_radius),([]));

end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    center_path = ...
        fcn_Path_findCenterPathBetweenTwoPaths(...
        first_path,second_path,(flag_rounding_type),(search_radius),(-1));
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
    %% FAIL CASE: neither path has projections that intersect each other
    figNum = 90001;
    titleString = sprintf('FAIL CASE: neither path has projections that intersect each other');
    fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
    figure(figNum); clf;

    first_path = [0 0; 10 0];
    second_path   = [-1 0; -10 10];

    flag_rounding_type = 1;
    search_radius = 10;

    center_path = ...
        fcn_Path_findCenterPathBetweenTwoPaths(...
        first_path,second_path,(flag_rounding_type),(search_radius),(figNum));
    title(titleString, 'Interpreter','none');

end

%% BUG case 90101 - a short path beside a long one, with different numbers of points
% This stopped with an error before the 2026_12_26 fix. The paths are at
% Y = 0 and Y = 2, so the center must be at Y = 1, along the whole long path.
center_path = fcn_Path_findCenterPathBetweenTwoPaths([0 0; 10 0],[4 2; 5 2; 6 2]);
assert(max(abs(center_path(:,2)-1))<1E-6);
assert(all(diff(center_path(:,1))>=0) && abs(center_path(1,1))<1E-6 && abs(center_path(end,1)-10)<1E-6);

%% BUG case 90102 - 3D paths
% These were refused before the 2026_12_27 change. The second path has
% heights of 1, 3 and 5 beside the three points of the first path.
figNum = 90102;
first_path  = [0 0 0; 4 0 3; 8 0 3];
second_path = [0 2 1; 8 2 5];
[center_path, first_resampled, second_resampled] = fcn_Path_findCenterPathBetweenTwoPaths(first_path,second_path,1,10,figNum);
assert(max(abs(center_path - [0 1 0.5; 0 1 0.5; 4 1 3; 8 1 4; 8 1 4]),[],'all')<1E-6);
assert(max(abs(first_resampled - first_path),[],'all')<1E-6);
assert(max(abs(second_resampled - [0 2 1; 4 2 3; 8 2 5]),[],'all')<1E-6);

% If only one path is 3D, there are no heights to average
center_path_mixed = fcn_Path_findCenterPathBetweenTwoPaths(first_path,second_path(:,1:2));
assert(isequal(center_path_mixed, fcn_Path_findCenterPathBetweenTwoPaths(first_path(:,1:2),second_path(:,1:2))));

%% BUG case 90103 - a short 3D path beside a long one
% The ends of the long path are beside nothing, so they use the closest ends of
% the short path. For example, the first height is the average of 0 and 4.
center_path = fcn_Path_findCenterPathBetweenTwoPaths([0 0 0; 10 0 10],[4 2 4; 5 2 5; 6 2 6]);
assert(max(abs(center_path - [0 1 2; 4 1 4; 5 1 5; 6 1 6; 10 1 8]),[],'all')<1E-6);

%% BUG case 90104 - the XY of 3D results is the same as the 2D result
% Tested with level paths and with sloped paths
paths = fcn_Path_fillSamplePaths;
first_path  = paths{1};
second_path = paths{2};
for flag_rounding_type = 1:3
    [center_2D, first_2D, second_2D] = fcn_Path_findCenterPathBetweenTwoPaths(first_path,second_path,flag_rounding_type,10,-1);
    for slope = [0 0.1]
        [center_3D, first_3D, second_3D] = fcn_Path_findCenterPathBetweenTwoPaths(...
            [first_path 5+slope*first_path(:,1)],[second_path 7+slope*second_path(:,1)],flag_rounding_type,10,-1);
        assert(isequal(center_3D(:,1:2),center_2D));
        assert(isequal(first_3D(:,1:2),first_2D) && isequal(second_3D(:,1:2),second_2D));
        if 0==slope
            % The heights are 5 and 7, so the center is at 6
            assert(max(abs(center_3D(:,3)-6))<1E-6);
            assert(max(abs(first_3D(:,3)-5))<1E-6 && max(abs(second_3D(:,3)-7))<1E-6);
        end
    end
end

%% BUG case 90105 - the center path around a 90 degree corner
% Before the 2026_12_27 fix, the center jumped from the corner to the end of the
% road and back. The two roads are 2 m apart.
figNum = 90105;
first_path  = [0 0; 10 0; 10 10];
second_path = [0 2; 8 2; 8 10];
center_path = fcn_Path_findCenterPathBetweenTwoPaths(first_path,second_path,[],[],figNum);
assert(max(abs(center_path - [0 1; 0 1; 8 1; 10 1; 9 10; 9 10]),[],'all')<1E-6);

% With many points on each road, the center must never go back by more than the
% width of the road
first_path  = [(0:0.7:21)' zeros(31,1); 21*ones(29,1) (0.7:0.7:20.3)'];
second_path = [(0:0.5:19)' 2*ones(39,1); 19*ones(36,1) (2.5:0.5:20)'];
center_path = fcn_Path_findCenterPathBetweenTwoPaths(first_path,second_path);
assert(all(diff(center_path(:,1) + center_path(:,2))>-2));

%% TEST case 29001 - wrong inputs give a clear message
% Each row: a call with a wrong input, and a part of the message it must give
wrong_calls = {
    @() fcn_Path_findCenterPathBetweenTwoPaths([0 0; 10 0],[20 2; 30 2]), 'not aligned';
    @() fcn_Path_findCenterPathBetweenTwoPaths([0 0],[0 2; 10 2],[],[],-1), 'first_path must have at least 2 points';
    @() fcn_Path_findCenterPathBetweenTwoPaths([0 0; 10 0],[0 2],[],[],-1), 'second_path must have at least 2 points'};
for ith_call = 1:size(wrong_calls,1)
    errorMessage = '';
    try
        wrong_calls{ith_call,1}();
    catch ME
        errorMessage = ME.message;
    end
    assert(contains(errorMessage,wrong_calls{ith_call,2}));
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
