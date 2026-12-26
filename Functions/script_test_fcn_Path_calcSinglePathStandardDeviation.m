% script_test_fcn_Path_calcSinglePathStandardDeviation.m
% Tests fcn_Path_calcSinglePathStandardDeviation
       
% Revision history:
% 2021_01_05
% - first write of the code
% 2021_01_07
% - minor clean-up of comments
% 2021_01_07:
% - fixed typos in comments, and in header
% 2025_06_23 - S. Brennan
% - Updated debugging and input checks
% 2025_07_01 - S. Brennan
% - Rewrote function without traversal type inputs

close all

%% Test case 1: basic call for one trajectory
figNum = 10001;
fprintf(1,'Figure %.0f: Basic demo 1 \n',figNum);
figure(figNum); close(figNum);

% Fill in sample paths (as a starter)
paths_array = fcn_Path_fillSamplePaths;

std_deviation = fcn_Path_calcSinglePathStandardDeviation(paths_array{1}, (figNum));

% Check variable types
assert(isnumeric(std_deviation));

% Check variable sizes
assert(isequal(size(std_deviation),[1 1]));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% Test case 2: advanced call for one trajectory - specify figure
figNum = 10002;
fprintf(1,'Figure %.0f: Basic demo 2 \n',figNum);
figure(figNum); close(figNum);

% Fill in sample paths (as a starter)
paths_array = fcn_Path_fillSamplePaths;

std_deviation = fcn_Path_calcSinglePathStandardDeviation(paths_array{1}, (figNum));

% Check variable types
assert(isnumeric(std_deviation));

% Check variable sizes
assert(isequal(size(std_deviation),[1 1]));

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

std_deviation = fcn_Path_calcSinglePathStandardDeviation(paths_array{1},[]);

% Check variable types
assert(isnumeric(std_deviation));

% Check variable sizes
assert(isequal(size(std_deviation),[1 1]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: Demo of fast mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% Fill in sample paths (as a starter)
paths_array = fcn_Path_fillSamplePaths;

std_deviation = fcn_Path_calcSinglePathStandardDeviation(paths_array{1},-1);

% Check variable types
assert(isnumeric(std_deviation));

% Check variable sizes
assert(isequal(size(std_deviation),[1 1]));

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

Niterations = 100;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    std_deviation = fcn_Path_calcSinglePathStandardDeviation(paths_array{1},[]);
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    std_deviation = fcn_Path_calcSinglePathStandardDeviation(paths_array{1},-1);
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



%% BUG case 90001 - 3D paths, and paths with 2 points
% Both stopped with an error before the 2026_12_26 fix. Deviations are
% lateral, so a 3D path gives the same as its XY. A straight line has none.
pathXYZ = [0 0 0; 5 1 2; 10 0 7; 15 3 1];
assert(isequal(fcn_Path_calcSinglePathStandardDeviation(pathXYZ,[]), fcn_Path_calcSinglePathStandardDeviation(pathXYZ(:,1:2),[])));
assert(0==fcn_Path_calcSinglePathStandardDeviation([0 0; 100 0],[]));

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
