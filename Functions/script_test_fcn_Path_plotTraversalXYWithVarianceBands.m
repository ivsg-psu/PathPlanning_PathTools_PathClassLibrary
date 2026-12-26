% script_test_fcn_Path_plotTraversalXYWithVarianceBands
% Tests fcn_Path_plotTraversalXYWithVarianceBands
       
% Revision history:
%      2021_01_05
%      -- first write of the code
%      2021_01_07
%      -- fixed naming convention on functions to reflect change from path to
%      traversal notation
%      2021_01_08
%      -- more fixes
% 2026_12_26 - S. Brennan (drafted with Claude)
% - Added BUG case 90001

close all


%% Test case 1: basic call for one trajectory
figNum = 10001;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

% Fill in sample paths (as a starter)
paths = fcn_Path_fillSamplePaths;

% Pick first path 1s reference_traversal structure
reference_traversal = fcn_Path_convertPathToTraversalStructure(paths{1});

fcn_Path_plotTraversalXYWithVarianceBands(reference_traversal, [], figNum);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% Test case 2: advanced call for one trajectory - specify figure
figNum = 10002;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

% Fill in sample paths (as a starter)
paths = fcn_Path_fillSamplePaths;

% Pick first path 1s reference_traversal structure
reference_traversal = fcn_Path_convertPathToTraversalStructure(paths{1});

std_deviation = [];
fcn_Path_plotTraversalXYWithVarianceBands(reference_traversal,...
    std_deviation,figNum);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% Test case 3: advanced call for one trajectory - specify std_deviation
figNum = 10003;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

% Fill in sample paths (as a starter)
paths = fcn_Path_fillSamplePaths;

% Pick first path 1s reference_traversal structure
reference_traversal = fcn_Path_convertPathToTraversalStructure(paths{1});

std_deviation = 1;
fcn_Path_plotTraversalXYWithVarianceBands(reference_traversal,...
    std_deviation,figNum);
title(sprintf('Standard deviation: %.0d meters',std_deviation));

figNum = 32;
std_deviation = 2;
fcn_Path_plotTraversalXYWithVarianceBands(reference_traversal,...
    std_deviation,figNum);
title(sprintf('Standard deviation: %.0d meters',std_deviation));

figNum = 35;
std_deviation = 5;
fcn_Path_plotTraversalXYWithVarianceBands(reference_traversal,...
    std_deviation,figNum);
title(sprintf('Standard deviation: %.0d meters',std_deviation));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% Test case 4: advanced call for multiple trajectories
figNum = 10004;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

% Fill in sample paths (as a starter)
paths = fcn_Path_fillSamplePaths;

% Pick first path 1s reference_traversal structure
reference_traversal = fcn_Path_convertPathToTraversalStructure(paths{1});

std_deviation = 2;
for i_Path = 1:3
    reference_traversal = fcn_Path_convertPathToTraversalStructure(paths{i_Path});
    fcn_Path_plotTraversalXYWithVarianceBands(reference_traversal,...
        std_deviation,figNum);
end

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
paths = fcn_Path_fillSamplePaths;

% Pick first path 1s reference_traversal structure
reference_traversal = fcn_Path_convertPathToTraversalStructure(paths{1});

fcn_Path_plotTraversalXYWithVarianceBands(reference_traversal, [], []);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: Demo of fast mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% Fill in sample paths (as a starter)
paths = fcn_Path_fillSamplePaths;

% Pick first path 1s reference_traversal structure
reference_traversal = fcn_Path_convertPathToTraversalStructure(paths{1});

fcn_Path_plotTraversalXYWithVarianceBands(reference_traversal, [], -1);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: Fast mode comparisons\n',figNum);
figure(figNum);
close(figNum);

% Fill in sample paths (as a starter)
paths = fcn_Path_fillSamplePaths;

% Pick first path 1s reference_traversal structure
reference_traversal = fcn_Path_convertPathToTraversalStructure(paths{1});

Niterations = 100;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    fcn_Path_plotTraversalXYWithVarianceBands(reference_traversal, [], []);
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    fcn_Path_plotTraversalXYWithVarianceBands(reference_traversal, [], -1);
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



%% BUG case 90001 - the band has its full width at both ends (bug B007)
% Before the fix, the band shrank to a point at the start and end of the
% traversal
figNum = 90001;
fprintf(1,'Figure: %.0f: full width at both ends\n',figNum);
fh = figure(figNum); clf;
bent_traversal = fcn_Path_convertPathToTraversalStructure([0 0; 20 0; 35 10; 35 30],-1);
fcn_Path_plotTraversalXYWithVarianceBands(bent_traversal,1,figNum);
bandPieces = findobj(fh,'Type','patch');
bandCorners = unique(round(vertcat(bandPieces.Vertices),6),'rows');
assert(length(bandCorners(:,1))==8); % two corners beside each of the 4 points
assert(all(ismember([0 1; 0 -1; 34 30; 36 30],bandCorners(:,1:2),'rows')));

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
