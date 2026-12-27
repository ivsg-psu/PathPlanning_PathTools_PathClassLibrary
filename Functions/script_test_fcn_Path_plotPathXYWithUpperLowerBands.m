% script_test_fcn_Path_plotPathXYWithUpperLowerBands
% Tests fcn_Path_plotPathXYWithUpperLowerBands
       
% Revision history:
% 2022_01_03
% - first write of the code
% 2025_07_01 - S. Brennan
% - Removed traversal types, redid script/function based on
% plotTraversalXYWithUpperLowerBounds
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Added BUG case 90002, for 3D paths
% 2026_12_27 by S. Brennan (drafted with Claude)
% - Added TEST case 29001, for inputs that no case had tried

close all


%% Basic demo
figNum = 10001;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

middle_path = [0 0; 1 1; 4 0; 5 0.5];
upper_path = [0 2; 1 2; 3.9 3; 4.9 1.5];
lower_path = [0 -1; 0.9 0; 4.1 -3; 5.1 0];

fcn_Path_plotPathXYWithUpperLowerBands( middle_path, upper_path, lower_path, (figNum));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% TEST case 29001 - wrong inputs give a clear message
% Each row: a call with a wrong input, and a part of the message it must give
wrong_calls = {
    @() fcn_Path_plotPathXYWithUpperLowerBands([0 0; 10 0],[0 1; 10 1; 11 1],[0 -1; 10 -1]), 'upper_path must match';
    @() fcn_Path_plotPathXYWithUpperLowerBands([0 0; 10 0],[0 1; 10 1],[0 -1; 10 -1; 11 -1]), 'lower_path must match'};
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

% close all;
% fprintf(1,'Figure: 8XXXXXX: Demo of fast mode cases\n');
% 
% %% Basic example - NO FIGURE
% figNum = 80001;
% fprintf(1,'Figure: %.0f: Demo of fast mode, empty figNum\n',figNum);
% figure(figNum); close(figNum);
% 
% % Fill in sample paths (as a starter)
% paths_array = fcn_Path_fillSamplePaths;
% paths_to_check = paths_array{1}; % Pick first path as reference_traversal structure
% 
% diff_angles = fcn_Path_calcDiffAnglesBetweenPathSegments(paths_to_check,-1);
% 
% % Check variable types
% assert(isnumeric(diff_angles));
% 
% % Check variable sizes
% assert(isequal(size(diff_angles),[length(all_traversals.traversal{1}.X)-2 1]));
% 
% % Make sure plot did NOT open up
% figHandles = get(groot, 'Children');
% assert(~any(figHandles==figNum));
% 
% 
% %% Basic fast mode - NO FIGURE, FAST MODE
% figNum = 80002;
% fprintf(1,'Figure: %.0f: Demo of fast mode, figNum=-1\n',figNum);
% figure(figNum); close(figNum);
% 
% % Fill in sample paths (as a starter)
% paths_array = fcn_Path_fillSamplePaths;
% paths_to_check = paths_array{1}; % Pick first path as reference_traversal structure
% 
% diff_angles = fcn_Path_calcDiffAnglesBetweenPathSegments(paths_to_check,-1);
% 
% % Check variable types
% assert(isnumeric(diff_angles));
% 
% % Check variable sizes
% assert(isequal(size(diff_angles),[length(all_traversals.traversal{1}.X)-2 1]));
% 
% % Make sure plot did NOT open up
% figHandles = get(groot, 'Children');
% assert(~any(figHandles==figNum));
% 
% 
% %% Compare speeds of pre-calculation versus post-calculation versus a fast variant
% figNum = 80003;
% fprintf(1,'Figure: %.0f: Fast mode comparisons\n',figNum);
% figure(figNum);
% close(figNum);
% 
% % Fill in sample paths (as a starter)
% paths_array = fcn_Path_fillSamplePaths;
% paths_to_check = paths_array{1}; % Pick first path as reference_traversal structure
% 
% Niterations = 100;
% 
% % Do calculation without pre-calculation
% tic;
% for ith_test = 1:Niterations
%     % Call the function
%     diff_angles = fcn_Path_calcDiffAnglesBetweenPathSegments(paths_to_check,[]);
% end
% slow_method = toc;
% 
% % Do calculation with pre-calculation, FAST_MODE on
% tic;
% for ith_test = 1:Niterations
%     % Call the function
%     diff_angles = fcn_Path_calcDiffAnglesBetweenPathSegments(paths_to_check,-1);
% end
% fast_method = toc;
% 
% % Make sure plot did NOT open up
% figHandles = get(groot, 'Children');
% assert(~any(figHandles==figNum));
% 
% % Plot results as bar chart
% figure(373737);
% clf;
% hold on;
% 
% X = categorical({'Normal mode','Fast mode'});
% X = reordercats(X,{'Normal mode','Fast mode'}); % Forces bars to appear in this exact order, not alphabetized
% Y = [slow_method fast_method ]*1000/Niterations;
% bar(X,Y)
% ylabel('Execution time (Milliseconds)')
% 
% 
% % Make sure plot did NOT open up
% figHandles = get(groot, 'Children');
% assert(~any(figHandles==figNum));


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



%% BUG case 90001 - fast mode (-1) opens no figure
% It opened one before the 2026_12_26 fix
Nfigures = length(findall(groot,'Type','figure'));
fcn_Path_plotPathXYWithUpperLowerBands([0 0; 1 0],[0 1; 1 1],[0 -1; 1 -1],-1);
assert(Nfigures==length(findall(groot,'Type','figure')));

%% BUG case 90002 - 3D paths are drawn as seen from above
figNum = 90002;
fprintf(1,'Figure %.0f: 3D paths are drawn as seen from above\n',figNum);
fh = figure(figNum); clf;
middle_path = [0 0 0; 4 0 3; 8 0 3];
fcn_Path_plotPathXYWithUpperLowerBands(middle_path, middle_path+[0 1 0], middle_path-[0 1 0], figNum);
bandPieces = findobj(fh,'Type','patch');
bandCorners = vertcat(bandPieces.Vertices);
bandCorners = unique(bandCorners(:,1:2),'rows');
assert(isequal(bandCorners,[0 -1; 0 1; 4 -1; 4 1; 8 -1; 8 1]));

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

