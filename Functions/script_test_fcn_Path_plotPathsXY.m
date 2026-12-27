% script_test_fcn_Path_plotPathsXY.m
% Tests fcn_Path_plotPathsXY
       
% Revision history:
% 2020_11_10
% - first write of the code
% 2021_01_06
% - code clean-up to remove unneeded yaw function
% 2021_01_07
% - renamed function to show that traversals being used, not path
% - fixed small typo in function name
% 2025_07_01 - S. Brennan
% - removed traversal type to convert function to path type, using
% fcn_Path_plotTraversalsXY as template
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Added BUG case 90002, for paths with NaN values
% 2026_12_27 by S. Brennan (drafted with Claude)
% - Added TEST case 29001, for inputs that no case had tried

close all


%% Basic demo

figNum = 10001;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

% Fill in some dummy data
paths = fcn_Path_fillSamplePaths;

% Convert first 3 paths into traversals
data = cell(3,1);
for i_path = 1:3
    data{i_path} = paths{i_path};
end

fcn_Path_plotPathsXY(data, figNum);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% Show that can specify a figure
figNum = 10002;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

% Fill in some dummy data
paths = fcn_Path_fillSamplePaths;

% Convert first 3 paths into traversals
data = cell(3,1);
for i_path = 1:3
    data{i_path} = paths{i_path};
end

fcn_Path_plotPathsXY(data,figNum);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% TEST case 29001 - wrong inputs give a clear message
% Each row: a call with a wrong input, and a part of the message it must give
wrong_calls = {
    @() fcn_Path_plotPathsXY([0 0; 10 0]), 'must be a cell type';
    @() fcn_Path_plotPathsXY({[1; 2]}), 'N x 2 or N x 3'};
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



%% BUG case 90002 - a path with a NaN gap is plotted, with the gap
% It was refused before the 2026_12_27 change (Sean, Q022)
figNum = 90002;
gapPath = [0 0; 5 0; NaN NaN; 10 2; 15 2];
h = fcn_Path_plotPathsXY({gapPath},figNum);
assert(isequaln(get(h(1),'XData')',gapPath(:,1)) && isequaln(get(h(1),'YData')',gapPath(:,2)));

%% BUG case 90001 - fast mode (-1) opens no figure
% It opened one before the 2026_12_26 fix
Nfigures = length(findall(groot,'Type','figure'));
h = fcn_Path_plotPathsXY({[0 0; 1 1]},-1);
assert(isempty(h) && Nfigures==length(findall(groot,'Type','figure')));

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

