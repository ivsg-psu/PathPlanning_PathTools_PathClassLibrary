% script_test_fcn_Path_findCenterlineVoteFromPathToPath
% Tests the following:
%    [centerline_points_projected,unit_vectors_orthogonal] = ...
%     fcn_Path_findCenterlineVoteFromPathToPath(...
%     from_path,to_path,(flag_rounding_type),(search_radius),(figNum))

% Revision history:
% 2023_09_04 by S. Brennan
% - first write of the code
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Case 90101 now expects the heights of 3D paths, which were left out
% - Added cases 90102 and 90103, for the heights of 3D paths

close all;


%% Basic demonstration of fcn_Path_findCenterlineVoteFromPathToPath
figNum = 10001;
titleString = sprintf('Finds the center projected from one path toward another');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

from_path = [0 0; 1 1; 2 1; 3 4];
to_path   = from_path + ones(length(from_path(:,1)),1)*[0 1];


flag_rounding_type = 1;
search_radius = 10;
flag_project_full_distance = 0;

[centerline_points_projected,unit_vectors_orthogonal] = ...
    fcn_Path_findCenterlineVoteFromPathToPath(...
    from_path,to_path,(flag_rounding_type),(search_radius),(flag_project_full_distance), (figNum));
title(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(centerline_points_projected));
assert(isnumeric(unit_vectors_orthogonal));

% Check variable sizes
Nfrom = length(from_path(:,1));
assert(isequal(size(centerline_points_projected),[Nfrom 2]));
assert(isequal(size(unit_vectors_orthogonal),[Nfrom 2]));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% Basic demonstration of fcn_Path_findCenterlineVoteFromPathToPath
figNum = 10002;
titleString = sprintf('Shows that if the serach distance is too small, nothing is returned');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

from_path = [0 0; 1 1; 2 1; 3 4];
to_path   = from_path + ones(length(from_path(:,1)),1)*[0 1];


flag_rounding_type = 1;
search_radius = 0.1;
flag_project_full_distance = 0;

[centerline_points_projected,unit_vectors_orthogonal] = ...
    fcn_Path_findCenterlineVoteFromPathToPath(...
    from_path,to_path,(flag_rounding_type),(search_radius),(flag_project_full_distance), (figNum));
title(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(centerline_points_projected));
assert(isnumeric(unit_vectors_orthogonal));

% Check variable sizes
Nfrom = length(from_path(:,1));
assert(isequal(size(centerline_points_projected),[Nfrom 2]));
assert(isequal(size(unit_vectors_orthogonal),[Nfrom 2]));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% Basic demonstration 3 of fcn_Path_findCenterlineVoteFromPathToPath
figNum = 10003;
titleString = sprintf('Swap from and to paths to show how that full projection returns mapping of 1 onto 2');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;


from_path = [0 0; 1 1; 2 1; 3 4];
to_path   = from_path + ones(length(from_path(:,1)),1)*[0 1];


flag_rounding_type = 1;
search_radius = 10;
flag_project_full_distance = 1;

[centerline_points_projected,unit_vectors_orthogonal] = ...
    fcn_Path_findCenterlineVoteFromPathToPath(...
    from_path,to_path,(flag_rounding_type),(search_radius),(flag_project_full_distance), (figNum));
title(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(centerline_points_projected));
assert(isnumeric(unit_vectors_orthogonal));

% Check variable sizes
Nfrom = length(from_path(:,1));
assert(isequal(size(centerline_points_projected),[Nfrom 2]));
assert(isequal(size(unit_vectors_orthogonal),[Nfrom 2]));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% Call the center calculation function
figNum = 10004;
titleString = sprintf('Shows the center calculation for realistic path');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Fill in sample paths (as a starter)
paths = fcn_Path_fillSamplePaths;

from_path =  paths{1};
to_path =  paths{2};
flag_rounding_type = 1;
search_radius = 10;
flag_project_full_distance = 0;

[centerline_points_projected,unit_vectors_orthogonal] = ...
    fcn_Path_findCenterlineVoteFromPathToPath(...
    from_path,to_path,(flag_rounding_type),(search_radius),(flag_project_full_distance), (figNum));
title(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(centerline_points_projected));
assert(isnumeric(unit_vectors_orthogonal));

% Check variable sizes
Nfrom = length(from_path(:,1));
assert(isequal(size(centerline_points_projected),[Nfrom 2]));
assert(isequal(size(unit_vectors_orthogonal),[Nfrom 2]));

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

from_path = [0 0; 1 1; 2 1; 3 4];
to_path   = from_path + ones(length(from_path(:,1)),1)*[0 1];


flag_rounding_type = 1;
search_radius = 0.1;
flag_project_full_distance = 0;

[centerline_points_projected,unit_vectors_orthogonal] = ...
    fcn_Path_findCenterlineVoteFromPathToPath(...
    from_path,to_path,(flag_rounding_type),(search_radius),(flag_project_full_distance), ([]));

% Check variable types
assert(isnumeric(centerline_points_projected));
assert(isnumeric(unit_vectors_orthogonal));

% Check variable sizes
Nfrom = length(from_path(:,1));
assert(isequal(size(centerline_points_projected),[Nfrom 2]));
assert(isequal(size(unit_vectors_orthogonal),[Nfrom 2]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: Demo of fast mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

from_path = [0 0; 1 1; 2 1; 3 4];
to_path   = from_path + ones(length(from_path(:,1)),1)*[0 1];


flag_rounding_type = 1;
search_radius = 0.1;
flag_project_full_distance = 0;

[centerline_points_projected,unit_vectors_orthogonal] = ...
    fcn_Path_findCenterlineVoteFromPathToPath(...
    from_path,to_path,(flag_rounding_type),(search_radius),(flag_project_full_distance), (-1));

% Check variable types
assert(isnumeric(centerline_points_projected));
assert(isnumeric(unit_vectors_orthogonal));

% Check variable sizes
Nfrom = length(from_path(:,1));
assert(isequal(size(centerline_points_projected),[Nfrom 2]));
assert(isequal(size(unit_vectors_orthogonal),[Nfrom 2]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: Fast mode comparisons\n',figNum);
figure(figNum);
close(figNum);

from_path = [0 0; 1 1; 2 1; 3 4];
to_path   = from_path + ones(length(from_path(:,1)),1)*[0 1];


flag_rounding_type = 1;
search_radius = 0.1;
flag_project_full_distance = 0;

Niterations = 100;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    [centerline_points_projected,unit_vectors_orthogonal] = ...
        fcn_Path_findCenterlineVoteFromPathToPath(...
        from_path,to_path,(flag_rounding_type),(search_radius),(flag_project_full_distance), ([]));
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    [centerline_points_projected,unit_vectors_orthogonal] = ...
        fcn_Path_findCenterlineVoteFromPathToPath(...
        from_path,to_path,(flag_rounding_type),(search_radius),(flag_project_full_distance), (-1));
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



%% BUG case 90101 - 3D paths give the same results as their XY
% These stopped with an error before the 2026_12_26 fix. (The stations of
% sloped paths differ, but there is one result for each point of the path.)
from_path = [0 0 0; 5 0 1; 10 0 3];
to_path   = [0 2 0; 10 2 4];
[points_2D, vectors_2D] = fcn_Path_findCenterlineVoteFromPathToPath(from_path(:,1:2),to_path(:,1:2));
[points_3D, vectors_3D] = fcn_Path_findCenterlineVoteFromPathToPath(from_path,to_path);
assert(max(abs(points_2D - [0 1; 5 1; 10 1]),[],'all')<1E-12);
assert(isequal(size(points_3D),[3 3]) && isequal(size(vectors_3D),[3 3]));
assert(max(abs(points_3D(:,1:2) - points_2D),[],'all')<1E-12 && max(abs(vectors_3D(:,1:2) - vectors_2D),[],'all')<1E-12);

%% BUG case 90102 - the heights of 3D paths
% The heights were left out before the 2026_12_27 change. The "to" path has
% heights of 1, 3 and 5 beside the three points of the "from" path.
from_path = [0 0 0; 4 0 3; 8 0 3];
to_path   = [0 2 1; 8 2 5];
[center_points, vectors] = fcn_Path_findCenterlineVoteFromPathToPath(from_path,to_path,1,10,0);
full_points = fcn_Path_findCenterlineVoteFromPathToPath(from_path,to_path,1,10,1);
assert(max(abs(center_points - [0 1 0.5; 4 1 3; 8 1 4]),[],'all')<1E-12); % Average height
assert(max(abs(full_points - [0 2 1; 4 2 3; 8 2 5]),[],'all')<1E-12);     % Height of the "to" path
assert(max(abs(vectors - [1 0 0; 1 0 0; 1 0 0]),[],'all')<1E-12);         % Level vectors

% If only one path is 3D, there are no heights to average
assert(isequal(size(fcn_Path_findCenterlineVoteFromPathToPath(from_path,to_path(:,1:2))),[3 2]));
assert(isequal(size(fcn_Path_findCenterlineVoteFromPathToPath(from_path(:,1:2),to_path)),[3 2]));

%% BUG case 90103 - the heights of 3D paths where the projection hits nothing
% The first point has no hit, so it uses the distance (2) and the difference
% in height (2) of the second point
from_path = [0 0 0; 4 0 3; 8 0 3];
to_path   = [4 2 5; 8 2 5];
center_points = fcn_Path_findCenterlineVoteFromPathToPath(from_path,to_path,1,10,0);
full_points   = fcn_Path_findCenterlineVoteFromPathToPath(from_path,to_path,1,10,1);
assert(max(abs(center_points - [0 1 1; 4 1 4; 8 1 4]),[],'all')<1E-12);
assert(max(abs(full_points - [0 2 2; 4 2 5; 8 2 5]),[],'all')<1E-12);

% With a search radius that is too small, nothing is hit at all
center_points = fcn_Path_findCenterlineVoteFromPathToPath(from_path,to_path,1,0.1,0);
assert(isequal(size(center_points),[3 3]) && all(isnan(center_points),'all'));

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
