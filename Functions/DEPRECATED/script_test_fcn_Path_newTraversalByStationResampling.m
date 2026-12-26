% script_test_fcn_Path_newTraversalByStationResampling
% Tests the function: fcn_Path_newTraversalByStationResampling

% Revision history
%     2022_01_05: 
%     -- wrote the code originally

close all;


%% BASIC example: - start at zero
figNum = 10001;
titleString = sprintf('BASIC example: start at zero');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Fill in sample paths (as a starter)
basic_path = [0 0; 10 0; 20 0];
input_traversal = fcn_Path_convertPathToTraversalStructure(basic_path);

% Redecimate the traversal at 1-meter increments
interval = 5;
new_stations    = (0:interval:5)';

% Call the function
new_traversal = fcn_Path_newTraversalByStationResampling(input_traversal, new_stations, figNum);

% Update title
title(titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(new_traversal));
assert(isfield(new_traversal,'X'))
assert(isfield(new_traversal,'Y'))
assert(isfield(new_traversal,'Z'))
assert(isfield(new_traversal,'Diff'))
assert(isfield(new_traversal,'Station'))
assert(isfield(new_traversal,'Yaw'))

% Check variable sizes
NreferencePoints = length(new_stations(:,1));
assert(isequal(size(new_traversal.X),[NreferencePoints 1]));
assert(isequal(size(new_traversal.Y),[NreferencePoints 1]));
assert(isequal(size(new_traversal.Z),[NreferencePoints 1]));
assert(isequal(size(new_traversal.Diff),[NreferencePoints 2]));
assert(isequal(size(new_traversal.Station),[NreferencePoints 1]));
assert(isequal(size(new_traversal.Yaw),[NreferencePoints-1 1]));

% Check variable values
assert(isequal(round(new_traversal.X,4),[0; 5]));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% BASIC example: start at one
figNum = 10002;
titleString = sprintf('BASIC example: start at one');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); 

% Fill in sample paths (as a starter)
basic_path = [0 0; 10 0; 20 0];
input_traversal = fcn_Path_convertPathToTraversalStructure(basic_path);

% Redecimate the traversal at 1-meter increments
interval = 5;
new_stations    = (1:interval:6)';

% Call the function
new_traversal = fcn_Path_newTraversalByStationResampling(input_traversal, new_stations, figNum);

% Update title
title(titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(new_traversal));
assert(isfield(new_traversal,'X'))
assert(isfield(new_traversal,'Y'))
assert(isfield(new_traversal,'Z'))
assert(isfield(new_traversal,'Diff'))
assert(isfield(new_traversal,'Station'))
assert(isfield(new_traversal,'Yaw'))

% Check variable sizes
NreferencePoints = length(new_stations(:,1));
assert(isequal(size(new_traversal.X),[NreferencePoints 1]));
assert(isequal(size(new_traversal.Y),[NreferencePoints 1]));
assert(isequal(size(new_traversal.Z),[NreferencePoints 1]));
assert(isequal(size(new_traversal.Diff),[NreferencePoints 2]));
assert(isequal(size(new_traversal.Station),[NreferencePoints 1]));
assert(isequal(size(new_traversal.Yaw),[NreferencePoints-1 1]));

% Check variable values
assert(isequal(round(new_traversal.X,4),[1; 6]));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC example: first point before start
figNum = 10003;
titleString = sprintf('BASIC example: first point before start');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); 

% Fill in sample paths (as a starter)
basic_path = [0 0; 10 0; 20 0];
input_traversal = fcn_Path_convertPathToTraversalStructure(basic_path);

% Redecimate the traversal
interval = 5;
new_stations    = (-5:interval:0)';

% Call the function
new_traversal = fcn_Path_newTraversalByStationResampling(input_traversal, new_stations, figNum);

% Update title
title(titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(new_traversal));
assert(isfield(new_traversal,'X'))
assert(isfield(new_traversal,'Y'))
assert(isfield(new_traversal,'Z'))
assert(isfield(new_traversal,'Diff'))
assert(isfield(new_traversal,'Station'))
assert(isfield(new_traversal,'Yaw'))

% Check variable sizes
NreferencePoints = length(new_stations(:,1));
assert(isequal(size(new_traversal.X),[NreferencePoints 1]));
assert(isequal(size(new_traversal.Y),[NreferencePoints 1]));
assert(isequal(size(new_traversal.Z),[NreferencePoints 1]));
assert(isequal(size(new_traversal.Diff),[NreferencePoints 2]));
assert(isequal(size(new_traversal.Station),[NreferencePoints 1]));
assert(isequal(size(new_traversal.Yaw),[NreferencePoints-1 1]));

% Check variable values
assert(isequal(round(new_traversal.X,4),new_stations));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% BASIC example: perfect overlap
figNum = 10004;
titleString = sprintf('BASIC example: perfect overlap');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum);

% Fill in sample paths (as a starter)
basic_path = [0 0; 10 0; 20 0];
input_traversal = fcn_Path_convertPathToTraversalStructure(basic_path);

% Redecimate the traversal at 1-meter increments
interval = 10;
new_stations    = (0:interval:20)';

% Call the function
new_traversal = fcn_Path_newTraversalByStationResampling(input_traversal, new_stations, figNum);

% Update title
title(titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(new_traversal));
assert(isfield(new_traversal,'X'))
assert(isfield(new_traversal,'Y'))
assert(isfield(new_traversal,'Z'))
assert(isfield(new_traversal,'Diff'))
assert(isfield(new_traversal,'Station'))
assert(isfield(new_traversal,'Yaw'))

% Check variable sizes
NreferencePoints = length(new_stations(:,1));
assert(isequal(size(new_traversal.X),[NreferencePoints 1]));
assert(isequal(size(new_traversal.Y),[NreferencePoints 1]));
assert(isequal(size(new_traversal.Z),[NreferencePoints 1]));
assert(isequal(size(new_traversal.Diff),[NreferencePoints 2]));
assert(isequal(size(new_traversal.Station),[NreferencePoints 1]));
assert(isequal(size(new_traversal.Yaw),[NreferencePoints-1 1]));

% Check variable values
assert(isequal(round(new_traversal.X,4),new_stations));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC example: none on traversal
figNum = 10005;
titleString = sprintf('BASIC example: none on traversal');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum);

% Fill in sample paths (as a starter)
basic_path = [0 0; 10 0; 20 0];
input_traversal = fcn_Path_convertPathToTraversalStructure(basic_path);

% Redecimate the traversal at 1-meter increments
interval = 5;
new_stations    = (-10:interval:-5)';

% Call the function
new_traversal = fcn_Path_newTraversalByStationResampling(input_traversal, new_stations, figNum);

% Update title
title(titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(new_traversal));
assert(isfield(new_traversal,'X'))
assert(isfield(new_traversal,'Y'))
assert(isfield(new_traversal,'Z'))
assert(isfield(new_traversal,'Diff'))
assert(isfield(new_traversal,'Station'))
assert(isfield(new_traversal,'Yaw'))

% Check variable sizes
NreferencePoints = length(new_stations(:,1));
assert(isequal(size(new_traversal.X),[NreferencePoints 1]));
assert(isequal(size(new_traversal.Y),[NreferencePoints 1]));
assert(isequal(size(new_traversal.Z),[NreferencePoints 1]));
assert(isequal(size(new_traversal.Diff),[NreferencePoints 2]));
assert(isequal(size(new_traversal.Station),[NreferencePoints 1]));
assert(isequal(size(new_traversal.Yaw),[NreferencePoints-1 1]));

% Check variable values
assert(isequal(round(new_traversal.X,4),new_stations));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% ADVANCED test: using a real traversal
figNum = 20001;
titleString = sprintf('ADVANCED test: using a real traversal');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum);

% Fill in sample paths (as a starter)
paths_array = fcn_Path_fillSamplePaths;
input_traversal = fcn_Path_convertPathToTraversalStructure(paths_array{1});

% Redecimate the traversal at 1-meter increments
interval = 10;
new_stations    = (0:interval:input_traversal.Station(end))';

% Call the function
new_traversal = fcn_Path_newTraversalByStationResampling(input_traversal, new_stations, figNum);

% Update title
title(titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(new_traversal));
assert(isfield(new_traversal,'X'))
assert(isfield(new_traversal,'Y'))
assert(isfield(new_traversal,'Z'))
assert(isfield(new_traversal,'Diff'))
assert(isfield(new_traversal,'Station'))
assert(isfield(new_traversal,'Yaw'))

% Check variable sizes
NreferencePoints = length(new_stations(:,1));
assert(isequal(size(new_traversal.X),[NreferencePoints 1]));
assert(isequal(size(new_traversal.Y),[NreferencePoints 1]));
assert(isequal(size(new_traversal.Z),[NreferencePoints 1]));
assert(isequal(size(new_traversal.Diff),[NreferencePoints 2]));
assert(isequal(size(new_traversal.Station),[NreferencePoints 1]));
assert(isequal(size(new_traversal.Yaw),[NreferencePoints-1 1]));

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
input_traversal = fcn_Path_convertPathToTraversalStructure(paths_array{1});

% Redecimate the traversal at 1-meter increments
interval = 10;
new_stations    = (0:interval:input_traversal.Station(end))';

% Call the function
new_traversal = fcn_Path_newTraversalByStationResampling(input_traversal, new_stations, ([]));

% Check variable types
assert(isstruct(new_traversal));
assert(isfield(new_traversal,'X'))
assert(isfield(new_traversal,'Y'))
assert(isfield(new_traversal,'Z'))
assert(isfield(new_traversal,'Diff'))
assert(isfield(new_traversal,'Station'))
assert(isfield(new_traversal,'Yaw'))

% Check variable sizes
NreferencePoints = length(new_stations(:,1));
assert(isequal(size(new_traversal.X),[NreferencePoints 1]));
assert(isequal(size(new_traversal.Y),[NreferencePoints 1]));
assert(isequal(size(new_traversal.Z),[NreferencePoints 1]));
assert(isequal(size(new_traversal.Diff),[NreferencePoints 2]));
assert(isequal(size(new_traversal.Station),[NreferencePoints 1]));
assert(isequal(size(new_traversal.Yaw),[NreferencePoints-1 1]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: Demo of fast mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);


% Fill in sample paths (as a starter)
paths_array = fcn_Path_fillSamplePaths;
input_traversal = fcn_Path_convertPathToTraversalStructure(paths_array{1});

% Redecimate the traversal at 1-meter increments
interval = 10;
new_stations    = (0:interval:input_traversal.Station(end))';

% Call the function
new_traversal = fcn_Path_newTraversalByStationResampling(input_traversal, new_stations, (-1));

% Check variable types
assert(isstruct(new_traversal));
assert(isfield(new_traversal,'X'))
assert(isfield(new_traversal,'Y'))
assert(isfield(new_traversal,'Z'))
assert(isfield(new_traversal,'Diff'))
assert(isfield(new_traversal,'Station'))
assert(isfield(new_traversal,'Yaw'))

% Check variable sizes
NreferencePoints = length(new_stations(:,1));
assert(isequal(size(new_traversal.X),[NreferencePoints 1]));
assert(isequal(size(new_traversal.Y),[NreferencePoints 1]));
assert(isequal(size(new_traversal.Z),[NreferencePoints 1]));
assert(isequal(size(new_traversal.Diff),[NreferencePoints 2]));
assert(isequal(size(new_traversal.Station),[NreferencePoints 1]));
assert(isequal(size(new_traversal.Yaw),[NreferencePoints-1 1]));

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
input_traversal = fcn_Path_convertPathToTraversalStructure(paths_array{1});

% Redecimate the traversal at 1-meter increments
interval = 10;
new_stations    = (0:interval:input_traversal.Station(end))';

Niterations = 100;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    new_traversal = fcn_Path_newTraversalByStationResampling(input_traversal, new_stations, ([]));
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    new_traversal = fcn_Path_newTraversalByStationResampling(input_traversal, new_stations, (-1));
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



%% BUG case 90001 - heights are resampled also
% They became zero before the 2026_12_26 fix
input_traversal = fcn_Path_convertPathToTraversalStructure([0 0 0; 4 0 3; 8 0 6],-1);
new_traversal = fcn_Path_newTraversalByStationResampling(input_traversal,[0; 2.5; 10]);
assert(max(abs([new_traversal.X new_traversal.Y new_traversal.Z] - [0 0 0; 2 0 1.5; 8 0 6]),[],'all')<1E-12);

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
