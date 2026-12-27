% script_test_fcn_Path_findOrthogonalPathVectorsAtStations
% This is a script to exercise the function: fcn_Path_findOrthogonalPathVectorsAtStations.m.m
% This function was written on 2020_12_31 by S. Brennan
%     Modified on 2020_12_31 using script_test_fcn_Path_FindOrthogonalHitFromPathToPath
% Questions or comments? sbrennan@psu.edu

% Revision history
% 2020_12_31
% - first write of the code
% 2021_01_09
% - added more comments during clean-up
% 2022_01_03
% - added assertion tests
% 2025_06_23 - S. Brennan
% - Updated debugging and input checks
% 2025_07_01 - S. Brennan
% - Typo fixes in docstrings
% 2025_07_06 - S. Brennan
% - Added test to see if station is strictly increasing. Otherwise,
% interpolation will fail
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Added BUG case 90002, for 3D paths
% - Added BUG cases 90003 and 90004, for vertical steps

close all;

%% BASIC example - simple horizontal line
figNum = 10001;
fprintf(1,'Figure %.0f: BASIC example - simple horizontal line\n',figNum);
figure(figNum); clf;

stations = 1; % Define the station
flag_rounding_type = 1; % Define the rounding type

% Create a dummy central path
central_path = [0 0; 4 0];  

% Calculate the unit normal vectors at given stations and put results into
% the figure.
[unit_normal_vector_start, unit_normal_vector_end] = ...
    fcn_Path_findOrthogonalPathVectorsAtStations(...
    stations,central_path,flag_rounding_type,figNum); %#ok<*ASGLU>

% Make sure function worked
assert(isequal(round(unit_normal_vector_start,4),[ 1 0]));
assert(isequal(round(unit_normal_vector_end,4),[ 1 1]));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC example - simple horizontal line with flag type 4
figNum = 10002;
fprintf(1,'Figure %.0f: BASIC example - simple horizontal line with flag type 4\n',figNum);
figure(figNum); clf;

stations = linspace(0,4,10)'; % Define the stations
flag_rounding_type = 4; % Define the rounding type

% Create a dummy central path
central_path = [0 0; 4 0];  


% Calculate the unit normal vectors at given stations and put results into
% the figure.
[unit_normal_vector_start, unit_normal_vector_end] = ...
    fcn_Path_findOrthogonalPathVectorsAtStations(...
    stations,central_path,flag_rounding_type,figNum); 

% Make sure function worked
% assert(isequal(round(unit_normal_vector_start,4),[ 1 0]));
% assert(isequal(round(unit_normal_vector_end,4),[ 1 1]));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% BASIC example: angled line segment - flag 1
figNum = 10003;
fprintf(1,'Figure %.0f: BASIC example: angled line segment - flag 1\n',figNum);
figure(figNum); clf;

stations = 2;
flag_rounding_type = 1; % Define the rounding type
central_path = [0 0; 2 0; 2 -2];



% Calculate the unit normal vectors at given stations and put results into
% the figure.
[unit_normal_vector_start, unit_normal_vector_end] = ...
    fcn_Path_findOrthogonalPathVectorsAtStations(...
    stations,central_path,flag_rounding_type,figNum);

% Make sure function worked
assert(isequal(round(unit_normal_vector_start,4),[2 0]));
assert(isequal(round(unit_normal_vector_end,4),[ 2 1]));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% BASIC example: angled line segment - flag 2
figNum = 10004;
fprintf(1,'Figure %.0f: BASIC example: angled line segment - flag 2\n',figNum);
figure(figNum); clf;

stations = 2;
flag_rounding_type = 2; % Define the rounding type
central_path = [0 0; 2 0; 2 -2];


% Calculate the unit normal vectors at given stations and put results into
% the figure.
[unit_normal_vector_start, unit_normal_vector_end] = ...
    fcn_Path_findOrthogonalPathVectorsAtStations(...
    stations,central_path,flag_rounding_type,figNum);

% Make sure function worked
assert(isequal(round(unit_normal_vector_start,4),[2 0]));
assert(isequal(round(unit_normal_vector_end,4),[ 3 0]));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% BASIC example: angled line segment - flag 3
figNum = 10005;
fprintf(1,'Figure %.0f: BASIC example: angled line segment - flag 3\n',figNum);
figure(figNum); clf;

stations = 2;
flag_rounding_type = 3; % Define the rounding type
central_path = [0 0; 2 0; 2 -2];


% Calculate the unit normal vectors at given stations and put results into
% the figure.
[unit_normal_vector_start, unit_normal_vector_end] = ...
    fcn_Path_findOrthogonalPathVectorsAtStations(...
    stations,central_path,flag_rounding_type,figNum);

% Make sure function worked
assert(isequal(round(unit_normal_vector_start,4),[2 0]));
assert(isequal(round(unit_normal_vector_end,4),[2.7071 .7071]));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% BASIC example: angled line segment - flag 4
figNum = 10005;
fprintf(1,'Figure %.0f: BASIC example: angled line segment - flag 4\n',figNum);
figure(figNum); clf;

stations = 2;
flag_rounding_type = 4; % Define the rounding type
central_path = [0 0; 2 0; 2 -2];


% Calculate the unit normal vectors at given stations and put results into
% the figure.
[unit_normal_vector_start, unit_normal_vector_end] = ...
    fcn_Path_findOrthogonalPathVectorsAtStations(...
    stations,central_path,flag_rounding_type,figNum);

% Make sure function worked
assert(isequal(round(unit_normal_vector_start,4),[2 0]));
assert(isequal(round(unit_normal_vector_end,4),[2.7071 .7071]));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));



%% BASIC example - angled line segment adjacent to endpoint 
figNum = 10006;
fprintf(1,'Figure %.0f: BASIC example - angled line segment adjacent to endpoint \n',figNum);
figure(figNum); clf;

stations = 2*2^0.5;
flag_rounding_type = 1; % Define the rounding type
central_path = [0 0; 2 2];


% Calculate the unit normal vectors at given stations and put results into
% the figure.
[unit_normal_vector_start, unit_normal_vector_end] = ...
    fcn_Path_findOrthogonalPathVectorsAtStations(...
    stations,central_path,flag_rounding_type,figNum);

% Make sure function worked
assert(isequal(round(unit_normal_vector_start,4),[     2     2]));
assert(isequal(round(unit_normal_vector_end,4),  [1.2929    2.7071]));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% BASIC example - angled line segment adjacent to startpoint
figNum = 10007;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

stations = 0;
flag_rounding_type = 1; % Define the rounding type
central_path = [0 0; 2 2];


% Calculate the unit normal vectors at given stations and put results into
% the figure.
[unit_normal_vector_start, unit_normal_vector_end] = ...
    fcn_Path_findOrthogonalPathVectorsAtStations(...
    stations,central_path,flag_rounding_type,figNum);

% Make sure function worked
assert(isequal(round(unit_normal_vector_start,4),[      0    0]));
assert(isequal(round(unit_normal_vector_end,4),  [-0.7071    0.7071]));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% AVERAGING examples
figNum = 10008;
fprintf(1,'Figure %.0f: AVERAGING examples\n',figNum);
figure(figNum); clf;

% Set up data
% close all
central_path = [0 0; 1 1; 2 0];

central_path_stations = fcn_Path_calcPathStation(central_path,-1);
stations = [linspace(0,central_path_stations(end),20)'; 2^0.5];

% AVERAGING example 1 - default setting
flag_rounding_type = 1;  % use orthogonal projection of prior segment
% flag_rounding_type = 2;  % use orthogonal projection of following segment
% flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
% flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation

subplot(1,4,1);
% Calculate the unit normal vectors at given stations and put results into
% the figure.
[unit_normal_vector_start, unit_normal_vector_end] = ...
    fcn_Path_findOrthogonalPathVectorsAtStations(...
    stations,central_path,flag_rounding_type,figNum);
title('Using prior segment (default, flag=1)');
axis equal
xlim([-1 3]);
ylim([-1 3]);

% AVERAGING example 2 - use following segment
% flag_rounding_type = 1;  % use orthogonal projection of prior segment
flag_rounding_type = 2;  % use orthogonal projection of following segment
% flag_rounding_type = 3;  % use averagae projection of prior and following segment, only at endpoints
% flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation

%figNum = 12;  % Define the figure
subplot(1,4,2);

% Calculate the unit normal vectors at given stations and put results into
% the figure.
[unit_normal_vector_start, unit_normal_vector_end] = ...
    fcn_Path_findOrthogonalPathVectorsAtStations(...
    stations,central_path,flag_rounding_type,figNum);
title('Using following segment (flag=2)');
axis equal
xlim([-1 3]);
ylim([-1 3]);
legend off

% AVERAGING example 3 - use average of both segments
% flag_rounding_type = 1;  % use orthogonal projection of prior segment
% flag_rounding_type = 2;  % use orthogonal projection of following segment
flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
% flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation

% figNum = 13;  % Define the figure
subplot(1,4,3);

% Calculate the unit normal vectors at given stations and put results into
% the figure.
[unit_normal_vector_start, unit_normal_vector_end] = ...
    fcn_Path_findOrthogonalPathVectorsAtStations(...
    stations,central_path,flag_rounding_type,figNum);
title('Averaging only at vertex (flag=3)');
axis equal
xlim([-1 3]);
ylim([-1 3]);
legend off

% AVERAGING example 4 - use average always
% flag_rounding_type = 1;  % use orthogonal projection of prior segment
% flag_rounding_type = 2;  % use orthogonal projection of following segment
% flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation

subplot(1,4,4);
% figNum = 14;  % Define the figure

% Calculate the unit normal vectors at given stations and put results into
% the figure.
[unit_normal_vector_start, unit_normal_vector_end] = ...
    fcn_Path_findOrthogonalPathVectorsAtStations(...
    stations,central_path,flag_rounding_type,figNum);
title('Continous averaging (flag=4)');
axis equal
xlim([-1 3]);
ylim([-1 3]);
legend off;

sgtitle('Comparison of projection types');


% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));



%% NEGATIVE examples
figNum = 10009;
fprintf(1,'Figure %.0f: NEGATIVE examples\n',figNum);
figure(figNum); clf;

% Prep the example and workspace
% close all;
central_path = [-2 1; 1 4; 3 2];
central_path_stations = fcn_Path_calcPathStation(central_path,-1);
stations = [0; 1.5; 3; 3.5; 18^0.5-0.1; 18^0.5; 18^0.5+.1; 5; 5.5; 6.5; central_path_stations(end)];

% NEGATIVE example 1 - default setting
flag_rounding_type = 1;  % use orthogonal projection of prior segment
% flag_rounding_type = 2;  % use orthogonal projection of following segment
% flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
% flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation

% Calculate the unit normal vectors at given stations and put results into
% the figure.
subplot(2,2,1)
[unit_normal_vector_start, unit_normal_vector_end] = ...
    fcn_Path_findOrthogonalPathVectorsAtStations(...
    stations,central_path,flag_rounding_type,figNum);
title('Vertex projection via prior segment (default, flag=1)');

% NEGATIVE example 2 - using following
% flag_rounding_type = 1;  % use orthogonal projection of prior segment
flag_rounding_type = 2;  % use orthogonal projection of following segment
% flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
% flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation

% Calculate the unit normal vectors at given stations and put results into
% the figure.
subplot(2,2,2);
[unit_normal_vector_start, unit_normal_vector_end] = ...
    fcn_Path_findOrthogonalPathVectorsAtStations(...
    stations,central_path,flag_rounding_type,figNum);
title('Vertex projection via following segment (flag=2)');

% NEGATIVE example 3 - using average at apex only
% flag_rounding_type = 1;  % use orthogonal projection of prior segment
% flag_rounding_type = 2;  % use orthogonal projection of following segment
flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
% flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation

% Calculate the unit normal vectors at given stations and put results into
% the figure.
subplot(2,2,3);
[unit_normal_vector_start, unit_normal_vector_end] = ...
    fcn_Path_findOrthogonalPathVectorsAtStations(...
    stations,central_path,flag_rounding_type,figNum);
title('Vertex projection via averaging prior and following segment at vertex (flag=3)');

% NEGATIVE example 4 - using average always
% flag_rounding_type = 1;  % use orthogonal projection of prior segment
% flag_rounding_type = 2;  % use orthogonal projection of following segment
% flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation

% Calculate the unit normal vectors at given stations and put results into
% the figure.
subplot(2,2,4)
[unit_normal_vector_start, unit_normal_vector_end] = ...
    fcn_Path_findOrthogonalPathVectorsAtStations(...
    stations,central_path,flag_rounding_type,figNum);
title('Vertex projection via averaging everywhere (flag=4)');

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));



%% MULTICROSS examples
figNum = 10010;
fprintf(1,'Figure %.0f: MULTICROSS examples\n',figNum);
figure(figNum); clf;

% Setup
central_path = [-2 1; 1 4; 3 2; 5 2; 6 3; 7 2];

step_size = 0.2;
central_path_stations = fcn_Path_calcPathStation(central_path,-1);
stations = sort([(0:step_size:central_path_stations(end))'; central_path_stations]);
stations = unique(stations);

% MULTICROSS example 1 - default setting
flag_rounding_type = 1;  % use orthogonal projection of prior segment
% flag_rounding_type = 2;  % use orthogonal projection of following segment
% flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
% flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation

% Calculate the unit normal vectors at given stations and put results into
% the figure.
subplot(2,2,1);
[unit_normal_vector_start, unit_normal_vector_end] = ...
    fcn_Path_findOrthogonalPathVectorsAtStations(...
    stations,central_path,flag_rounding_type,figNum);
title('Multicross example using projection via prior segment (default)');

% MULTICROSS example 2 - using following
% flag_rounding_type = 1;  % use orthogonal projection of prior segment
flag_rounding_type = 2;  % use orthogonal projection of following segment
% flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
% flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation

% Calculate the unit normal vectors at given stations and put results into
% the figure.
subplot(2,2,2);
[unit_normal_vector_start, unit_normal_vector_end] = ...
    fcn_Path_findOrthogonalPathVectorsAtStations(...
    stations,central_path,flag_rounding_type,figNum);
title('Multicross example using projection via following segment');

% MULTICROSS example 3 - using average at apex only
% flag_rounding_type = 1;  % use orthogonal projection of prior segment
% flag_rounding_type = 2;  % use orthogonal projection of following segment
flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
% flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation

% Calculate the unit normal vectors at given stations and put results into
% the figure.
subplot(2,2,3);
[unit_normal_vector_start, unit_normal_vector_end] = ...
    fcn_Path_findOrthogonalPathVectorsAtStations(...
    stations,central_path,flag_rounding_type,figNum);
title('Multicross example using projection via averaging of prior and following segment only at apex');


% MULTICROSS example 4 - using average always
% flag_rounding_type = 1;  % use orthogonal projection of prior segment
% flag_rounding_type = 2;  % use orthogonal projection of following segment
% flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints
flag_rounding_type = 4;  % use average projection of prior and following segments always, with interpolation

% Calculate the unit normal vectors at given stations and put results into
% the figure.
subplot(2,2,4);
[unit_normal_vector_start, unit_normal_vector_end] = ...
    fcn_Path_findOrthogonalPathVectorsAtStations(...
    stations,central_path,flag_rounding_type,figNum);
title('Multicross example using projection via averaging of prior and following segment always');

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC example - poorly formed path
figNum = 10011;
fprintf(1,'Figure %.0f: BASIC example - poorly formed path\n',figNum);
figure(figNum); clf;

stations = [1.5; 1.6; 1.7];
flag_rounding_type = 1; % Define the rounding type
central_path = [0 0; 1 1; 1 1; 2 2];


% Calculate the unit normal vectors at given stations and put results into
% the figure.
[unit_normal_vector_start, unit_normal_vector_end] = ...
    fcn_Path_findOrthogonalPathVectorsAtStations(...
    stations,central_path,flag_rounding_type,figNum);

% Make sure function worked
assert(isequal(round(unit_normal_vector_start,4),[...
    1.0607    1.0607
    1.1314    1.1314
    1.2021    1.2021]));
assert(isequal(round(unit_normal_vector_end,4),  [...
    0.3536    1.7678
    0.4243    1.8385
    0.4950    1.9092]));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%%

close all;

%% Real path examples
figNum = 20001;
fprintf(1,'Figure %.0f: basic demo 1\n',figNum);
figure(figNum); clf;

% Fill in some dummy data
paths = fcn_Path_fillSamplePaths;


flag_rounding_type = 3;  % use average projection of prior and following segment, only at endpoints

central_path = paths{1};
step_size = 10;
central_path_stations = fcn_Path_calcPathStation(central_path,-1);
stations = (0:step_size:central_path_stations(end))';
stations = unique(stations);

for i_Path = 1:3
    temp_figNum = figNum - 1 +i_Path;  % Define the figure
    
    % Calculate the unit normal vectors at given stations and put results into
    % the figure.
    [unit_normal_vector_start, unit_normal_vector_end] = ...
        fcn_Path_findOrthogonalPathVectorsAtStations(...
        stations,central_path,flag_rounding_type,temp_figNum);
end

% % Make sure plot opened up
% assert(isequal(get(gcf,'Number'),figNum));

%% TEST case 29001 - wrong inputs give a clear message
% Each row: a call with a wrong input, and a part of the message it must give
wrong_calls = {
    @() fcn_Path_findOrthogonalPathVectorsAtStations(11,[0 0; 10 0]), 'within the range of stations'};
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

stations = 1; % Define the station
flag_rounding_type = 1; % Define the rounding type

% Create a dummy central path
central_path = [0 0; 4 0];  


% Calculate the unit normal vectors at given stations and put results into
% the figure.
[unit_normal_vector_start, unit_normal_vector_end] = ...
    fcn_Path_findOrthogonalPathVectorsAtStations(...
    stations,central_path,flag_rounding_type,[]); %#ok<*ASGLU>

% Make sure function worked
assert(isequal(round(unit_normal_vector_start,4),[ 1 0]));
assert(isequal(round(unit_normal_vector_end,4),[ 1 1]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: Demo of fast mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

stations = 1; % Define the station
flag_rounding_type = 1; % Define the rounding type

% Create a dummy central path
central_path = [0 0; 4 0];  


% Calculate the unit normal vectors at given stations and put results into
% the figure.
[unit_normal_vector_start, unit_normal_vector_end] = ...
    fcn_Path_findOrthogonalPathVectorsAtStations(...
    stations,central_path,flag_rounding_type,-1);

% Make sure function worked
assert(isequal(round(unit_normal_vector_start,4),[ 1 0]));
assert(isequal(round(unit_normal_vector_end,4),[ 1 1]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: Fast mode comparisons\n',figNum);
figure(figNum);
close(figNum);

stations = 1; % Define the station
flag_rounding_type = 1; % Define the rounding type

% Create a dummy central path
central_path = [0 0; 4 0];  


Niterations = 100;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    [unit_normal_vector_start, unit_normal_vector_end] = ...
        fcn_Path_findOrthogonalPathVectorsAtStations(...
        stations,central_path,flag_rounding_type,[]);
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    [unit_normal_vector_start, unit_normal_vector_end] = ...
        fcn_Path_findOrthogonalPathVectorsAtStations(...
        stations,central_path,flag_rounding_type,-1);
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

%% BUG case 90001 - a path that turns straight back on itself
% Before the 2026_12_26 fix, this gave NaN near the reversal. The stations
% include 1.25, where the blended vector turns around by passing zero.
for flag_rounding_type = 1:4
    [vector_start, vector_end] = fcn_Path_findOrthogonalPathVectorsAtStations((0:0.05:2)',[0 0; 1 0; 0 0],flag_rounding_type,-1);
    lengths = sum((vector_end - vector_start).^2,2).^0.5;
    assert(max(abs(lengths-1))<1E-10);
end

%% BUG case 90002 - a 3D path gives 3D vectors, level, at the height of the path
% Before the 2026_12_27 fix, the heights were left out. The path climbs 3 m
% over 4 m (a 3-4-5 ramp), so station 2.5 is halfway up
path3D = [0 0 0; 4 0 3; 4 4 3];
for flag_rounding_type = 1:4
    [start3D, end3D] = fcn_Path_findOrthogonalPathVectorsAtStations([2.5; 7],path3D,flag_rounding_type,-1);
    assert(max(abs(start3D - [2 0 1.5; 4 2 3]),[],'all')<1E-10);
    assert(max(abs(end3D(:,3) - start3D(:,3)))<1E-10);
    assert(max(abs(end3D - [2 1 1.5; 3 2 3]),[],'all')<1E-10);
end

%% BUG case 90003 - vertical steps of a 3D path
% Before the 2026_12_27 fix, these gave NaN, and an error if the step was at the
% end of the path. Station 2.5 is halfway up the step in the middle.
for flag_rounding_type = 1:4
    [start3D, end3D] = fcn_Path_findOrthogonalPathVectorsAtStations(2.5,[0 0 0; 2 0 0; 2 0 1; 4 0 1],flag_rounding_type,-1);
    assert(max(abs([start3D; end3D] - [2 0 0.5; 2 1 0.5]),[],'all')<1E-10);

    for step_path = {[0 0 0; 0 0 1; 4 0 1], [0 0 0; 4 0 0; 4 0 1]} % at the start, and at the end
        [start3D, end3D] = fcn_Path_findOrthogonalPathVectorsAtStations((0:0.5:5)',step_path{1},flag_rounding_type,-1);
        assert(max(abs(sum((end3D - start3D).^2,2).^0.5 - 1))<1E-10);
    end
end

%% BUG case 90004 - a path that goes only up has no sideways direction
errorMessage = '';
try
    fcn_Path_findOrthogonalPathVectorsAtStations(0.5,[1 2 0; 1 2 3]);
catch ME
    errorMessage = ME.message;
end
assert(contains(errorMessage,'no sideways direction'));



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
