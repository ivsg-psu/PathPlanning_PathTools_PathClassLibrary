%% script_demo_Path_averagePath
% Demo: find the average of several drives along the same route, and how far
% each drive is from it.
%
% DRAFT, 2026_12_25: not yet seen by Sean.
%
% How to run: first run script_demo_Path from the repo root (it puts this
% repo's folders on the path), then either choose this demo from its menu,
% or type:
%       script_demo_Path_averagePath
% To open it at a chosen panel, set demoStartPanel first:
%       demoStartPanel = 3; script_demo_Path_averagePath
%
% It shows its work as panels in one figure, played by
% fcn_Path_demoPanels: the text at the top narrates each panel, and the
% buttons along the bottom go back and forward, pause, and change speed. It
% ends when the reader presses Close (or q, or Escape) or closes the figure.
%
% This script was written on 2026_12_25 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.1 (2026-12-22)

% REVISION HISTORY:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - First write of the script

% TO-DO:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu
% - Sean to review this draft


%% Settings for this demo
secondsPerStep = 2; % how long each step shows while playing

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_Path_snapPointToPathViaVectors','file') || ~exist('fcn_Path_demoPanels','file')
	error('Run script_demo_Path first, from the repo root: it puts this repo''s folders on the path.');
end

%% The goal, and the panel to start at
% The menu sets demoMenuChoice just before it runs this script, so the
% figure carries the option's number. A reader (or an explanation file)
% may set demoStartPanel to open the demo at that panel.
if exist('demoMenuChoice','var')
	demoLabel = sprintf('Demo %s', demoMenuChoice);
	clear demoMenuChoice
else
	demoLabel = 'Demo';
end
goalText = sprintf('%s: average several drives of the same route', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
fprintf(1,'Averaging three paths (a few seconds)...\n');

% Three drives of the same route: different numbers of points, crossing each
% other, and each looping back near its own start
drives = fcn_Path_fillSamplePaths;
drives = drives(1:3);
numDrives = length(drives);

% Their average, with a point every stationInterval meters
stationInterval = 1;
averageXY = fcn_Path_findAveragePath(drives, stationInterval, [], [], [], -1);
averageStations = fcn_Path_calcPathStation(averageXY, -1);

% How far each drive is from the average, to the left or right, looking
% straight sideways from each point of the average: one column per drive
flag_rounding_type = 3; % at a corner, average the two segments
search_radius = 10; % meters; small enough not to reach other parts of the route
distancesOfDrives = zeros(length(averageStations), numDrives);
for ith_drive = 1:numDrives
	[~, distancesOfDrives(:,ith_drive)] = fcn_Path_findOrthogonalHitFromPathToPath(...
		averageStations, averageXY, drives{ith_drive}, flag_rounding_type, search_radius, -1);
end
typicalDistance = median(abs(distancesOfDrives), 1, 'omitnan');

% What the drawing function needs, in one structure
allXY = vertcat(drives{:});
sceneData.Drives = drives;
sceneData.AverageXY = averageXY;
sceneData.AverageStations = averageStations;
sceneData.DistancesOfDrives = distancesOfDrives;
sceneData.Limits = [min(allXY)-5; max(allXY)+5];

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene up to that panel
% (its "stage"), from scratch, so any panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
closingLine = ['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.'];
panels = [ ...
	fcn_INTERNAL_makePanel({'Panel 1 (goal): several cars drive the same route. What is the average path?'}, ...
	1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({'Panel 2 (setup): three drives, with different numbers of points'}, ...
	numDrives, secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 3: the average path, %.0f m long, with a point every %.0f m', averageStations(end), stationInterval)}, ...
	1, 1.5*secondsPerStep, drawStage(3)); ...
	fcn_INTERNAL_makePanel({'Panel 4: how far each drive is from the average, along the route (left is positive)'}, ...
	1, 1.5*secondsPerStep, drawStage(4)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 5 (summary): along half of the route, the drives are within %.1f, %.1f and %.1f m of the average.', typicalDistance); ...
	'Notice: the drives have different numbers of points and different lengths, and the route crosses itself.'; closingLine}, ...
	1, secondsPerStep, drawStage(3))];

%% Play the panels
fcn_Path_demoPanels(panels, Goal=goalText, FigureTag='script_demo_Path_averagePath', StartPanel=startPanel);


%% Functions follow

%% fcn_INTERNAL_makePanel
function panel = fcn_INTERNAL_makePanel(lines, numSteps, secondsPerStep, drawFunction)
% One panel, with the fields fcn_Path_demoPanels reads
panel.Lines = lines;
panel.Nsteps = numSteps;
panel.Seconds = secondsPerStep;
panel.DrawFcn = drawFunction;
end % Ends fcn_INTERNAL_makePanel

%% fcn_INTERNAL_drawScene
function stepLines = fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex)
% Draws the scene up to a stage into cleared axes.
% Stages: 1 the goal, 2 the drives, 3 the average, 4 each drive's distance
% from the average
stepLines = {};
driveColors = [0 0.45 0.74; 0.85 0.33 0.1; 0.47 0.67 0.19];
numDrives = length(sceneData.Drives);
grid(demoAxes,'on');
if 4 == stage
	plot(demoAxes, sceneData.AverageStations([1 end]), [0 0], 'k-', 'LineWidth', 3, 'DisplayName', 'The average');
	for ith_drive = 1:numDrives
		plot(demoAxes, sceneData.AverageStations, sceneData.DistancesOfDrives(:,ith_drive), '-', ...
			'Color', driveColors(ith_drive,:), 'LineWidth', 1.5, 'DisplayName', sprintf('Drive %.0f', ith_drive));
	end
	xlim(demoAxes, sceneData.AverageStations([1 end])');
	xlabel(demoAxes,'Station along the average [m]');
	ylabel(demoAxes,'Distance from the average [m]');
	legend(demoAxes);
	return
end
axis(demoAxes,'equal');
xlim(demoAxes, sceneData.Limits(:,1)');
ylim(demoAxes, sceneData.Limits(:,2)');
xlabel(demoAxes,'X [m]');
ylabel(demoAxes,'Y [m]');
if stage < 2
	return
end
if 2 == stage
	numShown = stepIndex;
	stepLines = {sprintf('Drive %.0f: %.0f points', stepIndex, size(sceneData.Drives{stepIndex},1))};
else
	numShown = numDrives;
end
for ith_drive = 1:numShown
	thisXY = sceneData.Drives{ith_drive};
	plot(demoAxes, thisXY(:,1), thisXY(:,2), '.-', 'Color', driveColors(ith_drive,:), 'LineWidth', 1.5, 'MarkerSize', 12, ...
		'DisplayName', sprintf('Drive %.0f', ith_drive));
end
if stage >= 3
	plot(demoAxes, sceneData.AverageXY(:,1), sceneData.AverageXY(:,2), 'k-', 'LineWidth', 3, 'DisplayName', 'The average');
end
legend(demoAxes);
end % Ends fcn_INTERNAL_drawScene
