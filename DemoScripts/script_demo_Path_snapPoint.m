%% script_demo_Path_snapPoint
% Demo: find the place on a path closest to a point ("snapping"), and what
% changes when that place is a corner of the path.
%
% DRAFT, 2026_12_25: not yet seen by Sean.
%
% How to run: first run script_demo_Path from the repo root (it puts this
% repo's folders on the path), then either choose this demo from its menu,
% or type:
%       script_demo_Path_snapPoint
% To open it at a chosen panel, set demoStartPanel first:
%       demoStartPanel = 3; script_demo_Path_snapPoint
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
goalText = sprintf('%s: find the place on a path closest to a point', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
% The path, and three points: beside a segment, outside a corner, and
% before the start of the path
pathXY = [0 0; 4 0; 6 3; 2 6];
queryXY = [2 1.5; 5 -1; -1.5 1];
queryNames = {'Q1','Q2','Q3'};

% Snap all three points at once
flag_rounding_type = 1; % at a corner, measure sideways from the segment before it
[placeXY, stations, ~, ~, ~, offsets, alongs] = ...
	fcn_Path_snapPointToPathViaVectors(queryXY, pathXY, flag_rounding_type, -1);

% At a corner, "sideways" can be measured in three ways
cornerVectors = zeros(3,2);
cornerOffsets = zeros(3,1);
cornerAlongs  = zeros(3,1);
for ith_type = 1:3
	[~, jointVectors] = fcn_Path_findPathOrthogonalVectors(pathXY, ith_type, -1);
	cornerVectors(ith_type,:) = jointVectors(2,:);
	[~, ~, ~, ~, ~, cornerOffsets(ith_type), cornerAlongs(ith_type)] = ...
		fcn_Path_snapPointToPathViaVectors(queryXY(2,:), pathXY, ith_type, -1);
end

% What the drawing function needs, in one structure
sceneData.PathXY = pathXY;
sceneData.QueryXY = queryXY;
sceneData.QueryNames = queryNames;
sceneData.PlaceXY = placeXY;
sceneData.Stations = stations;
sceneData.Offsets = offsets;
sceneData.CornerVectors = cornerVectors;
sceneData.CornerOffsets = cornerOffsets;
sceneData.CornerAlongs = cornerAlongs;

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene up to that panel
% (its "stage"), from scratch, so any panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
closingLine = ['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.'];
panels = [ ...
	fcn_INTERNAL_makePanel({'Panel 1 (goal): snap points onto a path: where is the closest place, and how far along the path is it?'}, ...
	1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({'Panel 2 (setup): a path of 3 segments, and points beside it, outside a corner, and before its start'}, ...
	1, secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({'Panel 3: the closest place to each point, one point at a time'}, ...
	3, secondsPerStep, drawStage(3)); ...
	fcn_INTERNAL_makePanel({'Panel 4: at a corner, "sideways" is a choice. The flag_rounding_type input picks one'}, ...
	3, 1.5*secondsPerStep, drawStage(4)); ...
	fcn_INTERNAL_makePanel({'Panel 5 (summary): one call snaps many points, and gives each place, its station and its offset.'; ...
	'Notice: Q3 is before the start, so its station is negative.'; closingLine}, ...
	1, secondsPerStep, drawStage(5))];

%% Play the panels
fcn_Path_demoPanels(panels, Goal=goalText, FigureTag='script_demo_Path_snapPoint', StartPanel=startPanel);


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
% Stages: 1 the goal, 2 the path and points, 3 each point's place, 4 the
% choices at the corner, 5 all places together
stepLines = {};
pathXY = sceneData.PathXY;
grid(demoAxes,'on');
axis(demoAxes,'equal');
xlim(demoAxes,[-3 8]);
ylim(demoAxes,[-3 7]);
xlabel(demoAxes,'X [m]');
ylabel(demoAxes,'Y [m]');
if stage < 2
	return
end
plot(demoAxes, pathXY(:,1), pathXY(:,2), 'b-o', 'LineWidth', 2, 'MarkerFaceColor', 'b', 'DisplayName', 'The path');

% Which points to show
if 3 == stage
	shown = 1:stepIndex;
elseif 4 == stage
	shown = 2;
else
	shown = 1:3;
end
if 4 ~= stage
	plot(demoAxes, sceneData.QueryXY(:,1), sceneData.QueryXY(:,2), 'ks', 'MarkerSize', 10, 'MarkerFaceColor', 'y', 'DisplayName', 'The points');
	for ith_point = 1:3
		text(demoAxes, sceneData.QueryXY(ith_point,1)+0.35, sceneData.QueryXY(ith_point,2), sceneData.QueryNames{ith_point});
	end
end

% The closest places
if 3 == stage || 5 == stage
	for ith_point = shown
		lineXY = [sceneData.QueryXY(ith_point,:); sceneData.PlaceXY(ith_point,:)];
		gapLine = plot(demoAxes, lineXY(:,1), lineXY(:,2), 'r-', 'LineWidth', 2, 'DisplayName', 'To the closest place');
		if ith_point > shown(1)
			set(gapLine, 'HandleVisibility', 'off');
		end
		plot(demoAxes, lineXY(2,1), lineXY(2,2), 'p', 'MarkerSize', 16, 'MarkerFaceColor', 'r', 'MarkerEdgeColor', 'k', 'HandleVisibility', 'off');
	end
	if 3 == stage
		stepLines = {sprintf('%s: closest place (%.2f, %.2f), station %.2f m, offset %.2f m', sceneData.QueryNames{stepIndex}, ...
			sceneData.PlaceXY(stepIndex,1), sceneData.PlaceXY(stepIndex,2), sceneData.Stations(stepIndex), sceneData.Offsets(stepIndex))};
	else
		labelXY = [0.2 3.8; 4 -2; -2.8 2.6];
		for ith_point = shown
			text(demoAxes, labelXY(ith_point,1), labelXY(ith_point,2), ...
				sprintf('%s: station %.2f, offset %.2f', sceneData.QueryNames{ith_point}, sceneData.Stations(ith_point), sceneData.Offsets(ith_point)), ...
				'BackgroundColor', 'w', 'EdgeColor', [0.4 0.4 0.4]);
		end
	end
end

% The three choices at the corner, zoomed in
if 4 == stage
	choiceNames = {'1: the segment before the corner', '2: the segment after the corner', '3: the average of both'};
	xlim(demoAxes,[2.5 6.5]);
	ylim(demoAxes,[-2.2 1.8]);
	queryXY = sceneData.QueryXY(2,:);
	cornerXY = pathXY(2,:);
	plot(demoAxes, queryXY(1), queryXY(2), 'ks', 'MarkerSize', 10, 'MarkerFaceColor', 'y', 'DisplayName', 'The point Q2');
	vector = sceneData.CornerVectors(stepIndex,:);
	alongVector = vector*[0 1; -1 0];
	turnXY = cornerXY + sceneData.CornerOffsets(stepIndex)*vector;
	endXY = turnXY + sceneData.CornerAlongs(stepIndex)*alongVector;
	plot(demoAxes, [cornerXY(1) turnXY(1)], [cornerXY(2) turnXY(2)], 'r-', 'LineWidth', 3, 'DisplayName', 'Sideways part (real)');
	plot(demoAxes, [turnXY(1) endXY(1)], [turnXY(2) endXY(2)], 'm--', 'LineWidth', 3, 'DisplayName', 'Left-over part (imaginary)');
	stepLines = {sprintf('Choice %s. Offset = %.2f %+.2fi', choiceNames{stepIndex}, ...
		sceneData.CornerOffsets(stepIndex), sceneData.CornerAlongs(stepIndex))};
end
legend(demoAxes);
end % Ends fcn_INTERNAL_drawScene
