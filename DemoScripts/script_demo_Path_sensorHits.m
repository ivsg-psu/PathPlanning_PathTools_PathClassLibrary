%% script_demo_Path_sensorHits
% Demo: find where a sensor's beam hits a path: the first hit, all hits, and
% hits found by extending a beam that is too short.
%
% DRAFT, 2026_12_25: not yet seen by Sean.
%
% How to run: first run script_demo_Path from the repo root (it puts this
% repo's folders on the path), then either choose this demo from its menu,
% or type:
%       script_demo_Path_sensorHits
% To open it at a chosen panel, set demoStartPanel first:
%       demoStartPanel = 3; script_demo_Path_sensorHits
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
% - After Sean's review: no dotted lines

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
goalText = sprintf('%s: find where a sensor beam hits a path', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
% A path that zigzags, so a beam can hit it several times
pathXY = [0 10; 10 10; 0 6; 10 6; 0 2];
sensorXY = [0 0];
longBeamEnd = [5 12];
shortBeamEnd = [0.6 1.44]; % the same direction, too short to reach the path

% Search type 0: the first hit. Type 2: all hits
[firstDistance, firstXY, firstSegment] = fcn_Path_findProjectionHitOntoPath(pathXY, sensorXY, longBeamEnd, 0, -1);
[allDistances, allXY] = fcn_Path_findProjectionHitOntoPath(pathXY, sensorXY, longBeamEnd, 2, -1);
[allDistances, order] = sort(allDistances);
allXY = allXY(order,:);

% The short beam: type 0 finds nothing (NaN), type 1 extends the beam
missDistance = fcn_Path_findProjectionHitOntoPath(pathXY, sensorXY, shortBeamEnd, 0, -1);
[extendedDistance, extendedXY] = fcn_Path_findProjectionHitOntoPath(pathXY, sensorXY, shortBeamEnd, 1, -1);

% What the drawing function needs, in one structure
sceneData.PathXY = pathXY;
sceneData.SensorXY = sensorXY;
sceneData.LongBeamEnd = longBeamEnd;
sceneData.ShortBeamEnd = shortBeamEnd;
sceneData.FirstXY = firstXY;
sceneData.AllDistances = allDistances;
sceneData.AllXY = allXY;
sceneData.ExtendedXY = extendedXY;

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene up to that panel
% (its "stage"), from scratch, so any panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
closingLine = ['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.'];
panels = [ ...
	fcn_INTERNAL_makePanel({'Panel 1 (goal): a sensor points a beam at a path. Where, and how far away, does it hit?'}, ...
	1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({'Panel 2 (setup): a path that zigzags, and a sensor at (0, 0) with a beam 13 m long'}, ...
	1, secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 3: search type 0 gives the first hit: %.2f m away, on segment %.0f of the path', firstDistance, firstSegment)}, ...
	1, secondsPerStep, drawStage(3)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 4: search type 2 gives all %.0f hits', length(allDistances))}, ...
	length(allDistances), secondsPerStep, drawStage(4)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 5: a beam that is too short hits nothing with type 0 (distance = %.0f)', missDistance)}, ...
	1, secondsPerStep, drawStage(5)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 6: search type 1 extends the beam, and finds the hit %.2f m away', extendedDistance)}, ...
	1, secondsPerStep, drawStage(6)); ...
	fcn_INTERNAL_makePanel({'Panel 7 (summary): choose the search type by the question: 0 the first hit, 2 all hits, 1 extend the beam.'; ...
	'Notice: no hit is reported as NaN, so check for it.'; closingLine}, ...
	1, secondsPerStep, drawStage(7))];

%% Play the panels
fcn_Path_demoPanels(panels, Goal=goalText, FigureTag='script_demo_Path_sensorHits', StartPanel=startPanel);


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
% Stages: 1 the goal, 2 the path and the beam, 3 the first hit, 4 all hits,
% 5 the short beam, 6 the short beam extended, 7 the summary (all hits)
stepLines = {};
grid(demoAxes,'on');
axis(demoAxes,'equal');
xlim(demoAxes,[-3 13]);
ylim(demoAxes,[-2 14]);
xlabel(demoAxes,'X [m]');
ylabel(demoAxes,'Y [m]');
if stage < 2
	return
end
sensorXY = sceneData.SensorXY;
plot(demoAxes, sceneData.PathXY(:,1), sceneData.PathXY(:,2), 'b.-', 'LineWidth', 2, 'MarkerSize', 18, 'DisplayName', 'The path');
if 6 == stage
	plot(demoAxes, [sensorXY(1) sceneData.ExtendedXY(1)], [sensorXY(2) sceneData.ExtendedXY(2)], '-', 'Color', [1 0.65 0.65], 'LineWidth', 2.5, 'DisplayName', 'The beam, extended');
end
if 5 == stage || 6 == stage
	beamEnd = sceneData.ShortBeamEnd;
else
	beamEnd = sceneData.LongBeamEnd;
end
plot(demoAxes, [sensorXY(1) beamEnd(1)], [sensorXY(2) beamEnd(2)], 'r-', 'LineWidth', 2.5, 'DisplayName', 'The beam');
plot(demoAxes, sensorXY(1), sensorXY(2), 'ks', 'MarkerSize', 12, 'MarkerFaceColor', 'y', 'DisplayName', 'The sensor');

% The hits
if 3 == stage
	hitsXY = sceneData.FirstXY;
elseif 4 == stage
	hitsXY = sceneData.AllXY(1:stepIndex,:);
	stepLines = {sprintf('Hit %.0f: %.2f m away, at (%.2f, %.2f)', stepIndex, sceneData.AllDistances(stepIndex), hitsXY(end,1), hitsXY(end,2))};
elseif 6 == stage
	hitsXY = sceneData.ExtendedXY;
elseif 7 == stage
	hitsXY = sceneData.AllXY;
else
	hitsXY = zeros(0,2);
end
if ~isempty(hitsXY)
	plot(demoAxes, hitsXY(:,1), hitsXY(:,2), 'p', 'MarkerSize', 18, 'MarkerFaceColor', 'r', 'MarkerEdgeColor', 'k', 'LineStyle', 'none', 'DisplayName', 'Hits');
	hitDistances = sum((hitsXY - sensorXY).^2,2).^0.5;
	for ith_hit = 1:length(hitDistances)
		text(demoAxes, hitsXY(ith_hit,1)-0.5, hitsXY(ith_hit,2)+0.3, sprintf('%.2f m', hitDistances(ith_hit)), ...
			'BackgroundColor', 'w', 'EdgeColor', [0.4 0.4 0.4], 'HorizontalAlignment', 'right');
	end
end
legend(demoAxes);
end % Ends fcn_INTERNAL_drawScene
