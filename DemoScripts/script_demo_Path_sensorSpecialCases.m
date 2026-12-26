%% script_demo_Path_sensorSpecialCases
% Demo: what a sensor beam reports in the special cases: when it passes
% through a point of the path, only just reaches the path, starts on the
% path, or runs along it.
%
% DRAFT, 2026_12_26: not yet seen by Sean.
%
% How to run: first run script_demo_Path from the repo root (it puts this
% repo's folders on the path), then either choose this demo from its menu,
% or type:
%       script_demo_Path_sensorSpecialCases
% To open it at a chosen panel, set demoStartPanel first:
%       demoStartPanel = 3; script_demo_Path_sensorSpecialCases
%
% It shows its work as panels in one figure, played by
% fcn_Path_demoPanels: the text at the top narrates each panel, and the
% buttons along the bottom go back and forward, pause, and change speed. It
% ends when the reader presses Close (or q, or Escape) or closes the figure.
%
% This script was written on 2026_12_26 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.1 (2026-12-22)

% REVISION HISTORY:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - First write of the script, after Sean's review of the sensor beam demo

% TO-DO:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu
% - Sean to review this draft


%% Settings for this demo
secondsPerStep = 2; % how long each step shows while playing

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_Path_findProjectionHitOntoPath','file') || ~exist('fcn_Path_demoPanels','file')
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
goalText = sprintf('%s: special cases of a sensor beam and a path', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
% A path of three segments: two in a straight line, then a corner
pathXY = [0 4; 4 4; 8 4; 8 8];

% The cases, one row each: what happens, the beam's start, and its end
throughPoint = { ...
	'Through the point between segments 1 and 2', [4 0], [4 6]; ...
	'Through the corner',                         [6 2], [10 6]; ...
	'Through the first point of the path',        [0 0], [0 6]};
justReaching = { ...
	'The beam ends exactly on the path',          [2 0], [2 4]; ...
	'The beam ends 1 mm before the path',         [2 0], [2 3.999]; ...
	'The beam runs beside the path, 1 mm away',   [-2 3.999], [6 3.999]};
startsOnPath = { ...
	'Starts within segment 1, and leaves it',     [2 4], [2 0]; ...
	'Starts on the corner, and leaves it',        [8 4], [10 2]};
alongPath = { ...
	'Comes from outside, and ends within segment 1', [-2 4], [3 4]; ...
	'Starts and ends within segment 1',              [1 4], [3 4]; ...
	'Starts within segment 1, ends within segment 2', [1 4], [6 4]};
groups = {throughPoint, justReaching, startsOnPath, alongPath};

% Find the hits of every case with search type 0 (the first hit) and search
% type 2 (all hits)
for ith_group = 1:length(groups)
	theseCases = groups{ith_group};
	for ith_case = 1:size(theseCases,1)
		beamStart = theseCases{ith_case,2};
		beamEnd   = theseCases{ith_case,3};
		thisCase.Name  = theseCases{ith_case,1};
		thisCase.Start = beamStart;
		thisCase.End   = beamEnd;
		[thisCase.FirstDistance, ~, thisCase.FirstSegment] = ...
			fcn_Path_findProjectionHitOntoPath(pathXY, beamStart, beamEnd, 0, -1);
		[thisCase.AllDistances, thisCase.AllXY, thisCase.AllSegments] = ...
			fcn_Path_findProjectionHitOntoPath(pathXY, beamStart, beamEnd, 2, -1);
		sceneData.Groups{ith_group}(ith_case) = thisCase;
	end
end
sceneData.PathXY = pathXY;

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene from scratch, so any
% panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
closingLine = ['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.'];
panels = [ ...
	fcn_INTERNAL_makePanel({'Panel 1 (goal): what is reported when a beam meets a path in an unusual way?'}, ...
	1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({'Panel 2 (setup): a path of 3 segments. Each case asks for the first hit (type 0) and for all hits (type 2)'}, ...
	1, 1.5*secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({'Panel 3: a beam through a point of the path. Two segments share that point, so type 2 reports it twice'}, ...
	3, 2*secondsPerStep, drawStage(3)); ...
	fcn_INTERNAL_makePanel({'Panel 4: a beam that only just reaches the path, or only just misses it'}, ...
	3, 2*secondsPerStep, drawStage(4)); ...
	fcn_INTERNAL_makePanel({'Panel 5: a beam that starts on the path. It hits at once, at a distance of 0'}, ...
	2, 2*secondsPerStep, drawStage(5)); ...
	fcn_INTERNAL_makePanel({'Panel 6: a beam that runs along the path touches it everywhere.'; ...
	'Type 0 gives where that begins; type 2 gives where it begins and ends, for each segment'}, ...
	3, 2*secondsPerStep, drawStage(6)); ...
	fcn_INTERNAL_makePanel({'Panel 7 (summary): touching counts as a hit, and starting on the path is a hit at 0 m.'; ...
	'Notice: with type 2, the number of hits is not the number of places. One place can be on two segments.'; closingLine}, ...
	1, secondsPerStep, drawStage(7))];

%% Play the panels
fcn_Path_demoPanels(panels, Goal=goalText, FigureTag='script_demo_Path_sensorSpecialCases', StartPanel=startPanel);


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
% Draws one panel into cleared axes.
% Stages: 1 the goal, 2 the path, 3 to 6 the four groups of cases, one case
% per step, 7 the summary (the last case of the first group)
stepLines = {};
grid(demoAxes,'on');
axis(demoAxes,'equal');
xlim(demoAxes,[-3 12]);
ylim(demoAxes,[-1 10]);
xlabel(demoAxes,'X [m]');
ylabel(demoAxes,'Y [m]');
if stage < 2
	return
end
pathXY = sceneData.PathXY;
plot(demoAxes, pathXY(:,1), pathXY(:,2), 'b.-', 'LineWidth', 4, 'MarkerSize', 30, 'DisplayName', 'The path');
middles = (pathXY(1:end-1,:)+pathXY(2:end,:))/2;
for ith_segment = 1:length(middles(:,1))
	if pathXY(ith_segment,2) == pathXY(ith_segment+1,2)
		labelXY = middles(ith_segment,:) + [0 0.7]; % above a level segment
		alignment = 'center';
	else
		labelXY = middles(ith_segment,:) + [0.4 1.3]; % beside a vertical one, clear of the beams
		alignment = 'left';
	end
	text(demoAxes, labelXY(1), labelXY(2), sprintf('segment %.0f', ith_segment), 'Color', 'b', 'HorizontalAlignment', alignment);
end
if 2 == stage
	legend(demoAxes);
	return
end

% The case to show
if 7 == stage
	thisCase = sceneData.Groups{1}(2);
else
	thisCase = sceneData.Groups{stage-2}(stepIndex);
end

% The sensor, larger than a hit, so that it shows behind one. Then the beam,
% as an arrow whose head has the same size for all beams
beam = thisCase.End - thisCase.Start;
plot(demoAxes, thisCase.Start(1), thisCase.Start(2), 'ks', 'MarkerSize', 24, 'MarkerFaceColor', 'y', 'DisplayName', 'The sensor');
quiver(demoAxes, thisCase.Start(1), thisCase.Start(2), beam(1), beam(2), 'off', ...
	'Color', [0.85 0 0], 'LineWidth', 3, 'MaxHeadSize', 2/norm(beam), 'DisplayName', 'The beam');

% The places that were hit
if ~isnan(thisCase.FirstDistance)
	plot(demoAxes, thisCase.AllXY(:,1), thisCase.AllXY(:,2), 'p', 'MarkerSize', 14,'MarkerFaceColor', [0 0.8 0], ...
		'MarkerEdgeColor', 'k', 'LineStyle', 'none', 'DisplayName', 'Hits');
end
legend(demoAxes);

if 7 ~= stage
	stepLines = {[thisCase.Name ':']; fcn_INTERNAL_resultText(thisCase)};
end
end % Ends fcn_INTERNAL_drawScene

%% fcn_INTERNAL_resultText
function resultText = fcn_INTERNAL_resultText(thisCase)
% The hits of one case as text, made from the results themselves
if isnan(thisCase.FirstDistance)
	resultText = 'types 0 and 2 both report no hit (NaN)';
	return
end
[distances, order] = sort(thisCase.AllDistances);
segments = thisCase.AllSegments(order);
allHits = cell(1,length(distances));
for ith_hit = 1:length(distances)
	allHits{ith_hit} = sprintf('%.1f m (segment %.0f)', distances(ith_hit), segments(ith_hit));
end
resultText = sprintf('type 0: %.1f m (segment %.0f).   Type 2: %s', ...
	thisCase.FirstDistance, thisCase.FirstSegment, strjoin(allHits, ', '));
end % Ends fcn_INTERNAL_resultText
