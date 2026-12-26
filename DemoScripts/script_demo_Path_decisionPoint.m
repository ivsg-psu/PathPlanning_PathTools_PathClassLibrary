%% script_demo_Path_decisionPoint
% Demo: two routes share a road and then split. Find where they split, and
% where a driver must have decided between them, from several drives of each.
%
% DRAFT, 2026_12_26: not yet seen by Sean.
%
% How to run: first run script_demo_Path from the repo root (it puts this
% repo's folders on the path), then either choose this demo from its menu,
% or type:
%       script_demo_Path_decisionPoint
% To open it at a chosen panel, set demoStartPanel first:
%       demoStartPanel = 5; script_demo_Path_decisionPoint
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
% - First write of the script

% TO-DO:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu
% - Sean to review this draft


%% Settings for this demo
secondsPerStep = 2; % how long each step shows while playing

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_Path_calculateDecisionPoint','file') || ~exist('fcn_Path_demoPanels','file')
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
goalText = sprintf('%s: find where a driver must have decided between two routes', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
% Route 1 goes straight on. Route 2 leaves it to the left after X = 100.
splitX = 100;
X = (0:200)';
centerlines = {[X, 0*X], [X, max(X-splitX,0).^2/400]};

% Eight drives of each route. Each keeps a little to one side, and drifts.
numDrives = 8;
drives = cell(2,numDrives);
averages = cell(1,2);
sigmas = cell(1,2);
for ith_route = 1:2
	stations = fcn_Path_calcPathStation(centerlines{ith_route}, -1);
	offsets = zeros(length(stations),numDrives);
	for ith_drive = 1:numDrives
		keepsTo = 1.2*(ith_drive - (numDrives+1)/2)/(numDrives-1); % from -0.6 to 0.6 meters
		offsets(:,ith_drive) = keepsTo + 0.45*sin(stations/15 + 2*pi*3*ith_drive/numDrives + ith_route);
		drives{ith_route,ith_drive} = fcn_Path_convertSt2XY(centerlines{ith_route}, [stations offsets(:,ith_drive)], 3, -1);
	end
	% The average route, and the standard deviation of the drives about it
	averages{ith_route} = mean(cat(3,drives{ith_route,:}),3);
	sigmas{ith_route} = std(offsets,0,2);
end

% Where the routes split, where their bands stop overlapping, and the
% decision point
[branchingPoint, stationOnRoute1] = fcn_Path_branchingPointOfPaths(averages{1}, averages{2}, FigNum=-1);
[PVIPs, ~, sigmaMultiples] = fcn_Path_obtainPVIPs(averages{1}, sigmas{1}, averages{2}, sigmas{2}, FigNum=-1);
decisionPoint = fcn_Path_calculateDecisionPoint(averages{1}, sigmas{1}, averages{2}, sigmas{2}, FigNum=-1);

% The same routes, with drivers who vary half as much
carefulPoint = fcn_Path_calculateDecisionPoint(averages{1}, sigmas{1}/2, averages{2}, sigmas{2}/2, FigNum=-1);

% What the drawing function needs, in one structure
sceneData.Drives = drives;
sceneData.Averages = averages;
sceneData.Sigmas = sigmas;
sceneData.SplitX = splitX;
sceneData.BranchingPoint = branchingPoint;
sceneData.PointOnRoute1 = fcn_Path_newPathByStationResampling(averages{1}, stationOnRoute1, -1);
sceneData.PVIPs = PVIPs;
sceneData.SigmaMultiples = sigmaMultiples;
sceneData.ShownMultiples = [1 3 5]; % the band widths that panel 5 draws
sceneData.DecisionPoint = decisionPoint;
sceneData.CarefulPoint = carefulPoint;

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene up to that panel
% (its "stage"), from scratch, so any panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
closingLine = ['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.'];
panels = [ ...
	fcn_INTERNAL_makePanel({'Panel 1 (goal): two routes share a road, then split. By where must a driver have decided?'}, ...
	1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 2 (setup): %.0f drives of each route. Route 2 starts to turn away at X = %.0f', numDrives, splitX)}, ...
	1, secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({'Panel 3: the average of each route, with a band of 1 standard deviation of its drives to each side'}, ...
	1, secondsPerStep, drawStage(3)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 4: the branching point, where the gap between the averages reaches 1.5 m: X = %.1f', branchingPoint(1))}, ...
	1, secondsPerStep, drawStage(4)); ...
	fcn_INTERNAL_makePanel({'Panel 5: wider bands stop overlapping later. Each such place is a PVIP (Path Variance Intersection Point)'}, ...
	length(sceneData.ShownMultiples), secondsPerStep, drawStage(5)); ...
	fcn_INTERNAL_makePanel({'Panel 6: how far along the road each PVIP is, against the width of its band'}, ...
	2, secondsPerStep, drawStage(6)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 7: back on the road, the decision point is at X = %.1f, before the branching point', decisionPoint(1))}, ...
	1, secondsPerStep, drawStage(7)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 8: if the drives vary half as much, the decision point is %.1f m earlier', decisionPoint(1)-carefulPoint(1))}, ...
	1, 1.5*secondsPerStep, drawStage(8)); ...
	fcn_INTERNAL_makePanel({'Panel 9 (summary): fcn_Path_calculateDecisionPoint finds all of this in one call.'; ...
	'Notice: the answer depends on how much the drives vary, so use the spread of real drives.'; closingLine}, ...
	1, secondsPerStep, drawStage(7))];

%% Play the panels
fcn_Path_demoPanels(panels, Goal=goalText, FigureTag='script_demo_Path_decisionPoint', StartPanel=startPanel);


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
% Stages: 1 the goal, 2 the drives, 3 the averages and their bands, 4 the
% branching point, 5 the PVIPs, 6 the line through the PVIPs, 7 the decision
% point, 8 the same with drives that vary less
stepLines = {};
grid(demoAxes,'on');
if 6 == stage
	stepLines = fcn_INTERNAL_drawLineFit(demoAxes, sceneData, stepIndex);
	return
end

routeColors = [0 0.45 0.74; 0.85 0.33 0.1];
% Y is stretched: the routes are only a few meters apart, over 60 meters
xlim(demoAxes,[92 152]);
ylim(demoAxes,[-4 8]);
xlabel(demoAxes,'X [m]');
ylabel(demoAxes,'Y [m], stretched');
if stage < 2
	return
end

% The drives: the main thing in stage 2, and left out later
if 2 == stage
	for ith_route = 1:2
		for ith_drive = 1:size(sceneData.Drives,2)
			thisDrive = sceneData.Drives{ith_route,ith_drive};
			driveLine = plot(demoAxes, thisDrive(:,1), thisDrive(:,2), '-', 'Color', routeColors(ith_route,:), 'LineWidth', 1);
			if 1 == ith_drive
				driveLine.DisplayName = sprintf('Drives of route %.0f', ith_route);
			else
				driveLine.HandleVisibility = 'off';
			end
		end
	end
	legend(demoAxes,'Location','northwest');
	return
end

% The average routes
for ith_route = 1:2
	thisRoute = sceneData.Averages{ith_route};
	plot(demoAxes, thisRoute(:,1), thisRoute(:,2), '-', 'Color', routeColors(ith_route,:), 'LineWidth', 6-2*ith_route, 'DisplayName', sprintf('Average of route %.0f', ith_route));
end

switch stage
	case 3
		fcn_INTERNAL_drawBands(demoAxes, sceneData, 1, routeColors);
	case 4
		% An arrow across the gap, from route 1 to route 2
		gapStart = sceneData.PointOnRoute1;
		gapVector = 2*(sceneData.BranchingPoint - gapStart);
		quiver(demoAxes, gapStart(1), gapStart(2), gapVector(1), gapVector(2), 0, 'Color', [0 0 0], 'LineWidth', 2, 'MaxHeadSize', 0.8, 'HandleVisibility', 'off');
		text(demoAxes, gapStart(1), gapStart(2)-0.8, 'gap = 1.5 m', 'HorizontalAlignment', 'center', 'BackgroundColor', 'w');
		fcn_INTERNAL_drawBranchingPoint(demoAxes, sceneData);
	case 5
		thisMultiple = sceneData.ShownMultiples(stepIndex);
		fcn_INTERNAL_drawBands(demoAxes, sceneData, thisMultiple, routeColors);
		flagsShown = ismember(sceneData.SigmaMultiples, sceneData.ShownMultiples(1:stepIndex));
		shownPVIPs = sceneData.PVIPs(flagsShown,:);
		plot(demoAxes, shownPVIPs(:,1), shownPVIPs(:,2), '.', 'Color', [0.6 0 0.6], 'MarkerSize', 28, 'DisplayName', 'PVIPs');
		stepLines = {sprintf('Bands of %.0f standard deviation(s) stop overlapping at X = %.1f', thisMultiple, shownPVIPs(end,1))};
	case 7
		plot(demoAxes, sceneData.PVIPs(:,1), sceneData.PVIPs(:,2), '.', 'Color', [0.6 0 0.6], 'MarkerSize', 18, 'DisplayName', 'PVIPs');
		fcn_INTERNAL_drawBranchingPoint(demoAxes, sceneData);
		fcn_INTERNAL_drawDecisionPoint(demoAxes, sceneData.DecisionPoint, [1 0.85 0], 'Decision point');
	case 8
		fcn_INTERNAL_drawBands(demoAxes, sceneData, 0.5, routeColors);
		% An arrow from the old decision point to the new one, a little below
		moved = sceneData.CarefulPoint - sceneData.DecisionPoint;
		quiver(demoAxes, sceneData.DecisionPoint(1), sceneData.DecisionPoint(2)-1.2, moved(1), moved(2), 0, 'Color', [0 0 0], 'LineWidth', 2, 'MaxHeadSize', 0.8, 'HandleVisibility', 'off');
		fcn_INTERNAL_drawDecisionPoint(demoAxes, sceneData.DecisionPoint, [1 0.85 0], 'Decision point, as before');
		fcn_INTERNAL_drawDecisionPoint(demoAxes, sceneData.CarefulPoint, [0.3 0.9 0.3], 'Decision point, drives vary half as much');
end
legend(demoAxes,'Location','northwest');
end % Ends fcn_INTERNAL_drawScene

%% fcn_INTERNAL_drawBands
function fcn_INTERNAL_drawBands(demoAxes, sceneData, sigmaMultiple, routeColors)
% A shaded band around each average route
for ith_route = 1:2
	[leftEdge, rightEdge] = fcn_Path_calculatePathOffsets(sceneData.Averages{ith_route}, sceneData.Sigmas{ith_route}, SigmaMultiple=sigmaMultiple, FigNum=-1);
	bandXY = [leftEdge; flipud(rightEdge)];
	fill(demoAxes, bandXY(:,1), bandXY(:,2), routeColors(ith_route,:), 'FaceAlpha', 0.25, 'EdgeColor', routeColors(ith_route,:), 'LineWidth', 1, 'HandleVisibility', 'off');
end
end % Ends fcn_INTERNAL_drawBands

%% fcn_INTERNAL_drawBranchingPoint
function fcn_INTERNAL_drawBranchingPoint(demoAxes, sceneData)
plot(demoAxes, sceneData.BranchingPoint(1), sceneData.BranchingPoint(2), 'ko', 'MarkerSize', 13, 'LineWidth', 2.5, 'DisplayName', 'Branching point');
end % Ends fcn_INTERNAL_drawBranchingPoint

%% fcn_INTERNAL_drawDecisionPoint
function fcn_INTERNAL_drawDecisionPoint(demoAxes, pointXY, starColor, starName)
plot(demoAxes, pointXY(1), pointXY(2), 'p', 'Color', [0 0 0], 'MarkerFaceColor', starColor, 'MarkerSize', 20, 'DisplayName', starName);
end % Ends fcn_INTERNAL_drawDecisionPoint

%% fcn_INTERNAL_drawLineFit
function stepLines = fcn_INTERNAL_drawLineFit(demoAxes, sceneData, stepIndex)
% The position of each PVIP along the road against the width of its band. In
% step 2, the straight line through them, followed back to a width of zero.
lineFit = polyfit(sceneData.SigmaMultiples, sceneData.PVIPs(:,1), 1);
if stepIndex > 1
	plot(demoAxes, [0 5.5], polyval(lineFit,[0 5.5]), '-', 'Color', [0.4 0.4 0.4], 'LineWidth', 2, 'DisplayName', 'Straight line through the PVIPs');
end
plot(demoAxes, sceneData.SigmaMultiples, sceneData.PVIPs(:,1), '.', 'Color', [0.6 0 0.6], 'MarkerSize', 28, 'DisplayName', 'PVIPs');
stepLines = {'Wider bands reach further along the road'};
if stepIndex > 1
	fcn_INTERNAL_drawDecisionPoint(demoAxes, [0 sceneData.DecisionPoint(1)], [1 0.85 0], 'Decision point');
	stepLines = {sprintf('A straight line, followed back to a band of no width, gives the decision point: X = %.1f', sceneData.DecisionPoint(1))};
end
xlim(demoAxes,[-0.5 5.5]);
ylim(demoAxes,[sceneData.SplitX 155]);
xlabel(demoAxes,'Width of the band to each side [standard deviations]');
ylabel(demoAxes,'X of the PVIP [m]');
legend(demoAxes,'Location','southeast');
end % Ends fcn_INTERNAL_drawLineFit
