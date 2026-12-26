%% script_demo_Path_stationCoordinates
% Demo: describe a car's track by how far along a road it is (station) and
% how far to the side (offset), then turn that back into XY.
%
% DRAFT, 2026_12_25: not yet seen by Sean.
%
% How to run: first run script_demo_Path from the repo root (it puts this
% repo's folders on the path), then either choose this demo from its menu,
% or type:
%       script_demo_Path_stationCoordinates
% To open it at a chosen panel, set demoStartPanel first:
%       demoStartPanel = 3; script_demo_Path_stationCoordinates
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
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - After Sean's second review: the same three positions are marked in XY and
%   % in station coordinates, and the axes name S and t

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
goalText = sprintf('%s: describe points by station and offset along a road, and back', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
% The road's centerline: straight, then a quarter circle, then straight
angles = linspace(-90,0,19)'*pi/180;
roadXY = [0 0; 20 0; 20+20*cos(angles(2:end)) 20+20*sin(angles(2:end)); 40 45];

% A car that weaves about the centerline
roadStations = fcn_Path_calcPathStation(roadXY, -1);
carStations = linspace(1, roadStations(end)-1, 40)';
carOffsets = 2.5*sin(carStations/8);
flag_rounding_type = 3; % at a corner, average the two segments
carXY = fcn_Path_convertSt2XY(roadXY, [carStations carOffsets], flag_rounding_type, -1);

% XY to station coordinates, and back
carSt = fcn_Path_convertXY2St(roadXY, carXY, flag_rounding_type, -1);
backXY = fcn_Path_convertSt2XY(roadXY, carSt, flag_rounding_type, -1);
largestError = max(sum((backXY - carXY).^2,2).^0.5);

% What the drawing function needs, in one structure
sceneData.RoadXY = roadXY;
sceneData.CarXY = carXY;
sceneData.CarSt = real(carSt);
sceneData.BackXY = backXY;
sceneData.RoadLength = roadStations(end);
sceneData.Shown = [6 20 34];

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene up to that panel
% (its "stage"), from scratch, so any panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
closingLine = ['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.'];
panels = [ ...
	fcn_INTERNAL_makePanel({'Panel 1 (goal): X and Y say where a car is. Station and offset say where it is on the road'}, ...
	1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({'Panel 2 (setup): a road with a curve, and a car that weaves about its centerline'}, ...
	1, secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({'Panel 3: each car position gets a station S (along the road) and a transverse offset t (left is positive)'}, ...
	3, secondsPerStep, drawStage(3)); ...
	fcn_INTERNAL_makePanel({'Panel 4: the same track drawn in station coordinates: the curve is gone, and the weaving is easy to see'}, ...
	1, 1.5*secondsPerStep, drawStage(4)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 5: turned back into XY, the largest difference from the original track is %.1e m', largestError)}, ...
	1, secondsPerStep, drawStage(5)); ...
	fcn_INTERNAL_makePanel({'Panel 6 (summary): fcn_Path_convertXY2St and fcn_Path_convertSt2XY undo each other.'; ...
	'Notice: use the same flag_rounding_type in both calls.'; closingLine}, ...
	1, secondsPerStep, drawStage(5))];

%% Play the panels
fcn_Path_demoPanels(panels, Goal=goalText, FigureTag='script_demo_Path_stationCoordinates', StartPanel=startPanel);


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
% Stages: 1 the goal, 2 the road and the car, 3 the station and offset of
% three positions, 4 the track in station coordinates, 5 back in XY
stepLines = {};
grid(demoAxes,'on');
if 4 == stage
	plot(demoAxes, [0 sceneData.RoadLength], [0 0], '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 5, 'DisplayName', 'The centerline');
	plot(demoAxes, sceneData.CarSt(:,1), sceneData.CarSt(:,2), 'b.-', 'LineWidth', 1.5, 'MarkerSize', 14, 'DisplayName', 'The car');
	xlim(demoAxes,[0 sceneData.RoadLength]);
	ylim(demoAxes,[-6 6]);
	xlabel(demoAxes,'Station, S [m]');
	ylabel(demoAxes,'Transverse offset, t [m], left is positive');
	% The same three positions as in panel 3, with the same colors and labels
	for ith_shown = 1:length(sceneData.Shown)
		thisSt = sceneData.CarSt(sceneData.Shown(ith_shown),:);
		fcn_INTERNAL_drawPosition(demoAxes, sceneData, ith_shown, thisSt, thisSt + [0 1.6*sign(thisSt(2))], 'center');
	end
	legend(demoAxes);
	return
end
axis(demoAxes,'equal');
xlim(demoAxes,[-5 50]);
ylim(demoAxes,[-5 50]);
xlabel(demoAxes,'X [m]');
ylabel(demoAxes,'Y [m]');
if stage < 2
	return
end
plot(demoAxes, sceneData.RoadXY(:,1), sceneData.RoadXY(:,2), '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 5, 'DisplayName', 'The centerline');
plot(demoAxes, sceneData.CarXY(:,1), sceneData.CarXY(:,2), 'b.-', 'LineWidth', 1.5, 'MarkerSize', 14, 'DisplayName', 'The car');
if 3 == stage
	for ith_shown = 1:stepIndex
		thisXY = sceneData.CarXY(sceneData.Shown(ith_shown),:);
		fcn_INTERNAL_drawPosition(demoAxes, sceneData, ith_shown, thisXY, thisXY + [-2 3.5], 'right');
	end
	k = sceneData.Shown(stepIndex);
	stepLines = {sprintf('The car at (%.1f, %.1f) is %.1f m along the road and %.1f m to the side', ...
		sceneData.CarXY(k,1), sceneData.CarXY(k,2), sceneData.CarSt(k,1), sceneData.CarSt(k,2))};
end
if stage >= 5
	plot(demoAxes, sceneData.BackXY(:,1), sceneData.BackXY(:,2), 'ro', 'MarkerSize', 9, 'DisplayName', 'Turned back into XY');
end
legend(demoAxes);
end % Ends fcn_INTERNAL_drawScene

%% fcn_INTERNAL_drawPosition
function fcn_INTERNAL_drawPosition(demoAxes, sceneData, whichOne, markerPlace, labelPlace, alignment)
% One of the three chosen car positions: a circle, and a label with its
% station and transverse offset. The color and the letter are the same in XY
% and in station coordinates, so that a reader can match them.
positionColors = [0.85 0 0; 0 0.55 0; 0.6 0 0.8];
thisSt = sceneData.CarSt(sceneData.Shown(whichOne),:);
plot(demoAxes, markerPlace(1), markerPlace(2), 'o', 'Color', positionColors(whichOne,:), 'MarkerSize', 11, 'LineWidth', 3, 'HandleVisibility', 'off');
text(demoAxes, labelPlace(1), labelPlace(2), sprintf('%s: S = %.1f, t = %.1f', char('A'+whichOne-1), thisSt(1), thisSt(2)), ...
	'Color', positionColors(whichOne,:), 'BackgroundColor', 'w', 'EdgeColor', positionColors(whichOne,:), 'HorizontalAlignment', alignment);
end % Ends fcn_INTERNAL_drawPosition
