%% script_demo_Path_bridge3D
% Demo: a road that crosses over itself on a bridge. Matching a point to it
% from above can pick the wrong level; matching in full 3D does not.
%
% DRAFT, 2026_12_25: not yet seen by Sean.
%
% How to run: first run script_demo_Path from the repo root (it puts this
% repo's folders on the path), then either choose this demo from its menu,
% or type:
%       script_demo_Path_bridge3D
% To open it at a chosen panel, set demoStartPanel first:
%       demoStartPanel = 3; script_demo_Path_bridge3D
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
% - After Sean's review: a clearer view angle, and arrows from the car
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - After Sean's second review: panel 3 shows the whole road from above first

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
goalText = sprintf('%s: snap to the right level at a bridge', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
% A road that runs along the ground, climbs a loop, and crosses above itself
% on a bridge 6 m up
groundXYZ = [-20 0.5 0; 10 0.5 0];
rampAngles = linspace(-90,180,28)'*pi/180;
rampXYZ = [10+14*cos(rampAngles(2:end)) 14.5+14*sin(rampAngles(2:end)) linspace(6/27,6,27)'];
bridgeXYZ = [-4 -20 6];
roadXYZ = [groundXYZ; rampXYZ; bridgeXYZ];

% A car on the bridge, 1.5 m to the side of its centerline
carXYZ = [-5.5 0 6];

% The two ways to match it to the road
[aboveXYZ, aboveStation] = fcn_Path_snapPointToPathViaVectors(carXYZ, roadXYZ, HeightMatching='fromAbove');
[fullXYZ, fullStation] = fcn_Path_snapPointToPathViaVectors(carXYZ, roadXYZ, HeightMatching='full3D');
aboveDistance = norm(carXYZ - aboveXYZ);
fullDistance = norm(carXYZ - fullXYZ);

% What the drawing function needs, in one structure
sceneData.RoadXYZ = roadXYZ;
sceneData.CarXYZ = carXYZ;
sceneData.AboveXYZ = aboveXYZ;
sceneData.FullXYZ = fullXYZ;

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene up to that panel
% (its "stage"), from scratch, so any panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
closingLine = ['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.'];
panels = [ ...
	fcn_INTERNAL_makePanel({'Panel 1 (goal): a road crosses over itself. Which level is a car on?'}, ...
	1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({'Panel 2 (setup): the road climbs a loop to a bridge 6 m up. The car is on the bridge'}, ...
	1, 1.5*secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({'Panel 3: the same road seen from above, then close to the crossing: the road on the ground is closer to the car'}, ...
	2, 1.5*secondsPerStep, drawStage(3)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 4: matched from above (the default), the car is put on the ground: station %.0f m, %.1f m away', aboveStation, aboveDistance)}, ...
	1, 1.5*secondsPerStep, drawStage(4)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 5: matched in full 3D, the car is put on the bridge: station %.0f m, %.1f m away', fullStation, fullDistance)}, ...
	1, 1.5*secondsPerStep, drawStage(5)); ...
	fcn_INTERNAL_makePanel({'Panel 6 (summary): near bridges, add HeightMatching=''full3D'' at the end of the call.'; ...
	'Notice: elsewhere the default suits roads better, since a height error then cannot shift the station.'; closingLine}, ...
	1, secondsPerStep, drawStage(6))];

%% Play the panels
fcn_Path_demoPanels(panels, Goal=goalText, FigureTag='script_demo_Path_bridge3D', StartPanel=startPanel);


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
% Stages: 1 the goal, 2 the road and the car, 3 the view from above, 4 the
% match from above, 5 the match in full 3D, 6 both
stepLines = {};
roadXYZ = sceneData.RoadXYZ;
carXYZ = sceneData.CarXYZ;
grid(demoAxes,'on');
xlabel(demoAxes,'X [m]');
ylabel(demoAxes,'Y [m]');
zlabel(demoAxes,'Height [m]');
if 3 == stage
	% First the whole road, with a box around the crossing, then that box
	closeUpX = [-9 1];
	closeUpY = [-5 5];
	axis(demoAxes,'equal');
	if 1 == stepIndex
		xlim(demoAxes,[-22 26]);
		ylim(demoAxes,[-22 30]);
	else
		xlim(demoAxes,closeUpX);
		ylim(demoAxes,closeUpY);
	end
	view(demoAxes,2);
else
	xlim(demoAxes,[-22 26]);
	ylim(demoAxes,[-22 30]);
	zlim(demoAxes,[0 10]);
	view(demoAxes,[-12 34]); % close to the angle Sean chose, so nothing hides the crossing
end
if stage < 2
	return
end
plot3(demoAxes, roadXYZ(:,1), roadXYZ(:,2), roadXYZ(:,3), 'b-', 'LineWidth', 4, 'DisplayName', 'The road');
if 3 ~= stage
	plot3(demoAxes, roadXYZ(:,1), roadXYZ(:,2), 0*roadXYZ(:,3), '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 2, 'DisplayName', 'Its shadow on the ground');
elseif 1 == stepIndex
	plot3(demoAxes, closeUpX([1 2 2 1 1]), closeUpY([1 1 2 2 1]), 10*ones(1,5), '-', 'Color', [0.85 0 0], 'LineWidth', 2, 'DisplayName', 'The next view');
	stepLines = {'The whole road, with its loop. The box is around the crossing'};
else
	aboveGap = abs(carXYZ(2) - sceneData.AboveXYZ(2));
	bridgeGap = abs(carXYZ(1) - sceneData.FullXYZ(1));
	stepLines = {sprintf('The ground road is %.1f m from the car on the map, the bridge %.1f m', aboveGap, bridgeGap)};
end
if 4 == stage || 6 == stage
	fcn_INTERNAL_drawArrow(demoAxes, carXYZ, sceneData.AboveXYZ, [1 0 0], 'Matched from above');
end
if 5 == stage || 6 == stage
	fcn_INTERNAL_drawArrow(demoAxes, carXYZ, sceneData.FullXYZ, [0 0.6 0], 'Matched in full 3D');
end
plot3(demoAxes, carXYZ(1), carXYZ(2), carXYZ(3), 'ks', 'MarkerSize', 11, 'MarkerFaceColor', 'y', 'DisplayName', 'The car');
legend(demoAxes);
end % Ends fcn_INTERNAL_drawScene

%% fcn_INTERNAL_drawArrow
function fcn_INTERNAL_drawArrow(demoAxes, fromXYZ, toXYZ, arrowColor, arrowName)
% An arrow from the car to the place it was matched to, whose head has the
% same size (1.5 m) for long and short arrows, and a dot at that place
arrowXYZ = toXYZ - fromXYZ;
quiver3(demoAxes, fromXYZ(1), fromXYZ(2), fromXYZ(3), arrowXYZ(1), arrowXYZ(2), arrowXYZ(3), 'off', ...
	'Color', arrowColor, 'LineWidth', 3, 'MaxHeadSize', 1.5/norm(arrowXYZ), 'DisplayName', arrowName);
plot3(demoAxes, toXYZ(1), toXYZ(2), toXYZ(3), '.', 'Color', arrowColor, 'MarkerSize', 28, 'HandleVisibility', 'off');
end % Ends fcn_INTERNAL_drawArrow
