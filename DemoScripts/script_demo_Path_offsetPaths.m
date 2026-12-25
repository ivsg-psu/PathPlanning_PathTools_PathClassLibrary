%% script_demo_Path_offsetPaths
% Demo: make paths a fixed distance to the side of a path, and remove the
% loops this makes on the inside of a tight curve.
%
% DRAFT, 2026_12_25: not yet seen by Sean.
%
% How to run: first run script_demo_Path from the repo root (it puts this
% repo's folders on the path), then either choose this demo from its menu,
% or type:
%       script_demo_Path_offsetPaths
% To open it at a chosen panel, set demoStartPanel first:
%       demoStartPanel = 3; script_demo_Path_offsetPaths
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
goalText = sprintf('%s: offset a path sideways, and remove the loops', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
% A curve taken from the library's sample paths
samplePaths = fcn_Path_fillSamplePaths;
curveXY = samplePaths{1}(13:20,:);

% Paths beside it, to its left (positive offsets), the inside of the curve
offsets = (2:2:10)';
flag_rounding_type = 3; % at a corner, average the two segments
offsetPaths = fcn_Path_fillOffsetPathsAboutPath(curveXY, offsets, flag_rounding_type, -1);

% Remove the places where an offset path crosses itself
fixedPaths = cell(size(offsetPaths));
numPointsBefore = 0;
numPointsAfter = 0;
for ith_path = 1:length(offsetPaths)
	fixedPaths{ith_path} = fcn_Path_removePinchPointInPath(offsetPaths{ith_path}, -1);
	numPointsBefore = numPointsBefore + size(offsetPaths{ith_path},1);
	numPointsAfter = numPointsAfter + size(fixedPaths{ith_path},1);
end

% What the drawing function needs, in one structure
allXY = [curveXY; vertcat(offsetPaths{:})];
sceneData.CurveXY = curveXY;
sceneData.Offsets = offsets;
sceneData.OffsetPaths = offsetPaths;
sceneData.FixedPaths = fixedPaths;
sceneData.Limits = [min(allXY)-2; max(allXY)+2];

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene up to that panel
% (its "stage"), from scratch, so any panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
closingLine = ['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.'];
panels = [ ...
	fcn_INTERNAL_makePanel({'Panel 1 (goal): make paths beside a path, such as the edges of a road from its centerline'}, ...
	1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({'Panel 2 (setup): a path with a tight curve'}, ...
	1, secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({'Panel 3: offset paths, each 2 m further to the left of the path. The far ones cross themselves'}, ...
	length(offsets), secondsPerStep, drawStage(3)); ...
	fcn_INTERNAL_makePanel({'Panel 4: fcn_Path_removePinchPointInPath cuts out each place where a path crosses itself'}, ...
	1, 1.5*secondsPerStep, drawStage(4)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 5 (summary): the %.0f offset paths went from %.0f points to %.0f once the loops were cut out.', ...
	length(offsets), numPointsBefore, numPointsAfter); ...
	'Notice: a negative offset is to the right of the direction of travel, a positive one to the left.'; closingLine}, ...
	1, secondsPerStep, drawStage(5))];

%% Play the panels
fcn_Path_demoPanels(panels, Goal=goalText, FigureTag='script_demo_Path_offsetPaths', StartPanel=startPanel);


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
% Stages: 1 the goal, 2 the path, 3 the offset paths, 4 and 5 the offset
% paths without loops (4 shows what was cut out)
stepLines = {};
grid(demoAxes,'on');
axis(demoAxes,'equal');
xlim(demoAxes, sceneData.Limits(:,1)');
ylim(demoAxes, sceneData.Limits(:,2)');
xlabel(demoAxes,'X [m]');
ylabel(demoAxes,'Y [m]');
if stage < 2
	return
end
curveXY = sceneData.CurveXY;
plot(demoAxes, curveXY(:,1), curveXY(:,2), 'b.-', 'LineWidth', 3, 'MarkerSize', 18, 'DisplayName', 'The path');
plot(demoAxes, curveXY(1,1), curveXY(1,2), 'gs', 'MarkerSize', 12, 'MarkerFaceColor', 'g', 'DisplayName', 'Its start');

if 3 == stage
	for ith_path = 1:stepIndex
		thisPath = sceneData.OffsetPaths{ith_path};
		plot(demoAxes, thisPath(:,1), thisPath(:,2), 'r.-', 'LineWidth', 1.5, 'HandleVisibility', 'off');
	end
	stepLines = {sprintf('Offset %.0f m', sceneData.Offsets(stepIndex))};
end
if stage >= 4
	for ith_path = 1:length(sceneData.FixedPaths)
		if 4 == stage
			thisPath = sceneData.OffsetPaths{ith_path};
			cutLine = plot(demoAxes, thisPath(:,1), thisPath(:,2), '-', 'Color', [1 0.5 0], 'LineWidth', 2, 'DisplayName', 'Cut out'); % the parts kept are drawn over it below
		end
		thisPath = sceneData.FixedPaths{ith_path};
		fixedLine = plot(demoAxes, thisPath(:,1), thisPath(:,2), '-', 'Color', [0 0.6 0], 'LineWidth', 3, 'DisplayName', 'Without loops');
		if ith_path > 1
			set(fixedLine, 'HandleVisibility', 'off');
			if 4 == stage
				set(cutLine, 'HandleVisibility', 'off');
			end
		end
	end
end
legend(demoAxes);
end % Ends fcn_INTERNAL_drawScene
