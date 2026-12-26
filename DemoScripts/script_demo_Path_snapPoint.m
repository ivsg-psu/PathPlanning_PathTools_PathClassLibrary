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
% - After Sean's review: arrows and solid lines, and new panels that show
%   % the four choices of flag_rounding_type
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - After Sean's second review: grey arrows show how choice 4's direction
%   % turns along the path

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

% Snap all three points at once, with the default choice
[placeXY, stations, ~, ~, ~, offsets] = fcn_Path_snapPointToPathViaVectors(queryXY, pathXY);

% The same point outside the corner, and one beside a segment, snapped in
% all four ways. Each offset has a sideways part (real) and a part left over
% (imaginary)
besideXY = [3 1.2];
cornerPlaces = zeros(4,2);
cornerOffsets = zeros(4,1);
besidePlaces = zeros(4,2);
besideOffsets = zeros(4,1);
for flag_rounding_type = 1:4
	[cornerPlaces(flag_rounding_type,:), ~, ~, ~, ~, realPart, imaginaryPart] = ...
		fcn_Path_snapPointToPathViaVectors(queryXY(2,:), pathXY, flag_rounding_type, -1);
	cornerOffsets(flag_rounding_type) = realPart + 1i*imaginaryPart;
	[besidePlaces(flag_rounding_type,:), ~, ~, ~, ~, realPart, imaginaryPart] = ...
		fcn_Path_snapPointToPathViaVectors(besideXY, pathXY, flag_rounding_type, -1);
	besideOffsets(flag_rounding_type) = realPart + 1i*imaginaryPart;
end

% The sideways direction that choice 4 uses, at places along the first two
% segments. It turns gradually from one segment to the next
turningStations = (1.6:0.3:7.5)';
[turningStarts, turningEnds] = fcn_Path_findOrthogonalPathVectorsAtStations(turningStations, pathXY, 4, -1);

% What the drawing function needs, in one structure
sceneData.TurningStarts = turningStarts;
sceneData.TurningVectors = turningEnds - turningStarts;
sceneData.PathXY = pathXY;
sceneData.QueryXY = queryXY;
sceneData.QueryNames = queryNames;
sceneData.PlaceXY = placeXY;
sceneData.Stations = stations;
sceneData.Offsets = offsets;
sceneData.CornerPlaces = cornerPlaces;
sceneData.CornerOffsets = cornerOffsets;
sceneData.BesideXY = besideXY;
sceneData.BesidePlaces = besidePlaces;
sceneData.BesideOffsets = besideOffsets;
sceneData.ChoiceNames = {'1: sideways from the segment before', '2: sideways from the segment after', ...
	'3: the average of both', '4: a direction that turns gradually'};

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene up to that panel
% (its "stage"), from scratch, so any panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
closingLine = ['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.'];
panels = [ ...
	fcn_INTERNAL_makePanel({'Panel 1 (goal): snap points onto a path: which place on the path belongs to each point?'}, ...
	1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({'Panel 2 (setup): a path of 3 segments, and points beside it, outside a corner, and before its start'}, ...
	1, secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({'Panel 3: the closest place to each point, one point at a time'}, ...
	3, secondsPerStep, drawStage(3)); ...
	fcn_INTERNAL_makePanel({'Panel 4: Q2 is not straight across from any segment: it lies in the gap between their sideways directions.'; ...
	'So there is no single right answer for its offset, only choices.'}, ...
	1, 2*secondsPerStep, drawStage(4)); ...
	fcn_INTERNAL_makePanel({'Panel 5: the flag_rounding_type input chooses. The offset has a sideways part (real) and a left-over part (imaginary)'}, ...
	4, 1.5*secondsPerStep, drawStage(5)); ...
	fcn_INTERNAL_makePanel({'Panel 6: the four choices side by side. Red is the sideways part, purple the left-over part.'; ...
	'Choices 1 to 3 use the nearest place, the corner. Choice 4 uses another place, and has nothing left over'}, ...
	1, 3*secondsPerStep, drawStage(6)); ...
	fcn_INTERNAL_makePanel({'Panel 7: beside a segment, choices 1 to 3 agree. Choice 4 still differs'}, ...
	2, 1.5*secondsPerStep, drawStage(7)); ...
	fcn_INTERNAL_makePanel({'Panel 8 (summary): 1 to 3 always find the nearest place, but the direction jumps at corners.'; ...
	'4 turns gradually, but its place is usually not the nearest. Pick one, and use it for the whole job.'; closingLine}, ...
	1, secondsPerStep, drawStage(8))];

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
% Stages: 1 the goal, 2 the path and points, 3 each point's place, 4 why a
% corner has no single answer, 5 the four choices one by one, 6 the four
% choices side by side, 7 the choices beside a segment, 8 all places
stepLines = {};
pathXY = sceneData.PathXY;
cornerXY = pathXY(2,:);
if 6 == stage
	fcn_INTERNAL_drawTiles(demoAxes, sceneData);
	return
end
grid(demoAxes,'on');
axis(demoAxes,'equal');
if 4 == stage || 5 == stage
	xlim(demoAxes,[2.3 6.3]);
	ylim(demoAxes,[-2.4 1.6]);
elseif 7 == stage
	xlim(demoAxes,[1.5 5]);
	ylim(demoAxes,[-1 2.5]);
else
	xlim(demoAxes,[-3 8]);
	ylim(demoAxes,[-3 7]);
end
xlabel(demoAxes,'X [m]');
ylabel(demoAxes,'Y [m]');
if stage < 2
	return
end

% The gap outside the corner, drawn first so that it lies under the rest
if 4 == stage
	sidewaysVectors = -fcn_Path_findPathOrthogonalVectors(pathXY(1:3,:), 1, -1); % to the right of each segment
	gapXY = [cornerXY; cornerXY+4*sidewaysVectors(1,:); cornerXY+4*sidewaysVectors(2,:)];
	fill(demoAxes, gapXY(:,1), gapXY(:,2), [1 0.92 0.6], 'EdgeColor', 'none', 'DisplayName', 'The gap');
end
plot(demoAxes, pathXY(:,1), pathXY(:,2), 'b-o', 'LineWidth', 2, 'MarkerFaceColor', 'b', 'DisplayName', 'The path');
if 4 == stage
	arrowsXY = 1.5*sidewaysVectors;
	quiver(demoAxes, cornerXY([1 1])', cornerXY([2 2])', arrowsXY(:,1), arrowsXY(:,2), 'off', 'Color', [0 0.6 0], ...
		'LineWidth', 3, 'MaxHeadSize', 0.25, 'DisplayName', 'Sideways from each segment');
	fcn_INTERNAL_drawPoint(demoAxes, sceneData.QueryXY(2,:), 'Q2');
end

% The points, and arrows to their closest places
if 2 == stage || 3 == stage || 8 == stage
	if 3 == stage
		shown = 1:stepIndex;
	elseif 8 == stage
		shown = 1:3;
	else
		shown = [];
	end
	if ~isempty(shown)
		fromXY = sceneData.QueryXY(shown,:);
		toXY = sceneData.PlaceXY(shown,:);
		quiver(demoAxes, fromXY(:,1), fromXY(:,2), toXY(:,1)-fromXY(:,1), toXY(:,2)-fromXY(:,2), 'off', ...
			'Color', [0 0.6 0], 'LineWidth', 3, 'MaxHeadSize', 0.3, 'DisplayName', 'To the closest place');
	end
	for ith_point = 1:3
		fcn_INTERNAL_drawPoint(demoAxes, sceneData.QueryXY(ith_point,:), sceneData.QueryNames{ith_point});
	end
	if 3 == stage
		stepLines = {sprintf('%s: closest place (%.2f, %.2f), station %.2f m, offset %.2f m', sceneData.QueryNames{stepIndex}, ...
			sceneData.PlaceXY(stepIndex,1), sceneData.PlaceXY(stepIndex,2), sceneData.Stations(stepIndex), sceneData.Offsets(stepIndex))};
	end
end

% The choices, one at a time
if 5 == stage
	if 4 == stepIndex
		fcn_INTERNAL_drawTurning(demoAxes, sceneData, -1); % Q2 is to the right of the path
	end
	fcn_INTERNAL_drawParts(demoAxes, sceneData.CornerPlaces(stepIndex,:), sceneData.QueryXY(2,:), sceneData.CornerOffsets(stepIndex));
	fcn_INTERNAL_drawPoint(demoAxes, sceneData.QueryXY(2,:), 'Q2');
	stepLines = {sprintf('Choice %s. Offset = %s m', sceneData.ChoiceNames{stepIndex}, fcn_INTERNAL_offsetText(sceneData.CornerOffsets(stepIndex)))};
elseif 7 == stage
	if 1 == stepIndex
		choice = 1;
		choiceText = 'Choices 1, 2 and 3';
	else
		choice = 4;
		choiceText = 'Choice 4';
		fcn_INTERNAL_drawTurning(demoAxes, sceneData, 1); % Q4 is to the left of the path
	end
	fcn_INTERNAL_drawParts(demoAxes, sceneData.BesidePlaces(choice,:), sceneData.BesideXY, sceneData.BesideOffsets(choice));
	fcn_INTERNAL_drawPoint(demoAxes, sceneData.BesideXY, 'Q4');
	stepLines = {sprintf('%s: place (%.2f, %.2f), offset %s m', choiceText, sceneData.BesidePlaces(choice,1), ...
		sceneData.BesidePlaces(choice,2), fcn_INTERNAL_offsetText(sceneData.BesideOffsets(choice)))};
end
legend(demoAxes);
end % Ends fcn_INTERNAL_drawScene

%% fcn_INTERNAL_drawTiles
function fcn_INTERNAL_drawTiles(demoAxes, sceneData)
% The four choices at the corner side by side, in four small plots.
% fcn_Path_demoPanels deletes them before the next step (by their Tag)
plotBox = get(demoAxes,'InnerPosition');
set(demoAxes,'Visible','off');
for choice = 1:4
	column = mod(choice-1,2);
	row = floor((choice-1)/2);
	tilePosition = [plotBox(1)+column*0.52*plotBox(3), plotBox(2)+(1-row)*0.54*plotBox(4), 0.48*plotBox(3), 0.41*plotBox(4)];
	tileAxes = axes(ancestor(demoAxes,'figure'), 'Units', get(demoAxes,'Units'), 'Position', tilePosition, 'Tag', 'demoPanels_tile');
	hold(tileAxes,'on');
	box(tileAxes,'on');
	axis(tileAxes,'equal');
	xlim(tileAxes,[2.4 6]);
	ylim(tileAxes,[-1.6 1]);
	set(tileAxes,'XTick',[],'YTick',[]);
	plot(tileAxes, sceneData.PathXY(:,1), sceneData.PathXY(:,2), 'b-o', 'LineWidth', 2, 'MarkerFaceColor', 'b');
	fcn_INTERNAL_drawParts(tileAxes, sceneData.CornerPlaces(choice,:), sceneData.QueryXY(2,:), sceneData.CornerOffsets(choice));
	fcn_INTERNAL_drawPoint(tileAxes, sceneData.QueryXY(2,:), '');
	title(tileAxes, {sceneData.ChoiceNames{choice}, sprintf('offset %s m', fcn_INTERNAL_offsetText(sceneData.CornerOffsets(choice)))}, ...
		'FontWeight', 'normal', 'FontSize', 9);
end
end % Ends fcn_INTERNAL_drawTiles

%% fcn_INTERNAL_drawTurning
function fcn_INTERNAL_drawTurning(thisAxes, sceneData, side)
% Light grey arrows along the path, in the direction that choice 4 uses at
% each place. Side: 1 for the left of the path, -1 for the right
arrows = 0.8*side*sceneData.TurningVectors;
quiver(thisAxes, sceneData.TurningStarts(:,1), sceneData.TurningStarts(:,2), arrows(:,1), arrows(:,2), 'off', ...
	'Color', [0.75 0.75 0.75], 'LineWidth', 1.5, 'MaxHeadSize', 0.05, 'DisplayName', 'The direction at each place');
end % Ends fcn_INTERNAL_drawTurning

%% fcn_INTERNAL_drawParts
function fcn_INTERNAL_drawParts(thisAxes, placeXY, queryXY, offset)
% Two arrows that lead from the place on the path to the point: the
% sideways part, then the part left over. As complex numbers, the way to
% the point is the offset times the sideways direction, which gives that
% direction.
wayToPoint = (queryXY - placeXY)*[1; 1i];
direction = wayToPoint/offset;
turn = placeXY*[1; 1i] + real(offset)*direction;
quiver(thisAxes, placeXY(1), placeXY(2), real(turn)-placeXY(1), imag(turn)-placeXY(2), 'off', ...
	'Color', [0.85 0 0], 'LineWidth', 3, 'MaxHeadSize', 0.3, 'DisplayName', 'Sideways part (real)');
if abs(imag(offset)) > 1e-6
	quiver(thisAxes, real(turn), imag(turn), queryXY(1)-real(turn), queryXY(2)-imag(turn), 'off', ...
		'Color', [0.6 0 0.8], 'LineWidth', 3, 'MaxHeadSize', 0.3/abs(imag(offset)), 'DisplayName', 'Left-over part (imaginary)');
end
plot(thisAxes, placeXY(1), placeXY(2), 'p', 'MarkerSize', 16, 'MarkerFaceColor', [0 0.8 0], 'MarkerEdgeColor', 'k', ...
	'DisplayName', 'The place on the path');
end % Ends fcn_INTERNAL_drawParts

%% fcn_INTERNAL_drawPoint
function fcn_INTERNAL_drawPoint(thisAxes, pointXY, pointName)
% A point to be snapped, with its name to the right
plot(thisAxes, pointXY(1), pointXY(2), 'ks', 'MarkerSize', 10, 'MarkerFaceColor', 'y', 'HandleVisibility', 'off');
text(thisAxes, pointXY(1), pointXY(2), ['    ' pointName]);
end % Ends fcn_INTERNAL_drawPoint

%% fcn_INTERNAL_offsetText
function offsetText = fcn_INTERNAL_offsetText(offset)
% An offset as text, without an imaginary part when there is none
if abs(imag(offset)) > 1e-6
	offsetText = sprintf('%.2f %+.2fi', real(offset), imag(offset));
else
	offsetText = sprintf('%.2f', real(offset));
end
end % Ends fcn_INTERNAL_offsetText
