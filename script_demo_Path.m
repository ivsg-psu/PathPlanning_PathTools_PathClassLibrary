%% Introduction to and Purpose of the Code
% This is the explanation of the code that can be found by running
%       script_demo_Path.m
% This is a script to demonstrate the functions within the Path class
% library. This code repo is typically located at:
%   https://github.com/ivsg-psu/PathPlanning_PathTools_PathClassLibrary
%
% If you have questions or comments, please contact Sean Brennan at
% sbrennan@psu.edu
%
% IVSG template: main demo v1.9 (2026-12-23)
% IVSG template release: v1.10 (2026-12-24)
%
% The purpose of the code is to do the common operations on paths: find
% intersections, projections, offsets and nearest points, average several
% paths, and convert between XY and station coordinates. This script
% installs what the library needs, then opens a menu of short demos (in
% the DemoScripts folder). A longer tour of most functions is
% Examples/script_demo_Path_walkthrough.m.

% REVISION HISTORY:
%
% Releases before the one in progress: their full notes are in
% Documents/Documentation_Path_ReleaseNotes.md. The release in progress is
% written in full below. At release time, CUT its entry (not copy) into
% that file, and leave one line here in its place.
%
% 2022_08_19 to 2026_06_01 by Sean Brennan, sbrennan@psu.edu, and others
% - All releases up to 2026_06_01: see Documentation_Path_ReleaseNotes.md
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Release PathClass_v2026_12_26: see Documentation_Path_ReleaseNotes.md
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Release PathClass_v2026_12_26b: see Documentation_Path_ReleaseNotes.md
%
% 2026_12_27 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% (release in progress)
% - 3D paths now keep their heights in all path functions
%   % * Points made from [X Y Z] paths are now [X Y Z]; many functions gave
%   %   % [X Y] before, or stopped. Results for [X Y] paths are unchanged
%   % * CALLERS WITH 3D PATHS get a third column that was not there before,
%   %   % from: findOrthogonalPathVectorsAtStations,
%   %   % findOrthogonalHitFromPathToPath, findIntersectionsBetweenPaths,
%   %   % fillOffsetPathsAboutPath, fillRandomPathsAboutPath,
%   %   % findAveragePath, findCenterlineVoteFromPathToPath, and the four
%   %   % functions for forks
%   % * Newly take 3D paths: findProjectionHitOntoPath,
%   %   % calcYawFromPathSegments, calcDiffAnglesBetweenPathSegments,
%   %   % calculateTransitionCurves, findCenterPathBetweenTwoPaths,
%   %   % equalizePathLengths, cleanPathFromForwardBackwardJogs
%   % * Stations from branchingPointOfPaths, and SearchDistance in
%   %   % obtainPVIPs and calculateDecisionPoint, are now along the slope
%   % * findAveragePath has a fifth output, closestZs
% - Fixed findClosestPointsToPath, for several 3D paths that climb at
%   % different places, and removePinchPointInPath, for 3D paths that come back
%   % to one of their own points at another height
% - New functions: plotPathsYaw, findOrthoScatterFromPathToPaths, and
%   % spatialLowPassFilter (the smoothing of fillRandomPathsAboutPath)
% - All traversal functions now warn, once per session, that they are being
%   % deprecated, and name the path function to use
% - The traversal functions are now thin wrappers around the path functions,
%   % except convertPathToTraversalStructure. Results are the same, except:
%   % * fillRandomTraversalsAboutTraversal keeps the heights of 3D references
%   % * calcSingleTraversalStandardDeviation (and the default of
%   %   % plotTraversalXYWithVarianceBands) measures 3D from above
%   % * findAverageTraversalViaOrthoProjection looks for the closest points up
%   %   % to 10 m to each side
%   % * findClosestPointsToTraversal: 3D roads that climb at different places
%   %   % are fixed
%   % * plotTraversalsYaw draws markers
% - plotPathsXY accepts paths with NaN values, and plots them with gaps
% - The walkthrough in Examples, and the older chapters of the README, now use
%   % paths instead of traversals
% - In fcn_Path_findNearestPathPoints
%   % * CHANGED for 3D: nearest is now as seen from above. Before, it was the
%   %   % true 3D distance; HeightMatching='full3D' still gives that
% - In fcn_Path_findCenterPathBetweenTwoPaths
%   % * Fixed the order of the center points around sharp bends, where the
%   %   % center jumped ahead and back
% - In fcn_Path_calculateTransitionCurves
%   % * Fixed path_2 starting or bending exactly on path_1: the curve could be
%   %   % on the wrong side
%   % * Fixed paths that never cross, or run along one line: they stopped with
%   %   % an unclear MATLAB error instead of a message
% - Fixed vertical steps of 3D paths (same X and Y twice, at another height),
%   % which gave NaN vectors, or an error at the end of a path. Points still
%   % cannot be snapped to such a path; that stops with a clear message
% - In fcn_Path_fillPathViaUserInputs
%   % * Fixed the clicks, which could go to another open figure
%   % * Fixed moving the mouse, which gave an error if no title was given
% - equalizePathLengths warns if paths do not overlap at all
% - The plot of addElevationToPath shows arrows instead of dashed lines
% - Test cases for 40 error messages that no test had reached
% - Removed findProjectionHitOntoPath_BAD and its script from DEPRECATED: an
%   % old, faulty copy of findProjectionHitOntoPath, which stays

% TO-DO:
% 2025_06_14 by Sean Brennan, sbrennan@psu.edu
% - look at script_main_laneChange.m. Can clean this up by taking Guangwei's
%    functions and adding them into these functions too (the four functions
%    for forks were added on 2026_12_26; the lane-change method itself was not).
%    This and the next item wait for drives with known lane changes
% - add a function that finds where intersections and lange changes occur
%    within many paths by looking at change in yaw of individual paths
%    relative to mean path


%% Make sure we are running out of root directory
st = dbstack;
thisFile = which(st(1).file);
[filepath,~,~] = fileparts(thisFile);
repoSettings.StartFolder = pwd; % where MATLAB was, before the cd: the bootstrap says so if it differs
cd(filepath);


%% Settings for this repo (EDIT HERE)
% Everything a repo changes is in this section. The bootstrap block at the
% end of this file reads these settings; it must not be edited.

% Short name of this repo, as used in function names (fcn_Path_...)
% and in its environment flags (MATLABFLAG_PATH_...). The bootstrap
% sets the two flags every function reads,
% MATLABFLAG_PATH_FLAG_CHECK_INPUTS and
% MATLABFLAG_PATH_FLAG_DO_DEBUG, from this name. (They are spelled
% out here because fcn_DebugTools_testRepoForRelease looks for them as
% text.)
repoSettings.RepoShortName = 'Path';

% The MATLAB release this code is tested on. Users on another release are
% warned at install.
repoSettings.ExpectedRelease = '2025b';

% Folders of this repo to add to the MATLAB path
repoSettings.ProjectFolders = {'Functions','Data','DemoScripts'};

% Class repos only: set to true to create the Submissions and StudentWork
% folders. Folders go on the path only if listed in ProjectFolders above
% (for example 'Assignments' or 'Submissions')
repoSettings.FlagClassRepo = false;

% Dependencies: the GitHub repos this repo needs are listed in the file
% dependencies.json at the repo root, not here (see README.md,
% "Dependencies", for its format).


%% Settings for installed libraries (EDIT HERE)
% Uncomment a line only to override. The values shown are examples; the
% live defaults are set by the library named on each line.

% PlotRoad: the "center" of the ENU coordinate system for all plotting
% functions (here, the Test Track base station)
% setenv('MATLABFLAG_PLOTROAD_REFERENCE_LATITUDE','40.86368573');
% setenv('MATLABFLAG_PLOTROAD_REFERENCE_LONGITUDE','-77.83592832');
% setenv('MATLABFLAG_PLOTROAD_REFERENCE_ALTITUDE','344.189');

% PlotRoad: shifts in latitude and longitude that align MATLAB's geoplot
% images with true positions (the images are very slightly off at the
% Test Track)
% setenv('MATLABFLAG_PLOTROAD_ALIGNMATLABLLAPLOTTINGIMAGES_LAT','-0.0000008');
% setenv('MATLABFLAG_PLOTROAD_ALIGNMATLABLLAPLOTTINGIMAGES_LON','0.0000054');


%% START OF STANDARD INSTALLER CODE %%%%%%%%%
% Only the two flag names below carry the repo's short name.

%%% Clear paths and folders, if needed
if 1==1
	clear flag_Path_Folders_Initialized
end

if 1==0
	fcn_INTERNAL_clearUtilitiesFromPathAndFolders;
end

if 1==0
	% Resets all paths to factory default
	restoredefaultpath;
end


% Do we need to set up the work space?
if ~exist('flag_Path_Folders_Initialized','var') || 0==flag_Path_Folders_Initialized
	fcn_INTERNAL_setupWorkspace(repoSettings);
	flag_Path_Folders_Initialized = 1;
else
	fprintf(1,'Skipping installs as it appears this was completed previously in this session.\n');
end

%%%% END OF STANDARD INSTALLER CODE %%%%%%%%%


%% Check if repo is ready for release
% Slow: runs every test script in the repo. Use before a release only. It
% needs DebugTools, which a repo with an empty dependency list does not
% install: it is installed here first, only for this check.
if 1==0
	if ~exist('fcn_DebugTools_testRepoForRelease','file')
		fcn_INTERNAL_installLibraries({}, {});
	end
	figNum = 999999;
	repoShortName = ['_' repoSettings.RepoShortName '_'];
	fcn_DebugTools_testRepoForRelease(repoShortName, (figNum));
end

%% Start of Demo Code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   _____ _             _            __   _____                          _____          _
%  / ____| |           | |          / _| |  __ \                        / ____|        | |
% | (___ | |_ __ _ _ __| |_    ___ | |_  | |  | | ___ _ __ ___   ___   | |     ___   __| | ___
%  \___ \| __/ _` | '__| __|  / _ \|  _| | |  | |/ _ \ '_ ` _ \ / _ \  | |    / _ \ / _` |/ _ \
%  ____) | || (_| | |  | |_  | (_) | |   | |__| |  __/ | | | | | (_) | | |___| (_) | (_| |  __/
% |_____/ \__\__,_|_|   \__|  \___/|_|   |_____/ \___|_| |_| |_|\___/   \_____\___/ \__,_|\___|
%
%
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Start%20of%20Demo%20Code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

disp('Welcome to the demo code for the Path library!')

%% The demo menu
% A menu, in its own figure, of the demos in the DemoScripts folder
% (fcn_Path_demoMenu, in Functions): click a demo, or type its
% number. Each says about how long it takes. Each demo is one script that
% plays its work as panels in one figure, named with the demo's number
% (rules: the Templates repo, Documentation_Templates_DemoScripts.md). The menu runs
% it in the base workspace, so its results are there afterward, then
% prints the one line that runs it outside the menu, so it can be copied.
% Enter runs the next demo not yet shown; "Play all" runs every demo not
% yet shown; "Start over" clears the "shown" marks; "Close" (or q) closes
% the menu. The menu remembers which demos were shown in
% Data/answersSoFar_Path_demo.mat (git-ignored). It needs a person,
% so it is skipped when MATLAB was started with -batch, unless a test
% gives it answers in advance (see below).

% EDIT HERE: false skips the menu (for example, to only install)
flagShowDemoMenu = true;

% EDIT HERE: the demos, one row each: the script's name (in DemoScripts),
% its title, and about how long it takes. This is the only list of demos.
demoList = {
	'script_demo_Path_snapPoint',          'Snap points onto a path',                              'about 40 s';
	'script_demo_Path_stationCoordinates', 'Describe points by station and offset, and back',      'about 15 s';
	'script_demo_Path_sensorHits',         'Find where a sensor beam hits a path',                 'about 15 s';
	'script_demo_Path_sensorSpecialCases', 'Special cases of a sensor beam and a path',            'about 45 s';
	'script_demo_Path_offsetPaths',        'Offset a path sideways, and remove the loops',         'about 15 s';
	'script_demo_Path_averagePath',        'Average several drives of the same route',             'about 25 s';
	'script_demo_Path_bridge3D',           'Snap to the right level at a bridge (3D paths)',       'about 15 s';
	'script_demo_Path_decisionPoint',      'Where a driver must choose between two routes',        'about 25 s';
	};

if flagShowDemoMenu
	% Under matlab -batch no one can click, so the menu is skipped, unless
	% a test has given the answers in MATLABFLAG_PATH_DEMO_MENU_RESPONSES
	% (for example '3|q': run demo 3, then close; '' between two bars is
	% Enter). Answers given that way never read or write the memory file,
	% so a test leaves a person's marks as they were.
	menuResponses = getenv('MATLABFLAG_PATH_DEMO_MENU_RESPONSES');
	if batchStartupOptionUsed && isempty(menuResponses)
		fprintf(1,'The demo menu is skipped: MATLAB was started with -batch, so no one can answer it.\n');
	else
		if isempty(menuResponses)
			menuMemoryFile = fullfile(filepath, 'Data', 'answersSoFar_Path_demo.mat');
		else
			menuMemoryFile = '';
		end
		fcn_Path_demoMenu(demoList, MenuTitle=sprintf('%s demos', repoSettings.RepoShortName), ...
			MemoryFile=menuMemoryFile, Responses=menuResponses);
	end
end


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

%% IVSG BOOTSTRAP v1.8 (2026-12-23) BEGIN %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Copy this block verbatim from Errata_MATLAB_Templates. Do not edit it:
% everything a repo changes is in "Settings for this repo (EDIT HERE)" at
% the top of this file. A newer version of this block is copied over the
% whole block, from BEGIN to END.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% function fcn_INTERNAL_clearUtilitiesFromPathAndFolders
function fcn_INTERNAL_clearUtilitiesFromPathAndFolders
% Clear out the variables
clear global flag* FLAG*
clear flag*
clear path

% Clear out any path directories under Utilities. pathsep is ';' on
% Windows and ':' on Mac and Linux
path_dirs = regexp(path,pathsep,'split');
utilities_dir = fullfile(pwd,filesep,'Utilities');
for ith_dir = 1:length(path_dirs)
    utility_flag = strfind(path_dirs{ith_dir},utilities_dir);
    if ~isempty(utility_flag)
        rmpath(path_dirs{ith_dir});
    end
end

% Delete the Utilities folder, to be extra clean!
if  exist(utilities_dir,'dir')
    [status,message,message_ID] = rmdir(utilities_dir,'s');
    if 0==status
        error('Unable remove directory: %s \nReason message: %s \nand message_ID: %s\n',utilities_dir, message,message_ID);
    end
end

end % Ends fcn_INTERNAL_clearUtilitiesFromPathAndFolders

%% function fcn_INTERNAL_checkForPriorDebugInstall
function [flag_previousInstallFound, func_handle_autoInstallRepos] = fcn_INTERNAL_checkForPriorDebugInstall

% Initialize default outputs
flag_previousInstallFound = false;
func_handle_autoInstallRepos  = [];

% Look in the Utilities folder for installed DebugTools releases: folders
% only, named DebugTools_<date>, such as DebugTools_2026_12_05
utilitiesFolderSearch = fullfile(pwd,'Utilities');
if exist(utilitiesFolderSearch,'dir')
	listing = dir(fullfile(utilitiesFolderSearch,'DebugTools_*'));
	listing = listing([listing.isdir]);

	% Were any DebugTools installs found?
	if ~isempty(listing)
		% Pick the newest by the date in the folder name, not by
		% alphabetical order: an old DebugTools_v2023_01_18 sorts after
		% DebugTools_2026_12_05. A letter after the date (2026_12_04b)
		% counts as newer than the date alone.
		folderNames = {listing.name};
		sortKeys = cell(size(folderNames));
		for ith_name = 1:length(folderNames)
			dateParts = regexp(folderNames{ith_name}, '(\d{4})[_.](\d{2})[_.](\d{2})([a-z]?)', 'tokens', 'once');
			if isempty(dateParts)
				sortKeys{ith_name} = '';
			else
				sortKeys{ith_name} = cat(2, dateParts{:});
			end
		end
		[~, sortOrder] = sort(sortKeys);

		% Use the newest release that holds the installer. An old one (such
		% as a DebugTools_v2023_... folder left by the 2023 zip installer)
		% may not have it; if none has it, Installer/ is used instead.
		for ith_folder = flip(sortOrder)
			mostRecentDebugInstall = fullfile(utilitiesFolderSearch, folderNames{ith_folder}, 'Functions');
			if exist(fullfile(mostRecentDebugInstall,'fcn_DebugTools_autoInstallRepos.m'),'file')
				flag_previousInstallFound = true; % Mark flag that it was found

				currentFolder = pwd; % Save the current folder

				cd(mostRecentDebugInstall); % Move into the utilities folder

				% Create the function handle
				func_handle_autoInstallRepos = @fcn_DebugTools_autoInstallRepos;

				% Return to the root directory
				cd(currentFolder);
				break;
			end
		end
	end
end
end % Ends fcn_INTERNAL_checkForPriorDebugInstall


%% function fcn_INTERNAL_checkForAutoinstall
function [flag_previousInstallFound, func_handle_autoInstallRepos] = fcn_INTERNAL_checkForAutoinstall

flag_previousInstallFound = false;

% Navigate to the Utilities directory
autoinstallFolderSearch = fullfile(pwd,'Installer');
if exist(autoinstallFolderSearch,'dir')
	flag_previousInstallFound = true;% Set flag to indicate it was found
	currentFolder = pwd; % Save the current folder
	cd(autoinstallFolderSearch); % Move into the Installer folder
	func_handle_autoInstallRepos = @fcn_DebugTools_autoInstallRepos; % Create function handle
	cd(currentFolder); % Return to the root directory
end
end % fcn_INTERNAL_checkForAutoinstall

%% fcn_INTERNAL_setupWorkspace
function fcn_INTERNAL_setupWorkspace(repoSettings)

%% Check the repo's folder first
% Before the install, so that a folder the installer cannot work in gets a
% clear message, not an error from inside the installer. First, which folder
% this is, and whether a cloud service is syncing it (warnings only: they
% never stop or wait)
if isfield(repoSettings,'StartFolder')
	startFolder = repoSettings.StartFolder;
else
	startFolder = pwd; % a demo script older than main demo v1.8 does not record it
end
fcn_INTERNAL_checkRepoLocation(pwd, startFolder);
fcn_INTERNAL_checkWorkingPath(pwd);

%% Install dependencies
% The repos this repo needs are listed in dependencies.json at its root.
% Only direct dependencies are listed there: each library lists its own,
% and the installer installs those too. When the list is not empty, the
% installer installs DebugTools first, then the list. When the list is
% empty ([]), nothing is installed at all, and the repo runs on its own
% folders and MATLAB (bootstrap v1.6). So a repo whose own code calls
% DebugTools functions lists DebugTools like any other library, or better,
% replaces those calls with MATLAB's own functions (bootstrap v1.8).
[dependencyURLs, dependencySubfolders, dependencyNames] = fcn_INTERNAL_readDependencyList(fullfile(pwd,'dependencies.json'));
if isempty(dependencyNames)
	fprintf(1,'This %s repo needs no libraries (dependencies.json is empty): nothing to install.\n', repoSettings.RepoShortName);
else
	% DebugTools is named first, and only once if it is listed too. It is
	% known by its URL, as in the installer
	flagIsDebugTools = contains(dependencyURLs, 'DebugTools', 'IgnoreCase', true);
	fprintf(1,'This %s repo needs (dependencies.json): %s\n', repoSettings.RepoShortName, ...
		strjoin([{'DebugTools'}, dependencyNames(~flagIsDebugTools)], ', '));
	fcn_INTERNAL_installLibraries(dependencyURLs, dependencySubfolders);
end

%% Class repos only: create the Submissions and StudentWork folders
% Done before the path is set, so that Submissions exists when it is added
if repoSettings.FlagClassRepo
	if ~exist(fullfile(pwd,'Submissions'),'dir')
		mkdir('Submissions');
	end
	if ~exist(fullfile(pwd,'StudentWork'),'dir')
		mkdir('StudentWork');
	end
end

% Add this repo's folders to the path. ProjectFolders is the only list of
% folders put on the path, including class folders such as Assignments
this_project_folders = repoSettings.ProjectFolders;
fprintf(1,'\tAdding this project folders to the path: \n');
for ith_folder = 1:length(this_project_folders)
	thisFolder = this_project_folders{ith_folder};
	fprintf(1,'\t\tAdding subfolder: %s\n',thisFolder);
end
if exist('fcn_DebugTools_addSubdirectoriesToPath','file')
	fcn_DebugTools_addSubdirectoriesToPath(pwd,this_project_folders)
else
	% No DebugTools (an empty dependency list): MATLAB's own addpath, each
	% folder with its subfolders
	for ith_folder = 1:length(this_project_folders)
		thisFolder = fullfile(pwd, this_project_folders{ith_folder});
		if exist(thisFolder,'dir')
			addpath(genpath(thisFolder));
		end
	end
end

% Take off the path any folders that could hide this repo's functions
% (other repos' library copies, older releases, same-named functions).
% This session only: restarting MATLAB gives back the usual path. The
% check keeps this working with a DebugTools older than the function.
% Report="oneLine" has DebugTools say in one line what it took off. An
% offline computer may still have a DebugTools older than 2026_12_12,
% which stops with an error on Report before doing anything: then the call
% is made without it. Any other error simply happens again in that call.
% With no DebugTools (an empty dependency list) this step is skipped.
if exist('fcn_DebugTools_cleanPath','file')
	try
		fcn_DebugTools_cleanPath(RepoRoot=pwd, Report="oneLine");
	catch
		fcn_DebugTools_cleanPath(RepoRoot=pwd);
	end
end


%% Set environment flags for input checking in this library
% These are values to set if we want to check inputs or do debugging
upperName = upper(repoSettings.RepoShortName);
setenv(sprintf('MATLABFLAG_%s_FLAG_CHECK_INPUTS',upperName),'1');
setenv(sprintf('MATLABFLAG_%s_FLAG_DO_DEBUG',upperName),'0');


%% Set up warnings
thisVersion = version('-release');
thisVersionYear = str2double(thisVersion(1:4));
expectedRelease = repoSettings.ExpectedRelease;
expectedYear = str2double(expectedRelease(1:4));

% Confirm that this is the expected release
if ~strcmpi(thisVersion,expectedRelease)

	% Save current backtrace state, turn it off, issue the warning, then restore
	saved = warning("query","backtrace");
	warning("off","backtrace");
	if thisVersionYear<expectedYear
		warning('Expected MATLAB release %s, but found older release %s instead.',expectedRelease,thisVersion);
		fcn_INTERNAL_printRed('Many errors may be introduced by using an older MATLAB version.\n Users of out-of-date versions are far more likely to face additional challenges in running this code.\n');
	else
		warning('Expected MATLAB release %s, but found release %s instead.',expectedRelease,thisVersion);
		fcn_INTERNAL_printRed('Other versions have not been tested yet but should work.\nPlease report any code discrepancies so that the code can remain up-to-date!\n');
	end
	warning(saved);
	fcn_INTERNAL_waitForKey;
end

end % Ends fcn_INTERNAL_setupWorkspace

%% fcn_INTERNAL_installLibraries
function fcn_INTERNAL_installLibraries(dependencyURLs, dependencySubfolders)
% Installs DebugTools, then the listed libraries, with the newest installer
% to hand: the one in the newest Utilities/DebugTools_* release that has
% it, else the copy in Installer/. With empty lists it installs DebugTools
% alone (the release check uses this, as it needs DebugTools).
[flag_previousDebugFound, func_handle_autoInstallReposDebug] = fcn_INTERNAL_checkForPriorDebugInstall;
[flag_previousAutoinstallFound, func_handle_autoInstallReposAutoinstall] = fcn_INTERNAL_checkForAutoinstall;

if ~flag_previousDebugFound && ~flag_previousAutoinstallFound
	error('Installers are missing. Irrecoverable error!');
else
	% Decide which autoInstaller to use, defaulting to the most recent
	% one
	if flag_previousDebugFound
		func_handle_autoInstallRepos = func_handle_autoInstallReposDebug;
	else
		func_handle_autoInstallRepos = func_handle_autoInstallReposAutoinstall;
	end
end

% Clear prior global variable flags
clear global FLAG_*

% Call the function to do the install. Offline (or near GitHub's hourly
% limit), the installer itself uses the newest installed release of each
% library, and stops with one error listing any that are missing.
func_handle_autoInstallRepos(dependencyURLs, dependencySubfolders, (0), (-1));
end % Ends fcn_INTERNAL_installLibraries

%% fcn_INTERNAL_printRed
function fcn_INTERNAL_printRed(messageText)
% Prints a warning's explanation in red with DebugTools' cprintf when it
% is installed; else in plain text (an empty dependency list installs no
% DebugTools)
if exist('fcn_DebugTools_cprintf','file')
	fcn_DebugTools_cprintf('*red', messageText);
else
	fprintf(1, messageText);
end
end % Ends fcn_INTERNAL_printRed

%% fcn_INTERNAL_checkRepoLocation
function fcn_INTERNAL_checkRepoLocation(repoFolder, startFolder)
% Says which folder the demo runs from, so that a second or older copy run
% by mistake is noticed, and warns when that folder is inside a
% cloud-synced one. It only prints: it never stops the demo or waits for a
% key, so it cannot get in the way when time is short (bootstrap v1.7).
fprintf(1,'Running from this folder: %s\n', repoFolder);
if ~strcmpi(startFolder, repoFolder)
	fprintf(1,'\tMATLAB''s current folder was different: %s\n', startFolder);
	fprintf(1,'\tIt has been changed to the folder above. If that is not the copy you meant to run, open the demo script in the copy you want and run it there.\n');
end

syncService = fcn_INTERNAL_findSyncService(repoFolder);
if ~isempty(syncService)
	saved = warning("query","backtrace");
	warning("off","backtrace");
	warning(['This repo is inside a folder that %s keeps in sync: %s\n' ...
		'%s changes files while you work, so git can show nearly every file ' ...
		'as changed, and pulls can fail. The demo goes on, but please clone ' ...
		'the repo again into a folder outside %s, for example C:\\GitHub, and ' ...
		'work in that copy.'], syncService, repoFolder, syncService, syncService);
	warning(saved);
end
end % Ends fcn_INTERNAL_checkRepoLocation

%% fcn_INTERNAL_findSyncService
function syncService = fcn_INTERNAL_findSyncService(thisFolder)
% The name of the cloud service that syncs this folder, or '' for none. A
% folder counts as synced when a folder in its path is named as the
% service names its own, or when it is inside a folder that Windows lists
% in the OneDrive environment variables. Uses only MATLAB's own functions.
syncService = '';

% Each service, and the names it gives its folders (whole folder names, so
% a repo called "DropboxTools" or "ToolBox" is not taken for one)
serviceNames = {
	'OneDrive',     '^OneDrive([ -].*)?$';                 % "OneDrive - Penn State"; "OneDrive-PennState" on a Mac
	'Dropbox',      '^Dropbox([ -]*\(.*\))?$';             % "Dropbox (Personal)"
	'Google Drive', '^(Google ?Drive([ -].*)?|My Drive)$'; % "GoogleDrive-name@..." on a Mac
	'iCloud Drive', '^(iCloud ?Drive|Mobile Documents|com~apple~CloudDocs)$';
	'Box',          '^Box( Sync|-.*)?$'};                  % "Box-Box" on a Mac
folderNames = regexp(thisFolder, '[\\/]+', 'split');
for ith_service = 1:size(serviceNames,1)
	if any(~cellfun(@isempty, regexpi(folderNames, serviceNames{ith_service,2}, 'once')))
		syncService = serviceNames{ith_service,1};
		return;
	end
end

% OneDrive can sync a folder of any name; Windows lists its folders here
for variableName = {'OneDrive','OneDriveCommercial','OneDriveConsumer'}
	syncedFolder = regexprep(getenv(variableName{1}), '[\\/]+$', '');
	if ~isempty(syncedFolder) && (strcmpi(thisFolder, syncedFolder) || ...
			startsWith(thisFolder, [syncedFolder filesep], 'IgnoreCase', true))
		syncService = 'OneDrive';
		return;
	end
end
end % Ends fcn_INTERNAL_findSyncService

%% fcn_INTERNAL_checkWorkingPath
function fcn_INTERNAL_checkWorkingPath(thisPath)
% Checks the folder the repo is in, before anything is installed, so the
% warning comes first even if something later fails. Uses only MATLAB's
% own functions, because DebugTools may not be installed yet.
% - A minus sign in the path (a plain "git clone" of a repo named
%   ivsg-psu-... gives one in the repo's own folder name) or a space may
%   cause errors in some functions: a warning, then a wait for a key.
%   (Installers older than DebugTools_2026_12_14 stop with "Invalid use of
%   operator." in a folder whose name has a minus sign.)
saved = warning("query","backtrace");
warning("off","backtrace");
if contains(thisPath,'-')
	warning(['A minus sign was found in the path: %s\n' ...
		'Minus signs in folder names can cause errors in some functions, and ' ...
		'installers older than DebugTools_2026_12_14 stop on them. Please ' ...
		'consider renaming the folder (for example, replace each - with _).'], thisPath);
	fcn_INTERNAL_waitForKey;
end
if contains(thisPath,' ')
	warning(['A space was found in the path: %s\n' ...
		'Spaces in folder names can cause errors in some functions. Please ' ...
		'consider moving the repo into a folder that has no spaces in its path.'], thisPath);
	fcn_INTERNAL_waitForKey;
end
warning(saved);
end % Ends fcn_INTERNAL_checkWorkingPath

%% fcn_INTERNAL_waitForKey
function fcn_INTERNAL_waitForKey
% Waits for a key after a warning, so it can be read. Started with -batch,
% MATLAB has no one to press a key (and pause with no arguments stops with
% an error there), so it goes on at once.
if batchStartupOptionUsed
	return;
end
fprintf(1,'Press any key to continue.\n');
pause;
end % Ends fcn_INTERNAL_waitForKey

%% fcn_INTERNAL_readDependencyList
function [dependencyURLs, dependencySubfolders, dependencyNames] = fcn_INTERNAL_readDependencyList(listFile)
% Reads dependencies.json, the list of the repos this repo needs. Uses
% only MATLAB's own jsondecode, because DebugTools may not be installed
% yet. The file holds a list, [] when there are none, such as:
%   [ {"Name": "PathClass",
%      "URL": "https://github.com/ivsg-psu/PathPlanning_PathTools_PathClassLibrary",
%      "Subfolders": ["Functions", "Data"]} ]
% A missing file counts as an empty list.
dependencyURLs = {};
dependencySubfolders = {};
dependencyNames = {};
if ~exist(listFile,'file')
	return;
end

dependencyList = jsondecode(fileread(listFile));

% jsondecode gives a struct array when every entry has the same fields,
% and a cell array of structs when they differ: make both a cell array
if isstruct(dependencyList)
	dependencyList = num2cell(dependencyList);
elseif ~iscell(dependencyList) && ~isempty(dependencyList)
	error('%s must hold a list of entries, [] when there are none.', listFile);
end

for ith_repo = 1:length(dependencyList)
	thisEntry = dependencyList{ith_repo};
	if ~isstruct(thisEntry) || ~all(isfield(thisEntry,{'Name','URL','Subfolders'}))
		error('Entry %d of %s needs the fields Name, URL and Subfolders.', ith_repo, listFile);
	end
	dependencyNames{ith_repo} = thisEntry.Name; %#ok<AGROW>
	dependencyURLs{ith_repo} = thisEntry.URL; %#ok<AGROW>
	% One subfolder decodes as text, several as a cell array: make both a
	% row cell array
	dependencySubfolders{ith_repo} = reshape(cellstr(thisEntry.Subfolders),1,[]); %#ok<AGROW>
end
end % Ends fcn_INTERNAL_readDependencyList

%% IVSG BOOTSTRAP v1.8 (2026-12-23) END %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
