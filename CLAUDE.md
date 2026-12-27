# PathClassLibrary   (project code PTHCL)
<!-- Kit v0.9 (DRAFT), roles per KIT-D029. Made from Claude_BrennanStarterKit profiles: core, matlab on 2026-12-24. Fill in every <...>; delete sections that don't apply. Keep under ~100 lines: this file loads in every session in this repo. -->

**Owner: Sean Brennan (sbrennan@psu.edu)**   <!-- The repo owner (KIT-D029): reviews and merges into main (in branch mode Claude makes its own claude/ branches, KIT-D053; in owner-commits mode the owner makes them), approves exceptions, deletions and copies between repos. Skills say "the repo owner" and mean this person. -->

**Session marker: 🪢 PathClassLibrary**   <!-- One icon per project, from the list in the kit README; no two projects share one (KIT-D022). Every message starts with it, then the time. A second session on this project at the same time adds its role: 🪢 PathClassLibrary·UI. -->

**This file and `Documents/Claude/` are this project's rules and record.** Nothing else holds project rules (no copies in a Claude app project, no stray how-we-work files). If another document disagrees with this one, say so to the user.

## Never open   <!-- KIT-D042. Files and folders Claude must never read, search, copy or check, even when asked indirectly. Each line here ALSO gets deny rules in .claude/settings.json, so Claude Code enforces it: "Read(/<path>)", "Edit(/<path>)" and "Bash(*<distinctive part of the name>*)" (a single leading / means "from the repo root"; use /<folder>/** for a whole folder). Never "//C:/...": with the colon it matches nothing (sandbox test 2026-12-07). The Read rule stops Claude's file tools and cat; only the Bash rule stops Windows type and Get-Content; the rule in the global CLAUDE.md covers everything else (scripts, MATLAB, wildcard names). Delete this section only if the repo has no such files. -->
- (none: Sean Brennan, 2026-12-24)

## Git
- GitHub: ivsg-psu/PathPlanning_PathTools_PathClassLibrary
- **Git mode: branch mode**   <!-- "branch mode" (default: Claude commits and pushes only claude/… branches; the repo owner merges into main) or "owner commits" (opt-out: Claude never commits). The two modes differ in .claude/settings.json. To switch modes, the repo owner runs the kit's update_repo_kit.ps1 -GitMode branch (or owner): it changes this line and the settings together, keeping the repo's own rules. Details: skill git-workflow. -->
- File sizes: under 20 MB may be committed; over 20 MB goes to `LargeData/` (never committed) unless the repo owner approves an exception, recorded in `Documents/Claude/style_exceptions.md` (KIT-D030). (GitHub warns at 50 MB and refuses 100 MB.) No `LargeData/` folder yet.

## Purpose
A MATLAB library of functions for paths: 2D (some 3D) lists of points that vehicles follow. It finds intersections, projections, offsets, nearest points, averages of several paths, and converts between XY and station coordinates. It is one of the first and most used libraries of the Intelligent Vehicles and Systems Group (from README.md, "About The Project").
State: released code. In 2025-2026 the "traversal" functions were deprecated in favour of ones that take plain paths (from Documentation_Path_ReleaseNotes.md). The repo follows IVSG template v1.10 since 2026-12-25 (W009).

## Start here
- State: `Documents/Claude/handoff.md`, `work_queue.md`, `decisions.md` (the kit's start-up hook, installed on each computer, shows Claude the top of the handoff and the open work at session start).
- Paths on this computer (where this repo is, Claude's work folder `Project_PathClassLibrary`, git, MATLAB version): `CLAUDE.local.md`, one per computer, not committed. If it is missing, ask the user and create it from the kit's template.
- Design and reference docs: `Documents/Documentation_PathClassLibrary_<topic>.md`.
- Using the Claude app instead of Claude Code: paste `Documents/Claude/claude_app_project_instructions.md` into the app project's instructions.

## Commands
- Demo: `script_demo_Path` from the repo root. It installs DebugTools from GitHub, then opens the demo menu; read the Gotchas first. Hidden, with its menu answered in advance: `setenv('MATLABFLAG_PATH_DEMO_MENU_RESPONSES','1|2|q')` before it.
- One function's test: `script_test_<function name>`, after the demo has set the MATLAB path (from README.md, "General Usage"; every function in `Functions/` has one).
- Full test suite, before a release: the demo's section "Check if repo is ready for release", switched off by `if 1==0`. It takes about 4 minutes, and runs each test section by itself (work_queue.md, Item notes).
- No rebuild or batch command.

## Layout (only what differs from the profile's standard)
- `Functions/DEPRECATED/`: 13 older functions, a helper for them (`fcn_Path_convertTraversalToPath`), and their tests. Still on the MATLAB path, and still needed (see Gotchas).
- `OLD_CODE_TO_ADD/`: code from earlier projects, not on the path; some is meant to be brought in (from script_demo_Path.m, TO-DO list).
- `DemoScripts/`: the demos of the menu, one topic each, explained in `Documents/Documentation_Path_DemoExplanation_<topic>.md`.
- `Examples/`: the old main demo's examples, changed to plain paths on 2026-12-27 (`script_demo_Path_walkthrough`), and a demo of `fcn_Path_findSensorHitOnWall`.
- `Data/`: five `.mat` files that three test scripts load, for `cleanPathFromForwardBackwardJogs`, `equalizePathLengths` and `findAveragePath`.
- `Utilities/`: downloaded dependencies, git-ignored, never edited here (from .gitignore:35).

## Single sources ("one list in one place")
- Release in progress and the library's to-do list: the header of `script_demo_Path.m`. Past releases: `Documents/Documentation_Path_ReleaseNotes.md`.
- Dependencies the installer downloads: `dependencies.json`.
- The demos of the menu: `demoList` in `script_demo_Path.m` (EDIT HERE).
- Which input types are valid (`path`, `paths`, `path2or3D`, `elevated_path`, `station`): `fcn_DebugTools_checkInputsToFunctions` in DebugTools, not in this repo (from fcn_Path_newPathByStationResampling.m:123-126).

## Conventions for this repo
- Units: meters for X, Y and station (from fcn_Path_findAveragePath.m:42, README.md "Definition of Station"); angles in radians (from fcn_Path_calcYawFromPathSegments.m:38).
- Axes: x east, y north, z up, for the whole library (Sean, D007).
- Sign: a distance to the left of the direction of travel is positive (from fcn_Path_findOrthogonalHitFromPathToPath.m:12-17, fcn_Path_fillOffsetPathsAboutPath.m:22-23).
- The last optional input is the figure number: `[]` means no plot, `-1` means fast mode with no input checks and no plots. It counts only when every optional input is given (from fcn_Path_cleanPathFromForwardBackwardJogs.m:77-79, 142).
- The four thesis functions for forks (`fcn_Path_branchingPointOfPaths`, `obtainPVIPs`, `calculateDecisionPoint`, `calculatePathOffsets`) keep their thesis names (D008), and take their options by name (`FigNum=1`), as the current template asks of new functions.
- Input checks and debug output are switched for the whole library by the environment variables `MATLABFLAG_PATH_FLAG_CHECK_INPUTS` and `MATLABFLAG_PATH_FLAG_DO_DEBUG` (from script_demo_Path.m, "Set environment flags").

## Related repos
- Change requests to any repo go to the shared folder `%USERPROFILE%\Desktop\Claude\Requests\<that repo>\`, never into that repo (skill `change-requests`, KIT-D052).   <!-- kit line: update_repo_kit.ps1 keeps it current -->
- Errata_Tutorials_DebugTools: input checking in almost every function, the installer and the test runner (from dependencies.json).
- Errata_MATLAB_Templates: the layout, the bootstrap block of `script_demo_Path.m`, and the three `fcn_Path_demo...` functions are copied from it; never edit them here, ask for the change there.
- RepoCensus: knows which repos call this library; asked by request (see the first Gotcha).
- Repos that use this library: listed by RepoCensus on 2026-12-24, public repos only (work_queue.md, Item notes, W006).

## Glossary
- path: N x 2 list of [X Y] points in order, N at least 2; a 3D or elevated path is N x 3 (from README.md "Definition of Path", "3D and Elevated Paths").
- station (S): distance travelled along a path from its start (from README.md "Definition of Station").
- traversal: a structure holding a path with its X, Y, Z, Diff, Station and Yaw; being deprecated (from README.md "Definition of Traversal", fcn_Path_convertPathToTraversalStructure.m:8).
- St, Sth coordinates: station, transverse offset and height, measured relative to a reference path (from fcn_Path_convertXY2St.m:3-4, 68-69).
- jog: a place where a path jumps backward and forward again (from fcn_Path_cleanPathFromForwardBackwardJogs.m:3-7).

## Gotchas
- **No function is renamed, and no input or output changed, until its callers in other repos are listed through a request to RepoCensus** (skill `change-requests`). The list of 2026-12-24 covers public repos only, so "no caller found" does not mean safe (work_queue.md, Item notes, W006).
- Running `script_demo_Path` changes files: the installer deletes older copies in `Utilities/`, downloads the newest releases, and overwrites the tracked `Installer/fcn_DebugTools_autoInstallRepos.m` with the newest DebugTools copy. It also changes folder and clears global `FLAG_*` variables (from script_demo_Path.m, the bootstrap block).
- `fcn_INTERNAL_clearUtilitiesFromPathAndFolders` deletes all of `Utilities/`; it is off (`if 1==0`) (from script_demo_Path.m, the installer section).
- `Functions/DEPRECATED/` cannot be deleted yet: traversal functions outside it use its helper `fcn_Path_convertTraversalToPath`, and other repos call four of its functions (work_queue.md, Item notes, W006).
- The traversal functions are thin wrappers around the path functions since 2026-12-27 (`Documents/Claude/traversal_wrappers.md`): fix a fault in the path function, never in the wrapper.
- 3D paths are matched from above by default, which cannot tell the levels of a bridge apart; there, use `HeightMatching='full3D'` (D004, from fcn_Path_snapPointToPathViaVectors.m, header).
- A call with fewer than all optional inputs reads a figure number as the option in that place. Give `[]` for the options before it (from fcn_Path_cleanPathFromForwardBackwardJogs.m:128-149).
- A test script wrapped in `if 1==0` passes without running anything; it once hid a function that did not run (B002).
- With `flag_rounding_type = 4`, the vectors at the two ends of a path point along it, outward, by design since 2023 (from fcn_Path_findOrthogonalPathVectorsAtStations.m, header). A point usually does not snap to the nearest place on the path but to the one whose blended vector points at it; not with `HeightMatching='full3D'` (from fcn_Path_snapPointToPathViaVectors.m, header).
- The README describes many functions twice: shortly in the chapter "Path Functions", and in depth in a later section "More on fcn_Path_...". Change both. Some of its picture files keep "Traversal" in their names; the pictures themselves show paths.
