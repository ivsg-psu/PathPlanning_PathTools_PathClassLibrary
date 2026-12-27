# Work queue: PathClassLibrary   (updated 2026-12-27)
Next IDs: Q025 · S001 · W026 · D015 · T004 · B012 · L002 · R001
<!-- Kit v0.9. The kit's startup hook shows Claude this file from the top down to the Item notes, Finished or Done section, each line cut at about 260 characters: keep the important parts near the top, and every card shown (the start-up text ends with "cut for length" when it is not; long sections go below Item notes). The priorities are cards: skill session-handoff and its cards.md (template, fields, rules; Kit W084). Claude updates the ID ledger in the same edit that assigns an ID. -->

## Goals
*Two to five goals: what will be true, for whom, and what shows it is reached. Every card names one. Confirmed by Sean, 2026-12-24 (D002).*
- **G1 The path functions give correct answers, and the tests prove it.** Done when: every function in `Functions/` has a test that checks its values, and the full test suite passes.
- **G2 A new user can install the library and learn it from the README and the demo.** Done when: every step and example in the README works as written on a fresh copy.
- **G3 Other IVSG repos keep working when this library changes.** Done when: every change to a function's name, inputs or outputs has a list of its callers first.

## Names
*Names a cold reader (who knows the user's projects but not this session) would not know.*
- **RepoCensus**: the repo that records which IVSG repos call which functions; asked by a request.
- **DebugTools**: the lab's library for input checks, installing dependencies and running all tests.
- **traversal functions**: the older functions that take a structure instead of a plain list of points; being deprecated.
- **snapping**: finding the place on a path closest to a given point.

## Priorities
*As of: 2026-12-27 15:26*
*One card per topic, its open W- and T-items inside, ranked in the user's order (#1 first). Fields and rules: skill session-handoff, cards.md.*
- (no cards. W018 to W023 are closed by the release `PathClass_v2026_12_27`)

## Someday (W-items without a card)
- W016 (Sean, light): revisit the search for the thesis data on forks. Not available now (Sean searched, 2026-12-26). Reminder: the work zone repos may hold similar data. Resumes when: those repos have an agent installed, or the data turn up. Details: Item notes.
- W024 (Sean, light): find lane changes and intersections from yaw, with the lane-change method of `script_main_laneChange.m`, as one item. Resumes when: drives with known lane changes turn up (D012).
- W025 (Claude): feature requests, after the release (D012): several points at once in `fcn_Path_snapPointOntoNearestPath`; a search radius as input of `fcn_Path_findPathOrthogonalVectors` and `fcn_Path_findOrthogonalPathVectorsAtStations`; `fcn_Path_addElevationToPath` through `fcn_Path_findSensorHitOnWall`.

## Waiting on the user
*Only what is still undecided or untested; answered items come off as soon as they are read. A BUG answer closes the test and the fix becomes a card.*
### Questions
*Self-contained: files, items, options (recommended first), what each leads to.*
- (none)

### Tests to run
*T-step ranges and the design file they are in.*
- (none)

### Set aside for Sean
- (none)

## Bugs (open)
*Full B-items are kept here until closed (skill debugging).*
- (none)

## Rules learned (to place into the kit)
*`L### (<who>, YYYY-MM-DD HH:MM) "<their words>" → proposed layer: global / skill / project`*
- L001 (Sean, 2026-12-25 15:04) "Avoid using dotted lines" and, for a line from a point to its match, "arrows ... might better illustrate the from/to directionality" → proposed layer: skill (the Templates repo's rules for demos)

## Item notes
*Longer records of cards, by ID, when a card would grow too long.*
- **B001 (closed 2026-12-24) Wrong heights from `fcn_Path_addElevationToPath`.** Repro: points [0.25 0; 0.5 0] on the reference [0 0 0; 1 0 1] gave heights -0.125 and -0.25; right is 0.25 and 0.5. Cause: points were matched in 3D from height 0, through B003. Fix: match in XY, then interpolate the height. Guard: test cases 90001-90004.
- **B002 (closed 2026-12-24) `fcn_Path_fillPathViaUserInputs` did not run at all.** Cause: the `end` of an `if` was commented out, so MATLAB refused the file; its test was switched off and passed without running anything. Fix: the `end` is back. Guard: test cases 20001-20002, with simulated clicks.
- **W004, how rounding option 4 works:** a point snaps to the station whose blended vector points at it, so `fcn_Path_convertXY2St` is the exact reverse of `fcn_Path_convertSt2XY`. Checked by round trips on 6 paths with 400 points each, and against a brute-force search. Since W007 it also takes 3D paths, matched from above.
- **B003 (closed 2026-12-25) 3D paths gave wrong places and stations.** Repro: a point on a ramp did not snap to itself; on a flat 3D path the station had the wrong sign. Cause: the sideways vectors kept the slope of the path, and the direction along the path was turned the wrong way in 3D. Fix: the search runs in XY and heights are added after, or in full 3D by choice. Guard: cases 90001-90005 of the snapping test, and 3D cases in the tests of convertXY2St, convertSt2XY and findPathOrthogonalVectors.
- **B005 (closed 2026-12-26) `fcn_Path_findAveragePath` returned zeros for three outputs.** Cause: the calculation was commented out. Fix: each path is searched for up to 10 m to each side of the average, NaN where none is found. Guard: case 90101 of its test.
- **B006 (closed 2026-12-26) The faults found in the release audit:** causes, fixes and tests in `release_audit.md`. For C05, the header was corrected, by Sean's choice (D006).
- **B007 (closed 2026-12-26) The variance band shrank to a point at both ends of a path.** Found by Claude in a picture for the README; it is in the release `PathClass_v2026_12_26`. Repro: `fcn_Path_plotPathXYWithVarianceBands([0 0; 20 0; 35 10; 35 30], 1, 108)`. Cause: `flag_rounding_type = 4`, whose vectors at the two ends point along the path. Fix: the sideways vectors of the first and last segments are used there, also in the older traversal version. Guard: case 90002 of the path version's test, case 90001 of the traversal version's; both failed before the fix.
- **B008 (closed 2026-12-27) `fcn_Path_calculateTransitionCurves`: unclear error, and a curve on the wrong side.** Repro: [0 0; 10 0] and [0 5; 10 5] stopped with "Index in position 2 exceeds array bounds"; [0 0; 10 0] and [10 0; 10 2; 20 -20] with radius 0.5 curved to the right instead of the left. Cause: the function had tests, but none for paths that never cross; and the turn was measured one segment too far ahead when path 2 starts exactly on path 1. Guard: cases 90105 and 90106. On 400 random pairs, only pairs that start on path 1 changed (7 of 100).
- **B009 (closed 2026-12-27) Vertical steps of 3D paths gave NaN, or an error at the end of a path.** Repro: `fcn_Path_findOrthogonalPathVectorsAtStations(4.5,[0 0 0; 4 0 0; 4 0 1])`. Cause: a step has no direction from above. Fix: it gets the vector of the segment before it. Guard: case 90003 in the tests of both vector functions. Snapping to such a path still stops, with a clear message: from above, the height and station of a step are ambiguous.
- **B010 (closed 2026-12-27) `fcn_Path_fillPathViaUserInputs` read clicks from the current figure, not its own.** This made its test fail now and then (case 20002). Moving the mouse also gave an error if no title was given. Guard: cases 90001 and 90002; both failed before the fix.
- **B011 (closed 2026-12-27) `fcn_Path_findCenterPathBetweenTwoPaths` put center points in the wrong order around sharp bends.** Repro: [0 0; 10 0; 10 10] and [0 2; 8 2; 8 10]. Cause: the next point was the one least far ahead along the present direction, which fails around a corner. Fix: the shortest way through all points. On 300 made-up roads, wrong order before: 60 (all 90 degree corners); after: 0. On the sample paths, 2 to 9 of 115 to 178 points moved. Guard: case 90105.
- **W023, how the tests' reach was measured** (2026-12-27, 5:15 to 5:45 AM): `claudeRun_cov1.m` to `claudeRun_cov4.m`, then `claudeRun_covReport.m`, in `Project_PathClassLibrary\scratch`. Every function runs in its test, except the `_BAD` copy (removed since, D013). Error messages never reached: 54 before, 14 after (most are guards that cannot be reached, or the Templates repo's demo helpers). Other lines not run: plot scaling, drawing with the mouse, demo windows, debug pictures.
- **W006, who calls this library** (RepoCensus, 2026-12-24): 22 of the 59 functions have callers in other public repos; 4 of those are in DEPRECATED (fillOffsetTraversalsAboutTraversal, fillRandomTraversalsAboutTraversal, newTraversalByStationResampling, snapPointOntoNearestTraversal). No call was found that uses rounding option 4. Not covered: repos that are not public, and repos not on this PC, so "no caller found" does not mean safe. Full list: `RepoCensus_Callers_2026-12-24_PathClassLibrary.xlsx` in this repo's requests mailbox.
- **W012, how the README examples are checked:** `Project_PathClassLibrary\scratch\claudeRun_readme.m` runs all 29 examples of the chapter "Path Functions" and compares what they print with the README.
- **W022, how the older README chapters are checked:** `claudeRun_w022_examples.m` in `Project_PathClassLibrary\scratch` runs their examples, heading by heading, and prints what they print; `claudeRun_w022_play.m` runs the walkthrough.
- **W016 (someday), the thesis data on forks.** Serves G1. Was card #1 until 2026-12-26 11:07 PM, when Sean reported that a code search did not find the data, and asked for a W-item to revisit later, "not a card". Sean's reminder: "there may be similar data sets available in the work zone repos, but this is hard to say until these repos have an agent installed."
  - Why: the four thesis functions match the thesis code on made-up forks only.
  - Needed: the two average routes of one fork, their standard deviations, and the thesis's decision point for it. The scripts in `OLD_CODE_TO_ADD` load `MappingVan_DecisionMaking_03132020.mat` and `IntersectionGPSData.mat`; neither is in this repo.
  - How: run `fcn_Path_calculateDecisionPoint` with `SearchDistance=30`, which is closest to the thesis, and compare. Similar data from another project can test the functions on a real fork, but cannot confirm the thesis's own numbers.
  - Then: Claude adds the fork to the tests, or explains the difference (about 20 min).
- **W018 to W020, how they were checked** (2026-12-27, about 2:40 AM, MATLAB R2025b): all test scripts, section by section, 1019 sections in `Functions/` and 169 in `DEPRECATED/`; 24 calls give identical results to the last commit on 2D paths, and the same XY on level 3D paths (`claudeRun_xyzOldNew.m`); 32 README examples; the 8 demos and the walkthrough ran to their ends. One test, case 20002 of `fcn_Path_fillPathViaUserInputs` (simulated clicks on a timer; not changed), failed once while six MATLABs ran, then passed 5 of 5 alone. The release check was not run.
  - Known limits (the vertical steps and the transition curves were fixed in W023, B008 and B009): Smoothing a path that bends moves its ends (table in the header of `fcn_Path_spatialLowPassFilter`). The height of an average can step where one of the paths starts or ends.
  - Callers: 3D callers in other repos get a third column; RepoCensus could not tell which calls pass 3D paths (W006). In the release notes.
- **W017, checks before the release PathClass_v2026_12_26b** (2026-12-26, 6:24 to 6:28 AM, MATLAB R2025b, DebugTools_2026_12_24): the release check passed, 925 of 925 test sections, no warnings about dependencies or history; the tests in `DEPRECATED/`, which it skips, 169 of 169 sections; all 29 README examples. Clean install: the tracked files copied into an empty folder, DebugTools installed from GitHub, demos 2 and 8 played from the menu. Template v1.10 is the current one (read on GitHub). No known bugs. Not checked: real drives for the four thesis functions, other MATLAB releases, Mac and Linux.
- **Release check of 2026-12-26, 4:22 AM, for the release before** (`fcn_DebugTools_testRepoForRelease`, 4 minutes): all checks of files, dependencies and history passed; 841 of 845 test sections passed. The other 4, and one more in `DEPRECATED/` (which the check skips), used a variable of the section before; all 5 now set up their own data and pass by themselves.

## Finished (newest first)
- 2026-12-27 W018 to W023 closed by the release `PathClass_v2026_12_27`. Checks on the branch (3:20 to 3:26 PM, MATLAB R2025b, DebugTools_2026_12_24): release check 1053 of 1053 sections, no dependency or history warnings; `DEPRECATED/`, which it skips, 174 of 174; 32 README examples match and the examples under 14 older headings run; the walkthrough and the 8 demos ran; clean install into an empty folder, demos 2 and 8 played. Template v1.10 is the current one (read on GitHub, 11:35 AM).
- 2026-12-27 Q024 A: 35 README pictures redrawn (D014), so no picture says "traversal" any more; only file names do. Two path functions still printed that word in their plots; fixed. The pictures also showed that flag_rounding_type = 4 points along the path at both ends: by design since 2023, now said in the headers and the README. How: `claudeRun_rel_redraw.m`, `claudeRun_rel_place.m` and `claudeRun_rel_three.m` in `Project_PathClassLibrary\scratch`.
- 2026-12-27 Q023 A: the old `_BAD` copy of `fcn_Path_findProjectionHitOntoPath` and its script removed (D013). Every function now has a working test. Tests at 11:02 AM: 783 of 783 sections (the find functions except averaging, names g to z, and all of `DEPRECATED/`).
- 2026-12-27 W023: known faults fixed before the release (D011, D012): nearest points as seen from above, B008 to B011, clearer messages, tests for 40 messages that no test had reached. Release check at 5:51 AM: 1053 of 1053 sections, no dependency or history warnings; with `DEPRECATED/`, 1227 of 1227 at 5:57 AM; 32 README examples, the walkthrough and the 8 demos ran. No clean install yet.
- 2026-12-27 W022: the walkthrough and the README's older chapters use paths (Sean, 4:26 AM: "Do step 3"). Every example of the README was run, and the walkthrough ran to its end. The older pictures were kept, so some still say "Traversal".
- 2026-12-27 W021: 20 of the 21 traversal functions are thin wrappers around the path functions; what changed is in `traversal_wrappers.md` (D010). All 1194 test sections passed at 4:19 AM; the release check was not run.
- 2026-12-27 W020: the smoothing is its own function, `fcn_Path_spatialLowPassFilter`; random paths are exactly as before.
- 2026-12-27 W019: `fcn_Path_plotPathsYaw` and `fcn_Path_findOrthoScatterFromPathToPaths` written; the last five traversal functions now warn.
- 2026-12-27 W018: 3D paths keep their heights in the path functions; results for 2D paths unchanged (D009).
- 2026-12-26 W017: merged by Sean as pull request 8 (a396701) and released as `PathClass_v2026_12_26b`, marked Latest; the released files are the same as the checked ones (57ba62d).
- 2026-12-26 W015: demo 8, the decision point between two routes; Sean passed it (T003, 6:08 AM: "Pass").
- 2026-12-26 W014: the four thesis functions for forks are in the library, with tests and README sections (D008). T002, a comparison with the thesis data, was removed by Sean: no data at present; it is now the someday item W016.
- 2026-12-26 W013: the variance band is drawn at its full width at both ends (B007; Q014 A, Sean, 4:36 AM). It reaches other repos with the next release.
- 2026-12-26 W012: the README has a chapter on the path functions, with a checked example of each; 19 wrong picture captions corrected.
- 2026-12-26 The template's release check was run for the first time (see Item notes), and the old lane-change code is summarized in `Documents/Documentation_PathClassLibrary_laneChange.md`.
- 2026-12-26 W009: the repo follows IVSG template v1.10, with seven demos; Sean passed them (T001c, 4:15 AM: "all look good. Pass"), and the draft marks are off.
- 2026-12-26 W011: all functions checked, the faults found fixed (B005, B006, `release_audit.md`); merged by Sean as pull request 7 and released as `PathClass_v2026_12_26`.
- 2026-12-26 W010: the averaging function returns real distances (B005; Q011 option A, used by Claude).
- 2026-12-25 W008: cutting a path exactly at a corner works (B004: the figure number was given in place of the rounding option; guard: case 90001 of its test).
- 2026-12-25 W007: 3D paths work in snapping and in both St conversions, with a choice of how height counts (D004, B003).
- 2026-12-25 W006: RepoCensus listed the callers in other repos.
- 2026-12-24 W004: rounding option 4 written in full for snapping points to a path, with tests (D003).
- 2026-12-24 `LICENSE` file added: MIT, 2026, Sean Brennan (D003).
- 2026-12-24 W003: README file names, folders and examples corrected against the code; the corrected examples were run.
- 2026-12-24 W005: the click-to-draw function has a test that runs without a mouse; it uncovered B002, now fixed.
- 2026-12-24 W002: two demo calls corrected; the demo runs from its first example to its end.
- 2026-12-24 W001: elevation function fixed (B001), with tests that check the heights.
- 2026-12-24 First session: `CLAUDE.md` filled in from the repo, findings and questions recorded (Kit broadcast BC005 SETUP).
- 2026-12-24 Project set up from Claude_BrennanStarterKit (core, matlab).
