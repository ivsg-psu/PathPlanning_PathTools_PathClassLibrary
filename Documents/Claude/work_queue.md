# Work queue: PathClassLibrary   (updated 2026-12-26)
Next IDs: Q018 · S001 · W016 · D009 · T004 · B008 · L002 · R001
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
*As of: 2026-12-26 06:04*
*One card per open W- or T-item, ranked in the user's order (#1 first). Status is Now, Waiting, Paused, Blocked or Someday; Next by is the user's first name, Claude, or a repo. Fields and rules: skill session-handoff, cards.md.*

### #1 The thesis functions for forks agree with the thesis
- **Status:** Waiting
- **Goal:** G1
- **What:** T002: compare the decision points of the new functions with numbers or figures printed in the thesis.
- **Why:** the new functions match the thesis code on made-up forks; real drives were not checked, since the thesis data are not in this repo.
- **How:** `Documents/Documentation_PathClassLibrary_laneChange.md`, "Review now".
- **Then:** Claude adds a real fork to the tests, or explains the difference.
- **Next by:** Sean
- **Next:** T002
- **Sean's part:** Medium: find the two routes of one fork, with a known decision point
- **Duration:** Sean 20 min, Claude 20 min
- **Can start:** now
- **Waits on:** T002
- **As of:** 2026-12-26 05:35
- **ID:** W014

### #2 A demo of the decision point that Sean likes
- **Status:** Waiting
- **Goal:** G2
- **What:** demo 8 of the menu, `script_demo_Path_decisionPoint`, a draft.
- **Why:** the method has several steps, which are easier to follow drawn than read.
- **How:** `Documents/Documentation_Path_DemoExplanation_decisionPoint.md`.
- **Then:** Claude changes it as Sean asks, and takes the "draft" marks off.
- **Next by:** Sean
- **Next:** T003
- **Sean's part:** Light: 2 minutes of watching
- **Duration:** Claude 15 min for changes
- **Can start:** now
- **Waits on:** T003
- **As of:** 2026-12-26 06:04
- **ID:** W015

## Waiting on the user
*Only what is still undecided or untested; answered items come off as soon as they are read. A BUG answer closes the test and the fix becomes a card.*
### Questions
*Self-contained: files, items, options (recommended first), what each leads to.*
- (none; Q015 to Q017 were answered on 2026-12-26, D008)

### Tests to run
*T-step ranges and the design file they are in.*
- **T003** (W015): watch demo 8: `script_demo_Path`, then 8. Is the step from the PVIPs to the decision point (panels 5 to 7) clear? Is the stretched Y axis fine? Is the pace right?
- **T002** (W014): does the decision point of a real fork match the thesis? Needed: the two average routes of one fork with their standard deviations, and the thesis's decision point for it. Then run `fcn_Path_calculateDecisionPoint(path_1, sigma_1, path_2, sigma_2, FigNum=1)`; `SearchDistance=30` is closest to the thesis. A code test cannot do this: the thesis data are not in this repo.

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
- **W006, who calls this library** (RepoCensus, 2026-12-24): 22 of the 59 functions have callers in other public repos; 4 of those are in DEPRECATED (fillOffsetTraversalsAboutTraversal, fillRandomTraversalsAboutTraversal, newTraversalByStationResampling, snapPointOntoNearestTraversal). No call was found that uses rounding option 4. Not covered: repos that are not public, and repos not on this PC, so "no caller found" does not mean safe. Full list: `RepoCensus_Callers_2026-12-24_PathClassLibrary.xlsx` in this repo's requests mailbox.
- **W012, how the README examples are checked:** `Project_PathClassLibrary\scratch\claudeRun_readme.m` runs all 29 examples of the chapter "Path Functions" and compares what they print with the README.
- **Release check of 2026-12-26** (`fcn_DebugTools_testRepoForRelease`, 4 minutes): all checks of files, dependencies and history passed; 841 of 845 test sections passed. The other 4, and one more in `DEPRECATED/` (which the check skips), used a variable of the section before; all 5 now set up their own data and pass by themselves.

## Finished (newest first)
- 2026-12-26 W014, first part: the four thesis functions for forks are in the library, with tests and README sections (D008). Open: T002.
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
