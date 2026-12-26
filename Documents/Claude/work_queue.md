# Work queue: PathClassLibrary   (updated 2026-12-26)
Next IDs: Q014 · S001 · W012 · D007 · T002 · B007 · L002 · R001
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
*As of: 2026-12-26 00:32*
*One card per open W- or T-item, ranked in the user's order (#1 first). Status is Now, Waiting, Paused, Blocked or Someday; Next by is the user's first name, Claude, or a repo. Fields and rules: skill session-handoff, cards.md.*

### #1 The repo follows IVSG template v1.10, with demos Sean likes
*Merged as a draft (pull request 6). Sean's comments of 2026-12-25 and 2026-12-26 are done on branch `claude/2026-12-25-demo-review`.*
- **Status:** Waiting
- **Goal:** G2
- **What:** the new main demo with its menu, seven draft demos, one explanation file for each, and the corrected README.
- **Why:** a new user gets the same start as in every other IVSG repo, and sees what the library does in a few minutes.
- **How:** Sean's review page: `Documents/Documentation_PathClassLibrary_templateReview.md`.
- **Then:** Claude changes the demos as Sean asks and takes the "draft" marks off.
- **Next by:** Sean
- **Next:** T001c: watch the changed panels of demos 1, 2 and 7, and the new demo 4
- **Sean's part:** Light: 5 minutes of watching, then the merge
- **Duration:** Claude 30 min for changes, Sean 10 min
- **Can start:** now
- **Waits on:** T001c and the merge
- **As of:** 2026-12-26 00:32
- **ID:** W009

### #2 A release without known bugs
*Sean, 2026-12-25 11:58 PM: "avoid any known bugs in any release", right after the next merge.*
- **Status:** Waiting
- **Goal:** G1
- **What:** all functions were checked, and the faults found are fixed with tests (B005, B006). No known bug is open. The release notes are moved for `PathClass_v2026_12_26`.
- **Why:** other repos get the fixes only from a release.
- **How:** everything found, and what was done: `Documents/Claude/release_audit.md`.
- **Then:** after the merge, Sean publishes the release with the notes Claude gives.
- **Next by:** Sean
- **Next:** merge, then publish the release
- **Sean's part:** Light: the merge and the release
- **Duration:** Sean 10 min
- **Can start:** now
- **Waits on:** the merge
- **As of:** 2026-12-26 01:14
- **ID:** W011

## Waiting on the user
*Only what is still undecided or untested; answered items come off as soon as they are read. A BUG answer closes the test and the fix becomes a card.*
### Questions
*Self-contained: files, items, options (recommended first), what each leads to.*
- **Q002:** Which axes does PathClassLibrary use? The code says x east, y north, z up only in the plot labels of `fcn_Path_addElevationToPath.m`. (A) East, north, up for the whole library: the UNCONFIRMED mark in `CLAUDE.md` comes off. (B) Any flat XY frame, chosen by the caller: `CLAUDE.md` says so. (C) Another frame: Sean names it.
- **Q011:** Claude used (A) on 2026-12-26, since Sean wants no known bugs in the release; Sean can still choose otherwise. Should `fcn_Path_findAveragePath` return real values for closestXs, closestYs and closestDistances? They were always zero, although its header promises each path's distance from the average. (W010) (A) Yes, looking up to 10 m to each side, the radius the averaging demo uses. (B) Yes, with another radius: Sean gives it. (C) No: the header is changed to say they are not calculated.
- **Q004:** What should happen to the folder `OLD_CODE_TO_ADD` in PathClassLibrary? It holds code from earlier projects; the to-do list wants to bring in the lane-change functions from it. (A) Keep it as it is until those functions are brought in. (B) Bring in the lane-change functions now: Claude makes a card for it. (C) Remove it from the repo: Sean approves the removal; git history keeps the files.

### Tests to run
*T-step ranges and the design file they are in.*
- **T001c** (W009): the demos changed after Sean's second comments (1, 2 and 7, and the new 4), in `Documents/Documentation_PathClassLibrary_templateReview.md`.

### Set aside for Sean
*Steps that unattended work did not take, 2026-12-25.*
- A release: other repos get the fixes merged on 2026-12-25 (pull request 6) only from a release.
- `Utilities/GPSClass_v2023_06_29` is no longer used. It is git-ignored and listed in `Project_PathClassLibrary\delete_ready.txt`.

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
- **W006, who calls this library** (RepoCensus, 2026-12-24): 22 of the 59 functions have callers in other public repos; 4 of those are in DEPRECATED (fillOffsetTraversalsAboutTraversal, fillRandomTraversalsAboutTraversal, newTraversalByStationResampling, snapPointOntoNearestTraversal). No call was found that uses rounding option 4. Not covered: repos that are not public, and repos not on this PC, so "no caller found" does not mean safe. Full list: `RepoCensus_Callers_2026-12-24_PathClassLibrary.xlsx` in this repo's requests mailbox.
- **W003, what stays open in the README:** the newer path functions have no sections of their own, only a note that names the replacements.

## Finished (newest first)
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
