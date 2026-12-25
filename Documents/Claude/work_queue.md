# Work queue: PathClassLibrary   (updated 2026-12-24)
Next IDs: Q008 · S001 · W008 · D003 · T001 · B004 · L001 · R001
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
*As of: 2026-12-24 23:07*
*One card per open W- or T-item, ranked in the user's order (#1 first). Status is Now, Waiting, Paused, Blocked or Someday; Next by is the user's first name, Claude, or a repo. Fields and rules: skill session-handoff, cards.md.*

### #1 Rounding option 4 works, or is no longer offered, when snapping points to a path
*The headers offer four ways to handle corners. The fourth is not written: a test run on 2026-12-24 confirmed that it stops with an error.*
- **Status:** Waiting
- **Goal:** G1
- **What:** `flag_rounding_type = 4` stops with "This method is not coded yet!" when the nearest place on the path is an inner corner (fcn_Path_snapPointToPathViaVectors.m:462-464).
- **Why:** `fcn_Path_convertXY2St` offers it too, so a caller can pick an option that fails only at some points. Its test is commented out (script_test_fcn_Path_snapPointToPathViaVectors.m:831-834).
- **How:** three ways, in Q005. No fix was made, because each way changes what callers get.
- **Then:** Claude writes the choice and its test.
- **Next by:** Sean
- **Next:** answer Q005
- **Sean's part:** Light: one answer
- **Duration:** Claude 30 min, Sean 2 min
- **Can start:** after Q005
- **Waits on:** Q005; removing the option also waits on the callers list (W006)
- **As of:** 2026-12-24 23:07
- **ID:** W004

### #2 Snapping to a path in 3D gives the right place
*Found while fixing the elevation function. The code treats a sloped 3D path as if it were flat.*
- **Status:** Waiting
- **Goal:** G1
- **What:** fix B003: `fcn_Path_snapPointToPathViaVectors` gives a wrong place when the path is 3D and slopes.
- **Why:** a point already on a ramp snaps somewhere else. `fcn_Path_convertXY2St` and `fcn_Path_snapPointOntoNearestPath` accept 3D paths and use this function. The current tests hold no 3D case.
- **How:** compute the direction along each segment from the path itself; how height counts in the sideways distance needs a definition first.
- **Then:** tests for sloped paths; the elevation function does not depend on this any more.
- **Next by:** Sean
- **Next:** answer Q006
- **Sean's part:** Light: one answer
- **Duration:** Claude 1 h, Sean 2 min
- **Can start:** after Q006
- **Waits on:** Q006
- **As of:** 2026-12-24 23:07
- **ID:** W007

### #3 The callers of this library in other repos are listed
*Asked of RepoCensus on 2026-12-24.*
- **Status:** Blocked
- **Goal:** G3
- **What:** Waiting on RepoCensus: REQ_PathClassLibrary_W006, a list of every repo that calls each `fcn_Path_` function.
- **Why:** no function is renamed and no input or output changes until this list exists (D002).
- **Then:** the list is recorded here, and changes that needed it can start.
- **Next by:** RepoCensus
- **Next:** answer the request with a receipt
- **Sean's part:** Unattended: nothing to do
- **Duration:** Claude 10 min when the answer arrives
- **Can start:** when the receipt arrives
- **Waits on:** RepoCensus
- **As of:** 2026-12-24 23:07
- **ID:** W006

## Waiting on the user
*Only what is still undecided or untested; answered items come off as soon as they are read. A BUG answer closes the test and the fix becomes a card.*
### Questions
*Self-contained: files, items, options (recommended first), what each leads to.*
- **Q005:** What should rounding option 4 do in the PathClassLibrary snapping functions? It is offered in their headers but stops with an error at inner corners. (W004) (A) At a corner, use the average of the two neighbouring segments, as option 3 does, and say so in the header: nothing that works today changes. (B) Write it fully, with directions blended along every segment: a new method, and results between corners change too. (C) Remove it from these functions: waits until RepoCensus lists the callers.
- **Q006:** Should Claude fix snapping onto sloped 3D paths in PathClassLibrary now? A point already on a ramp snaps to the wrong place. (W007) (A) Yes, on its own branch after this batch is merged: 3D results change in every repo that uses them. (B) Only after RepoCensus says which repos use 3D paths. (C) No: 3D paths are refused with a clear error message instead.
- **Q007:** Which license does PathClassLibrary have? The README says MIT and points to a `LICENSE` file that is not in the repo. (A) MIT: Claude adds the standard file, with the year and copyright holder Sean gives. (B) Another license: Sean names it. (C) None for now: the README section is changed to say so.
- **Q002:** Which axes does PathClassLibrary use? The code says x east, y north, z up only in the plot labels of `fcn_Path_addElevationToPath.m`. (A) East, north, up for the whole library: the UNCONFIRMED mark in `CLAUDE.md` comes off. (B) Any flat XY frame, chosen by the caller: `CLAUDE.md` says so. (C) Another frame: Sean names it.
- **Q003:** Should the PathClassLibrary demo stop downloading the GPSClass library? `script_demo_Path.m` installs it, but no function, test or example here calls it. (A) Yes, remove it: the install is shorter and matches `dependencies.json`. (B) No, keep it: Sean says what needs it, and `dependencies.json` is corrected through RepoCensus.
- **Q004:** What should happen to the folder `OLD_CODE_TO_ADD` in PathClassLibrary? It holds code from earlier projects; the to-do list wants to bring in the lane-change functions from it. (A) Keep it as it is until those functions are brought in. (B) Bring in the lane-change functions now: Claude makes a card for it. (C) Remove it from the repo: Sean approves the removal; git history keeps the files.

### Tests to run
*T-step ranges and the design file they are in.*
- 

## Bugs (open)
*Full B-items are kept here until closed (skill debugging).*
- **B003 Snapping onto a sloped 3D path gives the wrong place** (found 2026-12-24 by Claude)
  - Symptom: `fcn_Path_snapPointToPathViaVectors([0.5 0 0.5], [0 0 0; 1 0 1])` returns [0 0 0].
  - Expected: [0.5 0 0.5], since the point is on the path.
  - Cause (from reading): the sideways direction keeps the segment's height part (fcn_Path_findPathOrthogonalVectors.m:200), so it is not at a right angle to a sloped segment; the cross product also ignores height.
  - Status: open, W007.

## Rules learned (to place into the kit)
*`L### (<who>, YYYY-MM-DD HH:MM) "<their words>" → proposed layer: global / skill / project`*
- 

## Item notes
*Longer records of cards, by ID, when a card would grow too long.*
- **B001 (closed 2026-12-24) Wrong heights from `fcn_Path_addElevationToPath`.** Repro: points [0.25 0; 0.5 0] on the reference [0 0 0; 1 0 1] gave heights -0.125 and -0.25; right is 0.25 and 0.5. Cause: points were matched in 3D from height 0, through B003. Fix: match in XY, then interpolate the height. Guard: test cases 90001-90004.
- **B002 (closed 2026-12-24) `fcn_Path_fillPathViaUserInputs` did not run at all.** Cause: the `end` of an `if` was commented out, so MATLAB refused the file; its test was switched off and passed without running anything. Fix: the `end` is back. Guard: test cases 20001-20002, with simulated clicks.
- **W003, what stays open in the README:** the `LICENSE` file (Q007); the newer path functions have no sections of their own, only a note that names the replacements.

## Finished (newest first)
- 2026-12-24 W003: README file names, folders and examples corrected against the code; the corrected examples were run.
- 2026-12-24 W005: the click-to-draw function has a test that runs without a mouse; it uncovered B002, now fixed.
- 2026-12-24 W002: two demo calls corrected; the demo runs from its first example to its end.
- 2026-12-24 W001: elevation function fixed (B001), with tests that check the heights.
- 2026-12-24 First session: `CLAUDE.md` filled in from the repo, findings and questions recorded (Kit broadcast BC005 SETUP).
- 2026-12-24 Project set up from Claude_BrennanStarterKit (core, matlab).
