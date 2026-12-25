# Work queue: PathClassLibrary   (updated 2026-12-24)
Next IDs: Q005 · S001 · W006 · D002 · T001 · B001 · L001 · R001
<!-- Kit v0.9. The kit's startup hook shows Claude this file from the top down to the Item notes, Finished or Done section, each line cut at about 260 characters: keep the important parts near the top, and every card shown (the start-up text ends with "cut for length" when it is not; long sections go below Item notes). The priorities are cards: skill session-handoff and its cards.md (template, fields, rules; Kit W084). Claude updates the ID ledger in the same edit that assigns an ID. -->

## Goals
*Two to five goals: what will be true, for whom, and what shows it is reached. Every card names one. Claude drafts them marked (draft); the user confirms.*
- **G1 (draft) The path functions give correct answers, and the tests prove it.** Done when: every function in `Functions/` has a test that checks its values, and the full test suite passes.
- **G2 (draft) A new user can install the library and learn it from the README and the demo.** Done when: every step and example in the README works as written on a fresh copy.
- **G3 (draft) Other IVSG repos keep working when this library changes.** Done when: every change to a function's name, inputs or outputs has a list of its callers first.

## Names
*Names a cold reader (who knows the user's projects but not this session) would not know.*
- **RepoCensus**: the repo that records which IVSG repos call which functions; asked by a request.
- **DebugTools**: the lab's library for input checks, installing dependencies and running all tests.
- **traversal functions**: the older functions that take a structure instead of a plain list of points; being deprecated.

## Priorities
*As of: 2026-12-24 22:55*
*One card per open W- or T-item, ranked in the user's order (#1 first). Status is Now, Waiting, Paused, Blocked or Someday; Next by is the user's first name, Claude, or a repo. Fields and rules: skill session-handoff, cards.md.*

### #1 Adding elevation to a path gives correct heights
*The library's to-do list says this function seems to give wrong values, and its test says the results do not look right. Reading the code suggests a cause; nothing has been run yet.*
- **Status:** Waiting
- **Goal:** G1
- **What:** find out whether `fcn_Path_addElevationToPath` returns wrong heights, then fix it and test the values.
- **Why:** the author marked it wrong in 2024 (script_demo_Path.m:157-158), and its tests check only that the answer has three columns, so they pass either way.
- **How:** suspected cause: each point gets height 0 and is matched to the reference path in 3D (fcn_Path_addElevationToPath.m:158-168), so the reference's own height changes the match. Small test: points [0.25 0; 0.5 0] on the reference [0 0 0; 1 0 1] must give heights 0.25 and 0.5.
- **Then:** if the test fails, it becomes a B-item, and Claude proposes the fix.
- **Next by:** Sean
- **Next:** answer Q001 (goals) and give the go-ahead
- **Sean's part:** Light: one answer
- **Duration:** Claude 30 min, Sean 1 min
- **Can start:** after Q001
- **Waits on:** Q001
- **As of:** 2026-12-24 22:55
- **ID:** W001

### #2 The demo calls the functions the way they are written now
*Two calls in the demo pass a figure number where the function expects another option. The demo also downloads a library nothing here uses.*
- **Status:** Waiting
- **Goal:** G2
- **What:** correct two calls in `script_demo_Path.m` and settle the GPSClass download.
- **Why:** at line 975 the figure number 4 is read as the rounding option, and at lines 1479-1480 the figure number 1 is read as the jog angle limit (1 radian), so neither call draws its figure and both compute something else.
- **How:** add the missing option (`[]` for the default) before the figure number. GPSClass (line 203) is called by no function, test or example, and `dependencies.json` leaves it out.
- **Then:** Claude runs the demo hidden and checks that it finishes.
- **Next by:** Sean
- **Next:** answer Q003 (GPSClass)
- **Sean's part:** Light: one answer
- **Duration:** Claude 20 min, Sean 1 min
- **Can start:** after Q003
- **Waits on:** Q003
- **As of:** 2026-12-24 22:55
- **ID:** W002

### #3 The README matches the code
*The README describes older functions and has steps copied from another repo. Read against the code on 2026-12-24.*
- **Status:** Waiting
- **Goal:** G2
- **What:** correct the wrong lines, listed under Item notes, W003.
- **Why:** a new user is told to run `script_demo_AlignCoordinates`, which is not in this repo, and some examples stop with an error or put outputs in the wrong variables.
- **How:** content only; the layout and voice stay.
- **Then:** Sean reviews the wording.
- **Next by:** Sean
- **Next:** answer Q001 (goals), then say when the README should be done
- **Sean's part:** Light: reads the changed lines
- **Duration:** Claude 1 h, Sean 10 min
- **Can start:** after Q001
- **Waits on:** Q001
- **As of:** 2026-12-24 22:55
- **ID:** W003

### #4 Rounding option 4 works, or is no longer offered, when snapping points to a path
*The headers offer four ways to handle corners. The fourth is not written.*
- **Status:** Waiting
- **Goal:** G1
- **What:** `flag_rounding_type = 4` stops with "This method is not coded yet!" when the nearest place on the path is an inner corner (fcn_Path_snapPointToPathViaVectors.m:462-464).
- **Why:** `fcn_Path_convertXY2St` offers it too and says it uses that function (fcn_Path_convertXY2St.m:52-58, 78), so a caller can pick an option that fails only at some points. Its test is commented out (script_test_fcn_Path_snapPointToPathViaVectors.m:831-834).
- **How:** write the option, or remove it from the headers and check for it at the start.
- **Then:** a test for the choice made; callers in other repos are listed first if an input changes.
- **Next by:** Sean
- **Next:** answer Q001 (goals)
- **Sean's part:** Light: picks one of the two ways
- **Duration:** Claude 1 h, Sean 2 min
- **Can start:** after Q001
- **Waits on:** Q001
- **As of:** 2026-12-24 22:55
- **ID:** W004

### #5 The click-to-draw function has a test that runs
*Its test script is switched off on purpose, because it waits for mouse clicks. The suite counts it as passed.*
- **Status:** Someday
- **Goal:** G1
- **What:** `script_test_fcn_Path_fillPathViaUserInputs.m` holds all its code inside `if 1==0` (line 21) and has no checks.
- **Why:** a break in `fcn_Path_fillPathViaUserInputs` would go unnoticed.
- **How:** test the parts that need no mouse, or give the function simulated clicks.
- **Then:** nothing further.
- **Next by:** Claude
- **Next:** read the function and propose what can be tested without a mouse
- **Sean's part:** Light: tries the drawing once
- **Duration:** Claude 45 min, Sean 5 min
- **Can start:** someday
- **As of:** 2026-12-24 22:55
- **ID:** W005

## Waiting on the user
*Only what is still undecided or untested; answered items come off as soon as they are read. A BUG answer closes the test and the fix becomes a card.*
### Questions
*Self-contained: files, items, options (recommended first), what each leads to.*
- **Q001:** Are these the right goals for PathClassLibrary: G1, the functions give correct answers and the tests prove it; G2, a new user can install and learn the library from the README and the demo; G3, other IVSG repos keep working when this library changes? (A) Yes, all three: the "(draft)" marks come off. (B) Yes, but in another order: Sean gives the order, and the cards are ranked by it. (C) Other goals: Sean names them.
- **Q002:** Which axes does PathClassLibrary use? The code says x east, y north, z up only in the plot labels of `fcn_Path_addElevationToPath.m`. (A) East, north, up for the whole library: the UNCONFIRMED mark in `CLAUDE.md` comes off. (B) Any flat XY frame, chosen by the caller: `CLAUDE.md` says so. (C) Another frame: Sean names it.
- **Q003:** Should the PathClassLibrary demo stop downloading the GPSClass library? `script_demo_Path.m:203` installs it, but no function, test or example here calls it. (A) Yes, remove it: the install is shorter and matches `dependencies.json`. (B) No, keep it: Sean says what needs it, and `dependencies.json` is corrected through RepoCensus.
- **Q004:** What should happen to the folder `OLD_CODE_TO_ADD` in PathClassLibrary? It holds code from earlier projects; the to-do list wants to bring in the lane-change functions from it (script_demo_Path.m:160-166). (A) Keep it as it is until those functions are brought in. (B) Bring in the lane-change functions now: Claude makes a card for it. (C) Remove it from the repo: Sean approves the removal; git history keeps the files.

### Tests to run
*T-step ranges and the design file they are in.*
- 

## Bugs (open)
*Full B-items are kept here until closed (skill debugging).*
- 

## Rules learned (to place into the kit)
*`L### (<who>, YYYY-MM-DD HH:MM) "<their words>" → proposed layer: global / skill / project`*
- 

## Item notes
*Longer records of cards, by ID, when a card would grow too long.*
- **W003, README lines that do not match the code** (read, not run, 2026-12-24):
  - Lines 179, 181, 2181, 2184, 2189: name `script_demo_AlignCoordinates`, `fcn_AlignCoords_fit2DCoordinates` and `script_test_fcn_aligncoords_breakDataIntoLapIndices`; none is in this repo. The demo is `script_demo_Path.m`.
  - Lines 192, 196: call `Data/` "not applicable to this repo", but three tests load files from it; name a `Releases` folder that is not in the repo.
  - Line 2199: points to a `LICENSE` file that is not in the repo.
  - Lines 92-93 and 1649 on: describe two averaging functions (`...ViaStationAlignment`, `...ViaClosestPoint`) that are only in `OLD_CODE_TO_ADD/`.
  - Lines 786-790, 805-809, 824-828: call `fcn_Path_findProjectionHitOntoPath` with one sensor input; it needs a separate start and end.
  - Lines 994-997, 1036-1039: take five outputs from `fcn_Path_snapPointOntoNearestPath`; the third is now the yaw angle, so the last three land in the wrong variables.
  - The newer functions that take plain paths (such as `fcn_Path_findAveragePath`, `fcn_Path_findSensorHitOnWall`, `fcn_Path_snapPointToPathViaVectors`) are not mentioned; the deprecated ones are described without saying so.
  - Lines 1695-1752 and 1875: call or name `fcn_Path_convertXYtoTraversalStructure` and `fcn_Path_findPathSXYSegment`, which are not in `Functions/`, and `fcn_Path_FindOrthogonalHitFromPathToPath`, now spelled `fcn_Path_findOrthogonalHitFromPathToPath`.
  - Lines 1984-1985: pass the figure number where the jog angle limit goes (the same slip as in the demo, W002).

## Finished (newest first)
- 2026-12-24 First session: `CLAUDE.md` filled in from the repo, findings and questions recorded (Kit broadcast BC005 SETUP).
- 2026-12-24 Project set up from Claude_BrennanStarterKit (core, matlab).
