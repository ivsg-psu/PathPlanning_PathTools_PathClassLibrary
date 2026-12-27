# Decisions: PathClassLibrary
<!-- Kit v0.9. Append-only: add entries at the bottom; never edit an old one. To change a decision, add a new entry that says "supersedes D###". Decisions in the words of the person who made them. -->

## Entry format

```
## D### · YYYY-MM-DD HH:MM ET · <who decided>
<What was decided.>  ← <Q-ID or S-ID it answers, if any>
Why: <reason>
Affects: <W-IDs, files, skills>
```

---

## D001 · 2026-12-24 · Sean Brennan (sbrennan@psu.edu)
Set up this repo from Claude_BrennanStarterKit with profiles core, matlab.
Why: uniform behavior across projects.
Affects: CLAUDE.md, .claude/, Documents/Claude/.

## D002 · 2026-12-24, by 11:00 PM ET · Sean Brennan (relayed by the Kit's session, its Q318; not said in this repo's chat)
The three goals G1 to G3 are right. First job "test, then fix": W001 first, then W002, W004, W005 and W003. No function is renamed and no input or output changes until RepoCensus lists the callers in other repos.  ← Q001
Why: not given.
Affects: G1 to G3, W001 to W006.

## D003 · 2026-12-24, between 11:08 and 11:15 PM ET · Sean Brennan (clicked in this repo's chat)
Rounding option 4: "Write it fully".  ← Q005
Snapping onto sloped 3D paths: fix it now, on its own branch after this merge.  ← Q006
License: "(A) Year is 2026 (current), and copyright holder is Sean Brennan", that is, MIT.  ← Q007
Why: not given.
Affects: W004, W007, LICENSE, Functions/fcn_Path_snapPointToPathViaVectors.m.

## D004 · 2026-12-24 or 25, between 11:54 PM and 12:03 AM ET · Sean Brennan (in this repo's chat)
How height counts when snapping to a 3D path: "Expose both as an optional input. A is default. Of note, Sean may need B in bridge areas." A is matching from above, as on a map; B is matching by the true 3D distance.  ← Q008
The same branch also makes both 3D coordinate conversions work: yes, both.  ← Q009
Why: bridge areas may need B.
Affects: W007; the HeightMatching option of fcn_Path_snapPointToPathViaVectors and fcn_Path_convertXY2St; the third output column of fcn_Path_convertXY2St for 3D points.

## D005 · 2026-12-25, between 12:39 and 12:42 AM ET · Sean Brennan (clicked in this repo's chat)
Move the repo to IVSG template v1.10 tonight, on the open branch, without approving a change list first, and with the installer's downloads: "Yes, with downloads".  ← Q010
The demo no longer installs GPSClass: "Yes, remove it".  ← Q003
Why: not given. Sean asked for unattended work through the night, with merges held until he is back (relayed by the Kit's session, 2026-12-25 12:35 AM; not said in this repo's chat).
Affects: W009, script_demo_Path.m, DemoScripts/, Installer/, README.md.

## D006 · 2026-12-26, between 12:34 and 1:12 AM ET · Sean Brennan (clicked in this repo's chat)
Random paths, spatial_smoothness: "Correct the header". The paths keep looking as they always have.  ← Q012
Hooks at the start and end of random paths: "Yes, ends go sideways".  ← Q013
Why: not given.
Affects: W011; fcn_Path_fillRandomPathsAboutPath and fcn_Path_fillRandomTraversalsAboutTraversal.

## D007 · 2026-12-26, between 4:17 and 4:19 AM ET · Sean Brennan (clicked in this repo's chat)
Axes of the whole library: "East, north, up" (x east, y north, z up).  ← Q002
How far fcn_Path_findAveragePath looks to each side for the closest points: "10 m", as released in PathClass_v2026_12_26.  ← Q011
OLD_CODE_TO_ADD: "Keep for now", until the lane-change functions are brought in.  ← Q004
Why: not given.
Affects: CLAUDE.md (Conventions); no code.

## D008 · 2026-12-26, between 4:55 and 5:00 AM ET · Sean Brennan (in this repo's chat)
Lane-change code: "let's try to keep the suffix portion of the names. The reason why is because these functions were part of a previous student's thesis work, and the names are associated with documentation of that thesis. This includes branching points of paths, obtain PVIPS, calculate decision point, calculate path offset." And: "instead of trying to produce 2 functions, let's try to keep the 4 functions, even if 2 of them are essentially shells around calls to existing code." He is most interested in the branching points and decision points.  ← Q015
Inputs: "Paths", as in the rest of the library.  ← Q016
Branching point: "Exactly at the gap", with the 1.5 m as an optional input.  ← Q017
Why: the names tie the functions to the thesis.
Affects: W014; fcn_Path_calculatePathOffsets, fcn_Path_branchingPointOfPaths, fcn_Path_obtainPVIPs, fcn_Path_calculateDecisionPoint; style_exceptions.md.

## D009 · 2026-12-27 02:20 AM ET · Sean Brennan (in this repo's chat)
"Let's fix XY(Z) issue first throughout repo, then items 1 and 2 in retire traversals, then smoothing as own function." Items 1 and 2 are the two missing path versions and the five missing warnings.  ← Q018 (A)
"When all retire transversals are ready, we'll create wrapper functions for the deprecated traversal functions, to expose warnings and suggest path usage. After that, we'll update the examples."
Why: "trying to deprecate the use of "Traversals" where not necessary, and use paths instead that are defined as XY(Z)" (Sean, 2026-12-26 11:46 PM).
Affects: W018 to W022. It replaces the choice of 2026-12-26 (release_audit.md, E11) to leave out heights: functions that got a 3D path and gave [X Y] now give [X Y Z]. 2D results do not change. Chosen by Claude, for Sean to correct: where two 3D paths cross, Z is the height of path_1.

## D010 · 2026-12-27, between 3:57 and 4:00 AM ET · Sean Brennan (clicked in this repo's chat)
Wrappers for resampled traversals: "Convert stations", so that results stay as they are.  ← Q020 (A)
3D traversals in the standard deviation, variance band and random functions: "Yes, path results". 2D does not change.  ← Q021 (A)
The last four functions: "Yes, all four", with their changes: a 3D fault fixed in the closest points, closest points of the average up to 10 m to each side, round markers in the yaw plot, and fcn_Path_plotPathsXY accepts NaN gaps.  ← Q022 (A)
Why: not given.
Affects: W021; all traversal functions; fcn_Path_plotPathsXY; Documents/Claude/traversal_wrappers.md.

## D011 · 2026-12-27 04:55 AM ET · Sean Brennan (in this repo's chat)
fcn_Path_findNearestPathPoints: "Match from above should be default (e.g. XY distance, no Z), but an optional input should allow 3D distance option".  ← Q019 (B, with the option)
Why: not given.
Affects: W023; fcn_Path_findNearestPathPoints, whose option is HeightMatching='full3D', the same name as in the snapping function (D004).

## D012 · 2026-12-27 04:55 AM ET · Sean Brennan (in this repo's chat)
Next release: "Goal is to do a clean-as-possible release, so no release until known issues are, to extent possible, fixed." And: "every function should have a test case (this is part of the template) [...] All functions should have been run, if they are to be release ready."
W016: "Let's keep this as a someday. It's highly unlikely."
Lane changes and intersections from yaw, and the lane-change method: "This is something that can't really be done well, or even perhaps correctly, without data. So proceeding without that data is likely to actually add bugs, not remove them. So this must wait."
Notes inside functions (several points at once in fcn_Path_snapPointOntoNearestPath; a search radius as input of the two vector functions; fcn_Path_addElevationToPath through fcn_Path_findSensorHitOnWall): "These are feature requests. These can wait until release."
L001, no dotted lines: "let's fix this if we have to rerun the demos for any reason. But if not, this is small enough to wait until the next release."
05:12 AM: Sean rests, and asks Claude to go on "as much as possible in unattended mode".
Affects: W016, W023 to W025, L001; the next release.

## D013 · 2026-12-27 09:45 AM ET · Sean Brennan (in this repo's chat)
The old copy fcn_Path_findProjectionHitOntoPath_BAD.m and its script, in Functions/DEPRECATED: "Remove both".  ← Q023 A
Why: not given. (Claude's reason for proposing it: a faulty copy, called by nothing in this repo, and the only function without a working test.)
Affects: Functions/DEPRECATED; git history keeps both files (last in commit 33a904f).

## D014 · 2026-12-27, about 11:45 AM ET · Sean Brennan (in this repo's chat)
The older README pictures that still print "traversal": redraw them before the release.  ← Q024 A
Why: not given. (The goal of D012: a clean-as-possible release.)
Affects: 35 pictures in Images/, and the README sizes and texts beside some of them; the release PathClass_v2026_12_27.
