# Release audit: PathClassLibrary, started 2026-12-25 11:58 PM

*Sean: "ensure there are no known bugs ... check all functions. The goal is to avoid any known bugs in any release". Method: three independent readings of all functions, mechanical checks (`Project_PathClassLibrary\scratch\claudeRun_audit.m`), then every suspicion is run before it counts. The Status column shows how each item stood when it was written down.*

**Result (2026-12-26): every item below was reproduced, and all are fixed. For C05, Sean chose to correct the header and keep the behavior (Q012 A, D006). One more fault, C16, was found on the way and is fixed (Q013 A).** Details in "Result", at the end.

Function names are without `fcn_Path_`.

| ID | Function | Suspicion | Status |
|---|---|---|---|
| A01 | snapPointOntoNearestPath | 3D path: yaw includes the slope, `[1.5 0 0.5]` on `[0 0 0;1 0 0;2 0 1]` gives 0.785, not 0; a 1x2 point on a 3D path stops | suspected |
| A02 | snapPointToPathViaVectors, convertXY2St | repeated path points: NaN or wrong station at a repeated start, end or corner | suspected |
| A03 | calcDiffAnglesBetweenPathSegments | complex angles on some straight paths (acos argument just above 1) | suspected |
| A04 | findPathOrthogonalVectors | a straight reversal gives NaN joint vectors, types 3 and 4 | suspected |
| A05 | findSensorHitOnWall | a point sensor needs an exact hit; tolerance ignored; a point on a sloped wall can be missed | suspected |
| A06 | calcDiffAnglesBetweenPathSegments, calcYawFromPathSegments | one repeated point spoils all later yaws | suspected |
| A07 | findOrthogonalHitFromPathToPath | station past the end: fast mode NaN, normal mode uses the end | suspected |
| A08 | findProjectionHitOntoPath | `[]` for the search type stops with an error | suspected |
| A09 | convertPerA2PerB | the collinearity check misses negative cross products | suspected |
| A10 | findPathOrthogonalVectors | debug mode without a figure number uses an undefined figNum | suspected |
| A11 | calcPathStation | cell input: the 3D test looks at the cell, not the path; plotting 3 paths stops | suspected |
| A12 | findSensorHitOnWall | range type 3, collinear wall: hit at infinity loses its finite coordinate | suspected |
| A13 | fillRandomPathsAboutPath | num_points with flag_generate_random_stations = 0 stops; the header says it is ignored, for the wrong flag value | confirmed |
| A14 | findAveragePath | last three outputs always zero (B005) | confirmed |
| A15 | calcSinglePathStandardDeviation, fillRandomPathsAboutPath, plotPathXYWithVarianceBands, findAveragePath, findCenterlineVoteFromPathToPath, findClosestPointsToPath, findIntersectionsBetweenPaths, removePinchPointInPath | the header promises N x 3 paths; the function stops on them | confirmed |
| A16 | newPathByStationResampling | plotting a 3D path stops | confirmed |

A01 to A12 were all confirmed by running them (`claudeRun_repro1.m`, 2026-12-26 12:03 AM).

Second review: traversal, plotting and deprecated functions (T below means convertPathToTraversalStructure).

| ID | Function | Suspicion | Status |
|---|---|---|---|
| C01 | fillRandomTraversalsAboutTraversal, fillRandomPathsAboutPath | a straight reference gives all NaN (default deviation 0, then 0/0) | suspected |
| C02 | snapPointOntoNearestTraversal | 3D: station ignores the slope; needs a Yaw field its header does not list | suspected |
| C03 | findIntersectionsBetweenTraversals | station on traversal 2 is never scaled (line 258-264); wrong for 3D | suspected |
| C04 | newTraversalByStationResampling (also fillOffsetTraversals..., findTraversalStationSegment) | height becomes 0; Station is not recomputed | suspected |
| C05 | fillRandomTraversals..., fillRandomPaths... | smoothing about 4 times longer than asked (butter cutoff), sampling rate from the reference, not num_points | suspected |
| C07 | fillRandomTraversals..., fillRandomPaths..., variance bands | references of 2 to 6 points stop | suspected |
| C08 | fillRandomTraversals... | same as A13 | suspected |
| C09 | findClosestPointsToTraversal, findClosestPointsToPath | several paths of equal length stop | suspected |
| C11 | convertStToXY_DEPRECATED | cannot run at all | suspected |
| C12 | removePinchPointInTraversal, removePinchPointInPath | a closed loop stops | suspected |
| C13 | convertTraversalXYtoSy, findOrthoScatterFromTraversalToTraversals | plotting stops (more traversals than stations; empty search radius) | suspected |
| C14 | findOrthogonalHitFromTraversalToTraversal | same as A07 | suspected |
| C15 | plotPathsXY, plotTraversalsXY, plotTraversalsYaw, both UpperLowerBands | -1 opens a figure, against the headers | suspected |

C01 to C15 were run (`claudeRun_repro2.m`, 2026-12-26) and all showed a fault. Notes: C12, the path version returns one point instead of stopping; C15 was run for plotPathsXY, plotTraversalsYaw and plotPathXYWithUpperLowerBands only; C05, the measured wavelengths are far longer than asked, but the exact factor 4 comes from reading the butter call, not from this run.

Third review: averaging and path-editing functions (only what is not already above).

| ID | Function | Suspicion | Status |
|---|---|---|---|
| E01 | findAveragePath | weights given as a row scale X and Y, not the paths | suspected |
| E02 | calculateTransitionCurves | uses the intersection with the smallest X, not the first along path_1 | suspected |
| E03 | cleanPathFromForwardBackwardJogs | from the second pass on, wrong points are compared (indices of the shortened path used on the original) | suspected |
| E04 | cleanPathFromForwardBackwardJogs, equalizePathLengths | closed loops lose their closing point (unique rows) | suspected |
| E05 | equalizePathLengths | a path that must be shortened gets a point behind its end, so it doubles back | suspected |
| E06 | findClosestPointsToPath | 3D: yaw includes the slope | suspected |
| E07 | findPathStationSegment | the exact first and last stations are flagged as outside | suspected |
| E08 | findCenterPathBetweenTwoPaths | paths with different point counts can stop | suspected |
| E09 | calculateTransitionCurves | a negative radius (right turn), offered in the header, stops | suspected |
| E10 | newPathByStationResampling | a repeated point stops | suspected |
| E11 | fillOffsetPathsAboutPath | 3D: heights are dropped | suspected |
| E12 | fillSamplePaths | header says 3 paths by default, returns 4; plotting closes all of the user's figures | suspected |
| E13 | fillPathViaUserInputs | figNum = -1, offered in the header, stops | suspected |

E01 to E13 were run (`claudeRun_repro3.m`, 2026-12-26) and all showed a fault. E01 is milder than predicted: the average ends at X = 98, not 100.

## Result
- **Fixed in the code:** all items except those named below. No function changed its name, its inputs, or the number or order of its outputs.
- **Only the header was wrong, or was made clearer:** E11 and similar (offset and random paths are [X Y] only, also for 3D references; a third column would change what callers get), E12 in part (4 sample paths, not 3), E13 (no fast mode; the test call above was also wrong), C04 in part (the Station field of newTraversalByStationResampling holds the stations asked for, on purpose).
- **C05, by Sean's choice (Q012 A):** the random-path functions smooth about 4 times more than spatial_smoothness said. The header now says so; the behavior is kept, since a change would make all random paths wavier, also in other repos.
- **C16, found while drawing a picture for C05, and fixed (Q013 A):** random paths started and ended with a hook: near the two ends, the offset was applied along the road instead of sideways (rounding type 4 points along the path there). The rest of each path is unchanged:

  ![Random paths beside a straight road: above before the fix, with hooks at the start and end; below after it](../../Images/ReleaseAudit_randomPathSmoothness.png)
- **Added:** flag_3D = 1 in findClosestPointsToPath, which stopped with "not yet implemented".
- **Changed results to know about:** the average of the three sample drives has 331 points instead of 330 (E03). Where it changed, near station 285, the drives' offsets average out to within 0.21 m of zero, instead of 0.36 m.
- **Tests:** each fix has test cases (BUG cases) in its function's own test script. The 46 cases added in one batch were also run on the functions as they were before: 45 failed there, as they should. The other one, for A16, used a sloped path; a level one was added.
- **Not read:** the files in `Functions/DEPRECATED/` with BAD in their names, and the three `fcn_Path_demo...` functions (template copies). The input checks of DebugTools were not reviewed.
