# The lane-change code in OLD_CODE_TO_ADD: what it does, and what is worth keeping

*For Sean Brennan. Written by Claude, 2026-12-26. Sections 1 to 3 come from reading the code; the four fork functions were also run, on made-up forks. The data files the scripts load were not found in this repo, so no script can run as it is.*

## Review now

**The four fork functions of the thesis are in the library, with their thesis names** (Sean, 2026-12-26: "let's try to keep the 4 functions, even if 2 of them are essentially shells around calls to existing code"):

| Thesis | Library | What it is now |
|---|---|---|
| `fcn_calculatePathOffsets` | `fcn_Path_calculatePathOffsets` | a shell around `fcn_Path_findOrthogonalPathVectorsAtStations` |
| `fcn_branchingPointOfPaths` | `fcn_Path_branchingPointOfPaths` | rewritten, on top of `fcn_Path_snapPointToPathViaVectors` |
| `fcn_obtainPVIPs` | `fcn_Path_obtainPVIPs` | rewritten, on top of the two above and `fcn_Path_findIntersectionsBetweenPaths` |
| `fcn_calculateDecisionPoint` | `fcn_Path_calculateDecisionPoint` | the same method, on top of `fcn_Path_obtainPVIPs` |

They take paths (Q016 A), and each has a section in the README and a test script.

**Compared with the thesis code,** on forks whose answer is known (path 1 straight, path 2 leaving on an arc of radius 200 m, standard deviation 0.5 m):
1. **Decision point:** 13.73 m after the split with the thesis code, 13.8 m with the library.
2. **Branching point:** 24.4 m after the split instead of 29.9 m: exactly where the gap is 1.5 m (Q017 A). The thesis code checked every 10th point only.
3. **Forks that now work:** the thesis code gave an answer for 2 of 7 test forks. It stopped with an error when path 1 ran exactly east or west, when path 2 left to the right, and when the paths were swapped. The library gives the right answer for all 7.
4. **Anywhere on the map:** the thesis code measures from X = 1053 m. With both paths moved 3000 m west, its decision point was 6.6 km off. The library's moves with the paths.

**What a reader of the thesis will see differently**
- PVIPs are looked for up to 100 m along the paths from a fork, not 30 m; this can add PVIPs, and so move a decision point, where routes split gently. `SearchDistance=30` comes closer to the thesis.
- The number of forks is found, not given.
- The circle in the plot has the radius the thesis circle had for 1 standard deviation. The thesis also drew circles for 0.5, 1.5 and 2.

**Not checked:** real drives. The thesis data are not in this repo, so the numbers printed in the thesis were not compared. Two real routes with known results would settle it.

**Not brought in:** the lane-change method itself (section 1). It is not in a function: it is written out inside `OLD_CODE_TO_ADD/Code/script_main_laneChange.m`, lines 354 to 494. Its limits (section 1, step 3) are fixed numbers, so drives with known lane changes are needed to show that it works elsewhere.

## 1. The lane-change method (inline in the script)

**Use:** several drives of the same road are recorded. Where do drivers change lanes, and where are the lanes?

| | Name in the script | Meaning | Size, units |
|---|---|---|---|
| In | `closestXs`, `closestYs` | where each drive is, beside each point of the average path | N points x L drives, m |
| In | `closestYaws` | heading of each drive there | N x L, degrees |
| In | `x_mean`, `y_mean`, `yaw_mean` | the average path and its heading | N x 1, m and degrees |
| Out | `lane_classification` | 1 = one lane, 2 = two lanes, 0 = transition | N x 1 |
| Out | `one_lane_start`, `one_lane_end`, and the same for two lanes and transitions | where each area starts and ends | indices |
| Out | `left_lane_offset`, `right_lane_offset` | sideways positions of the two lanes | m |
| Out | `lane_width`, `path_lane_width` | half the distance between the lane centers; a plotting width for each point | m |

`fcn_Path_findAveragePath` now gives the average path and `closestXs`, `closestYs` and the signed distances; `fcn_Path_findClosestPointsToPath` gives the headings, in radians.

**Steps**
1. Signed sideways distance of each drive from the average, positive to the left (lines 365-398).
2. Heading of each drive minus the average heading, and the standard deviation of that over the drives, at each point (409).
3. Below 1.2 degrees is one lane; from 2.5 to 5 degrees is two lanes; the rest is transition. Areas shorter than 100 points become transition (412-437).
4. In the two-lane area, the two peaks of a histogram of the sideways distances are the lanes (477-494).

**Problems found**
- **Left and right are swapped:** positive distances are to the left (385), but the positive peak is called the right lane (487).
- **Only the first two-lane area is used** when there are several (477).
- **The peak search can pick a wrong bin:** it looks for the highest count of one side in the bins of both sides (487-488).
- **The filter that should leave out lane changes has no effect** (400-405).
- **A question of meaning:** headings spread where drivers change lanes, not wherever there are two lanes. "Two-lane area" may really mean "lane-change zone".

## 2. Functions for forks and decision points

**Use:** two routes share a road and then split, for example at an intersection. Where do they split, and where must a driver (or an automated vehicle) have decided?

*This table describes the thesis code, as it was before the library versions were written.*

| Function | Inputs | Outputs | Problems | Same thing in `Functions/` before 2026-12-26 |
|---|---|---|---|---|
| `fcn_branchingPointOfPaths` | `x1`, `y1`, `x2`, `y2`: two paths, columns, m | `x_branch`, `y_branch`: the points where they split, m | Limits are fixed in the code: a gap over 1.5 m that keeps growing for 10 points; splits at least 100 m apart. With three or more splits it compares with all earlier ones at once | nothing |
| `fcn_findIntersectionsOfPaths` | the same | where the paths cross, m | needs the Mapping Toolbox | `fcn_Path_findIntersectionsBetweenPaths` |
| `fcn_obtainPVIPs` | the same, plus `s1`, `s2`: standard deviation along each path (N x 1, m); `k`: number of forks | where the edges of the two paths' variance bands cross, from 0.5 to 5 standard deviations; a fork number for each | Uses the left edge of path 1 and the right edge of path 2, so the order of the paths matters. Looks only within 30 m of a split. Needs `kmeans` (a toolbox) | nothing |
| `fcn_calculateDecisionPoint` | the same as `fcn_obtainPVIPs` | `x_decision`, `y_decision`: one decision point per fork, m | Uses a fixed starting point at X = 1053 m, so it depends on the test site. Always draws. Assumes 10 crossings per fork | nothing |
| `fcn_calculatePathOffsets` | `x`, `y`: a path; `s`: standard deviation at each point, m; `s_coef`: how many of them | the left and right edges of the band: `x_offset_left`, `y_offset_left`, `x_offset_right`, `y_offset_right`, m | Fewer points out than in | `fcn_Path_fillOffsetPathsAboutPath`, but only for the same offset everywhere |

## 3. Supporting functions

All are in `OLD_CODE_TO_ADD/Code/`.

| Function | Inputs | Outputs | Use | Now |
|---|---|---|---|---|
| `fcn_RouteSegments_defineRouteStartStop`, `fcn_defineRouteStructure` | a route name, such as `'lane_change'` | start and end of that route (longitude, latitude, X, Y) | choose a test-track route | site data; not for a library |
| `fcn_RouteSegments_breakTraversalIntoLaps` | recorded data, and a route from the function above | one record per lap, and the number of laps | cut a long recording into laps | no lap function here; `fcn_Path_cutPathWithSegment` cuts once |
| `fcn_findClosestPointsFromPath` | a path; the laps; `flag_yaw`; `flag_3D` | X, Y, Z and yaw of the closest place in each lap (N x L) | compare laps with the average | `fcn_Path_findClosestPointsToPath` |
| `fcn_interparc` | number of points; X, Y, Z; method | evenly spaced points | resample a path (written by a third party) | `fcn_Path_newPathByStationResampling` |
| `fcn_meanStationProjection` | the laps; their number | laps lined up by station, and their average | average the laps | `fcn_Path_findAveragePath` |
| `fcn_calculateSigma` | `closestXs`, `closestYs`; `mean_x`, `mean_y` | `sigma`: spread of the drives at each point (N x 1, m) | width of the variance band | by reading, it stops with an error for more than one point. Use the standard deviation of the distances from `fcn_Path_findAveragePath` |
| `fcn_latealOffsetMagnitude`, `fcn_Locate_Points_Path` | points and a path | sideways distance; side (-1 left, +1 right, the opposite of this library) | which side of a path a point is on, and how far | `fcn_Path_convertXY2St` gives both |
| `fcn_getDeviationFromMean` | `mean`, `data` | `deviation` | unfinished; nothing calls it | the distances from `fcn_Path_findAveragePath` |
| `fnc_eliminateIncontinuousData` | `x`, `y` | the same without points that go backward | clean a path | `fcn_Path_cleanPathFromForwardBackwardJogs` |
| `fcn_plotPathWithVarianceShading` | `x`, `y`, `s`, `s_coef`, color | a plot | show a path with its band | `fcn_Path_plotPathXYWithVarianceBands` |

## 4. How this was checked, and what was not

- Claude checked sections 1 and 2 against the code directly, except the toolbox needs. Section 3 comes from a helper agent's reading; of it, Claude checked only `fcn_calculateSigma`.
- The "now" column compares headers, not results.
- **Not read:** the data-cleaning (`fcn_DataClean_...`) and database code the scripts also need.
- There are four copies of the lane-change script. The one named above is the newest.
