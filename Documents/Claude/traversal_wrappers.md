# Traversal functions compared with their path versions (W021)

*For Sean Brennan, by Claude, 2026-12-27. Step 1 is done: every traversal function was compared, and those that agree are wrapped. The 14 that differ wait for Sean (Q020 to Q022).*

**How they were compared:** 51 pairs of traversals, 17 of each kind: 2D, 3D (sloped), and "resampled" (made by `fcn_Path_newTraversalByStationResampling`). For the wrapped ones also 7 odd inputs, such as repeated points. "Agree" means the same numbers, exactly. Function names are without `fcn_Path_`.

## Wrapped, or a wrapper already (6)
| Traversal function | Calls |
|---|---|
| snapPointOntoNearestTraversal | snapPointOntoNearestPath |
| fillOffsetTraversalsAboutTraversal | fillOffsetPathsAboutPath (from above only, so still no heights) |
| findTraversalWithMostData | findPathWithMostData |
| findCenterlineVoteFromTraversalToTraversal | findCenterlineVoteFromPathToPath (from above only, so still no heights) |
| plotTraversalXYWithUpperLowerBands | plotPathXYWithUpperLowerBands |
| removePinchPointInTraversal | removePinchPointInPath (since 2026-12-26) |

What changed for odd inputs only: some error messages are worded differently or say "path"; repeated points now work in the centerline vote, and in fast mode in the offsets, where they were errors; a NaN gap no longer stops the offsets in fast mode; a "traversal" of one single point is now an error in findTraversalWithMostData and plotTraversalXYWithUpperLowerBands, unless in fast mode. Titles and legends of plots now say "path".

## Not wrapped: the results differ (14)

### Group 1 (Q020): the Station field is not the length along the points (7)
A traversal carries its own Station field. A resampled traversal keeps the stations of the road it came from, so where the new points cut a corner, the field is longer than the distance between the points. A path has no such field; its stations are always measured from its points. In 2D and 3D these functions agree exactly. On the resampled traversals they do not:

| Traversal function | Path version | Largest difference, resampled |
|---|---|---|
| findIntersectionsBetweenTraversals | findIntersectionsBetweenPaths | stations 41 m apart |
| newTraversalByStationResampling | newPathByStationResampling | 41 |
| findTraversalStationSegment | findPathStationSegment | other points returned |
| findOrthogonalTraversalVectorsAtStations | findOrthogonalPathVectorsAtStations | places move; NaN near the end (fast mode) |
| findOrthogonalHitFromTraversalToTraversal | findOrthogonalHitFromPathToPath | the same |
| findOrthoScatterFromTraversalToTraversals | findOrthoScatterFromPathToPaths | the same |
| convertTraversalXYtoSy | findOrthoScatterFromPathToPaths | the same |

Two of these have callers in other public repos (RepoCensus, 2026-12-24): findOrthogonalTraversalVectorsAtStations and newTraversalByStationResampling.

**convertTraversalXYtoSy points to the wrong function:** its warning, and the README, say to use convertXY2St. Its results are those of findOrthoScatterFromPathToPaths.

### Group 2 (Q021): the default spread, and heights (3)
| Traversal function | Difference |
|---|---|
| calcSingleTraversalStandardDeviation | same in 2D. In 3D, it measures the average segment along the slope, the path version from above: up to 0.13 m. Resampled: up to 4.3 m, through the Station field |
| plotTraversalXYWithVarianceBands | the same differences, only if no standard deviation is given |
| fillRandomTraversalsAboutTraversal | same in 2D. In 3D, its heights are all 0; the path version keeps them. Resampled: differs through the Station field |

### Group 3 (Q022): each for its own reason (4)
| Traversal function | Difference |
|---|---|
| findClosestPointsToTraversal | agrees in all 51 cases, but still has a fault that was fixed in the path version (W018): with several roads that climb at different places, it finds X = 119 where 100 is right |
| findAverageTraversalViaOrthoProjection | the average path is the same (2 cases run). The closest points differ (0.44 m): it looks to any distance sideways, the path version up to 10 m, and they treat corners differently |
| plotTraversalsXY | same, but it can plot data with NaN gaps; plotPathsXY refuses them |
| plotTraversalsYaw | plotPathsYaw adds round markers; and the Station field, as in group 1 |

## Stays as it is (1)
convertPathToTraversalStructure makes the traversals; there is no path version. It is needed as long as the others exist.

## How to repeat this
In `Project_PathClassLibrary\scratch`: `claudeRun_w021_compare.m` (all functions, before wrapping), `claudeRun_w021_after.m` (the wrapped ones against the code before them), `claudeRun_w021_known.m` (the 3D faults).
