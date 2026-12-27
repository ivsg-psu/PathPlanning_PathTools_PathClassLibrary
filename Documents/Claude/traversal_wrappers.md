# The traversal functions as wrappers around the path functions (W021)

*For Sean Brennan, by Claude, 2026-12-27. Done: 20 of the 21 traversal functions now let a path function do the work, as Sean decided (D010). Function names are without `fcn_Path_`.*

**How they were compared:** each wrapper against the code before it, on 51 pairs of traversals, 17 of each kind: 2D, 3D (sloped), and "resampled" (made by `newTraversalByStationResampling`), and on some odd inputs, such as repeated points and NaN gaps. "Same" means equal within 1E-9. The averaging function was compared on four pairs or sets only, because it is slow.

| Traversal function | Works through | Results |
|---|---|---|
| findOrthogonalTraversalVectorsAtStations | findOrthogonalPathVectorsAtStations | same |
| findOrthogonalHitFromTraversalToTraversal | findOrthogonalHitFromPathToPath | same |
| findOrthoScatterFromTraversalToTraversals | findOrthoScatterFromPathToPaths | same |
| convertTraversalXYtoSy | findOrthoScatterFromPathToPaths; keeps its own plot | same |
| findIntersectionsBetweenTraversals | findIntersectionsBetweenPaths | same |
| findTraversalStationSegment | findPathStationSegment | same |
| newTraversalByStationResampling | newPathByStationResampling | same |
| snapPointOntoNearestTraversal | snapPointOntoNearestPath | same |
| fillOffsetTraversalsAboutTraversal | fillOffsetPathsAboutPath | same (still no heights) |
| findTraversalWithMostData | findPathWithMostData | same |
| findCenterlineVoteFromTraversalToTraversal | findCenterlineVoteFromPathToPath | same (still no heights) |
| plotTraversalXYWithUpperLowerBands | plotPathXYWithUpperLowerBands | same |
| removePinchPointInTraversal | removePinchPointInPath | same |
| plotTraversalsXY | plotPathsXY, which now accepts NaN gaps | same |
| plotTraversalsYaw | plotPathsYaw | same lines, with round markers |
| calcSingleTraversalStandardDeviation | calcSinglePathStandardDeviation | 3D: measured from above, up to 0.13 m different; else same |
| plotTraversalXYWithVarianceBands | plotPathXYWithVarianceBands | the same difference, if no standard deviation is given |
| fillRandomTraversalsAboutTraversal | fillRandomPathsAboutPath | 3D: heights are kept (were 0). See the note |
| findClosestPointsToTraversal | findClosestPointsToPath | same in all cases; fixes roads that climb at different places (found X = 119 where 100 is right) |
| findAverageTraversalViaOrthoProjection | findAveragePath | same average; closest points up to 10 m to each side, and up to 0.64 m different |

**Stays as it is:** convertPathToTraversalStructure makes the traversals; there is no path version.

**Note, random traversals:** about a resampled traversal, with random stations (the default), the same random seed now gives points at somewhat different places along the road. Their spread and smoothness are as before, and with the traversal's own stations the results are the same.

**Resampled traversals (Q020 A):** a resampled traversal stores the stations of the original road, which are longer than the distances between its points. The helper `convertTraversalToPath` (new, in `Functions/DEPRECATED/`) converts between the two, so that results stay as they were.

**Odd inputs:** repeated points now work in fast mode, where they were errors, and so do NaN gaps in some functions. A traversal of one single point is now an error in findTraversalWithMostData, plotTraversalXYWithUpperLowerBands and findIntersectionsBetweenTraversals, unless in fast mode. Some error messages, titles and legends now say "path".

**Corrected:** the warning of convertTraversalXYtoSy and the README named convertXY2St as its replacement; it is findOrthoScatterFromPathToPaths.

**How to repeat this:** in `Project_PathClassLibrary\scratch`: `claudeRun_w021_after.m` (the first six), `claudeRun_w021_after2a.m` and `claudeRun_w021_after2b.m` (the other 13), `claudeRun_w021_average.m`.
