# Release notes: PathClassLibrary

*The full notes of past releases, moved word for word out of the header of `script_demo_Path.m` on 2026-12-25. The demo keeps the notes of the release in progress. At each release, its notes are cut from the demo and pasted here, newest first.*

## PathClass_v2026_12_27

```
2026_12_27 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
- 3D paths now keep their heights in all path functions
  % * Points made from [X Y Z] paths are now [X Y Z]; many functions gave
  %   % [X Y] before, or stopped. Results for [X Y] paths are unchanged
  % * CALLERS WITH 3D PATHS get a third column that was not there before,
  %   % from: findOrthogonalPathVectorsAtStations,
  %   % findOrthogonalHitFromPathToPath, findIntersectionsBetweenPaths,
  %   % fillOffsetPathsAboutPath, fillRandomPathsAboutPath,
  %   % findAveragePath, findCenterlineVoteFromPathToPath, and the four
  %   % functions for forks
  % * Newly take 3D paths: findProjectionHitOntoPath,
  %   % calcYawFromPathSegments, calcDiffAnglesBetweenPathSegments,
  %   % calculateTransitionCurves, findCenterPathBetweenTwoPaths,
  %   % equalizePathLengths, cleanPathFromForwardBackwardJogs
  % * Stations from branchingPointOfPaths, and SearchDistance in
  %   % obtainPVIPs and calculateDecisionPoint, are now along the slope
  % * findAveragePath has a fifth output, closestZs
- Fixed findClosestPointsToPath, for several 3D paths that climb at
  % different places, and removePinchPointInPath, for 3D paths that come back
  % to one of their own points at another height
- New functions: plotPathsYaw, findOrthoScatterFromPathToPaths, and
  % spatialLowPassFilter (the smoothing of fillRandomPathsAboutPath)
- All traversal functions now warn, once per session, that they are being
  % deprecated, and name the path function to use
- The traversal functions are now thin wrappers around the path functions,
  % except convertPathToTraversalStructure. Results are the same, except:
  % * fillRandomTraversalsAboutTraversal keeps the heights of 3D references
  % * calcSingleTraversalStandardDeviation (and the default of
  %   % plotTraversalXYWithVarianceBands) measures 3D from above
  % * findAverageTraversalViaOrthoProjection looks for the closest points up
  %   % to 10 m to each side
  % * findClosestPointsToTraversal: 3D roads that climb at different places
  %   % are fixed
  % * plotTraversalsYaw draws markers
- plotPathsXY accepts paths with NaN values, and plots them with gaps
- The walkthrough in Examples, and the older chapters of the README, now use
  % paths instead of traversals
- In fcn_Path_findNearestPathPoints
  % * CHANGED for 3D: nearest is now as seen from above. Before, it was the
  %   % true 3D distance; HeightMatching='full3D' still gives that
- In fcn_Path_findCenterPathBetweenTwoPaths
  % * Fixed the order of the center points around sharp bends, where the
  %   % center jumped ahead and back
- In fcn_Path_calculateTransitionCurves
  % * Fixed path_2 starting or bending exactly on path_1: the curve could be
  %   % on the wrong side
  % * Fixed paths that never cross, or run along one line: they stopped with
  %   % an unclear MATLAB error instead of a message
- Fixed vertical steps of 3D paths (same X and Y twice, at another height),
  % which gave NaN vectors, or an error at the end of a path. Points still
  % cannot be snapped to such a path; that stops with a clear message
- In fcn_Path_fillPathViaUserInputs
  % * Fixed the clicks, which could go to another open figure
  % * Fixed moving the mouse, which gave an error if no title was given
- equalizePathLengths warns if paths do not overlap at all
- The plot of addElevationToPath shows arrows instead of dashed lines
- Test cases for 40 error messages that no test had reached
- Removed findProjectionHitOntoPath_BAD and its script from DEPRECATED: an
  % old, faulty copy of findProjectionHitOntoPath, which stays
- The plots of fillOffsetPathsAboutPath and removePinchPointInPath say path,
  % not traversal
- In README.md
  % * Redrew 35 pictures with the current functions
  % * Said where the vectors of flag_rounding_type = 4 point at the two ends
  %   % of a path: along the path, outward. Also in the headers of the two
  %   % functions that find these vectors. Their results are unchanged
```

## PathClass_v2026_12_26b

```
2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
- In DemoScripts
  % * Sean reviewed the seven demos: they are no longer drafts
  % * Added demo 8, the decision point between two routes
- In README.md
  % * Added a chapter on the path functions, with an example of each
  % * Corrected 19 picture captions that named another function
- In Functions
  % * Added four functions of an earlier student thesis, for forks between
  %   % two routes: fcn_Path_branchingPointOfPaths, fcn_Path_obtainPVIPs,
  %   % fcn_Path_calculateDecisionPoint and fcn_Path_calculatePathOffsets
  % * Fixed fcn_Path_plotPathXYWithVarianceBands and
  %   % fcn_Path_plotTraversalXYWithVarianceBands: the band shrank to a
  %   % point at the start and end of the path
  % * Each section of the test scripts now also runs by itself
- In Documents
  % * Added a summary of the old lane-change code
```

## PathClass_v2026_12_26

```
2026_12_24 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
- In script_demo_Path
  % * Fixed two calls that gave the figure number in place of another
  %   % option: fcn_Path_fillOffsetTraversalsAboutTraversal and
  %   % fcn_Path_cleanPathFromForwardBackwardJogs
- In fcn_Path_addElevationToPath
  % * Fixed wrong heights on sloped reference paths. Points are now
  %   % matched to the reference in XY only
- In fcn_Path_fillPathViaUserInputs
  % * Fixed a missing "end" that stopped the function from running
- In fcn_Path_snapPointToPathViaVectors
  % * Added flag_rounding_type = 4, which was offered but not written
- In README.md
  % * Corrected file names and examples that did not match the code
- Added the LICENSE file (MIT)
- In script_test_fcn_Path_snapPointToPathViaVectors
  % * Added tests for flag_rounding_type = 4
- In script_test_fcn_Path_addElevationToPath
  % * Added tests that check the heights
- In script_test_fcn_Path_fillPathViaUserInputs
  % * Added tests that run without a mouse

2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
- In fcn_Path_snapPointToPathViaVectors
  % * Fixed 3D paths, which gave wrong places and stations
  % * Added the HeightMatching option: 'fromAbove' (default) or 'full3D'
- In fcn_Path_convertXY2St
  % * Fixed 3D points: added the height h, missing from the output
  % * Added the HeightMatching option
- In fcn_Path_convertSt2XY
  % * Fixed 3D points, which stopped with an error
- In fcn_Path_findPathOrthogonalVectors
  % * Fixed 3D paths: the z-component of the vectors is now zero
- Added 3D cases to the test scripts of these four functions
- In fcn_Path_cutPathWithSegment
  % * Fixed an error when the cut goes exactly through a corner
- Moved the repo to the IVSG template, release v1.10
  % * This script: standard settings, installer and demo menu
  % * GPSClass is no longer installed, as nothing here uses it
  % * The examples that were here are now in
  %   % Examples/script_demo_Path_walkthrough.m
  % * Added seven draft demos, in DemoScripts
  % * Added fcn_Path_demoPanels, fcn_Path_demoMenu, fcn_Path_demoIcon

2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
- Checked all functions before the release, and fixed what was found. Full
  % list: Documents/Claude/release_audit.md. Each fix has new test cases.
- In fcn_Path_findAveragePath
  % * closestXs, closestYs and closestDistances were always zero
  % * Weights can be a row; 3D paths work (their XY is averaged)
- In the snapping, yaw and angle functions
  % * Repeated path points, paths that turn straight back, and straight
  %   % paths no longer give NaN or complex values
  % * Yaw on 3D paths no longer includes the slope
- In fcn_Path_cleanPathFromForwardBackwardJogs, fcn_Path_equalizePathLengths,
  % fcn_Path_removePinchPointInPath
  % * Closed loops are kept closed, and paths no longer double back
- In fcn_Path_calculateTransitionCurves
  % * Uses the first crossing along path 1; negative radii work
- In fcn_Path_findSensorHitOnWall
  % * Point sensors use the tolerance
- In fcn_Path_findClosestPointsToPath
  % * Several paths of equal length work; flag_3D = 1 works
- In fcn_Path_fillRandomPathsAboutPath, fcn_Path_fillRandomTraversalsAboutTraversal
  % * No more hooks at the start and end of the random paths
  % * Straight, short and 3D reference paths work
  % * Corrected the header: spatial_smoothness smooths about 4 times more
  %   % than it said
- In fcn_Path_findIntersectionsBetweenPaths, and others
  % * 3D paths work, as the headers say
- In the plotting functions
  % * A figure number of -1 opens no figure
```

## Up to 2026-06-01, oldest first

```

As: script_demo_PathClassLibrary
2022_08_19 S. Brennan, sbrennan@psu.edu
- Added clearing variable data on an example, as it gave errors
- Fixed errors with the station-averaging example

2023_04_22 S. Brennan, sbrennan@psu.edu
- Updated loading conditions
- Improved comments and README.MD

2023_06_05 S. Brennan, sbrennan@psu.edu""
- Cleaned up the workspace codes to use functions, work on MacOS

2023_08_25 to 2-23_09_06 by Sean Brennan, sbrennan@psu.edu
- Added examples of XY to St conversions, and vice versa
- Added tools to calculate the centerline of paths

2024_03_14 by Sean Brennan, sbrennan@psu.edu
- Added the fix to the intersection calculation code to allow
  % intersection options where the path segments are extended, not just 
  % the sensor segment
- Deprecated fcn_Path_snapPointOntoNearestPath, 
  % * replaced it with fcn_Path_snapPointToPathViaVectors
- Fixed some 2D / 3D bugs in addElevation
  % NOTE: this is still not working correctly, but at least not 
  % throwing errors (it is close to correct, but
  %  need assertion and careful testing)
- Fixed many of the scripts that were failing during the automated
  % script testing.

2024_09_26 - Sean Brennan
- Updated function fcn_INTERNAL_clearUtilitiesFromPathAndFolders

2024_05_15 - Aneesh Batchu
- Found a bug in "fcn_Path_findProjectionHitOntoPath". A test case to
  % demonstrate the BUG was written in 
  % "script_test_fcn_Path_findProjectionHitOntoPath"
- Fixed in 2025_06_14 release

2025_06_14 by Sean Brennan, sbrennan@psu.edu
- Fixed small bug in fcn_Path_findProjectionHitOntoPath
- Updated DebugTools_v2024_12_18, then to v2024_06_24 after fixing bug
- Updated script_test_all_functions to latest version incl assertions
- Rewrote fcn_Path_findProjectionHitOntoPath to be fcn_Path_findSensorHitOnWall
- Extensively reworked and tested fcn_Path_findSensorHitOnWall. Found
   and fixed many latent bugs
- Fixed to use the Debug libraray, not Path library, to check inputs on
   all functions
- Added environmental variable methods for debugging.
- Redid path averaging method via orthogonal projection. 
- Removed non-working path averaging methods. 

2025_07_06 by Sean Brennan, sbrennan@psu.edu
- Added weighted averaging option to fcn_Path_findAveragePath
- Added more test cases to script_test_fcn_Path_cleanPathFromForwardBackwardJogs

2025_08_02 by Sean Brennan, sbrennan@psu.edu
- In fcn_Path_calcDiffAnglesBetweenSegments
  % * Minor reordering of code steps to pass out edge lengths
  % * Allows speed up other codes using same values
  % * renamed variables for clarity
  % * updated docstrings
  % * Removed fill of debug_fig_num, as this is in the new header
- In script_test_fcn_Path_calcDiffAnglesBetweenPathSegments
  % * Added edgeLengths to variable testing
  % * Renamed other variables to match inputs
  % * Added a trival but problem test case from real-world data
- In fcn_Path_cleanPathFromForwardBackwardJogs
  % * Found a huge number of bugs from a real world test 
  % * (see bug test added to script)
  % * Added removal of singleton outliers
  % * Fixed errors where paired outliers were not being used correctly
  % * Added more debug plotting
  % * Improved final plot layout to make the outliers more clear
- In script_test_fcn_Path_cleanPathFromForwardBackwardJogs
  * added Bug Test Case 90005
  * BUG - real-world example that was not previously working
- In script_test_fcn_Path_findAveragePath
  % * Removed some of the assertion testing
  % * Some were broken from prior edits
- In script_test_all_functions
  % * Updated library name in output file
  % * Updated docstrings accordingly
  % * Edited start/end values for file numbering, to cover entire range

2025_08_03 by Sean Brennan, sbrennan@psu.edu
- In fcn_Path_cleanPathFromForwardBackwardJogs
  % * Added jog angle threshold as variable input. 
  % * Need this for Bounded AStar library
  % * See bug test 90005
  % * Fixed bug in plotting, where error happens if there's no jogs
- In script_test_fcn_Path_cleanPathFromForwardBackwardJogs
  % * Cleaned up variable names
  % * Added jogAngleThreshold input option
  % * Added Bug Test Case 90005 that shows need for this input
  % * Fixed Bug shown in case 90002, which needed jogAnglethreshold to
  %   % work
(new release)

As: script_demo_Path
2025_11_13 by Sean Brennan, sbrennan@psu.edu
- Renamed this script
  % * from: script_demo_PathClassLibrary
  % * to: script_demo_Path
- set up auto-loading of dependencies using new DebugTools features
- shut off calls to fcn_Path_plotTraversalsYaw (gives warnings)
- Updated script_test_all_functions
- Updated header flags for clearing path, to do fast checking without
  % skipping
- Updated deprecation warnings so that they only show once:
  % * fcn_Path_findIntersectionsBetweenTraversals
  % * fcn_Path_convertPathToTraversalStructure
  % * fcn_Path_fillOffsetTraversalsAboutTraversal
  % * fcn_Path_findOrthogonalTraversalVectorsAtStations
  % * fcn_Path_removePinchPointInTraversal
  % * fcn_Path_snapPointOntoNearestTraversal
  % * fcn_Path_findTraversalStationSegment
  % * fcn_Path_calcSingleTraversalStandardDeviation
  % * fcn_Path_findOrthogonalHitFromTraversalToTraversal
  % * fcn_Path_fillRandomTraversalsAboutTraversal
  % * fcn_Path_convertTraversalXYtoSy
  % * fcn_Path_findAverageTraversalViaOrthoProjection
  % * fcn_Path_findClosestPointsToTraversal
  % * fcn_Path_findTraversalWithMostData
  % * fcn_Path_newTraversalByStationResampling
  % * fcn_Path_findCenterlineVoteFromTraversalToTraversal
- Renamed all global variables to _PATH_ instead of
  cat(2,'_PATH','CLASS_')
- Fixed one instance where _GEOMETRY_ global variable used instead of 
  % _PATH_
- Moved demo script to its own folder
- Removed deprecated functions and scripts for clean-up into subfolder
- Fixed minor errors in testing scripts. All pass currently.
(new release)

2026_04_06 by Xinyu Cao, xfc5113@psu.edu
- In fcn_Path_newPathByStationResampling
  % * Added code to handle 3D data

2026_06_01 by Sean Brennan, sbrennan@psu.edu
- In script_demo_Path
 % * Cleaned up header comments to standard format
 % * Added code to automatically test the repo
 - In script_test_all_functions
 % * Deleted this function as it is now in Debug library
- Moved all deprecated functions into DEPRECATED subfolder
(new release)
```
