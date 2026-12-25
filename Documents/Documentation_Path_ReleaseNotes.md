# Release notes: PathClassLibrary

*The full notes of past releases, moved word for word out of the header of `script_demo_Path.m` on 2026-12-25. The demo keeps the notes of the release in progress. At each release, its notes are cut from the demo and pasted here, newest first.*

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
