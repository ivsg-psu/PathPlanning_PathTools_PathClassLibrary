# PathPlanning_PathTools_PathClassLibrary

This repo supports mathematical operations for paths and trajectories.
<!-- PROJECT LOGO -->
<br>
<p align="center">
  <h2 align="center">
    PathPlanning_PathTools_PathClassLibrary
  </h2>
  <pre align="center">
        <img src=".\Images\TwoRoadsDivergeInForest_small.jpg" alt="main pathtools picture" width="960" height="540">
        <!-- figcaption>Fig.1 - The typical progression of map generation.</figcaption -->
        <font size="-2">Photo by <a href="https://unsplash.com/@madebyjens?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Jens Lelie</a> on <a href="https://unsplash.com/photos/u0vgcIOQG08?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a>
    </font>
  </pre>
</p>

<p align="left">
    This is the Path class library repo for MATLAB and listing of all functions within this class, whose purpose is to abstract very common "path" operations. What's a "path"? Why do we need them? How do we use them? Read more below for some exciting tools!
</p>

<!-- TABLE OF CONTENTS -->
<details open="open">
  <summary><h2 style="display: inline-block">Table of Contents</h2></summary>
  <ol>
    <li>
      <a href="#about-the-project">About the Project</a>
      <ul>
        <li><a href="#before-you-start">Before you start</a></li>
      </ul>
    </li>
    <li>
      <a href="#getting-started">Getting Started</a>
      <ul>
        <li><a href="#installation">Installation</a></li>
      </ul>
    </li>
    <li><a href="#directories">Repo Structure</a>
     <ul>
        <li><a href="#directories">Top-Level Directories</li>
        <li><a href="#dependencies">Dependencies</li>
     </ul>
    <li><a href="#functions">Functions</li>
        <ul>
        <li><a href="#motivation-and-definitions">Motivation and Definitions</li>
          <ul>
            <li><a href="#definition-of-station">Definition of station</li>
            <li><a href="#definition-of-stations">Definition of stations</li>
            <li><a href="#definition-of-path">Definition of path</li>
            <li><a href="#definition-of-paths">Definition of paths</li>
            <li><a href="#definition-of-traversal">Definition of traversal</li>
            <li><a href="#definition-of-traversals">Definition of traversals</li>
          </ul>
        <li><a href="#path-functions">Path Functions (use these in new code)</a></li>
          <ul>
            <li><a href="#fcn_path_calcpathstation">fcn_Path_calcPathStation - finds the station of each point of a path.</a></li>
            <li><a href="#fcn_path_plotpathsxy">fcn_Path_plotPathsXY - plots several paths.</a></li>
            <li><a href="#fcn_path_snappointtopathviavectors">fcn_Path_snapPointToPathViaVectors - finds the closest place on a path to each of many points.</a></li>
            <li><a href="#fcn_path_findnearestpathpoints">fcn_Path_findNearestPathPoints - finds which point of a path is nearest.</a></li>
            <li><a href="#fcn_path_findsensorhitonwall">fcn_Path_findSensorHitOnWall - finds where a sensor beam hits a set of walls.</a></li>
            <li><a href="#fcn_path_findintersectionsbetweenpaths">fcn_Path_findIntersectionsBetweenPaths - finds where two paths cross.</a></li>
            <li><a href="#fcn_path_findpathstationsegment">fcn_Path_findPathStationSegment - returns the part of a path between two stations.</a></li>
            <li><a href="#fcn_path_cutpathwithsegment">fcn_Path_cutPathWithSegment - cuts a path in two where it crosses a line segment.</a></li>
            <li><a href="#fcn_path_removepinchpointinpath">fcn_Path_removePinchPointInPath - removes loops where a path crosses itself.</a></li>
            <li><a href="#fcn_path_newpathbystationresampling">fcn_Path_newPathByStationResampling - makes a new path with points at given stations.</a></li>
            <li><a href="#fcn_path_equalizepathlengths">fcn_Path_equalizePathLengths - makes several paths start and end beside each other.</a></li>
            <li><a href="#fcn_path_findpathorthogonalvectors">fcn_Path_findPathOrthogonalVectors - finds the sideways direction at each segment and point.</a></li>
            <li><a href="#fcn_path_findorthogonalpathvectorsatstations">fcn_Path_findOrthogonalPathVectorsAtStations - finds the sideways direction at any station.</a></li>
            <li><a href="#fcn_path_findorthogonalhitfrompathtopath">fcn_Path_findOrthogonalHitFromPathToPath - looks sideways from one path to another.</a></li>
            <li><a href="#fcn_path_findclosestpointstopath">fcn_Path_findClosestPointsToPath - finds the closest places on several paths to a reference path.</a></li>
            <li><a href="#fcn_path_filloffsetpathsaboutpath">fcn_Path_fillOffsetPathsAboutPath - makes paths at fixed distances beside a path.</a></li>
            <li><a href="#fcn_path_fillrandompathsaboutpath">fcn_Path_fillRandomPathsAboutPath - makes paths that swerve randomly about a path.</a></li>
            <li><a href="#fcn_path_calcsinglepathstandarddeviation">fcn_Path_calcSinglePathStandardDeviation - estimates how much a path varies sideways.</a></li>
            <li><a href="#fcn_path_plotpathxywithupperlowerbands">fcn_Path_plotPathXYWithUpperLowerBands - plots a path with a band between two others.</a></li>
            <li><a href="#fcn_path_plotpathxywithvariancebands">fcn_Path_plotPathXYWithVarianceBands - plots a path with a standard deviation band.</a></li>
            <li><a href="#fcn_path_findpathwithmostdata">fcn_Path_findPathWithMostData - finds which path has the most points.</a></li>
            <li><a href="#fcn_path_findaveragepath">fcn_Path_findAveragePath - finds the average of several paths.</a></li>
            <li><a href="#fcn_path_findcenterlinevotefrompathtopath">fcn_Path_findCenterlineVoteFromPathToPath - finds the points halfway from one path to another.</a></li>
            <li><a href="#fcn_path_calculatetransitioncurves">fcn_Path_calculateTransitionCurves - joins two crossing paths with an arc.</a></li>
            <li><a href="#fcn_path_calculatepathoffsets">fcn_Path_calculatePathOffsets - finds the edges of a band around a path that can change in width.</a></li>
            <li><a href="#fcn_path_branchingpointofpaths">fcn_Path_branchingPointOfPaths - finds where two paths split apart.</a></li>
            <li><a href="#fcn_path_obtainpvips">fcn_Path_obtainPVIPs - finds where the bands around two routes stop overlapping.</a></li>
            <li><a href="#fcn_path_calculatedecisionpoint">fcn_Path_calculateDecisionPoint - estimates where a driver must have decided between two routes.</a></li>
            <li><a href="#fcn_path_convertpera2perb">fcn_Path_convertPerA2PerB - converts a fraction along one vector into a fraction along another.</a></li>
          </ul>
        <li><a href="#basic-getting-started-functions">Basic Getting Started Functions</li>
          <ul>
            <li><a href="#fcn_path_fillsamplepaths">fcn_Path_fillSamplePaths - Fills test data and includes a click-to-draw.</li>
            <li><a href="#fcn_path_calcdiffanglesbetweenpathsegments">fcn_Path_calcDiffAnglesBetweenPathSegments - Calculates the change in angles between path segments.</li>
            <li><a href="#fcn_path_calcyawfrompathsegments">fcn_Path_calcYawFromPathSegments - Calculates yaw angle for each path segment.</li>
            <li><a href="#fcn_path_convertpathtotraversalstructure">fcn_Path_convertPathToTraversalStructure - Converts paths into traversals.</li>
            <li><a href="#fcn_path_plottraversalsxy">fcn_Path_plotTraversalsXY - Plots the XY value of the traversals.</li>
            <li><a href="#fcn_path_plottraversalsyaw">fcn_Path_plotTraversalsYaw - Plots the yaw values of the traversals.</li>
          </ul>
        <li><a href="#basic-path-operations">Basic Path Operations</li>
          <ul>
            <li><a href="#fcn_path_findprojectionhitontopath">fcn_Path_findProjectionHitOntoPath - Finds intersection between a sensor and a path.</li>
            <li><a href="#fcn_path_findintersectionsbetweentraversals">fcn_Path_findIntersectionsBetweenTraversals - Finds where two traversals intersect.</li>
            <li><a href="#fcn_path_snappointontonearestpath">fcn_Path_snapPointOntoNearestPath - snaps a point onto the nearest path segment.</li>
            <li><a href="#fcn_path_snappointontonearesttraversal">fcn_Path_snapPointOntoNearestTraversal - snaps point to nearest traversal.</li>
          </ul>
        <li><a href="#functions-that-trim-paths">Functions That Trim Paths</li>
          <ul>
            <li><a href="#fcn_path_findtraversalstationsegment">fcn_Path_findTraversalStationSegment - crops traversal by given station interval.</li>
            <li><a href="#fcn_path_removepinchpointintraversal">fcn_Path_removePinchPointInTraversal - Eliminates self-crossings in traversals.</li>
          </ul>
        <li><a href="#functions-that-project-paths">Functions That Project Paths</li>
          <ul>
            <li><a href="#fcn_path_findorthogonaltraversalvectorsatstations">fcn_Path_findOrthogonalTraversalVectorsAtStations - calculates orthogonal vectors to a traersal at given stations.</li>
            <li><a href="#fcn_path_findorthogonalhitfromtraversaltotraversal">fcn_Path_findOrthogonalHitFromTraversalToTraversal - finds which traversals are hit at ortho projections from one traversal to another.</li>
            <li><a href="#fcn_path_findorthoscatterfromtraversaltotraversals">fcn_Path_findOrthoScatterFromTraversalToTraversals - finds closest points on many traversals to a given central traversal. </li>
            <li><a href="#fcn_path_filloffsettraversalsabouttraversal">fcn_Path_fillOffsetTraversalsAboutTraversal - fills in an array of traversals about a reference traversal at user-defined offset distances.</li>
            <li><a href="#fcn_path_converttraversalxytosy">fcn_Path_convertTraversalXYtoSy - calculates the SY (e.g ST or "station") coordinates for a given traversal, given a reference traversal and another query traversal.</li>
            <li><a href="#fcn_path_fillrandomtraversalsabouttraversal">fcn_Path_fillRandomTraversalsAboutTraversal - generates random traversals about a given traversal.</li>
          </ul>
        <li><a href="#statistical-analysis-of-paths">Statistical Analysis of Paths</li>
          <ul>
            <li><a href="#fcn_path_plottraversalxywithupperlowerbands">fcn_Path_plotTraversalXYWithUpperLowerBands - plots a central traversal with a band around it defined by an upper and lower traversal. All traversals must have same length.</li>
            <li><a href="#fcn_path_calcsingletraversalstandarddeviation">fcn_Path_calcSingleTraversalStandardDeviation - estimates the standard deviation in the offsets of a single traversal using variance in path angles and average path segment length.</li>
            <li><a href="#fcn_path_plottraversalxywithvariancebands">fcn_Path_plotTraversalXYWithVarianceBands - plots a traversal with standard deviation boundaries around it.</li>
          </ul>
        <li><a href="#path-averaging-methods">Path Averaging Methods</li>
          <ul>
            <li><a href="#fcn_path_findaveragetraversalviastationalignment">fcn_Path_findAverageTraversalViaStationAlignment - estimates an average traversal based on aligning traversals by station.</li>
            <li><a href="#fcn_path_findaveragetraversalviaclosestpoint">fcn_Path_findAverageTraversalViaClosestPoint - estimates an average traversal based on closest point.</li>
            <li><a href="#fcn_path_findaveragetraversalviaorthoprojection">fcn_Path_findAverageTraversalViaOrthoProjection - estimates average traversal using orthogonal projection.</li>
            <li><a href="#fcn_path_findclosestpointstotraversal">fcn_Path_findClosestPointsToTraversal - finds closest points on a set of traversals to reference traversal.</li>
            <li><a href="#fcn_path_findtraversalwithmostdata">fcn_Path_findTraversalWithMostData - finds the traversal in a traversals array with the most data (most elements in X array).</li>
            <li><a href="#fcn_path_newtraversalbystationresampling">fcn_Path_newTraversalByStationResampling - redecimates a traversal at given station points.</li>
            <li><a href="#fcn_path_cleanpathfromforwardbackwardjogs">fcn_Path_cleanPathFromForwardBackwardJogs - removes back/forth jogs from data.</li>
            <li><a href="#fcn_path_findcenterlinevotefromtraversaltotraversal">fcn_Path_findCenterlineVoteFromTraversalToTraversal - finds the center projected from one traversal toward another.</li>
            <li><a href="#fcn_path_findcenterpathbetweentwopaths">fcn_Path_findCenterPathBetweenTwoPaths - Given two paths, finds the path that is geometrically inbetween both.</li>
          </ul>
        <li><a href="#3d-and-elevated-paths">3D and Elevated Paths</li>
          <ul>
            <li><a href="#fcn_path_addelevationtopath">fcn_Path_addElevationToPath - fills in the elevation in a Path's XY data using a reference traversal and interpolation.</li>
          </ul>
        <li><a href="#coordinate-conversions-for-paths">Coordinate Conversions for Paths</li>
        <ul>
            <li><a href="#fcn_path_convertxy2st">fcn_Path_convertXY2St - converts a path in XY coordinates measured relative to a reference path into Station-transverse (St) coordinates.</li>
            <li><a href="#fcn_path_convertst2xy">fcn_Path_convertSt2XY - converts a path in St coordinates measured relative to a reference path into Cartesian XY coordinates.</li>
        </ul>
      </ul>
    </li>
    <li><a href="#usage">Usage</a></li>
     <ul>
     <li><a href="#general-usage">General Usage</li>
     <li><a href="#examples">Examples</li>
     </ul>
    <li><a href="#license">License</a></li>
    <li><a href="#contact">Contact</a></li>
  </ol>
</details>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

<!-- ABOUT THE PROJECT -->
## About The Project

This "path" class library is one of the first and most commonly used libraries developed within the Intelligent Vehicles and Systems Group, as it contains the set of functions for processing directionality operations related to the "paths" that vehicles follow. This includes calculating intersections, offsets, projections, etc. For example: do you want to know the closest point a vehicle travels to an point in space (e.g. path to point)? Use this library. Or: what is the nearest road centerline to the current vehicle location (e.g. point to path)? Use this library. Or, figure out when a vehicle collides with another vehicle (intersection)? Use this library! Or even, what is the average trajectory of many different vehicles going down the road? You guessed it - use this library.

Most of the tools used herein are abstracted from video gaming algorithms, and thus are highly optimized for speed in an algorithm context, e.g. they are parallelizable, support vectorization of inputs, minimize internal looping, and are highly robust to user input errors and fault cases. Where possible, we try to use matrix forms. All codes are in MATLAB to support generalization into other languages (Python, C, C++, etc.) and some students have started this conversion as these codes are FAR faster. However, MATLAB still seems to be the best "scratchpad" to test algorithms against each other (with Python being great also) - and if an algorithm is poorly chosen, a fast programming language will rarely overcome this flaw.

### Before you start

To learn more about "paths" before starting, please watch the excellent YouTube video, "The Continuity of Splines", by Freya Holmer (her videos are amazing, among the best out there). Her introduction to splines can be found at this link: <https://www.youtube.com/watch?v=jvPPXbo87ds&ab_channel=FreyaHolm%C3%A9r>.

Chapter 1 of her video introduces the blending "t" notation of interpolation (used throughout the functions in "Paths"), the "lerp" operation (e.g. linear interpolation), Bezier curve derivations as a function of lerp in quadratic and cubic forms via DeCasteljau's algorithm. It also introduces variants such as the Bernstein form using basis polynomials (which follows Pascal's triangle, see <https://math.stackexchange.com/questions/447718/algorithm-for-bezier-curve-with-eleven-control-points>) and is based on convex combinations. It also shows how to pre-calculate polynomial coefficients for Bezier curves, and the characteristic matrix form of the Bezier curve (which, by the way, is invertable!). It also introduces the problem of local versus global control of a path and why global control is problematic.

Chapter 2 (at 10 minutes in) introduces Bezier splines, definition of u-values and curve indices, the relationships between parameter space, control points, splines, joins and knots, knot values and knot intervals. It also discussed broken tangents, aligned tangents, and mirrored tangents.

Chapter 3 introduces parametric continuity and measures of connectivity including C0 continuity, C1 continuity, etc. and how to obtain these via derivative functions (velocity, acceleration, jerk, snap, crackle, pop). It also shows how the addition of constraints drastically affects the sensitivity of a trajectory to perturbations.

Chapter 4 introduces geometric continuity, the tangent, and normal vectors. It introduces G1 and higher continuity. The issue with G1 seam continuity shows up in curvature calculations for vehicle dynamics. If a path has a G1 discontinuity, then the steering angle has to change instantly (which is not possible) for a vehicle to stay on the road. Namely, the osculating circle must change continuously. It also introduces the calculation of curvature, $\kappa$ as:

$$ \kappa = \frac{
    \begin{vmatrix}
    P^{'}_x & P^{''}_x \\
    \\
    P^{'}_y & P^{''}_y \\
    \end{vmatrix}
    }{||P^{'}||^{3}} $$

where $P^{'}_x$ is the velocity in x, etc. and the determinant is the 2D cross product (wedge product producing a bivector). Note: curvature is increadibly important in vehicle dynamics because it directly relates to steering angle! This chapter also introduces the idea of a curvature comb, e.g. the plot of the curvature normal to the curve itself. Note that all roads are G2 or higher continuous, e.g. all roads are class-A surfaces. Further, roads that are G3 continous will - for non-slip conditions of the tire-road boundary - have smooth steering inputs to stay on the road. Most modern roads are G2 or higher continuous. (Note: this makes a HARD problem of collecting road data, and fitting the G2 or G3 curves to the data!). It also introduces the regularity condition, which shows up in vehicle dynamics as well where the bicycle model representation of vehicle dynamics also requires regularity.

Chapter 5 introduces the problem of splines as a boundary value problem, which is useful for calculating trajectories for vehicle behaviors. It also introduces the Hermite spline as the extension of Bezier spline. Most of the Path library deals with the Linear spline representation, which is also introduced in this chapter. We do not use cardinal splines but they do appear in racing lines. It also introduces the Catmull-Rom spline. It then derives the B-spline representation from constriants on the Catmull-Rom, and wraps up the video there.

Most of the issues discussed in this video sneak into the code in this library (as well as MANY more).

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

<!-- GETTING STARTED -->
## Getting Started

To get a local copy up and running follow these simple steps.

### Installation

1. Make sure to run MATLAB 2021a or higher. Why? The demos and some functions use Name=Value inputs, which were new in that release. The code is tested on MATLAB 2025b; the demo script warns if another release is used.

2. Clone the repo

   ```sh
   git clone https://github.com/ivsg-psu/PathPlanning_PathTools_PathClassLibrary
   ```

3. Run the main code in the root of the folder (script_demo_Path.m), this will download the latest release of the required utilities for this code into a Utilities folder (.\Utilities), and update the MATLAB path to include the Utility locations. An internet connection is needed the first time. On later runs, a newer release replaces the older one, and if the computer is offline, the installed one is used. Note: to force a fresh install, delete the Utilities directory and run the script again.

4. Confirm it works! Run script_demo_Path. If the code works, the script starts without errors, then opens a menu of short demos in its own window. Click a demo (or type its number) to watch it, and use the buttons along its bottom to step back and forward. The longer script Examples/script_demo_Path_walkthrough.m produces numerous example images such as those in this README file.

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

<!-- STRUCTURE OF THE REPO -->
### Directories

The following are the top level directories within the repository:
<ul>
 <li>/Data folder: contains example datasets used by some of the test scripts.</li>
 <li>/DemoScripts folder: contains short demos of the main functions, run from the menu of script_demo_Path.m. Each is explained in a file in /Documents named Documentation_Path_DemoExplanation_(topic).md.</li>
 <li>/Documents folder: contains reference documents used for the creation of the code, the explanations of the demos, and the release notes.</li>
 <li>/Examples folder: contains longer example scripts, including a walk-through of most functions.</li>
 <li>/Functions folder: The majority of the codes are found within functions in this directory. All functions as well as test scripts are provided. Older functions that are being replaced are in its DEPRECATED subfolder.</li>
 <li>/Images folder: images used for this README.md file and for the documents are found in this directory.</li>
 <li>/Installer folder: contains the function that downloads the dependencies. It updates itself.</li>
 <li>/Utilities folder: Dependencies that are utilized but not implemented in this repository are placed in the Utilities directory. These can be single files but are most often folders containing other cloned repositories.</li>
</ul>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

### Dependencies

* [Errata_Tutorials_DebugTools](https://github.com/ivsg-psu/Errata_Tutorials_DebugTools) - The DebugTools repo is used for the initial automated folder setup, and for input checking and general debugging calls within subfunctions. The repo can be found at: <https://github.com/ivsg-psu/Errata_Tutorials_DebugTools>

The dependencies are listed in the file dependencies.json, and are automatically installed by running the root master script (see below).

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

<!-- FUNCTION DEFINITIONS -->
## Functions

Note: the functions with "Traversal" in their name are being replaced by functions that take plain paths, and some of them show a deprecation warning when used. New code should use the path version: see [Path Functions](#path-functions), which has a table of the older functions and their replacements. Two averaging functions described below, fcn_Path_findAverageTraversalViaStationAlignment and fcn_Path_findAverageTraversalViaClosestPoint, are kept for their explanation only: they are no longer in the Functions folder.

### Motivation and Definitions

Many applications require a reference path, but particularly driving. For example, roads are a form of path. The task of driving is to stay on the road, which means that a vehicle's position relative to the path - the offset to the path, travel along the path, angle relative to path, etc. -  are all basically path calculations.

<pre align="center">
  <img src=".\Images\RoadsAreAFormOfPath.png" alt="roads are a form of path picture" width="400" height="300">
  <figcaption>Roads are a type of path.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

Definitions of terms are important so that we do not get confused later. These key definitions are defined in the following sections.

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### Definition of Station

The station of a path is the location on that path as measured by the s-coordinate of that path. Physically, it represents the distance traveled along that path from the path's origin.

For example, mile markers on a road are a station type of measurement; they do not represent distance to a specific point, but rather represent how far along a road someone has traveled relative to some start location and independent of the curvature of the road. In this case, the station is "39 miles". For our work, we nearly always measure station in meters.

<pre align="center">
  <img src=".\Images\DefinitionOfStation.jpg" alt="definition of station" width="400" height="300">
  <figcaption>Mile markers are a type of station measurement.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

The important aspect of the station is that it does NOT depend on Euclidian distance from a location. The station distance is distance ALONG a path, so if a path is curvy, then the station distance from a point can be very large even if the point is relatively close in straight-line distance.In fact, for curvy paths, the Euclidean distance may be rise, fall, and then rise again as vehicles drive "away" from a point!

<pre align="center">
  <img src=".\Images\DefinitionOfStation2_small.jpg" alt="definition of station" width="900" height="300">
  <figcaption>Station coordinates are not Euclidian and so true distances from a point, for example the bottom left of the image above, may increase and then decrease and increase, even while station distance is steadily increasing.</figcaption>
  <font size="-2">Photo by <a href="https://unsplash.com/de/@umityildirim?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Umit Yildirim</a> on <a href="https://unsplash.com/photos/mY8-8Fsn3qw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a>
  </font>
</pre>

There are several key issues when using station coordinates. The first is that, for real-world paths, the station length of a path will change depending on how finely decimated the path is. For very curvy paths, the station distance can tend toward infinity with finer and finer scales of measurement as some paths follow fractacl curves. This is called the "Coastline Paradox"; see, for example, <a href="https://www.youtube.com/watch?v=7dcDuVyzb8Y"> Measuring Coastline - Numberphile </a>. A solution to this is to seek Allan Variance minima in measurements of time or space, a process covered in other repos. The idea of a distance that is not quite distance but not quite area falls into the class of problems called "intermediate asymptotics", "self similarity", and "fractal dimension" and is a difficult challenge.

<pre align="center">
  <img src=".\Images\CoastlineParadox.png" alt="definition of the coastline paradox" width="600" height="800">
  <figcaption>An illustration of the Coastline Paradox</figcaption>
  <font size="-2">Photo from <a href="https://sketchplanations.com/the-coastline-paradox">Sketchplanations.com</a>
  </font>
</pre>

A practical solution, and one used for most vehicle calculations, is to choose a decimation length that is fine enough that the measurements of station distance converge to the desired accuracy, for example 1 meter, 10 cm, or 1 cm depending on the required accuracy. An easy method to approximate the error of a path definition is to take the change in angle of a path segment to another, and multiply by the distance of the path segment. Over the whole path, this can be done as maximum angle times maximum length, or average angle times average length. The statistical function listed below does this calculation.

Even with a well-defined reference path, the length of other paths along the reference path depends very strongly on how much weaving is occurring and where the other paths are relative to curves - this is why, for example, in track and field races, runners are not started at the same starting line if there are races that have curves. The same issue arises when vehicles are driving along a reference path. For example, in comparing similar paths plotted at same station points - in this case every 40 meters - each path's station may be very distant from its neighbors. The following MATLAB code illustrates this issue (Example 2 in the main script). Most of the challenges with vehicle guidance require paths, but unless a clear reference path is used, the station distance on one side of the road or even between adjacent lanes may be very different. This illustrates a need a COMMON station for the road or lane.

```MATLAB
%% Example 2: Show station discrepancies
% Plot station markers
 
fig_num = 2;
 
figure(fig_num);
clf;
hold on;
grid on;
grid minor;
 
Station_step = 40;
 
fcn_Path_plotTraversalsXY(data,fig_num);
xlabel('X [m]');
ylabel('Y [m]');
 
for i_traveral = 1:length(paths)
    traversal_stations = data.traversal{i_traveral}.Station;
    for i_station = Station_step:Station_step:traversal_stations(end)
        index = find(traversal_stations >= i_station,1);
        plot(data.traversal{i_traveral}.X(index),...
            data.traversal{i_traveral}.Y(index),...
            'k.','Markersize',15);
        text(data.traversal{i_traveral}.X(index),...
            data.traversal{i_traveral}.Y(index),...
            sprintf('Station: %.2f',...
            data.traversal{i_traveral}.Station(index)));
    end
end

```

<pre align="center">
  <img src=".\Images\SimilarPathsMayHaveDifferentStationCoordinates.jpg" alt="definition of the coastline paradox" width="800" height="600">
  <figcaption>Similar paths can have different station coordinates</figcaption>
  <font size="-2">Photo from <a href="https://sketchplanations.com/the-coastline-paradox">Sketchplanations.com</a>
  </font>
</pre>

And swerving around a relative path can add significant length. The side-by-side swerving is why marathon runners ALWAYS end up running more than 26.2 miles (which often surprises and annoys first-time runners).

<pre align="center">
  <img src=".\Images\MarathonDistances.png" alt="marathon distances" width="400" height="600">
  <figcaption>Marathon runners often run significantly further than a marathon distance due to side-side swerving.</figcaption>
  <!--font size="-2">Photo from <a href="https://sketchplanations.com/the-coastline-paradox">Sketchplanations.com</a>
  </font -->
</pre>

Another issue with station coordinates is that the distance from a point to a path may be undefined, have multiple definitions, and/or is dependent on the history of the trajectory up to the point. This is illustrated in the figure below where a simple path connects points A, B, and C. The distance of point 1 to this path is unclear, as its position is outside the orthogonal projection of segment AB or segment BC. A solution may be to use projections of both segments, as illustrated with green dotted lines, but this projection can yield poor results if the point is near one projection but very far from another - an issue that can be solved by taking the maximum of the two distances, minimum, average, or weighted average (this issue is discussed in the functions below). Similarly, if a point is within the intersection of the orthogonal doimains of two segments, as is point 2 in the figure. Again, it is unclear how far this point is away from the path - whether to use segment AB or BC to answer this question. Again, this can be solved by taking the maximum of the two distances, minimum, average, or weighted average.

<pre align="center">
  <img src=".\Images\StationCoordinatesAreNotUnique.png" alt="station coordinates are not unique" width="520" height="370">
  <figcaption>Station Coordinates are not unique</figcaption>
  <font size="-2">Diagram created in Powerpoint</a>
  </font>
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### Definition of Stations

In the codes that follow, there is often a need to distinguish between a single station and many stations. Therefore, in this library of codes, we treat station as a 1 x 1 scalar, and stations (plural) as a N x 1 vector. This way, if a function needs multiple stations, it can query the arguments for a vector 'stations' rather than a scalar 'station'.So a stations type variable consists of N `station' variables stacked together.

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### Definition of Path

In the codes that follow, a path is a set of [X Y] points as a N x 2 vector or array. These X Y rows denote the locations we are trying to follow which defines the path. For example:

```Matlab
    paths{1} = [
        8.1797    8.6006
        8.4101   15.8892
        10.0230   25.5102
        10.4839   39.7959];
```

A path type must have at least 2 rows so that a single 'path segment' can be defined. One connection between vertices is called a 'path segment', and a path must have at least ONE segment.

<pre align="center">
  <img src=".\Images\DefinitionOfPathSegment.jpg" alt="path segment" width="900" height="300">
  <figcaption>Definition of a path segment.</figcaption>
  <!--font size="-2">Photo from <a href="https://sketchplanations.com/the-coastline-paradox">Sketchplanations.com</a>
  </font -->
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### Definition of Paths

Some operations require at least 2 segments, and we refer to these variable types as 'paths'. The use of plural is to denote a type of variable that has multiple segments. An example operation that requires multiple segments is when we need to calculate the angles between segments.

We rarely use multiple paths as we have another variable type, traversals, discussed next that more clearly contains paths and properties of paths that are often used.

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### Definition of Traversal

Sometimes we want more information about a path than just XY, so we define something called a 'traversal'. It includes subfields that are routinely used, particularly the Station and Yaw. The codes below convert from Path to Traversals often, so a function exists that will fill in a Traversal given a Path.

```MATLAB
function traversal = fcn_Path_convertPathToTraversalStructure(path,varargin)
% fcn_Path_convertPathToTraversalStructure
% Takes a Path type and creates it to a traversal structure
%
% FORMAT: 
%
%       traversal = fcn_Path_convertPathToTraversalStructure(path,(fig_num))
%
% INPUTS:
%
%      path: an N x 2 vector of [X Y] positions, with N>=2
%
% OUTPUTS:
%
%      traversal: a sttructure containing the following fields
%            - X: an N x 1 vector that is a duplicate of the input X
%            - Y: an N x 1 vector that is a duplicate of the input Y
%            - Z: an N x 1 vector that is a zero array the same length as
%            the input X
%            - Diff: a [N x 2] array that is the change in X and Y
%            (front-padded with [0 0])
%            - Station: the XY distance as an N x 1 vector, representing
%            the distance traveled up to the current point (starting with 0
%            at the first point)
%            - Yaw: the calculated yaw angle (radians) of each path segment
%            (note: there are N-1 segments if there are N points, thus
%            there are N-1 Yaw points)
%            (thus - it is front-padded with NaN)
%
%      (OPTIONAL INPUTS)
%
%      fig_num: a figure number to plot results.

```

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### Definition of Traversals

The last major type commonly used is 'traversals' which are collections of traversal variables within an array, e.g. many paths that are operated upon in code together. An example would be:

```MATLAB
Many_traversals.traversal{1} = some_traversal;
Many_ traversals.traversal{2} = some_other_traversal;

```

So, the variable 'Many_ traversals' is a 'traversals' type and contains an array of different traversals together. This variable allows us to create functions that operate on many traversals at the same time (such as plotting, averaging, variance calculations, etc.)

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

### Path Functions

These functions take plain paths: N x 2 lists of [X Y] points, or N x 3 lists of [X Y Z] points. **Use them in new code.** The sections after this one describe the older "traversal" functions, and explain in more depth the methods that both kinds share.

Every example below can be copied into MATLAB and run by itself, after script_demo_Path has set up the MATLAB path once. In all of these functions:

* Inputs in parentheses are optional. To skip one, give [] in its place.
* The last input is a figure number. If it is given, the result is plotted. If it is left out or [], there is no plot. If it is -1, the function runs in its fastest mode, with no input checks and no plot. (The newest functions take it, and their other optional inputs, by name: FigNum=1.)
* A distance to the left of the direction of travel is positive, and to the right is negative.
* If the paths are [X Y Z], the points that come out are [X Y Z] too. Paths are matched as seen from above, as on a map; Z is the height of the path at that place, and stations are measured along the slope. If one of several paths is only [X Y], so are the points made from them.

The older functions and their replacements:

| Older function | Use instead |
| --- | --- |
| fcn_Path_convertPathToTraversalStructure | not needed: the path functions take paths directly. For station, use fcn_Path_calcPathStation; for yaw, fcn_Path_calcYawFromPathSegments |
| fcn_Path_plotTraversalsXY | fcn_Path_plotPathsXY |
| fcn_Path_plotTraversalsYaw | fcn_Path_plotPathsYaw |
| fcn_Path_snapPointOntoNearestTraversal | fcn_Path_snapPointOntoNearestPath, or fcn_Path_snapPointToPathViaVectors for many points at once |
| fcn_Path_findIntersectionsBetweenTraversals | fcn_Path_findIntersectionsBetweenPaths |
| fcn_Path_findTraversalStationSegment | fcn_Path_findPathStationSegment |
| fcn_Path_removePinchPointInTraversal | fcn_Path_removePinchPointInPath |
| fcn_Path_newTraversalByStationResampling | fcn_Path_newPathByStationResampling |
| fcn_Path_findOrthogonalTraversalVectorsAtStations | fcn_Path_findOrthogonalPathVectorsAtStations |
| fcn_Path_findOrthogonalHitFromTraversalToTraversal | fcn_Path_findOrthogonalHitFromPathToPath |
| fcn_Path_findOrthoScatterFromTraversalToTraversals | fcn_Path_findOrthoScatterFromPathToPaths |
| fcn_Path_findClosestPointsToTraversal | fcn_Path_findClosestPointsToPath |
| fcn_Path_fillOffsetTraversalsAboutTraversal | fcn_Path_fillOffsetPathsAboutPath |
| fcn_Path_fillRandomTraversalsAboutTraversal | fcn_Path_fillRandomPathsAboutPath |
| fcn_Path_convertTraversalXYtoSy | fcn_Path_findOrthoScatterFromPathToPaths |
| fcn_Path_calcSingleTraversalStandardDeviation | fcn_Path_calcSinglePathStandardDeviation |
| fcn_Path_plotTraversalXYWithUpperLowerBands | fcn_Path_plotPathXYWithUpperLowerBands |
| fcn_Path_plotTraversalXYWithVarianceBands | fcn_Path_plotPathXYWithVarianceBands |
| fcn_Path_findTraversalWithMostData | fcn_Path_findPathWithMostData |
| fcn_Path_findAverageTraversalViaOrthoProjection | fcn_Path_findAveragePath |
| fcn_Path_findCenterlineVoteFromTraversalToTraversal | fcn_Path_findCenterlineVoteFromPathToPath |

These path functions have their own sections further below: [fcn_Path_fillSamplePaths](#fcn_path_fillsamplepaths), [fcn_Path_calcDiffAnglesBetweenPathSegments](#fcn_path_calcdiffanglesbetweenpathsegments), [fcn_Path_calcYawFromPathSegments](#fcn_path_calcyawfrompathsegments), [fcn_Path_findProjectionHitOntoPath](#fcn_path_findprojectionhitontopath), [fcn_Path_snapPointOntoNearestPath](#fcn_path_snappointontonearestpath), [fcn_Path_cleanPathFromForwardBackwardJogs](#fcn_path_cleanpathfromforwardbackwardjogs), [fcn_Path_findCenterPathBetweenTwoPaths](#fcn_path_findcenterpathbetweentwopaths), [fcn_Path_addElevationToPath](#fcn_path_addelevationtopath), [fcn_Path_convertXY2St](#fcn_path_convertxy2st), and [fcn_Path_convertSt2XY](#fcn_path_convertst2xy).

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_calcPathStation

Finds the station of each point of a path: the distance traveled along the path to reach it. For 3D paths, the distance includes the slope.

```MATLAB
path = [0 0; 3 4; 3 10];
stations = fcn_Path_calcPathStation(path);
fprintf(1,'%.2f\n', stations);
```

```text
0.00
5.00
11.00
```

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_plotPathsXY

Plots several paths, given as a cell array, in one figure.

```MATLAB
paths = fcn_Path_fillSamplePaths;
fcn_Path_plotPathsXY(paths, 101);
```

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_plotPathsYaw

Plots the yaw (the heading, in degrees) of several paths against their stations. Each segment has one yaw, plotted at the station where the segment starts. A jump shows a sharp corner, or a point out of place.

```MATLAB
paths = fcn_Path_fillSamplePaths;
fcn_Path_plotPathsYaw(paths(1:3), 112);
```

<pre align="center">
  <img src=".\Images\fcn_Path_plotPathsYaw.png" alt="fcn_Path_plotPathsYaw picture" width="500">
  <figcaption>The yaw of three drives of the same route.</figcaption>
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_snapPointToPathViaVectors

Finds the closest place on a path to each of many points at once, with its station and its distance. This is the calculation behind most of the library.

Beside a segment, the distance is a plain number, positive to the left. At a corner, there is no single right answer for which way is "sideways", so the distance has two parts: a real part, along the sideways direction chosen by flag_rounding_type, and an imaginary part, across it.

| flag_rounding_type | Sideways direction at a corner |
| --- | --- |
| 1 (default) | that of the segment before the corner |
| 2 | that of the segment after the corner |
| 3 | the average of the two |
| 4 | turns gradually along the whole path, so points beside a segment usually snap to a slightly different place too |

```MATLAB
path   = [0 0; 10 0; 10 10];
points = [4 2; 12 -1];       % one beside a segment, one outside the corner
flag_rounding_type = 3;
[closestPoints, stations, ~, ~, ~, distancesReal, distancesImaginary] = ...
    fcn_Path_snapPointToPathViaVectors(points, path, flag_rounding_type);
fprintf(1,'Closest: (%.2f, %.2f)  station: %.2f  real: %.2f  imaginary: %.2f\n', ...
    [closestPoints, stations, distancesReal, distancesImaginary]');
```

```text
Closest: (4.00, 0.00)  station: 4.00  real: 2.00  imaginary: 0.00
Closest: (10.00, 0.00)  station: 10.00  real: -2.12  imaginary: -0.71
```

<pre align="center">
  <img src=".\Images\DemoExplanation_snapPoint_lastPanel.png" alt="fcn_Path_snapPointToPathViaVectors picture" width="500">
  <figcaption>The last panel of demo 1, which shows the four choices step by step (see Documents/Documentation_Path_DemoExplanation_snapPoint.md).</figcaption>
</pre>

For 3D paths, the closest place is found as seen from above, on a map. Near bridges, where a path crosses over itself, add HeightMatching='full3D' at the end of the call to use the true 3D distance instead; demo 7 shows the difference. flag_rounding_type = 4 does not work with HeightMatching='full3D'.

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_findNearestPathPoints

Finds which point of the path (not which place between points) is nearest to each query point.

```MATLAB
path         = [0 0; 10 0; 10 10];
query_points = [1 1; 9 8];
fprintf(1,'%d\n', fcn_Path_findNearestPathPoints(query_points, path));
```

```text
1
3
```

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_findSensorHitOnWall

Finds where a sensor beam hits a set of walls. It is similar to [fcn_Path_findProjectionHitOntoPath](#fcn_path_findprojectionhitontopath), but the walls need not be connected to each other. Optional inputs choose between the first hit and all hits, whether the beam or the walls are extended beyond their ends, and how close a near miss may be to count as a hit.

```MATLAB
wall_start = [5 -2; 8 -2];
wall_end   = [5  2; 8  2];
sensor_start = [0 0];
sensor_end   = [10 0];
flag_search_return_type = 1; % all hits, not only the first
[distances, locations, wall_segments] = fcn_Path_findSensorHitOnWall(...
    wall_start, wall_end, sensor_start, sensor_end, flag_search_return_type);
fprintf(1,'Distance: %.2f  at (%.2f, %.2f)  wall %d\n', [distances, locations, wall_segments]');
```

```text
Distance: 5.00  at (5.00, 0.00)  wall 1
Distance: 8.00  at (8.00, 0.00)  wall 2
```

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_findIntersectionsBetweenPaths

Finds all the places where two paths cross, and the station of each crossing along both paths.

```MATLAB
path_1 = [0 0; 10 0; 20 0];
path_2 = [2 -3; 8 5; 14 -3];
[intersections, stations_1, stations_2] = ...
    fcn_Path_findIntersectionsBetweenPaths(path_1, path_2, 102);
fprintf(1,'(%.2f, %.2f)  station in path 1: %.2f  in path 2: %.2f\n', ...
    [intersections, stations_1, stations_2]');
```

```text
(4.25, 0.00)  station in path 1: 4.25  in path 2: 3.75
(11.75, 0.00)  station in path 1: 11.75  in path 2: 16.25
```

<pre align="center">
  <img src=".\Images\fcn_Path_findIntersectionsBetweenPaths.png" alt="fcn_Path_findIntersectionsBetweenPaths picture" width="500">
  <figcaption>The two crossings, with the station of each along both paths.</figcaption>
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_findPathStationSegment

Returns the part of a path between two stations. Whole segments are kept, so the result can start before the first station and end after the second. To cut a path at an exact place, see the next function.

```MATLAB
path = [0 0; 10 0; 20 0; 30 0; 40 0];
[path_trimmed, flag_outside_start, flag_outside_end] = ...
    fcn_Path_findPathStationSegment(path, 12, 25);
fprintf(1,'(%.2f, %.2f)\n', path_trimmed');
```

```text
(10.00, 0.00)
(20.00, 0.00)
(30.00, 0.00)
```

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_cutPathWithSegment

Cuts a path in two exactly where it first crosses a given line segment.

```MATLAB
path = [0 0; 10 0; 10 10];
cutting_segment = [6 -2; 6 2];
[path_before, path_after] = fcn_Path_cutPathWithSegment(path, cutting_segment);
fprintf(1,'Before: (%.2f, %.2f)\n', path_before');
fprintf(1,'After:  (%.2f, %.2f)\n', path_after');
```

```text
Before: (0.00, 0.00)
Before: (6.00, 0.00)
After:  (6.00, 0.00)
After:  (10.00, 0.00)
After:  (10.00, 10.00)
```

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_removePinchPointInPath

Removes the loops where a path crosses itself, such as those that appear when a curved path is moved sideways by more than its radius (demo 5).

```MATLAB
path_with_loop = [0 0; 10 0; 10 5; 5 5; 5 -5];
path_no_loop = fcn_Path_removePinchPointInPath(path_with_loop, 103);
fprintf(1,'(%.2f, %.2f)\n', path_no_loop');
```

```text
(0.00, 0.00)
(5.00, 0.00)
(5.00, -5.00)
```

<pre align="center">
  <img src=".\Images\fcn_Path_removePinchPointInPath.png" alt="fcn_Path_removePinchPointInPath picture" width="500">
  <figcaption>The path with its loop (blue), and without it (orange).</figcaption>
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_newPathByStationResampling

Makes a new path with points at the stations asked for, for example every 5 meters.

```MATLAB
path = [0 0; 10 0; 10 10];
new_stations = (0:5:20)';
fprintf(1,'(%.2f, %.2f)\n', fcn_Path_newPathByStationResampling(path, new_stations)');
```

```text
(0.00, 0.00)
(5.00, 0.00)
(10.00, 0.00)
(10.00, 5.00)
(10.00, 10.00)
```

Stations before the start or after the end are found by extending the path in a straight line. A corner that falls between two of the new stations is cut off.

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_equalizePathLengths

Makes several paths along the same route start and end beside each other, by extending or cutting their ends. fcn_Path_findAveragePath uses it before averaging.

```MATLAB
paths = {[0 0; 10 0; 20 0], [3 1; 10 1; 17 1]};
[equalized_paths, leastExtensionIndex] = fcn_Path_equalizePathLengths(paths);
for ith_path = 1:length(equalized_paths)
    fprintf(1,'Path %d runs from (%.2f, %.2f) to (%.2f, %.2f)\n', ith_path, ...
        equalized_paths{ith_path}(1,:), equalized_paths{ith_path}(end,:));
end
fprintf(1,'Path %d needed the least extension\n', leastExtensionIndex);
```

```text
Path 1 runs from (0.00, 0.00) to (20.00, 0.00)
Path 2 runs from (0.00, 1.00) to (20.00, 1.00)
Path 1 needed the least extension
```

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_findPathOrthogonalVectors

Finds the sideways direction (a vector of length 1, pointing left) at the middle of each segment and at each point of a path. flag_rounding_type sets the direction at the corners, as in [fcn_Path_snapPointToPathViaVectors](#fcn_path_snappointtopathviavectors).

```MATLAB
path = [0 0; 10 0; 10 10];
flag_rounding_type = 3;
[vectors_at_midpoints, vectors_at_joints] = ...
    fcn_Path_findPathOrthogonalVectors(path, flag_rounding_type);
fprintf(1,'Midpoint: (%.2f, %.2f)\n', vectors_at_midpoints');
fprintf(1,'Joint:    (%.2f, %.2f)\n', vectors_at_joints');
```

```text
Midpoint: (0.00, 1.00)
Midpoint: (-1.00, 0.00)
Joint:    (0.00, 1.00)
Joint:    (-0.71, 0.71)
Joint:    (-1.00, 0.00)
```

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_findOrthogonalPathVectorsAtStations

The same sideways vectors at any stations along a path. It returns where each vector starts, on the path, and where it ends, 1 meter to the left.

```MATLAB
path = [0 0; 10 0; 10 10];
stations = [2; 6; 10; 14; 18];
flag_rounding_type = 4;
[vector_starts, vector_ends] = ...
    fcn_Path_findOrthogonalPathVectorsAtStations(stations, path, flag_rounding_type, 104);
```

<pre align="center">
  <img src=".\Images\fcn_Path_findOrthogonalPathVectorsAtStations.png" alt="fcn_Path_findOrthogonalPathVectorsAtStations picture" width="500">
  <figcaption>With flag_rounding_type = 4, the sideways vectors turn gradually along the path.</figcaption>
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_findOrthogonalHitFromPathToPath

Looks sideways from one path, at given stations, to find where a nearby path is and how far away. The distance is NaN where nothing is found within the search radius.

```MATLAB
central_path = [0 0; 20 0];
nearby_path  = [0 2; 10 4; 20 -2];
stations = [5; 10; 20];
flag_rounding_type = 1;
search_radius = 10;
[hit_points, distances] = fcn_Path_findOrthogonalHitFromPathToPath(...
    stations, central_path, nearby_path, flag_rounding_type, search_radius);
fprintf(1,'Station %.0f: hits (%.2f, %.2f), distance %.2f\n', [stations, hit_points, distances]');
```

```text
Station 5: hits (5.00, 3.00), distance 3.00
Station 10: hits (10.00, 4.00), distance 4.00
Station 20: hits (20.00, -2.00), distance -2.00
```

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_findOrthoScatterFromPathToPaths

The same sideways search, from one path to several paths at once. The outputs have one row per station and one column per path.

```MATLAB
reference_path = [0 0; 20 0];
all_paths = {[0 2; 20 4], [0 -3; 20 -1]};
stations = [0; 10; 20];
flag_rounding_type = 1;
search_radius = 10;
[closestXs, closestYs, closestDistances] = fcn_Path_findOrthoScatterFromPathToPaths(...
    stations, reference_path, all_paths, flag_rounding_type, search_radius);
fprintf(1,'Station %2.0f: distances %.2f and %.2f\n', [stations, closestDistances]');
```

```text
Station  0: distances 2.00 and -3.00
Station 10: distances 3.00 and -2.00
Station 20: distances 4.00 and -1.00
```

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_findClosestPointsToPath

For each point of a reference path, finds the closest place on each of several other paths. The function above looks sideways from the reference path; this one snaps onto the other paths, so it always finds a place. The outputs have one row per point of the reference path and one column per path.

```MATLAB
reference_path = [0 0; 10 0; 20 0];
other_paths = {[0 2; 20 2], [0 -3; 20 -1]};
[closestXs, closestYs] = fcn_Path_findClosestPointsToPath(reference_path, other_paths);
fprintf(1,'X: %6.2f %6.2f   Y: %6.2f %6.2f\n', [closestXs, closestYs]');
```

```text
X:   0.00   0.30   Y:   2.00  -2.97
X:  10.00  10.20   Y:   2.00  -1.98
X:  20.00  20.00   Y:   2.00  -1.00
```

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_fillOffsetPathsAboutPath

Makes paths at fixed distances beside a path, such as lane lines beside a road's centerline. For a 3D path, each point keeps the height of the path beside it.

```MATLAB
path = [0 0; 20 0; 35 10; 35 30];
offsets = [3; -3];
flag_rounding_type = 3;
offset_paths = fcn_Path_fillOffsetPathsAboutPath(path, offsets, flag_rounding_type, 105);
```

On the inside of a tight curve, offset paths can loop over themselves. fcn_Path_removePinchPointInPath takes the loops out.

<pre align="center">
  <img src=".\Images\fcn_Path_fillOffsetPathsAboutPath.png" alt="fcn_Path_fillOffsetPathsAboutPath picture" width="500">
  <figcaption>A path (blue) and paths 3 meters to its left and right.</figcaption>
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_fillRandomPathsAboutPath

Makes paths that swerve randomly about a reference path, for example to test an averaging method. The user can set how far they swerve (the standard deviation), how many paths and points to make, and how smooth the swerving is.

```MATLAB
rng(1); % makes the same "random" paths each time
reference_path = [(0:2:300)', 20*sin((0:2:300)'/50)];
std_deviation = 2;                 % meters
num_paths     = 5;
num_points    = [];                % same as the reference path
flag_generate_random_stations = 0; % use the reference path's own stations
spatial_smoothness = 10;           % meters; swerves shorter than about 4 times this are rare
random_paths = fcn_Path_fillRandomPathsAboutPath(reference_path, std_deviation, ...
    num_paths, num_points, flag_generate_random_stations, spatial_smoothness, 106);
```

<pre align="center">
  <img src=".\Images\fcn_Path_fillRandomPathsAboutPath.png" alt="fcn_Path_fillRandomPathsAboutPath picture" width="500">
  <figcaption>Five random paths about a reference path (blue).</figcaption>
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_spatialLowPassFilter

Smooths numbers that are sampled along a path, such as sideways offsets, by removing the short waves. Waves shorter than about 4 times the smoothing distance fade. fcn_Path_fillRandomPathsAboutPath uses it to make its paths swerve smoothly. It needs MATLAB's Signal Processing Toolbox.

```MATLAB
distances = (0:200)';                         % one sample per meter
long_wave  = sin(2*pi*distances/100);         % 100 meters long: this one stays
short_wave = 0.3*sin(2*pi*distances/5);       % 5 meters long: this one goes
offsets = long_wave + short_wave;
smoothing_distance = 5;                       % meters
smoothed = fcn_Path_spatialLowPassFilter(offsets, smoothing_distance, SamplesPerMeter=1, FigNum=113);
fprintf(1,'Before: up to %.2f m from the long wave\n', max(abs(offsets - long_wave)));
fprintf(1,'After:  up to %.2f m from it\n', max(abs(smoothed - long_wave)));
```

```text
Before: up to 0.29 m from the long wave
After:  up to 0.02 m from it
```

<pre align="center">
  <img src=".\Images\fcn_Path_spatialLowPassFilter.png" alt="fcn_Path_spatialLowPassFilter picture" width="500">
  <figcaption>Offsets with short waves (gray), and after smoothing.</figcaption>
</pre>

It can also smooth a path itself, if SamplesPerMeter is left out. The ends of a path that bends then move somewhat; the header of the function says how much.

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_calcSinglePathStandardDeviation

Estimates how much a path varies sideways from one segment to the next, in meters: the standard deviation of its changes in angle, times its average segment length. It becomes smaller when the same curve has more, shorter segments, so it shows how coarsely a curving path is sampled. It is zero for a straight path, and also for an evenly spaced arc of a circle, since the angle then changes by the same amount at every point.

```MATLAB
X_coarse = (0:20:200)';
X_fine   = (0:2:200)';
path_coarse = [X_coarse, 10*sin(X_coarse/20)];
path_fine   = [X_fine,   10*sin(X_fine/20)];
fprintf(1,'A point every 20 m: %.2f m\n', fcn_Path_calcSinglePathStandardDeviation(path_coarse));
fprintf(1,'A point every 2 m:  %.2f m\n', fcn_Path_calcSinglePathStandardDeviation(path_fine));
```

```text
A point every 20 m: 6.76 m
A point every 2 m:  0.07 m
```

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_plotPathXYWithUpperLowerBands

Plots a path with a band between two other paths. All three must have the same number of points.

```MATLAB
middle_path = [0 0; 20 0; 35 10; 35 30];
sides = fcn_Path_fillOffsetPathsAboutPath(middle_path, [3; -3], 3);
fcn_Path_plotPathXYWithUpperLowerBands(middle_path, sides{1}, sides{2}, 107);
```

<pre align="center">
  <img src=".\Images\fcn_Path_plotPathXYWithUpperLowerBands.png" alt="fcn_Path_plotPathXYWithUpperLowerBands picture" width="500">
  <figcaption>A path with a band from 3 meters to its left to 3 meters to its right.</figcaption>
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_plotPathXYWithVarianceBands

Plots a path with a band around it that shows a standard deviation. If none is given, it uses the one from fcn_Path_calcSinglePathStandardDeviation.

```MATLAB
path = [0 0; 20 0; 35 10; 35 30];
std_deviation = 1; % meters
fcn_Path_plotPathXYWithVarianceBands(path, std_deviation, 108);
```

<pre align="center">
  <img src=".\Images\fcn_Path_plotPathXYWithVarianceBands.png" alt="fcn_Path_plotPathXYWithVarianceBands picture" width="500">
  <figcaption>A path with a band of 1 meter to each side.</figcaption>
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_findPathWithMostData

Finds which of several paths has the most points, which is often a good one to start an average from.

```MATLAB
paths = {[0 0; 1 0], [0 0; 1 0; 2 0], [0 0; 2 0]};
fprintf(1,'Path %d has the most points\n', fcn_Path_findPathWithMostData(paths));
```

```text
Path 2 has the most points
```

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_findAveragePath

Finds the average of several paths along the same route, for example several drives along one road. It works best if the paths start and end near each other. The average is found as seen from above. If all paths are 3D, its heights are the average of theirs at the same place.

It can also return where each path is beside each point of the average, and how far away, looking up to 10 meters to each side. Where no path is found, the values are NaN.

```MATLAB
drives = fcn_Path_fillSamplePaths;
drives = drives(1:3);
stationInterval = 1; % meters between the points of the average
[path_average, closestXs, closestYs, closestDistances] = ...
    fcn_Path_findAveragePath(drives, stationInterval);
fprintf(1,'The average has %d points\n', size(path_average,1));
fprintf(1,'At its middle, the drives are at %.2f, %.2f and %.2f m from it\n', ...
    closestDistances(round(end/2),:));
```

```text
The average has 331 points
At its middle, the drives are at -0.41, -0.10 and 0.63 m from it
```

<pre align="center">
  <img src=".\Images\DemoExplanation_averagePath_lastPanel.png" alt="fcn_Path_findAveragePath picture" width="500">
  <figcaption>Three drives of the same route and their average, from demo 6.</figcaption>
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_findCenterlineVoteFromPathToPath

Looks sideways from one path to another, and returns the points halfway between them. [fcn_Path_findCenterPathBetweenTwoPaths](#fcn_path_findcenterpathbetweentwopaths) calls it in both directions to find one centerline.

```MATLAB
from_path = [0 0; 10 0; 20 0];
to_path   = [0 4; 20 6];
centerline_points = fcn_Path_findCenterlineVoteFromPathToPath(from_path, to_path);
fprintf(1,'(%.2f, %.2f)\n', centerline_points');
```

```text
(0.00, 2.00)
(10.00, 2.50)
(20.00, 3.00)
```

The default search radius is 10 meters; a wider road needs a larger one.

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_calculateTransitionCurves

Joins two paths that cross with an arc of a given radius, such as a turn from one road onto another. The arc leaves the first path and joins the second in their directions of travel.

```MATLAB
path_1 = [0 0; 40 0];
path_2 = [30 -20; 30 30];
radius_of_curve = 10;
[transition_curve, start_point, end_point] = ...
    fcn_Path_calculateTransitionCurves(path_1, path_2, radius_of_curve, [], [], [], [], 109);
fprintf(1,'The arc runs from (%.2f, %.2f) to (%.2f, %.2f)\n', start_point, end_point);
```

```text
The arc runs from (20.00, 0.00) to (30.00, 10.00)
```

<pre align="center">
  <img src=".\Images\fcn_Path_calculateTransitionCurves.png" alt="fcn_Path_calculateTransitionCurves picture" width="500">
  <figcaption>The arc (red) leaves the first path (green) and joins the second (blue).</figcaption>
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_calculatePathOffsets

The next four functions come from an earlier student thesis on where drivers decide between two routes, and keep their names from it. Their optional inputs are given by name, such as FigNum=1.

This one finds the left and right edges of the band around a path, a given number of standard deviations to each side. The standard deviation can be different at each point. (For the same distance everywhere, use [fcn_Path_fillOffsetPathsAboutPath](#fcn_path_filloffsetpathsaboutpath).)

```MATLAB
path  = [0 0; 10 0; 20 0];
sigma = [1; 2; 3]; % standard deviation at each point, meters
[path_left, path_right] = fcn_Path_calculatePathOffsets(path, sigma, SigmaMultiple=2);
fprintf(1,'Left: (%.2f, %.2f)  right: (%.2f, %.2f)\n', [path_left, path_right]');
```

```text
Left: (0.00, 2.00)  right: (0.00, -2.00)
Left: (10.00, 4.00)  right: (10.00, -4.00)
Left: (20.00, 6.00)  right: (20.00, -6.00)
```

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_branchingPointOfPaths

Finds where two paths that run together split apart: where the gap between them grows past a limit (1.5 meters unless GapLimit is given), and the paths then really separate. There can be several such places.

```MATLAB
X = (0:200)';
path_1 = [X, 0*X];                    % goes straight on
path_2 = [X, max(X-100,0).^2/400];    % leaves it to the left, after X = 100
[branching_points, stations_1] = fcn_Path_branchingPointOfPaths(path_1, path_2);
fprintf(1,'The paths split at (%.2f, %.2f), station %.2f of path 1\n', branching_points, stations_1);
```

```text
The paths split at (124.49, 0.74), station 124.58 of path 1
```

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_obtainPVIPs

Finds the Path Variance Intersection Points (PVIPs) of two routes that split apart. Each route is the average of many drives, with a band around it that shows how much the drives vary. A PVIP is where the two bands stop overlapping. Wider bands stop overlapping later, so there is one PVIP for each width: 0.5, 1, ... 5 standard deviations.

```MATLAB
X = (0:200)';
path_1 = [X, 0*X];
path_2 = [X, max(X-100,0).^2/400];
sigma_1 = 0.5; % the drives' standard deviation about each route, meters
sigma_2 = 0.5;
[PVIPs, ~, sigma_multiples] = fcn_Path_obtainPVIPs(path_1, sigma_1, path_2, sigma_2, FigNum=110);
fprintf(1,'%.1f standard deviations: (%.2f, %.2f)\n', [sigma_multiples([1 2 end]), PVIPs([1 2 end],:)]');
```

```text
0.5 standard deviations: (114.15, 0.25)
1.0 standard deviations: (120.02, 0.50)
5.0 standard deviations: (144.99, 2.50)
```

<pre align="center">
  <img src=".\Images\fcn_Path_obtainPVIPs.png" alt="fcn_Path_obtainPVIPs picture" width="500">
  <figcaption>The edges of the bands (thin lines), and where they cross: the PVIPs.</figcaption>
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_calculateDecisionPoint

Estimates where a driver must have decided between two routes that split apart. It fits a line to how the PVIPs move as the bands get wider, and follows it back to bands of no width. The result is usually after the first small difference between the routes, and before they are visibly apart. It depends on how much the drives vary, so sigma_1 and sigma_2 should come from real drives. Demo 8 shows the method step by step.

```MATLAB
X = (0:200)';
path_1 = [X, 0*X];
path_2 = [X, max(X-100,0).^2/400];
sigma_1 = 0.5;
sigma_2 = 0.5;
[decision_points, meters_per_sigma, branching_points] = ...
    fcn_Path_calculateDecisionPoint(path_1, sigma_1, path_2, sigma_2, FigNum=111);
fprintf(1,'Decision point:  (%.2f, %.2f)\n', decision_points);
fprintf(1,'Branching point: (%.2f, %.2f)\n', branching_points);
```

```text
Decision point:  (113.73, 0.00)
Branching point: (124.49, 0.74)
```

<pre align="center">
  <img src=".\Images\fcn_Path_calculateDecisionPoint.png" alt="fcn_Path_calculateDecisionPoint picture" width="500">
  <figcaption>The decision point (star) is found from the PVIPs. The circle shows how far the PVIPs move for each standard deviation.</figcaption>
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_convertPerA2PerB

Converts a place along one vector into the same place along another vector on the same line, both as fractions of the vector's length. The two vectors must be parallel. It is a helper for fcn_Path_findSensorHitOnWall, for a beam that runs along a wall.

```MATLAB
start_A  = [0 0];
vector_A = [10 0]; % from X = 0 to X = 10
start_B  = [2 0];
vector_B = [4 0];  % from X = 2 to X = 6
A_value  = 0.5;    % halfway along A, at X = 5
fprintf(1,'%.2f\n', fcn_Path_convertPerA2PerB(start_A, start_B, vector_A, vector_B, A_value));
```

```text
0.75
```

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### Functions that play the demos

fcn_Path_demoPanels, fcn_Path_demoMenu and fcn_Path_demoIcon show the demos and their menu. They are copied from the IVSG template and do no path calculations.

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

### Basic Getting Started Functions

***

#### fcn_Path_fillSamplePaths

The function fcn_Path_fillSamplePaths fills test data and includes a click-to-draw. The codes often require testing and creating paths, and this function is for dummy 'starter' paths to create sample test cases. It fills in (currently) four different paths in an array - three along the same route, shown below, and a much smaller fourth one - which is easily converted into a 'traversals' type.

Note: a click-to-draw functionality also exists by setting a flag within the function itself. This allows interactive creation of paths in this function! An example call:

```MATLAB
% Fill in some dummy data
paths = fcn_Path_fillSamplePaths;
```

<pre align="center">
  <img src=".\Images\fcn_Path_fillSamplePaths.jpg" alt="fcn_Path_fillSamplePaths picture" width="400" height="300">
  <figcaption>The function fcn_Path_fillSamplePaths creates test data sets for exercising PathClass functions.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

Why do we use this example shown above? It has some challenging features that often break codes:

1. Each traversal has a VERY different number of points and station distances
2. The traversals cross each other repeatedly
3. They have different start/stop XY locations
4. Each traversal loops back on itself, which breaks Euclidean distance-based queries

Note that this code has, within it, the function, fcn_Path_fillPathViaUserInputs. This allows the user to click in a figure to define test paths. This is a function for the user to click on the figure to generate XY path. Points are collected and plotted until the user double clicks.

<pre align="center">
  <img src=".\Images\fcn_Path_fillPathViaUserInputs.jpg" alt="fcn_Path_fillPathViaUserInputs picture" width="400" height="300">
  <figcaption>The function fcn_Path_fillPathViaUserInputs allows users to click into a figure to define test paths.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_calcDiffAnglesBetweenPathSegments

The function fcn_Path_calcDiffAnglesBetweenPathSegments calculates the change in angles between path segments. Specifically, it alculates the change in angles between path segments. It uses dot products and cross products to find the relative change in a path's angle. This avoids the use of arctan which does not work when segments are pointing toward -180 degrees.

```MATLAB
% Pick first path as reference_traversal structure
paths_array = fcn_Path_fillSamplePaths;
paths_to_check = paths_array{1};
fig_num = 11111; 
diff_angles = fcn_Path_calcDiffAnglesBetweenPathSegments(paths_to_check,fig_num);

```

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_calcYawFromPathSegments

The function fcn_Path_calcYawFromPathSegments calculates yaw angle for each path segment. It does this by summing yaw changes to find the yaw angle along a path. An example call:

```MATLAB
%% Show how to calculate the yaw angles along a path, fcn_Path_calcYawFromPathSegments
 
% Basic call with one path
fig_num = 22222;
yaw_angles = fcn_Path_calcYawFromPathSegments(path_to_check,fig_num); %#ok<*NASGU>

```

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_convertPathToTraversalStructure

The function fcn_Path_convertPathToTraversalStructure converts paths into traversals. The traversal structure type is created because the row length of each traversal is different, and so we cannot save corresponding groups of paths as arrays (not easily, at least). So, we use structure types to save traversals to allow different lengths. Specificall, a traversal is a cell array of structures. For example, to plot many paths against each other, many paths are converted into a traversals type:

```MATLAB
% script_test_fcn_Path_plotTraversalsXY.m
% Tests fcn_Path_plotTraversalsXY
close all
clc
 
 
% Fill in some dummy data
paths = fcn_Path_fillSamplePaths;
 
 
% Convert paths into traversals
for i_traveral = 1:length(paths)
    traversal = fcn_Path_convertPathToTraversalStructure(paths{i_traveral});
    data.traversal{i_traveral} = traversal;
end
 
 
%% Call the plot command to show how it works. 
figure(11);
fcn_Path_plotTraversalsXY(data);

```

<pre align="center">
  <img src=".\Images\convertPathToTraversalStructure.jpg" alt="convertPathToTraversalStructure picture" width="400" height="300">
  <figcaption>The function convertPathToTraversalStructure creates a traversal structure type given a path input.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_plotTraversalsXY

The function fcn_Path_plotTraversalsXY plots the XY value of a traversals type. An example usage of the function is shown in the function above.

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_plotTraversalsYaw

The function fcn_Path_plotTraversalsYaw plots the yaw values of the traversals, as we often want to plot the yaw within traversal arrays.

```MATLAB
% script_test_fcn_Path_plotTraversalsYaw.m
% tests fcn_Path_plotTraversalsYaw
 
clc
close all
 
% Fill in some dummy data
paths = fcn_Path_fillSamplePaths;
 
 
% Convert paths into traversals
for i_traveral = 1:length(paths)
    traversal = fcn_Path_convertPathToTraversalStructure(paths{i_traveral});
    data.traversal{i_traveral} = traversal;
end
 
 
%% Call the plot command to show how it works. First, put it into our figure
% to show that it will auto-label the axes and create a new figure (NOT
% figure 11 here) to plot the data.
figure(11);
fcn_Path_plotTraversalsYaw(data);
 
 
%% Next, specify the figure number to show that it will NOT auto-label the
% axes if figure is already given and it puts the plots into this figure.
fig_num = 12;
fcn_Path_plotTraversalsYaw(data,fig_num);

```

<pre align="center">
  <img src=".\Images\fcn_Path_plotTraversalsYaw.jpg" alt="fcn_Path_plotTraversalsYaw picture" width="400" height="300">
  <figcaption>The function fcn_Path_plotTraversalsYaw plots the yaw angle of a traversals type.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

### Basic Path Operations

#### fcn_Path_findProjectionHitOntoPath

The function fcn_Path_findProjectionHitOntoPath finds the intersection between a sensor vector and a path. This is the most basic path operation in this library: finding the intersection of a path segment rooted at point p and extending to p+r, with a sensor (or path segment) rooted at q and extending to p+s. Diagramatically, it is shown as:

<pre align="center">
  <img src=".\Images\fcn_Path_findProjectionHitOntoPath_1.jpg" alt="intersection of 2 segments picture" width="200" height="200">
  <figcaption>The function fcn_Path_findProjectionHitOntoPath conducts the most basic and important analysis in this library: finding the intersection of two segments with each other.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

This function is quite flexible, and includes many optional inputs and useful outputs:

```Matlab
function [distance,location,path_segment] = fcn_Path_findProjectionHitOntoPath(path,sensor_vector_start,sensor_vector_end,varargin)   
% fcn_Path_findProjectionHitOntoPath calculates hits between a sensor
% projection and a path, returning the distance and location of the hit.
%
% FORMAT: 
%
%      [distance,location,path_segment] = ...
%         fcn_Path_findProjectionHitOntoPath(path,...
%         sensor_vector_start,sensor_vector_end,...
%         (flag_search_type),(fig_num))  
%
% INPUTS:
%
%      path: an N x 2 vector containing the X,Y points of the path to be
%      checked for intersections
%
%      sensor_vector_start: a 1 x 2 vector containing the X,Y points of the
%      sensor's start location
%
%      sensor_vector_end: a 1 x 2 vector containing the X,Y points of the
%      sensor's end location
%
%      (OPTIONAL INPUTS)
%      flag_search_type: an integer specifying the type of search.
%
%            0: return distance and location of first intersection only if
%            the given sensor_vector overlaps the path (this is the
%            default)
%
%            1: return distane and location of first intersection if any
%            projection of the sensor vector, in any direction, hits the
%            path (in other words, if there is any intersection). Note that
%            distance returned will be negative if the nearest intersection
%            is in the opposite direction of the given sensor vector.
%
%            2: returns distances and locations as M x 1 and M x 2 vectors
%            respectively, where the M rows represent ALL the detected
%            intersections. In cases where the sensor vector completely
%            overlaps a path segment, the start and end of overlap are
%            given.
%
%      fig_num: a figure number to plot results. Turns debugging on.
%
% OUTPUTS:
%
%      distance: a 1 x 1 scalar representing the distance to the closest
%      intersection of the sensor with the path
%
%      location: a 1 x 2 vector of the X,Y location of intersection point
%
%      path_segment: the segment number of the path that was hit (1 is the
%      first segment, 2 is the second, etc)
```

Details on the derivation of this code can be found at: <a href="https://stackoverflow.com/questions/563198/how-do-you-detect-where-two-line-segments-intersect">Stakoverflow: How do you detect where two line segments intersect?</a>. That discussion explains, in detail, many of the cases as well as provides the C-code implementation of line intersection checks in a manner that avoids division, and thus is very (very) fast. The details are important and so are repeated here.

First, the 2-d cross product is needed. While MATLAB includes a cross function, it is built for 3D implementation and thus requires extra steps. It is faster to define our own function that generates the 2-dimensional vector cross product $v \times w$ to be $v_x\cdot w_y - v_y \cdot w_x$. Note that the function is vectorized assuming column vectors. Suppose the path segment runs from $p$ to $p + r$ and the sensor starts from $q$ and extends to $q +s$. Then any point on the first line is representable as $p+ t\cdot r$ (for a scalar parameter $t$) and any point on the second line as $q + u\cdot s$ (for a scalar parameter $u$).

```Matlab
%% Calculate cross products
function result = crossProduct(v,w)
result = v(:,1).*w(:,2)-v(:,2).*w(:,1);
end
```

The solution method used is to consider fractions of the path and of the sensor vectors. Specifically, the two line segments can be represented as vectors, which intersect if we can find $t$ and $u$ such that:

$p + t\cdot r = q + u\cdot s$

Pictorally, this looks like:

<pre align="center">
  <img src=".\Images\TwoSegmentsIntersect.jpg" alt="intersection of 2 segments picture 2" width="200" height="200">
  <figcaption>The intersection of 2 segments creates a vector equivalence at point of intersection</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

To solve, cross both sides with $s$, getting

$\left( p + t\cdot r \right) \times s = \left( q + u\cdot s \right) \times s$

And since  $s \times s = 0$ , this means:

$t \cdot \left( r \times s \right) = \left( q  - p \right) \times s$

And therefore, solving for $t$:

$\Large t = \Large \frac{\left( q  - p \right) \times s}{r \times s}$

We can solve for $u$ similarly:

$\left( p + t\cdot r \right) \times r = \left( q + u\cdot s \right) \times r$

And since  $r \times r = 0$ , this means:

$u \cdot \left( s \times r \right) = \left( p  - q \right) \times r$

And therefore, solving for $u$:

$\Large u = \Large \frac{\left( p  - q \right) \times r}{s \times r}$

Note that the calculation of u can reuse the $r \times s$ calculation from the $t$ equation, noting that $s \times r = - r \times s$. The result:

$\Large u = \Large \frac{\left( q  - p \right) \times r}{r \times s}$

There are several cases to consider, and following the notation on Stackoverflow:

1. If $r \times s = 0$ and $(q - p) \times r = 0$, then the two lines are collinear (more on this case shortly).
2. If $r \times s = 0$ and $(q - p) \times r \neq  0$, then the two lines are parallel and non-intersecting.
3. If $r \times s \neq 0$ and $0 \leq t \leq 1$ and $0 \leq u \leq 1$, the two line segments meet at the point $p + t r = q + u s$.
4. Otherwise, the two line segments are not parallel but do not intersect.

As noted therein: this method is the 2-dimensional specialization of the 3D line intersection algorithm from the article "Intersection of two lines in three-space" by Ronald Goldman, published in Graphics Gems, page 304. In three dimensions, the usual case is that the lines are skew (neither parallel nor intersecting) in which case the method gives the points of closest approach of the two lines.

Looking at the parallel case in more detail: $r \times s = 0$, we can check if they are colinear or disjoint. This is done by checking the amount of overlap. Specifically, we express the endpoints of the second segment ($q$ and $q +s$) in terms of the equation of the first line segment $(p + tr)$:

$t_0 = (q -p) \cdot r / (r \cdot r)$

$t_1 = (q + s - p) \cdot r / (r \cdot r) = t_0 + s\cdot r/ (r \cdot r)$

If the interval between $t_0$ and $t_1$ intersects in the interval [0, 1], then the line segments are collinear and overlapping (Case 1); otherwise, they are collinear and disjoint (Case 2). Note, as mentioned in that article, that if $s$ and $r$ point in opposite directions, then $s \cdot r < 0$ and so the interval to be checked is $[t_1, t_0]$ rather than $[t_0, t_1]$.

In programming the algorithm, one must be careful of intersections at the end-points of the path, as shown below.

<pre align="center">
  <img src=".\Images\IntersectionsAtEndOfSegments.jpg" alt="Intersections misisng End Of Segments" width="400" height="300">
  <figcaption>Intersections at the end of segments can create conditions where no intersections are detected, if not handled carefully</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

If intersections occur at the end-points of a path segment, then results can be ambiguous because $t = 0$ or $t = 1$.  In these cases, can have weird situations if we omit this, e.g. the following:

$((0 < t).*(1 > t).*(0<u).*(1>u))$

The result of this condition is that NO intersection would be detected!

If we correct the t-range to allow equality, then the intersection is found.

$ ((0 \leq t).*(1 \geq t).*(0<u).*(1>u))$

<pre align="center">
  <img src=".\Images\IntersectionsAtEndOfSegmentsGood.jpg" alt="Intersections At End Of Segments" width="400" height="300">
  <figcaption>Fixing the t range check fixes errors of intersections on the path.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

However, this form with the $u$ range not including 0 or 1 can miss paths that barely hit the sensor at start or end. For example:

<pre align="center">
  <img src=".\Images\IntersectionsMissingOriginOrEndpoints.jpg" alt="Intersections At End Of Segments" width="800" height="300">
  <figcaption>Intersections at the end or start of the sensor can have no intersections detected, if not handled carefully</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

This can be fixed by correcting the inequality:

$ ((0 \leq t).*(1 \geq t).*(0 \leq u).*(1 \geq u))$

<pre align="center">
  <img src=".\Images\IntersectionsHittingOriginOrEndpoints.jpg" alt="Intersections At End Of Segments" width="800" height="300">
  <figcaption>Intersections at the end or start of the sensor can have no intersections detected, if not handled carefully</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

With this correct formulation, we can present several simple examples (See: script_test_fcn_Path_findProjectionHitOntoPath.m):

Example 1: A simple intersection

```Matlab
%% Simple test 1 - a simple intersection
fprintf(1,'Simple intersection result: \n');
path = [0 10; 10 10];
sensor_vector_start = [2 1];
sensor_vector_end   = [5 15];
fig_debugging = 2343;
flag_search_type = 0;
[distance,location] = ...
    fcn_Path_findProjectionHitOntoPath(...
    path,sensor_vector_start,sensor_vector_end,...
    flag_search_type,fig_debugging);
print_results(distance,location);
```

<pre align="center">
  <img src=".\Images\fcn_Path_findProjectionHitOntoPath_Ex1.jpg" alt="Example 1: A simple intersection" width="400" height="300">
  <figcaption>Example 1: A simple intersection</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

Example 2: not intersecting

```Matlab
%% Simple test 2 - no intersections
fprintf(1,'No intersection result: \n');
path = [-4 10; 2 10];
sensor_vector_start = [0 0];
sensor_vector_end   = [5 12];
fig_debugging = 2343;
flag_search_type = 0;
[distance,location] = ...
    fcn_Path_findProjectionHitOntoPath(...
    path,sensor_vector_start,sensor_vector_end,...
    flag_search_type,fig_debugging);
print_results(distance,location);
```

<pre align="center">
  <img src=".\Images\fcn_Path_findProjectionHitOntoPath_Ex2.jpg" alt="Example 2: no intersection" width="400" height="300">
  <figcaption>Example 2: No intersection</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

Example 3: multiple line segments, only the first detection is recorded

```Matlab
%% Simple test 3 - multiple intersections
fprintf(1,'Multiple intersections result: \n');
path = [0 10; 10 10; 0 6; 10 6; 0 2];
sensor_vector_start = [0 0];
sensor_vector_end   = [5 12];
fig_debugging = 2343;
flag_search_type = 0;
[distance,location] = fcn_Path_findProjectionHitOntoPath(...
    path,sensor_vector_start,sensor_vector_end,...
    flag_search_type,fig_debugging);
print_results(distance,location);

```

<pre align="center">
  <img src=".\Images\fcn_Path_findProjectionHitOntoPath_Ex3.jpg" alt="Example 3: multiple line segments" width="400" height="300">
  <figcaption>Example 3: Multiple line segments</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

In some applications, the length of the sensor vector is irrelevant. One simply wants to know any location, in any direction, where the first intersection would occur. The flag_search_type variable can be set to 1 (instead of 0, default) to specify that any intersection will work. Here is an example with a sensor vector of length 2. If an unlimited search is used (e.g. with a flag of 1), a hit is detected with either positive or negative distance.

<pre align="center">
  <img src=".\Images\fcn_Path_findProjectionHitOntoPath_Ex4.jpg" alt="Example 4: the search type" width="800" height="500">
  <figcaption>Changing the search type to 1 gives the first detections at any distance, positive or negative</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

In some applications, we want to know all the intersection points, not just the first one. If the search type is set to 2, then this can be found:

```Matlab
%% Advanced test 2 - multiple intersections
fprintf(1,'Single intersections reporting only first result: \n');
path = [0 10; 10 10; 0 6; 10 6; 0 2];
sensor_vector_start = [0 0]; 
sensor_vector_end   = [5 12];
fig_debugging = 23487;
flag_search_type = 0;
[distance,location] = ...
    fcn_Path_findProjectionHitOntoPath(...
    path,sensor_vector_start,sensor_vector_end,...
    flag_search_type,fig_debugging);
print_results(distance,location);
 
fprintf(1,'Multiple intersections reporting all results: \n');
path = [0 10; 10 10; 0 6; 10 6; 0 2];
sensor_vector_start = [0 0]; 
sensor_vector_end   = [5 12];
fig_debugging = 23488;
flag_search_type = 2;
[distance,location] = ...
    fcn_Path_findProjectionHitOntoPath(...
    path,sensor_vector_start,sensor_vector_end,...
    flag_search_type,fig_debugging);
print_results(distance,location);
```

Which generates the following console result:

``` c
Single intersections reporting only first result: 
Distance   Location X   Location Y 
2.600      1.000    2.400
Multiple intersections reporting all results: 
Distance   Location X   Location Y 
10.833     4.167    10.000
7.800      3.000    7.200
6.500      2.500    6.000
2.600      1.000    2.400
```

And the following figure

<pre align="center">
  <img src=".\Images\fcn_Path_findProjectionHitOntoPath_Ex5.jpg" alt="Example 5: the search type" width="800" height="500">
  <figcaption>Changing the search type to 2 gives all detections at any distance, positive or negative</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

The algorithm is quite robust even to complex overlapping conditions such as multiple completely overlapping segments mixed with partial intersections.

```Matlab
%% Advanced Multihit Overlapping  test 32 - super overlapping colinear 1 BACKWARDS
fprintf(1,'Super overlapping colinear BACKWARDS result: \n');
path = [0 10; 10 10; 12 8; 14 10; 15 10];  
sensor_vector_end = [-3 10]; 
sensor_vector_start   = [15 10];
fig_debugging = 2343;
flag_search_type = 2;
[distance,location,path_segments] = ...
    fcn_Path_findProjectionHitOntoPath(...
    path,sensor_vector_start,sensor_vector_end,...
    flag_search_type,fig_debugging);
print_more_results(distance,location,path_segments);
```

which produces the following console result:

``` c
GIVES:
Super overlapping colinear BACKWARDS result: 
Distance     Location X      Location Y      PathSegment 
5.000        10.000              10.000          1
5.000        10.000              10.000          2
1.000        14.000              10.000          3
0.000        15.000              10.000          4
15.000       0.000               10.000          1
1.000        14.000              10.000          4
```

And the following figure

<pre align="center">
  <img src=".\Images\fcn_Path_findProjectionHitOntoPath_Ex6.jpg" alt="Example 4: the search type" width="400" height="300">
  <figcaption>The algorithm is quite robust to very difficult situations</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_findIntersectionsBetweenTraversals

The function fcn_Path_findIntersectionsBetweenTraversals finds where two traversals intersect. It is a traversal-type implementation of the prior function: fcn_Path_findProjectionHitOntoPath.

<pre align="center">
  <img src=".\Images\fcn_Path_findIntersectionsBetweenTraversals.jpg" alt="fcn_Path_findIntersectionsBetweenTraversals picture" width="800" height="300">
  <figcaption>The function fcn_Path_findIntersectionsBetweenTraversals finds where two traversals intersect.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

See script_test_fcn_Path_findIntersectionsBetweenTraversals for this demo.

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_snapPointOntoNearestPath

The function fcn_Path_snapPointOntoNearestPath snaps a point onto the nearest path segment. This is one of the basic path operations. An illustration of the steps is shown below.

<pre align="center">
  <img src=".\Images\fcn_Path_snapPointOntoNearestPath_steps.jpg" alt="fcn_Path_snapPointOntoNearestPath picture" width="800" height="300">
  <figcaption>The function fcn_Path_snapPointOntoNearestPath snaps a point onto the nearest path segment.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

The behavior of the snap depends on regions, whether or not the query point lands in the segment before the closest snap point, or the segment after the closest snap point. The code is separated by each of these 4 regions.

<pre align="center">
  <img src=".\Images\fcn_Path_snapPointOntoNearestPath_regions.jpg" alt="fcn_Path_snapPointOntoNearestPath regions" width="400" height="500">
  <figcaption>The function fcn_Path_snapPointOntoNearestPath snaps a point onto the nearest path segment.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

The regions are defined to ensure continuity of distance calculations across the borders of regions. However, the interior of the region has a boundary where the solution must choose, and therefore jump, between either the "before" segment or "after" segment.

<pre align="center">
  <img src=".\Images\fcn_Path_snapPointOntoNearestPath_3D_distance.jpg" alt="fcn_Path_snapPointOntoNearestPath regions" width="400" height="300">
  <figcaption>The snap boundaries are mathematically defined to avoid jump discontinuities in distance.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

Additional examples follow. See script_test_fcn_Path_snapPointOntoNearestPath.m for a comprehensive test suite.

Example 1: a typical query

```Matlab
%% BASIC example 1.2 - works
point = [1.4 1.3]; % Define the query point
pathXY = [0 0; 0.5 0.2; 0.9 0.9; 1.5 0.6; 3 0]; % Define an XY path
fignum = 112; % Define the figure number

% Snap the point onto the path
[closest_path_point,s_coordinate,path_point_yaw,...
    first_path_point_index,second_path_point_index,...
    percent_along_length] = ...
    fcn_Path_snapPointOntoNearestPath(point, pathXY,fignum);

% Print results to the workspace
fprintf(1,'Figure: %d\n',fignum);
fprintf(1,'\t\t Closest point is: %.2f %.2f \n',...
    closest_path_point(1,1),closest_path_point(1,2));
fprintf(1,'\t\t Matched to the path segment given by indices %d and %d, \n',...
    first_path_point_index,second_path_point_index);
fprintf(1,'\t\t S-coordinate is: %.2f, \n',...
        s_coordinate);
fprintf(1,'\t\t percent_along_length is: %.2f\n',percent_along_length);
```

Produces the following results

``` c
Figure: 112
   Closest point is: 1.14 0.78 
   Matched to the path segment given by indices 3 and 4, 
   S-coordinate is: 1.61, 
   percent_along_length is: 0.40
```

<pre align="center">
  <img src=".\Images\fcn_Path_snapPointOntoNearestPath_Ex1.jpg" alt="fcn_Path_snapPointOntoNearestPath picture" width="400" height="300">
  <figcaption>The function fcn_Path_snapPointOntoNearestPath snaps a point onto the nearest path segment.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

Example 2: a query outside both segments

```Matlab
%% BASIC example 1.4 - works, but shows that it is on neither segement
point = [0.9 1.4]; 
pathXY = [0 0; 0.5 0.2; 0.9 0.9; 1.5 0.6; 3 0]; % Define an XY path

fignum = 114;

% Snap the point onto the path
[closest_path_point,s_coordinate,path_point_yaw,...
    first_path_point_index,second_path_point_index,...
    percent_along_length] = ...
    fcn_Path_snapPointOntoNearestPath(point, pathXY,fignum);

% Print results to the workspace
fprintf(1,'Figure: %d\n',fignum);
fprintf(1,'\t\t Closest point is: %.2f %.2f \n',...
    closest_path_point(1,1),closest_path_point(1,2));
fprintf(1,'\t\t Matched to the path segment given by indices %d and %d, \n',...
    first_path_point_index,second_path_point_index);
fprintf(1,'\t\t S-coordinate is: %.2f, \n',...
        s_coordinate);
fprintf(1,'\t\t percent_along_length is: %.2f\n',percent_along_length);
```

Produces the following results

``` c
Figure: 114
   Closest point is: 0.90 0.90 
   Matched to the path segment given by indices 3 and 3, 
   S-coordinate is: 1.34, 
   percent_along_length is: 0.00
```

And the following figure:

<pre align="center">
  <img src=".\Images\fcn_Path_snapPointOntoNearestPath_Ex2.jpg" alt="fcn_Path_snapPointOntoNearestPath picture 2" width="400" height="300">
  <figcaption>The function fcn_Path_snapPointOntoNearestPath will use the nearest point if it is outside the orthogonal projection of a line segment.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_snapPointOntoNearestTraversal

The function fcn_Path_snapPointOntoNearestTraversal snaps point to nearest traversal. It is basically a function that calls fcn_Path_snapPointOntoNearestPath with traversal information converted to path format.

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

### Functions that Trim Paths

#### fcn_Path_findTraversalStationSegment

The function fcn_Path_findTraversalStationSegment crops traversal by given station interval. It was written because, when snapping points onto paths or traversals, if we include too much of a path, particularly one turned back toward itself, we can get incorrect snap points.

<pre align="center">
  <img src=".\Images\fcn_Path_findTraversalStationSegment_IncorrectSnapPoints.jpg" alt="fcn_Path_findTraversalStationSegment_IncorrectSnapPoints" width="400" height="250">
  <figcaption>If too much of a path is included, a point can snap to the wrong part of it.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

However, if we limit the traversal area being studied to only a region of interest, we may snap to the correct point.

<pre align="center">
  <img src=".\Images\fcn_Path_findTraversalStationSegment_CorrectSnapPoints.jpg" alt="fcn_Path_findTraversalStationSegment_CorrectSnapPoints" width="400" height="250">
  <figcaption>If only the region of interest is included, the point snaps to the correct part.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

The function fcn_Path_findTraversalStationSegment takes in the s-coordinates of the start and end area of interest, and returns the portion of the path that includes these station coordinates. As well, it can set a flag if the query coordinates are outside the path either on the start side or end side of the given traversal. Here's the setup code:

```Matlab
% script_test_fcn_Path_findTraversalStationSegment.m
% This is a script to exercise the function: 
% fcn_Path_findTraversalStationSegment.m
% This function was written on 2020_11_16 by S. Brennan
% Questions or comments? sbrennan@psu.edu 
 
%      [traversal_trimmed,flag_outside_start, flag_outside_end] = ...
%      fcn_Path_findTraversalStationSegment(...
%      long_traversal, s_coord_start,s_coord_end, 
%      (fig_num))
 
% Revision history:
%     2021_01_09
%     -- updated name and types to take traversal inputs
%     -- added input checking
%     -- added flag_do_plots    
 
close all;
clear data;
 
% Fill in sample paths (as a starter)
paths_array = fcn_Path_fillSamplePaths;
 
% Convert paths to traversal structures
for i_Path = 1:1  % length(paths)
    traversal = fcn_Path_convertPathToTraversalStructure(...
        paths_array{i_Path});
    data.traversal{i_Path} = traversal;
end
 
% Plot the results?
if 1==1
    fig_num = 12;
    fcn_Path_plotTraversalsYaw(data,fig_num);
 
    fig_num = 13;
    fcn_Path_plotTraversalsXY(data,fig_num);
end
```

And here's the function call:

```Matlab
%% BASIC example 1
s_coord_start = 10;
s_coord_end   = 100;
fignum = 111;
[traversal_segment1,flag_outside_start, flag_outside_end] = ...
    fcn_Path_findTraversalStationSegment(...
    traversal, s_coord_start,s_coord_end, fignum);
fprintf(1,...
    'Figure: %d, flag_outside_start is: %d, flag_outside_end is: %d \n',...
    fignum, flag_outside_start,flag_outside_end);
title('Normal query - Test case #1');
```

<pre align="center">
  <img src=".\Images\fcn_Path_findTraversalStationSegment_Ex1.jpg" alt="fcn_Path_findTraversalStationSegment Example 1" width="400" height="300">
  <figcaption>The function fcn_Path_findTraversalStationSegment returns the portion of the path containing the given start and end station coordinates.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

The function is robust to degenerate queries. If a degenerate query is given where there is only a single station, then it automatically finds the segment of the traversal portion containing that station.

```Matlab
%% BASIC example 4 - degenerate within
s_coord_start = 70;
s_coord_end   = 70;
fignum = 444;
[traversal_segment4,flag_outside_start, flag_outside_end] = ...
    fcn_Path_findTraversalStationSegment(...
    traversal, s_coord_start,s_coord_end, fignum);
fprintf(1,...
    'Figure: %d, flag_outside_start is: %d, flag_outside_end is: %d \n',...
    fignum, flag_outside_start,flag_outside_end);
title('Query with exact same point');

```

<pre align="center">
  <img src=".\Images\fcn_Path_findTraversalStationSegment_Ex4.jpg" alt="fcn_Path_findTraversalStationSegment Example 4" width="400" height="300">
  <figcaption>If given a single station, the function fcn_Path_findTraversalStationSegment returns the path segment containing those station coordinates.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

And if the ENTIRE traversal is within the station limits, it simply returns the entire traversal back:

```Matlab
%% BASIC example 5 - entire traversal within
s_coord_start = -5;
s_coord_end   = 7000;
fignum = 555;
[traversal_segment5,flag_outside_start, flag_outside_end] = ...
    fcn_Path_findTraversalStationSegment(...
    traversal, s_coord_start,s_coord_end, fignum);
fprintf(1,...
    'Figure: %d, flag_outside_start is: %d, flag_outside_end is: %d \n',...
    fignum, flag_outside_start,flag_outside_end);
title('Query where entire traversal within start and end of s-limits');

```

<pre align="center">
  <img src=".\Images\fcn_Path_findTraversalStationSegment_Ex5.jpg" alt="fcn_Path_findTraversalStationSegment Example 5" width="400" height="300">
  <figcaption>If given a station range beyond that of the entire traversal, then the entire traversal is returned.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

If the station end query is past the end of the traversal, but start is within, it returns only the cut-out portion:

```Matlab
%% BASIC example 6 - end of traversal out
s_coord_start = 200;
s_coord_end   = 7000;
fignum = 666;
[traversal_segment6,flag_outside_start, flag_outside_end] = ...
    fcn_Path_findTraversalStationSegment(...
    traversal, s_coord_start,s_coord_end, fignum);
fprintf(1,...
    'Figure: %d, flag_outside_start is: %d, flag_outside_end is: %d \n',...
    fignum, flag_outside_start,flag_outside_end);
title('Query where end point outside of s-limits of traversal');

```

<pre align="center">
  <img src=".\Images\fcn_Path_findTraversalStationSegment_Ex6.jpg" alt="fcn_Path_findTraversalStationSegment Example 6" width="400" height="300">
  <figcaption>If the station end query is past the end of the traversal, but start is within, it returns only the cut-out portion:
.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

Similarly, if the station start query is before the start of the traversal, but end is within, it returns only the cut-out portion; this is not shown but is the 7th basic example in the test script. If both the start and end of query are BEFORE the start, then it returns only the first segment; this is the 9th basic example. And similarly, if both the start and end of query are AFTER the end, then it returns only the last segment; this is the 10th basic example. This function will still give the correct result even if the start and end points are out of order, but will generate a warning as it auto-corrects this issue.

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_removePinchPointInTraversal

The function fcn_Path_removePinchPointInTraversal eliminates self-crossings in traversals.  Pinch points are where a path crosses back onto itself, creating a loop. The path without a pinch point is the minimum traversal moving only along the original path traveling from start to end. This traversal will avoid any loop or self-crossing area. The resulting path is one without "pinch points".

<pre align="center">
  <img src=".\Images\fcn_Path_removePinchPointInTraversal_illustration.jpg" alt="fcn_Path_removePinchPointInTraversal illustration" width="400" height="300">
  <figcaption>The function fcn_Path_removePinchPointInTraversal eliminates self-crossings in traversals.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

This function is particularly useful to correct offset paths, which twist back onto themselves when created by an offset projection process. This function is also very useful to clean up weird polytopes that are self-crossing when traversing around an edge.

<pre align="center">
  <img src=".\Images\fcn_Path_removePinchPointInTraversal_pathOffsetRepair.jpg" alt="fcn_Path_removePinchPointInTraversal illustration" width="800" height="300">
  <figcaption>The function fcn_Path_removePinchPointInTraversal is particularly useful to correct offset paths, which twist back onto themselves .</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

### Functions That Project Paths

#### fcn_Path_findOrthogonalTraversalVectorsAtStations

The function fcn_Path_findOrthogonalTraversalVectorsAtStations calculates orthogonal vectors to a traersal at given stations. A common operation is to seek vectors that are ortho-normal to a path at given station points. This is used in calculating nearby paths, in projecting paths sideways, and similar operations. This function does this calculation of orthogonal vectors.

```Matlab
function [unit_normal_vector_start, unit_normal_vector_end] = ...
    fcn_Path_findOrthogonalTraversalVectorsAtStations(station_queries,central_traversal, varargin)
 
% fcn_Path_findOrthogonalTraversalVectorsAtStations
% Given a central traversal and a set of stations along that traversal,
% finds the unit normal vector on the central traveral at each station
% point.
% 
% FORMAT: 
%
%      [unit_normal_vector_start, unit_normal_vector_end] = ...
%        fcn_Path_findOrthogonalTraversalVectorsAtStations(...
%        station_queries,central_traversal,...
%        (flag_rounding_type),(fig_num));
%
% INPUTS:
%
%      station_queries: an N x 1 vector containing the station on the
%      central traversal where the projections should take place
%
%      central_traversal: a traversal structure that specifies the path
%      where projections to other paths are taking place.
%
%      (OPTIONAL INPUTS)
%      flag_rounding_type: a flag to indicate which type of projection is
%      used, especially when stations are located at the end-points of
%      segments within the nearby_traversal. When stations are at the
%      end-points of segments, the normal vector is undefined as it depends
%      on whether to use the prior or subsequent segment, or some
%      combination of these.
%
%      Note that the very first point always uses projections from the
%      following segement, and the very last point always uses the prior.
%      Otherwise, the flag determines behaviors for endpoints of internal
%      segments. The options include:
%
%          flag_rounding_type = 1;  % This is the default, and indicates
%          that the orthogonal projection of an endpoint is created by the
%          PRIOR segment leading up to each station query point.
% 
%          flag_rounding_type = 2;  % This indicates that the orthogonal
%          projection of an endpoint is created by the FOLLOWING segment
%          after each station query point.
% 
%          flag_rounding_type = 3;  % This indicates that the orthogonal
%          projection, ONLY if the station query falls at the joining point
%          between two segments (e.g. is on the "joint"), then the
%          projection is created by averaging the vector projections
%          created from the PRIOR segment and FOLLOWING segment.
% 
%          flag_rounding_type = 4;  % This indicates that the orthogonal
%          projections along segments should be calculated at the midpoints
%          of each segment, and then for each station qeuary, the vector
%          projections are interpolated from their prior and subsequent
%          vectors.
%
%      fig_num: a figure number to plot results. Turns debugging on.
%
% OUTPUTS:
%
%      unit_normal_vector start: a Nx2 vector containing [X1 Y1]
%      coordinates as columns, where the [X1 Y1] represents the location of
%      the start point of the vector, on the path.
%
%      unit_normal_vector_end: a Nx2 vector containing the [X2 Y2] location
%      of the end point of the unit vector. On both outputs, there are N
%      rows, one row for each station.
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%
% EXAMPLES:
%      
% See the script: script_test_fcn_Path_findOrthogonalTraversalVectorsAtStations
% for a full test suite.
%
```

<pre align="center">
  <img src=".\Images\fcn_Path_findOrthogonalTraversalVectorsAtStations_illustration.jpg" alt="fcn_Path_findOrthogonalTraversalVectorsAtStations picture" width="400" height="300">
  <figcaption>The function fcn_Path_findOrthogonalTraversalVectorsAtStations calculates "normal"" vectors to a traversal at given stations.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

Here are some examples:

<pre align="center">
  <img src=".\Images\fcn_Path_findOrthogonalTraversalVectorsAtStations_Ex1.jpg" alt="fcn_Path_findOrthogonalTraversalVectorsAtStations example 1" width="800" height="300">
  <figcaption>Examples of the function fcn_Path_findOrthogonalTraversalVectorsAtStations.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

Why is "normal" in quotes? Because the definition of normal is unclear! Particularly at an internal vertex, it can be very unclear what to use as a normal vector.

Here are 4 options:

1. use previous segment so projection vector to define orthogonality,
2. use following segment,
3. average both previous and following, using average only at vertex, and
4. average both everywhere (which is smooth, but almost no vectors are actually orthogonal!)

The code allows all four to be selected via a flag option, and the differences between each of these options is illustrated below:

<pre align="center">
  <img src=".\Images\fcn_Path_findOrthogonalTraversalVectorsAtStations_Ex2.jpg" alt="fcn_Path_findOrthogonalTraversalVectorsAtStations example 1" width="900" height="200">
  <figcaption>Examples of the function fcn_Path_findOrthogonalTraversalVectorsAtStations.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_findOrthogonalHitFromTraversalToTraversal

The function fcn_Path_findOrthogonalHitFromTraversalToTraversal finds which traversals are hit at ortho projections from one traversal to another. Basically, it finds the points on traversals nearby a given traversal that are closest to given station points, assuming orthogonal projections or variants set by a flag consistent with the flag for fcn_Path_findOrthogonalTraversalVectorsAtStations. An illustration of this process is shown below; This is from the averaging example in the script: script_test_fcn_Path_findOrthogonalHitFromTraversalToTraversal.m

<pre align="center">
  <img src=".\Images\fcn_Path_findOrthogonalHitFromTraversalToTraversal_Ex1.jpg" alt="fcn_Path_findOrthogonalHitFromTraversalToTraversal Example 1 picture" width="900" height="200">
  <figcaption>The function fcn_Path_findOrthogonalHitFromTraversalToTraversal finds which traversals are hit at ortho projections from one traversal to another.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

Note that the result will give a positive or negative distance value, depending if it is to the left (positive cross-product) or right (negative) direction relative to the traversal.

<pre align="center">
  <img src=".\Images\fcn_Path_findOrthogonalHitFromTraversalToTraversal_Ex2.jpg" alt="fcn_Path_findOrthogonalHitFromTraversalToTraversal Example 2 picture" width="800" height="300">
  <figcaption>The function fcn_Path_findOrthogonalHitFromTraversalToTraversal can report both positive and negative intersection distances, with the sign determined by the cross-product convention.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

One can limit the search radius for intersections, in this case to 1.5 meters. Note that the results are different depending on the projection type.

<pre align="center">
  <img src=".\Images\fcn_Path_findOrthogonalHitFromTraversalToTraversal_Ex3.jpg" alt="fcn_Path_findOrthogonalHitFromTraversalToTraversal Example 3 picture" width="900" height="300">
  <figcaption>The function fcn_Path_findOrthogonalHitFromTraversalToTraversal has a flag to limit the search distance away from the central traversal.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

The search direction can also be negative. Here are the results for a search radius of 1.5 meters, showing that negative results are captured.

<pre align="center">
  <img src=".\Images\fcn_Path_findOrthogonalHitFromTraversalToTraversal_Ex5.jpg" alt="fcn_Path_findOrthogonalHitFromTraversalToTraversal Example 4 picture" width="900" height="200">
  <figcaption>The function fcn_Path_findOrthogonalHitFromTraversalToTraversal is particularly useful to find nearby traversal points.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_findOrthoScatterFromTraversalToTraversals

The function fcn_Path_findOrthoScatterFromTraversalToTraversals finds closest points on many traversals to a given central traversal. Like the prior function, it gives positive values for positive (in the cross-product) sensor directions, negative for negative sensing.

<pre align="center">
  <img src=".\Images\fcn_Path_findOrthoScatterFromTraversalToTraversals_Ex1.jpg" alt="fcn_Path_findOrthoScatterFromTraversalToTraversals picture" width="800" height="300">
  <figcaption>The function fcn_Path_findOrthoScatterFromTraversalToTraversals finds closest points on many traversals to a given central traversal.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

This is useful for finding all the nearby traversal points, including defining a search distance that ignores nearby traversals

<pre align="center">
  <img src=".\Images\fcn_Path_findOrthoScatterFromTraversalToTraversals_Ex2.jpg" alt="fcn_Path_findOrthoScatterFromTraversalToTraversals picture" width="400" height="300">
  <figcaption>The function fcn_Path_findOrthoScatterFromTraversalToTraversals is useful to find common station points for repeated measurements along a reference traversal.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

With dense projections, one can analyze the histogram of projection distances:

<pre align="center">
  <img src=".\Images\fcn_Path_findOrthoScatterFromTraversalToTraversals_Ex3.jpg" alt="fcn_Path_findOrthoScatterFromTraversalToTraversals picture" width="400" height="300">
  <figcaption>Dense projections allow error analysis of paths along a traversal, to find systematic bias, skew, etc.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_fillOffsetTraversalsAboutTraversal

The function fcn_Path_fillOffsetTraversalsAboutTraversal fills in an array of traversals about a reference traversal at user-defined offset distances.

<pre align="center">
  <img src=".\Images\fcn_Path_fillOffsetTraversalsAboutTraversal_Ex1.jpg" alt="fcn_Path_fillOffsetTraversalsAboutTraversal picture" width="400" height="300">
  <figcaption>The function fcn_Path_fillOffsetTraversalsAboutTraversal fills in an array of traversals about a reference traversal at user-defined offset distances..</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

This is particularly useful for finding the intersection points of road boundaries

<pre align="center">
  <img src=".\Images\fcn_Path_fillOffsetTraversalsAboutTraversal_Ex2.jpg" alt="fcn_Path_fillOffsetTraversalsAboutTraversal picture" width="400" height="300">
  <figcaption>This is particularly useful for finding the intersection points of road boundaries.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_convertTraversalXYtoSy

The function fcn_Path_convertTraversalXYtoSy calculates the SY (e.g ST or "station") coordinates for a given traversal, given a reference traversal and another query traversal.

<pre align="center">
  <img src=".\Images\fcn_Path_convertTraversalXYtoSy_Ex1.png" alt="fcn_Path_convertTraversalXYtoSy picture" width="400" height="300">
  <figcaption>The function fcn_Path_convertTraversalXYtoSy calculates the SY (e.g ST or "station") coordinates for a given traversal, given a reference traversal and another query traversal.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>
The results can be very sensitive to station decimation, so this is a user-defined variable.
<pre align="center">
  <img src=".\Images\fcn_Path_convertTraversalXYtoSy_Ex2.png" alt="fcn_Path_convertTraversalXYtoSy picture" width="400" height="300">
  <figcaption>The results can be very sensitive to station decimation, so this is a user-defined variable.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_fillRandomTraversalsAboutTraversal

The function fcn_Path_fillRandomTraversalsAboutTraversal generates random traversals about a given traversal.

<pre align="center">
  <img src=".\Images\fcn_Path_fillRandomTraversalsAboutTraversal_Ex1.png" alt="fcn_Path_fillRandomTraversalsAboutTraversal picture" width="400" height="300">
  <figcaption>The function fcn_Path_fillRandomTraversalsAboutTraversal generates random traversals about a given traversal.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

One can choose different smoothness factors or the number of trajectories produced.

<pre align="center">
  <img src=".\Images\fcn_Path_fillRandomTraversalsAboutTraversal_Ex2.png" alt="fcn_Path_fillRandomTraversalsAboutTraversal picture" width="400" height="300">
  <figcaption>Choosing different smoothness factors or the number of trajectories produced.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

One can change the standard deviations

<pre align="center">
  <img src=".\Images\fcn_Path_fillRandomTraversalsAboutTraversal_Ex3.png" alt="fcn_Path_fillRandomTraversalsAboutTraversal picture" width="400" height="300">
  <figcaption>Changing the standard deviations.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

One can also change the number of points to use to generate each random traversal

<pre align="center">
  <img src=".\Images\fcn_Path_fillRandomTraversalsAboutTraversal_Ex4.png" alt="fcn_Path_fillRandomTraversalsAboutTraversal picture" width="400" height="300">
  <figcaption>Changing the number of points to use to generate each random traversal.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

### Statistical Analysis of Paths

Basic path statistics operations include

Plotting a bound around a traversal
Calculating the default variance of a traversal
Plotting variance bands about a traversal

These basic functions are described below.

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_plotTraversalXYWithUpperLowerBands

In the statistics functions, one often needs to plot bounds around a central traversal. This is done within the function fcn_Path_plotTraversalXYWithUpperLowerBands

<pre align="center">
  <img src=".\Images\fcn_Path_plotTraversalXYWithUpperLowerBands.png" alt="fcn_Path_fillRandomTraversalsAboutTraversal picture" width="400" height="300">
  <figcaption>Tthe function fcn_Path_plotTraversalXYWithUpperLowerBands plot bounds around a central traversal.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_calcSingleTraversalStandardDeviation

The variance of a single traversal is a measure of how much it bends at each segment, as a distance offset.

This is useful to estimate the error in decimation of a path, as this variance becomes smaller with finer decimations.

<pre align="center">
  <img src=".\Images\fcn_Path_calcSingleTraversalStandardDeviation.png" alt="fcn_Path_fillRandomTraversalsAboutTraversal picture" width="400" height="300">
  <figcaption>This is useful to estimate the error in decimation of a path, as this variance becomes smaller with finer decimations.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_plotTraversalXYWithVarianceBands

The orthogonal projections can also be used to plot the standard deviation about a traversal

<pre align="center">
  <img src=".\Images\fcn_Path_plotTraversalXYWithVarianceBands_Ex1.png" alt="fcn_Path_fillRandomTraversalsAboutTraversal picture" width="400" height="300">
  <figcaption>The orthogonal projections can also be used to plot the standard deviation about a traversal.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

Note that this function, fcn_Path_plotPathXYWithVarianceBands inherets the band color from plotting, so that multiple traversals can be put on the same figure.

<pre align="center">
  <img src=".\Images\fcn_Path_plotTraversalXYWithVarianceBands_Ex2.png" alt="fcn_Path_fillRandomTraversalsAboutTraversal picture" width="400" height="300">
  <figcaption>This function, fcn_Path_plotPathXYWithVarianceBands inherets the band color from plotting, so that multiple traversals can be put on the same figure.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

### Path Averaging Methods

Basic path averaging operations include

Averaging paths based on station
Averaging paths based on proximity
Averaging paths based on orthogonal projection
Find the traversal with the most data

These basic functions are described below.

One of the more useful ways to create permanent paths is to average ones followed earlier. These naturally occurring paths are called “desire lines”.

<pre align="center">
  <img src=".\Images\path_averaging_methods_Ex1.png" alt="fcn_Path_fillRandomTraversalsAboutTraversal picture" width="400" height="300">
  <figcaption>Path Averaging Methods</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

The averaging process seems obvious, but it depends on metrics of distance

There are many!

1. Averaging points with the same station for different paths
2. Averaging the closest points from other paths to given points
3. Averaging points found by orthogonal projection from a path

Each of the averaging methods depends on how to define closeness of path points to each other

<pre align="center">
  <img src=".\Images\path_averaging_methods_Ex2.png" alt="fcn_Path_fillRandomTraversalsAboutTraversal picture" width="400" height="300">
  <figcaption>TEach of the averaging methods depends on how to define closeness of path points to each other</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

This discrepancy in station distances is why lanes on track and field have staggered starts. The inside line would be shorter than the outside lane if everyone started at the same line.

<pre align="center">
  <img src=".\Images\path_averaging_methods_Ex3.png" alt="fcn_Path_fillRandomTraversalsAboutTraversal picture" width="400" height="300">
  <figcaption>The inside line would be shorter than the outside lane if everyone started at the same line.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

Measuring nearness of a point to a path: three methods

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_findAverageTraversalViaStationAlignment

The “same station” method is just to average paths by station. This is done easily by just interpolation of all paths to same stations, then averaging.

It fails, however, when paths have different path lengths. As well, it tends to average points further and further apart from each other when moving along the path.

<pre align="center">
  <img src=".\Images\fcn_Path_findAverageTraversalViaStationAlignment_Ex1.png" alt="fcn_Path_fillRandomTraversalsAboutTraversal picture" width="400" height="300">
  <figcaption>The “same station” method is just to average paths by station. This is done easily by just interpolation of all paths to same stations, then averaging.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

The “closest point” method finds the closest point on a nearby path to the central path. It then finds the associated line segment on the nearby path, and then projects FROM the line segment back to the central path.

<pre align="center">
  <img src=".\Images\fcn_Path_findAverageTraversalViaStationAlignment_Ex2.png" alt="fcn_Path_fillRandomTraversalsAboutTraversal picture" width="400" height="300">
  <figcaption>TThe “closest point” method finds the closest point on a nearby path to the central path. It then finds the associated line segment on the nearby path, and then projects FROM the line segment back to the central path.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

### fcn_Path_findAverageTraversalViaClosestPoint

The function, fcn_Path_findAverageTraversalViaClosestPoint implements closest-point averaging

The problem with closest point averaging is that the directions of the contributions can be unclear, e.g. the nearby path may be ahead or behind the station points on the central path.

<pre align="center">
  <img src=".\Images\fcn_Path_findAverageTraversalViaClosestPoint_Ex1.png" alt="fcn_Path_fillRandomTraversalsAboutTraversal picture" width="400" height="300">
  <figcaption>The function, fcn_Path_findAverageTraversalViaClosestPoint implements closest-point averaging.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

Generating average trajectories by averaging orthogonal projections

Orthogonal projection takes a “central” trajectory, and then projects orthogonally from that trajectory at given stations to find where it hits nearby trajectories.

```MATLAB
%% BASIC example 1 - parallel lines, query is in middle area
stations = 1; % Define the station
 
% Create a dummy central path and convert it to a traversal
central_path = [0 0; 2 0];  
central_traversal = fcn_Path_convertPathToTraversalStructure(central_path);
 
% Define a "nearby" path and convert it to a traversal
nearby_path = [0 4; 2 4];
nearby_traversal =  fcn_Path_convertPathToTraversalStructure(nearby_path);
 
% Calculate the closest point and distance on the nearby path
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromTraversalToTraversal(stations,central_traversal,nearby_traversal);
 
print_results(stations,closest_path_point,distances);
 
```

<pre align="center">
  <img src=".\Images\fcn_Path_findAverageTraversalViaClosestPoint_Ex2.png" alt="fcn_Path_fillRandomTraversalsAboutTraversal picture" width="400" height="300">
  <figcaption>TOrthogonal projection takes a “central” trajectory, and then projects orthogonally from that trajectory at given stations to find where it hits nearby trajectories.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

The approach gives the intersection point for arbitrary segments nearby the central trajectory

```MATLAB
%% BASIC example 2 - angled line segment adjacent to endpoint query
stations = 1;
central_path = [0 0; 2 0];
central_traversal = fcn_Path_convertPathToTraversalStructure(central_path);
 
nearby_path = [0 4; 2 7];
nearby_traversal =  fcn_Path_convertPathToTraversalStructure(nearby_path);
 
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromTraversalToTraversal(stations,central_traversal,nearby_traversal);
 
print_results(stations,closest_path_point,distances);

```

<pre align="center">
  <img src=".\Images\fcn_Path_findAverageTraversalViaClosestPoint_Ex3.png" alt="fcn_Path_fillRandomTraversalsAboutTraversal picture" width="400" height="300">
  <figcaption>The approach gives the intersection point for arbitrary segments nearby the central trajectory.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

We define a “miss” to even include “grazing” from one trajectory to another

```MATLAB
%% BASIC example 3 - angled line segment adjacent to endpoint query but near-miss
stations = 10;
central_path = [0 0; 10 0];
central_traversal = ...
    fcn_Path_convertPathToTraversalStructure(central_path);
nearby_path = [0 4; 10 7];
nearby_traversal = ...
    fcn_Path_convertPathToTraversalStructure(nearby_path);
 
[closest_path_point,distances] = ...
    fcn_Path_findOrthogonalHitFromTraversalToTraversal(stations,central_traversal,nearby_traversal);
```

<pre align="center">
  <img src=".\Images\fcn_Path_findAverageTraversalViaClosestPoint_Ex4.png" alt="fcn_Path_fillRandomTraversalsAboutTraversal picture" width="400" height="300">
  <figcaption>Define a “miss” to even include “grazing” from one trajectory to another</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

A challenge with query stations is that the orthogonal projection is unclear. At the start and end, we use the segment ahead and behind these points.

<pre align="center">
  <img src=".\Images\fcn_Path_findAverageTraversalViaClosestPoint_Ex5.png" alt="fcn_Path_fillRandomTraversalsAboutTraversal picture" width="400" height="300">
  <figcaption>A challenge with query stations is that the orthogonal projection is unclear. At the start and end, we use the segment ahead and behind these points.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

As noted before in the orthogonal projection, the normal vectors are unclear at vertex points, and the path intersections can change depending on which type of averaging is used.

<pre align="center">
  <img src=".\Images\fcn_Path_findAverageTraversalViaClosestPoint_Ex6.png" alt="fcn_Path_fillRandomTraversalsAboutTraversal picture" width="400" height="300">
  <figcaption>As noted before in the orthogonal projection, the normal vectors are unclear at vertex points, and the path intersections can change depending on which type of averaging is used.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

The same challenge arises for queries to the involuted area

<pre align="center">
  <img src=".\Images\fcn_Path_findAverageTraversalViaClosestPoint_Ex7.png" alt="fcn_Path_fillRandomTraversalsAboutTraversal picture" width="400" height="300">
  <figcaption>The same challenge arises for queries to the involuted area</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

One result of this process is that some areas of a nearby path may receive very poor sampling. Generally, portions of nearby paths that are parallel are sampled well, but perpendicular segments are not sampled at all.

<pre align="center">
  <img src=".\Images\fcn_Path_findAverageTraversalViaClosestPoint_Ex8.png" alt="fcn_Path_fillRandomTraversalsAboutTraversal picture" width="400" height="300">
  <figcaption>Generally, portions of nearby paths that are parallel are sampled well, but perpendicular segments are not sampled at all.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

For orthogonal projection, the option of averaging at the vertex appears to give the best results (e.g. flags 3 and 4 in orthogonal projections)

<pre align="center">
  <img src=".\Images\fcn_Path_findAverageTraversalViaClosestPoint_Ex9.png" alt="fcn_Path_fillRandomTraversalsAboutTraversal picture" width="400" height="300">
  <figcaption>For orthogonal projection, the option of averaging at the vertex appears to give the best results (e.g. flags 3 and 4 in orthogonal projections).</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

Of the three methods, the orthogonal one is most robust and clear. It is demonstrated next.

Using cross-cutting for path averaging

The particular advantage of the orthogonal projection is that every query “cuts” adjacent paths as one would expect.

<pre align="center">
  <img src=".\Images\fcn_Path_findAverageTraversalViaClosestPoint_Ex10.png" alt="fcn_Path_fillRandomTraversalsAboutTraversal picture" width="400" height="300">
  <figcaption>The particular advantage of the orthogonal projection is that every query “cuts” adjacent paths as one would expect.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_newTraversalByStationResampling

The function, fcn_Path_newTraversalByStationResampling implements a station resampling process

```MATLAB
%% Finding the traversal with the most data, fcn_Path_findTraversalWithMostData
% finds the traversal index with the most amount of data (determined as the
% most elements in the X array)
 
% Fill in some dummy data
paths_array = fcn_Path_fillSamplePaths;
 
% Convert paths into traversals
for i_traveral = 1:length(paths_array)
    traversal = fcn_Path_convertPathToTraversalStructure(paths_array{i_traveral});
    data.traversal{i_traveral} = traversal;
end
 
index_of_longest = fcn_Path_findTraversalWithMostData(data);
fprintf(1,'The longest path of the %.0d paths was path %.0d with %.0d elements\n',...
    length(data.traversal),...
    index_of_longest,...
    length(data.traversal{index_of_longest}.X));

```

<pre align="center">
  <img src=".\Images\fcn_Path_newTraversalByStationResampling.png" alt="fcn_Path_newTraversalByStationResampling" width="400" height="300">
  <figcaption>The function fcn_Path_newTraversalByStationResampling resamples a traversal at given stations.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_findAverageTraversalViaOrthoProjection

The function, fcn_Path_findOrthoScatterFromTraversalToTraversals implements this cutting process at given stations

<pre align="center">
  <img src=".\Images\fcn_Path_findAverageTraversalViaOrthoProjection_Ex1.png" alt="fcn_Path_findAverageTraversalViaOrthoProjection example 1" width="400" height="300">
  <figcaption>Cutting across nearby traversals at given stations.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

This allows one to average adjacent paths along each cut to produce an average path.

This is implemented in fcn_Path_findAverageTraversalViaOrthoProjection.m

The process of averaging has to avoid averaging paths that are nearby but not adjacent in the s-coordinate. Otherwise, the average may bias toward the alternate paths and may even “wander” at the intersections.

<pre align="center">
  <img src=".\Images\fcn_Path_findAverageTraversalViaOrthoProjection_Ex2.png" alt="fcn_Path_findAverageTraversalViaOrthoProjection example 2" width="400" height="300">
  <figcaption>The average must not include paths that are nearby but not adjacent in the s-coordinate.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

To force a query to include only a short part of a path, one can use: fcn_Path_findTraversalStationSegment.m as mentioned earlier.

<pre align="center">
  <img src=".\Images\fcn_Path_findAverageTraversalViaOrthoProjection_Ex3.png" alt="fcn_Path_findAverageTraversalViaOrthoProjection example 3" width="400" height="300">
  <figcaption>A query can be limited to a short part of a path.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

A comparison of the averaging methods shown here reveals that orthogonal projection cross-sections appear to work the best

<pre align="center">
  <img src=".\Images\fcn_Path_findAverageTraversalViaOrthoProjection_Ex4.png" alt="fcn_Path_findAverageTraversalViaOrthoProjection example 4" width="400" height="300">
  <figcaption>A comparison of the averaging methods.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

Note that the orthogonal averaging function has the additional outputs of distance and XY hit points of the nearby paths, which allow statistics, detailed point analysis, and advanced plotting.

<pre align="center">
  <img src=".\Images\fcn_Path_findAverageTraversalViaOrthoProjection_Ex5.png" alt="fcn_Path_findAverageTraversalViaOrthoProjection example 5" width="400" height="300">
  <figcaption>The averaging function also returns the distances and the hit points of the nearby paths.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

When doing the average, the starting traversal for the average is important as this “seeds” the search. The user can specify this reference_traversal as an input. If nothing is specified, the longest input traversal is used.

<pre align="center">
  <img src=".\Images\fcn_Path_findAverageTraversalViaOrthoProjection_Ex6.png" alt="fcn_Path_findAverageTraversalViaOrthoProjection example 6" width="400" height="300">
  <figcaption>The starting traversal seeds the search for the average.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

Because orthogonal averaging uses iterations, the function allows the user to specify the number of iterations to try (default is 40, which is usually too much)

<pre align="center">
  <img src=".\Images\fcn_Path_findAverageTraversalViaOrthoProjection_Ex7.png" alt="fcn_Path_findAverageTraversalViaOrthoProjection example 7" width="400" height="300">
  <figcaption>The user can set the number of iterations.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

By turning on the debug flag within the function, one can see the iteration results (shown here for N=40)

<pre align="center">
  <img src=".\Images\fcn_Path_findAverageTraversalViaOrthoProjection_Ex8.png" alt="fcn_Path_findAverageTraversalViaOrthoProjection example 8" width="400" height="300">
  <figcaption>The results of the iterations, shown for N=40.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

Finally, the averaging process allows weighted smoothing to be used between iterations. A higher weight (from 0 to 1) means less of the new value is used. This prevents numerical oscillation (default is 0.8)

<pre align="center">
  <img src=".\Images\fcn_Path_findAverageTraversalViaOrthoProjection_Ex9.png" alt="fcn_Path_findAverageTraversalViaOrthoProjection example 9" width="400" height="300">
  <figcaption>Weighted smoothing between iterations prevents numerical oscillation.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_findTraversalWithMostData

The function, fcn_Path_findTraversalWithMostData finds the traversal with the most data (e.g. most elements within an array)

This functionality is used to define the “default” reference traversal when doing orthogonal projection averaging.`

```MATLAB
%% Finding the traversal with the most data, fcn_Path_findTraversalWithMostData
% finds the traversal index with the most amount of data (determined as the
% most elements in the X array)
 
% Fill in some dummy data
paths_array = fcn_Path_fillSamplePaths;
 
% Convert paths into traversals
for i_traveral = 1:length(paths_array)
    traversal = fcn_Path_convertPathToTraversalStructure(paths_array{i_traveral});
    data.traversal{i_traveral} = traversal;
end
 
index_of_longest = fcn_Path_findTraversalWithMostData(data);
fprintf(1,'The longest path of the %.0d paths was path %.0d with %.0d elements\n',...
    length(data.traversal),...
    index_of_longest,...
    length(data.traversal{index_of_longest}.X));

```

<pre align="center">
  <img src=".\Images\fcn_Path_findTraversalWithMostData.png" alt="fcn_Path_findTraversalWithMostData" width="400" height="300">
  <figcaption>The function fcn_Path_findTraversalWithMostData finds the traversal with the most points.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_cleanPathFromForwardBackwardJogs

The function, fcn_Path_cleanPathFromForwardBackwardJogs removes forward/backward oscillations caused by averaging data spatially

The main approach therein is to examine the change in relative yaw angle between segments, removing those that are too large.

```MATLAB
%% Example 1: Basic call 

fig_num = 1;
path_with_jogs = [0 0; 1 1; 2 2.2; 3.3 3; 2.5 2.7; 3.5 3.6; 5 5];
jogAngleThreshold = []; % Empty uses the default, pi/4 radians
clean_path = fcn_Path_cleanPathFromForwardBackwardJogs...
(path_with_jogs, jogAngleThreshold, fig_num);
 
plot(path_with_jogs(:,1), path_with_jogs(:,2),'.-','Linewidth',2,'Markersize',25);  
plot(clean_path(:,1), clean_path(:,2),'.-','Linewidth',2,'Markersize',25);
title('Original path with jogs and cleaned path')
xlabel('X [m]')
ylabel('Y [m]')

```

<pre align="center">
  <img src=".\Images\fcn_Path_cleanPathFromForwardBackwardJogs.png" alt="fcn_Path_cleanPathFromForwardBackwardJogs" width="400" height="300">
  <figcaption>The function fcn_Path_cleanPathFromForwardBackwardJogs removes forward/backward jogs from a path.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_findClosestPointsToTraversal

The function, fcn_Path_findClosestPointsToTraversal implements the method described in the following slides to find the closest points on a traversal to a traversal

<pre align="center">
  <img src=".\Images\fcn_Path_findClosestPointsToTraversal_Ex1.png" alt="fcn_Path_findClosestPointsToTraversal example 1" width="400" height="300">
  <figcaption>The function fcn_Path_findClosestPointsToTraversal finds the closest points on nearby traversals.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

This method has the advantage of generating expected results even when the queries “graze” nearby paths

<pre align="center">
  <img src=".\Images\fcn_Path_findClosestPointsToTraversal_Ex2.png" alt="fcn_Path_findClosestPointsToTraversal example 2" width="400" height="300">
  <figcaption>The results are as expected even when the queries graze nearby paths.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

But this method gives unexpected results when the segment’s closest location is not actually on the segment.

<pre align="center">
  <img src=".\Images\fcn_Path_findClosestPointsToTraversal_Ex3.png" alt="fcn_Path_findClosestPointsToTraversal example 3" width="400" height="300">
  <figcaption>The results can be unexpected when the closest location is not on the segment.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

Generally, the “closest point” method gives expected results when applied to adjacent paths

<pre align="center">
  <img src=".\Images\fcn_Path_findClosestPointsToTraversal_Ex4.png" alt="fcn_Path_findClosestPointsToTraversal example 4" width="400" height="300">
  <figcaption>The results are generally as expected for adjacent paths.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

#### fcn_Path_findCenterlineVoteFromTraversalToTraversal

The function, fcn_Path_findCenterlineVoteFromTraversalToTraversal , finds the center projected from one traversal toward another. Given a "from" traversal and a "to" traversal, the method is to orthogonally project from the "from" traversal to find the distance to the "to" traversal at each station in the "from" traversal. For situations where the projection does not hit anything, the nearest neighbor is used that has a hit. The projection distances are then divided in half to find the apparent centerline measured via the "from" traversal. As well, the orthogonal unit vectors for each projection are returned. The function allows the user to specify the flag_rounding_type and search_radius.

<pre align="center">
  <img src=".\Images\fcn_Path_findCenterlineVoteFromTraversalToTraversal.png" alt="fcn_Path_findCenterlineVoteFromTraversalToTraversal picture" width="400" height="300">
  <figcaption>The function fcn_Path_findCenterlineVoteFromTraversalToTraversal finds the apparent centerline as measured from one traversal to another.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

#### fcn_Path_findCenterPathBetweenTwoPaths

The function, fcn_Path_findCenterPathBetweenTwoPaths, if given two paths, finds the path that is geometrically inbetween both.

The method is to orthogonally project from the first_path to find the distance to the second_path at each station in the first_path. For situations where the projection does not hit anything, the nearest neighbor is used that has a hit. The projection distances are then divided in half to find the apparent centerline measured via the first_path. The process is then repeated, projecting from the second_path to the first_path, again finding the centerline measured from the second_path. For each centerline point, the orthogonal vector is kept for that centerline point. The resulting points are then sorted using the points and the orthogonal vectors, taking the first point as the start point in either the first_path or second_path that has no point behind it as measured via a dot-product with the centerline vector. Every point thereafter is sorted by the projections to create a composite centerline.

<pre align="center">
  <img src=".\Images\fcn_Path_findCenterPathBetweenTwoPaths.png" alt="fcn_Path_findCenterPathBetweenTwoPaths picture" width="400" height="300">
  <figcaption>The function fcn_Path_findCenterPathBetweenTwoPaths finds center path between two paths.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

### 3D and Elevated Paths

What is an elevated path?

An elevated path is a set of [X Y Z] points as a N x 3 vector or array. These X Y Z rows denote the locations we are trying to follow, in 3D, which defines the elevated path. For example:

```MATLAB
    paths{1} = [
        8.1797    8.6006  0.1
        8.4101   15.8892  0.2
        10.0230   25.5102  -0.1
        10.4839   39.7959  0.3];
```

An elevated path type must have at least 2 rows so that at least one “path segment” can be defined.

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_addElevationToPath

fcn_Path_addElevationToPath adds elevation to a "path" by finding two nearest neighbors in an "elevated path" and interpolating their elevations

```MATLAB
%% BASIC example 1.3 - works
point = [0.5 0.2; 1.4 1.3]; % Define the query point as an XY
reference_elevated_path = [0 0 0.1; 0.25 0.2 0.2; 0.9 0.9 0.3; 1.1 1.1 0.4; 2.3 2.7 0.5]; % Define an XYZ path
fignum = 113; % Define the figure number
 
% Snap the point onto the path
elevated_path = fcn_Path_addElevationToPath(point, reference_elevated_path, fignum);

```

<pre align="center">
  <img src=".\Images\fcn_Path_addElevationToPath.png" alt="fcn_Path_addElevationToPath" width="400" height="300">
  <figcaption>The function fcn_Path_addElevationToPath adds elevation to a path from a nearby elevated path.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

### Coordinate Conversions for Paths

It is common that one needs to convert from one coordinate representation such as East-North-Up (ENU) which is a Cartesian frame, into path-relative coordinate systems such as Station-transverse-height (Sth) which are non-Cartesian. Several functions exist that can perform these conversions.

***

#### fcn_Path_convertXY2St

Given a referencePath (N x 2) and a set of XY_points (N x 2), the function fcn_Path_convertXY2St returns the Station-transverse coordinates that represent the XY points. Note: this function is essentially a streamlined version of fcn_Path_snapPointOntoNearestPath. For points snapped at verticies, the results may be a complex number where the real portion of the number is the distance along the flag_rounding_type projection vector, and the imaginary portion is the complex portion. The angle of the point relative to the vertex can be found using the complex vector angle.

If the path and points are 3D (N x 3), a third column gives the height above the path. By default, the closest place on the path is found as seen from above, on a map. Near bridges, where a path crosses over itself, add HeightMatching='full3D' at the end of the call to use the true 3D distance instead.

<pre align="center">
  <img src=".\Images\fcn_Path_convertXY2St.png" alt="fcn_Path_convertXY2St picture" width="400" height="300">
  <figcaption>The function fcn_Path_convertXY2St converts a path in XY coordinates (blue), measured relative to a reference path (red) into Station-transverse (St) coordinates.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

#### fcn_Path_convertSt2XY

Given a referencePath (N x 2) and a set of points in [S t] coordinates (M x 2), returns the XY coordinates of those points. For 3D paths (N x 3), the points can have a third column, h, the height above the path.

<pre align="center">
  <img src=".\Images\fcn_Path_convertSt2XY.png" alt="fcn_Path_convertSt2XY picture" width="400" height="300">
  <figcaption>The function fcn_Path_convertSt2XY converts a path in St coordinates (blue), measured relative to a reference path (red) into Cartesian XY coordinates.</figcaption>
  <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

<!-- USAGE EXAMPLES -->
## Usage
<!-- Use this space to show useful examples of how a project can be used.
Additional screenshots, code examples and demos work well in this space. You may
also link to more resources. -->

### General Usage

Each of the functions has an associated test script, using the convention

```sh
script_test_fcn_fcnname
```

where fcnname is the function name as listed above.

As well, each of the functions includes a well-documented header that explains inputs and outputs. These are supported by MATLAB's help style so that one can type:

```sh
help fcn_fcnname
```

for any function to view function details.

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

### Examples

1. Run the main script to set up the workspace and open the menu of demos:

   ```sh
   script_demo_Path
   ```

    Each demo shows one of the main functions of this code, step by step. To see most of the functions one after another, including many of the figures included here, run Examples/script_demo_Path_walkthrough.m afterward.

2. After running the main script to define the included directories for utility functions, one can then navigate to the Functions directory and run any of the functions or scripts there as well. All functions for this library are found in the Functions sub-folder, and each has an associated test script. Run any of the various test scripts, such as:

   ```sh
   script_test_fcn_Path_findProjectionHitOntoPath
   ```

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

<!-- LICENSE -->
## License

Distributed under the MIT License. See `LICENSE` for more information.

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

## Major release versions

This code is still in development (alpha testing). The notes of each release are in Documents/Documentation_Path_ReleaseNotes.md; the notes of the release in progress are at the top of script_demo_Path.m.

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

<!-- CONTACT -->
## Contact

Sean Brennan - <sbrennan@psu.edu>

Project Link: [https://github.com/ivsg-psu/PathPlanning_PathTools_PathClassLibrary](https://github.com/ivsg-psu/PathPlanning_PathTools_PathClassLibrary)

<a href="#pathplanning_pathtools_pathclasslibrary">Back to top</a>

***

<!-- MARKDOWN LINKS & IMAGES -->
<!-- https://www.markdownguide.org/basic-syntax/#reference-style-links -->