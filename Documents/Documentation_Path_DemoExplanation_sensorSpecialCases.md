# Demo: special cases of a sensor beam and a path

*Script `DemoScripts/script_demo_Path_sensorSpecialCases.m`; it shows `fcn_Path_findProjectionHitOntoPath`. Menu option 4 of `script_demo_Path`, right after the sensor beam demo. DRAFT, not yet seen by Sean.*

## How to run it

After `script_demo_Path` has run once (it sets the path), type:
```
script_demo_Path_sensorSpecialCases
```
To open it at a panel, for example panel 5:
```
demoStartPanel = 5; script_demo_Path_sensorSpecialCases
```

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 7 | The goal | |
| 2 of 7 | A path of 3 segments | Segments 1 and 2 are in a straight line; the corner is between 2 and 3 |
| 3 of 7 (3 steps) | A beam through a point of the path | Two segments share the point, so type 2 reports it twice. The first point of the path is on one segment only, so once |
| 4 of 7 (3 steps) | A beam that only just reaches the path, or misses it | Touching is a hit; 1 mm short, or 1 mm beside the path, is not |
| 5 of 7 (2 steps) | A beam that starts on the path | A hit at a distance of 0 m |
| 6 of 7 (3 steps) | A beam that runs along the path | Type 0 gives where they begin to overlap; type 2 where they begin and end, for each segment |
| 7 of 7 | The summary | |

## All the cases

| The beam | Type 0: first hit | Type 2: all hits |
|---|---|---|
| Through a point between two segments | that point, the earlier segment | that point twice, once per segment |
| Through the first point of the path | that point | that point |
| Ends exactly on the path | its end | its end |
| Ends 1 mm short, or runs 1 mm beside the path | `NaN` | `NaN` |
| Starts within a segment and leaves it | distance 0 | distance 0 |
| Starts on a corner and leaves it | distance 0 | distance 0 twice, once per segment |
| Comes from outside and ends within a segment, along it | where it reaches the path | that place, and the beam's end |
| Starts and ends within a segment, along it | distance 0 | distance 0, and the beam's end |
| Runs along two segments | where the overlap begins | the begin and the end of the overlap with each segment |

## The idea

Each segment of the path is checked on its own, and both of its end points belong to it. That one rule explains the repeated hits: a point shared by two segments is on both. To get places instead of hits, remove the repeats:

```
[distances, places] = fcn_Path_findProjectionHitOntoPath(pathXY, beamStart, beamEnd, 2, -1);
places = unique(places, 'rows');
```

## The last panel

![A beam through the corner of a path, with one star at the corner](../Images/DemoExplanation_sensorSpecialCases_lastPanel.png)

## Try this

- Turn a beam around (swap its start and end): the places stay the same, and the distances are measured from the other side.

## Where it is tested

`Functions/script_test_fcn_Path_findProjectionHitOntoPath.m`, and in more detail `Functions/script_test_fcn_Path_findSensorHitOnWall.m`.
