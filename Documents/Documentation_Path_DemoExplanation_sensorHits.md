# Demo: find where a sensor beam hits a path

*Script `DemoScripts/script_demo_Path_sensorHits.m`; it shows `fcn_Path_findProjectionHitOntoPath`. Menu option 3 of `script_demo_Path`. DRAFT, not yet seen by Sean.*

## How to run it

After `script_demo_Path` has run once (it sets the path), type:
```
script_demo_Path_sensorHits
```
To open it at a panel, for example panel 5:
```
demoStartPanel = 5; script_demo_Path_sensorHits
```

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 7 | The goal | |
| 2 of 7 | A path that zigzags, and a sensor with a 13 m beam | |
| 3 of 7 | Search type 0: the first hit | 2.60 m away, on segment 4, not segment 1 |
| 4 of 7 (4 steps) | Search type 2: all hits | 2.60, 6.50, 7.80 and 10.83 m |
| 5 of 7 | A beam that is too short | No hit is reported as NaN |
| 6 of 7 | Search type 1: the beam is extended | The same first hit is found |
| 7 of 7 | The summary | |

## The idea

This is the library's basic operation: many of its other functions are built on it. Each segment of the path is checked against the beam, and the search type says which crossings count.

```
[distance, location, pathSegment] = ...
    fcn_Path_findProjectionHitOntoPath(pathXY, beamStart, beamEnd, flag_search_type, -1);
```

## The last panel

![A beam from the sensor crossing the zigzag path four times, each hit marked with its distance](../Images/DemoExplanation_sensorHits_lastPanel.png)

## Try this

- Point the short beam away from the path (`shortBeamEnd = [-0.6 -1.44]`): type 1 finds the hit behind the sensor, with a negative distance.

## Where it is tested

`Functions/script_test_fcn_Path_findProjectionHitOntoPath.m`.
