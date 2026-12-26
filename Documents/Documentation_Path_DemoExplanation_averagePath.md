# Demo: average several drives of the same route

*Script `DemoScripts/script_demo_Path_averagePath.m`; it shows `fcn_Path_findAveragePath`. Menu option 6 of `script_demo_Path`. DRAFT, not yet seen by Sean.*

## How to run it

After `script_demo_Path` has run once (it sets the path), type:
```
script_demo_Path_averagePath
```
To open it at a panel, for example panel 4:
```
demoStartPanel = 4; script_demo_Path_averagePath
```

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 5 | The goal | |
| 2 of 5 (3 steps) | Three drives of one route | They have different numbers of points, and the route crosses itself |
| 3 of 5 | The average path | It has a point every meter |
| 4 of 5 | Each drive's distance from the average, along the route | Drive 3 strays furthest, almost 5 m |
| 5 of 5 | The summary | |

## The idea

The paths are compared straight sideways from each other, and each is moved toward the others, again and again, until they agree. The distances in panel 4 are the function's fourth output, one column per drive. A drive is searched for up to 10 meters to each side of the average; where none is found, the distance is `NaN`.

```
[averageXY, closestXs, closestYs, closestDistances] = ...
    fcn_Path_findAveragePath(drives, stationInterval, [], [], [], -1);
```

## The last panel

![Three drives of a looping route in three colors, and their average in black](../Images/DemoExplanation_averagePath_lastPanel.png)

## Try this

- Set `stationInterval = 5`: the average has fewer points and cuts the corners a little.

## Where it is tested

`Functions/script_test_fcn_Path_findAveragePath.m`.
