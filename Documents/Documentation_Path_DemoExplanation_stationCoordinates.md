# Demo: describe points by station and offset, and back

*Script `DemoScripts/script_demo_Path_stationCoordinates.m`; it shows `fcn_Path_convertXY2St` and `fcn_Path_convertSt2XY`. Menu option 2 of `script_demo_Path`. DRAFT, not yet seen by Sean.*

## How to run it

After `script_demo_Path` has run once (it sets the path), type:
```
script_demo_Path_stationCoordinates
```
To open it at a panel, for example panel 4:
```
demoStartPanel = 4; script_demo_Path_stationCoordinates
```

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 6 | The goal | |
| 2 of 6 | A road with a curve, and a car that weaves about its centerline | |
| 3 of 6 (3 steps) | Station S and offset t of three car positions | Left of the direction of travel is positive |
| 4 of 6 | The same track, drawn as transverse offset t against station S | The road's curve is gone; only the weaving is left. A, B and C are the three positions of panel 3 |
| 5 of 6 | The track turned back into XY | It lies on the original |
| 6 of 6 | The summary | |

## The idea

A road's shape hides what a driver does. Measuring each position along the road (station) and to its side (offset) removes the shape. The two functions undo each other, as long as both use the same `flag_rounding_type`.

```
carSt  = fcn_Path_convertXY2St(roadXY, carXY, flag_rounding_type, -1);
backXY = fcn_Path_convertSt2XY(roadXY, carSt, flag_rounding_type, -1);
```

## The last panel

![The road's centerline, the car's weaving track, and circles where the track was turned back into XY](../Images/DemoExplanation_stationCoordinates_lastPanel.png)

## Try this

- Make the car weave more: change `2.5*sin(carStations/8)` to `5*sin(carStations/8)`.
- Use `flag_rounding_type = 1` in the first call only: the way back no longer lands on the track near the corners.

## Where it is tested

`Functions/script_test_fcn_Path_convertXY2St.m` and `Functions/script_test_fcn_Path_convertSt2XY.m`.
