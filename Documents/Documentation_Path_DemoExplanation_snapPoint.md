# Demo: find the place on a path closest to a point

*Script `DemoScripts/script_demo_Path_snapPoint.m`; it shows `fcn_Path_snapPointToPathViaVectors`. Menu option 1 of `script_demo_Path`. DRAFT, not yet seen by Sean.*

## How to run it

After `script_demo_Path` has run once (it sets the path), type:
```
script_demo_Path_snapPoint
```
To open it at a panel, for example panel 4:
```
demoStartPanel = 4; script_demo_Path_snapPoint
```

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 5 | The goal | |
| 2 of 5 | A path of 3 segments, and three points | Q1 is beside a segment, Q2 outside a corner, Q3 before the start |
| 3 of 5 (3 steps) | The closest place to each point | Station is the distance along the path; offset is the distance to the side, left is positive |
| 4 of 5 (3 steps) | Three ways to measure "sideways" at the corner | The place is the same; only how the distance is split changes |
| 5 of 5 | The summary | Q3 has a negative station |

## The idea

Beside a segment, the closest place is straight across from the point. Outside a corner, no segment is straight across, so the corner itself is closest, and "sideways" could follow the segment before it, the one after it, or their average. The distance is then given in two parts: sideways (real) and left over (imaginary).

```
[placeXY, station, ~, ~, ~, offset, leftOver] = ...
    fcn_Path_snapPointToPathViaVectors(pointXY, pathXY, flag_rounding_type, -1);
```

## The last panel

![The path with three points, each joined to its closest place, with its station and offset](../Images/DemoExplanation_snapPoint_lastPanel.png)

## Try this

- Move Q1 to `[2 0]`, on the path: its offset is 0.
- Put a point inside the bend, at `[4 2]`: two segments compete, and the nearer one wins.

## Where it is tested

`Functions/script_test_fcn_Path_snapPointToPathViaVectors.m`.
