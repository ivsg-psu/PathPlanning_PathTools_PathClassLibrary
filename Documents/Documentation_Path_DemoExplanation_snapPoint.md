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
| 1 of 8 | The goal | |
| 2 of 8 | A path of 3 segments, and three points | Q1 is beside a segment, Q2 outside a corner, Q3 before the start |
| 3 of 8 (3 steps) | An arrow from each point to its closest place | Station is the distance along the path, negative for Q3; offset is the distance to the side, left is positive |
| 4 of 8 | The gap outside the corner | Q2 is not straight across from either segment, so its offset has no single right answer |
| 5 of 8 (4 steps) | The four choices of `flag_rounding_type` for Q2 | Red is the sideways part (real), purple the part left over (imaginary) |
| 6 of 8 | The four choices side by side | 1 to 3 use the corner; 4 uses another place, and has nothing left over |
| 7 of 8 (2 steps) | The choices for a point beside a segment | 1 to 3 agree; 4 leans, since its direction already turns toward the corner |
| 8 of 8 | The summary | Pick one choice, and use it for the whole job |

## The idea

Beside a segment, the closest place is straight across from the point. Outside a corner, no segment is straight across. The corner itself is closest, and "sideways" could follow the segment before it (1), the one after it (2), or their average (3). The distance is then given in two parts: sideways (real) and left over (imaginary). Choice 4 works differently: its sideways direction turns gradually along the path, and the point goes to the place whose direction points at it. That is usually not the nearest place, but the direction never jumps.

```
[placeXY, station, ~, ~, ~, offset, leftOver] = ...
    fcn_Path_snapPointToPathViaVectors(pointXY, pathXY, flag_rounding_type, -1);
```

## The last panel

![The path with three points, and an arrow from each to its closest place](../Images/DemoExplanation_snapPoint_lastPanel.png)

## Try this

- Move Q1 to `[2 0]`, on the path: its offset is 0.
- Put a point inside the bend, at `[4 2]`: two segments compete, and the nearer one wins.

## Where it is tested

`Functions/script_test_fcn_Path_snapPointToPathViaVectors.m`.
