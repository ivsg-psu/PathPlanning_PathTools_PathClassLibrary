# Demo: offset a path sideways, and remove the loops

*Script `DemoScripts/script_demo_Path_offsetPaths.m`; it shows `fcn_Path_fillOffsetPathsAboutPath` and `fcn_Path_removePinchPointInPath`. Menu option 4 of `script_demo_Path`. DRAFT, not yet seen by Sean.*

## How to run it

After `script_demo_Path` has run once (it sets the path), type:
```
script_demo_Path_offsetPaths
```
To open it at a panel, for example panel 4:
```
demoStartPanel = 4; script_demo_Path_offsetPaths
```

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 5 | The goal | |
| 2 of 5 | A path with a tight curve | The green square is its start |
| 3 of 5 (5 steps) | Paths 2, 4, 6, 8 and 10 m to its left | On the inside of the curve, the far ones cross themselves |
| 4 of 5 | The loops cut out | The dotted red parts are what was removed |
| 5 of 5 | The summary | |

## The idea

Each point of the path is moved sideways by the offset. Where the offset is larger than the curve's radius, the moved points pass each other and the new path loops. Removing the "pinch point" jumps from the first crossing to where the path comes back to it.

```
offsetPaths = fcn_Path_fillOffsetPathsAboutPath(pathXY, offsets, flag_rounding_type, -1);
fixedPath   = fcn_Path_removePinchPointInPath(offsetPaths{1}, -1);
```

## The last panel

![A curved path and five paths beside it on the inside of the curve, without loops](../Images/DemoExplanation_offsetPaths_lastPanel.png)

## Try this

- Use negative offsets, `offsets = -(2:2:10)'`: the paths go to the outside of the curve, and none crosses itself.

## Where it is tested

`Functions/script_test_fcn_Path_fillOffsetPathsAboutPath.m` and `Functions/script_test_fcn_Path_removePinchPointInPath.m`.
