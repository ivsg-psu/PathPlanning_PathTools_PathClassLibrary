# Demo: snap to the right level at a bridge

*Script `DemoScripts/script_demo_Path_bridge3D.m`; it shows the `HeightMatching` option of `fcn_Path_snapPointToPathViaVectors`. Menu option 7 of `script_demo_Path`. DRAFT, not yet seen by Sean.*

## How to run it

After `script_demo_Path` has run once (it sets the path), type:
```
script_demo_Path_bridge3D
```
To open it at a panel, for example panel 4:
```
demoStartPanel = 4; script_demo_Path_bridge3D
```

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 6 | The goal | |
| 2 of 6 | A road that climbs a loop and crosses above itself, 6 m up, with a car on the bridge | The grey line is the road's shadow on the ground |
| 3 of 6 (2 steps) | The whole road from above, then the crossing up close | On the map, the ground road is 0.5 m from the car, the bridge 1.5 m |
| 4 of 6 | Matched from above (the default) | The arrow leads from the car to the ground, at the wrong station |
| 5 of 6 | Matched in full 3D | The arrow leads to the bridge |
| 6 of 6 | The summary | |

## The idea

From above, height is ignored while looking for the closest place, and read from the path afterward. That suits roads, where a height error should not shift the station. Where a road crosses over itself, only the true 3D distance can tell the levels apart.

```
placeXYZ = fcn_Path_snapPointToPathViaVectors(carXYZ, roadXYZ);
placeXYZ = fcn_Path_snapPointToPathViaVectors(carXYZ, roadXYZ, HeightMatching='full3D');
```
`fcn_Path_convertXY2St` has the same option.

## The last panel

![A road looping up to a bridge over itself, with a car on the bridge matched to the ground in red and to the bridge in green](../Images/DemoExplanation_bridge3D_lastPanel.png)

## Try this

- Move the car to `[-4.2 0 6]`, almost on the bridge's centerline: both ways now agree.
- Lower the car to `[-5.5 0 1]`: full 3D now puts it on the ground.

## Where it is tested

`Functions/script_test_fcn_Path_snapPointToPathViaVectors.m`, cases 90001 to 90005.
