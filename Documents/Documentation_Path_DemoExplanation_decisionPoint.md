# Demo: where a driver must choose between two routes

*Script `DemoScripts/script_demo_Path_decisionPoint.m`; it shows `fcn_Path_branchingPointOfPaths`, `fcn_Path_obtainPVIPs` and `fcn_Path_calculateDecisionPoint`. Menu option 8 of `script_demo_Path`. DRAFT, not yet seen by Sean.*

## How to run it

After `script_demo_Path` has run once (it sets the path), type:
```
script_demo_Path_decisionPoint
```
To open it at a panel, for example panel 5:
```
demoStartPanel = 5; script_demo_Path_decisionPoint
```

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 9 | The goal | |
| 2 of 9 | Eight drives of each route. Route 2 starts to turn away at X = 100 | For a while after X = 100, nobody could tell the drives apart. Y is stretched |
| 3 of 9 | The average of each route, with a band of 1 standard deviation of its drives | The bands overlap where the routes are alike |
| 4 of 9 | The branching point: the gap between the averages reaches 1.5 m | It does not depend on how much the drives vary |
| 5 of 9 (3 steps) | Bands of 1, 3 and 5 standard deviations, and where each pair stops overlapping: a PVIP | Wider bands stop overlapping later |
| 6 of 9 (2 steps) | The place of each PVIP against the width of its band, then a straight line through them | Followed back to a band of no width, the line gives the decision point. The PVIPs do not lie exactly on the line: it is an estimate |
| 7 of 9 | The decision point, back on the road | It is before the branching point, and after the place where route 2 starts to turn |
| 8 of 9 | The same routes, with drives that vary half as much | The decision point moves toward the start of the turn |
| 9 of 9 | The summary | |

## The idea

When two routes split gently, the first small difference between them says nothing: drivers of one route vary by more than that. The decision point is an estimate of where the choice begins to show, given how much drivers vary. The method comes from an earlier student thesis; `Documents/Documentation_PathClassLibrary_laneChange.md` compares it with the thesis code.

```
[decisionPoint, metersPerSigma, branchingPoint] = fcn_Path_calculateDecisionPoint( ...
    averageRoute1, sigma1, averageRoute2, sigma2);
```

The drives in this demo are made up. For real ones, average them with `fcn_Path_findAveragePath`; the standard deviation of its distances, across the drives, gives `sigma1` and `sigma2`.

## The last panel

![Two routes that split, with the decision point as a star, the branching point as a circle, and the PVIPs as dots between the routes](../Images/DemoExplanation_decisionPoint_lastPanel.png)

## Try this

- Make the drivers less careful: change `1.2*(ith_drive` to `3*(ith_drive`. The decision point moves further along the road.
- Make the turn sharper: change `.^2/400` to `.^2/100`. The branching point and the decision point both move toward X = 100.

## Where it is tested

`Functions/script_test_fcn_Path_branchingPointOfPaths.m`, `Functions/script_test_fcn_Path_obtainPVIPs.m` and `Functions/script_test_fcn_Path_calculateDecisionPoint.m`.
