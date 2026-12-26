# Review: PathClassLibrary moved to IVSG template v1.10

*For Sean Brennan. Written unattended by Claude, 2026-12-25. Approved to start by Sean on 2026-12-25 (Q010 A); nothing here is merged until Sean has reviewed it.*

## Review now

**Nothing left to review.** Sean, 2026-12-26 4:15 AM, on T001c: "Sean reviewed the demos, especially 1, 2 and 7. And all look good. Pass". The move is merged and released (`PathClass_v2026_12_26`), Q011 was done as option A, and the draft marks are off. What follows is the record.

**T001: watch the six draft demos** (about 10 minutes). In MATLAB, from the repo's folder, type `script_demo_Path`; its menu opens. Please judge:
- Is each story clear, and in the right order?
- Is the pace right?
- Do the colors and labels read well on screen? Claude has seen only still pictures, not the demos playing on a screen.
- Is a demo missing, or one too many?

**Sean's comments on T001, round 1 (2026-12-25 3:04 PM), and what Claude does about each:**

| Demo | Sean's words | Change | Done |
|---|---|---|---|
| 1, 2, 3, 4 | "Avoid using dotted lines" | Every line is solid; color and width tell lines apart | yes |
| 1 | "should we show other methods to snap to the path, e.g. orthogonal to nearest with real and imaginary components? Panels that expose other options might better show that there is no 'right' answer." | New panels: why a corner has no single answer; the four `flag_rounding_type` choices, each with its real and imaginary parts as arrows; the four side by side; and how choice 4 differs beside a segment | yes |
| 6 | "can we change the view angle of the 3D curve a bit?" The crossing was hidden behind the "matched from above" line | View close to the one in Sean's picture: X nearly straight across, seen from slightly to the left | yes |
| 6 | "arrows on the line segment from the query point (the car) to each location might better illustrate the from/to directionality" | Arrows from the car to each matched place; the same in demo 1 | yes |

**T001b: watch the changed demos again:** 1 (mostly new), 6, and a glance at 2, 3 and 4. To open demo 1 at its new part: `demoStartPanel = 4; script_demo_Path_snapPoint`. Is it clear that there is no single right answer at a corner? Are panels 4 to 7 too many?

**Sean's comments on T001b, round 2 (2026-12-26 12:11 AM), and what Claude does about each:**

| Demo | Sean's words | Change | Done |
|---|---|---|---|
| 1, panel 5 step 4 and panel 7 step 2 | "show, in light grey, a series of arrows along both segments showing how the direction 'turns' gradually such that the red arrow has no imaginary component" | Light grey arrows along both segments, at the directions choice 4 uses | yes |
| 1 | "Sean's intuition - not verified - is that the resulting effect is similar to B-spline or P-spline" | Measured: nearly the same as a quadratic B-spline for gentle turns between segments of equal length. Numbers in `Documentation_Path_DemoExplanation_snapPoint.md`, "The idea" | yes |
| 2, panels 3 and 4 | "these same 3 points are missing. It would be good to plot them in this figure also so that user can see 1:1 correspondence" | The same 3 points, named A, B and C, with the same colors and labels in both panels | yes |
| 2, panel 4 | "be explicit in labels: 'Station, S [m]' and 'Transverse offset, t [m], left is positive'" | Those labels | yes |
| 3 | "special cases are not discussed ... might best fit within another demo immediately after Demo 3" | A new demo 4: beam through a point, into a segment, starting in a segment, and similar cases. The later demos move up by one | yes |
| 6 (now 7), panel 3 | "show a more zoomed out view ... since curved 'clover' type offramp-to-onramp area was not shown" | Two steps: the whole road from above with a box around the crossing, then the close-up | yes |

**T001c: watch the panels in that table.** Is the new demo 4 clear, and are its 11 cases too many?

**One decision, Q011:** `fcn_Path_findAveragePath` always returns zeros for three of its outputs (bug B005). The question is in `Documents/Claude/work_queue.md`.

## The demos

| # | Demo | Its last panel |
|---|---|---|
| 1 | Snap points onto a path | ![Three points joined to their closest places on a path](../Images/DemoExplanation_snapPoint_lastPanel.png) |
| 2 | Describe points by station and offset, and back | ![A car's weaving track along a curved road](../Images/DemoExplanation_stationCoordinates_lastPanel.png) |
| 3 | Find where a sensor beam hits a path | ![A beam that hits a zigzag path four times](../Images/DemoExplanation_sensorHits_lastPanel.png) |
| 4 | Special cases of a sensor beam and a path | ![A beam through the corner of a path](../Images/DemoExplanation_sensorSpecialCases_lastPanel.png) |
| 5 | Offset a path sideways, and remove the loops | ![Five paths beside a curved path](../Images/DemoExplanation_offsetPaths_lastPanel.png) |
| 6 | Average several drives of the same route | ![Three drives of a looping route and their average](../Images/DemoExplanation_averagePath_lastPanel.png) |
| 7 | Snap to the right level at a bridge | ![A car on a bridge, matched to the ground and to the bridge](../Images/DemoExplanation_bridge3D_lastPanel.png) |

The pictures are made hidden, from the plot only: the text at the top and the buttons are not in them.

## Change list (written before the work)

The repo starts from the 2025 "autoInstall" style, with no template version line. It goes straight to template v1.10.

| # | File | Change | Why | Template step |
|---|---|---|---|---|
| 1 | `script_demo_Path.m` | New header, settings, installer section, demo menu, and the IVSG BOOTSTRAP v1.8 block copied verbatim | MUST 6 | v1.3 to v1.8 |
| 2 | `script_demo_Path.m` | GPSClass is no longer installed | Sean, Q003 A | v1.3 |
| 3 | `Examples/script_demo_Path_walkthrough.m` (new) | The old demo's examples, kept word for word | Nothing is lost while the new demos are drafts | v1.6 |
| 4 | `Documents/Documentation_Path_ReleaseNotes.md` (new) | The history of past releases, moved word for word out of the demo | The demo keeps one line per release | "Making a release" |
| 5 | `Functions/fcn_Path_demoPanels.m`, `fcn_Path_demoMenu.m`, `fcn_Path_demoIcon.m` and their tests (new) | Copied from the template, renamed | The demo player and menu | v1.6 to v1.10 |
| 6 | `DemoScripts/` (new) | Six short demos, marked "draft, not yet seen by Sean" | Show what the library does | v1.4, v1.6 |
| 7 | `Documents/Documentation_Path_DemoExplanation_*.md`, `Images/DemoExplanation_*` (new) | One explanation and one picture per demo | Rule for demos | v1.6 |
| 8 | `Installer/fcn_DebugTools_autoInstallRepos.m` | The template's copy | Goes with the bootstrap | v1.8 |
| 9 | `.gitignore`, `Images/README_IMAGES.md` | Menu memory file ignored; rules for images | | v1.4, v1.6 |
| 10 | `README.md` | Folders, dependencies, install and demo steps | Match the new setup; layout and voice stay | v1.4 |

## How it was checked

All hidden, in a separate MATLAB R2025b, on 2026-12-25:
- **Main demo, as a new user runs it:** it installed DebugTools_2026_12_24 from GitHub, removed the 2025 copy, opened its menu, and played all six demos without an error.
- **All 60 test scripts pass** with the new DebugTools: 48 in `Functions/`, 12 in `Functions/DEPRECATED/`.
- **The bootstrap block** equals the template's, character by character (line ends aside).
- **The old examples** are in the walk-through word for word, and it runs to its end.
- **Every panel of every demo** was drawn and its text read. Claude looked at pictures of 11 of the 34 panels, and fixed the faults it saw (overlapping labels, offsets on the wrong side of the curve, wrong distances in the averaging demo).

**Not checked**
- How the demos look and feel on a screen (T001).
- The demo's release check, `fcn_DebugTools_testRepoForRelease`: for a release only.
- MATLAB releases other than R2025b, and Mac or Linux.

**Not changed, on purpose**
- No existing function changes its name, inputs or outputs.
- `dependencies.json` keeps DebugTools: almost every function uses its input checks. Replacing about 60 functions' checks is a separate job.
- The older functions and tests are not restyled. Only the files listed are touched.
- `OLD_CODE_TO_ADD/`, `Functions/DEPRECATED/` and `Examples/` stay as they are (Q004 A: kept for now).
