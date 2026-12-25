# Review: PathClassLibrary moved to IVSG template v1.10

*For Sean Brennan. Written unattended by Claude, 2026-12-25. Approved to start by Sean on 2026-12-25 (Q010 A); nothing here is merged until Sean has reviewed it.*

## Review now

**T001: watch the six draft demos** (about 10 minutes). In MATLAB, from the repo's folder, type `script_demo_Path`; its menu opens. Please judge:
- Is each story clear, and in the right order?
- Is the pace right?
- Do the colors and labels read well on screen? Claude has seen only still pictures, not the demos playing on a screen.
- Is a demo missing, or one too many?

**One decision, Q011:** `fcn_Path_findAveragePath` always returns zeros for three of its outputs (bug B005). The question is in `Documents/Claude/work_queue.md`.

## The demos

| # | Demo | Its last panel |
|---|---|---|
| 1 | Snap points onto a path | ![Three points joined to their closest places on a path](../Images/DemoExplanation_snapPoint_lastPanel.png) |
| 2 | Describe points by station and offset, and back | ![A car's weaving track along a curved road](../Images/DemoExplanation_stationCoordinates_lastPanel.png) |
| 3 | Find where a sensor beam hits a path | ![A beam that hits a zigzag path four times](../Images/DemoExplanation_sensorHits_lastPanel.png) |
| 4 | Offset a path sideways, and remove the loops | ![Five paths beside a curved path](../Images/DemoExplanation_offsetPaths_lastPanel.png) |
| 5 | Average several drives of the same route | ![Three drives of a looping route and their average](../Images/DemoExplanation_averagePath_lastPanel.png) |
| 6 | Snap to the right level at a bridge | ![A car on a bridge, matched to the ground and to the bridge](../Images/DemoExplanation_bridge3D_lastPanel.png) |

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
- `OLD_CODE_TO_ADD/`, `Functions/DEPRECATED/` and `Examples/` stay as they are (Q004 is open).
