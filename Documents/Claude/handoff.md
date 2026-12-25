# Handoff — 2026-12-25
Was doing: W007, 3D paths in snapping and the St conversions (D004). Done and tested.
Branch: claude/2026-12-24-snap-3d, pushed; commits: see git log. The first batch is merged into main (pull request 5).
Files touched (uncommitted): none
Running now: nothing
Next step: Sean merges the branch. Then W008, cutting a path at a corner (B004): a one-line fix with a test.
Open questions: Q002 axes, Q003 GPSClass download, Q004 OLD_CODE_TO_ADD (full text in work_queue.md)
Waiting on the user: the merge, and those answers
Gotchas found this session: other repos get these fixes only through a release, not from main.
How it was tested: all 45 test scripts pass in a separate hidden MATLAB with DebugTools_v2025_06_24, as do the 3 tests in DEPRECATED that use snapping, and the demo from its first example on. The demo's installer part was not run, since it downloads libraries and replaces Utilities/.
Test runners (not in git): Project_PathClassLibrary\scratch\claudeRun_group1.m to claudeRun_group3.m, about 3 minutes side by side.
Commit message ready: none
Context not carried over: none
