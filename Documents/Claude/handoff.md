# Handoff — 2026-12-25
Was doing: unattended work for the night (D005): W008 (corner cut) and W009 (template v1.10, six draft demos).
Branch: claude/2026-12-24-snap-3d, pushed; commits: see git log. It holds W007 (3D paths), W008 and W009. The first batch is in main (pull request 5).
Files touched (uncommitted): none
Running now: nothing
Next step: Sean watches the demos (T001, in Documents/Documentation_PathClassLibrary_templateReview.md), answers Q011, and merges.
Open questions: Q002 axes, Q004 OLD_CODE_TO_ADD, Q011 the averaging function's zero outputs (full text in work_queue.md)
Waiting on the user: T001, the merge, then a release: other repos get these fixes only through a release.
Gotchas found this session: the demo's installer replaces the DebugTools copy in Utilities/ with the newest release; it is now DebugTools_2026_12_24.
How it was tested: see "How it was checked" in the review page. Test runner (not in git): Project_PathClassLibrary\scratch\claudeRun_fullSuite.m, one MATLAB, about 10 minutes.
The demos are made from Project_PathClassLibrary\scratch\demoParts by claudeRun_makeDemos.m. From now on, edit the files in DemoScripts directly.
Commit message ready: none
Context not carried over: none
