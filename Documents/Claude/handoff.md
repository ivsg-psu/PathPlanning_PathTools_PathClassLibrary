# Handoff — 2026-12-25
Was doing: changing the demos after Sean's comments of 2026-12-25 3:04 PM (T001 round 1, W009). The comments, the plan and what is done: the table at the top of Documents/Documentation_PathClassLibrary_templateReview.md.
Branch: claude/2026-12-25-demo-review, from main. The night's work (W007 to W009) is in main (pull request 6).
All its rows are done, played hidden, and seen in pictures.
Files touched (uncommitted): none
Running now: nothing
Next step: Sean watches demos 1, 2, 3, 4 and 6 again (T001b), then merges. When he is content, take the "DRAFT" marks out of DemoScripts and the explanation files.
Open questions: Q002 axes, Q004 OLD_CODE_TO_ADD, Q011 the averaging function's zero outputs (full text in work_queue.md)
Waiting on the user: Q011, and a release: other repos get the merged fixes only through a release.
Gotchas found this session: the demo's installer replaces the DebugTools copy in Utilities/ with the newest release; it is now DebugTools_2026_12_24.
How it was tested: see "How it was checked" in the review page. Test runner (not in git): Project_PathClassLibrary\scratch\claudeRun_fullSuite.m, one MATLAB, about 10 minutes.
To change a demo, edit its file in DemoScripts directly; Project_PathClassLibrary\scratch\demoParts is out of date. claudeRun_review1.m there plays the changed demos and pictures every panel (for demo 1 it first copies in snapPoint_new.txt: take that step out before editing demo 1).
Commit message ready: none
Context not carried over: none
