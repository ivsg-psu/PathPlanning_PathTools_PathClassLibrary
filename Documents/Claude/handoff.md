# Handoff — 2026-12-24
Was doing: the first batch, "test, then fix" (D002). W001, W002, W003 and W005 are done; W004 is confirmed as a bug and waits for a choice.
Branch: claude/2026-12-24-kit-add (kit files and this batch together); commits: see git log.
Files touched (uncommitted): none
Running now: nothing
Next step: Sean merges the branch, and answers Q005 (option 4), Q006 (3D snapping), Q007 (license). Then W004.
Open questions: Q002 to Q007, full text in work_queue.md
Waiting on the user: the merge, and those answers
Waiting on RepoCensus: REQ_PathClassLibrary_W006, the list of callers in other repos
Gotchas found this session: a test that is switched off passes without running anything, and it hid a function that did not run (B002).
How it was tested: all 45 test scripts pass, before and after, in a separate hidden MATLAB with DebugTools_v2025_06_24. The demo ran from its first example on. Its installer part was not run, since it downloads libraries and replaces Utilities/.
Test runners (not in git): Project_PathClassLibrary\scratch\claudeRun_group1.m to claudeRun_group3.m, about 2 minutes side by side.
Commit message ready: none
Context not carried over: none
