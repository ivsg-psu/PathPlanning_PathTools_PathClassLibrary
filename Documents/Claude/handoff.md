# Handoff — 2026-12-26
Was doing: the release audit (W011) and Sean's second round of demo comments (W009). Sean merged them (pull request 7, commit 862ec7f) and published the release PathClass_v2026_12_26. The released files are the same as the tested ones (commit 71ee2c5).
Branch: claude/2026-12-26-after-release, from main; it holds only these records so far. No merge is needed for records alone: they go along with the next batch.
Files touched (uncommitted): see git status
Running now: nothing
Next step: when Sean is content with the demos (T001c), take the "DRAFT" marks out of DemoScripts, the explanation files, script_demo_Path.m and CLAUDE.md, on this branch.
Open questions: Q002 axes, Q004 OLD_CODE_TO_ADD; Q011 was done as option A by Claude (full text in work_queue.md)
Waiting on the user: T001c.
Not checked for the release: the template's release check (fcn_DebugTools_testRepoForRelease), the seven-row menu on a screen, MATLAB releases other than R2025b, Mac and Linux.
Gotchas found this session: a demo's number in the menu changes when a demo is put in before it; its explanation file names the number too.
How it was tested: Project_PathClassLibrary\scratch\claudeRun_part1.m to part3.m run the full suite in three hidden MATLABs at the same time (about 3 minutes); part4 repeats the mechanical audit, plays all demos, and runs the walk-through. newTests.txt holds the new test cases; claudeRun_oldnew2.m runs them on the functions of commit 1908d09.
Commit message ready: none
Context not carried over: none
