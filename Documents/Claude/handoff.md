# Handoff — 2026-12-26
Was doing: the release audit (W011) and Sean's second round of demo comments (W009). Sean merged them (pull request 7, commit 862ec7f) and published the release PathClass_v2026_12_26. The released files are the same as the tested ones (commit 71ee2c5).
Sean passed the demos on 2026-12-26 (T001c), so the draft marks are off and W009 is finished. No card is open.
Branch: claude/2026-12-26-after-release, from main: comments, documents and records only, no code. Not merged; it can wait for the next batch.
Files touched (uncommitted): see git status
Running now: nothing
Next step: Sean chooses the next work; the to-do list in script_demo_Path.m and Q004 are the candidates.
Open questions: Q002 axes, Q004 OLD_CODE_TO_ADD; Q011 was done as option A by Claude (full text in work_queue.md)
Waiting on the user: the open questions above.
Not checked for the release: the template's release check (fcn_DebugTools_testRepoForRelease), MATLAB releases other than R2025b, Mac and Linux.
Gotchas found this session: a demo's number in the menu changes when a demo is put in before it; its explanation file names the number too.
How it was tested: Project_PathClassLibrary\scratch\claudeRun_part1.m to part3.m run the full suite in three hidden MATLABs at the same time (about 3 minutes); part4 repeats the mechanical audit, plays all demos, and runs the walk-through. newTests.txt holds the new test cases; claudeRun_oldnew2.m runs them on the functions of commit 1908d09.
Commit message ready: none
Context not carried over: none
