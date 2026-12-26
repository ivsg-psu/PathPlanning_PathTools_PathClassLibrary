# Handoff — 2026-12-26
Was doing: bringing four functions of a student thesis into the library (W014, D008): fcn_Path_branchingPointOfPaths, fcn_Path_obtainPVIPs, fcn_Path_calculateDecisionPoint, fcn_Path_calculatePathOffsets. Done, with tests, README sections and a comparison with the thesis code: Documents/Documentation_PathClassLibrary_laneChange.md. Earlier on the same branch, after the release PathClass_v2026_12_26: draft marks off the demos, a README chapter on the path functions, and B007 (the variance band plot) fixed.
Branch: claude/2026-12-26-after-release, from main. Not merged.
Files touched (uncommitted): see git status
Running now: nothing
Since then: demo 8 of the menu, script_demo_Path_decisionPoint (W015), passed by Sean (T003).
Next step: Sean merges and publishes the release PathClass_v2026_12_26b (W017); its checks are in work_queue.md, Item notes. If the release gets another name, change it in script_demo_Path.m and Documents/Documentation_Path_ReleaseNotes.md. Then check with gh release list --limit 3, and start a new branch from main. The thesis data are a someday item (W016). The lane-change method itself is still only a script in OLD_CODE_TO_ADD.
Merge: MRG11 is the current request; MRG10 and older ones are out of date.
Open questions: none
Waiting on the user: the merge and the release. The new functions and the fix of B007 reach other repos only with a next release.
Not checked: real drives; MATLAB releases other than R2025b, Mac and Linux.
Gotchas found this session: the release check runs each section of a test script by itself, so a section must set up its own data. The check skips Functions/DEPRECATED. Look at the pictures: B007 was found in one, and no test checks how a plot looks.
How it was tested: in Project_PathClassLibrary\scratch: claudeRun_forks.m runs the thesis code and a draft of the new code on seven forks; claudeRun_forkTests.m runs the tests of the four functions section by section; claudeRun_readme.m checks the README's examples; claudeRun_part1.m to part3.m run the full suite in three hidden MATLABs; claudeRun_releaseCheck.m runs the release check (4 minutes).
Commit message ready: none
Context not carried over: none
