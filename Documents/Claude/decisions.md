# Decisions: PathClassLibrary
<!-- Kit v0.9. Append-only: add entries at the bottom; never edit an old one. To change a decision, add a new entry that says "supersedes D###". Decisions in the words of the person who made them. -->

## Entry format

```
## D### · YYYY-MM-DD HH:MM ET · <who decided>
<What was decided.>  ← <Q-ID or S-ID it answers, if any>
Why: <reason>
Affects: <W-IDs, files, skills>
```

---

## D001 · 2026-12-24 · Sean Brennan (sbrennan@psu.edu)
Set up this repo from Claude_BrennanStarterKit with profiles core, matlab.
Why: uniform behavior across projects.
Affects: CLAUDE.md, .claude/, Documents/Claude/.

## D002 · 2026-12-24, by 11:00 PM ET · Sean Brennan (relayed by the Kit's session, its Q318; not said in this repo's chat)
The three goals G1 to G3 are right. First job "test, then fix": W001 first, then W002, W004, W005 and W003. No function is renamed and no input or output changes until RepoCensus lists the callers in other repos.  ← Q001
Why: not given.
Affects: G1 to G3, W001 to W006.

## D003 · 2026-12-24, between 11:08 and 11:15 PM ET · Sean Brennan (clicked in this repo's chat)
Rounding option 4: "Write it fully".  ← Q005
Snapping onto sloped 3D paths: fix it now, on its own branch after this merge.  ← Q006
License: "(A) Year is 2026 (current), and copyright holder is Sean Brennan", that is, MIT.  ← Q007
Why: not given.
Affects: W004, W007, LICENSE, Functions/fcn_Path_snapPointToPathViaVectors.m.
