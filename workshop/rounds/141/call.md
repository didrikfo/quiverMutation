# Round 141 -- call
kind: ordinary. Cycle 3, phase 1 (research, partial literature), round 1 of 4 (141 of 141-144). Focus: scholar literature slot; owed code first.
No answers or open questions from round 140 (proceedings: none); no revisions due.
## Assignments
- toolsmith: OWED CODE (never carried a third time). (a) `isTiltingAtVertex` refuses when `arrowPaths.isIllegalRelation` is True (E-351's abd + cd at v = 3 case) and (b) `isMutable` refuses when a cycle lies upstream of i (R-018, E-329 counterexample b.a.g.x1); each with a regression test and a timing; check the `canonicalKey`/guard docstring wording. Pre-registered rule the skeptic will check: F-041 join counts unchanged; E-318/E-323 and seeds 514/3277 still refused. (thread T5/T10, new code)
- scholar: H-023 citation chain: match Oppermann 1504.02617 Thm 1.1, Aihara-Iyama 1009.3370 Thm 2.32, Keller-Yang 0906.0761 Lem 2.10, DWZ 0704.0649 Thm 4.6 against E-128/E-193 and mark each supported / contradicted / not addressed for "monomial acyclic parent + gate-admitted J = 0 => child = End(T)"; state the residual. LaTeX sources only, theorem numbers cited after matching. (thread T5 / H-023)
- experimentalist: H-032 with `refuseNonTilting` ON at n = 11: component counts per SNF class (72 = 13 + 59) by depth in 10-minute shards, with the control that no SNF-crossing pair is joined; size n = 12 only. Not the same code the toolsmith edits (refusal flag already in `quiversReachedFrom`). (thread T10 / H-032)
## Revisions due
(none)
## Referees
- skeptic: referees toolsmith.md (pre-registered rule: F-041 counts, E-318/E-323, seeds 514/3277)
- theorist: referees scholar.md
- maverick: referees experimentalist.md
