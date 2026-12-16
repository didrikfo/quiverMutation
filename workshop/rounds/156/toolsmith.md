# Round 156 conference: toolsmith

Evidence read: my notebook, 154/toolsmith.md and its review (engine plants), E-389, E-392, STATE, plan. I did not read any 155 toolsmith file (I had no 155 slot).

**Most promising question (next phase).** Does the Lemma-H-only certificate stay YES where J != 0 and where the walk crosses classes (n = 11/12 key-kept steps, depth >= 5)? E-392 covers depth 4 with F side only and "J not checked at depth 4". The certificate is cheap (about 4 ms a step) and the library walk dominates. Attach it per step in `search.py` (off by default, with tests) and run the 33-class n = 12 depth-7 balls with it on. This turns T5 and T10 into one measurement: every taken step certified, with J recorded beside it.

**Outside the main thread.** H-024, p = 19 for the 223 plant (dormant since 146). It is an exact-arithmetic job: theta of the definite eigenblocks, no search. I can code the p = 19 check as a cheap deterministic script. The group-of-140 eigenlattice is the same tool.

**Weakest claim.** Step 4 of H-023 in the D^b form: the certificate shows child = End(T) as an algebra at the steps sampled, but "End(T) is derived equivalent to the parent" needs Keller 3.12 / Rickard with F1, F2 UNVERIFIED. Also, E-392's 236 292 YES have a bounded depth and n <= 11, and are F side only. Within my own tool: the 240 756 same-dimension plants are one fact (REL is live), not 240 756 tests.

**Closest to a finding.** E-389/E-392: the Lemma-H certificate is YES on about 390k gate-admitted steps and NO on every engine plant that changed anything (skeptic's four engine plants in the 154 review: 0 YES out of 2 374 + 140, 3 393 + 340, 2 718 + 201 and 1 766 + 136 changed cases). One check still needed: a non-author rebuild of End(T) that does not share my Hom code (it is the same Cyc engine as E-384), plus the missing coverage. The k*-column homotopy code is exercised by acyclic children only, since the 50 cyclic ones have no null-homotopic maps. Scope reminder: only 60 library cyclic children are certified; the 1 050 others are `child_of` refusals.

**Need.** Experimentalist: shard the n = 12 balls and run `certify` in each shard (I supply the callable). Skeptic: an independent End(T) (e.g. via sympy or a different basis) on 200 steps. Theorist: the D^b step so the certificate becomes a theorem. Chair: approve or decline the `search.py` hook.

**Phase 5 backlog and replication.**
- Settled: E-357 16/16 (rebuilt twice, E-380 and E-383); n = 8, 9 depth-3 acyclic End(T) (E-385, E-389, skeptic reproduced the .out files).
- Retire: the "ball 10 depth 2/3 sample" and "memo for isInIdeal" items, now superseded by E-392. Also the "n = 12 exit end node in a 33-class LNA" item unless T10 reopens. The OVERNIGHT 14-class d8 run stays unapproved and parked.
- Still open: J at depth 4 and cyclic at depth 4; the `_substituteOutAnArrow` guard (partly done by `SelfReferentialNoteError`); the search hook.
- Replicate (non-author, every cycle-3 F-entry): F-059 (n = 11, 16 rows) by a rebuild that avoids `149/toolsmith_si.py` and `154/toolsmith_lemmah.py`; F-057's n = 11 cross-class step by an independent Cartan and SNF; F-055 NO side without q_S (Latimer-MacDuffee). I would run the F-059 row rebuild myself only if I did not author the code used; otherwise hand it to the skeptic.

Most promising question: does the Lemma-H End(T) certificate stay YES (with J recorded) on the n = 12 key-kept and depth >= 5 steps, attached per step to the search?
