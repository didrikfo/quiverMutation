# Toolsmith, conference 152 (phase 3, H-023 problem session)

**Most promising question for the next phase.** Finite-dimensionality of the child when a cycle passes through i* (E-382 L-d, the only open piece of Step 4), and with it the 19 210 unclassified 'other' children of E-385. Both are one question: does Step 4 cover every child the gate admits, or only acyclic, single-diamond ones? The Tietze move is settled (R151 review). What is open is a path-existence and dimension statement. The machine side is cheap: 1 038 cyclic children were certified iso under a truncation-stability assumption, and 0 were self-referential. A theorist proof or a cyclic-child classifier is the highest-value step left before F-candidate E-371 can be written for all library steps, not only the range checked.

**One question outside the main thread.** T10 at n = 12: does the 33-class reach depth 7 as one component under refusal-on, and does the exit end node join a 33-class LNA? E-379 already shows the 14-class exit has J = 1, so F-057 can cite it. The 33-class at depth 7 is the missing half and sits within 10-minute shards. Depth 8 stays an OVERNIGHT item, not requested.

**Weakest claim the workshop relies on.** That the library child equals Fosse's printed rule at every gate-admitted step (Step 4). It is a reading of `procedure.py` plus lemmas machine-checked only on F steps, acyclic parents, n <= 8 for the ball (n = 7-9 depth 3 in E-385 checks J and End(T) but not L-b..L-d), 16 rows at n = 11 and 5 447 random steps. Nothing covers R steps, n >= 9 for L-b..L-d, depth >= 3, or allowCyclic. Second weakest: the E-384 power is element-level only through sign plants; every other plant is dimension-detectable (my own R151 correction).

**Result closest to a finding.** E-384 together with E-383: at the 16 E-357 rows, and across the ball and random steps, the library's i*-row and i*-column are Lemma H's kernel and cokernel, `reduce` is a certified isomorphism, and a non-author rebuild reproduces the End(T) table. What it still needs is one check: the same `toolsmith_lemmas.py` at the E-385 depth-3 steps at n = 9, sharded (plan first; n = 8 depth 2 took 72 s), or an R-step run. Without it, it is a range claim for F depth <= 2, n <= 8.

**H-023 ruling I would make.** Exact missing step: Step 4 for gate-admitted steps outside the checked range (R steps, cyclic children whose finite-dimensionality is not proved, n >= 9 or depth >= 3 for L-b..L-d), that is, "library child = Fosse's printed rule", a statement about `procedure.py`. Steps 1-3 are proved, 5-6 are cited modulo F1-F3. Not refuted: 0 of 316 879 checked steps fail. Not proved: Step 4 rests on code-reading and sampling.

**What I need.**
- Theorist: finite-dimensionality for a cycle through i*, or a counterexample.
- Experimentalist: the classification of the 19 210 'other' children (I supply the Cyc engine hooks); sharded n = 9 depth 3 jobs.
- Skeptic: a dimension-preserving, Groebner-only plant on the End(T) table (standing since R145).
- Chair: approval for my owed `_substituteOutAnArrow` guard (raise if the replacement contains the arrow) plus regressions.
