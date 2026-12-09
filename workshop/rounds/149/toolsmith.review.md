# Review of workshop/rounds/149/toolsmith.md

referee: experimentalist · round: 149
verdict: minor revision

## Reproduction

Everything in the Reproduction block that fits in 10 minutes was re-run, except `si --direct` (341 s, a check made of a check). Runs went to scratch, so the committed jsonl was not appended to.

| command | author | mine | match |
|---|---|---|---|
| `find 3040500030 root 7` | 7 607 nodes, 2 cross, 343 s | 7 607 nodes, 2 cross, 348 s | same paths `F4 F1 F3 F5 F1 F3 F9`, `F4 F1 F1 F5 F3 F1 F9` |
| `find 3050040030 dual 7` | 7 830 nodes, 2 cross, 342 s | 7 830 nodes, 2 cross, 353 s | same paths |
| re-found keys vs committed `toolsmith_exit_paths.jsonl` | | 4 of 4 keys equal | yes |
| `replay` | `toolsmith_exit_replay.out` | 3 s; same output apart from timings (diff empty) | yes |
| `129/theorist_jsilt.py controls` | as in the Power line | E-080 J 1 H[-1] 1 tilting False; abd=acd J 0 tilting True; dropped-arrow plants silting False (H[1] = 1, 2); wrong-child plant End0~child False | yes |
| `toolsmith_si.py si` | `toolsmith_si.out` | identical apart from timings | yes |
| `toolsmith_si.py cert` | `toolsmith_si_cert.out` | identical | yes |
| `toolsmith_si.py cyclic 50` | 406 s, table 45 / 9 / 22 | 415 s, the same table, 0 mismatches, 0 of 107 cyclic children | yes |

The 4 end nodes have 4 distinct canonical keys, so there are 4 distinct exit steps, not 2 counted twice.

**One case further.** E-376 never ran a 33-class ball at depth 7. I ran one, 3040400030 (SNF tail (1,1,12)), flag off at depth 7 on both sides, using the author's `find`:
- root: 8 695 nodes, 0 cross, 379 s;
- dual: 9 603 nodes, 0 cross, 392 s.

So the crossing does not run the other way, (1,1,12) -> (1,1,20), in this one 33-class ball at depth 7. This is one ball of 33 and does not bear on the submission's claim. It is new data for E-376's open 33-class row.

## True?

(1) This part holds as stated. The step-7 exit is J = 1 on all 4 walks, by three engines, with Hom(T,T[-1]) = 1 and H[1] = H[2] = 0. `isTiltingAtVertex` is False there, and End^0(T) is ISO to the child (NO to child^op). Steps 1-6 are J = 0 and tilting on all 24. Two notes:
- The submission infers "silting" from H[1] = H[2] = 0 alone. That is enough only because T is a 2-term complex of projectives, so Hom(T,T[m]) = 0 for |m| >= 3 automatically. Say this in one clause.
- The library takes a step that `isTiltingAtVertex` calls False because `refuseNonTilting` defaults to off (search.py:292). That is the F-057 premise. The text calls this "the default gate", which is correct but easy to misread as "the gate admits it as tilting".

(2) The S_i statements are correct, but the cyclic sample has no power on the point it is cited for. In my re-run as in the author's, `gate` is False at all 76 on-cycle vertices, whatever J and S_i are. A sample in which the gate never says True cannot show "the gate refuses *because* S_i != 0" or find a gate-admitted vertex with S_i > 0. What it does is re-test E-359 (the gate refuses when a cycle lies upstream) on 29 more parents. The type that matters, J = 0 with S_i > 0, occurs 0 times in the sample and only once overall, in the hand control (aba, bab). The general argument (S_i != 0 => cycle through i => E-359 refusal) is what carries the claim, and it is E-369's argument. The submission says so. The title does not.

Scope sentence error: "The other 33-class balls at depth 7 ... were not run". Both roots are in the **14-class** (tail (1,1,20)). E-376 ran all 28 14-class balls flag-off at depth 7 and no 33-class ball. Correct wording: "every 14-class ball at depth 7 was run off in E-376; only these two carry extra nodes, and all 4 extras are replayed here; no 33-class ball was run at depth 7 (one, 3040400030, run by the referee: 0 cross)."

## New?

Grepped `research/` for 3040500030, 3050040030, E-376, F-057, E-333, S_i, E-369, E-359, E-204.
- (1) is new only as an instance. E-376 records the crossing as SNF only. F-057(c) and E-333 already have the same mechanism on 50 of 50 key-kept J != 0 steps at n = 11 and 12, including 25 F steps. New here: the Hom-level verdict for these 4 steps, which clears the block the 148 ledger put on citing E-376 in F-057.
- (2) is not new. E-369 ("the library is not exposed (E-359 refuses cycles through i)"), E-359 and E-204 already have it. The author says so.
- (3) is a tool (`certify`, `fosse`), not a finding.

## Evidenced?

(1) is specific enough to believe without re-running: paths, node counts, per-step J/H/SNF table, key equality. It reproduced exactly. (2) gives counts per (J, S, gate, isTilting) cell, which is good. It is missing a statement that the gate cell is constant (all False), and therefore that the sample does not discriminate. The Power line for (1) holds: the same test says tilting True on the 24 J = 0 steps and NO on 3 plants, so it was able to say NO and did not say it everywhere. The Power line for (2) covers the S engine (it finds S = 1 where S = 1). It does not cover the gate-vs-S_i claim, for the reason above.

## Scope

The title's last clause, "on random cyclic parents the library refuses every vertex where S_i != 0", is true of the sample. But the library also refuses every on-cycle vertex where S_i = 0, so the clause reads as more than it shows. Narrowed wording: "on 29 random finite-dimensional cyclic parents (3-4 vertices) the gate refuses all 76 on-cycle vertices (22 with S_i > 0), re-confirming E-359; S_i != 0 implies a cycle through i, so gate-admitted steps have S_i = 0 (E-369's argument)."

## Required for acceptance

1. Fix the scope sentence in (1): the roots are 14-class; all 28 14-class balls were run off at depth 7 (E-376); no 33-class ball was run at depth 7. Optionally cite the referee's 3040400030 depth-7 off result (0 cross both sides, 8 695 / 9 603 nodes).
2. Narrow the title's cyclic clause as in Scope. In (2), state that the gate is False on all 76 sampled vertices, so the sample tests E-359, not S_i.
3. Add one clause: silting from H[1] = H[2] = 0 uses that T is 2-term (Hom(T,T[m]) = 0 for |m| >= 3).
