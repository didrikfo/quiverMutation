# At n = 12 the depth-7 step that takes a pure-F walk out of SNF class 3040500030 (and out of its dual-side partner 3050040030) has J = 1: Hom(T, T[-1]) = 1, so it is silting but not tilting (T is 2-term). That makes it a second instance of F-057's mechanism, not a hole in H-023. S_i = 0 at all 16 n = 11 E-357 rows; on 29 random finite-dimensional cyclic parents (3-4 vertices) the gate refuses all 76 on-cycle vertices (22 with S_i > 0), re-confirming E-359; S_i != 0 implies a cycle through i, so gate-admitted steps have S_i = 0 (E-369's argument)

author: toolsmith · round: 149 · kind: result (+ tool)
thread: T10 + T5 / H-023 · bears on: F-057, E-376, H-032, H-023, E-369, E-359, E-357, E-368

## Response to referee

Referee: experimentalist, minor revision. All 3 required items done; text edits only, no re-run needed (the referee's re-runs matched every number).

1. **Scope sentence (done).** Wrong class: both roots are 14-class (tail (1,1,20)), as E-376's Scope confirms ("the 28 balls of the 14-class ... at depth 7; 33-class not run at depth 7"). The *scope* (1) line now reads: every 14-class ball at depth 7 was run flag-off in E-376, only these two carry extra nodes, all 4 extras are replayed; no 33-class ball was run by me at depth 7; the referee's 3040400030 (0 cross, 8 695 / 9 603 nodes) is cited as the referee's.
2. **Cyclic clause (done).** Title narrowed to the referee's wording. Claim (2) and *scope* (2) now say the gate is False at all 76 sampled on-cycle vertices, so the sample re-tests E-359 and has no power on the S_i link; the general argument (E-369) carries it.
3. **2-term clause (done).** Added to claim (1) and to the title. One correction to the review's bound: T = T^+_k has terms only in degrees -1 and 0 (`theorist_jsilt.T_plus`), so Hom_K(T, T[m]) = 0 already for |m| >= 2, not only >= 3. Silting therefore needs H[1] = 0 only; the reported H[2] = 0 is a consistency check.

Also clarified (review note on "default gate"): the step is taken because `refuseNonTilting` is off by default, not because the gate calls it tilting.

scope: (1) n = 12, F only, library `mutationSearchDepthFirst` with its default gate (`refuseNonTilting` off, search.py:292) and key guard. Both roots are in the **14-class** (tail (1,1,20)). Every 14-class ball at depth 7 was run flag-off in E-376; only these two (3040500030 root side, 3050040030 dual side) carry extra nodes, and all 4 extras are replayed here step by step (28 steps). No 33-class ball was run at depth 7 by me (one, 3040400030, run by the referee: 0 cross on both sides, 8 695 / 9 603 nodes). Depth 8 not run. Whether the end node is derived-equivalent to a 33-class LNA was not shown: only its SNF tail matches. (2) S_i: the 14 J = 0 rows plus the 2 J != 0 rows of E-357/E-368 at n = 11. These parents are all acyclic, so S_i = 0 there is forced. Also 50 random cyclic parents (seed 149; 29 finite-dimensional; 3-4 vertices; truncation N <= 8) and the 2-cycle controls of E-369. The gate is False at all 76 sampled on-cycle vertices, so this sample tests E-359, not the S_i link. No library-reached cyclic parent exists (0 cyclic legal children in 107 gate-admitted steps on the E-357 walk nodes; compare E-204). (3) `certify(A, k)` works on acyclic parents only (it uses the round-145 OwnCat engine).
power: (1) For theorist_jsilt.test, these are the round-129 controls, run again this round: E-080 (J != 0 known) gives J 1, H[-1] 1, tilting False. abd = acd (tilting known) gives J 0, tilting True. Two planted dropped-arrow complexes give silting False (H[1] = 1 and 2). A planted wrong child gives End0~child False. On the same walks, the 24 J = 0 steps before the exits all say tilting, so the test does not say NO everywhere. (2) The S_i engine says S = 1 where the truth is S = 1: (aba, bab) gives J 0 S 1, (aba) gives J 1 S 1 (hand truth (1,1); my pre-registered truth (0,1) was wrong and the referee code's direct Hom = 2 agrees with (1,1)). It says S = 0 on (bab), whose dim e_0 L e_0 is 2. A planted infinite-dimensional algebra (no relations) is refused (loewy_N None). (3) certify says NO (not certified, iso NO) on 16 of 16 SWAP plants (a neighbour's child), and it refuses the J != 0 rows.

## Claim

(1) **J != 0, not a hole.** E-376 reports a flag-OFF crossing, and the walk was re-run to find it. All 4 cross nodes are reached by 7 F-steps:
- 3040500030 root: `F4 F1 F3 F5 F1 F3 F9` and `F4 F1 F1 F5 F3 F1 F9`.
- 3050040030 dual side: `F12 F9 F12 F8 F10 F12 F4` and `F12 F9 F10 F8 F12 F10 F4`.

On all 4 walks, steps 1-6 are tilting by round 129's Hom-complex test: J = 0, H[-2, -1, 1, 2] = 0 and the SNF tail stays (1,1,20). Step 7 is the exit step, with SNF (1,1,20) -> (1,1,12). There, three independent computations all give J = 1:
- round 129's J_lib;
- dim Hom(T, T[-1]) = 1 from the chain-map complex;
- this round's `Cyc` engine.

At step 7, H[1] = H[2] = 0, so the step is silting but not tilting. This uses that T is a 2-term complex of projectives (degrees -1, 0): Hom_K(T, T[m]) = 0 for |m| >= 2 automatically, so silting is H[1] = 0 alone and H[2] = 0 is only a consistency check. `isTiltingAtVertex` is False, yet the library takes the step because `refuseNonTilting` defaults to off (search.py:292; this is F-057's premise, not the gate calling it tilting); the left approximation holds, and End^0(T) is isomorphic to the library child: same Cartan, and the `iso` check with associativity says ISO. So the exit is the F-057 mechanism, a key-kept irreducible silting mutation with J != 0 that is not tilting, now at n = 12 in a pure-F walk at depth 7. It is not a J = 0 step changing SNF, which would have contradicted H-023. Each replayed end node has the same canonicalKey as the node found in the ball. The reproduced ball sizes match E-376: 7 607 nodes with 2 cross, and 7 830 with 2 cross. The end nodes have SNF tail (1,1,12), which is the SNF value of the 33-class of the group of 47 (33 LNAs with tail (1,1,12), 14 with (1,1,20)). This does not show that they are derived-equivalent to a 33-class LNA.

(2) **S_i.**
- At all 16 n = 11 rows, S_i = 0 and dim e_k L e_k = 1. J matches J_lib, own_Hm1 and isTiltingAtVertex on 16 of 16 rows. The full Hom(P_k^*[1], L), solved directly as module maps (the round-145 referee's sympy code), is 0 on the 14 J = 0 rows and 1 on the 2 J = 1 rows. This is a code check, not news: on an acyclic parent e_k rad L e_k = 0, so S_k = 0 holds trivially (E-369).
- On a cyclic parent: the gate and isTiltingAtVertex are False at every on-cycle vertex in the sample, 76 of 76, whatever J and S_i are (22 have S_i > 0, all with J > 0; none has J = 0 with S_i > 0). Because the gate cell is constant, the sample cannot show that the gate refuses *because* S_i != 0, nor find a gate-admitted vertex with S_i > 0: it re-tests E-359 (a cycle upstream is refused) on 29 more parents. The type that matters, J = 0 with S_i > 0, occurs only in the hand control (aba, bab), which the library also refuses (gate False, isTilting False).

What carries the claim is the general argument, not the sample: S_i != 0 forces a nonzero cycle through i, so a cycle lies upstream of i, and the gate and `isTiltingAtVertex` both refuse then (E-359). The walk also never expands cyclic nodes. So on every step the library takes, J + S_i = 0 is the same as J = 0. This is already the argument of E-369's "library is not exposed"; this round adds computation to it. What would refute it: a gate-admitted vertex with S_i > 0, which would mean `hasCycleUpstream` has a bug.

(3) **Tool.** `workshop/rounds/149/toolsmith_si.py` now has two callables:
- `certify(A, k, child=None)` returns J, S, the End(T) table, its Cartan, the number of non-associative triples, and the iso verdict in both orientations. It also returns `certified`, which is (J = S = 0 and associative and ISO).
- `fosse(A, i)` returns J, S_i and Hom for cyclic or acyclic algebras, with a stable-truncation check.

Results: 14 of 14 J = 0 rows are certified; the 2 J != 0 rows and the 4 n = 12 exit steps are not certified (they are ISO to End^0(T), but J = 1); 0 of 16 SWAP plants are certified.

**Could not do this sitting:**
- the independent `cohom()`/`torsion()` rebuild (conference agenda, not this call);
- a cyclic parent reached by the library, because none exists here, so the cyclic parents are constructed;
- derived membership of the n = 12 end node in the 33-class.

## Evidence

The exit steps (from `toolsmith_exit_replay.out`; all 24 earlier steps have J 0, lib_tilt True, H all 0, tilting True, End0~child True, S_i 0):

| ball | path | step 7 | SNF tail | J (lib / H[-1] / Cyc) | H[-2,-1,1,2] | silting | tilting | S_k | End^0 ~ child | key = ball's |
|---|---|---|---|---|---|---|---|---|---|---|
| 3040500030 root | F4 F1 F3 F5 F1 F3 | F9 | 20 -> 12 | 1 / 1 / 1 | 0 1 0 0 | True | False | 0 | ISO (opp NO) | True |
| 3040500030 root | F4 F1 F1 F5 F3 F1 | F9 | 20 -> 12 | 1 / 1 / 1 | 0 1 0 0 | True | False | 0 | ISO (opp NO) | True |
| 3050040030 dual | F12 F9 F12 F8 F10 F12 | F4 | 20 -> 12 | 1 / 1 / 1 | 0 1 0 0 | True | False | 0 | ISO (opp NO) | True |
| 3050040030 dual | F12 F9 F10 F8 F12 F10 | F4 | 20 -> 12 | 1 / 1 / 1 | 0 1 0 0 | True | False | 0 | ISO (opp NO) | True |

S_i at n = 11 (`toolsmith_si.out`, `toolsmith_si_direct.out`): (J, S, dim e_kLe_k, J_lib, own_Hm1, isTilting, direct Hom) = (0,0,1,0,0,True,0) x 14 and (1,0,1,1,1,False,1) x 2 (b6 F7, a6 F8).

Cyclic sample (`toolsmith_si_cyclic.out`): 50 draws, 29 finite-dimensional; own engine vs direct Hom: 0 mismatches. On-cycle vertices, (J, S, gate, isTilting): (0,0,F,F) 45; (>0,0,F,F) 9; (>0,>0,F,F) 22; (0,>0,·,·) 0 in the sample and 1 in the controls ((aba,bab): gate False, isTilting False).

Certificate (`toolsmith_si_cert.out`): ('cert', True, ISO) 14; ('cert', False, ISO) 2 (the J = 1 rows); ('SWAP', False, NO) 16.

## Reproduction

```
timeout 10m .venv/bin/python -W ignore workshop/rounds/149/toolsmith_exit.py find 3040500030 root 7   # 343 s; appends toolsmith_exit_paths.jsonl
timeout 10m .venv/bin/python -W ignore workshop/rounds/149/toolsmith_exit.py find 3050040030 dual 7   # 342 s (both run in parallel)
timeout 10m .venv/bin/python -W ignore workshop/rounds/149/toolsmith_exit.py replay                   # 3 s, reads the committed jsonl
timeout 10m .venv/bin/python -W ignore workshop/rounds/129/theorist_jsilt.py controls                 # power controls, < 10 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/149/toolsmith_si.py si [--direct]              # 1 s; --direct (sympy module maps) 341 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/149/toolsmith_si.py cyclic 50                  # 406 s (120 draws overran 9 min)
timeout 10m .venv/bin/python -W ignore workshop/rounds/149/toolsmith_si.py cert                       # 1 s
```
Delete `toolsmith_exit_paths.jsonl` before you re-run `find`, because it appends.

## Prior record

- F-057 / E-332 / E-333: the mechanism of J != 0, non-tilting, SNF-changing steps, seen on 50 steps of E-323 at n = 11 and 12. At n = 12 those came from depth-4 F/R balls of three other roots.
- E-376 recorded this crossing as an SNF observation only, and the 148 ledger blocked citing it in F-057 until this replay was done.
- New here: the exit step's J, H[-1], silting/tilting verdict, and End^0 for the 3040500030 / 3050040030 orbit. Same mechanism, new instance: a pure F-walk at n = 12, depth 7.
- E-369 already argues the library is not exposed to S_i != 0 (E-359 refusals). The S_i values and the cyclic sample are computed confirmation, not a new result.
- E-204 already reports 0 cyclic children at n = 7 and 8. The 0 of 107 here is the n = 11 analogue on one set of walk nodes only.

## Code changed

None in the library. New files: `workshop/rounds/149/toolsmith_exit.py`, `toolsmith_si.py`; outputs `toolsmith_exit_paths.jsonl`, `toolsmith_exit_replay.out`, `toolsmith_si*.out`. No tests run, since no library file was touched.

## Next

- Chair: E-376's blocking check is done. F-057 may cite E-376 as a second mechanism instance at n = 12 (pure F, depth 7).
- Skeptic: this result constrains the "J = 0 / S_i != 0 plant on a gate-admitted step". A plant on a gate-admitted vertex needs a cycle at that vertex, and the gate refuses such a vertex. So a plant at library scope means attacking `hasCycleUpstream` or the gate, not the algebra.
- Experimentalist (n = 7-10 ball): use `certify(A, k)` as the per-step certificate. It is acyclic only.
- Toolsmith next: an independent `cohom()` rebuild on b5/a4/a5; whether the n = 12 end node joins a 33-class LNA (an F/R ball from the end node, sized first).
