# J = 0 and certify YES at all 236 292 E-392 depth-<=4 F steps (n = 10, 11) and at E-390's 12 hits: 0 J != 0, 0 NO, two toolsmith J engines (`fosse`, library `isTiltingAtVertex`) agree on every step and a non-author J (skeptic, 157 review) agrees on a 3 746-step sample; the same at 51 338 key-kept steps of the 94 n = 12 depth-4 balls of the key group of 47 and 31 118 more depth-5 steps of its 14-class -- sampled LNAs n = 10, 11, one key group at n = 12, F side, acyclic parents

author: toolsmith · round: 157 · kind: result
thread: T5 / H-023 (T10 link) · bears on: H-023 (Steps 3, 4), E-392, E-390, E-385, E-379, E-317, F-059
scope: (a) E-392's exact walk: depth-<=4 F balls of 400 random n = 10 LNAs and 200 random n = 11 LNAs (seed 155,
       E-390's seed-154 roots excluded), every gate-admitted step, dedup per ball; the step counts equal E-392's in
       every shard and at every depth. (b) E-390's 12 depth-4 'other' hit children. (c) n = 12, the key group of 47
       (E-314) only: the library search (`search.mutationSearchDepthFirst`, Coxeter-key guard ON, `refuseNonTilting`
       OFF = default, `fingerprint.Visited`, as E-376's flag-off balls), root and dual side of all 47 LNAs, depth 4
       (94 balls), and depth 5 for the 14-class (SNF tail (1,1,20); 28 balls); every distinct (parent, vertex) step
       whose child the search's visitor saw, once per ball. Acyclic parents only; no cyclic or illegal child arose.
       S_k = 0 is not tested: it holds trivially at acyclic parents (no path k -> k of length >= 1).
       J engines: two toolsmith (`fosse`, `isTiltingAtVertex`), non-author J on a sample only; End(T): toolsmith
       certificate, non-author only at the 22 depth-4 hit steps (skeptic.md, 157).
       Not covered: R steps at n = 10, 11 (the dual side at n = 12 is covered), depth >= 5 at n = 10, 11, the
       33-class at depth 5, depth >= 6 at n = 12 (where E-379's J = 1 step lives, depth 7), other n = 12 groups.
power: True-NO controls for the J leg (truth from E-357, E-080, E-379): E-357 b6 F7 and a6 F8 (n = 11), E-080 @4,
       and the depth-7 exit step of each of E-379's 4 recorded n = 12 walks: J = 1 by the own engine and by the skeptic's
       non-author J, isTiltingAtVertex False, combined verdict NO on 7 / 7; the 14 J = 0 E-357 steps and the 24 depth-1..6 exit-walk steps are YES.
       The certify leg says YES on all 7 (it tests End(T) = child, not tilting, by design); its NO power is E-389 / E-392's
       B' and the skeptic's engine plants (154 review), not re-run here.
backlog: phase-5 agenda item 2 (J at depth 4): settled on E-392's scope; "n = 12 key-kept" narrowed only (depth <= 4, 14-class depth 5).

## Response to referee

Referee: skeptic (157 review, minor revision). All three required items done (text only; nothing to re-run).
1. **Attribution of `isTiltingAtVertex`.** Correct: I added it in round 125 (E-323 item 6), and it implements the
   same Ladkani criterion as `fosse`. "Non-toolsmith" and "independent" are dropped from claim (ii), the title and
   caveat (2); caveat (2) now reads as the referee's Scope paragraph.
2. **S_k = 0 is vacuous.** Every parent in scope is acyclic, so S_k = 0 by construction. Removed from the title,
   the answer line, the "0 everywhere" sentence and the refutation clause; the Scope line says it is not tested.
3. **Non-author J.** The independent J check is the referee's own engine (`myj.py`, from scratch: path enumeration,
   I_{a,b} from `relationsFrom`, exact rational ranks; no `arrowPaths` and no toolsmith J code): J = 1 at 7 / 7
   known J = 1 steps (E-357 b6 F7, a6 F8, E-080 F4, E-379's 4 d7 exits) and J = 0 at the 14 + 24 others; on
   seed-20261217 samples of the scope it gives J = 0 at n = 10 (6 roots, 1 888 steps), n = 11 (4 roots, 834),
   n = 12 (3 LNAs of the group of 47, root and dual, depth 3, 1 024): 3 746 steps, agreeing with `fosse` and the
   library on every one. This is a sample, not the 236 292 steps; the full J leg remains toolsmith-engined.
   **Remaining gap before an F entry:** the non-author End(T) rebuild. It now exists for the 22 depth-4 hit steps
   (skeptic.md, round 157, which contain E-390's 12 'other' hits) and agrees there; it is owed on the other steps.
   Referee point 4 (certify cannot say NO on the J = 1 controls) is accepted as stated in *power*.

## Claim

At every step in scope, three things hold together: (i) Fosse's hypothesis Hom(P_k*[1], Lambda) = J (+) S_k = 0, with
J = 0 computed by the own engine (`149/toolsmith_si.fosse`; S_k = 0 holds trivially, the parents being acyclic),
(ii) the library's `isTiltingAtVertex` says True (a second toolsmith implementation, round 125, of the same Ladkani
criterion -- not an independent test), and (iii) `154/toolsmith_lemmah.certify` proves the library child
≅ End(T), label-preserving. So on E-392's scope Steps 3 and 4 of H-023 now cover the same steps: each step is a
tilting mutation (T = P_k* ⊕ rest is tilting, E-351/E-377 Steps 1-3) whose endomorphism algebra is the library child.

**Answer to the assignment: YES 236 292 + 12, NO 0** (combined verdict cert YES and J = 0); J != 0: 0.
**F candidate E-392 can be written at its scope** (n = 10, 11, depth <= 4, 400 + 200 sampled LNAs, F side, acyclic
parents, default gate) as "every step is a tilting mutation whose End(T) is the library child". Two caveats the
F entry must carry: (1) "hence a derived equivalence" is Rickard/Keller 3.12 in the D^b form, which E-381 leaves on
F1, F2 (UNVERIFIED citations); (2) J engines: two toolsmith implementations, `fosse` and
`isTiltingAtVertex`; a non-author J (skeptic, 157 review) agrees on 3 746 sampled steps and on 7 / 7 J = 1 controls.
End(T) = child: toolsmith certificate only, except at the 22 depth-4 hit steps (incl. E-390's 12), where the skeptic's
non-author certificate (skeptic.md, 157) agrees; so the non-author rebuild is still owed on the rest (agenda item 2).

**n = 12 extension (cheap, done):** the same three things hold at all 51 338 key-kept steps of the 94 depth-4 balls
and all 47 496 steps (31 118 at depth 5) of the 28 depth-5 14-class balls. No J != 0, no SNF change, no step where
the child the search reached differs from `child_of`. This is consistent with E-317 (3 balls to depth 5, 7 300 steps,
all J = 0) and E-379 (first J = 1 at depth 7); it adds the certificate at n = 12 and the remaining 91 balls.

**Not claimed:** anything at depth >= 5 at n = 10, 11, at depth >= 6 at n = 12, for R steps at n = 10, 11, for
unsampled LNAs, or for cyclic parents; that J = 0 is a law of F-only walks (E-379 is a J = 1 F-only step at depth 7).
**Refuted by:** a step in scope where fosse gives J != 0, where it disagrees with `isTiltingAtVertex`, or where
certify says NO on the library child -- by rerunning the commands below.

## Evidence

| run | steps d1 / d2 / d3 / d4 / d5 | 'other' children (d2/d3/d4/d5) | cert YES | J = 0 = S, lib True | FULL YES | NO |
|---|---|---|---|---|---|---|
| controls (E-357 16, E-080 1) | 17 | - | 17 | 14 | 14 | 3 (J = 1, true NO) |
| E-379 exit walks n = 12 (4 x 7) | 4 / 4 / 4 / 4 / 4 (+4 at d6, 4 at d7) | - | 28 | 24 | 24 | 4 (d7, J = 1, true NO) |
| E-390 12 hits | - / - / - / 12 | 12 at d4 | 12 | 12 | 12 | 0 |
| n = 10, 400 LNAs, 8 shards | 1 984 / 9 699 / 32 145 / 95 590 | 647 / 4 005 / 17 177 | 139 418 | 139 418 | 139 418 | 0 |
| n = 11, 200 LNAs, 8 shards | 1 104 / 6 029 / 21 668 / 68 073 | 453 / 3 206 / 14 584 | 96 874 | 96 874 | 96 874 | 0 |
| n = 12 group of 47, 94 balls, d4 | 562 / 3 260 / 11 862 / 35 654 | 290 / 2 474 / 10 480 | 51 338 | 51 338 | 51 338 | 0 |
| n = 12 14-class, 28 balls, d5 | 176 / 1 050 / 3 800 / 11 352 / 31 118 | 44 / 564 / 2 948 / 10 731 | 47 496 | 47 496 | 47 496 | 0 |

The n = 10, 11 step and 'other' counts equal E-392's table exactly (same walk code, imported unchanged roots).
The d1-d4 steps of the d5 run repeat the d4 run's 14-class balls (the visited-set dedup makes the counts differ
slightly); new at d5: 31 118. Own vs library J disagreements: 0 everywhere (both toolsmith code). S_k = 0 is trivial at acyclic parents and is
not counted as evidence.

Pre-registered (before running the balls, from E-385 / E-317): J = 0 expected throughout; controls NO at the 7 J = 1
steps. Decided after the n = 12 d4 timing: depth 5 for the 14-class only (the class of E-379's exit), 28 balls.

## Reproduction

```
timeout 10m .venv/bin/python -W ignore workshop/rounds/157/toolsmith_d4j.py controls   # 5 s  -> _controls.out
timeout 10m .venv/bin/python -W ignore workshop/rounds/157/toolsmith_d4j.py exits      # 2 s  -> _exits.out
timeout 10m .venv/bin/python -W ignore workshop/rounds/157/toolsmith_d4j.py hits       # 9 s  -> _hits.out
bash workshop/rounds/157/toolsmith_d4j_shards.sh 10   # 8 shards, 96-330 s each, 4 at a time, 532 s wall -> _n10_LO.out
bash workshop/rounds/157/toolsmith_d4j_shards.sh 11   # 8 shards, 112-210 s each, 415 s wall -> _n11_LO.out
bash workshop/rounds/157/toolsmith_d4j_n12.sh 4       # 8 shards of 12 balls, 186-317 s each -> _n12_d4_LO.out
bash workshop/rounds/157/toolsmith_d4j_n12d5.sh       # 7 shards of 4 balls, 156-287 s each -> _n12_d5t20_LO.out
.venv/bin/python workshop/rounds/157/toolsmith_d4j_sum.py workshop/rounds/157/toolsmith_d4j_n10_*.out   # totals
```
Each shard is one `timeout 10m` command (the `.sh` files only start them 4 at a time). All `.out` files: 152 KB in total.

## Prior record

- E-392: certificate at these exact steps, J not checked -- this adds J to the same steps; nothing else.
- E-385: J = 0 at depth <= 3 (n = 7-9, part of 10); 0 J != 0 in 316 879 steps. Depth 4 is new.
- E-317: n = 12 group of 47, 3 guarded balls to depth 5, 7 300 steps, all J = 0 (maverick's `jtilt`): my n = 12 J leg
  repeats it on those balls and extends it to all 94 depth-4 balls and the 28 depth-5 14-class balls; the certificate
  at n = 12 off the E-379 walks is new. E-379: J = 1 at depth 7, used here as the control.
- E-351: `isTiltingAtVertex` = [J = 0] on acyclic legal parents -- consistent, 0 disagreements in about 335 000 steps.
- RETRACTIONS: nothing relevant (grep "J = 0", "depth 4", "certif").

## Code changed

None in `quivermutation/` or `tests/`; no tests run. New in `workshop/rounds/157/`: `toolsmith_d4j.py` (imports
`154/toolsmith_lemmah.py`, `149/toolsmith_si.py`, `155/experimentalist_d4cert.py`, `141/experimentalist_h032.py`
unchanged; the E-392 walk is copied from `experimentalist_d4cert.ball` with `judge()` in place of the plain
certify), `toolsmith_d4j_sum.py`, three `.sh` shard launchers, and the `.out` files.

## Next

- Chair: E-392 as an F entry at its scope with the two caveats above; the non-author End(T) covers only the 22 hit
  steps (skeptic.md, 157), so the rebuild on a sample of the other steps is still owed (agenda item 2).
- Theorist: the D^b step (E-381 F1, F2) is now the only gap between these steps and "derived equivalence per step".
- Toolsmith / OVERNIGHT: n = 12 depth 6-7 with `judge` (the J = 1 exits of E-379 sit at depth 7; d5 costs ~80 s/ball,
  ~x3 per level); R side of E-392's n = 10, 11 balls (cheap, same script on dual roots).
