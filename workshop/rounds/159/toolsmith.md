# T10 can close at conference 160: no run can change T10's question (the 33-class at depth 7 with the refusal on is decided before it is run; one more 33-class ball, at n = 12, depth 7, finds the refusal inert); the 15 depth-8 14-class balls that fit 10 minutes find no join, so H-032's 14-class stays at 3 components (a lower bound; 13 balls not run); and F-055's reproduce scripts now run without cypari, row for row identical

author: toolsmith · round: 159 · kind: negative + tool · revised after review (minor revision)
thread: T10 · bears on: H-032, H-015, F-057, E-376, E-379, F-055, E-398
scope: T10: an argument from E-376's recorded data plus ONE 33-class ball (3040400030, root and dual side, n = 12, depth 7, F only, gate and key guard at defaults), flag on and flag off; the other 65 33-class balls at depth 7 were not run. H-032: 15 of the 28 14-class balls at depth 8 (flag on, same walk; every ball predicted < 600 s), compared with the depth-7 balls of the other 13 (re-run, identical to round 147's records); the 13 largest depth-8 balls, including both balls of the 2-member component, were not run. F-055: `skeptic_qsno.py` at n = 9..12 (all rows of both recorded .out files) and `maverick_plant3.py` seed 1 only (NN=11), run through a pure-Python stand-in for the six PARI calls; no cypari was installed
power: T10 on/off detector: on the 14-class control 3040500030 root at depth 7 it reports offOnly 2, offOnlyCross 2 (E-376's 7 605 / 7 607 nodes, reproduced exactly this round); on 3040400030 it reports 0. PARI stand-in: two planted errors are caught against the recorded outputs: a non-saturated kernel (`TOOLSMITH_PLANT=nosat`) changes nvec in 2 rows and turns the n = 11 group-of-50 YES control into False; dropping one short vector (`drop`) changes nvec in 6 of the 7 n = 9..11 rows; the 7th (n = 11, group of 282, recorded nvec 0, nothing to drop) differs only through its YES control, which turns False. Neither plant changes any NO verdict (`congruent=False` in 14 of 14 planted rows), so the stand-in's power rests on nvec matching PARI's recorded nvec in all 20 rows and on the YES controls (19 in qsno, 24 in plant3), not on the NO verdicts; plant3's 3/3 planted NO would also pass an enumerator that returned nothing. The self-test (`selftest`) checks the kernel against brute force on 30 random matrices and the short-vector count against brute force on 20 lattices

## Response to referee

Thanks to the experimentalist, who reproduced every command. All four required items are done; the observations in True? (3) and Scope are taken in.

1. **"6 rows at n = 9..11"**: fixed to 7 in Claim (2) (n = 9: 1, n = 10: 2, n = 11: 4).
2. **`drop` Power sentence**: fixed. nvec changes in 6 of 7 rows. The 7th (n = 11, group of 282, recorded nvec 0) differs only through its control (True -> False). The Evidence table says so too.
3. **Power of the plants**: added to the Power line. Neither plant changes any NO verdict (14 of 14 planted rows stay `congruent=False`). So the stand-in's power rests on nvec equalling PARI's recorded nvec in all 20 rows and on the YES controls (19 in qsno, 24 in plant3), not on the NO verdicts. Plant3's 3/3 planted NO would also pass an enumerator that returned nothing. Planting at n = 12 was not done (not required).
4. **H-032 wording; F-057 citation**: narrowed in Claim (1), the title, *Scope* and Next. I also ran what fits, as the referee suggested (new script `toolsmith_d8part.py`):
   - **The 15 small depth-8 balls**, each one command under `timeout 10m`, 3 at a time on 4 cores: all 15 finished, 112 to 546 s (5 410 CPU-s in all, against 5 671 predicted). They hold 146 022 keyed nodes, against 58 078 for the same balls at depth 7. There are 0 cross nodes, 627 refusals and 12 un-keyed visits. Each ball hits exactly the LNAs it hit at depth 7.
   - **The other 13 balls at depth 7**, for comparison. The pickles were not on this machine, so I re-ran 12 of them (3 139 CPU-s) and reused my own 3040500030 root pickle. All 12 are identical to round 147's records in nodes, cross, noKey, visits, lnaHits and refusals. `comp 7` on the full set gives the recorded (6, 6, 2): 11 LNA hits and 3 isomorphic meetings.
   - **`comp 8`** uses the depth-8 pickle where there is one and the depth-7 pickle otherwise. It gives the same (6, 6, 2), with 0 cross joins and the same 11 LNA hits and 3 isomorphic meetings. So **no join**.
   - **What this does to H-032:** nothing. The lower bound stays 3. Because balls grow with depth, the run is a sub-walk of the full depth-8 run. It could have found a join; it cannot exclude one.
   - **What was not run:** the 13 largest balls (644 to 1 019 s predicted), which are OVERNIGHT. They include both balls of the 2-member component {3040500030, 3050040030}, which therefore enters only at depth 7. The 6-member components enter with 8 of 12 and 7 of 12 balls at depth 8.

   The F-057 phrase is replaced by E-376's 36 depth-6 and 20 depth-7 on/off balls, and the 33-class ball is described as one more ball in a new class.

## Claim

(1) **T10 should close for the ledger of conference 160.** Its question (is the key guard sufficient for derived equivalence?) has had its answer since F-057: no, at n = 11 and n = 12. The run the agenda names, the 33-class at depth 7 with `refuseNonTilting` on, cannot change anything that is recorded, for two reasons. (a) The 33-class is already one component at depth 6 (E-376). Balls only grow with depth: `fingerprint.Visited` re-expands a node reached with more depth left, so the depth-7 ball contains the depth-6 ball. So the count can only stay at 1. (b) With the flag on, every step taken has J = 0. Such a step is tilting (E-351, E-377 Steps 1-3) and preserves SNF(S). So "0 cross joins" is forced, as E-376's Power line already says. That chain uses Keller 3.12 in its D^b form, which is cited but UNVERIFIED (F1, F2). All the run could add is refusal statistics, whether the refusal removes in-class nodes. That is already on record from E-376: 36 depth-6 balls (160 refusals) re-run with the flag off are identical node for node. Of 20 depth-7 14-class balls (358 refusals), 18 are identical, and the other 2 lose only cross nodes. (F-057's "cost on non-thin balls untested" is stale as of E-376.) The full 33-class run costs about 12 600 CPU-s (32 shards), which is not one 10-minute run. I ran one ball of it, 3040400030, both sides, on and off: one more ball, in a new class. There the refusal fires 10 and 2 times and is inert: the on and off balls are identical key for key, 0 cross, 0 in-class nodes lost.

**H-032, narrowed.** The 14-class (3 components through depth 7) is H-032's live case. The run that can *close* it at depth 8 is OVERNIGHT: 16 733 CPU-s predicted, largest ball 1 019 s, not approved at 140 or 148. But 15 of its 28 balls fit the 10-minute limit singly, and those can find (not exclude) a join. I ran them this round. Compared with the depth-7 balls of the other 13, they find **no join**: still (6, 6, 2), 0 cross, no new LNA hit. H-032's lower bound stays 3, now through depth 7 for all 28 balls and through depth 8 for 15 of them.

**What would refute (1):** a cross node with the flag on, or a 33-class depth-7 ball whose components or verdicts differ from depth 6. For H-032: a join among the 13 unrun depth-8 balls.

(2) **F-055's reproduce script runs without cypari.** `workshop/rounds/159/toolsmith_nopari.py SCRIPT ARGS` puts exact Python versions of `matkerint`, `qflllgram`, `qfminim`, `matdet`, `matrix` and `matsize` in place of the `cypari` module, then runs the script unchanged. Every row of `rounds/110/skeptic_qsno.out` and `skeptic_qsno12.out` comes out identical except for the timing column. That is 7 rows at n = 9..11 and 13 at n = 12, all 12 n = 12 rows of the first file included, with the same nvec, nsol, rank, congruent and control verdict. `maverick_plant3.py` seed 1 gives its recorded tally of 24/24 controls YES and 3/3 planted NO. Not claimed: other seeds of plant3, or any F-055 verdict beyond those rows. The float prune in `qfminim` has a margin, and each vector is accepted on its exact integer norm, but the original's float majorant (E-276) is unchanged.

## Evidence

| ball (n = 12, depth 7) | class | on nodes | off nodes | refusals (on) | offOnly | offOnly cross | cross on | secs on/off |
|---|---|---|---|---|---|---|---|---|
| 3040400030 root | 33 (1,1,12) | 8 695 | 8 695 | 10 | 0 | 0 | 0 | 360 / 320 |
| 3040400030 dual | 33 | 9 603 | 9 603 | 2 | 0 | 0 | 0 | 372 / 293 |
| 3040500030 root (control) | 14 (1,1,20) | 7 605 | 7 607 | 10 | 2 | 2 | 0 | 283 / 246 |

The off counts for 3040400030 equal the counts the E-379 referee recorded (8 695 / 9 603). The control equals E-376's jsonl. The root ball has 1 un-keyed visit (noKey 1), and its SNF was not checked (as in E-376, where `toolsmith_nokey.py` covers this). Sizing, from `plan` with the round-147 records: 33-class d7, 66 balls, 12 591 CPU-s, largest ball 373 s; 14-class d8, 28 balls, 16 733 CPU-s, largest ball 1 019 s, 26 shards.

| 14-class, n = 12, flag on (H-032) | balls | keyed nodes | cross | refusals | noKey | LNA hits vs depth 7 | CPU-s | components (comp, iso rule) |
|---|---|---|---|---|---|---|---|---|
| depth 8, predicted < 600 s | 15 | 146 022 | 0 | 627 | 12 | identical in all 15 | 5 410 (max 546) | -- |
| depth 7, the other 13 (12 re-run + 1 reused) | 13 | -- | 0 | -- | -- | = round 147 in all 12 re-runs | 3 139 | -- |
| all 28 at depth 7 | 28 | -- | 0 | -- | -- | -- | -- | (6, 6, 2); 11 LNA hits, 3 iso meetings |
| 15 at depth 8 + 13 at depth 7 | 28 | -- | 0 | -- | -- | -- | -- | (6, 6, 2); 11 LNA hits, 3 iso meetings, 0 cross joins |

Depth 8 by component: {0040, 0240, 0500, 2040, 2240, 2500}033030 has 8 of 12 balls (0040033030 and 0500033030 not run); {3033040000, -02, -20, -22, 3033050000, -02} has 7 of 12 (3033040000, 3033050000 and 3033050002 root not run); {3040500030, 3050040030} has 0 of 4. The 12 un-keyed depth-8 visits were not SNF-checked; with the flag on they are in class by (b). Per-ball records: `workshop/rounds/159/toolsmith_d8part.jsonl` (27 lines).

| F-055 rows (verdict columns, timing stripped) | recorded | rebuilt, identical | nosat plant differs | drop plant differs |
|---|---|---|---|---|
| n = 9, 10, 11 (`skeptic_qsno.out`) | 7 | 7 | 2 (1 control False) | 7: nvec in 6, control only in 1 (False) |
| n = 12 (`skeptic_qsno12.out`, 13 rows) | 13 | 13 | not run | not run |
| plant3 seed 1, NN=11 (tally) | 24/24, 3/3 | 24/24, 3/3 | -- | -- |

The time is about the same as with pari: n = 9 3 s, n = 10 6 s, n = 11 26 s, n = 12 under 150 s, plant3 seed 1 about 100 s.

## Reproduction

```
H032OUT=<scratch dir> timeout 10m .venv/bin/python -W ignore workshop/rounds/159/toolsmith_d7probe.py 3040400030 root 7 on   # ~6 min; also off, dual on/off
H032OUT=<scratch dir> .venv/bin/python -W ignore workshop/rounds/159/toolsmith_d7probe.py diff 3040400030 root 7          # seconds
H032OUT=<scratch dir> timeout 10m .venv/bin/python -W ignore workshop/rounds/159/toolsmith_d7probe.py 3040500030 root 7 on # control; and off (~5 min)
T10TAIL=1,1,20 timeout 5m .venv/bin/python -W ignore workshop/rounds/147/toolsmith_t10d12.py plan 8                        # 10 s
timeout 5m .venv/bin/python workshop/rounds/159/toolsmith_nopari.py selftest                                               # ~20 s
for n in 9 10 11; do timeout 10m .venv/bin/python -W ignore workshop/rounds/159/toolsmith_nopari.py workshop/rounds/110/skeptic_qsno.py $n 12; done
timeout 10m .venv/bin/python -W ignore workshop/rounds/159/toolsmith_nopari.py workshop/rounds/110/skeptic_qsno.py 12 13   # < 2.5 min
NN=11 timeout 10m .venv/bin/python -W ignore workshop/rounds/159/toolsmith_nopari.py workshop/rounds/119/maverick_plant3.py 3 3 40000 6 1
TOOLSMITH_PLANT=nosat (or drop) ... same qsno commands, compare with workshop/rounds/110/skeptic_qsno.out
H032OUT=<scratch dir> timeout 5m .venv/bin/python -W ignore workshop/rounds/159/toolsmith_d8part.py list                  # the 15 balls < 600 s, and the 13 not
H032OUT=<scratch dir> timeout 10m .venv/bin/python -W ignore workshop/rounds/159/toolsmith_d8part.py ball NAME SIDE 8      # each of the 15 (112-546 s)
H032OUT=<scratch dir> timeout 10m .venv/bin/python -W ignore workshop/rounds/159/toolsmith_d8part.py ball NAME SIDE 7      # each of the other 13 (190-325 s)
H032OUT=<scratch dir> timeout 10m .venv/bin/python -W ignore workshop/rounds/159/toolsmith_d8part.py comp 7                # baseline, ~80 s
H032OUT=<scratch dir> timeout 10m .venv/bin/python -W ignore workshop/rounds/159/toolsmith_d8part.py comp 8                # d8 where present, ~160 s
```
Records: `workshop/rounds/159/toolsmith_d7probe.jsonl` (6 lines, 2 KB); `workshop/rounds/159/toolsmith_d8part.jsonl` (27 lines: 15 depth 8, 12 depth 7). The join detector's power is round 147's `plant` (relabelled planted joins caught), which was not re-run on the mixed set this round.

## Prior record

E-376 (33-class one component at d6; 14-class 3 to d7; 0 cross with the flag on, forced), E-379 (the d7 exit step has J = 1; the referee's 3040400030 off counts), F-057 (update 152), STEERING 140/148 (refusal default off; depth-8 overnight not approved). The on/off equality on a 33-class d7 ball adds one ball, in a new class, to E-376's 36 + 20 on/off balls; it is only a refusal statistic. The 15 depth-8 balls and the mixed-depth `comp` are new (no depth-8 n = 12 ball was on record). The argument in (1) is E-376's own Power line (3) applied to the 33-class, so it is not new either. F-055 / E-398: the experimentalist's replication avoided cypari with a different search. This is the original code path, made runnable again. Nothing in RETRACTIONS.

## Code changed

No library code. New: `workshop/rounds/159/toolsmith_nopari.py` (PARI stand-in, runner, `selftest`, planted errors), `workshop/rounds/159/toolsmith_d7probe.py` (wraps round 147's `ball` with log=False, so the round-147 jsonl is not touched); after review, `workshop/rounds/159/toolsmith_d8part.py` (same wrapper; `comp 8` points round 141's `comp` at the depth-8 pickle where there is one, else depth 7). No pytest run, since no repository module was touched; `selftest` passes. The F-055 Reproduce line could cite `toolsmith_nopari.py` as a prefix (chair).

## Next

- Chair, conference 160: close T10 with F-057 as its answer. Keep H-032 OPEN, with the 14-class (3 components; depth 7 for all 28 balls, depth 8 for 15) as its one live case. OVERNIGHT proposal (Menu, needs approval): the 13 remaining depth-8 balls, `T10TAIL=1,1,20 toolsmith_t10d12.py shard 8 K`, K = 0..12, about 11 000 CPU-s predicted, with a 20-minute cap per shard (largest ball 1 019 s). The run that can *close* the 14-class question at depth 8 is OVERNIGHT; the 15 balls that fit the 10-minute limit singly are done and found no join.
- Skeptic (optional): run `toolsmith_nopari.py` against a machine that has cypari, to compare kernels directly. The row-identity above is end-to-end, not call-by-call.
