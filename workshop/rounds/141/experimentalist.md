# With `refuseNonTilting` on, each SNF class of the n = 11 key group of 72 is one component of the walk graph on isomorphism classes (59-class by depth 4, 13-class by depth 6, one LNA at depth 7), so each is one congruence class (via H-024, modulo H-023); the refusal changes nothing in-class to depth 7 at the balls checked (0 refusals at depth <= 5; at 7 checked depth-6 balls, 24 of 27 refusals key-changing and 3 cross-class); n = 12 stays 3 + 3 to depth 5 (F-only library balls)

author: experimentalist · round: 141 · kind: result · revised after review (minor revision, maverick)

## Response to referee

1. **Split of `nonTiltingCalls` for all 26 depth-6 and 2 depth-7 13-class balls: not done this sitting.** It needs about 3 300 CPU-s of spy runs, beyond this response step. I reuse the referee's classification of 7 depth-6 balls (table below, under "The refusal changes nothing in-class"). I re-ran one row with the referee's `kk.py` on the edited working tree (mutation.py md5 c1648e2e9e): 303500030 root, depth 6, 94 s, gives 4 refusals, 2 key-changing, 2 key-kept and cross-class, 0 in-class. That matches the referee's row. The wording is narrowed to what is checked: the refusal removes no in-class node at the 7 checked balls. The remaining 19 depth-6 and 2 depth-7 balls are listed under Next.
2. **Power line (3) rewritten.** A refusal-on walk is a chain of J = 0 steps, so a cross-class join is excluded by theorem (Ladkani plus E-308 / E-272). "0 of 767 joined" is a code check, not a test of H-032. The power is (1), the detector can say "crossed", and (2), it catches a planted false join, including a relabelled one.
3. **SNF class to congruence class sentence added** to the Claim: a J = 0 join implies derived equivalence (modulo H-023), and by H-024 derived equivalence implies Phi-equivariant Z-congruence. So one walk component per SNF class means each SNF class is one congruence class, which is the partition H-032 names.
4. **Refusal sentence and title corrected.** The title no longer suggests the refusal-on result differs from the default. It says the refusal changes nothing in-class to depth 7 at the checked balls. The depth-6/7 paragraph now says most refusals are key-changing and inert, and the key-kept ones are E-332's crossing.
5. **Iso rule vs labelled rule named** (referee's Scope point). The iso rule computes components of the walk graph on isomorphism classes, the object H-032 is about. The labelled rule computes the walk graph on presentations, which is the cover of that graph by relabellings. The 13-class duality orbits meeting only at depth 6 is then a distance in the quotient graph. Duality plays no special role in it.
thread: T10 · bears on: H-032, H-015, F-057, E-350, E-332, E-317, E-323, E-216
scope: n = 11 key group of 72 (13 + 59): all 144 balls (each LNA, root and dual side) at depths 3, 4, 5; 13-class 26 balls at depth 6; 305500030 both sides at depth 7. The 59-class was not run at depth 6. n = 12 group of 47 (14 + 33): all 94 balls at depths 3, 4, 5; depth >= 6 not run. Walk = library `mutationSearchDepthFirst` (F only, gate and key guard at defaults, `Visited`), plus the same walk on the dual carried back. There are no mixed F/R walks, so E-323's R-move crossings are outside this scope. Library frozen at HEAD 10c966ac (see Code changed). Total about 6.5 CPU-hours, in shards of at most 10 minutes. Refusals were classified (key-changing / key-kept, in-class / cross) at only 7 depth-6 13-class balls (the referee's `kk.py`, one row re-run); the other 19 depth-6 and 2 depth-7 balls are counted but not classified.
power: (1) The known crossing, with the flag off: at E-332's root 500033030 = dual(303305000), depth 6, the crossing detector finds 1 cross-class node with the flag off and 0 with it on. Node counts are 2377 off, 2376 on; the one node lost is that cross node, so L_in = 0. (2) Two planted errors in the ball files (the detector joining the 59-class LNA 030033030 to a 13-class root): a planted LNA hit is caught by both join rules (crossJoins 1). A planted relabelled node is caught by the isomorphism rule only (crossJoins 1, type iso); the labelled rule misses it (0). (3) Code check, not power: 0 of the 13 x 59 = 767 cross pairs are joined and 0 cross-class nodes appear in any refusal-on ball. A refusal-on walk is a chain of J = 0 steps, so a cross-class join is excluded by theorem (Ladkani plus E-308 / E-272) unless the code has a bug. This line tests the code, not H-032. The power is (1) and (2).

## Claim

Join rule: two LNAs of one key group are joined when their refusal-on balls share a node, up to isomorphism of presentations, or one ball contains the other LNA. Every step taken is then a library J = 0 step, so a join claims derived equivalence modulo H-023.

**n = 11.** By this rule:
- The 59-class is one component from depth 4 on: 2 components at depth 3, 1 at depths 4 and 5.
- The 13-class has 4 components at depths 3, 4 and 5 and 2 at depth 6 (12 + {305500030}). It becomes 1 component when 305500030's balls go to depth 7.
- No pair across the SNF split is joined at any depth.

So at n = 11 the H-032 walk side holds as "one component per SNF class" at this scope. **Link to the partition H-032 names:** a J = 0 join implies derived equivalence (modulo H-023), and by H-024 derived equivalence implies Phi-equivariant Z-congruence. So one component per SNF class means each SNF class is a single congruence class, and the SNF split is the congruence split here.

With the iso rule, these are components of the walk graph *on isomorphism classes*, the object H-032 is about. The labelled rule below computes the walk graph on presentations, which is the cover of that graph by vertex relabellings. These are not thin balls: up to 7 338 nodes per ball. The joins need meetings up to relabelling, as in E-216.

**The labelled-key rule undercounts joins.** With canonical labelled keys alone (`quiversReachedFrom`'s kind of meeting), the counts are 7 + 4 components at every depth 3-6. The shared nodes are isomorphic under a vertex relabelling. All 12 recovered bijections were checked to map one canonical key exactly onto the other.

**The refusal changes nothing in-class at the balls checked.** In F-only balls the refusal never fires at depth <= 5 at n = 11, and never at n = 12 to depth 5: 0 non-tilting calls in 238 + 144 balls. There, "on" equals "off" by construction, and the experiment tests nothing about the refusal. At depth 6 (62 calls in 26 balls) and depth 7 (70 in 2 balls) `nonTiltingCalls` counts every admitted J != 0 step. The refusal runs before the illegal-relation discard and the key guard, so a key-changing refusal is inert: the guard would drop that child anyway. Classified at 7 depth-6 balls (referee's `kk.py`; the 303500030 row re-run by me):

| ball (D = 6) | refusals | key-kept | key-kept and in-class |
|---|---|---|---|
| 223033030 dual | 4 | 0 | 0 |
| 303303022 root | 4 | 0 | 0 |
| 303303020 root | 4 | 0 | 0 |
| 305500030 root | 4 | 0 | 0 |
| 303305000 root | 4 | 0 | 0 |
| 500033030 root | 3 | 1 (cross) | 0 |
| 303500030 root | 4 | 2 (cross) | 0 |

In these balls, 24 of 27 refusals are key-changing. The 3 key-kept ones are E-344's crossing refusals at E-332's two roots, all cross-class. So the refusal removes no in-class node there, and the 13-class depth-6/7 joins do not depend on it, apart from removing E-332's crossing. The other 19 depth-6 balls and the 2 depth-7 balls are not classified.

**n = 12.** There are 3 + 3 components (6, 6, 2 | 13, 13, 7) at depths 3, 4 and 5, with no change. The labelled rule gives 6 + 3, which is exactly E-317's census orbits. This is a lower bound on joins, not a proof of separation. A deeper walk, or an R move, may join these components.

Refutation: a refusal-on join across the split (then H-023 or E-308 fails, or a bug), or a ball pair whose isomorphic meeting does not verify.

## Evidence

Components per SNF class. "iso" = labelled meetings, LNA hits and isomorphic meetings. "lab" = labelled meetings and LNA hits only. Columns 3 to 7 give components (sizes):

| n | class (SNF tail), size | rule | d = 3 | d = 4 | d = 5 | d = 6 | d = 6, 305500030 at 7 |
|---|---|---|---|---|---|---|---|
| 11 | (1,2,2), 59 | iso | 2 (45,14) | **1** | **1** | not run | not run |
| 11 | (1,2,2), 59 | lab | 4 (19,19,14,7) | 4 | 4 | not run | not run |
| 11 | (1,2,4), 13 | iso | 4 (5,5,2,1) | 4 | 4 | 2 (12,1) | **1** |
| 11 | (1,2,4), 13 | lab | 7 (4,4,1,1,1,1,1) | 7 | 7 | 7 | not run |
| 12 | (1,1,20), 14 | iso | 3 (6,6,2) | 3 | 3 | not run | not run |
| 12 | (1,1,20), 14 | lab | 6 (4,4,2,2,1,1) | 6 | 6 | not run | not run |
| 12 | (1,1,12), 33 | iso / lab | 3 (13,13,7) | 3 | 3 | not run | not run |

Ball totals: number of balls; nodes summed over balls; cross-class nodes; non-tilting calls (the number of refusals):

| n, D | balls | nodes | cross | refusals | CPU s |
|---|---|---|---|---|---|
| 11, 3 / 4 / 5 | 144 each | 10 504 / 29 406 / 78 346 | 0 | 0 | 530 / 3 606 / 6 323 |
| 11, 6 (13-class) | 26 | 37 975 | 0 | 62 | 2 363 |
| 11, 7 (305500030) | 2 | 14 288 | 0 | 70 | 959 |
| 11, 6 off (500033030 root) | 1 | 2 377 | **1** | flag off | 160 |
| 12, 3 / 4 / 5 | 94 each | 8 895 / 25 897 / 71 296 | 0 | 0 | 598 / 2 054 / 6 061 |

The depth-4 n = 11 isomorphic joins (`experimentalist_controls.out`):
- 003033030 ~ 500033030
- 303303000 ~ 303305000
- 303500030 ~ 305003030
- 302330400 ~ 303400330
- 302440030 ~ 303304400
- 304400230 ~ 440033030

Depth 6/7 added:
- 303305000 ~ 303500030
- 305003030 ~ 500033030
- 303305000 ~ 305500030 (305500030 at depth 7)

Each bijection was recovered and re-applied; the key is equal in all of them. Hash buckets shared across components contained no false collision. The canonical key is labelled (E-164), so the iso rule is sound, and the labelled rule is conservative.

Within the 13-class, the duality orbits join only through isomorphic meetings. For example, 003033030 and its dual 303303000 first meet at depth 6, through 500033030 ~ 305003030 ~ 303500030 ~ 303305000. This is a distance in the quotient graph (walk graph on isomorphism classes), and duality plays no special role in it.

## Reproduction

```
git archive 10c966ac quivermutation | tar -x -C $LIB     # frozen library (optional; working tree gave identical balls, below)
export QMLIB=$LIB H032OUT=/tmp/experimentalist141
timeout 10m .venv/bin/python -W ignore workshop/rounds/141/experimentalist_h032.py plan 11          # 7 s (plan 12: 16 s)
timeout 10m .venv/bin/python -W ignore workshop/rounds/141/experimentalist_h032.py batch 11 D on K M [TAIL]   # D = 3,4,5 all; 6 TAIL=124
#   shards used: D3 K=3, D4 K=6 (+K=3 resume), D5 K=3 TAIL 124 / K=16 TAIL 122, D6 K=8 TAIL 124; each shard <= 10 min, rerun resumes
timeout 10m .venv/bin/python -W ignore workshop/rounds/141/experimentalist_h032.py ball 11 305500030 root 7 on   # 475 s (dual 485 s)
timeout 10m .venv/bin/python -W ignore workshop/rounds/141/experimentalist_h032.py ball 11 500033030 root 6 off  # power, 160 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/141/experimentalist_h032.py batch 12 D on 12 M           # D = 3,4,5
timeout 10m .venv/bin/python -W ignore workshop/rounds/141/experimentalist_h032.py comp 11 D on [--labelled] [305500030:7]  # < 2 min
timeout 10m .venv/bin/python -W ignore workshop/rounds/141/experimentalist_isoshow.py 11 4   (and 11 6 305500030:7)      # < 1 min
timeout 10m .venv/bin/python -W ignore workshop/rounds/141/experimentalist_plant.py                                  # 30 s
.venv/bin/python workshop/rounds/141/experimentalist_sum.py workshop/rounds/141/experimentalist_balls1[12].jsonl
```

Outputs: `experimentalist_balls11.jsonl` and `experimentalist_balls12.jsonl` (one line per ball), `experimentalist_comp.jsonl` (components with members), and `experimentalist_controls.out` (plants, bijections, working-tree spot check).

## Prior record

**What earlier entries already showed:**
- E-317: the n = 12 census orbits are 6 + 3. Balls to depth 5 hold only J = 0 steps. The labelled counts here reproduce both.
- E-323: n = 11 crossings appear at depth 4 in F/R BFS, and every one uses an R move. That is why the F-only refusal count here is 0 at depth <= 5.
- E-350 (A): at 10 13-class roots at depth 7, L_in = 0. Here 1 root at depth 6 gives L_in = 0. E-350's in-class loss (B) was at n = 9 and is not tested here.
- E-332 / E-344: the refusal removes the step-6 crossing. The power control reuses that fact.

**What is new:**
- Component counts per SNF class with the refusal on.
- One component per class at n = 11.
- The labelled rule undercounts: 7 + 4 against 1 + 1. E-216 made this point at n = 7.
- n = 12 has 3 + 3 components under the iso rule.

No RETRACTIONS entry is touched. R-017 stays retracted: the classes are separated by SNF, and they are not separated by walks.

## Code changed

None in the library or tests. New scripts in `workshop/rounds/141/`: `experimentalist_h032.py`, `experimentalist_isoshow.py`, `experimentalist_plant.py` and `experimentalist_sum.py`.

**The library changed under me.** My start state was HEAD `10c966aceafc2fe1ad70edc4141a467f4ed725a9` with a clean `git diff --stat`. Between my plan run and my first ball, the toolsmith's edits appeared: `arrowPaths.py`, `mutation.py` and `procedure.py`; later also `search.py`. At the end, `git diff --stat` showed 7 files, +138/-93.

Every recorded run used the frozen archive of 10c966ac (mutation.py md5 9e563de793, in each JSON line). As a spot check, I re-ran 4 balls on the edited working tree (md5 c1648e2e9e): 003033030, 305500030 and 030033030 at depth 4 root, and 500033030 at depth 6. Nodes, visits, LNA hits and refusal counts were identical.

## Next

- **Experimentalist (about 3 300 CPU-s, shards of 10 minutes or less): classify the refusals at the remaining 19 depth-6 and 2 depth-7 13-class balls** with `kk.py`. This is referee item 1, not done this sitting. If the in-class key-kept count is 0, the claim becomes "never exercised in-class at this scope".
- **Experimentalist (overnight-sized): the 59-class at depth 6.** About 118 balls at about 3x 6 300 s. It is not needed for the n = 11 claim, but is the only way to see the refusal fire there.
- **Experimentalist (overnight-sized): n = 12 at depth 6-7, 94 balls.** Only there can the refusal matter in F-only walks. At about 3x per level that is roughly 18 000 / 55 000 CPU-s, so an `OVERNIGHT.md` proposal rather than shards.
- **Toolsmith: an isomorphic-meeting option for `quiversReachedFrom` / `meetingPoints`.** The `keyGraph` WL hash plus `is_isomorphic` takes under 2 minutes on 80 000 nodes. The labelled rule hides most of the joins here.
- **Skeptic: re-derive two of the 12 bijections by hand.** Also check that a gauge-only sign difference cannot fake a meeting. The iso rule here includes coefficients, so it can only miss such a meeting, not fake one.
- **Theorist: why the duality orbits of the 13-class need depth 6 to meet.** And whether A ~ A^op is forced here.
