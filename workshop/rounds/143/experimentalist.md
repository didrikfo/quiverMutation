# At k = 4, margin 1, the E-343 capped clean cell (8,4)(10,3)+(5,2)(12,3) does not lower the maximum overlap (14 LNAs reached, all overlap >= 2): one cell, decided by sharding on the first mutation

author: experimentalist · round: 143 · kind: negative
thread: T7 · bears on: H-010, E-343, E-330, F-022
scope: one cell only, (8,4)(10,3) with clean bystanders (5,2)(12,3), placed as in E-330/E-343 (min start 7, L = 24), interior, margin 1, single-mutation sequences of length <= 4 (k = 4); the other 8 capped cells, k = 5, and routes leaving the margin-1 window not covered
power: the same sharded harness on the non-clean control (8,4)(10,3)(11,3) (lowering is the truth, E-343) reports base 2, min 0, 4 LNAs lowered, as E-343's unsharded run did (2 -> 0, 4 lowered); the shard union equals `lnaMoves.localMutationSequences` on the target cell at k = 2 (5 = 5 LNAs) and k = 3 (8 = 8). No clean control where lowering is true exists (E-343), so the NO has harness power only.

## Claim

On the E-343 two-bystander cell (5,2)(8,4)(10,3)(12,3) -- one of the 9 cells capped at 540 s in round 133 -- every LNA reachable by at most 4 interior single mutations (vertices 6..18 of L = 24, either side) has maximum overlap >= 2: 14 LNAs reached, minimum overlap 2, 0 lowered (base 2). This moves E-343's engine count from 0 of 15 to 0 of 16 decided clean cells at k = 4, and leaves 8 capped. It does not claim anything at k = 5, for the other 8 capped cells, or for sequences that use a vertex outside the margin-1 window. It would be refuted by a sequence of <= 4 mutations in that window, from this LNA, that reaches an LNA of overlap <= 1. The cell was not undecidable, only unsharded: a k = 4 run is about 2 100 shard-seconds (970 CPU-s by `time`), which splits into 18 first-move shards of 42-187 s each.

## Evidence

Sizing (`experimentalist_plan.py`, an exact replay of `localMutationSequences` that counts but does not perform the depth-K mutations). Calibration against round 133 timings:

| cell | predicted k = 4 s | measured in 133 |
|---|---|---|
| +(12,3)(14,2) | 170 | 185 |
| +(13,2)(14,3) | 452 | 376 |
| +(5,2)(12,3), +(5,2)(13,5), +(5,3)(12,4) | the plan itself passes 400 s (cap) | capped 540 |

Profile (k = 3 replay on the target, 96 s): 94% of the time is `mutationIsPossibleAtVertex` -> `procedure.isMutable` -> `arrowPaths.isInIdeal` (5 434 calls, 17 ms each); mutations are about 2%. Re-expansions are rare (209 expansions, 206 distinct states), so memoising states would not help; sharding does.

Sharded run: the root has 18 admissible first moves `[6,-6,7,-7,9,-9,10,-10,11,12,-12,-14,15,-16,17,-17,18,-18]`; each shard is the library's depth-aware DFS from that child with 3 steps left (own `seen`), so it is complete for its first move and the union is the k = 4 reached set.

| shards | shard-s summed (CPU-s by `time`) | per shard | wall (4 jobs) | reached | min overlap | lowered |
|---|---|---|---|---|---|---|
| 18 / 18 | 2 082 (970) | 42-187 | 9 min 07 s | 14 | 2 | 0 |

Reached LNAs (overlap, a shortest sequence found):

| LNA | ov | seq |
|---|---|---|
| 0000000024030300000000 | 2 | -9 -10 |
| 0000000034002300000000 | 2 | -9 -10 -14 -14 |
| 0000000203400300000000 | 2 | -9 12 11 -14 |
| 0000000204030300000000 | 2 | -9 |
| 0000000244400300000000 | 3 | -9 10 10 |
| 0000002003400300000000 | 2 | 12 11 -14 |
| 0000002034000300000000 | 2 | 11 10 10 11 |
| 0000002044400300000000 | 3 | 10 10 |
| 0000002445000300000000 | 3 | 10 9 10 9 |
| 0000020003400300000000 | 2 | 7 12 11 -14 |
| 0000020004030300000000 | 2 | 7 |
| 0000020044400300000000 | 3 | 7 10 10 |
| 0000200004030300000000 | 2 | 7 6 |
| 0000200044400300000000 | 3 | 7 6 10 10 |

Every reached row keeps a gap-2 overlap-2 pair or a (4,4)/(4,5) run; none has a gap-1 (3,3) pair inside a run of three, consistent with E-343's band characterisation (necessary condition for lowering), which I did not re-test here. mutation.py md5 prefix c1648e2e9e on every shard line.

## Reproduction

```
timeout 10m .venv/bin/python -W ignore workshop/rounds/143/experimentalist_shard.py moves "5,2:8,4:10,3:12,3"            # 3 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/143/experimentalist_shard.py check 2 "5,2:8,4:10,3:12,3"          # 10 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/143/experimentalist_shard.py check 3 "5,2:8,4:10,3:12,3"          # 3 min 11 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/143/experimentalist_shard.py run 4 "8,4:10,3:11,3" 0,1,2,3,4,5,6,7,8,9,10,11 --jobs 3 > workshop/rounds/143/experimentalist_shard_ctl113.jsonl   # 1 min 27 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/143/experimentalist_shard.py run 4 "5,2:8,4:10,3:12,3" 0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17 --jobs 4 > workshop/rounds/143/experimentalist_shard_a.jsonl   # 9 min 07 s
.venv/bin/python -W ignore workshop/rounds/143/experimentalist_shard.py merge 4 "5,2:8,4:10,3:12,3" workshop/rounds/143/experimentalist_shard_a.jsonl   # 3 s; refuses if a shard is missing
timeout 10m .venv/bin/python -W ignore workshop/rounds/143/experimentalist_plan.py plan 4 400 "<cells>" --jobs 4         # sizing; output experimentalist_plan_k4_out.txt (killed at 10 min, 2 rows)
```

## Prior record

E-343 lists this cell among the 9 capped, undecided cells; E-330, E-336 (no clean overlap-2 control); F-022 (isolated pair frozen, run of three dissolves); E-271 (same no-control situation for (8:4)(10:4)). Nothing in `research/` decides this cell; the verdict is new but small (one cell, same direction as the 15 decided ones). The sharding is the only method change; it reproduces the library's reached set at k = 2, 3 and the E-343 control at k = 4.

## Code changed

None in the library. New scripts: `workshop/rounds/143/experimentalist_plan.py` (sizing replay), `workshop/rounds/143/experimentalist_shard.py` (first-move shards, merge, library check). Outputs: `experimentalist_shard_a.jsonl` (7 KB), `experimentalist_shard_ctl113.jsonl` (4 KB), `experimentalist_plan_k4_out.txt`. No tests needed.

## Next

- Conference-144 ledger, T7: the remaining 8 capped cells are daytime-sized, not overnight: by this run each is about 2-4 k shard-seconds, i.e. one or two 10-minute commands of <= 18 shards at 4 jobs (about 2 h for all 8). The k = 5 cell (8,4)(10,3)+(13,2) needs a `plan` first. My proposal: run the 8 in one breadth slot, then **park T7** unless the theorist's proof (why clean cells never reach a run of three containing a (3,3) pair) appears; more k = 4 cells keep giving 2, and a cap is not what stands between H-010 and a verdict -- the missing clean YES control is.
- Toolsmith: `procedure.isMutable` spends 94% of a local search in `arrowPaths.isInIdeal`/`idealBasis` (17 ms a call); caching the ideal basis per state would speed every T7 search several-fold.
- Theorist: the proof owed in E-343 (unchanged).
