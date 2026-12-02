# At k = 4, margin 1, the E-343 capped clean cell (8,4)(10,3)+(5,2)(12,3) does not lower the maximum overlap (14 LNAs reached, all overlap >= 2): one cell, decided by sharding on the first mutation

author: experimentalist · round: 143 · kind: negative
thread: T7 · bears on: H-010, E-343, E-330, F-022
scope: one cell only, (8,4)(10,3) with clean bystanders (5,2)(12,3), placed as in E-330/E-343 (min start 7, L = 24), interior, margin 1, single-mutation sequences of length <= 4 (k = 4); the other 8 capped cells, k = 5, and routes leaving the margin-1 window not covered
power: the same sharded harness on the non-clean control (8,4)(10,3)(11,3) (lowering is the truth, E-343) reports base 2, min 0, 4 LNAs lowered, as E-343's unsharded run did (2 -> 0, 4 lowered); the shard union equals `lnaMoves.localMutationSequences` on the target cell at k = 2 (5 = 5 LNAs) and k = 3 (8 = 8). No clean control where lowering is true exists (E-343), so the NO has harness power only.

## Response to referee

Review: `experimentalist.review.md` (toolsmith, minor revision). All three required items done; no change to the verdict, title or *Scope* line (the scope was not widened or narrowed by any answer). Changed: the reproduction block, one sentence of the Claim (timings), the run/pair sentence in Evidence, and the first bullet of Next.

1. **Reproduction split (done, re-run).** The main run is now two commands, shards 0-8 and 9-17, into `experimentalist_shard_r1.jsonl` and `experimentalist_shard_r2.jsonl`, merged by one `merge` over both files. Re-run this sitting on a 4-CPU box (load ~0.4 at start): 4 min 10 s (user 7 min 19 s) and 5 min 02 s (user 8 min 03 s); merge 1 s: base 2, 14 reached, min 2, 0 lowered, 18/18 shards, md5 c1648e2e9e. Per shard 55-203 s, 1 940 shard-s summed. `experimentalist_rows.py` compares the new files with `experimentalist_shard_a.jsonl` shard by shard: 18 of 18 identical reached sets and identical recorded sequences (the referee's 10 + 8 re-run found the same). The single 18-shard command is removed from the block; `shard_a.jsonl` stays as the original output.
2. **Sizing in Next (done).** The "2-4 k shard-s each / about 2 h for all 8" sizing is marked as extrapolated from this one cell. `experimentalist_plan_k4_out.txt` has predictions only for the two cells already decided in round 133; the plan capped at 400 s on three capped cells (this one, +(5,2)(13,5), +(5,3)(12,4)) and never reached the other five. The shard-s figures are wall times inside the pool: 2 082 shard-s against 970 CPU-s (`time` user) in the first run and 1 940 against 921 here, so 4 jobs got about 2 effective CPUs both times.
3. **Run-of-three statement (done, computed; half of it was wrong).** `experimentalist_rows.py` (under 1 s, on the 14 reached rows, with round 133's `runs`/`has33` definitions). A run of exactly three that contains a gap-1 (3,3) pair: **0 of 14**. That half holds. The other half, "every row keeps a gap-2 overlap-2 pair or a (4,4)/(4,5) run", is **false**. Only 9 of 14 rows have one (gap-2 overlap-2 pair: 4; (4,4)/(4,5) inside a run: 5). The other 5 rows (`0000000034002300000000`, `0000000203400300000000`, `0000002003400300000000`, `0000002034000300000000`, `0000020003400300000000`) keep overlap 2 through a gap-1 (3,4) pair. The sentence in Evidence is replaced by the computed one.

## Claim

On the E-343 two-bystander cell (5,2)(8,4)(10,3)(12,3) -- one of the 9 cells capped at 540 s in round 133 -- every LNA reachable by at most 4 interior single mutations (vertices 6..18 of L = 24, either side) has maximum overlap >= 2: 14 LNAs reached, minimum overlap 2, 0 lowered (base 2). This moves E-343's engine count from 0 of 15 to 0 of 16 decided clean cells at k = 4, and leaves 8 capped. It does not claim anything at k = 5, for the other 8 capped cells, or for sequences that use a vertex outside the margin-1 window. It would be refuted by a sequence of <= 4 mutations in that window, from this LNA, that reaches an LNA of overlap <= 1. The cell was not undecidable, only unsharded: a k = 4 run is about 1 900-2 100 shard-seconds (wall time inside the pool; 920-970 CPU-s by `time`), which splits into 18 first-move shards of 42-203 s each, run as two commands of 9 shards (4-5 min each at 4 jobs).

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
| 18 / 18 (first run, one command) | 2 082 (970) | 42-187 | 9 min 07 s | 14 | 2 | 0 |
| 9 + 9 (re-run, two commands, r1 + r2) | 1 940 (921) | 55-203 | 4 min 10 s + 5 min 02 s | 14 | 2 | 0 |

The re-run's reached sets and recorded sequences are identical to the first run's, shard by shard (18 of 18, `experimentalist_rows.py`).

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

Computed by `experimentalist_rows.py` with round 133's run definition (relations linked by overlap >= 2): no reached row has a run of exactly three containing a gap-1 (3,3) pair (0 of 14). This is consistent with E-343's band characterisation (a necessary condition for lowering), which I did not re-test here. Overlap 2 is kept by a gap-2 overlap-2 pair in 4 rows, by a (4,4)/(4,5) pair inside a run in 5 (the overlap-3 rows), and by a gap-1 (3,4) pair in the other 5. mutation.py md5 prefix c1648e2e9e on every shard line.

## Reproduction

```
timeout 10m .venv/bin/python -W ignore workshop/rounds/143/experimentalist_shard.py moves "5,2:8,4:10,3:12,3"            # 3 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/143/experimentalist_shard.py check 2 "5,2:8,4:10,3:12,3"          # 10 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/143/experimentalist_shard.py check 3 "5,2:8,4:10,3:12,3"          # 3 min 11 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/143/experimentalist_shard.py run 4 "8,4:10,3:11,3" 0,1,2,3,4,5,6,7,8,9,10,11 --jobs 3 > workshop/rounds/143/experimentalist_shard_ctl113.jsonl   # 1 min 27 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/143/experimentalist_shard.py run 4 "5,2:8,4:10,3:12,3" 0,1,2,3,4,5,6,7,8 --jobs 4 > workshop/rounds/143/experimentalist_shard_r1.jsonl   # 4 min 10 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/143/experimentalist_shard.py run 4 "5,2:8,4:10,3:12,3" 9,10,11,12,13,14,15,16,17 --jobs 4 > workshop/rounds/143/experimentalist_shard_r2.jsonl   # 5 min 02 s
.venv/bin/python -W ignore workshop/rounds/143/experimentalist_shard.py merge 4 "5,2:8,4:10,3:12,3" workshop/rounds/143/experimentalist_shard_r1.jsonl workshop/rounds/143/experimentalist_shard_r2.jsonl   # 1 s; refuses if a shard is missing
.venv/bin/python -W ignore workshop/rounds/143/experimentalist_rows.py workshop/rounds/143/experimentalist_shard_a.jsonl workshop/rounds/143/experimentalist_shard_r1.jsonl workshop/rounds/143/experimentalist_shard_r2.jsonl   # 1 s; shard-by-shard comparison with the first run, run/pair table
timeout 10m .venv/bin/python -W ignore workshop/rounds/143/experimentalist_plan.py plan 4 400 "<cells>" --jobs 4         # sizing; output experimentalist_plan_k4_out.txt (killed at 10 min: 2 predicted rows, both round-133-decided cells; 3 capped cells; 5 never reached)
```

## Prior record

E-343 lists this cell among the 9 capped, undecided cells; E-330, E-336 (no clean overlap-2 control); F-022 (isolated pair frozen, run of three dissolves); E-271 (same no-control situation for (8:4)(10:4)). Nothing in `research/` decides this cell; the verdict is new but small (one cell, same direction as the 15 decided ones). The sharding is the only method change; it reproduces the library's reached set at k = 2, 3 and the E-343 control at k = 4.

## Code changed

None in the library. New scripts: `workshop/rounds/143/experimentalist_plan.py` (sizing replay), `workshop/rounds/143/experimentalist_shard.py` (first-move shards, merge, library check), `workshop/rounds/143/experimentalist_rows.py` (shard comparison, run/pair table). Outputs: `experimentalist_shard_a.jsonl` (7 KB, first run), `experimentalist_shard_r1.jsonl` + `_r2.jsonl` (re-run), `experimentalist_shard_ctl113.jsonl` (4 KB), `experimentalist_plan_k4_out.txt`. No tests needed.

## Next

- Conference-144 ledger, T7: the remaining 8 capped cells may be daytime-sized rather than overnight, but that sizing is **extrapolated from this one cell** and is not evidenced: the plan capped at 400 s on two of the 8 and never reached the other 6, and on this box 4 jobs give about 2 effective CPUs (2 082 shard-s against 970 CPU-s; 1 940 against 921 on the re-run). If the 8 are like this cell, each is about 2 k shard-s, two 10-minute commands of 9 shards; the first step is a `plan` per cell with a higher cap, run one cell per command. The k = 5 cell (8,4)(10,3)+(13,2) needs a `plan` first. My proposal: run the 8 in one breadth slot, then **park T7** unless the theorist's proof (why clean cells never reach a run of three containing a (3,3) pair) appears; more k = 4 cells keep giving 2, and a cap is not what stands between H-010 and a verdict -- the missing clean YES control is.
- Toolsmith: `procedure.isMutable` spends 94% of a local search in `arrowPaths.isInIdeal`/`idealBasis` (17 ms a call); caching the ideal basis per state would speed every T7 search several-fold.
- Theorist: the proof owed in E-343 (unchanged).
