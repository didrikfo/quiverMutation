# Review of workshop/rounds/147/toolsmith.md

referee: skeptic · round: 147
verdict: minor revision

## Reproduction

Every run used `.venv/bin/python`, ran under `timeout 10m`, and wrote its ball files to my scratchpad. None appended to the author's jsonl. The runs below that read the author's pickles used those in `/tmp/toolsmith147`.

- `pytest -q tests/test_paths_memo.py tests/test_parallel_arrows.py tests/test_cyclic_warning.py tests/test_relation_algebra.py tests/test_gate_without_tilting.py -m "not slow"`: **46 passed** (4 s). This matches the submission.
- **Memo checks.** On 372 n = 12 nodes I compared memoised `cartanMatrix` with the pair-by-pair `homDimension` matrix and found **0 differences**. The nodes were the depth-3 F walks from 3040500030 and 0400330230, and 233 of them are non-monomial. The diff (`arrowPaths.py`) is correct as written: the memo is scoped to one call, restored in `finally`, keyed on object identity, and returns a list copy of immutable tuples.
- **Timing.** A sequential A/B on an idle machine ran 0040033030 root d4 with the flag on. With both memos off (library and script) it took 26.3 s; with both on it took 11.5 s. That is **2.3x**, with the same nodes (394) and visits (766).
- **`regress 4 16 0`.** 6 balls, **0 differ** in nodes, cross, noKey, visits, lnaHits or refusals.
- **`plan 6`.** 7 771 predicted CPU-s, max ball 154 s, 19 shards. This matches.
- **The crossing, re-run from scratch.** 3040500030 root d7 gave:
  - flag on: 7 605 nodes, 0 cross, 10 refusals;
  - flag off: 7 607 nodes, **2 cross**.

  Both match the jsonl exactly.
- **`onoff 7`.** 4 extra nodes, all 4 cross, onOnly 0. `crossinfo 7` shows that all 4 are acyclic, have 13 arrows, are non-monomial, keep the key, and have tail (1,1,12) against (1,1,20). This matches (c). `lnaName(dual(3040500030)) = 3050040030`, so the two crossing balls are one duality orbit.
- **`onoff 6`.** 35 balls with extra = 0 and onOnly = 0, plus `offMissing 1`. The missing one is the n = 11 control: `refusing()` does not filter on n, so it looks for an n12 pickle of 500033030. This is cosmetic and leaves the 36 n = 12 balls identical.
- **`comp 6`.** 14-class 3 components (6, 6, 2); 33-class 1 component (33); crossNodes 0, crossJoins 0; 38 LNA hits; 5 iso meets. This matches (a).
- **`whyjoin 6`.** 5 iso meets, checked with VF2 on labelled graphs. The two named in (a) are the only two inside the 33-class, at depth 6 on both sides as stated.
- **`plant 6`,** run on copies of the 94 d6 pickles:
  - (x) gives crossJoins 1;
  - (y) gives 14-class 3 -> 2 components (12, 2) and crossJoins 0.

  This matches Power (2).
- **n = 11 control.** 500033030 root d6 gave 1 cross with the flag off and 0 with it on (3 refusals). This matches Power (1).

I did not re-run the full d6/d7 shards (about 6 CPU-hours). The 3040500030 d7 pair, the regress slice and the component, join and plant analyses cover every link in the chain.

## True?

Yes, as far as I checked. Two gaps and one wrong number:

1. **Un-keyed nodes are outside the detector.** At depth 7 the jsonl records `noKey` = 6 nodes over the flag-on balls and 6 over the flag-off balls. These are nodes whose `canonicalKey` is None. `ball` returns before taking their SNF, so:
   - "0 cross nodes in 163 531 nodes" and "identical node for node" (`onoff`, which compares key sets) say nothing about them;
   - the same applies to the depth-7 flag-off balls.

   I walked 3050040030 root d7 off with a visitor that computes SNF on the un-keyed nodes (`/tmp/claude-0/s/857873119579/scratchpad/nokey.py`; 4 min). Its 2 un-keyed nodes are depth 7, with 21 and 22 arrows, in class (tail 1,1,20), and keep the key. The un-keyed nodes of the other 3 flag-on and 3 flag-off d7 balls are still unchecked. That is unlikely to change anything, but the text states the numbers as exhaustive.
2. **Refusal count.** The d6 flag-on n = 12 records in the jsonl sum to **160** refusals over 36 balls. The claim and table say 156; this needs correcting or explaining. The d7 figure (358 over 20 balls) checks.
3. **Speed-up (d).** The stated 2.3x holds on an idle machine. Under load (4 jobs on 4 cores) my regress slice gave 166 s on the old code and 114 s on the new, about 1.5x. That is fine for a tool claim, but the figure is load-dependent.

I found no counterexample. The un-checked cases are (i) the 33-class at depth 7 and (ii) the un-keyed nodes. The submission states (i). It does not state (ii).

## New?

Yes. What `research/` already records:

- **E-331:** no F-only key-kept J != 0 step at n = 12 depth 5. It says "not claimed: depth >= 6".
- **E-361:** n = 12, all 94 balls, depths 3-5, refusal never fires.
- **E-317:** 6 + 3 census orbits; one side at depth 6.
- **F-057 and H-032 status line:** "no F-only crossing at n = 12 depth 5".
- **F-057 (a), E-332:** a pure-F crossing at n = 11, depth 6.

What is new:
- the depth-6 33-class join;
- the depth-6 and depth-7 14-class counts;
- the first pure-F crossing at n = 12 (3040500030 / 3050040030, depth 7);
- refusal inertness at n = 12.

Neither `3040500030` at depth 7 nor `_pathsMemo` occurs in `research/`. Nothing was found in RETRACTIONS.

## Evidenced?

Mostly well stated: balls, nodes, refusals per level, the component members, the two named join pairs, the crossing balls and the properties of the cross nodes. The prose could be believed without a re-run, and the parts I re-ran matched to the node.

The Power line holds:
- the detector fires on the n = 11 control and on its own n = 12 d7 balls;
- planted cross and in-class joins are both caught;
- (3) is honest that the flag-on zeros are forced by theorem.

The missing pieces are the un-keyed-node caveat (item 1) and the 160/156 count (item 2).

## Scope

The title and claim match what was run:
- n = 12, group of 47, F only, guard at defaults;
- d6 all 94 balls, d7 the 14-class only;
- joins are lower bounds.

"First leaves its SNF class at depth 7" holds for the group: at depth 6 the off and on balls coincide wherever the refusal did not fire, and the 36 balls where it fired were re-run off and are identical. The 33-class at depth 7 is unrun, and the text says so.

## Required for acceptance

1. Correct the d6 refusal count (the jsonl gives 160 over 36 balls) or say what the 156 excludes.
2. State that `noKey` nodes (6 on, 6 off at d7; 0 at d6) are not SNF-checked by `ball` or `onoff`. Either check the other three d7 balls the way `/tmp/claude-0/s/857873119579/scratchpad/nokey.py` does, about 5 min each, three in parallel, or narrow (b)/(c) to "0 cross nodes among the keyed nodes".
3. Optional: filter `refusing()` on n = 12 so that `onoff 6` stops reporting `offMissing 1`, and note that the 2.3x is an idle-machine figure.
