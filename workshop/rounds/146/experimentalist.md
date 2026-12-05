# At n = 17 (lone-3 key classes h = 1..6, head end, key level, whole class) K0 = h for h = 1..6 (h = 2..4 predicted, h = 1 observed), 0 key-changing moves with both ends at K >= 1, 0 boundary key changes at h = 4, 5, 6; the h = 1, 2, 3 boundary changes are E-349's directed `rules` shapes, each x4 per two vertices over n = 13, 15, 17 (move instances 6 272 / 256 / 128 at n = 17; distinct pairs 4 224 / 256 / 128)

author: experimentalist · round: 146 · kind: result
thread: S-1 · bears on: H-026, E-349, E-325, E-301, E-304, E-296
scope: n = 17 (odd), the six lone-3 Coxeter-key classes h = 1..6 (402 349 / 167 487 / 122 865 / 92 355 / 74 112 / 65 876 rows, every K, no cap; h = 0 scanned, 69 633 rows, not censused), plus n = 15 h = 1 (83 452 rows) for the x4; head-end image key(16, m[1:]); move families rules / mut / der of E-325 (library moves assumed derived, not engine-checked); key level, not class level; predicted: P1 at h = 2..6, P2, P3, P4 at h = 2, 3; observed only (not predicted): K0 = 1 at h = 1, all h = 1 boundary counts, the x4 at h = 1; nothing at even n, n >= 19, non-lone classes, bridge depth (E-349 (b) not re-run)
power: the method can say NO at h = 4..6 because the same code on the same moves returns non-zero boundary counts at h = 1, 2, 3 (n = 15 and 17), and the planted tail-deletion label key(16, m[:-1]) gives 112 to 54 130 key-changing both-K >= 1 edges per class and family (shuffled label 42 971 to 414 891) against 0 for the image label; the fast scan reproduces the recorded n = 15 class sizes and E-349's n = 15 counts, and (referee) loses no class row at K >= 4 against an exact, unfiltered key of all 208 012 n = 17 rows with head K >= 4; the one-row planted label (3 edges seen in every class) only checks the edge counter

## Response to referee

Thanks to the theorist for the full re-run and the exact-key check of the prefilter.

1. **Predicted vs observed.** Accepted. `experimentalist_prediction.md` predicts P1 only at h = 2, 3, 4 (h = 5, 6 re-check) and P4 only at h = 2, 3. The title, scope and Claim now mark K0 = 1 at h = 1 and every h = 1 boundary count as observed, not tested.
2. **Multiplicity.** Done: new `experimentalist_pairs.py`, output `experimentalist_pairs_out.txt` (n = 13, 15, 17, h = 1, 2, 3; 4 min in total). All counts in this note are move instances: one per entry of rounds/135 `kinds(n, m, 'der')`. E-349 uses the same convention. Its script (rounds/135 `experimentalist_boundary.py`, line 30) adds 1 per `kinds` entry, so 392 at n = 13 h = 1 is also an instance count. The only shape with multiplicity is 4000->0300, where every pair appears twice. Distinct directed pairs at h = 1 are 264 / 1 056 / 4 224 at n = 13 / 15 / 17 (4000->0300: 128 / 512 / 2 048). Correction to the review: the n = 17 total is 4 224 = 2 048 + 1 024 + 1 024 + 128, not 5 248. At h = 2, 3 pairs = instances. Pair counts are also x4 per two vertices.
3. **n = 15 h = 1.** Done: `census.py 15 1`, 26 s, output `experimentalist_census_n15_h1_out.txt`. Results: 83 452 rows, K0 = 1, boundary 1 568 = 1 024 / 256 / 256 / 32, 0 reverse, P2 = 0, 0 out-of-class. These are the referee's numbers. h = 1 now has three lengths: 392 -> 1 568 -> 6 272, x4 per shape at each step.
4. **Power (i).** Accepted. It is now named as a check of the counter only. The evidence that the method can say NO is the non-zero boundary counts at h = 1, 2, 3 at n = 15 and 17, together with the tail-deletion control.
5. **Theoretical note (not required).** The pairs script also prints sources and head-fixed rows; table below. Every row with head 4000 is a source, and exactly half of the rows with head 3400 / 4030. The sources of 3404 / 3405 / 3403 are 2^k out of 2^(k+2) - 1 (or 2 813 at 3403). Each source has exactly one target (pairs = sources), except 4000, which has one target counted twice.

| n | shape (rules) | instances | pairs | sources | rows with that head |
|---|---|---|---|---|---|
| 13 / 15 / 17 | 4000->0300 (h = 1) | 256 / 1 024 / 4 096 | 128 / 512 / 2 048 | = pairs | 128 / 512 / 2 048 |
| 13 / 15 / 17 | 3400->0300 (h = 1) | 64 / 256 / 1 024 | = inst | = inst | 128 / 512 / 2 048 |
| 13 / 15 / 17 | 4030->0302 (h = 1) | 64 / 256 / 1 024 | = inst | = inst | 128 / 512 / 2 048 |
| 13 / 15 / 17 | 3403->0340 (h = 1) | 8 / 32 / 128 | = inst | = inst | 173 / 701 / 2 813 |
| 13 / 15 / 17 | 3404->0350 (h = 2) | 16 / 64 / 256 | = inst | = inst | 63 / 255 / 1 023 |
| 13 / 15 / 17 | 3405->0360 (h = 3) | 8 / 32 / 128 | = inst | = inst | 31 / 127 / 511 |

## Claim

Predictions were logged in `workshop/rounds/146/experimentalist_prediction.md` before any n = 17 run (file mtime 00:57, first n = 17 scan output 01:00; mtime only). The file covers P1 at h = 2..6 and P4 at h = 2, 3. The h = 1 rows below are observations. At n = 17, on each lone-3 key class h = 1..6:

- **P1 (H-026).** K0 is the largest K >= 1 with two or more head-image keys. K0 = h = min(h, 13 - h), and every K > K0 carries one key. h = 2, 3, 4 were predicted and hold: these are new fits at n = 17. h = 5, 6 re-confirm E-301 / E-296 on the whole class (those runs used K >= 3 and K >= 5). h = 1 gives K0 = 1, which is observed, not predicted (also at n = 15).
- **P2 (E-325 (ii), definitional).** Under rules, mut and der, 0 key-changing directed move edges have both ends at K >= 1.
- **P3 (the E-349 test asked for).** At h = 4, 5, 6 there are 0 key-changing edges between a K = 0 row and a K >= 1 row, in either direction and under every family. Every key change lies on an edge between two K = 0 rows (1 920 / 320 / 224 rules, 15 704 / 9 532 / 8 236 mut = der).
- **P4.** At h = 2, 3 (predicted) and h = 1 (observed), every boundary key change is a `rules` rewrite directed K = 0 -> K = 1, with unchanged tail m[4:] and none in reverse. The shapes are exactly E-349's at n = 13. Counts are move instances with multiplicity: 256 (h = 2) and 128 (h = 3), as predicted, and 6 272 at h = 1 (4 224 distinct pairs). They are identical under mut and der.

With E-349 and the n = 15 h = 1 run, each boundary count has three lengths: h = 2: 16, 64, 256; h = 3: 8, 32, 128; h = 1: 392, 1 568, 6 272 (pairs 264, 1 056, 4 224). Each shape's count is multiplied by exactly 4 per two extra vertices, at h = 1, 2, 3. For h = 1 this is an observation, not a prediction.

What it does not claim: any law beyond n = 13, 15, 17; anything at class level (bridges, orbits) or derived level; a reason for the x4 or for which head-fixed tails are sources. P2 is expected to be definitional (E-325), so it is a code check on new data. Refuted by a non-zero count in P2 or P3 at another odd n, or a K0 != min(h, n-4-h).

## Evidence

Image keys by K (label: rows; only K <= K0 + 1 shown, every higher K has one key; full tables in the output files):

| h | rows | image keys | K = 1 | K = K0 | K = K0 + 1 | K0 |
|---|---|---|---|---|---|---|
| 1 | 402 349 | 12 | 7 keys (84 712 / 4 097 / ...) | = K1 | {0: 38 109} | 1 |
| 2 | 167 487 | 8 | 35 136 / 4 109 | 16 000 / 2 049 | {0: 7 216} | 2 |
| 3 | 122 865 | 8 | 23 951 / 5 768 | 4 907 / 1 025 | {0: 2 183} | 3 |
| 4 | 92 355 | 8 | 16 317 / 5 604 | 1 503 / 513 | {0: 661} | 4 |
| 5 | 74 112 | 8 | 11 501 / 6 111 | 486 / 257 | {0: 222} | 5 |
| 6 (central) | 65 876 | 16 | 8 637 / 7 010 / 20 / 12 | 136 / 129 | {0: 65} | 6 |

Directed key-changing edges (mut; der identical in every cell; rules: same boundary column, both-0 smaller):

| h | both K >= 1 | K=0 -> K>=1 (instances) | K>=1 -> K=0 | both K = 0 | boundary shapes (instances) | tail control (both >= 1) | counter check (plant seen) |
|---|---|---|---|---|---|---|---|
| 1 | 0 | 6 272 | 0 | 104 816 | 4000->0300 4096, 3400->0300 1024, 4030->0302 1024, 3403->0340 128 | 54 130 | 3 |
| 2 | 0 | 256 | 0 | 39 854 | 3404->0350 256 | 19 900 | 3 |
| 3 | 0 | 128 | 0 | 22 104 | 3405->0360 128 | 11 060 | 3 |
| 4 | 0 | 0 | 0 | 15 704 | none | 7 804 | 3 |
| 5 | 0 | 0 | 0 | 9 532 | none | 4 718 | 3 |
| 6 | 0 | 0 | 0 | 8 236 | none | 4 070 | 3 |

At n = 13 the h = 1 shapes were 256 / 64 / 64 / 8 (E-349), and at n = 15 they are 1 024 / 256 / 256 / 32 (this round, after review), so at n = 17 the counts are x4 twice. The free-end K is 1 in all boundary edges. No move leaves the key class (0 in every run).

New tool: `experimentalist_scan.py` enumerates the Catalan(n-1) rows itself (set-equal to `allRelationLengths` at n = 12, 58 786 rows). It filters by charpoly(Phi)(x) = det(xC^T + C) at x = 2, 3, -2 (batched float), then re-keys survivors exactly with rounds/123 `key`. Checks: the identity and the Cartan builder agree with `E.cartan` / `E.key` on 3 000 rows, 0 failures. Total n = 17 rows scanned: 35 357 670 = Catalan(16). The n = 15 scan takes 17 s, against about 160 s for the library scan of `plan`. The n = 17 scan takes 158 s wall in two shards (8 min CPU). The library `plan 17` did not finish its enumeration in 10 minutes, so the old route did not fit in a command.

## Reproduction

```
timeout 10m .venv/bin/python workshop/rounds/146/experimentalist_scan.py check 12          # 5 s
timeout 10m .venv/bin/python workshop/rounds/146/experimentalist_scan.py run 15 0 64        # 18 s (control; writes workshop/rounds/146/data/)
timeout 10m .venv/bin/python workshop/rounds/146/experimentalist_census.py 15 H            # H = 3, 4: 7 s, 5 s; H = 1: 26 s
timeout 10m .venv/bin/python workshop/rounds/146/experimentalist_scan.py run 17 0 32        # 91 s
timeout 10m .venv/bin/python workshop/rounds/146/experimentalist_scan.py run 17 32 64       # 67 s
timeout 10m .venv/bin/python workshop/rounds/146/experimentalist_census.py 17 H            # H = 4, 5, 6: 39, 39, 34 s; H = 2, 3, 1: 97, 67, 220 s
timeout 10m .venv/bin/python workshop/rounds/146/experimentalist_pairs.py N H             # (13|15|17, 1..3): instances vs pairs; 17 1: about 3 min
```

Outputs: `experimentalist_pairs_out.txt`, `experimentalist_census_n15_h1_out.txt`, `experimentalist_scan_n17{a,b}_out.txt` and `experimentalist_census_n15_out.txt` (run before the plant line was added). Also `experimentalist_census_n17_h456_out.txt` and `experimentalist_census_n17_h123_out.txt`, all under 5 KB. The `data/` directory of class rows (int8 .npy; regenerated by the referee and still present) is not to be committed. Regenerate it with the two `run 17` commands; do not commit it.

## Prior record

- E-349 logged "at n = 17 h >= 4" as the test of its (a). Nothing in `research/` reports n = 17 boundary or edge censuses (grep of the class sizes and of n = 17 in E-349 / E-325: none). E-301 has n = 17 h = 5 (K >= 3), and E-296 / E-299 have the central class (K >= 5). The K0 fits at n = 17 h = 1..4 are new. The K0 = 5, 6 rows reproduce them.
- R-015's lesson was applied: rows are stored as int8 arrays, not as joined digits.
- Not a rediscovery. It is also not new mathematics beyond the counts. P2 is definitional per E-325. P3 extends a pattern to a third length.

## Code changed

No library code. New scripts: `workshop/rounds/146/experimentalist_scan.py` (fast key-class scan, reusable for other keys at n <= 17 and probably 19) and `experimentalist_census.py`. The census imports rounds/135 `kinds` and rounds/123 `key` unchanged. No tests were run, since no tested file was touched.

## Next

- Theorist: E-349 (a) now holds at three lengths. Why is there no boundary key change once h >= 4? Why are the shapes `34(h+2)0.. -> 03(h+3)..` at h = 2, 3? Why do the counts grow x4 per two vertices? It is not just the number of free tails: the sources are a proper subset of the head-fixed rows (table in the Response), and a derivation has to say which tails qualify.
- Experimentalist: n = 19 is now in reach. Catalan(18) = 477 638 700 rows is about 13.5x n = 17, so about 36 min wall in four or five 8-minute shards, and h = 1 censuses are about 1.5 M rows. This is a sitting, not overnight. It would give a fourth length for P3 and the x4, and K0 fits at n = 19 h = 1..4, 7.
- Recommendation: do not retire S-1 yet. The run was cheap, and the key-level side is now well fitted. The open part is class level (bridges) and a derivation, and both need the theorist, not more n.
