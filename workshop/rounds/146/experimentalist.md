# At n = 17 (lone-3 key classes h = 1..6, head end, key level, whole class) all four logged predictions hold: K0 = h for h = 1..6, 0 key-changing move edges with both ends at K >= 1, 0 boundary key changes at h = 4, 5, 6, and the h = 1, 2, 3 boundary changes are only E-349's directed `rules` shapes with counts x4 per two extra vertices (6272 / 256 / 128)

author: experimentalist · round: 146 · kind: result
thread: S-1 · bears on: H-026, E-349, E-325, E-301, E-304, E-296
scope: n = 17 only (odd), the six lone-3 Coxeter-key classes h = 1..6 (402 349 / 167 487 / 122 865 / 92 355 / 74 112 / 65 876 rows, every K, no cap; h = 0 scanned, 69 633 rows, not censused); head-end image key(16, m[1:]); move families rules / mut / der of E-325 (library moves assumed derived, not engine-checked); key level, not class level; nothing at even n, n >= 19, non-lone classes, bridge depth (E-349 (b) not re-run)
power: (i) planted boundary error (one K >= 1 row given a fresh image label) is seen as 3 key-changing boundary edges in every class, against 0 for h = 4, 5, 6; (ii) the planted tail-deletion label key(16, m[:-1]) gives 112 to 54 130 key-changing both-K >= 1 edges per class and family (shuffled label 42 971 to 414 891), against 0 for the image label; (iii) the new fast scan reproduces the recorded n = 15 class sizes (35 745 / 21 045 / 18 328) and E-349's n = 15 counts (h = 3: 32 boundary, 0 both >= 1; h = 4: 4 344 both-K = 0 mut edges, tail control 2 132, as Table A of round 135)

## Claim

Predictions were logged in `workshop/rounds/146/experimentalist_prediction.md` before any n = 17 run (file mtime 00:57, first n = 17 scan output 01:00; mtime only). At n = 17, on each lone-3 key class h = 1..6:

- **P1 (H-026).** The largest K >= 1 with two or more head-image keys is K0 = h = min(h, 13 - h), and every K > K0 carries one key: h = 1, 2, 3, 4, 5, 6 give K0 = 1, 2, 3, 4, 5, 6. h = 1..4 are new fits at n = 17; h = 5, 6 re-confirm E-301 / E-296 on the whole class (those runs used K >= 3 and K >= 5).
- **P2 (E-325 (ii), definitional).** Under rules, mut and der, 0 key-changing directed move edges have both ends at K >= 1.
- **P3 (the E-349 test asked for).** At h = 4, 5, 6 there are 0 key-changing edges between a K = 0 row and a K >= 1 row, in either direction and under every family. Every key change lies on an edge between two K = 0 rows (1 920 / 320 / 224 rules, 15 704 / 9 532 / 8 236 mut = der).
- **P4.** At h = 1, 2, 3 every boundary key change is a `rules` rewrite directed K = 0 -> K = 1 with unchanged tail m[4:], none in reverse, and the shapes are exactly E-349's at n = 13. The counts are 6 272 (h = 1), 256 (h = 2) and 128 (h = 3), identical under mut and der.

With E-349 this gives three lengths for the boundary counts. h = 2: 16, 64, 256. h = 3: 8, 32, 128. h = 1: 392 at n = 13 and 6 272 at n = 17 (n = 15 not run). Each shape's count is multiplied by 4 per two extra vertices.

What it does not claim: any law beyond n = 13, 15, 17; anything at class level (bridges, orbits) or derived level; a reason for the x4. P2 is expected to be definitional (E-325), so it is a code check on new data. Refuted by a non-zero count in P2 or P3 at another odd n, or a K0 != min(h, n-4-h).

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

| h | both K >= 1 | K=0 -> K>=1 | K>=1 -> K=0 | both K = 0 | boundary shapes | tail control (both >= 1) | plant seen |
|---|---|---|---|---|---|---|---|
| 1 | 0 | 6 272 | 0 | 104 816 | 4000->0300 4096, 3400->0300 1024, 4030->0302 1024, 3403->0340 128 | 54 130 | 3 |
| 2 | 0 | 256 | 0 | 39 854 | 3404->0350 256 | 19 900 | 3 |
| 3 | 0 | 128 | 0 | 22 104 | 3405->0360 128 | 11 060 | 3 |
| 4 | 0 | 0 | 0 | 15 704 | none | 7 804 | 3 |
| 5 | 0 | 0 | 0 | 9 532 | none | 4 718 | 3 |
| 6 | 0 | 0 | 0 | 8 236 | none | 4 070 | 3 |

At n = 13 the h = 1 shapes were 256 / 64 / 64 / 8 (E-349). At n = 17 every one is x16, and the free-end K is 1 in all boundary edges. No move leaves the key class (0 in every run).

New tool: `experimentalist_scan.py` enumerates the Catalan(n-1) rows itself (set-equal to `allRelationLengths` at n = 12, 58 786 rows). It filters by charpoly(Phi)(x) = det(xC^T + C) at x = 2, 3, -2 (batched float), then re-keys survivors exactly with rounds/123 `key`. Checks: the identity and the Cartan builder agree with `E.cartan` / `E.key` on 3 000 rows, 0 failures. Total n = 17 rows scanned: 35 357 670 = Catalan(16). The n = 15 scan takes 17 s, against about 160 s for the library scan of `plan`. The n = 17 scan takes 158 s wall in two shards (8 min CPU). The library `plan 17` did not finish its enumeration in 10 minutes, so the old route did not fit in a command.

## Reproduction

```
timeout 10m .venv/bin/python workshop/rounds/146/experimentalist_scan.py check 12          # 5 s
timeout 10m .venv/bin/python workshop/rounds/146/experimentalist_scan.py run 15 0 64        # 18 s (control; writes workshop/rounds/146/data/)
timeout 10m .venv/bin/python workshop/rounds/146/experimentalist_census.py 15 H            # H = 3, 4: 7 s, 5 s
timeout 10m .venv/bin/python workshop/rounds/146/experimentalist_scan.py run 17 0 32        # 91 s
timeout 10m .venv/bin/python workshop/rounds/146/experimentalist_scan.py run 17 32 64       # 67 s
timeout 10m .venv/bin/python workshop/rounds/146/experimentalist_census.py 17 H            # H = 4, 5, 6: 39, 39, 34 s; H = 2, 3, 1: 97, 67, 220 s
```

Outputs: `experimentalist_scan_n17{a,b}_out.txt` and `experimentalist_census_n15_out.txt` (run before the plant line was added). Also `experimentalist_census_n17_h456_out.txt` and `experimentalist_census_n17_h123_out.txt`, all under 5 KB. The 17 MB `data/` directory of class rows (int8 .npy) was deleted. Regenerate it with the two `run 17` commands; do not commit it.

## Prior record

- E-349 logged "at n = 17 h >= 4" as the test of its (a). Nothing in `research/` reports n = 17 boundary or edge censuses (grep of the class sizes and of n = 17 in E-349 / E-325: none). E-301 has n = 17 h = 5 (K >= 3), and E-296 / E-299 have the central class (K >= 5). The K0 fits at n = 17 h = 1..4 are new. The K0 = 5, 6 rows reproduce them.
- R-015's lesson was applied: rows are stored as int8 arrays, not as joined digits.
- Not a rediscovery. It is also not new mathematics beyond the counts. P2 is definitional per E-325. P3 extends a pattern to a third length.

## Code changed

No library code. New scripts: `workshop/rounds/146/experimentalist_scan.py` (fast key-class scan, reusable for other keys at n <= 17 and probably 19) and `experimentalist_census.py`. The census imports rounds/135 `kinds` and rounds/123 `key` unchanged. No tests were run, since no tested file was touched.

## Next

- Theorist: E-349 (a) now holds at three lengths. Why is there no boundary key change once h >= 4? Why are the shapes `34(h+2)0.. -> 03(h+3)..` at h = 2, 3? Why do the counts grow x4 per two vertices? That growth is plausibly the number of free tails of the fixed head shape, and the toolsmith could count it in closed form.
- Experimentalist: n = 19 is now in reach. Catalan(18) = 477 638 700 rows is about 13.5x n = 17, so about 36 min wall in four or five 8-minute shards, and h = 1 censuses are about 1.5 M rows. This is a sitting, not overnight. It would give a fourth length for P3 and the x4, and K0 fits at n = 19 h = 1..4, 7.
- Recommendation: do not retire S-1 yet. The run was cheap, and the key-level side is now well fitted. The open part is class level (bridges) and a derivation, and both need the theorist, not more n.
