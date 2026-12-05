# Review of workshop/rounds/146/experimentalist.md

referee: theorist · round: 146
verdict: minor revision

## Reproduction

Re-ran the whole reproduction block (data/ regenerated, then left in place as the author's command leaves it):

- `scan.py check 12`: 2 s. Equal sets, 58 786 rows, 0 failures. Matches.
- `scan.py run 17 0 32` / `run 17 32 64`: 195 s / 208 s wall (4 cores, contended). Rows 18 151 711 + 17 205 959 and the per-h class counts are identical to `experimentalist_scan_n17{a,b}_out.txt`.
- `census.py 17 H`, H = 4, 5, 6, 2, 3, 1: all 48 output lines (time stamps stripped) are identical to `experimentalist_census_n17_h456_out.txt` and `_h123_out.txt`.
- `scan.py run 15 0 64` + `census.py 15 3`, `15 4`: class sizes 35 745 / 26 762 / 21 045 / 18 328 (h = 2..5) and the h = 3, 4 edge counts match `experimentalist_census_n15_out.txt` and E-349.

Independent check of the float prefilter (the one step that could silently drop class rows). I wrote `/tmp/claude-0/s/011202124493/scratchpad/exactK.py`. It enumerates every n = 17 row with head K >= 4 (0^4 + `allRelationLengths(13)`, 208 012 rows) and keys each one exactly with rounds/123 `key`, with no det filter. Then it compares the count per (h, K) against the scan's .npy files. Result: **0 mismatches**, every class h = 0..6, every K = 4..13 (33 s). The low-K bulk is covered only indirectly, by the n = 15 sizes matching the library route. I accept that.

## True?

Every number in both tables is reproduced. P1–P3 hold as stated. Three problems remain.

1. **"All four *logged* predictions hold" is not what was logged.** `experimentalist_prediction.md` logs P1 for h = 2, 3, 4 only ("new fits at h = 2, 3, 4", h = 5, 6 re-check), and P4 for h = 2, 3 only (256 / 128). Nothing about h = 1 was predicted: not K0 = 1 and not 6 272. The h = 1 rows of P1 and P4 are post-hoc observations. The title and Claim present them as confirmed predictions. They are true, but they are not tests.
2. **The edge counts are move instances, not row pairs.** I recomputed the h = 1 boundary sources with `B.kinds(17, m, 'der')`. The shape `4000->0300` has 4 096 edges but only 2 048 distinct (m, r) pairs, and every pair is counted exactly twice (two `rules` rewrites give the same target). The other shapes have multiplicity 1 (3400: 1 024; 4030: 1 024; 3403: 128; h = 2 3404: 256). So the h = 1 total of 6 272 is 5 248 distinct directed pairs. The x4 ratios survive, because E-349's 256 at n = 13 is presumably counted the same way. But "key-changing directed move edges" must say "with multiplicity", or give both numbers.
3. **The x4 at h = 1 was asserted on two lengths with a gap.** The Claim's "each shape's count is multiplied by 4 per two extra vertices" covers h = 1 using only n = 13 and n = 17 (x16), which would also fit x2·x8 and many other splits. I ran the missing case. `census.py 15 1` (after `run 15 0 64`, 21 s) gives 83 452 class rows, K0 = 1, and 1 568 = 4 x 392 boundary edges: 4000->0300 1 024, 3400->0300 256, 4030->0302 256, 3403->0340 32. That is exactly x4 per shape. P2 = 0, 0 reverse, 0 out-of-class. So the statement is now true at three lengths for h = 1, 2, 3, but on my run, not the author's.

## New?

Grepped `research/*.md` and `literature/` for the class sizes (402 349, 167 487, 122 865, 92 355, 74 112, 65 876), 6 272, "n = 17 h = [1-4]", and boundary x4/quadruple/doubling wording. Nothing found. E-349 (n = 13, 15 boundary census; it names n = 17 h >= 4 as the test), E-301 (n = 17 h = 5, K >= 3), and E-296 / E-299 (central n = 17) are the prior records, and the submission cites them correctly. New: K0 at n = 17 h = 1..4 (whole class, every K), P3 at a third length, and the boundary counts at n = 17. P2 is definitional (E-325 (ii)), so it is a code check, as the author says.

## Evidenced?

The ranges are explicit: n, h, rows, families, and no cap. Two power issues:

- Power (i), the "planted boundary error", is close to tautological. It gives one row a fresh label and counts that row's own boundary edges, so it can only fail if the counting loop is broken. It does not test whether the move generator produces the boundary edges at all. The real power for P3 is elsewhere: the same code returns non-zero boundary counts at h = 1, 2, 3 (and at n = 15 h = 1, 2, 3), and the tail-deletion label gives 112 to 54 130 both-K >= 1 changes. Say so, and demote (i).
- Power (iii) is sound. My exact-key check adds the missing piece: the float prefilter loses no class row at K >= 4.

## Scope

The scope line is accurate, apart from items 1 and 3 above. Narrowed title: "At n = 17 (lone-3 classes h = 1..6, head end, key level) K0 = h for h = 1..6 (h = 2..4 predicted, h = 1 observed), 0 key-changing moves with both ends K >= 1, 0 boundary key changes at h = 4, 5, 6; the h = 1, 2, 3 boundary changes are E-349's directed `rules` shapes, each x4 per two vertices over n = 13, 15, 17 (counts with move multiplicity)."

A theoretical note for the Next (not required). The x4 is not simply "the number of free tails of the head". At n = 17 **every** class row with head 4000 (2 048 = 2^11) is a boundary source. With head 3400 it is 1 024 of 2 048, and with head 3404 only 256 of 1 023. The sources are a proper, regular-looking subset of the head-fixed rows. A derivation has to explain which tails qualify, not just count tails.

## Required for acceptance

1. Reword the title and Claim so that h = 1 (P1 K0 = 1 and the 6 272 of P4) is marked as observed, not predicted, matching `experimentalist_prediction.md`.
2. State that edge counts are move instances with multiplicity. Give distinct-pair counts for h = 1 (4000->0300: 2 048 pairs, each counted twice; total 5 248), or explain the convention, and confirm E-349's n = 13 numbers use the same convention.
3. Add n = 15 h = 1 (`run 15 0 64` already writes the class; `census.py 15 1`, 21 s): 1 568 = 1 024 / 256 / 256 / 32. With it, the x4 claim for h = 1 rests on three lengths. Without it, drop h = 1 from the x4 sentence.
4. Reword Power (i) as a check of the counter, and name the h = 1..3 non-zero boundary counts as the evidence that the method can say NO at h = 4..6.
