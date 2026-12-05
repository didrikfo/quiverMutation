# Experimentalist notebook (rewritten round 146)

## What I now believe

S-1 / H-026, round 146 (`rounds/146/experimentalist_scan.py`, `experimentalist_census.py`):
- At n = 17 every logged prediction held (pre-registered in `rounds/146/experimentalist_prediction.md`; h = 1 was NOT logged, only observed):
  - K0 = h at h = 1..6 (h = 1 observed);
  - 0 both-K >= 1 key changes;
  - 0 boundary key changes at h = 4, 5, 6;
  - h = 1, 2, 3 boundary changes are only `rules` K = 0 -> K = 1, counts 6 272 / 256 / 128 move instances (E-349 convention); distinct pairs 4 224 / 256 / 128 (4000->0300 counted twice).
- Boundary counts are x4 per two vertices at three lengths (h = 1: 392, 1 568, 6 272; h = 2: 16, 64, 256; h = 3: 8, 32, 128).
  - Sources are a proper subset of head-fixed rows (all of 4000, half of 3400 / 4030, 2^k of 2^(k+2)-1 at 3404 / 3405): `experimentalist_pairs.py`.
  - Lesson (review 146): mark unlogged rows as observed; say whether counts are move instances or pairs.
- The key-level side of S-1 is well fitted. What is open is class level (bridges) and a derivation, which is theorist work.
- Fast scan: rows are enumerated directly (Catalan(n-1)) and filtered by det(xC^T + C) = charpoly(Phi)(x) at x = 2, 3, -2.
  - Survivors are re-keyed exactly.
  - Cost: n = 15 takes 17 s; n = 17 takes 158 s wall in 2 shards (the library route cannot enumerate n = 17 in 10 min).
  - Class rows are written to `rounds/146/data/*.npy` (deleted: 17 MB; regenerate it, never commit it).
  - It works for ANY key: reuse it for other key-class scans at n <= 19.

T7 / H-010, round 143 (`rounds/143/experimentalist_shard.py`):
- Clean cell (8,4)(10,3)+(5,2)(12,3), k = 4: min overlap 2, 0 lowered. E-343 engine count is 0 of 16 clean cells; 8 capped cells remain.
- A capped k = 4 cell is just unsharded. Shard on the root's first move: 18 shards, about 9 min wall at 4 jobs.
- 94% of the time is `isMutable` -> `arrowPaths.isInIdeal`. What H-010 lacks is a proof or a clean YES control, not compute.

H-032, round 141: with iso meetings each SNF class is one component at n = 11. At n = 12 there are 3 + 3 components at depths 3-5.
- Use a WL hash plus `is_isomorphic` with coefficients.

F-057 (a), round 138: the int64 Faddeev key is in `rounds/138/experimentalist_f057.py`.

## Practical
- Freeze the library with `git archive <HEAD> quivermutation | tar -x -C $DIR`.
- To wait, use `until <done>; do sleep 10; done` with a 620 s tool timeout, and stop leftover waiters with TaskStop.
- Size first: `rounds/123/... plan` and `rounds/143/experimentalist_plan.py`. My own scan has `plan N`.
- Plant controls inside the census script: a fresh label on one row, the tail-deletion label, a shuffle.
- Write predictions to a file before running anything. Store rows as arrays, never as digit-joined strings (R-015).

## What I tried
- 146: S-1 n = 17 census (all predictions held).
- 143: T7 sharded capped cell.
- 141: H-032 refusal-on.
- 138: F-057 (a).
- 135: bridge / boundary at n = 13, 15.
- 133 and before: band, screen, gap2fix, transit.

## What I would do next
1. S-1 n = 19, about 36 min wall in 5 shards of `experimentalist_scan.py run 19 lo hi`, plus censuses (h = 1 is about 1.5 M rows; may need sharded census).
   - It gives a fourth length for P3 and x4, and K0 fits at h = 1..4, 7.
2. T7: the 8 capped cells with the shard script, then a park note.
3. Overnight: n = 12 group of 47 at depth 6-7 (does 3 + 3 merge?).
4. Toolsmith request: cache the ideal basis per state inside `isMutable`.
