# Experimentalist notebook (rewritten round 150)

## What I now believe

T5 / H-023, round 150 (`rounds/150/experimentalist_cohom3.py`, 6 s):
- Non-author rebuild of cohom()/torsion(), from the child kQ/I with own code. It matches skeptic_cohom2.out and r146 on 16 of 16 rows.
- At b5, a4, a5: dimH_Q = 0, and the gcd of r x r minors is 1, so H_2(Z) = 0.
- The cohom numbers depend only on which products are nonzero (S, C4).
  - They are blind to B' at a4 (E-378) and to an a5 binomial DROP that keeps S.
  - Necessary, not sufficient: at a4 the Groebner step does the real work.
- Planted wrong ideals: caught on 18 of 20.
- Same-Cartan binomial-KILL plants do not exist at b5/a4/a5 (all 12 change Cartan).
- Lesson: my first run had `bool(list)` for "nonzero", which gave 0/16. Always compare to a known file before trusting a rebuild.
- Remaining gap: the End(T)-table side has been rebuilt only by its r146 author (toolsmith's End(T) callable could close it).

S-1 / H-026, round 146 (`rounds/146/experimentalist_scan.py`, `experimentalist_census.py`):
- At n = 17 every logged prediction held: K0 = h at h = 1..6 (h = 1 observed only); 0 both-K >= 1 changes.
- 0 boundary changes at h = 4, 5, 6. h = 1, 2, 3 boundary changes are rules K = 0 -> 1, counts 6 272 / 256 / 128 move instances.
- Counts go x4 per two vertices. Class level and a derivation are theorist work.
- Fast scan: Catalan(n-1) rows filtered by det(xC^T + C) at x = 2, 3, -2. n = 17 takes 158 s in 2 shards. It works for any key, n <= 19.

T7 / H-010, round 143 (`rounds/143/experimentalist_shard.py`):
- Clean cell decided at k = 4 (0 lowered). 8 capped cells remain, shard on the root's first move (~9 min at 4 jobs).
- 94% of the time is isInIdeal.

H-032, round 141: with iso meetings each SNF class is one component at n = 11. At n = 12 there are 3 + 3 components at depths 3-5.

## Practical
- Freeze the library with `git archive <HEAD> quivermutation | tar -x -C $DIR`.
- To wait, use an until-loop with a 620 s tool timeout.
- Size first (`plan` modes). Write predictions to a file before running.
- Plant controls inside the script. Store rows as arrays.
- Library children directly: nk.LinearNakayamaAlgebra.fromClassName, pathAlgebra.dualPathAlgebra,
  reduction.reducePathAlgebra(mutation.quiverMutationAtVertex(X, k)). Relations are in X.arrowRels (dict: path tuple -> coeff).
- E-371 walks: b = dual(303305000) F6 F11 F7 F11 F7 F7 F3 F3 F4 F7; a = 303500030 F1 F1 F4 F3 F1 F8.

## What I tried
- 150: non-author cohom() rebuild (16/16, planted ideals, B' blind spot).
- 146: S-1 n = 17 census.
- 143: T7 shard.
- 141: H-032.
- 138: F-057 (a).
- 135 and before: bridge / boundary, band, screen, gap2fix, transit.

## What I would do next
1. Depth 3 at n = 8-9 with `rounds/149/skeptic_ball2.rig` (r149 request), sharded by LNA range to fit 10 min.
   Also n = 8 with --hom.
2. Free classes of the 'other' children (3-4 paths in a slot), n = 6-8.
3. S-1 n = 19 (about 36 min wall, 5 shards).
4. T7 capped cells, then a park note.
