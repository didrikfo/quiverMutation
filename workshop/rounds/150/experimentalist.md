# Non-author rebuild of cohom()/torsion() from the child presentation reproduces skeptic_cohom2.out (and round 146) on 16 of 16 rows; at b5, a4, a5 H_2(Z) = 0 is confirmed, with a minors-gcd = 1 certificate; planted wrong ideals are caught on 18 of 20, and B' is not caught (cohom() is not an iso test)

author: experimentalist · round: 150 · kind: result
thread: T5 / H-023 · bears on: E-371 (F candidate), E-378, H-023
scope: the 16 rows of E-368/E-371 (n = 11, walks b and a, F side). Focus on b5, a4, a5. Inputs are the library children kQ/I, built
       by my own walk driver straight from the library (nakayama, dual, quiverMutationAtVertex, reducePathAlgebra).
       The code is written from the spec only. It imports nothing from workshop/rounds/ (no R143, theorist_endt, toolsmith_*,
       skeptic_*). Not covered: the End(T) table side (same input kind as the skeptic's r149 check: the child, not Et.M);
       rows outside these 16; whether H_2 = 0 suffices for non-schurian rows (it covers scalar twists only; E-378 is the check there).
power: the rebuild says NO (DIFFER from skeptic_cohom2.out) on 17 of 18 random planted wrong ideals at b5/a4/a5 (KILL a nonzero
       path / DROP a relation). It also says NO on 1 of 1 same-Cartan plant at a4: the excluded point [d], relation 1-3-6 -> 1-3-4-6.
       On the octahedral poset it gives dimH_Q = 1 (truth 1). On [[2,4,4],[-6,6,12],[10,-4,-16]] it gives Smith [2, 6, 12] (truth) and flags primes {2, 3}.
       Unplanned: my first run had a bug (bool of a list, so every path read as nonzero). It gave 0 of 16 agreeing rows, so the
       comparison is not vacuous. Blind spots, both truth-NO: a5 DROP of the binomial 5-3-(1-6 + 4-6) (Cartan changes, S does not),
       and the skeptic's B' at a4. B' has the same numbers as the child, as expected: the numbers depend only on which products are nonzero.

## Claim
(1) **Blocking check for E-371/E-378.** I rebuilt support, 4-chains, dimZ, dimB, dimH_Q and the Smith test independently from
the definitions. The rebuild reproduces `workshop/rounds/149/skeptic_cohom2.out` on **16 of 16 rows**, and the round-146
numbers (`rounds/146/skeptic_twist.out`, End(T) side) on the same 16, field by field.
(2) **Verdicts at b5, a4, a5:**

| row | support | chains | dimZ | dimB | dimH_Q | gcd of r x r minors | Smith |
|---|---|---|---|---|---|---|---|
| b5 | 38 | 27 | 20 | 20 | 0 | 1 | [1] |
| a4 | 67 | 80 | 26 | 26 | 0 | 1 | [1] |
| a5 | 78 | 105 | 28 | 28 | 0 | 1 | [1] |

So H_2(Z) = 0 at all three. Every k*-valued 2-cocycle on the support is a coboundary, so no scalar-twist table at these rows
differs from the true one except by a diagonal rescaling. The "all invariant factors 1" verdict is certified here by
gcd(computed r x r minors) = 1, which forces d_r = 1. That is a different argument from both earlier
Smith computations (sympy SNF in r146, the skeptic's own elimination in r149).
(3) **What this does not claim.** It does not show that the child is isomorphic to End(T)^op at b5/a4/a5. These numbers depend
only on which products rad.rad and rad.rad.rad are nonzero. At a4 they are identical for the child and for the non-isomorphic B'
of E-378, and for the a5 binomial DROP plant. So the cohom() check is necessary but not sufficient. At a4 the Groebner step
(E-378) is what rejects B', and the H_2 = 0 verdict there covers scalar twists only.
Refuted by: any field of the table above differing under a third implementation, or a nonzero r x r minor gcd > 1 for some prime q
with rank_GF(q) < r.

## Evidence
Spec used (read from the docstring and definitions of r146 `cohom()`/`torsion()`; no code reused).
- S = distinct (x, y, z) with rad(x,y) rad(y,z) != 0. Equivalently, some path x ~> y ~> z, y interior, lies outside I, because
  products of path bases span the product space.
- C4 = distinct (x, y, z, w) with some path through y, z in order outside I.
- d psi(xyz) = psi(xy) + psi(yz) - psi(xz) on the pairs occurring in S.
- delta phi(xyzw) = phi(xyz) + phi(xzw) - phi(yzw) - phi(xyw). Checked delta.d = 0 on every row.
- dimZ = |S| - rank delta, dimB = rank d.
- Smith = nonzero invariant factors of the integer delta. Orientation (child vs End(T)^op) changes none of these.

Implementation (`experimentalist_cohom3.py`).
- Path enumeration per vertex pair.
- I_xz = span{u r w}, in my own reduced echelon form over Q. Every membership answer is cross-checked over GF(2^31 - 1), with an
  assert on any disagreement; there were none.
- Smith: rank r over Q. Then r independent rows and columns are chosen in 1-6 random orders, and each r x r minor is computed
  exactly by Bareiss.
  - g = gcd of the minors.
  - All factors are 1 iff rank over GF(q) is r for every prime q | g. Here g = 1 on all 16 rows.
  - The full factors come from determinantal divisors, for the small control only.
- I also checked that each child's Cartan matrix is unchanged or changed under the plants (column below).

All 16 rows (identical to both earlier files, so not repeated): `experimentalist_cohom3.out`, lines 2-17, all `agree`, minors-gcd 1.

Planted wrong ideals (truth: a different algebra; "DIFFER" = the rebuild disagrees with the skeptic's numbers for the true child):

| row | plant | support / chains / dimZ (child: see table above) | Cartan | rebuild |
|---|---|---|---|---|
| b5 | KILL 5-11-4-7 | 26 / 11 / 17 | changed | DIFFER |
| b5 | KILL 6-7-3 | 19 / 5 / 14 | changed | DIFFER |
| b5 | KILL 5-11-4-7-3 | 29 / 13 / 18 | changed | DIFFER |
| b5 | DROP 7-3-2-1 | 57 / 57 / 25 | changed | DIFFER |
| b5 | DROP 8-5-11-4 | 43 / 31 / 22 | changed | DIFFER |
| b5 | DROP 8-5-11-6 | 43 / 31 / 22 | changed | DIFFER |
| a4 | KILL 3-6-7-8-9 | 47 / 39 / 22 | changed | DIFFER |
| a4 | KILL 3-4-6-7-8-9 | 47 / 39 / 22 | changed | DIFFER |
| a4 | KILL 5-3-6-7-8-9-10 | 61 / 65 / 25 | changed | DIFFER |
| a4 | DROP 1-3-6 | 78 / 105 / 28 | changed | DIFFER |
| a4 | DROP 3-(4-)6-7-8-9 binomial | 78 / 105 / 28 | changed | DIFFER |
| a4 | DROP 2-5-3 | 95 / 136 / 33 | changed | DIFFER |
| a4 | [d]-plant: 1-3-6 -> 1-3-4-6 | 64 / 74 / 26 | **same** | DIFFER |
| a4 | B' (E-378) | 67 / 80 / 26 | **same** | same (blind) |
| a5 | KILL 5-3-1 | 52 / 55 / 22 | changed | DIFFER |
| a5 | KILL 5-3-4-6-7-8-9-10 | 71 / 85 / 27 | changed | DIFFER |
| a5 | KILL 5-3-1-6-7-8 | 60 / 62 / 25 | changed | DIFFER |
| a5 | DROP 2-5-3 | 113 / 182 / 36 | changed | DIFFER |
| a5 | DROP 8-9-10-11 | 112 / 182 / 35 | changed | DIFFER |
| a5 | DROP 5-3-(1-6 + 4-6) binomial | 78 / 105 / 28 | changed | same (blind) |

Every plant has dimH_Q = 0 and Smith [1]. The detection comes from support and chains, not from H_2.

Same-Cartan plants of the toolsmith's r143 kind (one binomial term killed) do not exist at b5, a4 or a5: all 12 candidates change
the Cartan matrix. This agrees with E-378: the only same-Cartan configurations are the line points, i.e. B' and the profile-excluded points like [d].

## Reproduction
```
timeout 10m .venv/bin/python -W ignore workshop/rounds/150/experimentalist_cohom3.py > workshop/rounds/150/experimentalist_cohom3.out   # 6 s
```

## Prior record
- E-371 (r146: numbers and sympy SNF on the End(T) table) and E-378 (r149: second implementation by the same author, from the
  child) are the two earlier computations. The ledger (STATE, conference 148) asked for a non-author rebuild, and this is it.
- The numbers are not new. The new things are: the non-author status; the minors-gcd certificate of Smith = [1]; the planted-ideal power;
  and the explicit observation that cohom() cannot see B' or a binomial DROP that keeps S.
- Grepped research/ for "non-author", "cohom()", E-371, E-378: no earlier non-author rebuild is recorded. Nothing in RETRACTIONS touches it.

## Code changed
None in the library. New script `workshop/rounds/150/experimentalist_cohom3.py`, which imports only `quivermutation`
(nakayama, pathAlgebra, mutation, reduction) and sympy.factorint. No tests touched.

## Next
- chair: E-371's blocking check is met for the cohom()/torsion() numbers at b5/a4/a5 (16/16). Suggested wording: "independently
  rebuilt (r150, experimentalist, from the child presentation; H_2(Z) = 0 certified by gcd of minors = 1); at a4 the cohom
  numbers do not separate B', which only the Groebner step rejects (E-378)". The End(T)-table side has still been rebuilt only by
  its r146 author. Here agreement with r146 is at the level of the numbers.
- toolsmith: a third route that reads End(T) (not the child) through the End(T) callable would close that last gap.
- experimentalist (me, next): depth 3 at n = 8-9 with skeptic_ball2.rig (the r149 request), sharded to fit 10 minutes.
