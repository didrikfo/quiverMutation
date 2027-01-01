# F-055's Cartan-lattice test separates the group-of-140 pair and all 7 q_S-carried pairs of E-398 (n = 11, 12; verdicts known since E-269/E-292/E-398), now with a rigorous interval bound; for 4 of the 7 the NO also follows, without q_S, from the parity of C(x,x) on a cyclotomic eigenlattice of rank 2 or 4, and that parity separates the two quipu classes in all of their key groups

author: experimentalist · round: 170 · kind: result (the 8 verdicts themselves are a replication)
thread: H-032/T10/H-024 · bears on: F-055, H-024, E-398, E-366, E-372, E-265, E-269
scope: n = 9..12; E-292's 20 cross pairs (the 140 pair, the 7 pairs, 12 control pairs) and their 20 within-quipu controls; one pair per two-quipu key group (first two quipus), so for the full search nothing about other members or other key groups. Parity certificate: the 4 whole key groups (sizes 54, 372, 754, 54; n = 12) of 4 of the 7 pairs, no other group. Domain as in F-055: S = C + C^T of signature (n-1, 1). Not covered: lam < 1.5 on the NO side, singular S, whether Phi_a and Phi_b are conjugate in GL_n(Z) for the 8 pairs.
power: NO where NO is known without this test or q_S: 12 of 12 pairs whose Phi are not GL_n(Z)-conjugate (SNF of f(Phi), E-259) get NO, in both modes. YES where YES is the truth: 20 of 20 derived equivalent within-quipu controls get an exact integer R with |det R| = 1, and no non-isometric piece. A false NO is the error to fear, and the YES controls can show it: with the enumeration bound multiplied by 0.999 / 0.995 / 0.99, 19 / 6 / 3 of the 20 controls stay YES and 1 / 14 / 17 turn to a false NO (`experimentalist_plant.out`). So the controls as a set detect a bound that is 0.5 to 1 % too low; at 0.1 % too low only one of them notices. The first version's plant, factor 1/2, was vacuous: S_gg = 2, so every solution column has M(x) >= 2, above half of any bound used.

## Response to referee

**Required 1 (the half-bound plant): done.** You are right that it could not fail: S_gg = 2 forces M(x) >= 2, and half the bound is at most 1.13. I re-ran the 20 controls with factors 1, 0.999, 0.995 and 0.99 (`experimentalist_plant.py`, 2 min 56 s) and got your counts: 20, 19, 6 and 3 stay YES. The single false NO at 0.999 is n = 11, size 50, as you report. The *power* line now gives these numbers and calls the factor 1/2 vacuous. The `shrink` mode is dropped from *Reproduction*.

Optional points:
- **Parity over whole key groups: done, claim widened.** I ran it myself rather than only citing you (`experimentalist_groups.py`, 1 min 24 s). All 1 234 LNAs of the four groups match your table: the count is constant on each of the 8 quipu classes (550 LNAs) and matches q_S one to one. Title, scope and claim 2 are changed, with the limit that the count is not finer than q_S here.
- **Float in the signature guard: wording fixed here**, under *Exact mode*. The script's docstring still says "no floats in any verdict", because this answer leaves existing files unedited.
- **Path of `toolsmith.md`: fixed.**
- **Your reverse-direction run** (`exact(B, A)`: 20/20 NO, controls 20/20 YES) is cited under *Evidence* as yours; I did not repeat it.

## Claim

If A and B are derived equivalent of finite global dimension, some R in GL_n(Z) has R^T C_a R = C_b, hence R Phi_b = Phi_a R (H-024). For each of the 8 pairs no such R exists, so the lattice separates the two algebras:

| n | size | a | b | lattice separates? | smallest separating piece found | q_S differs |
|---|---|---|---|---|---|---|
| 12 | 140 | 2223023030 | 2230302230 | **yes** (full search only) | none: all cyclotomic pieces isometric | no |
| 11 | 36 | 222303030 | 230400230 | **yes** | none (only piece is ker(Phi+1), rank 1, equal) | yes |
| 11 | 242 | 222223030 | 224002230 | **yes** | none (same) | yes |
| 11 | 282 | 222230300 | 224002300 | **yes** | none (same) | yes |
| 12 | 54 | 2222303030 | 2302500030 | **yes** | ker (Phi+1)^2(Phi^2+1), rank 4 | yes |
| 12 | 54 | 2302304000 | 2400240030 | **yes** | ker (Phi+1)^2, rank 2 | yes |
| 12 | 372 | 2222240030 | 2230240000 | **yes** | ker (Phi+1)^2, rank 2 | yes |
| 12 | 754 | 2222302300 | 2224002230 | **yes** | ker (Phi+1)^2, rank 2 | yes |

What is new is not the verdicts but two kinds of certificate.
1. **No float in the bound.** E-398 names its float eigenvectors as the weakest step, and E-366's 60-digit enumeration of the 140 pair has "no interval bound". Here the eigenvectors are enclosed in intervals and the enumeration is rational. The 140 NO is now rigorous, up to code correctness.
2. **A q_S-free NO for 4 of the 7 pairs.** E-398 had q_S plus a search only. C(x,x) on the eigenlattice is an invariant of the class, and its parity already differs. In the four key groups of these pairs the parity count is constant on each of the two quipu classes and differs between them, so it separates every cross pair there, not only the named one. It is independent of q_S as an argument but not finer: on all 1 234 members of the four groups the two agree one to one.

It does not claim a q_S-free *reason* for the three n = 11 pairs or a small certificate for the 140 pair: there only the full search (and q_S at n = 11) says NO. An integer R for any of the 8 pairs would refute the claim.

## Evidence

**Exact mode** (`experimentalist_exactlat_exact.out`): KNOWN-NO 12/12 NO, SEVEN 7/7 NO, 140 NO, controls 20/20 YES. On the 140 pair, 50 vectors lie under the bound and 0 have the right moments for either generator; its control has 119 vectors, with 2, 4, 4 candidates.

Why it is rigorous. The search is E-398's: x = R e_g satisfies M_a(x) <= max of a convex function of s^2 at the two ends of a window. Changes:
- lam is enclosed by an exact sign change of charpoly; it is a simple root, because the single non-cyclotomic factor has multiplicity 1.
- p = h(Phi) v with h = charpoly/(x - lam), and q likewise at 1/lam, in 400-bit interval arithmetic.
- M is replaced by a rational Mh with entrywise error <= 2^-60. An exact LDL of Mh - cI bounds |x|^2, and the resulting error is asserted below the margin 2^-20 added to the bound.
- Fincke-Pohst runs in Fractions; moments and the check of R are integer.
- Floats remain only as starting points and scalings, and in the guard that S has signature (n-1, 1) (`eigvalsh`). The referee confirmed that signature exactly, from charpoly signs, for a, b and a2 in all 20 rows.

The referee also ran the search in the other direction, `exact(B, A)`: 20/20 NO, and 20/20 YES on the controls.

Least sure step: the code shares E-398's Cartan builder, moment code and pair rule, so it is not an independent implementation of those.

**Pieces mode** (`experimentalist_exactlat_pieces.out`). For a product g of full primary cyclotomic parts of charpoly, R maps ker g(Phi_b) onto ker g(Phi_a) and preserves C. S is positive definite there, so isometry is a finite exact check. Result: some piece non-isometric on 12/12 KNOWN-NO, 4/7 SEVEN, 0/1 on the 140 pair, 0/20 controls. So "all pieces isometric" is not a YES: it misses 4 true NOs. (The script also tests the projection lattices P_g. They are the C-duals of L_g since det C = 1, so they agree by necessity and are not extra evidence.)

**The parity certificate** (`experimentalist_hand.out`; separate code: library Cartan matrix, own saturation). The number of classes x in L/2L with C(x,x) odd is preserved by R.

| pair (a / b) | C on L, a | C on L, b | odd classes a / b | control a2 |
|---|---|---|---|---|
| 2302304000 / 2400240030 | [[3,2],[2,5]] | [[6,5],[5,6]] | 2 of 4 / 0 of 4 | 2 of 4 |
| 2222240030 / 2230240000 | [[6,5],[5,6]] | [[3,2],[2,5]] | 0 of 4 / 2 of 4 | 0 of 4 |
| 2222302300 / 2224002230 | [[4,3],[3,5]] | [[6,5],[5,6]] | 2 of 4 / 0 of 4 | 2 of 4 |
| 2222303030 / 2302500030 | rank 4, in the .out | rank 4, in the .out | 12 of 16 / 4 of 16 | 12 of 16 |

The first three can be checked by hand. All six rank-2 forms have det 11, and both sides have SNF(S|L) = (2, 22). On one side C(x,x) = 6x^2 + 10xy + 6y^2 is always even; on the other it takes the value 3 or 5. E.g. for 2222302300, x = (1,0,1,0,1,0,0,1,-1,1,0,0) lies in ker (Phi+1)^2 and C(x,x) = 5.

**The parity count over the whole key groups** (`experimentalist_groups.out`). Every LNA in the group of each pair, same factor g; entries are "odd classes, on how many LNAs".

| group (a) | quipu of a | quipu of b | members with no quipu name |
|---|---|---|---|
| 54 (2302304000) | 2 of 4, on 24 | 0 of 4, on 8 | 2 on 16, 0 on 6 |
| 372 (2222240030) | 0 of 4, on 68 | 2 of 4, on 120 | 2 on 184 |
| 754 (2222302300) | 2 of 4, on 204 | 0 of 4, on 80 | 2 on 262, 0 on 208 |
| 54 (2222303030) | 12 of 16, on 34 | 4 of 16, on 12 | 4 on 8 |

Unlike E-372's 223 plant (one genus, a class-number effect), this is a 2-adic difference, and the SNF of S on L does not see it.

**What is left at the other four** (`experimentalist_grams.out`). K = ker of the Salem factor is hyperbolic. At the three n = 11 pairs the discriminant forms of S|K differ, with equal SNF. At the 140 pair the pieces L are isometric, and S|K has equal SNF and equal value histogram. So its NO sits in the isometry class of K or in the glue between K and L; I did not decide which.

## Reproduction

```
timeout 10m .venv/bin/python -W ignore workshop/rounds/170/experimentalist_exactlat.py exact    # 2 min 31 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/170/experimentalist_exactlat.py pieces   # 2 min 0 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/170/experimentalist_plant.py             # planted bounds, 2 min 56 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/170/experimentalist_groups.py            # 1 min 24 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/170/experimentalist_grams.py             # about 2 min
timeout 10m .venv/bin/python -W ignore workshop/rounds/170/experimentalist_hand.py              # 2 s
```

## Prior record

- The NO on all 8 is recorded: the 140 pair in E-269, E-356, E-366, E-398; the 7 by q_S in E-265 and by search in E-292, E-356, E-398. The derived inequivalence of the pairs was already certified by their quipus (E-259). No new pair is separated here.
- E-366 (1) found that SNF and q-histograms of S on each piece split nothing *within* a (SNF, q_S) class. That agrees with the 140 row. The 4 pairs here lie in different q_S classes, so there is no conflict.
- E-372 used an eigenlattice for a planted integer form that is not an algebra. `workshop/cycles/004/plan/toolsmith.md` items 2 and 3 proposed both computations; I found no record of either being run.

## Code changed

None in `quivermutation/`; no tests run. New: `experimentalist_exactlat.py`, `experimentalist_grams.py`, `experimentalist_hand.py`, `experimentalist_plant.py`, `experimentalist_groups.py` and their `.out` files, all under 10 KB.

## Next

- chair: F-055 can say "rigorous interval bound" for its 19 pairs and the 140 pair once refereed. Agenda item 3 is then done, except for the two questions below.
- theorist: for the 140 pair, is K_a isometric to K_b as a lattice with Phi? That decides between "piece" and "glue".
- experimentalist: run the parity count on ker of each cyclotomic part over the remaining key groups (n <= 12; four groups at n = 12 are done above). It is cheap, and H-024 predicts it is constant on every quipu class; one violation would refute H-024 or the quipu naming.
- not done: agenda item 3's "is h a function of the Z-congruence class" and GL_n(Z)-conjugacy of Phi.
