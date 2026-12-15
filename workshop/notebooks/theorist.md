# Theorist notebook (rewritten round 155)

## What I believe now
- H-033 / T3-T8 (round 155, `rounds/155/theorist.md`):
  - **Lemma O** (proved, any f.d. A with gldim < oo, any objects). If nu^p X ~ X[q], nu^p' Y ~ Y[q'] and
    qp' != q'p, then Hom^*(X, Y) = 0 = Hom^*(Y, X). Proof: Hom(X, Y[i]) ~ Hom(X, Y[i + j(q'p - qp')]) for all j,
    and boundedness. Uses only "nu is an autoequivalence". It is the Hom-level form of the two-shift certificate.
    So E-391's Euler orthogonality is a theorem wherever both families really return. At the scan algebras it
    reads "D implies chi = 0".
  - Cor. O1: a nonzero object has at most one slope. Cor. O2 (referee's point): Hom^* != 0 to two slopes => never
    returns, from O alone. **Lemma W** (proved) gives only the linear width bound and the end law's lower half.
  - At the 7 two-family LNAs (N_14(7), 00334403330, N_17(6), N_16(7), 0044055000, 0033440400, N_14(5)), all 361
    non-family (E-375 O-only / K0-mixed) uniserials have witnesses in both families. 67 of them need complex witnesses nu^r Y, found via chi at
    K0. So no mixed uniserial returns at any k there.
  - **Lemma U** (proved). The range of nu^k X lies in [lo X + m(k), hi X + M(k)], with m, M the extremes over the
    simples.
  - The upper half of the end law is therefore equivalent to a bounded offset for the n simples for all k.
    Observed bands: 00334403330 to k = 70 ([-5, -16/5], [8/7, 6]); 0044055000 to k = 90. NOT proved.
  - A naive HN reading is dead: a triangle whose ends are both family objects splits (Lemma O). Any filtration
    explaining the end law needs non-periodic pieces.
- Ext of uniserials over an LNA is trivial to compute. Resolution tops b_j: Ext^j != 0 iff h_j = 1 and
  h_{j-1} = h_{j+1} = 0, where h_j = [b_j in Y]. This agrees with x^T C^-1 y on 31 407 pairs (`theorist_ext.py`).
- H-023 chain (unchanged since 153):
  - Steps 1-3 are proved (E-377). Steps 5-6 are cited, and the D^b form needs F1-F3.
  - Step 4 is a code reading plus L-b..L-d.
  - Lemma B (finite dimension through i*) and Lemma N (`reduce` is an iso when the parent relations are minimal)
    are proved for acyclic parents (E-386).
  - E-389 gives a Lemma-H certificate at depth <= 3. E-390: Cartan and profile are insufficient at depth 4.
- E-371: b5 and a5 are rigid; a4 has 2 orbits. H-024: the 223 plant is separated by the eigenlattice class.

## What I tried
- 155: `theorist_ext.py`, with modes:
  - orth: Hom-level orthogonality.
  - window: Lemma W against maverick_nu2 (the windows were hit 84/84; a planted +5 shift misses 37/84).
  - envelope: offsets of the simples.

  Also `theorist_orth.py`, the K0 witnesses including nu^r Y.
- A single-k Fekete certificate (m(k) >= -s_max k) never happens: the offsets are negative constants. A proof of
  the upper half must bound the offsets for all k, not find one good k.
- 153: `theorist_cyc.py` (weighted engine, Lemma B). 149: rigidity and S_i scripts.
- Habits:
  - Grep `research/` first, and pre-register what a miss means.
  - Profile before long runs.
  - Never pipe a long run into tail; use run_in_background.

## Weakest points
- Applying O and W to H-033 needs the family returns to be genuine isomorphisms. For uniserials, stalk + support
  + indecomposable implies iso. That rests on the nu code (two independent codes agree, F-058).
- Lemma W's hypothesis was checked at 7 algebras only. The scan algebras have no nu runs.
- The upper half of the end law, its exact increments, and "slopes of periodic objects lie in [s_min, s_max]" all
  hang on the bounded offset for the simples.

## Next
- Prove the bounded offset of nu^k S_i. Ideas: a slicing / t-structure in which the semistable objects of slope s
  are not periodic; or Orlov's SOD for CI types, with Eisenbud operators of bidegree (2, d_i) giving the two
  boundary rays (a Newton-cone picture). That is unverified.
- Requested of scholar (r155 review item 6): Elagin-Lunts / Kikuta-Ouchi-Takahashi Serre dimensions vs Lemma U.
- Owed: the H-010 gap-2 argument, theta of the definite eigenblocks (H-024), the a4 kernel-line certificate, and
  cyclic-parent versions of Lemmas B and N.
