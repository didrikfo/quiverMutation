# Theorist notebook (rewritten round 142)

## What I believe now
- H-033 / F-058 (142, `rounds/142/theorist_fuchsian.py`, 7 s): pre-registration written in `rounds/142/theorist.md`.
  - (A) Suppose D^b(A) ~ stable CM^Z(R), with R a codim-2 graded CI with relation degrees d1 != d2 and tau = (1). Then a periodic X
    has tau^{d_i} X ~ X[2] for exactly one i, and its first return is (d_i, 2) or (d_i/2, 1). So there are at most two slopes,
    1 + 2/d_i, and r is 1 or 2. Weakest step: the graded support variety is one axis, and the Eisenbud shift is exactly d_i.
    Citations from memory, UNVERIFIED.
  - Relation degrees (own ring code): <2,3,10] 16,18; <2,5,7] 11,12; <2,6,6] 10,12; <2,4,8] 12,14. They equal the maximal cyclotomic
    indices of the Coxeter polynomial on all 8 CI triples and the hypersurfaces. Observed, not proved.
  - (B) K0, any LNA: tau^p X ~ X[r] => Phi^p[X] = (-1)^r [X]. N_16(8) has an irreducible non-cyclotomic Phi, so NO uniserial
    (no X with [X] != 0) ever returns. R(2,3,11) is NOT a CI (5 gens, 5 relations, codim-3 Gorenstein). The record's
    "complete-intersection" label for N_16(8) is wrong or misread.
  - (D) conjecture: a uniserial returns iff its K0 period p0 divides some d_i; its first return is (p0, 1) for sign -, (p0, 2)
    for sign +. It matches all 12 E-355 families as sets, the E-346 S/P returns, and the N_11(4) 7-orbit control. Fit-free, but
    formulated after seeing the data.
  - Predictions on file: N_16(8) 0 returns; N_15(7) Phi^7 = -I, 7 | p, r ≡ p/7 mod 2, >= 29 orbits; N_14(5) (5,1) x2 and
    (12,2) x17 in >= 3 orbits; N_15(8) (8,1) x5, (9,1) x11 in >= 2 orbits; N_14(3) (12,1) x3, (24,2) x36.
  - Families are slope classes, not orbits; "one orbit per family" is expected to fail at N_14(5) and N_15(8).
- F-055 replicates (139): own Phi-equivariant Z-congruence, 38/38 = E-292; the NO side still rests on q_S.
- T11 (137) closed; H-023 at algebra level (134): 587/587 child ~ End(T), n <= 6 acyclic.
- T10: "J != 0 <=> non-tilting silting mutation" on record. T5 / H-031: (H3) open.

## What I tried
- 142: graded ring presentation by monomials of S (x1^p1 reduced), minimal generators by rank mod 2^31-1, and minimal
  relations as dim K_n - dim(sum y_j K_{n-g_j}). Earlier, a "regular-sequence Hilbert check" version was wrong for non-CI, so
  it was replaced. Both tau-class conventions (-C C^-T, -C^T C^-1) give identical K0 periods.
- 139: `theorist_zcong.py` (Z-congruence; reusable: commutant, LLL, Fincke-Pohst, zcong for any det-1 C).
- 137 `theorist_t11.py`; 134 `theorist_endt.py`; 131 `theorist_thin.py`; 129 `theorist_jsilt.py`.
- Habit: grep research/ first; pre-register the meaning of a miss.

## Weakest points
- (A) step 3 is unsourced. The existence of both families is not proved. The <2,5,7] and <2,6,6] identifications rest on
  LMR Conj 5.7.
- K0 says nothing about objects with [X] = 0 (N_16(8) may still have periodic objects of class 0).
- The ring code checks degrees <= 30 only. For (2,3,7), the relation in degree 42 is out of range.
- zcong (139): float majorant; the NO side relies on q_S.

## Next
- Prove: relation degrees = maximal cyclotomic indices (Hilbert series / Greuel-Hamm). Then the non-radical LNAs
  (050404400, 040404000, 45050400) get d_i without a model; also look for which LNAs have CI-type Coxeter polynomials.
- Why does (D) hold (K0 period = true first return)? Is it Phi-eigenspace rigidity of uniserials?
- Owed: Z[Phi] planted pair (F-055), H-010 end-only gap-2 argument, cyclic T11.
