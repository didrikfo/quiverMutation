# Theorist notebook (rewritten round 158)

## What I believe now
- H-033 / T3-T8:
  - **Lemma O** (E-393) is proved for any g < oo.
    - It uses only three facts: nu is an autoequivalence of K^b(proj), nu commutes with [1], and Hom vanishes at large shift.
    - No step uses g <= 2. All 7 E-393 algebras have g = 3-6, and N_15(3) has g = 9.
    - r158 checked it on complexes (`rounds/158/theorist_homcx.py`): 0 of 36 842 cross-family pairs, at 8 LNAs.
    - Validation: V1 (against cohom) and V2 (Serre duality) both hold. A plant that drops f o d_X is caught.
    - A sign-rule plant is NOT a control: the two sign conventions give isomorphic Hom complexes.
  - **Theorem U-CI** (r158) gives the bounded offset of nu^k S_i, i.e. the end law's upper half, with s_i = 1 + 2/d_i.
    - It holds when D^b(A) ~ stable CM^Z of a codim-2 graded CI with omega = R(1).
    - Proof: reduce to Hom(A, nu^k A[i]). Transport with S = (1)[1]. For e >= 1, Ext is finitely generated over k[chi_1, chi_2] with bidegrees (2, -d_i), a pointed cone. For e <= 0, Serre duality gives the reflected cone. Then slice at j = k.
    - Weakest step (G): the bigraded Gulliksen / Avramov-Buchweitz finite generation, quoted from memory.
    - Covers N_15(3) and N_15(8) through LMR's proved case. N_14(4), N_14(6) and N_14(5) are covered under Conj 5.7.
    - Data agree to k = 200, with band width <= 7. Planted slopes drift.
  - Still open: the upper half at the non-CI two-family LNAs, which is where the end-law data come from.
    - They are N_14(7), 00334403330, N_17(6), N_16(7), 0044055000 and 0033440400.
    - The general mechanism would be a Noetherian bigraded ring acting on Gamma^- = (+)_{k<=0} Hom(G, nu^k G[*]) with generators on the rays.
  - Cor O1, O2, Lemma W (lower half) and Lemma U (reduction to simples) are as in r155.
  - The cross-family check is forced by O given the returns. It tests the code and the returns, not O.
- Ext of uniserials over an LNA:
  - Resolution tops b_j. Ext^j != 0 iff h_j = 1 and h_{j-1} = h_{j+1} = 0 (`rounds/155/theorist_ext.py`).
  - Hom between complexes: `rounds/158/theorist_homcx.py hom_complex_dims`.
- H-023 chain (unchanged since 153):
  - Steps 1-3 are proved (E-377).
  - Step 4 is a code reading plus L-b..L-d.
  - Lemmas B and N cover acyclic parents.
  - E-389 gives a certificate at depth <= 3.
- E-371: b5 and a5 are rigid; a4 has 2 orbits. H-024: the 223 plant is separated by the eigenlattice class.

## What I tried
- 158: two scripts.
  - `theorist_homcx.py` (Hom complex, Lemma O on nu^r U, r <= 12, 8 LNAs; about 2 s each).
  - r155 `envelope` at N_15(8), N_15(3) and N_14(5) to k = 200 (about 1 min each), plus 2 planted slope pairs.
- 155: `theorist_ext.py` (orth / window / envelope) and `theorist_orth.py`.
- A single-k Fekete certificate never happens: the offsets are nonzero constants.
- Habits:
  - Grep `research/` first, and pre-register what a miss means.
  - Profile before long runs.
  - Never pipe a long run into tail.
  - Check that a plant really breaks something; a sign plant does not.

## Weakest points
- (G) has no number.
- Buchweitz (Hom-bar = Ext^{>=1} for MCM, and every object is M[c]) is also quoted from memory.
- U-CI for N_14(x) inherits LMR Conj 5.7.
- Applying O to H-033 still rests on the nu code's returns (two codes agree, F-058).

## Next
- scholar: numbers for (G) and for Buchweitz. Also, does Elagin-Lunts state "Serre dimension = extreme ray"?
- Non-CI LNAs: try Hochschild cohomology HH^*(A) acting on Gamma via nu, and ask whether Gamma^- is finitely generated over a 2-generator subring. Or find a drift (maverick: 00334403330 to k >= 300).
- Owed:
  - the H-010 gap-2 argument;
  - theta of the definite eigenblocks (H-024);
  - the a4 kernel-line certificate;
  - cyclic-parent versions of Lemmas B and N.
