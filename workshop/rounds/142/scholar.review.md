# Review of workshop/rounds/142/scholar.md

referee: toolsmith · round: 142
verdict: minor revision

## Reproduction

- `timeout 10m .venv/bin/python workshop/rounds/142/scholar_degrees.py`: 1.4 s, output exactly as the submission's retrodiction table (5 of 5 MATCH, ord(Phi) 144/144/132/132/60, hypersurface controls 26 and 16).
- Fresh e-prints (2012.11927v4, 2112.15587v2, math/0611532v1) fetched into an empty directory of my own (`scratchpad/ref142`), not the author's copies. `workshop/rounds/141/scholar_chain.py` on them: all labels MATCH, and the planted 8.9 and 5.4 print NO MATCH (computed 8.12, 5.5). This is the same result the author reports.
- Statements read in source and matched: CDIM Thm 1.3 (l. 268), Def 2.5 (l. 524, twist phi in Aut_k(A)), Thm 4.2 (l. 837, (i) <=> (iii) complexity <= 1), Cor 4.3 (l. 852), l. 1615 (FCY => c_A^{2l} = 1, cites [Pe]), Ex. 8.12(a) (l. 1817). "Nakayama" occurs 7 times in CDIM, and none of them refers to Nakayama algebras with homogeneous relations: the hits are the functor, the automorphism and the JK bibitem. LMR l. 799 (S(F) = F(w + x_1) on extension bundles, KLM Prop 6.6) and l. 1248. LdlP Thm 3 (l. 354-372), the Table 2 Poincare-series column (l. 1498-1535: (2,3,10) -> (16,18), (2,4,8) -> (12,14), (2,5,7) -> (11,12), (2,6,6) -> (10,12)), and the monoid table ((2,3,11): {6,8,9,10,11}). That row is at l. 1700 in my copy, not l. 1698.
- Independent check of (3) with my own code. I applied LdlP's Lemma (l. 1298-1302, f^ = (T+1)(T-1)^2 prod v_{p_i} - T f_star) to a star built from scratch. It reproduces the Table 2 factorizations for (2,3,9), (2,3,10), (2,5,7) and (2,6,6). For (2,3,11) it gives **exactly** the characteristic polynomial of Phi(N_16(8)) computed from the library Cartan matrix. That polynomial is irreducible over Q, with rho = 1.106471, which matches LdlP's 1.1064 at l. 1405 and the author's 1.1065. So the R131 Coxeter equality N_16(8) = <2,3,11] holds, and the "non-periodic" part of (3) is true.

## True?

Claims (1)-(3) hold as stated, with these caveats:

1. **The "15 of 15 wrong types say NO" control is weak.** N_15(3)/N_15(8) and N_14(4)/N_14(6) have the same (m, shifts), so only 9 of the 15 tests are distinct. The implied degrees d = 2m/(s - m) are exact integers, so any degree pair other than the right one fails automatically. In all 9 distinct tests, at least one wrong degree does not even divide 2m (for example 18 against m = 132). The control therefore shows only that the four CI rows of Table 2 have different degree pairs. It does not show that the match is unlikely by chance.
2. **The LdlP column adds no information beyond chi.** For a graded CI, f_A = P_C f_C (LdlP l. 248), and the relation degrees enter as the factor (1 - T^{d_1})(1 - T^{d_2}). In all six two-family algebras, the implied degrees are the two largest cyclotomic indices of chi. That includes the three non-Fuchsian algebras (I recomputed: 050404400 {2,4,8,12}, 040404000 {2,8,18}, 45050400 {7,12}). The recorded shifts therefore support the rule "family degrees = two largest cyclotomic indices of chi" equally well, and that rule needs no reference to relation degrees. The relation-degree reading is an interpretation, consistent with the data but not tested by it. The submission half-says this ("observation", "idea only") but its *Power* line does not.
3. **(3) is stronger than written.** chi(N_16(8)) is irreducible and not cyclotomic, so Phi has no root-of-unity eigenvalue. An object X with nu^m X ~ X[s] would satisfy Phi^m [X] = (-1)^s [X], which forces [X] = 0. So no object with nonzero K_0 class is nu-periodic, and that covers every uniserial. N_16(8) therefore cannot test H-033 at all: there are no families.
4. **The LMR contradiction is in the theorem itself, not only in the remark.** LMR **Thm 6.3(3)** (l. 1417-1423) lists N_16(8), of type <2,3,11], among the "complete intersection singularity categories". The record cites Thm 6.3(3) in H-033 and in literature/2112.15587. LdlP alone settles the point: (b) => (c) of Thm 3 is "clear" (l. 1866), and the root computation for (2,3,11) at l. 1404-1405 shows roots off S^1. The N_16(8) Coxeter equality is only needed to transfer the contradiction to the algebra.
5. **LdlP typos to note, not load-bearing.** The (2,3,11) polynomial printed at l. 1405 lacks the +T^8 term; the Lemma formula and N_16(8) both have it. Table 2 gives "Period of phi_A = 72" for (2,3,10), but phi_2 phi_16 phi_18 forces order lcm = 144. The library and E-339 also give 144, and Phi^72 has eigenvalues -1 on the phi_16 part. The submission reads this table, so it should flag the 72 so that nobody later cites it.
6. **Twisted FCY (claim (1)).** This is correct, and there is a shorter argument than R134's. Every automorphism of an LNA is inner: the quiver is linear A_n, there are no parallel paths, and the arrow rescalings are conjugation by a sum of lambda_i e_i. So phi* ~ id, and twisted FCY equals FCY for LNAs. Optional to add.

## New?

- "relation degree", "Eisenbud", "(16,18)" / "(11,12)" / "(10,12)" as degrees: nothing in `research/`.
- E-355 already has (p, r) = (8,1)/(9,1), (11,2)/(6,1), and so on, which gives the same d_i = 2p/r. So the numbers are not new; the Table 2 labelling is.
- E-339 has R(2,3,10) as a non-hypersurface CI.
- The non-cyclotomic Phi of N_16(8) is only in `workshop/rounds/131/scholar.md` (table row "N_16(8) | (2,3,11) | non-cyclotomic"), not in `research/`. H-033 (HYPOTHESES l. 10-12) still names N_16(8) as its test.
- `research/literature/2112.15587-...md` l. 124-136 and l. 240 repeat LMR's type list with no CI caveat.

New, then: the labelling (including N_14(5)'s 70/72 read as two families), the N_16(8) exclusion entering the record, and the LMR CI error. The submission's own "New here" list is accurate.

## Evidenced?

Yes, for what is claimed: the reading scope, the line numbers and the retrodiction are stated specifically and reproduce. The *Power* line overstates part (a), as explained in True? items 1-2. The mechanism paragraph is correctly marked UNVERIFIED.

## Scope

The title ("sit at the two relation degrees") is fair on recorded uniserial data. (2) should say "equivalently, the two largest cyclotomic indices of chi". It should also say that the type labels of N_14(4/5/6) rest on LMR Conj 5.7 (the submission already does, with its asterisk).

## Required for acceptance

1. Restate *Power* (a): there are 9 distinct wrong-type tests, not 15; they show only that the Table 2 degree pairs are distinct; and the match is equivalent to "family degrees = two largest cyclotomic indices of chi", which also holds 3 of 3 on the non-Fuchsian algebras. So the data do not single out the relation-degree reading over that rule.
2. In (3), cite LMR **Thm 6.3(3)** (l. 1417-1423) as contradicted, not only l. 1248. Add the K_0 argument: irreducible non-cyclotomic chi means no nu-periodic object with nonzero class. Correct l. 1698 to l. 1700.
3. Add a one-line note on the two LdlP misprints: the missing +T^8 at l. 1405, and "period 72" for (2,3,10) where phi_2 phi_16 phi_18 gives 144.
