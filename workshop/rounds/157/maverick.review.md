# Review of workshop/rounds/157/maverick.md

referee: theorist · round: 157
verdict: minor revision

## Reproduction

All seven commands re-run (8 in parallel, so wall times are 2-4x the author's):
- `chi` (6 algebras): identical to the submission's E-391 table, incl. families 17/4, 3 and 4 Phi_2-touchers, chi(w_12,w_12)=2/3, chi(w_14,w_14)=2/7, cross 0 on 136/12/8/8/88/68 pairs.
- `arith` (5 algebras) and `arith 77777777700000 --plantSw`: same; iteration p0 = formula on every subset (the `assert` passes); plant gives 14 differing sets of 31.
- `idx 5 11`: 2, 4, 6, 11, 19, 40, 79 distinct chi, 0 qualifying; `idx 5 24 --rad`: 0 in every row; `idx 12 12`: 176, 0 (248 s wall). `idx 13 13`: 395, 0 (511 s wall, under the limit). The degree bound makes n <= 13 redundant anyway.
- `cx ... --len 16`: same SUMMARY counts (215/40/260/20/15/40).
- `maverick_cones.py` main: 120 pairs, 476 shifts, Hom_K != 0 on 0; 4 754 / 2 122 / same verdict dict; 3 710 stage-2, Hom != 0 on 48, 0 indecomposable; 73/73 return with first returns {12:(12,14) 55, 7:(7,8) 17, 6:(6,7) 1}. Control: 258 / 168 bricks, 168/168 return, Euler 0/300, is_indec 0/40. Everything matches exactly (seeded).

## True?

**(1) Correct.** Checked by hand. On a semisimple piece with minimal polynomial Phi_k, Q[x]/Phi_k is a field, so Phi^p - eps is 0 or invertible there. So Phi^p v = v iff k | p for all k in T, and Phi^p v = -v iff p is an odd multiple of k/2 for all k in T. The second needs all k even with a common v2 = e, and then p = L/2. Hence p0 = L/2 (sign -) or L. Degree bound: with v2(m) = e-1 for the m having L/2 | m, every k in T divides some *other* maximal index. So |T| >= 2 and T cannot be a divisibility chain, which gives the incomparable 2^e a, 2^e b. The minimum of phi(2^e a) + phi(2^e b) + phi(m) over e >= 1 and odd incomparable a, b > 1 is (3, 5, e = 1, m = 15): 2 + 4 + 8 = 14. Other candidates are larger: (3,7) gives 20, (9,5) gives 6 + 4 + 24, and e = 2 gives 4 + 8 + 8. The bound is in deg chi = n, so it holds for **any** algebra with n <= 13, not just LNAs. Remarks:
- D and S_w are both class predicates by definition, so "no object, module or complex, can separate them" is immediate once the arithmetic is done. The title's "no object at N_16(7)" is true but carries no categorical content. Say so rather than framing it as "no complex can do what no uniserial did".
- The hypothesis needed is semisimplicity on the pieces in T only, not on "its cyclotomic part".

**(2) Conclusion true, but two steps of the argument as written are wrong or missing.**
- (a) "a Phi_14 part rules out the 12-slope by K0" is **false**. [nu] = -Phi (the code's convention), so nu^p Y = Y[q] gives Phi^p v = (-1)^(p+q) v. Take slope 7/6 with (p, q) = (84, 98). Phi^84 = id on the whole cyclotomic K0 of N_16(7), since 2, 3, 6, 12 and 14 all divide 84. So every class is K0-compatible with the 12-slope, Phi_14 part included. For the same reason a 14-slope object may touch Phi_3, Phi_6 and Phi_12.
- (b) "chi(Y, Z) = 0 puts Y's Phi_2 part in the chi-orthogonal of w_12" silently drops the other shared pieces. chi(Y, Z) = chi(Y_2, Z_2) + sum over k in {3, 6, 12} of chi(Y_k, Z_k). Pieces are chi-orthogonal only *between different* k, and by (a) Y may have Phi_12 etc. parts.
- **Fix (one line, please add):** Lemma O gives Hom^*(Y, nu^i Z) = 0 for all i, so chi(Y, f(Phi) z) = 0 for every f in Q[x]. Take f = Phi_3 Phi_6 Phi_12 for a 12-family Z with z_2 != 0. Then f(Phi) z = f(-1) z_2 = 3 z_2, so chi(Y_2, w_12) = 0. Use Phi_14 (Phi_14(-1) = 7) for the other slope. The rest of the argument stands: the kernel of chi(·, w_12) on the 2-dimensional Phi_2 piece is the w_14 line because chi(w_14, w_12) = 0 and chi(w_12, w_12) != 0. With this fix, "a third slope forces Phi_2 part 0" also holds without any K0 slope argument. As written, (2) is labelled "proved" but is not.
- (2) uses both families being genuinely nu-periodic (E-391 at N_16(7)). `families()` is a K0 criterion, so at the other five algebras the chi table alone does not give (2). That matches "Not claimed", but it should be said where (2) is stated.

**(3) Computation checked.** `is_indec` uses one common lambda across all equal-type blocks, which is correct; per-block lambdas would accept A + B. The control (0/40) would catch that bug. Hom_K is right for an LNA: Hom(P_s, P_t) has dim <= 1 and composites are nonzero iff `std`. Cones are minimised before the test, as the test requires. Two gaps:
- (c) Each cone is built from **one random** chain map. For the 48 stage-2 pairs with Hom != 0 and the 4 754 stage-1 pairs, non-generic maps (a different cone for each map when dim Hom >= 2) were not tried. "All 48 cones decompose" means "the cone of a generic map decomposes".
- (d) Everything in (3) is over GF(2^31-1). Indecomposability over that field is not the same statement as over Q. Already flagged for the skeptic; it belongs in the scope line.

## New?

- The identity "D != S_w iff ..." is E-391 (its Result line), and "for any object" is immediate. Not new.
- Euler orthogonality for all objects is E-393 ("E-391's Euler orthogonality holds for all objects wherever both families return"). (2) is a short linear-algebra corollary of it. New only as an explicit statement: grep for "on a line", "line-level", "Phi_2 part" in `research/` finds only E-391's "S' is not separated from D".
- **New:** the degree-14 bound (grep "Phi_6 Phi_10 Phi_15", "{6, 10, 15}", "degree 14", "qualifying" finds nothing), and the complexes and cones at N_16(7): no cone, chain map or brick is recorded under H-033 in FINDINGS, HYPOTHESES or RETRACTIONS.

## Evidenced?

Yes for (1): it is a proof, plus an exact iteration-versus-formula assert on 31 + 7 + 7 + 7 + 31 subsets. The 732-chi scan for n <= 13 is now redundant and should be presented as a consistency check of the bound, not as evidence. The N_n(r) scan for n = 14-24 is the only part the bound does not already cover.

For (3) the counts are specific enough to believe without a re-run. Power: the author says it honestly, and I agree. The on-line control shows that the pipeline finds indecomposables and that they return. Nothing shows it would find an *off-line* D-yes indecomposable, so "none among the objects built" is the most that can be said.

One structural fact deserves more prominence than it gets. All 476 first-generation off-line D-yes cone classes come from pairs with Hom_K(A, B[i]) = 0 at every shift, so they are classes of direct sums only. That is evidence for the "idea", not just a null.

## Scope

- The title's second clause should read "no algebra with n <= 13 can, if Phi is semisimple on the pieces the class touches". The bound is not LNA-specific and needs nothing beyond those pieces.
- Claim (2) should say "at N_16(7)" in its first sentence, not only in "Not claimed".
- The scope line should add "one generic chain map per cone; GF(2^31-1) only".

## Required for acceptance

1. Replace the K0 slope sentence in (2) with the f(Phi) argument above, or an equivalent one that handles Y's Phi_3/6/12/14 parts. Delete "a Phi_14 part rules out the 12-slope by K0", or correct it: K0 allows it at (84, 98).
2. State in (2) itself that it is at N_16(7) and uses that both families nu-return there (E-391).
3. Narrow the title and claim (1)'s n <= 13 clause to "any algebra with n <= 13, Phi semisimple on the pieces of T". Present the n = 5-13 scan as a consistency check of the bound.
4. Add to the scope line: one random chain map per cone (stages 1 and 2), and all Hom/End computations over GF(2^31-1).
