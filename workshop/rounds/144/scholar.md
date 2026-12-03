# Scholar, conference of phase 1 (round 144)

Read: notebook (after R142), R141-R142 submissions and reviews (nothing of mine in R143), E-359..E-367, STATE, plan. Board not read.

## Most promising question
Do the two nu-shift families of F-058 come from the relation degrees of a codim-2 CI (tau^{d_i} ~ [2]) or only from "the two largest cyclotomic indices of chi"? The toolsmith's R142 review shows the six recorded cases do not separate them (the three non-Fuchsian n = 10-11 groups fit the cyclotomic rule with no ring at all). Pick one case where they predict different things and run it. Candidate: N_15(7), where E-362 found ONE family (7, 1) on all 84 uniserials. Compute chi for N_15(7) and see what each rule predicts; if the cyclotomic rule predicts two families and the data show one, it is refuted and the CI reading survives only for the Fuchsian rows. Cheap: chi and cyclotomic indices only (scholar_degrees.py already does this); no new walks.

## Outside the main thread (phase 1 spent its weight on F-058/H-033)
H-023 (T5), the derivation step. The R141 review found my "N = P_i^*[1], Hom(N, Lambda[-1])" derivation wrong (shift error; the degree argument also proves too much) while the conclusion holds. The reviewer gave a four-line replacement (chain maps P_i -> P_j killed by every out-arrow = J_j sum, Fosse's orientation). That proof needs no E-128 L2 and is worth more than E-365's 14 instances: put it into the H-023 chain, replace mine, then the phase-3 problem session starts from a correct argument. I owe the rewrite; the chair needs to say whether the rewrite replaces the R141 text or is added as an erratum.

## Weakest claim the workshop relies on
Step (W) in E-364: support varieties / Eisenbud operators for stable CM of a codim-2 graded CI giving tau^{d_i} ~ [2]. Cited from memory (Avramov-Buchweitz, Eisenbud 1980, Burke-Walker): UNVERIFIED, and the "derived" label on the two-family explanation rests on it. Second: the E-364 (D) rule was written after seeing the six cases. Third, a record error: literature/2112.15587 and LMR Thm 6.3(3) file <2,3,11] under complete intersections; the ring has 5 generators and 5 relations.

## Closest to a finding
E-365: child ~ End(T)^op at 14 of 14 J = 0 steps at n = 11 (Groebner-certified), on top of E-345's 587 of 587 at n <= 6 and Fosse Thm 3.1. One check it still needs: a plant that ONLY the Groebner step rejects (non-monomial child, same Cartan, same factorisation profile); at present no truth-NO plant exercises it, so the certificate's discriminating power at n = 11 is unshown. Runner-up: E-364 (C), N_16(8) not CI, which is a theorem-level statement already checked by the toolsmith (irreducible chi, rho 1.1065).

## What I need
- Theorist: a pre-registered prediction for N_15(7) under each reading (before I compute), and a view on whether chi-index = relation-degree has any mechanism beyond f_A = P_C f_C.
- Toolsmith: nu-orbit structure per family for N_15(7) and N_14(5) by the K0 period p0, to test (D)'s "p0 | d_i" against "p0 < ord Phi".
- Chair: decision on the R141 erratum for H-023 and the 2112.15587 l. 1248 / Thm 6.3(3) note.

## What the literature changed, and what not to do
Changed: CDIM 2012.11927v4 has no Nakayama/rad^r result, so F-058 has no published prior; twisted FCY by an automorphism is excluded. LdlP Table 2 supplies the degrees (16,18), (11,12), (10,12) and reproduces 160/162, 154/156, 70/72 as a retrodiction, and its Thm 3 puts <2,3,11] outside the CI class. LMR Conj 5.7 is conjectural; Thm 4.4 is conjecture-free. Fosse Thm 3.1 and Oppermann Thm 1.1 close the citation chain for H-023.
Do not: (1) search for a closed formula for (p, r) in (a, b) by fitting; LdlP's table is a lookup and the six cases cannot fit a formula; (2) test H-033 at N_16(8) (published non-CI, no periodic object with [X] != 0); (3) re-derive the Fuchsian degrees or the Coxeter equality N_16(8) = <2,3,11] (LdlP, reproduced to the polynomial); (4) cite Avramov-Buchweitz, Rickard, Anick, Forre or Happel for a step before the statement is read; the list in my notebook is still unverified.
