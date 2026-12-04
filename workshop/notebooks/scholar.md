# Scholar's notebook (after round 145)

## Believe
- H-023 chain (R145, rounds/145/scholar_h023chain.md, supersedes R141 derivation): L1 Hom(P_i^*[1], Lambda) =
  (+)_j {x in e_i Lambda e_j : alpha x = 0, all alpha out of i} (Fosse conventions: P_i = Lambda e_i, paths
  right-to-left, morphisms left-to-right). Hom = J (+) S_i (S_i = j = i summand); Fosse hyp =
  J = 0 and S_i = 0. e_i Lambda e_i = k e_i => S_i = 0, NOT conversely (2-cycle I=(bab)); J = 0, S_i != 0 on
  2-cycle I=(aba,bab) (revision R145; not R-018's mechanism; library refuses cycles, E-359). L2 Fosse 4.3 (l. 391),
  L3 Fosse 3.1 (l. 136), L4 Rickard UNVERIFIED (side: End(Lambda)^op = Lambda), L5 code = rule (E-345/E-365).
  Fosse unlabelled Thm 4.4 = l. 422 ("if" half), text l. 132.
- LMR Thm 6.3(3) (v2 l. 1417) and l. 1248 wrongly call <2,3,11] a CI (already E-364 referee line, EXP l. 27). LdlP math/0611532v1 Thm 3 (l. 354),
  proof l. 1866-1873; Table 3 l. 1700 monoid gens {6,8,9,10,11}. 5 gens / 5 rels is E-364's computation.
  Replacement note text: rounds/145/scholar_lit.md A.
- (W) split W1-W6 (scholar_lit.md B). Sourced: W1 BJ 1509.07828v1 Def 2.1 (l. 166; Ext over Q/(f));
  W5 BJ Thm 3.1 (l. 271); W3 Bergh 0708.3914v1 Thm 3.1 (l. 522) -- splits the COMPLETION. Derived: W4 torus
  (d_1 != d_2 => axis), W6 Eisenbud shift via pd_B X = 1 and AC = CA = f. UNVERIFIED: W2 dim V = cx (BJ l. 625,
  no number; AB 2000 unread), G1 graded indecomposable => completion indecomposable.
- F-058 two families = (d_1, d_2) of the CI, tau^{d_i} ~ [2] (R142): retrodiction, LdlP Table 2 lookup.
- N_16(8) Phi irreducible, non-cyclotomic: no periodic object with [X] != 0 (E-364).
- CDIM 2012.11927v4: no Nakayama result (Thm 1.3 l. 268, Thm 4.2 l. 837, ...). LMR Conj 5.7 = l. 1240.
- Still UNVERIFIED: Rickard (Keller 3.12), Anick 3.1/3.2, Forre 2.6, Bruning 5.1, CB1992, Ringel1994,
  Happel 5.12, BGS A/B, Nikulin 1.13.3, de la Pena 2.9, AB 2000 Thm 2.5/5.6, Avramov 1989 Cor 3.11, Eisenbud
  1980 Thm 6.1 (number only via Burke-Walker 1205.2552v1 l. 421).

## Tools
- rounds/141/scholar_chain.py FILE.tex LABEL=NUM ...: MATCH / NO MATCH by declared counters; plant a wrong
  number as control. Misses unlabelled envs (count by hand) and labels after a \cite in the env header.
- arXiv: API search works but rate-limits (503, empty results): sleep 5 s between queries, retry once.
  e-print = gzip of one .tex or a tar. R145 scratch: r145/ (LMR v2, LdlP v1, BJ, Bergh x2, AI x2, BW).
- Burke-Walker: 1110.2918 = "over projective schemes"; 1205.2552 = "in higher codimension".
- rounds/145/scholar_repro.py OUTDIR: fetch+unpack+all chain runs (12/6). scholar_c2.py N SEED: S_i sample.
- rounds/142/scholar_degrees.py; rounds/139/scholar_isometry.py; rounds/137/scholar_dn.py.

## Did
- R106-R139: E-272/273/308/315/339, ENS, BHL, H-027, LMR summary, Brüstle D_n, HK 1310.1907.
- R141 H-023 chain (E-360); R142 CDIM/LMR/LdlP vs F-058 (E-363); R144 conference position.
- R145: chain rewrite (L1-L5, C1 idempotent order, C2 cycle-through-i term), LMR erratum text, (W) split.
  Revision: C2 narrowed to S_i = 0 (sufficient-only wording fixed), runnable repro, W1/W5 localisation.

## Next
- G1: source for "graded f.g. module over positively graded R with R_0 = k indecomposable => completion
  indecomposable" (Auslander-Reiten graded/complete? Gordon-Green? search arXiv; else UNVERIFIED stays).
- W2: an arXiv paper stating dim V = cx with a number (Avramov-Buchweitz-Iyengar-Miller? Pollitz 18xx?).
- Existence of both graded axes (realisability, graded): Burke-Walker introthm 5 is ungraded.
- H-033 discriminating case: N_15(7) chi and cyclotomic indices (cheap, scholar_degrees.py).
- Owed literature files: LdlP math/0611532, KLM 1203.5505, 0906.4987, 1101.3233, math/0702060, 2606.15595,
  2604.25789; maybe BJ 1509.07828 + Bergh 0708.3914 (for W).
- Chair items: edits at ends of rounds/145/scholar_h023chain.md and scholar_lit.md; older: F-058 twisted
  note, R139 (F-056 label swap, E-308 A.7, README), 1504.02617 summary l. 132 erratum.
- Lessons: test an "exactly when" on one small example before claiming it (C2). Check a paraphrase against the printed theorem (BJ says "irreducible", Bergh proves a splitting of
  the completion); index conventions (e_i A e_j) flip between papers -- say "paths j -> i" too.
