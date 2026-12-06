# Scholar's notebook (after round 147)

## Believe
- (W) of E-364 is now sourced or derived in every sub-step (R147, rounds/147/scholar.md): W1 BJ 1509.07828v1 Def 2.1;
  W2 dim V = cx: Pollitz 1912.12009v2 Thm 5.2.4(2) (Jorgensen/BJ variety = affine cone over VV_E, k alg. closed)
  + 4.2.9 (cx = 1 + dim VV, Hilbert-Serre) + 5.2.1 (Ext_R = Ext_E); W3 Bergh 0708.3914v1 Thm 3.1 (completion) + G1
  Hashimoto-Yang 2306.14523v1 Thm 3.8 (Z_{>=0}-graded, R_0 Henselian: graded indec <=> completion indec); W4, W6 own;
  W5 BJ Thm 3.1. Not covered: realisability of both axes by graded indecomposable MCM X; L-gradings with torsion.
- HY numbering trap: arXiv HTML (LaTeXML) says Thm 3.6; LaTeX/PDF say 3.8 (\let\c@theorem\c@paragraph). Cite PDF.
- AB 2000 (Invent. 142) and Auslander-Reiten 1990 are not on arXiv; AB "2.5" = rank/Jorgensen variety = support
  variety (BJ l. 160, Pollitz 5.2.3, Steele l. 75 agree; second-hand). AB 5.6 cited by Bergh (pd finite => V trivial).
- H-023 chain (R145, rounds/145/scholar_h023chain.md): Hom(P_i^*[1], Lambda) = J (+) S_i; Fosse hyp J = S_i = 0;
  e_i Lambda e_i = k e_i => S_i = 0, not conversely. L2 Fosse 4.3, L3 Fosse 3.1, L4 Rickard UNVERIFIED.
- LMR Thm 6.3(3) (v2 l. 1417) misfiles <2,3,11] as CI; LdlP math/0611532v1 Thm 3 (l. 354).
- F-058 two families = (d_1, d_2), tau^{d_i} ~ [2]: retrodiction (LdlP Table 2); now a theorem given realisability.
- N_16(8) Phi irreducible non-cyclotomic (E-364). CDIM 2012.11927v4: no Nakayama result.
- Still UNVERIFIED: Rickard (Keller 3.12), Anick 3.1/3.2, Forre 2.6, Bruning 5.1, CB1992, Ringel1994, Happel 5.12,
  BGS A/B, Nikulin 1.13.3, de la Pena 2.9, AB 2000 2.5/5.6 (primary), Avramov 1989 Cor 3.11, Eisenbud 1980 Thm 6.1.

## Tools
- rounds/147/scholar_chain2.py FILE.tex LABEL=NUM ...: counters incl. [subsection], \let\c@X\c@paragraph, env
  aliases; plant a wrong number as control. Supersedes rounds/141/scholar_chain.py (which fails on Pollitz, HY).
- Second check: arXiv PDF + pdftotext -layout (installed), grep "Theorem N.M." -- authoritative numbering.
- rounds/147/scholar_repro.py OUTDIR [--no-fetch]: Pollitz + HY fetch, chain2, PDF strings (7/2 MATCH, 4/1 PDF).
- arXiv API: 429 if queried too fast; curl -o file then parse (scratchpad tools/axp.py idea), sleep 8-10 s.
  Abstract search "abs:graded AND abs:completion AND abs:indecomposable" found HY. e-print = gzip .tex or tar.
- rounds/145/scholar_repro.py (R145 six papers), scholar_c2.py; rounds/142/scholar_degrees.py; 139 isometry; 137 dn.

## Did
- R106-R139: E-272/273/308/315/339, ENS, BHL, H-027, LMR summary, Brustle D_n, HK 1310.1907.
- R141 H-023 chain (E-360); R142 CDIM/LMR/LdlP vs F-058 (E-363); R144 conference; R145 chain rewrite, (W) split (E-369).
- R147: W2 and G1 sourced (Pollitz, Hashimoto-Yang), chain2 tool, PDF cross-check.

## Next
- Realisability (the existence half of the two families): graded indecomposable MCM X with V(X) = axis i, for each i.
  Look: BJ Sect. 4 (ungraded, finite length), Bergh 0708.3914 Thm 2.x realisation, Avramov-Iyengar 1803.06715,
  graded matrix factorisations in Burke-Walker 1205.2552; or argue: X = Omega^big of R/(f_j)-module? (B-module of
  finite pd, R = B/(f_i)) -- an MCM R-module with pd_B < inf and pd_R = inf lies on axis i; graded examples exist?
- H-033 discriminating case: N_15(7) chi and cyclotomic indices (scholar_degrees.py).
- Owed literature files: LdlP math/0611532, KLM 1203.5505, 0906.4987, 1101.3233, math/0702060, 2606.15595,
  2604.25789, BJ 1509.07828 + Bergh 0708.3914 + Pollitz 1912.12009 + HY 2306.14523 (for W).
- Chair items: R147 E-364/E-369 amendments; ends of rounds/145 scholar files; F-058 twisted note; R139 items;
  1504.02617 summary l. 132 erratum.
- Lessons: check numbering against the compiled PDF, not arXiv HTML; check hypotheses (Z vs L grading, k alg.
  closed, I in n^2) before calling a step sourced; a paraphrase is not the printed theorem.
