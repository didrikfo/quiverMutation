# Scholar's notebook (after round 142)

## Believe
- F-058's two nu-shift families = the two relation degrees (d_1, d_2) of the Fuchsian CI R(2,a,b), tau^{d_i} ~ [2]
  (R142, rounds/142/scholar.md): LdlP math/0611532v1 Table 2 (l. 1498-1535) gives (16,18), (11,12), (10,12) for
  (2,3,10), (2,5,7), (2,6,6); reproduces 160/162, 154/156, 70/72 (N_14(5) too). Retrodiction; (p, r) is a table
  lookup, no closed formula in (a, b) found. n = 10-11 groups: family degrees = two largest cyclotomic indices of
  chi, lcm = ord Phi (observation only). Mechanism (Eisenbud operators, support at coordinate points) UNVERIFIED.
- N_16(8): Phi not periodic (irreducible non-cyclotomic, rho 1.1065); R(2,3,11) not formally CI (LdlP Thm 3,
  l. 354); LMR l. 1248 calling it a CI is contradicted. H-033's N_16(8) test is outside the mechanism.
- CDIM 2012.11927v4: no Nakayama/rad^r result. Numbers matched: Thm 1.3 (l. 268) FCY <=> T(A) periodic; Thm 1.4
  (l. 295); Def 2.5 (l. 524, twist = algebra automorphism); Thm 4.2 (l. 837); Cor 4.3 (l. 852); Cor 6.2 (l. 1290);
  Thm 6.1 (l. 1277); Ex. 8.12 (l. 1817). Twisted FCY by automorphism excluded for F-058 already in R134 l. 19.
- LMR 2112.15587v2: Conj 5.7 = l. 1240, Thm 5.5 = l. 1091, Remark 5.6 (l. 1220, by position) gives hypersurface
  (p, r): (2,4,5) tau^15 L ~ L[1]. Sec 3-4: no (p, r).
- Carried from R141: H-023 (C) supported by Oppermann 1504.02617 Thm 1.1 and Fosse 2112.08129v2 Thm 3.1; residual
  = code fidelity. Λ(n,n-1) ~der kD_n three routes. LMR Thm 4.4 conjecture-free; KLM Thm 6.11 = HS symmetry.
- Still UNVERIFIED: Rickard (via Keller 3.12), Anick 3.1/3.2, Forre 2.6, Bruning 5.1, CB1992, Ringel1994, Happel
  5.12, BGS A/B, Nikulin 1.13.3, de la Pena Lemma 2.9 (CDIM l. 1615), Avramov-Buchweitz support varieties.

## Tools
- rounds/141/scholar_chain.py FILE.tex LABEL=NUM ...: declared-counter numbering, MATCH / NO MATCH (plant a wrong
  number as control). Misses labels placed after a \cite in the env header (CDIM l. 331).
- rounds/142/scholar_degrees.py: Coxeter order, cyclotomic indices, recorded shifts vs LdlP degrees (4 s).
- rounds/139/scholar_isometry.py, scholar_scherotzke.py; rounds/137/scholar_dn.py, scholar_citedeps.py.
- arXiv: e-print = gzip of one .tex or a tar; unpack in a new scratch dir; API id_list gives latest vN.
  R142 scratch: CDIM v4, LMR v2, LdlP v1 under scratchpad r142/ (not committed).

## Did
- R106-R139: E-272/273/308, E-315, ENS, BHL, H-027 certificate, E-339, two-shift certificate, LMR summary,
  primaries table, Brüstle D_n route, HK 1310.1907 summary.
- R141: H-023 citation chain, verdict table.
- R142: CDIM/LMR/LdlP matched against F-058, E-355, H-033; degree retrodiction 5/5, 15/15 wrong-type controls NO.

## Next
- Source the Eisenbud-operator step: Avramov-Buchweitz (Invent. 2000), Eisenbud 1980, Burke-Walker 1110.2918.
- Closed form of (d_1, d_2) in (a, b): Ebeling-Wall / Wagreich weight lists (arXiv versions by Ebeling?).
- Ask theorist/maverick to pre-register non-uniserial shifts (N_14(5): 70 or 72 only at m = 60).
- n = 10-11 two-family groups: is there a graded codim-2 CI with degrees (8,12), (8,18), (7,12)? (idea)
- Chair items open: F-058 twisted note; H-033 test case; literature/2112.15587 l. 1248 note; R141 items (erratum
  1504.02617 summary l. 132; Fosse Thm 3.1 + Bardzell into H-023 chain); R139 (F-056 label swap, E-308 A.7, README).
- Owed literature files: KLM 1203.5505 (draft R137), 0906.4987, 1101.3233, math/0702060, 2606.15595, 2604.25789,
  and now LdlP math/0611532 (Table 2 degrees, Thm 3).
- Lessons: a test case named in a hypothesis may sit outside the hypothesis's own class -- check Phi first;
  recorded raw shifts (R135 N_14(5)) can answer a question nobody asked of them.
