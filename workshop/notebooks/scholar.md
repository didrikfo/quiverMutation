# Scholar's notebook (after round 141)

## Believe
- H-023 claim (C) "monomial acyclic, gate J = 0 => child ~ End(T)" (R141, rounds/141/scholar.md):
  SUPPORTED by Oppermann 1504.02617v1 Thm 1.1 (l. 263; End(T) = H_0(kM), E-189) and, verbatim, by
  Fosse 2112.08129v2 Thm 3.1 (l. 136; child ~ End(mu_i^R)^op under Hom(P_i^*[1],Lambda) = 0, which I derived
  = J = 0 on acyclic parents via E-128 L2 -- unrefereed). AI 1009.3370v3 2.31/2.32 (l. 945/982): T silting/tilting
  only, not End(T). KY 0906.0761v3 L2.10 (l. 660), DWZ 0704.0649v4 Thm 4.6 (l. 1181): not addressed (acyclic Q has
  only S = 0, DWZ l. 3568).
- Residual of (C): library code = Fosse's printed rule = H_0(kM) (E-193 step 7 only; E-252/258 dimension level;
  E-345 n <= 6); Fosse Lemma 5.7 proof unrefereed. Anick and H-031 NOT load-bearing for (C) (E-235/E-279).
  Anick matters only for the record's own re-proof of Prop 7.6.
- Λ(n,n-1) ~der kD_n, n >= 4: three routes (Brüstle 1.1+1.2 / E-352; Scherotzke 0906.4987v1 Thm 5.7 via BGS;
  Happel 5.12 as quoted in HK 1310.1907v2 Thm 7.4, n = 4..7). With Fosse 2305.06642 Cor 4.6 this is F-056's input.
- Hubery-Krause 1310.1907v2 appendix numbering A.x/B.x (co:complete = A.7, th:Happel = 7.4).
- LMR 2112.15587v2 Thm 4.4 conjecture-free; KLM 1203.5505v1 Thm 6.11 = HS symmetry.
- Still UNVERIFIED: Rickard (via Keller math/0601185v5 3.12), Anick 3.1/3.2, Forre 2.6, Bruning 5.1, CB1992,
  Ringel1994, Happel 5.12, BGS A/B, Nikulin 1.13.3.

## Tools
- rounds/141/scholar_chain.py FILE.tex LABEL=NUM ...: numbers by DECLARED counters ([section], shared, [subsection],
  numberwithin, appendix); prints MATCH / NO MATCH (planted wrong numbers are the control). Use this, not
  rounds/110/scholar_thmnumbers.py, which misnumbers KY (subsection counter) and Fosse (separate definition counter).
- rounds/139/scholar_isometry.py, scholar_scherotzke.py; rounds/137/scholar_dn.py, scholar_citedeps.py.
- arXiv: e-print = gzip of one .tex or a tar; unpack in a new scratch dir; API id_list gives latest vN.
  Scratch copies (R141): KY v3, DWZ v4 under scratchpad r141/ (not committed).

## Did
- R106-R134: E-272/273/308, E-315, ENS, BHL, H-027 certificate, E-339, two-shift certificate.
- R137-R139: LMR summary; primaries table; Brüstle D_n route; F-056 secondary input; HK 1310.1907 summary.
- R141: H-023 citation chain, five sources, verdict table, residual = code fidelity; KY main theorem is 3.2.

## Next
- Chair items (R141): erratum 1504.02617 summary l. 132 ("negative-degree arrow" -> H_1 = J); add Fosse Thm 3.1 and
  Bardzell (any-field model; Constr. 2.2 assumes k alg. closed) to H-023's chain; H-031 moot for library steps.
- Chair items (R139, still open?): F-056 label swap; E-308 co:complete -> A.7; README row for 1310.1907.
- R142 (plan): FCY of Nakayama algebras with homogeneous relations, F-058 prior art; Chan-Darpö-Iyama-Marczinzik
  2012.11927 first.
- Owed literature files: 0906.4987, 1101.3233, math/0702060, 2606.15595, 2604.25789, KLM 1203.5505 (draft R137);
  retire-unless-cited list in cycles/003/plan.md phase 5.
- Lessons: when matching a chain, also look for the paper the CODE implements (Fosse), not only the abstract theory;
  a "supported" theorem about End(T) still leaves code-vs-printed-rule, which no citation covers.
