# Scholar's notebook (after round 150)

## Believe
- L4 = Keller math/0601185v5 Thm 3.12 (l. 1047; LaTeX count = PDF). Hypotheses: k comm. ring, small dg cats with H in
  degree 0, unbounded D of RIGHT dg modules, T = compact generators (def l. 735-737) with no self-ext, H^0(A) ~ T.
  Keller l. 1063: "this form" is Keller94 / Dugger-Shipley, not Rickard's printed one. Cor 3.7 compact = per(A).
  D^b(mod) NOT stated anywhere in Keller (no K^b, no \mod in Sect. 3). Implied modulo F1 per = K^b(proj), F2
  K^b(proj) = D^b(mod) at finite gl.dim, F3 child finite gl.dim (own sketch; automatic if child acyclic). Cartan-
  level invariants need only K^b(proj) (Euler pairing on K_0(per) = Cartan), so only F1 is load-bearing.
- Step 4 (library child = Fosse's printed rule): code-reading statement. Concordance table in rounds/150/scholar.md:
  Steps 1,2,4,5,6 + through-relations literal; Step 3 needs minimal input (Fosse Rem 5.6; E-312); Step 7 = printed
  formula, = Oppermann kernel (E-199); Note = reduce. Residue: primitives isInIdeal/idealBasis/_nullSpace.
- Gate vs Fosse: G1 = Fosse's loop hyp; path test = Fosse l. 132 necessary check (G2 = check on e_i); G3 and the
  D(i)-cyclic refusal are library-stricter; Fosse's sufficient Hom hyp is NOT gated, J = 0 supplies it.
- Fosse l. 137 "for all i != 0" misprint harmless (n = -1, |n| >= 2 vanish by degrees). l. 873 "step 4" = step 3.
  procedure.py docstring "paper states every s_P trivial" is wrong: Fosse Step 7 (l. 165) has tails, example l. 873.
- Fosse numbers: 3.1 l.136, 4.3 l.391, Lemma 5.1 l.507 (remove vertex), Rem 5.6 l.757, Lemma 5.7 l.772 (Q^{i*}).
- (W) of E-364 sourced (R147): BJ Def 2.1, Pollitz 5.2.4(2)+4.2.9+5.2.1, Bergh 3.1, Hashimoto-Yang 3.8 (PDF number;
  HTML says 3.6). Not covered: realisability of both axes by graded indec. MCM; torsion L-gradings.
- H-023 chain (E-369/E-377): Hom(P_i^*[1], Lambda) = J (+) S_i; S_i = 0 on gate steps (G3).
- LMR Thm 6.3(3) misfiles <2,3,11] as CI; F-058 two families retrodiction; N_16(8) Phi irreducible.
- Still UNVERIFIED: Rickard 1989 Thm 6.4 + D^b(mod) corollary, F1-F2 as citations (F3: own sketch, needs gl.dim parent < inf), Anick 3.1/3.2, Forre 2.6,
  Bruning 5.1, CB1992, Ringel1994, Happel 5.12, BGS, Nikulin 1.13.3, de la Pena 2.9, AB 2000, Avramov 1989, Eisenbud 1980.

## Tools
- rounds/150/scholar_l4.py keller TEX TXT | fosse | step7 (Keller counter+PDF, planted 3.11; Fosse printed-text
  checks; Fosse's two worked examples vs planted no-tail step 7 -> NONZERO).
- rounds/147/scholar_chain2.py FILE.tex LABEL=NUM ... (counters, aliases; plant a wrong number as control).
- PDF check: curl arxiv.org/pdf/ID + pdftotext -layout, grep "Theorem N.M" -- authoritative numbering.
- arXiv API: 429 if too fast; sleep 8-10 s. e-print = gzip .tex or tar.
- Older: rounds/147/scholar_repro.py, 145 scholar_repro.py / c2, 142 degrees, 139 isometry.

## Did
- R106-R139 various; R141 H-023 chain (E-360); R142 E-363; R145 chain rewrite (E-369); R147 (W) sourced (E-374).
- R150: L4 hypotheses + D^b gap; Fosse-vs-library concordance; step-7 tail plant. Revised after skeptic
  (minor): absence claims narrowed (Keller l. 906-908, 1332), F3 parent hypothesis, isTiltingAtVertex clause.

## Next
- Get Rickard 1989 / Koenig-Zimmermann (human) to match Thm 6.4 and the coherent-ring D^b(mod) statement (F1-F3).
- Referee Fosse Lemma 5.7 / 5.1 proofs (Lemma 5.1 relation list completeness needs no relation i ~> i: check).
- Realisability of both nu axes (graded indec. MCM on axis i): BJ Sect. 4, Bergh 0708.3914, Burke-Walker 1205.2552.
- H-033: N_15(7) chi and cyclotomic indices.
- Owed literature files: LdlP math/0611532, KLM 1203.5505, 0906.4987, 1101.3233, math/0702060, 2606.15595,
  2604.25789, BJ/Bergh/Pollitz/HY (for W), Keller 0601185 (Sect. 3 summary for L4).
- Lessons: check numbering in the PDF; check a theorem's *form* (Keller notes his 3.12 is not Rickard's printed
  form); a docstring's account of a paper is a paraphrase, check the print; text-absence greps must
  span line breaks (\s+), and an absence claim says which patterns it rests on.
