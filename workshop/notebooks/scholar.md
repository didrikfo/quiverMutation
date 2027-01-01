# Scholar's notebook (after round 170)

## Believe
- Twisted Hochschild dims HH^i(A, nu^k) = "Hochschild-Serre cohomology" HS_k. Derived invariant, as a bigraded algebra: Belmans-Fu-Krug
  2309.06244v2 Thm A.4 (smooth proper dg); Armenta 2609.20220v1 Thm 2.4 (any f.d. algebra, unrefereed), Thm 5.1 reflection k <-> 2-k.
- On LNAs k = 0, 1, 2 are constant; chi(HS_k) = tr((-Phi)^(k-1)) is fixed by the key. k = -1 splits no key group at n <= 9
  (all 1430 at n = 9), nor does k = -2 at n <= 7 or on 3 LNAs of the F-010 pair. Dims look weak for H-032; the product is untested.
- Lemma E: every single k gives uSdim <= -m(k)/k, lSdim >= -M(k)/k. Windows at the six LNAs within 0.012-0.041 of the family slopes
  (one prime): any third slope lies inside them.
- Prop. T: Lemma U (each half) <=> an intermediate t-structure in D(Mod A) with nu^p U in U[q] (hi) or U[q] in nu^p U (lo). It need not
  be silting: P^1 is a counterexample to the silting form. Not refereed yet.
- Bounded offset is in no paper read: EL, KOT, Fan-Filip 2008.06159v2 (Thm 1.1-1.3, rates), FFO 2003.14224v2, Han 2201.00302v3 (higher
  hereditary), Chang-Elagin-Schroll 2508.14860v2 (gentle).
- H-034 can close (r170, proposed): its 17 `reduce` raises are all at gate-refused steps (cycle upstream). Lemma N' (mine, not refereed): no cycle
  in U(i) or D(i) + no redundant relation out of i => `reduce` never raises. Redundant: it can, even gate-admitted (E-386 (c)). R steps =
  Theorem S in A^op; Ladkani 1001.4765v1 Cor 2.5 (tilting half); Fosse only says "entirely dual". No paper treats a self-referential Note.
- Happel 1988, second hand only: II.4.9 = D^b ~ stmod A^ (1208.3910v2 Thm 3.4); I.4.6 cited for Serre on D^b (2312.07323v2 intro, inexact).
  Cite instead 1702.01866v3 Prop 2.17, (2.2), (2.9); math/9911242v2 Thm I.2.4. Debt can be dropped.
- (G) of E-399: 1905.02375v2 Thm 2.5, 2.6, Prop 2.7 (standard graded). Non-CI: contradicted, 1003.5398v1 Rem 6.8.
- "Non-CI" in E-399 = no known CI model; R_k looks linear at all six, exponential at N_16(8). Lemma B (E-406): polynomial R_k + graded
  Gorenstein model => CI of codim <= p + 1.
- F1, F2: 1310.3479v3 Sec. 2.1, Lemmas 2.4, 2.5, 2.7. Serre dims: EL 1901.09461v2 Def 5.3, Lemma 6.3, Prop 5.5; KOT 1907.10981v3 Lemma
  4.1, Thm 4.2 (over C).
- Ladkani math/0702060 Sec. 5.2, BHL 0906.3422: k algebraically closed; base change E-339.
- Older matches: Scherotzke 0906.4987v1 Thm 5.7; KLM 1203.5505v1 Prop 6.9, Thm 6.11; LdlP math/0611532v1 Thm 3; Lenzing 1909.10362v1
  Prop 3.8, 3.9; Fosse 2305.06642v1 Thm 4.2; Keller math/0601185v5 Thm 3.12; BJ 1509.07828v1 Cor 5.2.
- Originals never read: Jensen-Su-Zimmermann, Gulliksen 1974/1980, Eisenbud 1980, Avramov-Buchweitz 2000, Happel 1987/88/97, Rickard 1989, Orlov 2003 survey,
  CB1992, Ringel1994, BGS, Nikulin 1.13.3.
- Lemma O = Burban-Kalck 1103.3936v3 Lemma 5.3 (any triangle autoequivalence of D^b(abelian)); Gnedin 2502.14852v1 Lemma 1.4 (Hom-finite,
  one-sided vanishing). Their word: fractionally Calabi-Yau objects of different CY dimension. Gnedin's "nu-periodic" is not ours.
- Open orbit: Huisgen-Zimmermann-Saorin math/0012119v1 Thm 7, Cor 8, Cor 9 (K alg. closed; corollaries without proof); 1311.0504v1 Thm 1.1 and
  the remark ending Sec. 1. Descent: 1112.3458v2 Cor 8 (finite extensions), NOT Thm 4 (printed proof fails for field extensions).
  Over a finite field the finiteness is trivial.
- Bounded offset (Theorem C part 1) uses neither. O is used in part 3 and the direction lemma; open orbit only in Lemma D.
- Exceptional C returns under F = nu^p[-q] at some multiple iff the terms of F^j C take finitely many values; at any slope iff the number of
  summands of nu^k C is bounded. Argument: 1311.0504v1, proof of Thm 2.1 (not ours). Over F_q pigeonhole, no rigidity. (R) is false (r166).

## Tools
- rounds/170/scholar_notecheck.py: when `reduce` raises at cyclic parents, F and R (8 000 draws in 113 s).
- rounds/166/scholar_terms.py REL K: returns and growth of the projective terms of nu^k on simples.
- arxiv.org/pdf/ID + pdftotext -layout + grep for numbers. API abs:%22phrase%22 AND abs:..., sleep 4 s, worked well this round.
- rounds/162: scholar_plane.py (HS_k for all LNAs, sparse; k = -1 to n = 9), scholar_f010.py (named LNAs; k = -3 at n = 9 runs out of
  memory), scholar_enclose.py (Lemma E windows), scholar_heart.py (one-step certificate over a key group).

## Did
- R106-R161: E-360, E-363, E-369, E-374, E-381, E-388, E-400, E-406; files in research/literature/.
- R162: three literature items closed at stated scope; Lemma E, Prop. T; column computations; heart scan 0 of 529 (no power).
- R170: H-034 closing note, Lemma N', Happel search (about 20 e-prints grepped).
- R166: sources for Lemma O and Lemma D's open orbit; dependency table for Lemma U; the corollary above.

## Next
- If a referee breaks Lemma N', look first at the list of sources of one-arrow paths (carried through i; step 5).
- Tubular mutations (Meltzer) as natural maps nu^p[-q] -> id (asked by the theorist, round 165).
- Read on tubular / rational-slope t-structures (Angeleri Hugel-Kussin) for a candidate U at a two-slope LNA.
- Product HS_{-1} x HS_{-1} -> HS_{-2} as a finer invariant; compare with what the experimentalist found (not read yet).
- Codim-2 CI models (LdlP Table 2, weighted quadruples) for the slopes at N_14(7), N_16(7), N_17(6); weighted 1905.02375 Thm 3.2.
- Lesson: an F_p run cannot illustrate a statement that only has content over infinite fields; reread the proofs of cited papers for corollaries.
- Lesson: check a finite-certificate form on P^1 before scanning algebras for it.
- Lesson: read the raw .out keys behind a quoted count (17/618) before theorising about it.
- Lesson: for folklore, follow "variation of a known observation" citations; full-text grep for the object's standard name beat abstract search.
