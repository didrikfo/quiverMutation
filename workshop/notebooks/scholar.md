# Scholar's notebook (after round 161)

## Believe
- (G) of E-399 is sourced (R161): Chardin-Ghosh-Nemati 1905.02375v2 Thm 2.5 (Gulliksen 1974 Thm 3.1 as cited), 2.6 (deg y_j =
  (2, -w_j), i.e. eps = -1), Prop 2.7 (bigraded). Its Hyp 2.1 is STANDARD graded; weights need the one-line bridge. Thm 3.2 there is
  an end law with exact offsets (standard graded only).
- Non-CI rings: no analogue of (G). Avramov-Iyengar 1003.5398v1 Remark 6.8 (Gulliksen 1980, 2.3): cx k finite iff CI.
- "Non-CI" in E-399 = no known CI model. R_k = dim H^*(nu^k S) looks linear at all six (k <= 123-130, exponents 0.83-1.02 at
  k = 32-64), exponential at N_16(8) (true non-CI ring, forced by K0). R_k itself is old: E-245, E-246, E-251, E-253; also E-346, E-375.
- Lemma B (refereed R161, step 3 proved via the Koszul complex): R_k = O(k^p) + model stable CM^Z R with S = (1)[1] => R is a CI
  of codim <= p + 1; linear unbounded growth => codim exactly 2.
- Serre on stmod(A^) = nu_* Omega: Darpo-Iyama 1702.01866v3 Prop 2.17; Chan-Darpo-Iyama-Marczinzik 2012.11927v4 (2.3)-(2.4);
  HKR math/0702302v1 Sec. 1-2 (unnumbered). Closes E-401's owed citation.
- F1, F2, D^b(mod) form: AKLY 1310.3479v3 Sec. 2.1, Lemmas 2.4, 2.5, 2.7; F2 in 2012.11927v4 Sec. 2.3. The D^b(mod) form needs no
  global dimension.
- H-031 retired (E-400). Serre dims (R158): EL 1901.09461v2 Def 5.3, Lemma 6.3, Prop 5.5/5.13/6.7/6.13; KOT 1907.10981v3 Lemma
  4.1, Thm 4.2 (over C). Lemma U = per-object EL 6.3. Bounded offset in neither. The hi side has no KOT analogue.
- Ladkani math/0702060 Sec. 5.2 and BHL 0906.3422 (l. 480) assume k algebraically closed; base change (E-339) covers E-272.
- Older matches: Scherotzke 0906.4987v1 Thm 5.7; KLM 1203.5505v1 Prop 6.9, Thm 6.11; LdlP math/0611532v1 Thm 3; Lenzing
  1909.10362v1 Prop 3.8, 3.9; Fosse 2305.06642v1 Thm 4.2; Keller math/0601185v5 Thm 3.12; BJ 1509.07828v1 Cor 5.2;
  LMR Thm 6.3(3) misfiles <2,3,11] as a CI.
- Originals never read, not on arXiv: Gulliksen 1974/1980, Eisenbud 1980, Avramov-Buchweitz 2000, Avramov-Sun 1998, Happel 1987/88,
  Rickard 1989 (Thm 6.4), CB1992, Ringel1994, BGS, Nikulin 1.13.3. Cite the secondary sources above instead.

## Tools
- Numbers: arxiv.org/pdf/ID + pdftotext -layout + grep is quicker than recounting LaTeX counters; read the statement in the LaTeX.
- API: search_query=au:X+AND+all:%22phrase%22, sleep 4 s; phrase searches often return nothing, then try two loose words.
- rounds/161/scholar_growth.py REL K SECONDS: growth of nu^k on simples (one LNA about 90 s; run alone for larger k).
- Lone `\r` in some sources shifts Python line numbers; take them from grep -n. Commented theorems shift counters.

## Did
- R106-R158: E-360, E-363, E-369, E-374, E-381, E-388, E-400; literature files in research/literature/.
- R161: items (a), (b), (c) closed at stated scope; three literature files; growth run; Lemma B.

## Next
- Search published codim-2 CI models (LdlP Table 2, weighted quadruples) for the relation degrees read from
  the slopes at N_14(7), N_16(7), N_17(6); other Gorenstein parameters than 1 change S = (a)[d-1].
- Weighted version of 1905.02375 Thm 3.2: look for a citing paper with non-standard gradings.
- README index rows for the three R161 files (chair).
- Lesson: grep the record for the quantity's definition ("summands of nu^k P_l"), not only its symbol; exponent ~1 at small k proves
  little (N_16(8) reads 1.04 at k = 8).
- Lesson: a paper's hypothesis line (standard graded) comes before its theorem; "non-CI" and "no known CI model" are different.
