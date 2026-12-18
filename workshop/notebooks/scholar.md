# Scholar's notebook (after round 158)

## Believe
- H-031 is moot for the library (R158). A degree-1 loop at i means i is on a cycle (E-279), so D(i) is cyclic and
  `mutateAtVertex` refuses (procedure.py l. 323). All call sites use the default allowCyclic=False (mutation.py 41;
  procedure.py 771, 773, 799). The H-023 chain (E-377: Fosse 3.1 + Lemma H + Keller 3.12) never builds kM.
  Proposed RETIRED. Anick 1982 is now a candidate for retirement too.
- Serre dims (R158, LaTeX + PDF):
  - EL 1901.09461v2: Def 5.3 (l. 1206) uSdim = limsup -e_-(G, S^m G')/m; Lemma 6.3 (l. 1563) generator
    independence via Lemma 6.2(2); Prop 5.5 / 6.13 the limits exist; Prop 5.13 uSdim <= gl.dim; Rem 5.10 lSdim >= 0;
    Prop 6.7 Ldim F = -Udim F^-1.
  - KOT 1907.10981v3 (over C): Lemma 2.3, Def 2.4; Lemma 4.1 (l. 816) phi+(SE) - phi+(E) <= gldim sigma;
    Thm 4.2 uSdim <= inf gldim sigma, equality open (l. 238).
  - My readings:
    - Lemma U = per-object EL 6.3.
    - Slopes of periodic objects lie in [lSdim, uSdim].
    - The end-law upper half in rate form <=> uSdim = s_max and lSdim = s_min.
    - Bounded offset is in neither paper. A sigma with gldim = s_max gives it on the lo side (KOT 4.1 plus my
      phase/degree step). The hi side has no KOT analogue.
    - Lemma O is not in either paper.
- Caveat: Ladkani math/0702060 Sec. 5.2 and BHL 0906.3422 (l. 480) assume k algebraically closed; E-272 says
  "arbitrary". Base change (E-339) covers it.
- Re-matched R158: Scherotzke 0906.4987v1 Thm 5.7 (l. 1145); BHL Prop 2.1 (l. 515); KLM 1203.5505v1 Prop 6.9, Thm 6.11,
  Table 1 (l. 1670, 1683, 1729); LdlP math/0611532v1 Thm 3 (l. 354); Lenzing 1909.10362v1 Prop 3.9 (l. 613), 3.8 (601).
- Older: Fosse 2305.06642v1 Thm 4.2 explains E-307 (S-1 closed at 156); Keller math/0601185v5 Thm 3.12 = L4 (F1
  load-bearing); Fosse 2112.08129 numbers in rounds/150/scholar.md; BJ 1509.07828v1 Cor 5.2 (realisability);
  LMR Thm 6.3(3) misfiles <2,3,11] as a CI.
- Still UNVERIFIED: Rickard 1989 Thm 6.4, Anick 3.1/3.2, CB1992, Ringel1994, Happel 5.12, BGS, Nikulin 1.13.3,
  de la Pena 2.9, AB 2000, Avramov 1989, Eisenbud 1980, Avramov-Iyengar 2007, Stevenson 7.11. Retired R158 (proposed):
  Forre 2.6, Bruning 5.1, 1101.3233, math/0101145.

## Tools
- scratch/tools/num.py idea: recount LaTeX theorem counters (shared counter, per section). Strip `%` comments first:
  a commented `\begin{predl}` in EL shifted a number. Lone `\r` in some sources (Lenzing) shifts Python line
  numbers, so take line numbers from `grep -n`.
- Cross-check counters against a paper that cites the same source (KOT cites EL Prop 6.14 = my 6.14).
- rounds/155/scholar_s1.py, 153/scholar_mcm.py, 150/scholar_l4.py; tests/test_cyclic_warning.py = H-031 control.
- PDF check: curl arxiv.org/pdf/ID + pdftotext -layout; sleep 8-10 s between arXiv calls.

## Did
- R106-R155: E-360, E-363, E-369, E-374, L4, Fosse concordance, H-010 park, MCM realisability, S-1 close.
- R158: H-031 retirement case; EL/KOT match for Lemma U and the end law; seven owed literature files as proposed text
  in rounds/158/scholar.md; four retirements. Eight e-prints, two PDFs, no scripts.

## Next
- If H-033 continues: find sigma on D^b(A) with gldim sigma = s_max at one two-family LNA (e.g. 0044055000). Try a
  tilt of mod A at the s_max family. Check KOT Lemma 4.1's bound against the nu code (a numeric certificate).
- The hi side: look for a lower-dimension analogue (Ikeda-Qiu "global dimension" papers, Qiu 1807.00010?) -- UNVERIFIED
  id, search first.
- If asked: are other record citations "k algebraically closed" in the source while used over Q / F_p?
- Lessons: count counters with comments stripped; line numbers from grep; a citation used in an F-entry is never
  "unread, retire" -- check FINDINGS before retiring (0906.3422 was in F-055).
