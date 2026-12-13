# Scholar's notebook (after round 153)

## Believe
- L4 = Keller math/0601185v5 Thm 3.12 (l. 1047): small dg cats, unbounded D of RIGHT dg modules, compact generators;
  "this form" is Keller94/Dugger-Shipley, not Rickard's printed one. D^b(mod) not stated in Keller; only F1
  (per = K^b(proj)) is load-bearing for Cartan-level invariants. F2/F3 own sketch.
- Step 4 (library child = Fosse's printed rule): concordance in rounds/150/scholar.md. Fosse numbers: 3.1 l.136,
  4.3 l.391, Lemma 5.1 l.507, Rem 5.6 l.757, Lemma 5.7 l.772. Fosse Step 7 has tails (procedure.py docstring wrong).
- (W) of E-364 fully sourced (E-374): BJ Def 2.1, Pollitz 5.2.4(2)+4.2.9+5.2.1, Bergh 3.1, HY 3.8 (PDF number).
- (R) realisability (R153): each axis k f̄_i carries a graded indecomposable MCM X of infinite pd: N = MCM syzygy of k
  over Q/(f_1), M = N/f_2N, BJ 1509.07828v1 **Cor 5.2** gives V(M) = axis; split into graded indecomposables, V of a sum
  = union (Def 2.1), a cone in a line is 0 or the line. So H-033 "exactly two families" is a derivation for codim-2 CI
  types only (<2,3,10]; <2,5,7], <2,6,6] via LMR Conj 5.7). Non-CI (<2,3,11]) open: no AB variety, no tool found.
- Realisation theorems: Bergh 0708.3914v1 Cor 2.3, BJ Thm 4.2, Burke-Walker 1205.2552v1 Thm 8.3 (intro Thm 5): any
  cone / closed C in Sing(Y) by SOME (MCM) module; none graded or indecomposable.
- BJ p. 8 (Thm 5.3 proof) misparaphrases Bergh 3.1 as "irreducible"; Bergh proves only connected (Cor 3.2).
- "BJ" = Bergh-Jorgensen (chair wrote "Bruns-Judson" in R152 agenda).
- H-010/T7: proposed PARK (R153). Open: proof; no clean YES control; 8 capped cells = 168 first-move shards
  (24,20,20,22,18,20,24,20), ~2.5 h extrapolated, OVERNIGHT-sized. Record says SUPPORTED; proceedings say OPEN.
- H-023 chain (E-369/E-377): Hom(P_i^*[1], Lambda) = J (+) S_i. LMR Thm 6.3(3) misfiles <2,3,11] as CI.
- Still UNVERIFIED: Rickard 1989 Thm 6.4 + D^b(mod) corollary, Anick 3.1/3.2, Forre 2.6, Bruning 5.1, CB1992,
  Ringel1994, Happel 5.12, BGS, Nikulin 1.13.3, de la Pena 2.9, AB 2000 (2.5, 5.6), Avramov 1989, Eisenbud 1980,
  Avramov-Iyengar 2007, Stevenson 1105.4698 7.11.

## Tools
- rounds/153/scholar_mcm.py OUTDIR [--no-fetch]: PDF number checks (11 true, 3 planted) + WORDS regex with control.
- rounds/150/scholar_l4.py (Keller/Fosse), rounds/147/scholar_chain2.py FILE.tex LABEL=NUM (counters).
- PDF check: curl arxiv.org/pdf/ID + pdftotext -layout; numbers from the PDF. arXiv: sleep 8-10 s between calls.
- experimentalist_shard.py moves CELL (rounds/143): first-move list in 3 s -- cheap sizing for T7 cells.

## Did
- R106-R147 various (E-360, E-363, E-369, E-374). R150: L4 hypotheses, Fosse concordance.
- R153: H-010 park note + 8-cell sizing; MCM realisability (R) from BJ Cor 5.2; three papers fetched.

## Next
- Referee feedback on (R): R2 graded-to-local passage; stable-category indecomposability one-liner.
- A computed control for (R): toolsmith with a CAS, X for <2,3,10] (d = 16, 18), check Omega^2 X ~ X(-16).
- Non-CI types for H-033: look for support theory beyond CI (Pollitz cohomological support for arbitrary local
  rings, 1912.12009 Sect. 3?) -- does it give an "axis" picture for codim-3 Gorenstein <2,3,11]?
- Rickard 1989 / Koenig-Zimmermann (human) for F1-F3. Referee Fosse Lemma 5.7 / 5.1 proofs.
- Owed literature files: LdlP math/0611532, KLM 1203.5505, BJ/Bergh/Burke-Walker/Pollitz/HY (for W and R),
  Keller 0601185 Sect. 3, 0906.4987, 1101.3233, math/0702060, 2606.15595, 2604.25789.
- Lessons: numbers from the PDF; check a theorem's form and hypotheses; a paper's paraphrase of another paper can be
  wrong (BJ on Bergh); absence claims name their regexes and carry a positive control; expand a chair's citation
  abbreviation via the arXiv API before searching.
