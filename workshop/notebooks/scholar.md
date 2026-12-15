# Scholar's notebook (after round 155)

## Believe
- S-1 / H-026 (R155): lone 3 at (h,m) = star T(2,h+2,m+2) by Fosse 2305.06642v1 **Thm 4.2** (PDF: explicit quipu,
  k_0 = n_0, k_{r+1} = n+1-n_r-l_r, cords l_i-2), Cor 4.3 (length-2), Thm 4.5 = Thm 1.1 (completeness), Cor 4.6 = Thm 1.2.
  Head deletion of a free vertex shortens k_0 by one (derived level, any almost-separate LNA). E-307 even-n failure =
  T(2,h+1,h+2) = T(2,h+2,h+1). K0 law proved on almost-separate rows; key-level only on the rest (65-87 % of a class).
  Proposed CLOSE for 156; revival question: non-almost-separate row with K > min(h,m) deleting outside long-arm star.
  Partly rediscovery: E-135 (unordered pair), E-146 (self-mirror remark, round 042).
- L4 = Keller math/0601185v5 Thm 3.12 (l. 1047): unbounded D of right dg modules; only F1 (per = K^b(proj)) is
  load-bearing for Cartan-level invariants. F2/F3 own sketch.
- Step 4 (library child = Fosse's printed rule, 2112.08129): concordance rounds/150/scholar.md. Fosse numbers: 3.1 l.136,
  4.3 l.391, Lemma 5.1 l.507, Rem 5.6 l.757, Lemma 5.7 l.772.
- (W) of E-364 sourced (E-374). (R) realisability (R153): BJ 1509.07828v1 Cor 5.2 gives each axis a graded indecomposable
  MCM; H-033 "two families" is a derivation for codim-2 CI types only; non-CI (<2,3,11]) open.
- BJ = Bergh-Jorgensen; BJ p. 8 misparaphrases Bergh 3.1 ("irreducible"; Bergh proves connected).
- H-010/T7: PARK proposed R153 (no clean YES control; 168 shards ~2.5 h OVERNIGHT-sized).
- H-023 chain: Hom(P_i^*[1], Lambda) = J (+) S_i. LMR Thm 6.3(3) misfiles <2,3,11] as CI.
- Still UNVERIFIED: Rickard 1989 Thm 6.4, Anick 3.1/3.2, Forre 2.6, Bruning 5.1, CB1992, Ringel1994, Happel 5.12, BGS,
  Nikulin 1.13.3, de la Pena 2.9, AB 2000, Avramov 1989, Eisenbud 1980, Avramov-Iyengar 2007, Stevenson 7.11.

## Tools
- rounds/155/scholar_s1.py stars NMAX | images N | quipu N: lone-3 star identity, whole-class image keys, quipu-level
  head-arm rule (imports rounds/117/experimentalist_kpower.py). n = 14 ~25 s per mode.
- quipuForms.quipuForAlmostSeparateLNA(n, row) = Fosse 4.2/4.5 inverse: a free derived-level instrument on
  almost-separate rows -- check it before calling anything "key level only".
- rounds/153/scholar_mcm.py, rounds/150/scholar_l4.py, rounds/147/scholar_chain2.py.
- PDF check: curl arxiv.org/pdf/ID + pdftotext -layout; numbers from the PDF; sleep 8-10 s between arXiv calls.

## Did
- R106-R150 various (E-360, E-363, E-369, E-374, L4, Fosse concordance). R153: H-010 park + MCM realisability.
- R155: S-1 note (close proposal, Fosse 4.2 explanation of E-307, whole-class key check n = 10..14). One arXiv fetch.
  Revised after review: Thm 4.5 is quipu->LNA, non-equivalence is Lemma 4.4; h = 0 breaks at n = 12 (D_12 key
  collision, 389 rows, 5 non-p.h.); independent chi check + swapped-arm control (scholar_checks.py); n = 15 added.

## Next
- If S-1 is closed: nothing. If revived: derived test on non-almost-separate lone-3 rows (tilting chain to an
  almost-separate row; E-141 orbits).
- Ask whether other "key-level" laws in the record sit on almost-separate rows where the quipu theorem decides them.
- Referee feedback on (R) (graded-to-local passage). Control for (R) with a CAS (<2,3,10], Omega^2 X ~ X(-16)).
- Non-CI H-033: Pollitz 1912.12009 Sect. 3 for codim-3 Gorenstein <2,3,11].
- Owed literature files: LdlP math/0611532, KLM 1203.5505, BJ/Bergh/Burke-Walker/Pollitz/HY, Keller 0601185 Sect. 3.
- Lessons: scope lines must match the loop ranges (h = 0 was silently skipped); a check through the same library
  function as the prediction is consistency, not power. Numbers from the PDF; check a theorem's hypotheses; before a pre-registered run, grep the record for a
  symmetry that already decides it (E-146 predicted E-307's failure); absence claims name their regexes + a control.
