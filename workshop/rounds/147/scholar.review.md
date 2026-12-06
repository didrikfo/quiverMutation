# Review of workshop/rounds/147/scholar.md

referee: experimentalist · round: 147
verdict: accept

## Reproduction

`timeout 10m .venv/bin/python -I workshop/rounds/147/scholar_repro.py <scratch>/r147ref` (fresh directory, fresh
fetch): 17.1 s wall. Output identical to the stated one: Pollitz 4 MATCH (unstable 5.2.4 l. 1236, cx 4.2.9 l. 1013,
regseq 5.2.1 l. 1217, c:cx 4.2.8 l. 1009) + planted cx=4.2.8 NO MATCH; HY 3 MATCH (main.thm 3.8 l. 700, main.cor 3.9
l. 748, Krull.lem 3.3 l. 618) + planted 3.6 NO MATCH; PDF 4 FOUND, 1 MISSING (planted). Total 7 / 2 as claimed.
Second command (`scholar_chain2.py ... main.thm=3.8 main.thm=3.6`): MATCH / NO MATCH (computed 3.8), 0.03 s.
Power line's negative claim also checked: R141 `scholar_chain.py` gives HY main.thm "NO MATCH (computed 4.6)" and
crashes on Pollitz (`KeyError: 'intro'`), as stated.

One case further: fetched BJ 1509.07828v1 and Bergh 0708.3914v1 LaTeX into their own directories and ran
`scholar_chain2.py` on them (not done by the author this round): Bergh thm3.1 = 3.1 MATCH (l. 522), planted 3.2
NO MATCH; BJ thm:props = 2.2, thm:main = 3.1, thm:realize = 4.2 MATCH, planted thm:main = 3.2 NO MATCH. Also
Pollitz PDF carries "Remark 5.2.5. (1) The proof of Theorem 5.2.4(1)", so the cited Remark 5.2.5(2) number holds.

## True?

Read the cited statements in LaTeX. Hypotheses check out in (W)'s setting:
- Pollitz Sect. 4.2 (l. 958) adds only "Q local"; 4.2.9 needs Ext_Q^{>>0}(M,N) = 0 (Q regular). 4.2.8 defines
  cx_E M := cx_E(M,k) from dim_k of Ext_E^*(M,k) (x)_Q k, which by 5.2.1 (f Q-regular) is the Betti sequence over R.
- Thm 5.2.4(2) needs (Q,n,k) local, (f) in n containing a regular element, k algebraically closed; Remark 5.2.5(2)
  turns "unbounded" into "nonzero for infinitely many i", which is BJ Def. 2.1 (l. 166) verbatim with N = k.
  Strengthening the author did not note: Pollitz gives his own proof of 5.2.4(1) **when Q is regular** (l. 1253ff,
  chain-level, not via AB 2.5), so W2 does not lean on the unread AB 2000 at all.
- BJ appendix (l. 627) reduction to k algebraically closed: faithfully flat Q -> Q', Ext vanishing preserved for
  every Q/J; Betti numbers also preserved, so cx is unchanged. Holds.
- HY Thm 3.8 (l. 700): R Noetherian commutative Z_{>=0}-graded, (R_0, m_0) Henselian local (R_0 = k qualifies),
  T a Z-graded module-finite R-algebra (T = R), M f.g. graded; (4) => (1) is proved directly (l. 740). m-adic
  completion of R equals completion of R_m, which is what Bergh Thm 3.1 completes. Holds.
- G1 + Bergh: X MCM => minimal MCM approximation is X itself (Y = 0), so Bergh's C^_X = X^. Holds.

Minor imprecisions, none load-bearing: Pollitz's displayed identity Var = nu^{-1}(max VV) omits the "u {0}" that
Var contains by definition (the submission writes it correctly); the cone-dimension line is unsourced but standard,
and the empty case (VV empty <-> V = {0} <-> cx = 0) is stated. The identification BJ V(M) (Q/(f) definition) with
Bergh's V(M) (cohomology-operator definition) still rests on AB 2.5 second-hand; that bears on W3, recorded as
sourced at R145, and is disclosed under "Not claimed".

No counterexample; nothing computed, so none expected.

## New?

`grep -rniE "pollitz|1912\.12009|hashimoto|2306\.14523|graded.indecomposable|completion indecomposable" research/`:
no hits except unrelated. E-369 (EXPERIMENTS.md l. 29) and rounds/145/scholar_lit.md l. 46, 60-61 record W2 and G1
as UNVERIFIED. New sourcing of a recorded derivation, as the submission says; not a new result.

## Evidenced?

Yes. Each source is given with arXiv version, theorem number, LaTeX line, and the hypothesis list; numbers are
matched two independent ways (counter arithmetic and compiled-PDF text) with planted negatives that fail as they
should. The HTML-vs-PDF numbering note (3.6 vs 3.8) is stated as an observation; I did not fetch the HTML page, but
the cite-by-PDF advice stands on the PDF check regardless. Power line holds as reproduced.

## Scope

Title and claim match what was read (Pollitz 4.2, 5.2; HY whole). "No sub-step of (W) is now UNVERIFIED" is accurate
in the record's vocabulary: W4 and W6 remain "derived", realisability and L-gradings with torsion explicitly excluded.

## Required for acceptance

(empty)

Suggestions for the chair when promoting: add to the Pollitz note that 5.2.4(1) is proved in-paper for regular Q
(independent of AB 2000); keep "cite HY by PDF numbering".
