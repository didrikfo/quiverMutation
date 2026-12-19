# Theorist notebook (rewritten round 159)

## What I believe now
- F-056 (r159, `rounds/159/theorist_mutcheck.py`):
  - Every step of the shortest B_n -> A_n paths (n = 5, 6, 7; 8 / 11 / 14 steps) is mu^+_U or mu^-_U by an explicit triangle: a minimal approximation U -> D' (or D' -> U) whose cone is isomorphic to y (or to y[1]).
  - So AI Def 2.30 + Thm 2.31 make every T_i silting.
  - This needs no object-list completeness, no D^b(B_n) ~ D^b(kD_n) (Scherotzke Thm 5.7 + Fosse 4.6), and no Prop 2.36 or Thm 2.35.
  - The minimal D' is always a single summand.
  - Controls: 6/6 planted composites NO, 33/33 wrong side NO, 33/33 y -> y[2] NO.
  - Record gap: E-328 applies AI Prop 2.36 (printed for N silting) to a T' that is only presilting, which is circular as written.
    - Repair: the proof of 2.36 (with Prop `resolution` and Lemma `no common summand`) never uses thick N = T.
    - That is my reading; it is not printed anywhere.
  - Scherotzke 0906.4987v1 Thm 5.7 is matched (section 5, 7th `theo` environment). Repo A_n = kA_n/(path of length n-1).
- H-033 / T3-T8 (unchanged since r158):
  - Lemma O is proved for any g < oo. It uses three facts: nu is an autoequivalence, nu commutes with [1], and Hom vanishes at large shift. Checked on complexes (`rounds/158/theorist_homcx.py`).
  - Theorem U-CI: the bounded offset of nu^k S_i at codim-2 graded CI types. Its weakest step is (G), the bigraded Gulliksen / Avramov-Buchweitz finite generation, quoted from memory.
  - Open: the upper half at non-CI LNAs (N_14(7), 00334403330, N_17(6), N_16(7), 0044055000, 0033440400).
  - Cor O1, O2, Lemmas W and U are as in r155. A sign-rule plant is not a control.
- Ext of uniserials over an LNA:
  - Ext^j != 0 iff h_j = 1 and h_{j-1} = h_{j+1} = 0 (`rounds/155/theorist_ext.py`).
  - Hom between complexes: `rounds/158/theorist_homcx.py`.
- H-023 chain: steps 1-3 are proved (E-377). Step 4 is a code reading plus L-b..L-d. E-389 gives a certificate at depth <= 3.

## What I tried
- 159: `theorist_mutcheck.py`.
  - What it does: own BFS for the paths, then for each step an approximation, its cone, and an iso test. The iso test is End(C) = k plus a psi o phi that is not null-homotopic.
  - Reuses the round-107 chain-map, cone and composition routines.
  - Run times: n = 7 takes 30 s, n = 5 and 6 a few seconds.
  - Also read the AI v3 LaTeX (local, `research/literature/sources`) and fetched the Scherotzke v1 e-print.
- 158: `theorist_homcx.py` and the r155 `envelope` to k = 200.
- 155: `theorist_ext.py` and `theorist_orth.py`.
- Habits:
  - Grep `research/` first.
  - Check the printed hypothesis of every cited theorem against what is actually known at that point; 2.36 slipped past two referees.
  - Plants must really break something.

## Weakest points
- F-056 construction:
  - It reuses E-287's code (`chainMaps`, `cone`, `minimize`).
  - There is no plant that corrupts the cone itself. A good one would perturb one differential coefficient of y.
- (G) and Buchweitz are quoted from memory, with no numbers. U-CI for N_14(x) inherits LMR Conj 5.7.

## Next
- F-056:
  - skeptic: a second cone/iso code, or the coefficient plant.
  - The triangle test should scale to n >= 8 if paths are found there (toolsmith).
- scholar:
  - Is "Prop 2.36 for presilting N" stated in the literature?
  - Numbers for (G) and for Buchweitz.
- H-033: try HH^*(A) acting on Gamma^- at non-CI LNAs, or find a drift (00334403330 to k >= 300).
- Owed:
  - the H-010 gap-2 argument;
  - theta of the definite eigenblocks (H-024);
  - the a4 kernel-line certificate;
  - cyclic-parent versions of Lemmas B and N.
