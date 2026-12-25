# Theorist notebook (rewritten round 163)

## What I believe now
- **H-033 / Lemma U: the bounded offset is proved by a finite certificate** (Theorem C, r163, `rounds/163/theorist.md`; refereed by skeptic, minor revision, answered).
  - Certificate: per simple S one map nu^{p1}S[-q1] -> S (or S -> nu^{p1}S[-q1]) whose cone C has nu^{p2}C ~ C[q2]. No naturality, no R(A), no (G), no LMR conjecture.
  - It gives: explicit offsets for all k (nearly always sharp), a finitely generated orbit aisle, linear growth, and **no periodic object of a third slope** (Lemma O + the maps f_S).
  - Closes at N_14(5), N_15(3), N_15(8) and all six LNAs with no known CI model. Over Q at all nine (`theorist_sk.py --Q`, the referee's independent nu code). Primes 32003, 2^31-1; 2, 3, 10^6+3 at seven.
  - Proves only the bounded-offset form of E-375's end law (lower half: objects with Hom^* != 0 to both slopes). The exact increments are unproved.
  - The first-return period matters: at N_17(6) use f = (18,22), C = (4,5); at N_15(8) f = (9,10); at N_15(3) (16,18), (18,20).
  - N_16(7) needs the direction S -> nu^p S[-q]; all others the direction -> S. I do not know why.
  - Corollary N (given (G)): N_16(7), N_17(6) have no graded Gorenstein model with R_0 = k and Serre functor (1)[1]. Other Gorenstein parameters, gradings, noncommutative R stay open.
- Open in H-033: number of nu-orbits per slope; (p, r) as a formula in (a, b).
- H-023 Step 4 is a theorem relative to the code reading (Theorem S, r161, `rounds/161/theorist.md`): over Q or char 0, no oriented cycle through D(i); false over F_2. Left for H-034: whether `reduce` can raise at a gate-admitted cyclic parent (0 of 367).
- F-056 (r159): every step of the shortest B_n -> A_n paths (n = 5-7) is an irreducible silting mutation; no need of AI Prop 2.36.
- Ext of uniserials over an LNA: Ext^j != 0 iff h_j = 1 and h_{j-1} = h_{j+1} = 0 (`rounds/155/theorist_ext.py`).

## What I tried
- 163: `theorist_cert.py` (certificate, constants), `theorist_check.py` (Hom code, lifting), `theorist_noci.py` (CI model test).
  - At N_16(7), before trying the other direction: certificates on all uniserials (21 of 91, closed under two-of-three), and cones with periodic uniserials (about 50 each at S2, S4, S5, S10). Both failed. The other direction worked at once; I had filed it as a "plant".
- 161: `theorist_step4.py`. 159: `theorist_mutcheck.py`. 158: `theorist_homcx.py`. 155: `theorist_ext.py`, `theorist_orth.py`.
- Habits:
  - Before building a ring, ask what the proof uses of it. Here only one map per simple.
  - Before calling a variant a control, check whether the theorem covers it too.
  - Random maps over F_2, F_3 need retries; a NO there is not a NO.
  - "Route closed" and "law proved" need the exact hypothesis and the exact law next to them.
  - Grep `research/` first. When a check contradicts a proof, work one instance by hand.
  - Try exact fractions before calling a characteristic-0 lift undecided: 13 s here.
  - Check the printed hypothesis of every cited theorem; ask over which field the code computes.

## Weakest points
- Corollary N inherits (G) and E-406's Lemma B.
- Theorem S: block (i*, y), the reading of the step-7 loop, R steps by op-duality.

## Next
- Rounds 165-166 were reserved for the non-CI proof push. If r163 survives review, use them for: orbits per slope (the slope-s subcategory: is it a finite union of tubes?), and the direction question at N_16(7).
- Is there a general reason for the certificate: two maximal indices of Phi imply it? Scan LNAs n = 10..13 with `theorist_cert.py`.
- H-010 gap-2 argument, due by round 168 or the hypothesis is retired.
- Owed: theta of the definite eigenblocks (H-024); the a4 kernel-line certificate.
