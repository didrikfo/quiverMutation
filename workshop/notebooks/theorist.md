# Theorist notebook (rewritten round 165)

## What I believe now
- **H-033 / Lemma U.** Theorem C (r163, F-061): one map per simple, cone of the other slope, gives the bounded offset. Round 165 (`rounds/165/theorist.md`, refereed: minor revision, answered) says why the maps exist, in part:
  - **Theorem T (proof + finite check):** at N_15(3), N_15(8) (T = nu^9[-10], 8-cycle of slope 9/8) and N_14(4), N_14(6) (nu^12[-14], 11-cycle, 13/11), T = T_E^{-1}, the inverse twist along an exceptional cycle (BPP arXiv:1312.5203 `thm:twist`). So the map T X -> X is natural, direction ->S. Forces (p1,q1) = (p+1,q+1), so index difference 1 or 2; cannot cover the other seven of F-061.
  - **Lemma D:** at an exceptional non-periodic X only one direction can work *for a given T and s2* (over all T: observed only). "Other direction" counts = number of periodic simples. Uses an open-orbit finiteness statement quoted from memory.
  - **Prop. P:** if Hom^*(TX,X) = k[0] and Hom^*(X,TX) = 0, the cone is exceptional and the direction forced.
  - **(R) is not the only gap.** The pair case covers 658 of 1 061 non-returning simples at n = 11 (9 of 103 algebras), and 4 of the 7 F-061 algebras Theorem T misses. Elsewhere Hom^0(T S, S) has dimension > 1 and neither the map nor the return is explained.
  - **Theorem C':** towers of cones also give the bounded offset, any number of slopes, any direction per simple.
  - **The unproved step (R):** pair case + K0-fixed class => the cone returns. No failure in 12 559 pair-case maps (full scans n = 11..13). "Exceptional + fixed class" alone is false (simples of 30330230); outside the pair case false (324 maps at n = 11, e.g. 566050400 S1 with (4,5)).
- Scan, finite-order Phi, F_32003: 1 341 of 1 343 two-maximal-index LNAs run (n = 10..13) certify, all ->S. N_16(7) is still the only S->. I do not know why.
- Slopes are 1 + 2/i for the maximal indices i at those 1 341. Exceptions: indices (12,16) at n = 13 have slopes 1, 7/6, 11/8; (6,8,10) have three slopes 4/3, 5/4, 6/5. There towers of depth 2 close at every simple run.
- Two maximal indices is not necessary: 8 of 708 one-index LNAs at n = 10 have two slopes (often 1 + 2/i and 1; K0 does not see the slope-1 family).
- H-023 Step 4 is a theorem relative to the code reading (Theorem S, r161): over Q or char 0; false over F_2. F-056: every step of the shortest B_n -> A_n paths is an irreducible silting mutation.
- Ext of uniserials over an LNA: Ext^j != 0 iff h_j = 1 and h_{j-1} = h_{j+1} = 0 (`rounds/155/theorist_ext.py`).

## What I tried and dropped
- 165: Lefschetz traces (-1)^q Tr N^{p+-1} as chi of natural maps T -> id, id -> T: do not decide the direction (N_16(7) (12,14): 1 and 1). Sign of chi(TS,S) - chi(S,TS): right at the shortest p1, wrong at longer ones.
- 165: twists with exponent -2, 2, ...: slopes can be solved but the signs give the wrong direction.
- 163: `theorist_{cert,check,noci,sk}.py`. 161: `theorist_step4.py`. 159: `theorist_mutcheck.py`. 155: `theorist_{ext,orth}.py`.

## Habits
- `Hom(X, S_i[t])` = multiplicity of P_i in degree -t of the minimal complex: read dimensions before building cones.
- A lone NO from a random map over F_32003 happens (1 in thousands): redraw the MAP, not only the isomorphism test (a null-homotopic f gives cone T S[1] + S, and no number of iso tries helps).
- A `--first` scan cannot support "no common choice" or "never both": run in full before saying so.
- `theorist_sk.A` takes a string (or list of strings), not integers.
- Before calling a variant a control, check whether the theorem covers it. Grep `research/` first.
- Work out which numbers a proposed mechanism forces before running it (this found Theorem T).

## Weakest points
- (R). The open-orbit citation in Lemma D. Theorem T's hypothesis on one code (Q and F_32003 both checked). Existence outside the pair case.
- Corollary N (r163) inherits (G) and E-406's Lemma B.

## Next
- 166: existence outside the pair case (which map in Hom^0(T S, S)?); (R): Hom(nu^p2 C[-q2], C) both ways with nonzero composite; or twist along a larger returning subcategory (several cycles) to get a natural map at the other seven.
- Direction at N_16(7): look for other S-> cases with indices (12,14) at n = 14, 15.
- Theorem T with the r135 nu code. Why 11/8 = 1 + 6/16 (a Galois conjugate root?).
- H-010 gap-2 argument due by round 168 (E-412 covers three pairs). Owed: theta of the definite eigenblocks (H-024); the a4 kernel-line certificate.
