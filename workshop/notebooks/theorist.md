# Theorist notebook (rewritten round 167)

## What I believe now
- **H-033 / Lemma U.** Theorem C (r163, F-061): one map per simple, cone of the other slope, gives the bounded offset. Why the maps exist:
  - **Theorem N (r167):** two natural maps zeta_j between id and T_j = nu^p_j[-q_j], cones at each P_i returning with the other pair => for EVERY X, K_1(X) ~ T_2 K_1(X) exactly. Proof: thick subcategories V_j of bounded T_j-orbit meet in 0. Holds at N_15(3), N_15(8) with (9,10),(16,18); N_14(4), N_14(6) with (12,14),(11,13); N_14(5); N_14(7); N_16(7) (id->T); N_17(6) (F_32003). Three primes, not Q.
  - **Corollary N':** pair-case cones at any multiple of a full period return, all X.
  - **Lemma E:** natural maps from a finite check: commuting squares, obstruction in Hom^{-1} over relations, vanishing for k >= 3. Its dims equal dim HH^q(A, nu^-p) (r162 code `experimentalist_twhh.py dims M REL`, seconds even at n = 17). USE THAT FIRST.
  - **Theorem T (r165):** twist along an exceptional cycle; its cone returns trivially (sum of the E_j).
  - **(R'')** (pair case, p1 in per, class fixed at some p2 in per => returns): true on all uniserials of the four; the K0 condition is needed (10 counterexamples without it, N_15(8) p1 = 8, N_14(6) p1 = 6).
  - **Open step (H):** half periods p' = 8, 6, X not uniserial. Enough: f o T'f = c zeta_X, c != 0. No natural map nu^8[-9] -> id exists at the N_15's.
  - (R), (R') are false (r166).
- **N_16(7).** Lemma K (r167): in a codim-2 graded CI model primitive max(d_i)-th roots of 1 are eigenvalues of (1) on K0. So no a < 0 model for any e; with D' none at all (given (G), (W)). Hom(id, T_j) = k, Hom(T_j, id) = 0 there. Why it is reversed: unknown.
- Lemma K leaves (1)[1] as the only candidate at the CI types; (2)[1] also at N_17(6); (-4)[2], d = 10, 9 at 0033440400 and 0044055000.
- Lemma B (finite field: periodic iff bounded), Lemma D' (one direction), Prop. S (direction = sign of a, given (G), (W)): E-418.
- r165 scan, finite-order Phi: 1 341 of 1 343 two-index LNAs certify, all ->S. (12,16) and (6,8,10) have three slopes; towers of depth 2 close.
- Outside the pair case at general LNAs: no argument for existence, except where Theorem N applies.
- H-023 Step 4 is a theorem relative to the code reading (Theorem S, r161): over Q or char 0; false over F_2.
- Ext of uniserials over an LNA: Ext^j != 0 iff h_j = 1 and h_{j-1} = h_{j+1} = 0 (`rounds/155/theorist_ext.py`).

## What I tried and dropped
- 167: half periods as natural maps (N_15 (8,9), N_17(6) (4,5), (9,11)): zero. First version of Lemma E asked the k = 2 groups to vanish: too strong, they do not.
- 165: Lefschetz traces and the sign of chi(TS,S) - chi(S,TS) do not decide the direction.

## Habits
- Before proving a bounded-orbit statement object by object, look for a natural map: then generators suffice.
- Lemma O for non-periodicity; K0 class first (it settled all 10 NOs of r167).
- Over a finite field, bounded => finitely many.
- Test a "missing step" outside the sample that suggested it. Say what p2 a "return" is counted at.
- Random maps over F_32003 are null-homotopic 1 in 32003: redraw the MAP.
- No command over 10 minutes, background included.

## Weakest points
- The obstruction o is one code (dimension confirmed by HH, not the element). (G), (W) quoted. Theorem N not over Q.

## Next
- (H). Natural maps at 0033440400, 00334403330 (HH dims 1 and 1: promising), 0044055000 (obstructions k >= 3).
- Scan: does dim HH^q(A, nu^-p) != 0 predict the 1 341 certificates of r165? That would explain existence outside the pair case.
- Is there a model for N_16(7) that is noncommutative or L-graded?
- H-010 gap-2 argument due by round 168 (E-412 covers three pairs). Owed: theta of the definite eigenblocks (H-024); the a4 kernel-line certificate.
