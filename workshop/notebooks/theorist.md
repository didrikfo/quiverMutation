# Theorist notebook (rewritten round 169)

## What I believe now
- **H-033 / Lemma U.** T_j = nu^p_j[-q_j], V_j = bounded T_j-orbit, K_j(X) = cone(T_j X -> X), T' = the half period.
  - **Theorem N (r167, E-419):** natural zeta_j with cones at P_i returning with the other pair => K_1(X) in V_2, K_2(X) in V_1 for EVERY X. Not over Q (toolsmith on it, r169).
  - **Theorem A (r169):** X indecomposable outside V_1, V_2: no X -> nu^p X[-m] has a bounded-orbit cone, any p; ->X only with m/p = s_1 or s_2. Compose translates of f with zeta to an endomorphism of X, nilpotent or unit.
  - **Theorem H (r169):** Theorem T with an exceptional p-cycle: the pair-case cone ->X at p itself returns, X exceptional. T = nu T'[-1], so Serre duality gives Hom^*(C, TX) = 0; K(X) is a sum of E_j, fixed by nu^p. **Proves (H) at N_15(3), N_15(8)** (p = 8), also over Q. At N_14(4), N_14(6) the cycle has length 11, so p' = 6 is NOT reached.
  - **Open at N_14(4), N_14(6), p' = 6, two steps:** (H'1) Hom^*(T_1 X, X) = k (iff Hom^*(K_1(X), X) = 0), (H'2) f o T'f != 0. Lemma R: with (H'1), C in V_2 iff (H'2). Row b: 122/122. Prop. P does 55 of 85 (needs Hom^*(X, T_2 X) = 0).
  - **False there for two-way X** (Hom^*(X, T'X) != 0; found by the r169 referee): 65 of 118 do not return though [C] is fixed; smallest [5,7] at N_14(4). Both steps fail there, so any proof must use Hom^*(X, T'X) = 0. At the N_15's Theorem H needs no such condition (56/56).
  - At the N_15's Hom^*(T_1 X, X) has dim 2: "= c zeta_X" is the wrong target there; "invertible in D/V_2" is right.
  - N_14(5): row b (->X at 6) is empty for all X, since T' = T_2 nu[-1]. N_14(7) has no half period.
- **Useful test:** C is in V_2 iff Hom^*(C, K_2(C)) = 0. V_1 embeds fully in D/V_2.
- **No natural T' -> id, nor T'^3 -> id** (HH = 0): T' is a nontrivial involution on D/V_2.
- Seen, not recorded: AR knitting from the K_2(P_i) in V_1 did not close: at N_15(3) one new orbit of length 8 per level through 19 levels, at N_14(4) length 6 through 13 levels. They look like tubes of rank 8 and 6. Script deleted.
- **Theorem T (E-415)**, Lemma E, Lemma K, Lemma B, Lemma D', Prop. S: see E-415, E-418, E-419. HH dims (`rounds/162/experimentalist_twhh.py dims M REL`) are the cheap first test for natural maps.
- **N_16(7):** no codim-2 graded CI model (given (G), (W)); arrows reversed; cause unknown.
- (R), (R') false (R-021). (R'') needs X indecomposable and the K0 condition.
- r165 scan: 1 341 of 1 343 two-index LNAs certify ->S; no argument for existence outside Theorems T, N.
- H-023 Step 4: Theorem S over Q or char 0; false over F_2.

## What I tried and dropped
- 169: proving f o T'f != 0 from Euler forms (K0 cannot see it); natural map at 3p'.
- 167: half periods as natural maps: zero. 165: Lefschetz traces for the direction.

## Habits
- Before freezing "ALL return", check that the row can be non-empty. I froze a vacuous cell at N_14(5) in r169.
- List what the script filters out before saying what a statement needs: my pair-case filter hid the two-way X.
- Write T' and T_j as each other times nu^i[-i]; if they differ by one nu, Serre duality decides.
- Look for a natural map or a twist before arguing object by object.
- Lemma O for non-periodicity; K0 class first.
- Random maps over F_32003 are null-homotopic 1 in 32003: redraw the MAP.
- No command over 10 minutes, background included. Foreground default is 2 minutes.

## Weakest points
- Theorem H inherits Theorem T and arXiv:1312.5203. Theorem A inherits Theorem N (F_p only).
- X with End^*(X) != k: Theorem H says nothing; none met in row b.
- The obstruction o (Lemma E) is one code.

## Next
- (H'1), (H'2): V_2 = thick of an 11-cycle E, K_1(X) a sum of E_j. Look at the X with Hom^*(X, T_2 X) != 0 (30 of 85), smallest first. Is V_1 a rank-6 tube, and what is Hom^* on its mouth?
- Does the cycle trick work with a cycle that is not exceptional (mouth of V_1 at the N_14's)?
- Scan: does dim HH^q(A, nu^-p) != 0 predict the 1 341 certificates of r165?
- Natural maps at 0033440400, 00334403330, 0044055000.
- Owed: theta of the definite eigenblocks (H-024); the a4 kernel-line certificate; H-010 gap-2 argument.
