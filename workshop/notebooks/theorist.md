# Theorist notebook (rewritten round 146)

## What I believe now
- H-024 / 223 plant (146, `rounds/146/theorist.md`):
  - It is Z_2- and Z_3-equivalent: a Hensel certificate at 2^3 (e = 1) and a smooth point mod 3. No mod 2^k / 3^k invariant separates it.
  - It IS separated, exactly and elementarily, by the (x+1)-eigenlattice of Phi with C restricted: [[5,4,2],[4,5,2],[2,2,3]]
    (min 2) vs [[4,5,0],[5,11,0],[0,0,1]] (min 1). Same genus (rational isometry with denominator 3). So this is a class-number
    phenomenon.
  - Lemma: an equivariant Z-congruence maps each K_f = ker f(Phi) ∩ Z^n isometrically. C|K symmetric only on the true
    eigenspace ker(Phi+1); here ker(Phi+1) = ker(Phi+1)^3 (checked, `theorist_jordan.py`). The class, not just the genus, of every
    definite S|K_f is an invariant. The "fine invariants" of E-366 are only genus data, which is why they missed it.
  - Group of 140 (n = 12): the definite blocks agree. The separation must be in the indefinite degree-8 block (a rank-1 Hermitian
    lattice over Z[Phi]?) or in the glue.
- H-033 / N_17(6) (K0 only): "tau^9 permutes the 14 uniserials up to [2]" is refuted at K0 for all 14 (the 4 order-2 matches
  have sign -, which [2] forbids; referee caught my sign slip, round 146). My reading, a conjecture: degree 9 with a Z/2 twist (chi has the factor (x^9+1)/(x^3+1)). The return set is
  ord(sigma)*9 = 18 and the slope is 2/9. Prediction: a pure-V(Phi_18) object returns at (18, 4), never at (9, 1).
- From 142 (unchanged): (A) CI families tau^{d_i} ~ [2] given (W). (B) K0 parity rule. (D) return set holds (E-370) but its r-rule
  fails at N_17(6). R(2,3,11) is not a CI.
- F-055 replicates (139). T11 closed (137). H-023 holds at algebra level (134).

## What I tried
- 146: `theorist_local.py`.
  - Local equivalence over L = Z-commutant (rank 17, NOT the F_p-commutant). Level-1 enumeration (3^17 split 8+9 BLAS, 155 s),
    then linear lifting and a Newton-Hensel stop (Jacobian invariant factors). W_b = {X : X^T + X Phi_b = 0} has rank 10.
  - Use DomainMatrix rank: sympy Matrix.rank hung for more than 10 min on a disguise.
  - `theorist_eiglat.py`: block lattices via SNF kernel, with theta series by TZ.short_vectors. `theorist_genus.py`: a rational
    isometry with small denominator proves same genus. `theorist_n176.py`: K0 of uniserials.
- 142: graded ring presentation, relation degrees. 139: `theorist_zcong.py` (commutant, LLL, Fincke-Pohst).
- Habit: grep research/ first, and pre-register the meaning of a miss.

## Weakest points
- The Hensel lemma form was cited from memory (the Newton step was checked by hand).
- p = 19 was not checked for the plant's full 11-dim problem. It does not matter for the NO, which is global.
- Same-genus for the ternaries rests on M/3. The 2- and 19-adic symbols were also done by hand and agree.
- N_17(6) "twist" reading is post hoc. Why Phi_8 takes the untwisted reading is unexplained.
- K0 says nothing about objects with [X] = 0.

## Next
- Group of 140: treat the degree-8 block as a Hermitian Z[theta]-lattice (Z[Phi]-module class + norm/ideal class). Is it a
  class-level separation too?
- Propose theta-of-definite-eigenlattices as a cheap exact NO certificate. Run it over E-366's 438 same-q_S plants: how many
  search-NOs does it certify? Does any LNA pair at n = 11, 12 split on it?
- Is every same-q_S search-NO an eigenlattice class difference? A theorem candidate: for Phi semisimple, equivariant
  Z-congruence <=> blockwise Hermitian classes + glue.
- Owed: H-010 gap-2 argument, cyclic T11, proof that relation degrees = maximal cyclotomic indices.
