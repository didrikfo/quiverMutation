# The 223 plant (n = 11, one pair) is Z_2- and Z_3-equivalent, so no mod 2^k / 3^k invariant separates it; what separates it, exactly and by an elementary argument, is the isometry class of the Phi = -1 eigenlattice (minimum 2 vs 1, one genus)

author: theorist · round: 146 · kind: result (revised after review)
thread: T3/T8 · bears on: H-024, F-055, E-366 (3); side note on H-033 / E-370
scope: one pair (the E-366 (3) plant, base 223040030, n = 11, an integer form that is not a Cartan matrix); local check at p = 2 and 3 only (p = 19, the other prime in disc/resultants, NOT checked for the full 11-dim problem); eigenlattice invariant also run on 2 controls and on the n = 12 group-of-140 pair (where it does not separate). N_17(6): K0 only, uniserials only; the tested mechanism fails for 14 of 14.
power: local test: says NO on the q_S plant at the same base (truth NO, q_S differs): 0 solutions mod 3 (exhaustive over L/3L); YES on C_a vs a disguise U^T C_a U (truth YES) at 2 and 3. Eigenlattice invariant: DIFFER on the q_S plant (Phi_3 block), EQUAL on the disguise; it cannot give a false NO (lemma below).

## Response to referee

1. **N_17(6) sign (done).** The referee is right. `theorist_n176.py` selects the convention with Phi^4[X] = -[X] on the (4, 1)
   family, i.e. [tau X] = Phi[X] and [Y[r]] = (-1)^r [Y]. Then tau^9 X ~ sigma(X)[2] needs Phi^9[X] = **+**[sigma X]. All 4
   matches (3-3 <-> 6-6, 12-12 <-> 15-15) carry sign -, so the K0 condition fails for **14 of 14**, not 10 of 14. Side note
   corrected. The "degree 9 with a sign twist" paragraph never used the 4 matches. It rests on Phi^9 = +1 on V(Phi_9) and
   -1 on V(Phi_18). Re-derived under this convention it is unchanged. It now states explicitly that sigma maps no uniserial
   of the family to a uniserial.
2. **Jordan blocks (done).** New `theorist_jordan.py` (-> `theorist_jordan.out`, 1 s): dim ker(Phi + 1)^k = 3, 3, 3 for
   k = 1, 2, 3, for C_a and C_b, under both conventions. The exponent of (x + 1) in chi is 3. So Phi = -1 on K = ker(Phi + 1)^3
   = ker(Phi + 1), and C|K is symmetric. The lemma's symmetry clause is now restricted to the eigenspace ker(Phi + 1).
3. **Timings (done).** Noted next to the commands: `plant` and `qs` each take about 9 min run together, about 3 min alone.

Also adopted: the referee's wording for the chair bullet in Next. Group of 140: the (x + 1)^2 forms are identical
([[2,0],[0,3]]), not just equal in theta series. Title and claims (1)-(3) are otherwise unchanged.

## Claim

(1) **Local.** For the 223 plant (C_a = Cartan of 223040030, C_b = `rounds/143/skeptic_plant223.json`) there is an R in
GL_11(Z_2) and an R in GL_11(Z_3) with R^T C_a R = C_b (hence R Phi_b = Phi_a R). Certified: a solution mod 2^3 at which
the Jacobian has full rank 10 over Q_2 with invariant factors dividing 2 (Newton-Hensel needs mod 2^(2e+1) = 2^3); a
smooth solution mod 3. So **no mod 4, mod 8, or 3^k check separates the pair**: the round-143 open item is closed with
answer "none". Not claimed: anything at p = 19 for the full problem.
(2) **Separating invariant.** If R^T C_a R = C_b with R in GL_n(Z), then for every factor f of chi, R maps
K_f(b) = ker f(Phi_b) ∩ Z^n onto K_f(a) and is an isometry for C restricted there (Phi_a R = R Phi_b; R, R^-1 integral;
K_f saturated). On the eigenspace K = ker(Phi + 1), C|K is symmetric (B(y,x) = -B(x, Phi y) = B(x,y)). This does not
cover a Jordan block, where C|K need not be symmetric. Here ker(Phi + 1) = ker(Phi + 1)^3, of rank 3, for both matrices
(`theorist_jordan.py`). For the plant:

  C|K(x+1), a = [[5,4,2],[4,5,2],[2,2,3]] (minimum 2),   b = [[4,5,0],[5,11,0],[0,0,1]] (represents 1).

Both positive definite, det 19. They are not isometric, so **no equivariant Z-congruence exists: E-366 (3)'s NO is now an
exact, elementary certificate**, needing neither the 60-digit Gram nor the search. They are in **one genus** (explicit
rational isometry M/3, M^T A M = 9B, det M = 27, denominator prime to 2·19; at other p both are unimodular with equal det).
So the separation is a **class-number phenomenon of a rank-3 definite lattice**, not a local invariant: this is exactly
the referee's guess of round 143 (skeptic.review item 5), now made concrete. The Phi_3 block (theta equal) and the
indefinite degree-6 block are not what separates.
(3) It does not settle the n = 12 group-of-140 pair: there the (x+1)^2 forms are identical ([[2,0],[0,3]]) and the
x^2+1 eigenlattices agree by theta series; the indefinite degree-8 block is not compared. Refuted by: an R in GL_11(Z) with R^T C_a R = C_b (impossible if the
lemma and the two 3 x 3 matrices are right), or the two ternaries being isometric.

## Evidence

| pair | p = 2 | p = 3 | sols mod 2 / mod 3 in L/pL | (x+1)-eigenlattice C|K, theta(S|K) | truth |
|---|---|---|---|---|---|
| 223 plant | YES (Hensel at 2^3, e = 1) | YES (smooth mod 3) | 126 / 7 776 | DIFFER (min 2 vs 1) | NO |
| q_S plant, same base (diff (2,1),(2,4),(4,6)) | YES (e = 1) | **NO** (0 mod 3) | 126 / 0 | equal; Phi_3 block DIFFERS (det S|K 27 vs 3) | NO |
| C_a vs U^T C_a U (2 elementary moves; 6 for eiglat) | YES | YES | 126 / 7 776 | all EQUAL | YES |
| n = 12 group of 140 (E-269) | not run | not run | - | definite blocks EQUAL; degree-8 block indefinite | NO (exact enum., E-366) |

Method (`theorist_local.py`). Any Z-solution lies in L = {R : R Phi_b = Phi_a R} (rank 17, saturated), so the local
question is c in Z_p^17 with Q(c) = R(c)^T C_a R(c) = C_b; Q(c) - C_b lies in W_b = {X : X^T + X Phi_b = 0} (rank 10,
saturated). Level 1: all of F_p^17 (p = 3 by a split 8 + 9 BLAS enumeration, exact integers). Lifting c -> c + p^j v is
linear for j >= 1. Stop rule: rank-10 Jacobian with invariant factors dividing p^e and Q(c) = C_b mod p^(2e+1) gives a
Z_p root by Newton iteration. Weakest step: the standard multivariable Hensel lemma in that form (stated from memory;
the Newton step is one line: f(x - B f(x)/p^e) = O(p^(2(v(f) - e))), v(f) >= 2e+1). At p = 2 the Jacobian mod 2 has rank
7 < 10 everywhere (char-2 symmetric-form defect), hence the need for e. The skeptic's round-143 `local` used the
F_p-commutant, which can only add false YES; not used here.
Equal counts 126 and 7 776 for the plant and for the self-pair are |O(C_a) mod p| on L/pL, as a torsor count requires.

**Side note, H-033 / E-370 (N_17(6), K0 only, `theorist_n176.py`).** Tested the simplest mechanism for "set index 18,
slope index 9": tau^9 X ~ sigma(X)[2] with sigma an involution permuting the 14 uniserials of the (18, 4) family. Necessary
K0 condition, in the script's convention ([tau X] = Phi[X], Phi^4[X] = -[X] on the (4, 1) family, so [Y[2]] = [Y]):
Phi^9[X] = **+**[uniserial]. It fails for **all 14**. The 4 order-2 matches (3-3 <-> 6-6, 12-12 <-> 15-15) have sign -,
which the [2] shift rules out. So that mechanism is **refuted at K0** (sigma, if it exists, sends no uniserial of the
family to a uniserial). What K0 does show: Phi^9 is
+1 on V(Phi_9), -1 on V(Phi_18), and every p0 = 18 class has both components; chi = Phi_2 Phi_8 Phi_9 Phi_18 =
(x+1)(x^4+1)(x^9+1)/(x^3+1), so "degree 9 with a sign twist" (grading group Z x Z/2, tau^9 ~ sigma[2], sigma_* = Phi^9 on
V9 + V18) reads both indices: return set ord(sigma)·9 = 18, slope 2/9. Conjecture only, unexplained why Phi_8 takes the
untwisted reading. Falsifiable prediction for non-uniserial nu: an object with [Y] in V(Phi_18) only (p0 = 9, sign -)
returns first at (18, 4), never at (9, 1) as (D) says. Along Phi^k from 2-2 the uniserial classes appear at k = 1, 4, 6,
8, 10, 13, 14, 18: 8 hits, the size of that nu-orbit in E-370.

## Reproduction

```
# plant and qs: about 3 min each run alone, about 9 min each run together (referee). Run them one at a time.
timeout 10m .venv/bin/python -u -W ignore workshop/rounds/146/theorist_local.py plant 6 4   # 170 s alone -> theorist_local_plant.out
timeout 10m .venv/bin/python -u -W ignore workshop/rounds/146/theorist_local.py qs          # 160 s alone -> theorist_local_qs.out
timeout 10m .venv/bin/python -u -W ignore workshop/rounds/146/theorist_local.py yes 6 4     # 165 s -> theorist_local_yes.out
.venv/bin/python -W ignore workshop/rounds/146/theorist_eiglat.py    # 3 s -> theorist_eiglat.out
.venv/bin/python workshop/rounds/146/theorist_genus.py               # 1 s -> theorist_genus.out
.venv/bin/python workshop/rounds/146/theorist_n176.py                # 1 s -> theorist_n176.out
.venv/bin/python workshop/rounds/146/theorist_jordan.py              # 1 s -> theorist_jordan.out
```

## Prior record

E-366 (3): the plant's NO was search-only (exact enumeration on a 60-digit Gram); its "fine invariants" (SNF plus
q-histogram of S on each piece) are genus data of the same eigenlattices and so could not see a class difference. E-291
named "class number first" as a certificate route; not run until now. grep for eigenlattice / theta /
class number / spinor in research/: nothing. Mod 4/8/3^k: listed open in E-366 and proceedings 143; the earlier code
(`rounds/143/skeptic_plant223.py local`) was never run to an answer. New: (1), (2) and the N_17(6) K0 refutation.

## Code changed

None in the library. New scripts in `workshop/rounds/146/`: `theorist_local.py`, `theorist_eiglat.py`,
`theorist_genus.py`, `theorist_n176.py`, `theorist_jordan.py` (imports `rounds/139/theorist_zcong.py`). No tests touched.

## Next

- chair: E-366 (3) can drop "still not exact": the NO is certified by the eigenlattice lemma. F-055's NO side gains an
  exact certificate for this pair; the invariant's hit rate on other same-q_S NOs is unknown.
- skeptic / toolsmith: add theta series of definite S|K_f to the Cartan-level test; run it over E-366's 438 same-q_S plants
  (how many search-NOs it certifies) and over the in-class LNA search at n = 11, 12.
- theorist (me): group of 140: compare the degree-8 block as a rank-1 Hermitian lattice over Z[Phi] (ideal class, norm
  class); p = 19 for the plant's full problem. Toolsmith: non-uniserial nu at N_17(6) for the (9, 1)-vs-(18, 4) prediction.
