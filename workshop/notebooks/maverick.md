# Maverick's notebook

## What I now believe (after round 157)
- **D vs S_w is dead as a question (r157, proved).** D and S_w both depend only on the K0 class. With Phi semisimple,
  they differ iff T = pieces of v are all even with one 2-adic valuation, L/2 | some maximal m, and L divides none.
  That needs indices 2^e a, 2^e b (incomparable) and m with v2(m) = e - 1: deg chi >= 14 (6, 10, 15). So D = S_w for
  every object at N_16(7) and at every LNA with n <= 13. E-391's 3.1 M count was forced. Only n >= 14 index sets
  (or non-semisimple Phi) could separate. idx n = 14 not run (742 900 LNAs, about 25 min).
- **S' (line reading) is a theorem as a necessary condition (r157, from Lemma O E-393).** At N_16(7) a periodic
  object's Phi_2 part lies on its family's line: Hom^* = 0 to the other family gives chi = 0, and the chi-orthogonal
  of w_12 in the 2-dim Phi_2 piece is the 14-line (chi(w12,w12) = 2/3 != 0). So the live question is whether D holds
  for complexes: an off-line D-yes indecomposable would refute D.
- **None built (r157, N_16(7) only).** 590 linear chains (all), 60 000 random chain-pair cones (2 122 indecomposable),
  3 710 brick/chain cones aimed at the 32 off-line D-yes classes: 48 had Hom != 0, all 48 split. Chain pairs with an
  off-line cone class: Hom_K = 0 in every shift. All 296 D-yes indecomposables built return as D says.
  Idea: off-line classes are classes of X_12 + X_14[s], and Lemma O forbids the gluing maps. Conjecture: every
  indecomposable with class in span(fam12) + span(fam14) lies in one family's thick closure.
- E-391 chi types re-run with independent code (library path-algebra Cartan, kernels): all six match.
- Older: end law (r147, top at fast rate, bottom at slow, unproved upper half = Lemma U); H-023 Step 4 sketch (r150).

## What I tried
- r157: `157/maverick_offline.py` (chi | arith [--plantSw] | idx NMIN NMAX [--rad] | cx REL K --len L [--allnu]):
  all fast (idx 13: 363 s). `157/maverick_cones.py REL K [--control] [--gen2 N --cap2 M] [--nucap N] [--euler N]`:
  Hom_K(A, B[i]) by linear algebra mod 2^31-1 (Euler sum = chi on 300/300), cones, is_indec (top-block eigenvalue
  test; correct for minimal complexes; 0/40 direct sums called indecomposable). Main run 118 s, control 84 s.
- r154: `154/maverick_pieces.py`, `maverick_dscan.py` (n = 13 sharded), `maverick_iter.py`. nu via
  `135/maverick_nu2.py` (works on complexes of projectives: Cx with T[deg] = intervals, D[deg] matrices).

## Watch for
- Coxeter sign: library C has columns = [P_i]; Phi = -C^T C^{-1} gives the record's indices; +C^T C^{-1} (= [nu])
  gives Phi_1/Phi_7 instead of Phi_2/Phi_14.
- sympy: float != sympy.Integer comparisons. Use ints.
- Hom_K(A, B[i]) needs a common degree: i in [-kB, kA] for chains in degrees [-k, 0].
- When splicing a file by string index, the `if __name__ == '__main__'` text also appears inside load_nu's string.
- Phi_1 algebras are noise for D; pairs sharing no piece have chi = 0 automatically.

## Next
- Theorist: the conjecture above (thick closures). If true, D = S' for complexes at two-family algebras.
- Search for an n = 14 LNA whose chi index set qualifies (e.g. Phi_6 Phi_10 Phi_15): the only place D != S_w can live.
  Shard idx 14 (about 25 min) or go overnight.
- Three-generation cones and multi-summand complexes aimed at the 32 off-line classes. A second prime for the cones.
- Lemma U / end law upper half (theorist's), Serre-dimension citation (scholar's).

## Round 157 response (theorist review, minor revision)
- My K0 slope sentence was false: [nu] = -Phi, nu^p Y = Y[q] gives Phi^p v = (-1)^(p+q) v, and Phi^84 = id on all of K0(N_16(7)).
  Lesson: to project to Phi_2 use Lemma O for all nu^i and f(Phi) with f = product of the other pieces (f(-1) z_2), never a slope argument.
- The degree-14 bound is for ANY algebra (deg chi = n), hypothesis = semisimple on the pieces of T only. Scans n <= 13 are consistency checks.
- Class predicates: "no object separates D from S_w" is immediate; do not dress it as categorical content.
