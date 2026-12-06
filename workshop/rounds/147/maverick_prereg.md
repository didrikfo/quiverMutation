# Maverick round 147 -- pre-registration (written before any computation this round)

Data: uniserials of three LNAs; p0, eps, D/O labels from `workshop/rounds/145/maverick_one_*.out` (r145 K0 scan).
nu = maverick_nu2 (rounds/135), GF(2^31-1). Notation: nu^k X ~ X[q] is a return (k, q); shift s(k) = -t over
the degrees t where H^t(nu^k X) != 0; smax(k), smin(k) the largest and smallest shift, width w(k) = smax - smin.

Algebras, runs (m = 2 p0 of the O-only uniserials = ord of Phi in both S1 cases):
- N_14(7) = 777777700000: 62 O-only (p0 = 63, eps -), 15 D (4 at (7, 8), 11 at (9, 10) in nu terms). m = 126.
- 00334403330: 37 O-only (p0 = 35, eps -), 5 D (1 at (5, 6), 4 at (7, 8)). m = 70.
- N_17(6) = 666666666660000 (control for the width law, not an O-weak test): 69 with p0 = 72, 4 at (4, 5), 14 at
  (18, 22). m = 72.

## P1 (O-weak vs D). Readings of the return set:
  D: returns iff p0 divides a maximal cyclotomic index (O-only uniserials never return);
  O-weak: returns iff p0 < ord, at SOME multiple of p0 (k = p0 already excluded in r145; next is k = 2 p0 = ord);
  S (my slope reading, new here): each touched eigen-piece carries a shift rate; returns iff all touched pieces have
     one rate; equivalent to D's set on these algebras (so P1 cannot separate D from S).
Prediction (D, S): 0 of 62 (N_14(7)) and 0 of 37 (00334403330) return at any k <= m, in particular not at k = 126,
70 = ord (where Phi^ord = 1 makes every return K0-allowed). O-weak predicts returns at k = 2 p0.
Positive controls in the same run: the 15 / 5 D-returners return at k = m with q = 144 / 140 (N_14(7), 7- / 9-family)
and q = 84 / 80 (00334403330, 5- / 7-family).

## P2 (width law; new, the reframing). For a mixed uniserial (O-only; or p0 = 72 at N_17(6)) the two ends of nu^k X
travel at the two family rates: for k >= k0 (k0 <= m/2),
  smax(k + a) - smax(k) = a + a/p_fast * r_fast ... concretely:
  N_14(7):      smax(k+7)  - smax(k) = 8,  smin(k+9)  - smin(k) = 10;  smax(k+63)-smax(k) = 72, smin: 70; width +2 per 63.
  00334403330:  smax(k+5)  - smax(k) = 6,  smin(k+7)  - smin(k) = 8;   per 35: 42 and 40; width +2 per 35.
  N_17(6):      smax(k+4)  - smax(k) = 5,  smin(k+18) - smin(k) = 22;  per 36: 45 and 44; width +1 per 36.
  (fast end = family with the larger q/k: 8/7 > 10/9, 6/5 > 8/7, 5/4 > 11/9.)
So width grows linearly without bound, which (if it persists) excludes O-weak for ALL k, not just k <= m.
Control (NO where NO is true): the D-returners' width is bounded (periodic, 0 at each return): the growth detector
must say "no growth" on all of them.
Refuted by: any mixed uniserial with bounded width over k in [m/2, m], or the ends' increments not equal to the two
rates for k >= m/2 on most objects; P1 refuted by any O-only return (that would also kill P2 for that object).
Weaker fallback I would still count as support: width(m) - width(m/2) = 2, 2, 1 exactly on every mixed object.
