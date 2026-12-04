# Maverick r145 -- pre-registration (written before any computation this round)

Sources read before writing: E-355, E-362, E-363, E-364 (titles + scope), R-019, rounds/142/theorist.md,
rounds/144/maverick.md, my notebook. Known before writing: E-362 (N_15(7): all 84 uniserials return at (7, 1),
both codes) and the theorist's K0 claim Phi^7 = -I at N_15(7). So N_15(7) is a retrodiction/control, not a test.

## Notation (fixed now)
Phi = -C C^{-T} (class of tau on K0, as in theorist_fuchsian.k0_periods 'CC-T'); chi = char poly of Phi.
For a uniserial X: p0(X) = least p >= 1 with Phi^p [X] = eps [X], eps = +-1 (p0 = inf if none).
I = {k : Phi_k divides chi}; M = maximal elements of I under divisibility; L2 = two largest elements of I;
ord = order of Phi (inf if chi has a non-cyclotomic factor or Phi is not semisimple).
(B) (theorem, E-364): any return (p, r) has p0 | p and (-1)^r = eps^(p/p0).

## The three readings, as uniserial-return rules
- (D) CI-degree / max-index: X returns iff p0 < inf and p0 | d for some d in M (d = relation degrees where a
  codim-2 CI Fuchsian model exists; these equal M on all recorded cases, E-364 table 1). First return
  (p0, 1) if eps = -, (p0, 2) if eps = +. Families: tau^d ~ [2], d in M.
- (L2) two largest cyclotomic indices: X returns iff p0 | d for some d in L2; same first-return rule;
  families tau^d ~ [2], d in L2 (always two when |I| >= 2).
- (O) "p0 < ord": X returns iff p0 < ord (ord may be inf); first return by the same sign rule.
  Convention forced by E-362: p0 is the +- period, ord the true order (at N_15(7) the +- order is 7 = p0 and
  all uniserials return, so "p0 < +-order" is already dead). Known tension, stated now: on an FCY
  hypersurface (N_14(3)) every object returns (E-353), so a uniserial with p0 = ord there would contradict (O);
  I will check whether such a uniserial exists in the recorded controls before scanning (calibration).

## Prediction for N_15(7) (n = 15, Kupisch <7^8, 0^5>)
If Phi^7 = -I: I = {14, 2} (eigenvalues z with z^7 = -1; chi has odd degree, so Phi_2 | chi), M = {14},
L2 = {14, 2}, ord = 14; all 84 uniserials p0 = 7, eps = -.
- (D): all 84 return at (7, 1); one family (tau^14 ~ [2], first return d/2 = 7).
- (L2): all 84 return at (7, 1); ALSO a second family tau^2 ~ [2] / tau ~ [1] on the Phi_2 eigenspace,
  which no uniserial can reach (all p0 = 7). L2 predicts two families, D and O one; uniserials cannot see it.
- (O): 7 < 14, all 84 return at (7, 1).
So uniserials do not separate the readings at N_15(7) (control). If chi is not Phi_14^a Phi_2^b I say so.

## Separating cases sought (uniserial level, K0 only)
(S1) D vs O: a uniserial with p0 < ord, p0 not dividing any d in M (O: returns at (p0, sign); D, L2: never).
(S2) D vs L2: a uniserial with p0 dividing some d in M but no element of L2 (needs |M| >= 3 or M not in L2).
(S3) L2 vs O inherits from S1/S2. Non-CI / no Fuchsian model is fine: (D) was stated on the three
non-radical n = 10-11 algebras with d = M.
Guess (not a prediction of any reading): S1 cases exist among general Kupisch series at n <= 12, mostly
because ord = inf (a non-cyclotomic or repeated factor) while a uniserial sits in a cyclotomic part touching
two incomparable indices; S2 cases are rarer. Radical powers N_n(r), n <= 17: no guess.
If a separating case with n <= 12 is found, I will run maverick_tau.py (nu on uniserials) on it at
m = a multiple of the relevant p0 and report which reading the return set matches; the predictions per
reading will be printed by the scan script before that run.

## Addendum (written after the K0 scan n <= 12 and after reading rounds/134/scholar_uniserial.out, BEFORE any nu run this round)
The scan's first S1 cases are the 15 n = 11 LNAs with chi = Phi_2^3 Phi_6 Phi_14 (M = L2 = {6, 14}, ord = 42),
e.g. 334504030: 11 uniserials have p0 = 7 (eps -), 26 have p0 = 21 (eps -); 21 divides neither 6 nor 14.
Already in the record (r134 scholar, m = 21, one prime): exactly 11 uniserials return at k = 21 with
nu-shift 24 (tau^21 ~ [3]); I find they are exactly the 11 with p0 = 7 (retrodiction, seen before this addendum).
Predictions for `maverick_tau.py 334504030 42` (nu-shift s = p + r):
- D (= L2 here): the 11 p0 = 7 uniserials first return at k = 7, s = 8; returns at 14, 21, 28, 35, 42 with
  s = 16, 24, 32, 40, 48; the 26 p0 = 21 uniserials never return (none at 21 or 42).
- O (strict, first return by sign): the 26 also return, first at k = 21 with s = 22 (r = 1).
  O weak (returns at some multiple of p0): the 26 return at k = 42 at the latest, s = 42 + even.
- A miss for D: any p0 = 21 uniserial returning, or a p0 = 7 one first returning at k != 7 or with r != 1.

## Addendum 2 (after the 334504030 m = 42 run, which met D exactly; BEFORE these runs)
Representatives of the other S1 groups (tables: maverick_one_*.out). Same rule for each reading:
D/L2: p0 | some d in M returns first at (p0, 1) (all eps here are -); the S1 uniserials never return.
O strict: S1 uniserials return first at (p0, 1); O weak: at some multiple of p0.
- 506005000 (n = 11, same chi as 334504030), m = 42: D: 12 return first at nu (7, 8); 39 (p0 = 21) never.
- 0033440400 (n = 12, chi = Phi_2^2 Phi_10 Phi_18, M = {10, 18}, ord 90), m = 90: D: 1 uniserial first at
  nu (5, 6), 4 at nu (9, 10); 37 (p0 = 45) never; O strict: 37 at nu (45, 46).
- 3345040330 (n = 12, chi = Phi_2^4 Phi_6^2 Phi_10, M = {6, 10}, ord 30), m = 30: D: 1 at nu (5, 6);
  39 (p0 = 15) never; O strict: 39 at nu (15, 16).
- 334504030 at m = 126 (P = 2^31-1) and m = 42 at GF(2): D as before; O weak: the 26 at k = 42, 84 or 126.

## Addendum 3 (S2 cases; BEFORE running)
At n <= 12 every S2 (D vs L2) algebra has Phi_1^2 | chi: chi of a canonical algebra of weight (2,3,5), (2,3,7),
(2,3,8), (2,3,9) (n = 9, 11, 12). There tube objects satisfy tau^p X ~ X (r = 0), outside (A)'s "r != 0".
Run 0334400 (n = 9, chi = Phi_1^2 Phi_2 Phi_3 Phi_5, tame E8~ type), m = 30. Predictions for the 10 periodic
uniserials (7 p0 = 5, [5-6] p0 = 2, [8-8] p0 = 3, all eps +): D: first return (p0, 2), nu-shift p0 + 2;
L2: [5-6] never, others (p0, 2); "tube" guess (mine): (p0, 0), nu-shift = p0, i.e. both D and L2 wrong on r.

## Addendum 4 (n = 13 scan; BEFORE running)
00334504030 (n = 13, chi = Phi_2^3 Phi_6 Phi_8 Phi_10, M = {6, 8, 10}, L2 = {8, 10}, ord 120): uniserial p0 are
only 15 (1, eps -), 40 (18, eps +), 120 (27, eps +). D and L2: no uniserial ever returns.
O strict: 1 returns first at nu (15, 16), 18 at nu (40, 42). Run at m = 40.

## Addendum 5 (radical powers n <= 17; BEFORE running)
- N_17(6) = <6^11, 0^4> (n = 17): chi = Phi_2 Phi_8 Phi_9 Phi_18, M = {8, 18}, L2 = {9, 18}, ord 72. The only
  no-Phi_1 D-vs-L2 separator among N_n(r), n <= 17. 4 uniserials p0 = 4 (eps -): D and O: first return
  tau (4, 1) = nu (4, 5); L2: never. 14 at p0 = 18 (eps +): all: tau (18, 2) = nu (18, 20). 69 at p0 = 72: D, L2,
  O(strict): never. Run m = 8 (and 18 if cheap).
- N_14(7) = <7^7, 0^5> (n = 14): chi = Phi_2^2 Phi_14 Phi_18, M = L2 = {14, 18}, ord 126. 4 at p0 = 7, 11 at
  p0 = 9 (eps -): all readings: tau (p0, 1). 62 at p0 = 63 (eps -): D, L2: never; O strict: nu (63, 64).
  Run m = 63.

## Addendum 6 (n = 13 largest S1 group; BEFORE running)
00334403330 (n = 13, chi = Phi_2^3 Phi_10 Phi_14, M = L2 = {10, 14}, ord 70), m = 35: D: 1 at tau (5, 1),
4 at tau (7, 1); 37 (p0 = 35) never. O strict: the 37 at tau (35, 1) = nu (35, 36).
