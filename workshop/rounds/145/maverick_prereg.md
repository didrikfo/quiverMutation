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
