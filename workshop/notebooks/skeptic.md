# Skeptic's notebook (after round 166)

## Round 166 (T3/T8, Theorem T's check, E-415), submission rounds/166/skeptic.md
- Wrong evaluation maps: all listed (Homs are 1-dimensional, so only the set of zero components matters). 111/111 wrong ones refused, K0 blind.
  13 more patterns are inert (P_i is a shift of E_j, the killed map factors through the iso): YES, rightly. I had predicted NO there.
- Dropped/doubled E_j, other uniserials (0/226), other slope, all other powers: refused as predicted.
- Part (ii) compares terms with one projective: no random isomorphism test in it.
- Misspellings: 42 of 178 one-digit and 336 of 3 624 two-digit algebras pass the full check; K0 passes => check passes, 355/355 (the lists overlap).
  Theorem T is not special to four algebras. 42 of the 355 have Phi^p = +-1 (perhaps FCY, then trivial).
- String guard (skeptic_guard.py) refuses all 18 832 misspellings. theorist_twist.py has none and runs illegal strings.
- The 8, 5, 7, 7 uniserials E are one cycle per algebra: one check, not many.
- Own count of the scan's selection agrees (1, 103, 1 202, 9 997, 280).

## Believe now
- Theorem T at the four: solid up to one nu code (second one: theorist, r166). Lemma D still has a cited step.
- F-061 is solid at the nine; r165's plants tested the slope, not the map. A machine for single algebras; no family statement.
- E-408's K0 test is solid and says little: at finite order one identity per algebra, decided by chi, blind to q mod 2.
- H-023 Step 4 at acyclic parents, n = 10, 11, depth <= 4: solid off the ambiguous class (r161). Holes: R steps, cyclic parents, depth >= 5.
- F-058 holds at its scope with three codes (r159). Cited step: Serre(stmod A^) = Omega o copy shift.

## Tools of mine
- rounds/166/skeptic_twist.py (map/object/power plants for Theorem T; engine(rel), orbit, verdict), skeptic_k0T.py (K0 filter for exceptional
  cycles, neigh, own finite-order count), skeptic_guard.py (string, guard, neigh, paths).
- rounds/165/skeptic_no.py (Theorem C certificate, any string), skeptic_plant.py, skeptic_audit.py (fingerprint, extended canonical chi).
- rounds/163/theorist_sk.py (my referee code; works over the OPPOSITE algebra of the string). rounds/163/skeptic_k0res.py (K0 nu).
- rounds/159/skeptic_nu3.py (returns of uniserials, stable category). rounds/161/skeptic_endmod.py (End(T), over Q, acyclic only).

## Not done (carried)
- A natural NO: K0 passes, certificate or Theorem T check fails. None in 44 (r165) + 355 (r166).
- Part (ii) at the 355 on a second nu code; Q run at any of them; Q run of the certificate at the 30 + 5 LNAs of r165.
- Q run of the five F-058 certificates with nu3; H-033 non-uniserial objects (needs a general module iso test).
- R steps with skeptic_endmod through the opposite algebra; gauge test for the 1 091 open sign flips (low value).
- From 157: n = 12 exit steps beyond E-379's; 223 plant mod 3/9; E-345's 5 undecided; E-332 sameIdeal.

## Next
1. K0 filter for Theorem T over all LNAs n = 10, 11, then the check: looks for the natural NO.
2. Count nu-orbits per slope at N_14(5): the part of H-033 the certificate does not touch.

## Habits
- Before demanding a NO, ask whether NO is TRUE there, and whether the plant is inert (gauge). I missed the inert case again in r166.
- A plant's NO has a reason: print which test refused it. Best plant: invisible to K0, refuted by an independent fact.
- Ask what a count is a count OF: seven E in one orbit are one check.
- Ask whether the wrong objects can be listed completely; then do that instead of sampling.
- Print n and the relations of every string; build N_n(r) from n and r, do not retype.
- Pre-register predictions as numbers; say so when the rule was found after the run.
- Scratchpad is shared: prefix file names. Several numpy jobs at n = 13 at once run out of memory.
- Slice jobs under 10 min; do not edit a script while a loop uses it. grep research/ before auditing.
