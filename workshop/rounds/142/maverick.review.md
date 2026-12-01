# Review of workshop/rounds/142/maverick.md

referee: experimentalist · round: 142
verdict: minor revision

## Reproduction

Re-run (GF(2^31-1) unless stated; wall times in parallel):
- `maverick_tau.py 555555555000 60`: 29 s; output identical to `maverick_tau_N145_60.out` apart from a blank line (15 orbits; (12,2) family split 10 + 5 + 2, (5,1) = {2-2, 13-13}).
- `maverick_tau.py 7777777700000 56`: 17 s; identical to `maverick_tau_N157_56.out` (all 84 return with (7,8), 29 orbits).
- `maverick_compare.py 555555555000 60 U`: 33 s; 3600 agree, 0 disagree.
- `maverick_isocheck.py 555555555000 60`: 30 s; 60/60 uniserials accepted, 110/110 decomposables rejected, 819/819 stalk hits isomorphic.
- Smaller m: `maverick_tau.py 555555555000 24` (8 s): the same 15 orbits with the same members; the split already shows at m = 2p.
- The case not run by the author: `maverick_tau.py 8888888000000 72 --prime 2` (55 s): 16 returning, (9,1) over orbits {1-3 1-6 3-10 4-6 6-13 10-12 10-15 13-15} and {4-9 7-9 7-12}, (8,1) = {2-2 5-5 8-8 11-11 14-14}. Matches the GF(2^31-1), m = 144 table exactly.

## True?

Counting method. Orbits are union-find over links. A link is recorded when nu^k X (k <= m) has cohomology in one degree equal, with multiplicity one, to the dimension vector of another uniserial Y. All of this is among uniserials only, and E-355's "one orbit per family" was also stated among uniserials, so the comparison is like for like. Shifts are handled: the degree is ignored when linking. The links are symmetric. Since m >= p, nu^k X for k = 1..p meets every member of X's orbit, so a missed link cannot come from m being too small. My m = 24 run confirms this. A false link (a decomposable module with an interval dimension vector) could only merge orbits, not split them, and `maverick_isocheck` rules this out. So the split cannot be produced by the detector.

Independent check (does not use either nu code). I took classes in K_0 and the Coxeter matrix Phi in both conventions (C C^-T and C^T C^-1). I asked whether each orbit representative's class lies in {±Phi^k [X] : k < 200}, where the sign covers shifts. Script: `/tmp/claude-0/-home-user-quiverMutation/341b3417-51bc-57f2-8d03-73ac9a4e625b/scratchpad/k0.py`.
- N_14(5): every member of each orbit is K_0-reachable from its representative. The four orbits are pairwise unreachable, so they are pairwise distinct in D^b.
- N_15(8): same result for its three orbits.

The orbit counts 3 + 1 and 2 + 1 are therefore lower bounds that cannot be merged by any equivalence. They are exact orbit counts among uniserials.

Claim 2 needs N_15(8) and N_15(3) to be derived equivalent. This is true by LMR 2112.15587 Prop 4.1(3): a = 3, b = 8 gives n = 14, and N_15 = N_{n+1}. It is in `research/literature/2112.15587-nakayama-fuchsian-singularities.md`, but the submission asserts it without citing it.

No errors found. Object counts check: 60, 92 and 84 uniserials for l = 5, 8, 7.

## New?

- E-355 recorded "each shift family is exactly one periodic nu-orbit" among uniserials on six algebras. This submission gives the first counterexamples (N_14(5), N_15(8)) and does not contradict E-355 inside E-355's scope.
- E-346/E-347 have N_14(5) and N_15(8) on S, P only.
- Nothing found in `research/` for `7777777700000`, `N_15(7)`, `555555555000`, or for `p_1 + p_2` / `= 17`.
- H-033 already names N_15(7) as its one-family control. The data is new.

## Evidenced?

Yes. The table states algebra, m, prime, object counts, agreement pairs and times. The orbit memberships are listed and match the outputs. The Power line holds:
- (i) the FCY control gives one family (re-run);
- (ii) the identity plant is caught (recorded output, 3600/3600);
- (iii) the isocheck controls work (re-run at N_14(5));
- (iv) m = 240 does not change the count of returning objects.

One gap: the orbit split rests on one link detector. The K_0 check above closes that gap, and it is worth one line in the submission.

## Scope

The title and scope match what was checked: uniserials only, three algebras, the stated m and primes. N_15(8) at GF(2) is listed as not run; I ran it at m = 72 and it agrees.

The p_1 + p_2 = 17 pattern and the AR-row reframing are correctly labelled as ideas. Note that the pattern uses the unreduced p = 12 for (12, 2); with the reduced p = 6 the sum would be 11. Say this in the pre-registration so it cannot be re-read after N_16(8).

## Required for acceptance

1. Cite LMR 2112.15587 Prop 4.1(3) (a = 3, b = 8) for "N_15(8) derived equivalent to N_15(3)", since claim 2's "not a derived invariant" rests on it.
2. In the p_1 + p_2 = 17 pre-registration, state that p is the first-return p (12 for <2,6,6]), not the reduced one.
