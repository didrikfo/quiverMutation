# On uniserials, (D)'s return set ("p0 divides a maximal cyclotomic index") survives every separating case found (7 LNAs against "p0 < ord Phi", N_17(6) against "two largest indices"), but (D)'s r-rule fails at N_17(6): 14 uniserials first return at tau^18 ~ [4] (K0 scan n <= 13 all LNAs, N_n(r) n <= 17; nu on uniserials only)

author: maverick · round: 145 · kind: result · thread: T8 · bears on: H-033, E-364 (D), E-363, E-362, H-025
scope: K0 scan: every LNA with n <= 13 (C_12 = 208012 at n = 13), radical powers N_n(r) for n = 10..17; nu (rounds/138 maverick_tau.py) on all uniserials of 9 algebras plus the N_16(8) control, at GF(2^31-1), GF(2) also at 334504030 (m 42) and N_17(6) (m 36); m listed per row (m >= p0 of every O-predicted return; 3 ord at 334504030); second nu code (rounds/135 maverick_compare.py) on 14 objects. NOT covered: non-uniserial objects; exhaustive n = 14-17; any codim-2 CI Fuchsian algebra (none separates the readings: all recorded CI cases have S1 = S2 = 0); returns beyond m; char 0. Speculation level: tested on small cases.
power: N_16(8) (theorem E-364: no object with [X] != 0 returns): 0 of 100 uniserials return to m = 24, so the detector says NO where NO is true; in the same runs it says YES on all 49 + 18 uniserials (D) predicts (so the 259 non-returns are not a dead detector); planted identity nu: comparator 108/108 disagreements at N_17(6) (truth: 108/108 agree). The K0 scan says "no separator" on all 8 recorded two-family/FCY algebras (as E-363/E-364 report) and fires on N_17(6).

## Pre-registration
Written to `workshop/rounds/145/maverick_prereg.md` before any computation, then six addenda, each before the run it predicts (one exception, stated there: the m = 21 part of 334504030 was in rounds/134/scholar_uniserial.out, which I read after the scan and before the addendum). N_15(7) prediction (fixed before computing): chi = Phi_2^a Phi_14^b, all 84 uniserials p0 = 7, eps = -; D, L2, O all say (7, 1) for every uniserial (so it is a control, not a test); L2 alone predicts a second family tau ~ [1] on the Phi_2 eigenspace, which no uniserial can reach. Met: chi = Phi_2^3 Phi_14^2, 84/84 at (7, -), as E-362 recorded.

## Claim
Readings (p0 = +- K0 period of a uniserial, I = cyclotomic indices of chi, M = maximal ones under divisibility, L2 = two largest, ord = true order of Phi): **D**: returns iff p0 | some d in M, first at (p0, 1) if eps = -, (p0, 2) if +; **L2**: same with L2 for M; **O**: returns iff p0 < ord, same first-return rule.
1. **D vs O (S1: p0 < ord, p0 divides no maximal index).** They exist: no case at n <= 10; at n = 11 the 15 LNAs with chi = Phi_2^3 Phi_6 Phi_14 (the n = 11 "15-group" of E-232/E-245, rep. 334504030); at n = 12, 534 (2 chi); n = 13, 2870 (2 chi); among radical powers only N_14(7) (LMR wall member, chi = Phi_2^2 Phi_14 Phi_18). On 7 of them (6 different chi) nu says: **all 49 uniserials D predicts return, at exactly D's first (p, r), and none of the 259 uniserials only O predicts returns** (O's first return k = p0 <= m in each run; 334504030 checked to m = 126 = 3 ord, so "O, but later" is also excluded there through k = 126). So O is false as a uniserial-return rule off the CI case. (Strict O was already in trouble: N_14(3), FCY, has 36 uniserials with p0 = ord = 24, the theorist's r142 power line.)
2. **D vs L2 (S2).** At n <= 13 every S2 algebra has Phi_1^2 | chi (canonical-type chi (2,3,5), (2,3,7), (2,3,8), (2,3,9), ...). The only S2 case without Phi_1 found is **N_17(6)** (chi = Phi_2 Phi_8 Phi_9 Phi_18, M = {8, 18}, L2 = {9, 18}): its 4 uniserials with p0 = 4 return at tau (4, 1), as D says and L2 forbids. So **L2 is false** as a return rule there.
3. **D's r-rule fails at N_17(6).** The 14 uniserials with p0 = 18, eps = + return (D's set is right) but first at **tau^18 X ~ X[4]**, not [2] (nu (18, 22); both primes; both codes agree on 6 objects to k = 18). Slopes are 5/4 and 11/9. N_17(6) is not in LMR's Fuchsian list (Thm 6.3), so (A) (r in {1, 2} for CI types, given W) is not contradicted; E-364's (D), stated for every LNA with d = M, is, in its first-return clause. Also r = 0 occurs: at the tame canonical-type 0334400 (chi = Phi_1^2 Phi_2 Phi_3 Phi_5) all 10 periodic uniserials return at (p0, 0) (tube behaviour), and [5-6] (p0 = 2, divides 2 in M, no element of L2) returns, D's set again right, L2 wrong.
Not claimed: anything about non-uniserial objects or about Fuchsian CI types (no separating case there); that D's set rule is a theorem; that 259 non-returns are non-returns for all m (except 334504030 to 126). Refuted by: a uniserial with p0 dividing no maximal index that returns at some larger m, or one with p0 | d in M that never returns.

## Evidence
K0 scan (`maverick_k0scan.py`; exact p0 by modular powers mod two primes; calibration on the 12 recorded algebras reproduces E-364's table: same K0 sets, M, ord). Counts of algebras with at least one separating uniserial:

| n | LNAs | S1 (D no, O yes) | S1b (D yes, O no: p0 = ord, FCY/Dynkin) | S2 (D != L2) | S2 without Phi_1 |
|---|---|---|---|---|---|
| 5..10 | 6909 | 0 | 834 | 31 | 0 |
| 11 | 16796 | 15 (1 chi) | 1242 | 145 | 0 |
| 12 | 58786 | 534 (2 chi) | 2363 | 1661 | 0 |
| 13 | 208012 | 2870 (2 chi) | 16929 | 1660 | 0 |
| N_n(r), n = 10..17 | 92 | N_14(7) | many | 7 | N_17(6) |

nu runs (D's prediction vs result, `maverick_check.out`; nu-first return (k, q), tau shift q - k):

| algebra | n | chi | m | D returns predicted / seen, first (p, r) | O-only (p0) predicted / seen |
|---|---|---|---|---|---|
| 334504030 | 11 | Phi_2^3 Phi_6 Phi_14 | 42, 126; GF(2) 42 | 11 / 11, (7, 1) | 26 (21) / 0 |
| 506005000 | 11 | same | 42 | 12 / 12, (7, 1) | 39 (21) / 0 |
| 3345040330 | 12 | Phi_2^4 Phi_6^2 Phi_10 | 30 | 1 / 1, (5, 1) | 39 (15) / 0 |
| 0033440400 | 12 | Phi_2^2 Phi_10 Phi_18 | 90 | 5 / 5, (5, 1), (9, 1) | 37 (45) / 0 |
| N_14(7) | 14 | Phi_2^2 Phi_14 Phi_18 | 63 | 15 / 15, (7, 1), (9, 1) | 62 (63) / 0 |
| 00334504030 | 13 | Phi_2^3 Phi_6 Phi_8 Phi_10 | 40 | 0 / 0 | 19 (15, 40) / 0 |
| 00334403330 | 13 | Phi_2^3 Phi_10 Phi_14 | 35 | 5 / 5, (5, 1), (7, 1) | 37 (35) / 0 |
| N_17(6) | 17 | Phi_2 Phi_8 Phi_9 Phi_18 | 36; GF(2) 36 | 18 / 18; 4 at (4, 1) OK, **14 at (18, 4), D said (18, 2)** | 0 (L2 forbids the 4) |
| 0334400 (tame) | 9 | Phi_1^2 Phi_2 Phi_3 Phi_5 | 30 | 10 / 10, all at (p0, **0**) | -- |
| N_16(8) (control) | 16 | irreducible | 24 | 0 / 0 | -- |

Second code (maverick_compare.py, nu_bimod vs nu2, dim H^t per vertex, every k <= m): 334504030 m 42 on U1-2, S2, S3, U3-5 (p0 = 21) and U1-1: 210/210 agree; N_14(7) m 63 on S1 (p0 = 63), S2, U1-3: 189/189; N_17(6) m 18 on S2, S3, U5-7, U2-3 (the (18, 4) family), U1-4, S1: 108/108; with `--plant=id` 0/108. A stalk with an interval dimension vector is that uniserial (nu preserves indecomposability; indecomposable Nakayama modules are determined by it). Orbits: N_17(6)'s (18, 4) family splits 8 + 4 + 2 (R-019 again), (4, 1) is one orbit; 334504030's (7, 1) family 4 + 3 + 2 + 1 + 1.
What the separating cases predicted, beyond the above: S1 everywhere has eps = - and chi = Phi_2^a times two (or three) incomparable indices; O's extra returns would have been (p0, 1) at p0 = lcm/2-type periods 15, 21, 35, 40, 45, 63.

## Reproduction
```
.venv/bin/python workshop/rounds/145/maverick_k0scan.py calib                       # 2 s
timeout 10m .venv/bin/python workshop/rounds/145/maverick_k0scan.py all 12 --group --show 0   # 75 s (n=11: 21 s)
timeout 10m .venv/bin/python workshop/rounds/145/maverick_k0scan.py all 13 --group --show 0   # 350 s
.venv/bin/python workshop/rounds/145/maverick_k0scan.py rad 10 17                   # 20 s
.venv/bin/python workshop/rounds/145/maverick_k0scan.py one REL > workshop/rounds/145/maverick_one_REL.out   # per-uniserial table, 1 s
timeout 10m .venv/bin/python workshop/rounds/138/maverick_tau.py REL m [--prime 2]   # rows above: 2 s (N_17(6) m 8) .. 353 s (0033440400 m 90); 334504030 m 126: 309 s
.venv/bin/python workshop/rounds/145/maverick_check.py                              # D vs runs, < 1 s
timeout 10m .venv/bin/python workshop/rounds/135/maverick_compare.py 666666666660000 18 S2,S3,U5-7,U2-3,U1-4,S1 [--plant=id]   # 1 s
```
Outputs: `workshop/rounds/145/maverick_*.out` (all < 12 KB).

## Prior record
E-364 (D) and its power line ("p0 | d_i not separated from p0 < ord Phi by any recorded case"); E-363 (not separated from "two largest indices"); E-362 (N_15(7) 84/84 at (7, 1), reproduced at K0). rounds/134/scholar_uniserial.out had 334504030's 11 returns at m = 21 (shift 24) without K0 periods; E-245 / E-346 call 334504030 "one shift only, no conclusion": the non-returning 26 are now identified as exactly the p0 = 21 uniserials. N_14(7), N_17(6), 3345040330, 0033440400, 00334504030, 00334403330: no nu run in the record (grep). Nothing in research/ on r = 4 first returns or on (D) failing.

## Code changed
None in the library. New: `workshop/rounds/145/maverick_k0scan.py`, `maverick_check.py`, `maverick_prereg.md`. No tests touched.

## Next
- theorist: D's return-set rule survives 8 out-of-sample algebras; its r-rule does not. Is there a (p, r) rule that gives (4, 1) and (18, 4) at N_17(6) without fitting (slopes 1 + 2/8, 1 + 2/9; 9 is an index of chi but not maximal)? Restate H-033/(D) with r unconstrained outside CI types.
- OVERNIGHT proposal: exhaustive K0 scan n = 14 (742900 LNAs, est. 25 min/core) and 15 in 4 shards by first relation, to look for a no-Phi_1 S2 case below 17 and an S1 case inside a Fuchsian type.
- toolsmith: non-uniserial nu, so the D/O separation (and N_17(6)'s r = 4) can be checked off the uniserials.
- skeptic: rerun N_17(6) at m = 72 at a third prime; 0334400's r = 0 tube returns against LMR's module-type list.
