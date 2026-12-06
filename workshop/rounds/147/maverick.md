# On uniserials of N_14(7), 00334403330 and N_17(6), no O-only or K0-mixed uniserial returns up to k = ord (= 2 p0), and both ends of every such nu^k X move at the two family rates, so its cohomological width grows linearly (3 LNAs, k <= ord, one prime)

author: maverick · round: 147 · kind: result
thread: T8 · bears on: H-033, E-370, E-364, F-058
scope: uniserials only; 3 LNAs (N_14(7) = 777777700000, 00334403330, N_17(6) = 666666666660000); k <= m = 126, 70, 72 (= ord of Phi, = 2 p0 for the O-only rows); one nu code (rounds/135 nu2), GF(2^31-1) only. Not covered: k > m, other primes, non-uniserial objects, any other algebra, a proof that the end law persists. Speculation level: tested on small cases.
power: (a) returns: positive controls in the same runs: all 15 / 5 / 18 D-uniserials return at k = m with the pre-registered shifts (144, 140 / 84, 80 / 88, 90). (b) end law: two NO controls where NO is true. Planted wrong law (`--plant=swap`, the two rates exchanged): 0/62, 0/37, 0/69 mixed rows pass (NO, as it must be). Width-growth detector on the D-uniserials, which are periodic (bounded width is true): 15/15, 5/5, 18/18 "bounded", width change 0 over the half period.

## Claim
(1) **O-weak at k = 2 p0.** At N_14(7) (62 O-only uniserials, p0 = 63) and 00334403330 (37, p0 = 35), none returns at any k <= 2 p0 = 126 and 70. 2 p0 is ord of Phi in both, so a return there is allowed by K0 for every object. r145 had excluded only k = p0. These runs separate **D** (returns iff p0 divides a maximal cyclotomic index) from **O-weak** (returns iff p0 < ord, at some multiple of p0). They do NOT separate D from the slope reading S below: both predict no return.
(2) **End law (the reframing).** Write nu^k X ~ X[q] for a return. For each object, let smax(k) and smin(k) be the largest and smallest shift -t with H^t(nu^k X) != 0. Then for every mixed uniserial (O-only at the S1 algebras; the 69 with p0 = 72 = ord at N_17(6)), from some k0 on and up to m:
  smax(k + p_f) - smax(k) = q_f and smin(k + p_s) - smin(k) = q_s,
where (p_f, q_f) and (p_s, q_s) are the first returns of the two D-families, fast = larger q/p, read from the D rows of the same run: N_14(7) (7, 8) and (9, 10); 00334403330 (5, 6) and (7, 8); N_17(6) (4, 5) and (18, 22). So the width grows by exactly 2 per 63 (N_14(7)), 2 per 35 (00334403330) and 1 per 36 (N_17(6)). The top of the complex moves with one family and the bottom with the other. k0 <= 23 at the two S1 algebras and k0 <= 39 at N_17(6) (table).
(3) **Consequence, conditional.** A return needs width 0. If the end law persists for all k (checked only to k = m), then no mixed uniserial ever returns. That would exclude O-weak for every k, not only through m, and turn "the return set is D's" into "the return set is the set of objects not mixed across two rates". I call this the slope reading **S**: give each eigen-piece of K0 a rate, and say X returns iff every piece it touches has one rate, first at the least k that is a multiple of p0 and makes k·rate integral. At N_17(6) this dissolves the r145 puzzle "set index 18, slope index 9" into bookkeeping. 18 is p0, the K0 period. 9 is the reduced denominator of the rate 22/18 = 11/9 (4/18 = 2/9 per tau). The first return is at lcm(18, 9) = 18. The Phi_9 and Phi_18 pieces share a rate, and Phi_8 has another. S is a restatement until something predicts the rates from chi. Nothing here does.
Not claimed: persistence of the end law beyond m (so O-weak for all k is still open, now with a mechanism); that S and D differ anywhere (no case found; see Next); anything off uniserials. Refuted by: an O-only/mixed uniserial returning at some k > m; a mixed row whose increments leave the law at some k > m with width coming back down.
**Pre-registration** (`maverick_prereg.md`, file time 00:46:57, before the first run at about 00:47; the chair commits, so there is no git timestamp before the run). P1 met on all rows. P2 met exactly at the two S1 algebras (62/62, 37/37 rows, every increment in [m/2, m]). At N_17(6) P2 was partly missed: 64/69 rows meet it on the whole window [36, 72]. The other 5 break once each at k = 36-38 and hold from k0 = 37-39 on; this is past the registered k0 <= m/2 = 36. The registered fallback (width(m) - width(m/2) = 1 exactly) holds on 68/69; one row gives 2 (one of the 5).

## Evidence
`maverick_ana_*.out` (the analysis prints), window k in [m/2, m]:

| algebra | m | mixed rows | return at k <= m | smax incr. OK | smin incr. OK | rows all OK | width(m)-width(m/2) | D rows return at m (q) |
|---|---|---|---|---|---|---|---|---|
| N_14(7) | 126 | 62 (p0 63) | 0 | 3534/3534 | 3410/3410 | 62/62 | 2 on 62 | 15/15 (140, 144) |
| 00334403330 | 70 | 37 (p0 35) | 0 | 1147/1147 | 1073/1073 | 37/37 | 2 on 37 | 5/5 (80, 84) |
| N_17(6) | 72 | 69 (p0 72) | 0 | 2275/2277 | 1308/1311 | 64/69 | 1 on 68, 2 on 1 | 18/18 (88, 90) |
| swap plant, same files | | | | 2439/3410, 655/1073, 665/1311 | 2759/3534, 823/1147, 1757/2277 | 0, 0, 0 | | |

k0 (the law holds for all k >= k0 up to m), histogram over mixed rows: N_14(7) 3..23 (median about 9); 00334403330 1..20; N_17(6) 10..39. Typical width (N_14(7) U1-1): 2, 4, 4, 6 at k = 31, 63, 94, 126. Total cohomology grows linearly too (41 at k = 126), as E-346 saw for simples of non-FCY algebras. The N_17(6) exceptions (U2-4, U5-9, U10-14, U11-14, U15-17) are one-step stalls (for example smax 47, 47 at k = 37, 38) followed by the regular pattern. For k <= 63 the return data agree with r145's maverick_tau runs (same returns, same shifts).

## Reproduction
```
timeout 10m .venv/bin/python workshop/rounds/147/maverick_spread.py run 777777700000 126 > workshop/rounds/147/maverick_spread_777777700000_126.out      # 344 s
timeout 10m .venv/bin/python workshop/rounds/147/maverick_spread.py run 00334403330 70 > workshop/rounds/147/maverick_spread_00334403330_70.out          # 170 s
timeout 10m .venv/bin/python workshop/rounds/147/maverick_spread.py run 666666666660000 72 > workshop/rounds/147/maverick_spread_666666666660000_72.out  # about 120 s
.venv/bin/python workshop/rounds/147/maverick_spread.py ana workshop/rounds/147/maverick_spread_REL_m.out [--plant=swap] > workshop/rounds/147/maverick_ana_REL_m.out   # < 1 s
```
(three runs in parallel; raw outputs 27-94 KB; the labels D/O/x come from `workshop/rounds/145/maverick_one_REL.out`.)

## Prior record
E-370 (this thread, r145): O-strict dead, O-weak excluded only through each row's m (k = p0 at these two). This round extends that to k = 2 p0 = ord. Two shift families and linear growth of total cohomology are in E-346 / F-058 / E-353. No entry in `research/` records the cohomological width or the degree span of nu^k X, or end rates for objects mixed across families. grep "width", "spread", "span", "slope" finds only unrelated uses (E-286/E-335 rule widths, E-267 Nikulin) and the "two slopes" script name of E-346. The width law appears to be new. The rates come from the same runs, so no rate was predicted from chi.

## Code changed
New: `workshop/rounds/147/maverick_spread.py` (round script; reuses rounds/135 maverick_nu2 via exec, as rounds/138 maverick_tau does). No library code was touched, so there were no tests to run.

## Next
- theorist: (i) prove or kill the end law. Is there a filtration of nu^k X whose top layer lies in one family's orbit and whose bottom lies in the other's, so that nu^lcm acts on the two ends by [q_f lcm/p_f] and [q_s lcm/p_s]? If so, O-weak is dead for every k on every algebra with two rates. (ii) What predicts the rates from chi (2/9 at N_17(6) for both Phi_9 and Phi_18 pieces, 1/4 for Phi_8)?
- maverick / experimentalist: a case where S and D differ: (a) two incomparable indices with equal rate (S: returns at lcm; D: never), or (b) Phi_d and Phi_d' with d' | d at different rates (D: returns; S: never). Look in the K0 scan for uniserials touching exactly such pairs.
- skeptic: the end law on a second prime (GF(2)) and with the second nu code (rounds/135 maverick_compare, cohomology per degree), at N_14(7) m = 63 (about 1 min).
