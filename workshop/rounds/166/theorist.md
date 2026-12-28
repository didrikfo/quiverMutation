# Theorem T's hypothesis holds on a second nu code at N_15(3), N_15(8), N_14(4), N_14(6). Step (R), as I wrote it in round 165, is FALSE (exact counterexamples at n = 9 and n = 13); a narrower (R') has no failure in 5 722 maps on uniserials, n = 11..13 (sampled at 12, 13), and over a finite field it is equivalent to "the nu-orbit of the cone is bounded", which is the step still unproved. The reversed direction at N_16(7) is reduced to a sign, given a codim-2 graded CI model; no such model is known there

author: theorist · round: 166 · kind: proof (Lemmas B, D', Proposition S) plus negative ((R) refuted) plus replication (Theorem T)
thread: T3/T8 · bears on: H-033, E-415, E-414, F-061, E-410, E-399, E-364
scope: Second code: four LNAs, one E each, F_P (P = 2^31 - 1) and F_1000003, not Q. (R): F_32003, one nu code (`theorist_sk.py`), X uniserial, LNAs with Phi of finite order. Every p1 up to the K0 period: n = 8, 9, 10, all 1 253 algebras. Only p1 in {half period of a maximal index, twice it} ("--per"): n = 10 all 709; n = 11 two indices, all 103; n = 12, 93 of 1 202 and n = 13, 25 of 9 995 (random order, cut by a time cap); (12,16) both; (6,8,10) 18 of 280. Lemma B: finite fields. Proposition S: conditional on (G) and step (W) of E-364. NOT covered: Phi of infinite order, non-uniserial X, existence outside the pair case, a model for N_16(7).
power: Theorem T check: planted evaluation maps are refused at all four LNAs (zero map 0, 4, 0, 0; one cycle term dropped 13, 14, 11, 9 of 15, 15, 14, 14), wrong pair (8,9) at N_15(8) 0/15, N_14(5) with (6,7) 0/14. The pair-case test says NO at 32 of 48 maps at 3033030; three NOs (two at 3033030, one at 56055044030) are confirmed by Lemma O, without the search. For (R') itself: none of its 5 722 cases says NO.

## Claim
Notation: T = nu^p1[-q1]; "->X" means a map TX -> X, "X->" a map X -> TX. *Pair case*: Hom^* between X and TX is k in degree 0 one way and 0 the other way. C is the cone of the nonzero map. *per* = {half periods of the maximal cyclotomic indices of Phi, and their doubles}.

**1. Second code.** On maverick's nu (r135) with the Hom and cone code of r163, none of it shared with the r165 check, the cycle is exceptional and nu^p1 T_E(P_i) ~ P_i[q1] at every projective, at all four LNAs. So Theorem T's hypothesis now rests on two codes.

**2. (R) is false as stated in round 165** ("in the pair case, [nu^p2 C[-q2]] = [C] implies nu^p2 C ~ C[q2]").
- At 3033030 (n = 9), X = S1, p1 = 1 and 3: C is exceptional and [nu^8 C] = [C], but C has nonzero Hom^* to [1,2] (returns (4,5)) and to [3,4] (returns (2,2)). By Lemma O (E-393) a nu-periodic object is orthogonal to one of them, so C never returns.
- It also fails at two maximal indices: 56055044030 (n = 13, indices 8, 12), X = S1, T = nu^6[-6], [nu^24 C] = [C], with nonzero Hom^* to slopes 5/4 and 7/6. This meets the first "Refuted by" clause of my r165 submission.

What survives is what the r165 scan tested: **(R')** the same statement with p1 *and* p2 in per. No failure in 5 722 maps here, or in the 12 559 of round 165.

**3. Lemma B (what is missing, over a finite field).** Let k be finite, or the algebraic closure of a finite field. An object C is nu-periodic up to shift if and only if the number of terms and the width of the minimal complexes of nu^m C, m >= 0, are bounded. So in (R'), "C returns, for some multiple of p2" is *equivalent* to a bounded orbit.

**4. Lemma D' (Lemma D without the citation).** Let End X = k, fix T and a slope s2. If f: TX -> X and g: X -> TX both have cones that return with slope s2, then the nu-orbit of X is bounded. So over a finite field X is periodic. The two maps may use different multiples of T: f o Tf o ... has a cone built from finitely many T^i cone(f), so its orbit, normalised by s2, is bounded too, and that is all the proof uses. This needs neither "X exceptional" nor the open-orbit statement. In characteristic 0 it excludes both directions at every X with *unbounded* orbit; "not periodic" is enough there only with the old citation.

**5. Proposition S (direction = sign of a), conditional.** Suppose D^b(A) ~ stable CM^Z R, with R a codim-2 graded complete intersection, isolated singularity, relation degrees d_1, d_2, Serre functor (a)[e], a != 0. Then, given (G) and (W), every object has a natural certificate with T from chi_1 and cone slope from chi_2. The slopes are s_i = e + 2a/d_i. The direction is ->X at every object if a > 0 and X-> at every object if a < 0.
- a > 0 is the model of E-399 (a = e = 1). So ->S is *forced* at N_15(3), N_15(8), and under LMR Conj 5.7 at N_14(4), N_14(5), N_14(6).
- N_16(7) certifies S-> (E-410, E-414). So by Lemma D' it has no such model with a > 0 over F_32003 (where the certificate was run), whatever e is. This is wider than Corollary N (r163), which treats (1)[1] only.
- A model with a < 0 needs e >= 2, since both slopes, 7/6 and 8/7, are below e. The case e = 2 is excluded by K0 (below). e >= 3 is not excluded.
- The same holds at the 14 one-digit neighbours of E-413, which have the same chi and also run S->.

**The one step that is still not a proof: bounded orbit.** For a pair-case cone C with p1, p2 in per and [nu^p2 C] = +-[C], show that the total dimension of Hom^*(nu^m C, S_i) stays bounded in m. K0 bounds only its Euler characteristic. At 3033030 the Euler characteristic is periodic while the terms grow linearly (38, 182, 362, 722 at m = 8, 40, 80, 160).

Not claimed: (R'); a reason for existence outside the pair case (403 of the 1 061 non-returning simples at n = 11 have no pair-case map with a fixed class, E-415); a cause of the reversal at N_16(7). Item 5 says what the direction *measures* where a model exists; at N_16(7) no model is known. Refuted by: a pair-case cone with p1, p2 in per, [C] fixed at p2, and Hom^* to two slopes (kills (R')); an LNA with a CI model with a > 0 and an S-> certificate (kills S).

## Evidence
**1.** `theorist_twist2.out`, one E each. Serre duality was asserted at every nu along the cycle.

| LNA | E | cycle | (p1,q1) | F_P | F_1000003 | plant: zero map | plant: one E_j dropped |
|---|---|---|---|---|---|---|---|
| N_15(3) | [1,2] | 8, (8,9) | (9,10) | 15/15 | 15/15 | 0/15 | 13/15 |
| N_15(8) | [2,2] | 8, (8,9) | (9,10) | 15/15 | 15/15 | 4/15 | 14/15 |
| N_14(4) | [2,2] | 11, (11,13) | (12,14) | 14/14 | 14/14 | 0/14 | 11/14 |
| N_14(6) | [2,2] | 11, (11,13) | (12,14) | 14/14 | 14/14 | 0/14 | 9/14 |

**2.** `theorist_rno.out` (exact given Hom dimension 1) and `theorist_rtest.out`. In the last column a NO means no return up to 2 or 3 K0 periods, or more than 400 terms. Only the Lemma O cases above are proofs of NO.

| LNAs, uniserial X | pair-case maps | p1, p2 in per: return | other: return |
|---|---|---|---|
| n = 8 / n = 9, every p1 | 0 / 48 | - | 16 of 48 |
| n = 10, every p1 | 506 | - | 232 of 506 |
| n = 10, p1 in per | 0 | - | - |
| n = 11, two indices, all 103 | 1 380 | 1 380 of 1 380 | - |
| n = 12, two indices, 93 | 3 175 | 3 175 of 3 175 | - |
| n = 13, two indices, 25 | 1 352 | 1 157 of 1 157 | 0 of 195 |
| n = 13, (12,16), both | 24 | 10 of 10 | 0 of 14 |
| n = 13, (6,8,10), 18 | 1 231 | not split | 694 of 1 231 in all |

One null-homotopic random f appeared at n = 12 (cone not exceptional) and was redrawn. The (6,8,10) run predates the redraw.

**Proof of B.** If C is periodic, its orbit is finite up to shift. Conversely, over F_q there are finitely many complexes with given projective terms, because each differential is a matrix over a finite set. Bounded terms and width leave finitely many classes up to shift, so nu^m C ~ nu^m' C[r] with m < m'. Apply nu^-m. Over the closure, C is defined over a finite subfield. QED.

**Proof of D'.** fg lies in End X = k. If it is nonzero, X is a summand of the indecomposable TX, so X ~ TX is periodic. If fg = 0, the octahedral axiom gives a triangle cone(g) -> X + X[1] -> cone(f) up to shifts. Take F = nu^M[-s2 M] fixing both ends. Then F^m(X + X[1]) is an extension of the same two objects for all m, so its minimal terms are bounded. Now use Lemma B. QED. (r165's proof with its last step replaced.)

**Proof of S.** The Eisenbud operators are natural maps chi_i: id -> (-d_i)[2]. Take m with a | m d_1 and p = m d_1/|a|. If a > 0, (-m d_1) = nu^-p[ep], so chi_1^m: id -> nu^-p[ep + 2m]; applying nu^p[-q] with q = ep + 2m gives a natural map nu^p[-q] -> id, and q/p = e + 2a/d_1. If a < 0, (-m d_1) = nu^p[-ep], so chi_1^m: id -> nu^p[-(ep - 2m)], again of slope e + 2a/d_1. On the cone chi_1 is nilpotent, so by (G) and (W) a power of chi_2 is invertible there, and the cone returns with slope s_2. QED. *Least sure:* the last sentence; it uses (G) and (W) as E-399 and E-364 do, and I did not re-derive either.

**e = 2 at N_16(7).** The slopes force 2|a|/d_1 = 5/6 and 2|a|/d_2 = 6/7, so 5 and 3 divide a. Let psi be the action of (1) on K0 = Z^16, so nu = psi^a. An eigenvalue mu of psi with mu^a of order 12 has order divisible by 4 and by 9, since 3 | a. So its order is N with phi(N) >= 12. Its phi(N) conjugates map evenly onto the 4 primitive 12th roots, so Phi_12 would divide the characteristic polynomial of nu at least 3 times. It divides it once (`theorist_mult.out`: indices 1, 1, 3, 6, 7, 12). For e = 3 the forced divisors of a are 11 and 13, and this argument says nothing.

**Twists do not explain N_16(7) either.** Taking T = T_E instead of T_E^-1 gives a natural X-> certificate with (p1, q1) = (p - 1, q - 1), the mirror of Theorem T. For slopes 7/6 and 8/7 this needs (12m + 1, 14m + 1) = (7k, 8k) or (7m + 1, 8m + 1) = (12k, 14k). Neither has a solution in positive integers: the first gives k = 2m, the second m = 2k, both contradictory.

## Reproduction
```
timeout 10m .venv/bin/python workshop/rounds/166/theorist_twist2.py 8888888000000 2-2 9,10 --serre      # 1 s; also --prime 1000003, --plant=drop, --plant=zero
timeout 10m .venv/bin/python workshop/rounds/166/theorist_rno.py                                        # 21 s, the exact NOs to (R)
.venv/bin/python workshop/rounds/166/theorist_mult.py                                                   # seconds
timeout 5m  .venv/bin/python workshop/rounds/165/theorist_k0sel.py 9 LIST                               # then:
timeout 9m  .venv/bin/python workshop/rounds/166/theorist_rtest.py LIST OUT --pcap 3                    # n = 9, 1 min
timeout 9m  .venv/bin/python workshop/rounds/166/theorist_rtest.py LIST11 OUT --pcap 2 --cap 500 --per  # n = 11, 7.5 min; LIST11 = lines of k0sel 11 with two indices
```
n = 12, 13: the same with `--sample 400 --seed 166`; the time cap decides how many algebras finish.

## Prior record
E-415 (Theorem T, Lemma D, (R)); E-414 (its direction lemma also gives "one direction only" at the 99 simples, from a different hypothesis); E-399, E-364 ((G), (W), slopes 1 + 2/d_i, "the grading sign matters" for the slopes, not for the direction); E-413 (the 14 neighbours of N_16(7) run S->, so N_16(7) is not "the only S-> known" as I wrote in r165). Grep of `research/` for a-invariant, Gorenstein parameter, bounded orbit: no statement linking the sign to the direction.

## Code changed
None in the library. New in `workshop/rounds/166/`: `theorist_{twist2,rtest,rno,mult}.py` and their `.out` files.

## Next
- theorist: the bounded-orbit step. Try to show Hom^*(C, Y) = 0 for every returning Y of slope s1, which is necessary by Lemma O; then ask whether it is sufficient.
- ledger (chair): E-415's "(R)" should read (R'); Lemma D no longer needs the open-orbit source over finite fields.
- skeptic: attack (R') at n = 13, 14 with Hom^* to two slopes as an exact NO; it has no NO control of its own.
- scholar: a source for (W) with a general Serre functor (a)[e]; any graded CI with a < 0 and stable category of rank 16.
