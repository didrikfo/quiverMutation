# Why the cone maps exist: at N_15(3), N_15(8), N_14(4), N_14(6) (over Q and F_32003) the map is the evaluation triangle of a twist along an exceptional cycle, nu^p1[-q1] = T_E^-1, natural, direction -> S. Elsewhere the direction is unique for a given T and s2 (Lemma D, one cited step unverified); existence is reduced to one unproved step (R) only at simples in the pair case (658 of 1 061 at n = 11) and is unexplained at the others. Scan at n = 10..13 (F_32003): 1 341 of 1 343 LNAs run with two maximal cyclotomic indices certify, all ->S; the other 2, and all 12 run with three, do not for p1, p2 in {K0 period, twice it}

author: theorist · round: 165 · kind: proof (Theorem T, Lemma D, Theorem C') plus scan
thread: T3/T8 · bears on: H-033, F-061, E-410, E-408, E-399, E-370
scope: Proofs: any A of finite global dimension (Theorem T: A a quotient of a line quiver; Lemma D: X exceptional). Machine checks over F_32003, and for Theorem T's hypothesis also over Q; one nu code (the referee's of r163, `rounds/163/theorist_sk.py`). "Certifies" and "does not" mean: with p1, p2 in {K0 period, twice it}, random maps. Scan of LNAs whose Coxeter matrix Phi has finite order: two maximal cyclotomic indices: n = 10 all 1, n = 11 all 103, n = 12 779 of 1 202 (random; 323 of them in full, the rest only up to the first successful p1), n = 13 460 of 9 997 (364 random in full, the other 96 only up to the first success; the full runs were cut by a time cap, 323 and 364 of 400 drawn); three maximal indices: n = 13, 12 of 280; one maximal index: n = 10 all 708, samples of 100-200 at n = 7, 8, 9, 11, 12, 13. NOT covered: Phi noncyclotomic or of infinite order (most LNAs: 150 328 + 13 820 of 208 012 at n = 13); the scan in characteristic 0; non-simple objects.
power: the blind scan says NO where NO is forced: 12 of 12 LNAs with three maximal indices fail; at 10 of them returning nonzero cones of three slopes were seen, so Theorem C part 3 forbids a two-slope certificate. N_16(8): no tower at 0 of 16 simples. Twist test: 0 of 15 for the wrong pair (8,9) at N_15(8), and 0 of 14 at N_14(5) for (6,7), over F_32003 and over Q.

## Response to referee
Two scripts are new: `theorist_cover.py` (coverage, retries) and `theorist_twistp.py` (other fields). Their output is appended to the two `.out` files.

1. **Title and "the one step": done.** The claim was false as stated. (R) is now said to give existence only in the pair case, and the coverage is in a table under "What (R) would give". My counts agree with the referee's at n = 10, n = 11 and the F-061 algebras. My n = 12, 13 counts come from new samples: 2 565 of 3 531 and 2 964 of 4 238 simples.
2. **325: corrected to 324, but the cause is not the one suggested.** 350505000, S5, (6,8) is a false NO: the cone returns (7,8). The three-try change does not cure it. My first re-run, with that change in place, gave 326: the same false NO and a new one, 450504400, S6, (6,7), which returns (8,10). I replayed the random stream. In both cases the f drawn was null-homotopic (cone = T S[1] + S), so repeating the isomorphism test on that cone always fails (0 of 50), while fresh maps return 300 of 300 times. `theorist_scan.py` now draws f a second time. The re-run of n = 11 gives 324, and none of these returns with six more maps each.
   *Which outputs predate what.* All tables of the first submission drew f once. Those of n = 10, n = 11 and one maximal index also predate the three-try change, and so does n = 12, whose false NO prompted it; n = 13 postdates it. n = 10, n = 11, the (12,16) algebras and the 12 three-index ones are now re-run with two draws. The first n = 12, 13 samples are not: their certificates are YES answers, which a bad f cannot produce.
3. **Direction: done.** Title, Lemma D and "Refuted by" now say "for a given T and s2". Uniqueness over all T is listed as observed only.
4. **Both directions at n = 12, 13: done by a new run without `--first`** (seed 1651): 323 + 364 algebras, 7 769 non-returning simples, all certified ->S, none S->. The referee's 94 algebras agree.
5. **Scope remarks: done.** The p1, p2 limits are in the title and scope. Theorem T's hypothesis now also holds over Q in exact fractions, one E per algebra, with both NO controls still NO. So the four algebras are covered over every field of characteristic 0 and every extension of F_32003. The referee's runs add F_65521 and F_1000003 (I repeated the latter at N_15(8)). Other characteristics are not claimed.
6. **Not done:** a second nu code for Theorem T; it needs the r135 code ported to `theorist_twist.py`'s Hom format, which I leave to 166. The open-orbit source in Lemma D is still unverified; it is with the scholar.
7. **One more correction, found on the way.** I had written that 78 + 24 algebras have no common choice of (p1, q1), direction and s2. That was an artefact of `--first`. In the full scans all 323 + 364 have one, including the 16 of the 78 that were run again.

## Claim
T = nu^p1[-q1], "->S" means a map T S -> S, "S->" a map S -> T S.

**Theorem T (existence, naturality and direction, proved from a finite check).** Let A be a line quiver with relations and E_0, ..., E_{p-1} an exceptional p-cycle (each E_j exceptional, nu E_j ~ E_{j+1} up to shift, Hom^*(E_i, E_j) = 0 unless j = i, i+1), with nu^p E_0 = E_0[q]. Let T_E be its twist, T_E(X) = cone(sum_j Hom^*(E_j, X) (x) E_j -> X). If T_E(P_i) ~ nu^{-p1} P_i[q1] for every i, then nu^p1[-q1] ~ T_E^{-1} *as functors*. So for every object X there is a natural triangle T X -> X -> C_X with C_X a sum of shifts of the E_j: a Theorem C certificate at all X, direction ->S. Necessarily (p1, q1) = (p+1, q+1) modulo the period of E.
The hypothesis holds (over Q and over F_32003) at **N_15(3), N_15(8)** with (p,q) = (8,9), (p1,q1) = (9,10), and at **N_14(4), N_14(6)** with (11,13), (12,14). The last two were not in F-061.

**Lemma D (for a given T and s2 the direction is unique).** Let X be exceptional and not nu-periodic, and fix T and s2. Then f: T X -> X and g: X -> T X cannot both have cones of slope s2. Also f != 0 is necessary, so Hom^0(T X, X) = 0 is a proof of NO for ->S with this T. The lemma does not exclude ->S for one T and S-> for another (nu^{2 p1}, or the two slopes exchanged). No such case was seen in the full scans.

**Proposition P (what K0 plus a Hom computation gives).** If Hom^*(T X, X) = k in degree 0 and Hom^*(X, T X) = 0 ("pair case"), the direction is ->S, the map is unique up to scalar and its cone C is exceptional (it is the mutation of the pair). K0 gives [nu^p2 C[-q2]] = [C] when E-408's two-factor test holds. Mirror statement for S->.

**What is not proved.** Existence of a map whose cone returns, outside Theorem T. In the pair case it is reduced to one step. *(R)* In the pair case, [nu^p2 C[-q2]] = [C] implies nu^p2 C ~ C[q2]. (R) does **not** follow from "C exceptional with a fixed class": at 30330230 (n = 10) every simple S is exceptional and [nu^10 S] = [S], and no simple returns for p <= 80. Outside the pair case the same implication is false (item 3 below), and there both the choice of map and the return of its cone are open.

**Theorem C' (towers).** Let X = X_0, X_1, ..., X_m, each X_{i+1} the cone of a map between X_i and nu^{p_i} X_i[-q_i] (either direction, may vary), and X_m nu-periodic. Then with s_max, s_min the extremes of all slopes used, lo(nu^k X) >= -s_max k - c and hi(nu^k X) <= -s_min k + c for k >= 0. So Lemma U's bounded offset needs neither exactly two slopes nor the same (p1, q1) or direction at all simples.

Not claimed: a reason for existence outside the pair case and Theorem T; one direction for all T; a reason for the reversed direction at N_16(7); (R); anything at LNAs not run. Refuted by: a pair-case cone with fixed class that does not return at an LNA with two maximal indices; for one T and one s2, both directions at one exceptional non-periodic simple (this refutes Lemma D). Both directions for two different T would refute only the observation.

## Evidence
**Proof of T.** T_E is an autoequivalence (Broomhead-Pauksztello-Ploog, arXiv:1312.5203, theorem `thm:twist`, source read; I count it as Thm 3.5). F = nu^p1[-q1] T_E is given by a complex of bimodules M and fixes every P_i up to isomorphism. So M ~ A as a one-sided module, and as a bimodule M is A twisted by an algebra automorphism sigma, which can be taken to fix the e_i. On a line quiver sigma only rescales arrows, hence is inner, and F ~ id. Put Y = T X in sum_j Hom^*(E_j, Y) (x) E_j -> Y -> T_E Y ~ X: the map T X -> X is natural and its cone is a sum of shifts of the E_j. For the numbers: Hom^*(E_j, E_0) lives at j = 0 and j = p-1 only, which gives T_E E_0 = nu^{-1} E_0[1]. With T = T_E^{-1}: nu^{p1-1} E_0 = E_0[q1-1]. QED.

**Proof of D.** Put X' = T X. Since End X = k, fg is 0 or invertible. If invertible, X is a summand of the indecomposable X', so X ~ T X is periodic. If fg = 0, the octahedral axiom gives a triangle cone(g) -> X + X[1] -> cone(f). Both ends have slope s2, so with F = nu^P[-s2 P], P a common period, every F^m(X + X[1]) is an extension of the same two objects. So the minimal projective terms of F^m X take finitely many values. A complex X with Hom(X, X[1]) = 0 has an open orbit among the complexes with given projective terms, and there are finitely many components, so finitely many such X occur up to isomorphism (over the algebraic closure, then descend). Hence F^m X ~ F^m' X for some m != m', and X is periodic. If f = 0 the cone is X + T X[1] and X is periodic by Krull-Schmidt. QED. *Quoted from memory, UNVERIFIED:* the open-orbit statement (Jensen-Su-Zimmermann; Huisgen-Zimmermann-Saorin).

**Proof of P.** (X, T X) or its reverse is an exceptional pair with one-dimensional Hom, and C is a mutation of it up to shift. QED.

**Proof of C'.** Downward induction on i; X_m is clear. nu^k X_i, k = p_i j + r, is an iterated extension of nu^r X_i[q_i j] and, for a < j, of nu^{r + p_i a} X_{i+1}[q_i (j - a)] up to a shift by at most 1. By induction the latter has lo >= -s_max (r + p_i a) - q_i (j - a) - c - 1 >= -s_max k - c', since q_i <= s_max p_i. The bound for hi is the same with s_min. QED.

**What each recorded NO is.** At N_15(8) with f of type (8,9) and at N_17(6) with (4,5) (E-410, "other order", 5/15 and 8/17) Hom^*(T S, S) = Hom^*(S, T S) = 0 at every non-periodic simple. So those NOs are Hom vanishing, not bad luck. The counts "other direction 4, 5, 6, 8" in E-410's table are the periodic simples, as Lemma D predicts.

**What (R) would give.** Non-returning simples with at least one pair-case map with a fixed class, over all T and directions scanned (full scans):

| sample | simples covered | algebras covered at every simple |
|---|---|---|
| n = 10, all | 0 of 10 | 0 of 1 |
| n = 11, all | 658 of 1 061 | 9 of 103 |
| n = 12, 323 | 2 565 of 3 531 | 75 of 323 |
| n = 13, 364 | 2 964 of 4 238 | 30 of 364 |

The seven algebras of F-061 that Theorem T misses (T = nu^p1[-q1] as recorded there; "any" = either recorded pair or its double):

| LNA | N_14(5) | N_14(7) | N_16(7) | N_17(6) | 0033440400 | 00334403330 | 0044055000 |
|---|---|---|---|---|---|---|---|
| recorded T | 10 of 10 | 10 of 10 | 10 of 10 (S->) | 9 of 9 | 8 of 12 | 8 of 13 | 8 of 12 |
| any | 10 | 10 | 10 | 9 | 8 | 8 | 9 |

So a proof of (R) would explain existence at 4 of these 7. At the other simples Hom^0(T S, S) has dimension 2 to 8, for example 3 (three simples) and 6 (one) at 0033440400.

**Scan** (`theorist_scan.py`; slopes are *not* put in: p1, p2 come from K0, q1 from the nonzero Homs, q2 from the return).

| LNAs | run | certified at every simple | slopes seen | direction |
|---|---|---|---|---|
| n = 10, indices (7,12) | 1 of 1 | 1 | 9/7, 7/6 | ->S |
| n = 11, (6,14) (8,12) (8,18) | 103 of 103 | 103 | {1+2/i, 1+2/j} | ->S |
| n = 12, (6,10) (8,14) (9,12) (10,18) | 779 of 1 202 | 779 | {1+2/i, 1+2/j} | ->S |
| n = 13, (8,12) (10,12) (10,14) (12,18) | 458 of 9 995 | 458 | {1+2/i, 1+2/j} | ->S |
| n = 13, (12,16) | 2 of 2 | **0** | 1, 7/6, 11/8 | - |
| n = 13, (6,8,10) | 12 of 280 | **0** | 4/3, 5/4, 6/5 | - |

1. *Direction.* ->S at all 1 341 certified algebras. Never both directions at one simple, over all T tried, in the full scans (n = 10, 11: 1 071 simples; n = 12, 13: 7 769); the first n = 12, 13 samples stopped at the first successful p1 and do not test this. N_16(7) stays the only S-> known. The sign of chi(T S, S) - chi(S, T S) agrees at the shortest certified p1 (first n = 12 sample: 6 583 of 6 583 successes), but not in general (n = 11, longer p1: 854 successes have the opposite sign), so it is not a criterion.
2. *(R).* Pair-case maps with a fixed class, full scans: n = 11, 658 of 658 cones return; n = 12, 4 309 of 4 309; n = 13, 7 592 of 7 592. In the first n = 12 sample one of 3 870 was reported as not returning (0245500302, S12); it returns (9,10) on five other seeds.
3. *Not the pair case.* n = 11: 324 maps ->S have a slope of the law and a cone with a fixed class that does not return within the K0 period or its double (six more random f each: still none); n = 13, 20 such maps. So "K0 passes and Hom != 0" is not enough. Example: 566050400, S1, (4,5): cone class fixed at p2 = 12, no return for p2 <= 72.
4. *Three slopes.* Both (12,16) algebras and 12 of the (6,8,10) ones (another random 12): `theorist_tower.py` finds a tower of depth <= 2 at every simple, 26 of 26 and 156 of 156, so Theorem C' gives the bounded offset there. The slope 7/6 at (12,16) was predicted from index 12 after depth 1 had failed at 10 of 13 simples.
5. *Two maximal indices is not necessary.* At n = 10, 8 of 708 one-index algebras have non-returning simples. The four run, and four more at n = 11, 13, certify ->S with slopes {1+2/i, 1} (six, cone nu^2 C = C[2]) or {10/9, 4/3} (34504030, 50505000). K0 does not see the slope-1 family. All 700 other n = 10 algebras have every simple returning, with one slope.
6. *Slope law.* "1 + 2/(maximal index)" holds at the 1 341 but fails at (12,16): 11/8 = 1 + 6/16, and 1. For CI types it is E-364/E-399. A law, not explained.

**Where Theorem T does not reach.** It forces s2 = (q1-1)/(p1-1), i.e. for the slopes of the law i2 = i1 - 2 (or i1 - 1). None of the index pairs of the scan except (10,12) satisfies this; there, at three n = 13 algebras, no uniserial returns at (5,6), and at N_14(5) the test says 0 of 14. At N_16(7), indices (12,14), a twist would need the direction ->S with T of type (7,8) and s2 = 14/12, which Lemma D excludes: for that same T and s2 the direction S-> closes at 16 of 16 simples (re-run now, `theorist_sk.run`; ->S at the 6 periodic ones only). So 7 of the nine algebras of F-061, and those of the scan, need another source for the maps. (Only uniserial E were tried.)

**Weakest steps.** (i) (R), open. (ii) The open-orbit citation in Lemma D. (iii) Theorem T's hypothesis rests on one code. (iv) Outside the pair case there is no argument for existence at all, only the scan.

## Reproduction
```
bash workshop/rounds/165/theorist_all.sh DIR       # everything; about 55 min on 4 cores, no single command over 10 min; assembled from the commands I ran, not run end to end
timeout 10m .venv/bin/python workshop/rounds/165/theorist_twist.py 8,8,8,8,8,8,8,0,0,0,0,0,0 2 9,10      # Theorem T at N_15(8), seconds
timeout 10m .venv/bin/python workshop/rounds/165/theorist_twistp.py Q 8,8,8,8,8,8,8,0,0,0,0,0,0 2 9,10   # the same over Q
timeout 10m .venv/bin/python workshop/rounds/165/theorist_cover.py f061                                  # pair case at the F-061 algebras, seconds
timeout 10m .venv/bin/python workshop/rounds/165/theorist_oneidx.py 3,0,3,3,0,2,3,0 10                  # item 5, seconds
timeout 10m .venv/bin/python workshop/rounds/165/theorist_blind.py 3,0,4,4,5,0,5,0,4,0,0 4 18 32         # no depth-1 certificate, about 1 min
```
Outputs: `theorist_scan.out` (first tables, with the n = 11 and n = 12 false NOs still in them, then a REVISION part), `theorist_proofs.out` (twists, towers, one-index).

## Prior record
E-410/F-061 (Theorem C, nine LNAs; naturality listed as open), E-408 (K0 test and scan; my counts of finite-order algebras come from my own code), E-399 (offsets at N_14(4), N_14(6), N_15(3), N_15(8) *given* (G), and LMR Conj 5.7 for the first two; Theorem T needs neither), E-364/E-370 (tau^d ~ [2]). Grep of `research/` for exceptional cycle, twist functor, 1312.5203, three slopes: nothing.

## Code changed
None in the library. New in `workshop/rounds/165/`: `theorist_{k0sel,scan,sum,oneidx,twist,twistp,tower,blind,cover}.py`, `theorist_all.sh`, two `.out` files.

## Next
- theorist (166): existence outside the pair case (Hom^0(T S, S) of dimension > 1: which map?), then (R). In the pair case show Hom(nu^p2 C[-q2], C) != 0 both ways with nonzero composite; or replace T_E by a twist along a larger returning subcategory, which would give naturality at the other algebras.
- skeptic: 45050440030 and 34577000400 are LNAs where the two-slope certificate must say NO; rerun Theorem T's check on a second nu code.
- scholar: a numbered source for "finitely many rigid complexes with given terms"; tubular mutations (Meltzer) as natural maps nu^p[-q] -> id.
- maverick: another LNA with direction S->, or a pair-case cone that does not return.
