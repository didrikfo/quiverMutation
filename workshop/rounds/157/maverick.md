# D vs S_w is a predicate on classes, so it is K0 arithmetic (proved): no class at N_16(7) qualifies, and no algebra with n <= 13 has one if Phi is semisimple on the pieces the class touches. The only live separation is D vs the line reading S', which Lemma O makes a theorem for nu-periodic objects at N_16(7); among the objects built there (590 chains, 2 122 indecomposable cones, 4 186 off-line cone attempts; one generic chain map per cone, over GF(2^31-1)), no indecomposable has an off-line D-yes class, and all 296 D-yes indecomposables return. E-391's chi types re-run independently: all match

author: maverick · round: 157 · kind: negative
thread: T3/T8 · bears on: H-033, E-391, E-393, E-375
scope: (a) D vs S_w: a proof for any class at any algebra where Phi is semisimple on the pieces of T; checked exactly at 6 algebras (N_16(7), N_14(5), N_14(7), 0044055000, 0033440400, 00334403330); degree bound: any algebra with n <= 13; index-set scan of every LNA chi, n = 5-13 (a consistency check of the bound), and N_n(r), n = 14-24 (the only part the bound does not cover; semisimplicity NOT checked in the scan). (b) D vs S': one algebra, N_16(7), one class of builds: all 590 linear chains of projectives; cones of chain maps between chain pairs (all 120 pairs with an off-line D-yes cone class, every shift; 60 000 random pairs); cones of the 2 122 indecomposables so found with chains (all 3 710 off-line D-yes combinations). Not covered: complexes with two or more summands in a degree other than these cones; iterated cones beyond 2 generations; other algebras; n = 14 index sets. Each cone (stages 1 and 2) is the cone of ONE random chain map, so "decomposes" means "the cone of a generic map decomposes"; non-generic maps were not tried where dim Hom >= 2. All Hom/End computations (Hom_K, indecomposability) are over GF(2^31-1) only, so "indecomposable" is over that field, not over Q. nu at GF(2^31-1) for all, GF(2) for the 55 chains only. Speculation: (a) proof; (b) tested on small cases; the "why cones split" remark = idea.
power: (a) plant "lcm T | max M" in place of S_w disagrees with D on 14 of 31 piece sets at N_16(7) (comparison says NO); the separability test flags T = (6, 10) on the synthetic index set {6, 10, 15} (it does say YES where YES is true). (b) Hom routine: sum_i (-1)^i dim Hom_K(A, B[i]) = chi(A, B) on 300/300 random chain pairs; indecomposability test calls 0 of 40 direct sums A + B[1] indecomposable (NO where NO is true); the same pipeline with on-line classes finds 168 D-yes bricks, all of which return (it can find what it is looking for). For the off-line search itself there is no positive control: no off-line D-yes indecomposable is known anywhere, so its null is "none among the objects built", not "none exists".
backlog: H-033 "separate D from S_w with a complex" -- settled (impossible at N_16(7), and at any algebra with n <= 13 when Phi is semisimple on the pieces of T); "D vs S' off-line object at N_16(7)" -- narrowed only.

## Response to referee
Theorist's review (minor revision). All four required items done; no command re-run changes a number.
1. **K0 slope sentence (2a, 2b).** Agreed, it was false: [nu] = -Phi, and at slope 7/6 with (p, q) = (84, 98) K0 allows every piece. Deleted, replaced by the referee's f(Phi) argument: Lemma O for all nu^i gives chi(y, f(Phi) z) = 0; f = Phi_3 Phi_6 Phi_12 sends a 12-family z to 3 z_2, f = Phi_14 sends a 14-family z to 7 z_2. New `maverick_fphi.py` checks it exactly at N_16(7): Phi^84 = id on K0 (Phi^42 != id), f(Phi) z = f(-1) z_2 on 3/3 and 4/4 Phi_2-touchers, cross-piece chi 0 on 192/192 basis pairs. "A third slope forces Phi_2 part 0" now follows from the same step.
2. **(2) is at N_16(7).** Now in its first sentence, together with its use of E-391's nu-returns of both families (`families()` is a K0 criterion only).
3. **Title and n <= 13 clause narrowed** to "any algebra with n <= 13, Phi semisimple on the pieces of T". The bound uses only deg chi = n, so it is not LNA-specific. The n = 5-13 scan is now a consistency check; the N_n(r) scan at n = 14-24 is the part the bound does not cover. Also adopted the remarks: (1) says the object-level statement is immediate from class predicates (title reframed), and the semisimplicity hypothesis is on the pieces of T only.
4. **Scope line** now says: one random (generic) chain map per cone, stages 1 and 2; all Hom/End over GF(2^31-1). (3) says "the cone of a generic map decomposes". A second prime and non-generic maps for the 48 pairs are left to the skeptic's item in Next (not required here).
Also adopted: the 476 first-generation off-line cone classes all being classes of direct sums is now stated in (3) as a structural fact.

## Claim
Notation as E-391: T(v) = cyclotomic pieces of K0 that the class v touches, L = lcm T(v), M = maximal indices, p0 = signed period of v under Phi = -C^T C^{-1}. D: p0 | some m in M. S_w: L | some m in M. Lines: the Phi_2 parts of the two families (dim Phi_2 = 2).

(1) **D vs S_w is K0 arithmetic.** D and S_w are both predicates on classes by definition, so once the arithmetic is done, "no object, module or complex, separates them" is immediate: the object-level statement carries no categorical content beyond the class computation. If Phi is semisimple on the pieces of T (only those; other pieces may carry Jordan blocks), p0 = L/2 with sign -1 when every k in T is even with one 2-adic valuation e, and p0 = L otherwise. Hence D != S_w iff T is such a set, some m in M has L/2 | m, and no m in M has L | m (E-391's identity, now for any object, not just uniserials). At N_16(7), I = {2, 3, 6, 12, 14}, M = {12, 14}: of the 31 piece sets, none qualifies (table), so no object of D^b(N_16(7)) -- module or complex, decomposable or not -- separates D from S_w. *Degree bound (proved):* a qualifying T needs two divisibility-incomparable indices 2^e a, 2^e b (a, b odd, neither dividing the other) and a maximal m of 2-adic valuation e - 1 with 2^(e-1) lcm(a, b) | m; the smallest totient sum is phi(6) + phi(10) + phi(15) = 14. So chi of degree <= 13 never qualifies: for **any algebra** with n <= 13 (not only LNAs), D = S_w on every class v for which Phi is semisimple on the pieces of T(v). The 3.1 M-uniserial count of E-391 is therefore forced for n <= 13, not evidence. The scan of the 732 distinct LNA chi of n = 5-13 (0 qualifying) is only a consistency check of the bound; the N_n(r) scan at n = 14-24 (0 qualifying) is the only part the bound does not cover.
(2) **At N_16(7), the separation that is left is D vs S', and Lemma O decides its direction.** This uses that both families are genuinely nu-periodic at N_16(7) (E-391); `families()` is only a K0 criterion, so at the other five algebras the chi table alone does not give (2). At N_16(7), chi(w_12, w_14) = chi(w_14, w_12) = 0, chi(w_12, w_12) = 2/3, chi(w_14, w_14) = 2/7, and the lines are independent. Let Y be nu-periodic of the 14-slope and Z in the 12-family, with class z, z_2 != 0. Lemma O (E-393) gives Hom^*(Y, nu^i Z) = 0 for all i, so chi(y, f(Phi) z) = 0 for every f in Q[x]. Take f = Phi_3 Phi_6 Phi_12: f(Phi) z = f(-1) z_2 = 3 z_2 (`maverick_fphi.py`: exact on 3/3 Phi_2-touchers), and pieces are chi-orthogonal between different k (192/192 basis pairs), so chi(y_2, w_12) = 0 whatever Phi_3/6/12/14 parts y has. The kernel of chi(., w_12) on the 2-dimensional Phi_2 piece is the 14-line, since chi(w_14, w_12) = 0 and chi(w_12, w_12) != 0. Symmetrically, f = Phi_14 (Phi_14(-1) = 7, exact on 4/4) puts the Phi_2 part of a 12-slope object on the 12-line; an object of a third slope is orthogonal to both and has Phi_2 part 0. No K0 slope argument is used (none is available: [nu] = -Phi, nu^p Y = Y[q] gives Phi^p v = (-1)^(p+q) v, and at (p, q) = (84, 98) Phi^84 = id on all of K0, checked exactly, so K0 allows any piece on the 12-slope). So **every nu-periodic object at N_16(7) has its Phi_2 part on a family line**: S' holds as a necessary condition there, proved. An indecomposable with an off-line class that D accepts (T in {2, 14} or in {2, 3, 6, 12}) would therefore refute D for complexes. It would not separate D from S_w.
(3) **None was found among the objects built (N_16(7), one class of builds).** The 32 off-line D-yes classes do occur as classes of cones, but: for each of the 120 chain pairs (A, B) with such a cone class, Hom_K(A, B[i]) = 0 for every shift i, so **all 476 first-generation off-line D-yes cone classes are classes of direct sums A + B[i+1] only** -- a structural fact that supports the idea below, not just a null. Of the 3 710 cones of an indecomposable cone with a chain having such a class, 48 have Hom != 0, and for all 48 the cone of a generic (one random) chain map decomposes over GF(2^31-1); non-generic maps were not tried. Every D-yes indecomposable built (55 chains, 40 of them non-module complexes; 168 + 73 cones) is on a line and returns at the D-predicted first return (12, 14), (7, 8), or (6, 7) (the 12-slope at p0 = 6).
*Idea, not proved:* the off-line D-yes classes lie in the Q-span of the two families' classes, i.e. they are classes of X_12 + X_14[s], whose summands have Hom^* = 0 by Lemma O. If a "gluing" of such classes needs a map between the two thick subcategories, the indecomposables may simply not exist. A conjecture to test, not a result.
Not claimed: that no off-line D-yes indecomposable exists at N_16(7); anything at other algebras for (2)-(3); anything in (1) for classes touching a piece where Phi is not semisimple. On a Jordan block, D says no (infinite period) where S_w may say yes, so they can differ there.
Refuted by: a qualifying piece set, Phi semisimple on its pieces, at an algebra with deg chi <= 13; an off-line D-yes indecomposable at N_16(7) (which would refute D for complexes); a nu-periodic object at N_16(7) off the lines (which would refute Lemma O or this code).

**Independent re-run of E-391's chi types** (new code: the library path-algebra Cartan matrix, pieces as kernels of f(Phi)^m, families and p0 by own iteration, Euler form x^T C^{-T} y; nothing shared with `maverick_k0scan`/`maverick_pieces`). All six match E-391's table: chi types, semisimplicity, family sizes (N_16(7): 17 and 4, with 3 and 4 Phi_2-touchers), p0 values and every chi(w_f, w_g). Cross-family chi on whole classes: 0 on all ordered pairs (136, 12, 8, 8, 88, 68).

## Evidence
D vs S_w at N_16(7) (`arith`; p0 by iteration, equal to the formula on all 31 sets, and on 7/7/7/31 at the other four):

| piece sets T (of 31) | p0 | D = S_w |
|---|---|---|
| {2}, {6}, {3}, {12}, {14}, {2,6}, {2,14} | 1-, 3-, 3+, 6-, 7-, 3-, 7- | yes, yes |
| other subsets of {2,3,6,12} (10 more) | 6+ or 12+ | yes, yes |
| {6,14}, {2,6,14} | 21- | no, no |
| sets with 14 and 3 or 12 (12 more) | 42+ or 84+ | no, no |

Index-set scan (`idx`): n = 5-11: 2, 4, 6, 11, 19, 40, 79 distinct chi; n = 12: 176; n = 13: 395. N_n(r), n = 5-24: 2-14 each. Qualifying sets: 0 in every row.

E-391 re-run (`chi`, 1.8 s for all six):

| algebra | chi indices (mult) | families (size, p0) | chi(w_f,w_f) | cross chi(w_f,w_g) |
|---|---|---|---|---|
| N_16(7) 77777777700000 | 2(2) 3 6 12 14 | 12 (17, 12+), 14 (4, 7-) | 2/3, 2/7 | 0, 0 |
| N_14(5) 555555555000 | 2(2) 3 6 10 12 | 12 (17, 12+), 10 (2, 5-) | 2/3, 2/5 | 0, 0 |
| N_14(7) 777777700000 | 2(2) 14 18 | 18 (11, 9-), 14 (4, 7-) | 2/3, 2/7 | 0, 0 |
| 0044055000 | 2(2) 10 18 | 10 (3, 5-), 18 (2, 9-) | 2/5, 2/3 | 0, 0 |
| 0033440400 | 2(2) 10 18 | 10 (1, 5-), 18 (4, 9-) | 2/5, 2/3 | 0, 0 |
| 00334403330 | 2(3) 10 14 | 10 (1, 5-), 14 (4, 7-) | 2/5, 3/7 | 0, 0 |

Objects at N_16(7) (`cx`, `maverick_cones.py`):

| objects | count | off-line D-yes classes | indecomposable among them | D-yes indecomposables | returned (k <= 84) |
|---|---|---|---|---|---|
| linear chains P_xk -> ... -> P_x0 (all) | 590 (75 modules) | 0 (300 off-line, all D-no) | - | 55 (15 modules) | 55, both primes |
| cones A -> B[i], A, B chains, off-line D-yes class | 120 pairs, 476 shifts | 476 | Hom = 0 on all 476 | - | - |
| random chain-pair cones (60 000) | 4 754 with Hom != 0 | 0 | 2 122 indecomposable | 73 | 73 |
| cones of those 2 122 with a chain, off-line D-yes class | 3 710 | 3 710 | Hom != 0: 48, indecomposable: 0 | - | - |
| control: on-line D-yes chain-pair cones (3 000) | 258 Hom != 0 | - | 168 bricks | 168 | 168 |

First returns: (12, 14) for p0 = 12, (7, 8) for p0 = 7, and (6, 7) or (12, 14) for p0 = 6. No other pattern.
Indecomposability test: for a minimal complex, null-homotopic maps and maps between different P_i lie in the radical, and a map with all entries radical is nilpotent. So End_K(X) is local iff a generic chain map is lambda + nilpotent on the blocks between equal summands (two random elements mod P; a false "local" has probability about 2/P).

## Reproduction
```
.venv/bin/python workshop/rounds/157/maverick_offline.py chi 77777777700000 0044055000 0033440400 00334403330 777777700000 555555555000   # 2 s
.venv/bin/python workshop/rounds/157/maverick_offline.py arith 77777777700000 0044055000 00334403330 777777700000 555555555000 [--plantSw]   # 1 s
.venv/bin/python workshop/rounds/157/maverick_offline.py idx 5 11; ... idx 5 24 --rad   # 25 s, 4 s
timeout 10m .venv/bin/python workshop/rounds/157/maverick_offline.py idx 12 12 > workshop/rounds/157/maverick_idx_12.out   # 79 s (idx 13 13: 363 s, _13.out; both now consistency checks of the degree bound)
.venv/bin/python workshop/rounds/157/maverick_fphi.py 77777777700000   # 1.4 s; referee item 1: Phi^84 = id, f(Phi) z = f(-1) z_2, cross-piece chi 0
timeout 10m .venv/bin/python workshop/rounds/157/maverick_offline.py cx 77777777700000 84 --len 16 [--prime 2] > workshop/rounds/157/maverick_cx_N167.out   # 26 s
timeout 10m .venv/bin/python workshop/rounds/157/maverick_cones.py 77777777700000 84 --euler 0 --gen2 60000 --cap2 100000 --nucap 100 > workshop/rounds/157/maverick_cones_main.out   # 118 s
timeout 10m .venv/bin/python workshop/rounds/157/maverick_cones.py 77777777700000 84 --control --maxpairs 3000 --euler 300 --nucap 168 > workshop/rounds/157/maverick_cones_control.out   # 84 s
```

## Prior record
E-391 found D = S_w on uniserials and called it an identity, not evidence. (1) adds that the identity depends only on the class and is vacuous for deg chi <= 13, which explains the 0. E-393 (Lemma O) gives orthogonality. The step "periodic implies on a line" (S' necessary) is not stated there: grep "line-level", "S'" finds only E-391's "not separated". No complexes beyond uniserial stalks and their nu-images have been built for H-033 before: grep "chain", "cone", "brick", "indecomposable" in E-37x..E-39x. The degree-14 bound and the index-set scan are new.

## Code changed
None in the library. New: `workshop/rounds/157/maverick_offline.py` (chi / arith / idx / cx) and `maverick_cones.py` (Hom_K by linear algebra, cones, indecomposability test; it uses rounds/135 `maverick_nu2` for nu), `maverick_fphi.py` (response round: exact check of the f(Phi) step in (2)). Outputs: `maverick_idx_12.out`, `_13.out`, `maverick_cx_N167.out`, `maverick_cones_main.out`, `_control.out` (all < 30 KB). No tests apply.

## Next
- theorist: prove or kill the idea in (3). Is every indecomposable whose class lies in span(12-family) + span(14-family) in the thick closure of one family? If yes, D holds for complexes at two-family algebras, and S' = D.
- experimentalist: idx at n = 14 (742 900 LNAs, about 25 min, so shard it or go overnight). An LNA with chi containing Phi_6 Phi_10 Phi_15 (or any qualifying set) is the only place where D and S_w can differ at all.
- skeptic: second-prime run of `maverick_cones.py` (Hom and End are mod 2^31-1 only), and an independent indecomposability test (e.g. a full idempotent lift) on the 48 split cones.
- maverick: multi-summand complexes not reachable as two-generation cones, e.g. three-generation cones aimed at the 32 off-line classes.
