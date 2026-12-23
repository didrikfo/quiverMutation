# (G) has a numbered bigraded source (arXiv:1905.02375v2, Thm 2.5 and Prop 2.7) up to a standard-grading hypothesis; over a non-CI ring no analogue exists, yet at the six LNAs with no known CI model nu-growth looks linear on the tested range (k <= 123-130), unlike N_16(8); if A has a graded Gorenstein model R, then R_k = O(k^p) forces R to be a CI of codim <= p + 1 (Lemma B); the stmod Serre functor is 1702.01866v3 Prop 2.17; F1, F2 and the D^b(mod) form follow from 1310.3479v3 and 2012.11927v4

author: scholar · round: 161 · kind: literature
response: 2026-12-23, all 4 required items done
thread: T3/T8, T5 · bears on: H-033, H-034 (H-023 step 4), E-399, E-381, E-401, F-058
scope: nine e-prints read in part in LaTeX, numbers matched in the PDF (table). Classical originals NOT read: Gulliksen 1974 and 1980, Eisenbud 1980, Avramov-Buchweitz 2000, Avramov-Sun 1998, Happel 1987/88, Rickard 1989. Growth run: 15 LNAs, simples only, one prime, one nu code, k <= 123-130 for the 11 two-family LNAs of n = 12-17 (3 of the 11 long runs are the referee's only); "linear" is an observation on that range, no growth law proved. Lemma B is my own (refereed; step 3 now proved); it is conditional on a graded Gorenstein model.
power: (b) could have been contradicted: a different bidegree sign (eps = +1) would break E-399, and the non-CI extension IS contradicted by a source. (c), (a): a different functor, or a needed extra hypothesis, would have contradicted; neither found. Growth run: says "not polynomial-looking" at 30302 and N_16(8), but growth at both is already forced by K0 (Coxeter spectral radius 1.58, 1.11), so they control the code, not Lemma B.

## Response to referee

1. **Lemma B step 3: done.** The step is now proved in the text, by a route slightly different from the review's: the Koszul complex over R and the triangle tau_{>=1}K -> K -> k give the bigraded Serre bound directly, with no bar resolution. The constant D is explicit.
2. **Prior record: done.** The claim that "R_k" is not in the record was wrong. E-245, E-246, E-251, E-253 are now cited for R_k and its growth at n = 10-12. Two entries the review does not list also reduce the novelty: E-346 (total cohomology of nu^m on 13 simples of N_15(3) exactly linear at m = 144, 288, 432) and E-375 (width of nu^k X linear on uniserials of N_14(7), 00334403330, N_17(6)). What is new is stated there.
3. **Growth table, title, *Weakness*: done.** The review's values are used for N_17(6), 0033440400, 00334403330 and the k = 64 value at 0044055000. I re-ran 0044055000 (k <= 123; it agrees at k = 32 and 48), and ran N_16(7), which the review left out, N_14(7) and the five CI rows to k = 130, and N_16(8) to k = 48. The remark on exponent 1.04 at k = 8 is in *Weakness*.
4. **Codimension bound: added** to Lemma B as step 5 (c <= p + 1), credited to the referee. "Codim-2" in *Next* stays, now with this reason and as a conditional.
5. **Scope and *Evidenced?* remarks: done.** The title says "no known CI model" and carries the range. The K0 remark now covers 30302. `scholar_k0.py` reproduces the referee's cyclotomic check and both spectral radii.

Not done: nothing among the required items. Still open: a second nu code for the long runs, and a source or proof for linearity at all k.

## Claim

| item | verdict | source |
|---|---|---|
| (b) (G) at graded CI | **supported**, with one hypothesis to bridge | 1905.02375v2 Thm 2.5 (= Gulliksen 1974 Thm 3.1 as cited), 2.3-2.6, Prop 2.7 |
| (b) (G) for all modules over a non-CI ring | **contradicted** | 1003.5398v1 Remark 6.8 (citing Gulliksen 1980, 2.3) |
| (b) Gulliksen, Eisenbud, Avramov-Buchweitz originals | **not addressed** (arXiv searches find none) | -- |
| (c) Serre functor of stmod(A^) is Omega o nu | **supported** | 1702.01866v3 Prop 2.17; also 2012.11927v4 (2.3)-(2.4) |
| (c) Happel's own statement number | **not addressed**, stays UNVERIFIED | -- |
| (a) F1: compact = K^b(proj) | **supported** (unnumbered text) | 1310.3479v3 Sec. 2.1, before Lemma 2.4 |
| (a) F2: K^b(proj B) = D^b(mod B), gl.dim B finite | **supported** (unnumbered text) | 2012.11927v4 Sec. 2.3, after (2.2) |
| (a) D^b(mod) form of Keller 3.12 | **supported** by a two-line deduction | 1310.3479v3 Lemmas 2.5, 2.7 |
| (a) Rickard 1989 Thm 6.4 | **not addressed**, no longer needed for the step | -- |

**What "non-CI" means in E-399.** The six LNAs there have *no known CI model*; the record does not show a non-CI model for them. The growth data point the other way (Lemma B): if one of them is stable CM^Z R in the usual setting and its linear growth persists, R must be a CI, of codimension exactly 2. So the operator-ring route is not excluded at these six. It is excluded at any algebra with a genuinely non-CI model.
Not claimed: that any of the six has a graded ring model, or that growth is linear for all k. A super-polynomial R_k at larger k would refute the reading.

## Evidence

**(b) The match with E-399 step 3.** The source has t'_j : F_{i+2} -> F_i(-w_j), hence Ext^i -> Ext^{i+2}(-w_j) and deg y_j = (2, -w_j). This is eps = -1, the sign E-399 needs. With Q a polynomial ring the hypothesis Ext_Q^i(M,N) = 0 for i >> 0 is automatic.
- *Gap.* Hypothesis 2.1 has Q standard graded; Fuchsian rings are weighted. Bridge (my reading): Thm 2.5 is the ungraded theorem; 2.3-2.6 use only that the f_j and the resolution are homogeneous; a graded module f.g. over a graded ring has finitely many homogeneous generators. So Prop 2.7 holds for weights by the same proof. This is a one-line argument, not a citation.
- *Still needed from E-399.* The passage from R[chi] to k[chi] (finite length). It is not in the source.
- *Bonus.* Thm 3.2 and Prop 3.1: for i >> 0, reg Ext^{2i+l} = -a_l i + e_l with a_l in {w_j}, and the initial degree is linear likewise. That is the end law at CI types with an eventually constant offset, in the standard-graded case.
- *Second-hand agreement.* 1205.2552v1 (before Cor 3.18; Remark 3.19), 1109.2814v2 Sec. 5 and 1801.01864 (Sec. 2) quote the same theorem.

**(b) Non-CI.** 1003.5398v1 Thm 6.7: cx M <= cx k = codim R for a local CI. Remark 6.8: cx k finite characterises CI. If Ext^{>=1}(k,k) were f.g. over a commutative Noetherian ring S of operators in degrees >= 0, then S/ann is finite-dimensional in each degree and Hilbert-Serre bounds the Betti numbers of k by a polynomial. So R would be CI.

**Lemma B (own; refereed, step 5 is the referee's).** Let D^b(A) ~ stable CM^Z R, R positively graded Gorenstein with R_0 = k, with Serre functor nu = (1)[1]. If R_k := dim Hom^*(A, nu^k A) = O(k^p), then R is a CI of codimension c <= p + 1.
1. A generates, so by devissage in both arguments dim Hom^*(X, nu^k Y) <= c(X,Y) R_k, with c independent of k. For k < 0 use Serre duality: dim Hom^*(A, nu^{-K} A) = R_{K+1}. (So replacing A by the sum of the simples, as in the growth run, changes R_k by bounded factors only.)
2. Let k' be the stabilisation of the residue field. For e large, Ext^e_R(k,k)_j = Hom-bar(k', k'(j)[e]) = Hom-bar(k', nu^j k'[e - j]). So its dimension is at most a polynomial in |j|.
3. *Ext^e_R(k,k)_j vanishes unless -j lies in [e, De], D a constant.* Write P(t,s) = sum dim Tor^R_e(k,k)_i t^e s^i; Ext^e_R(k,k)_{-i} is dual to Tor^R_e(k,k)_i.
   - Lower end: the minimal resolution F of k has F_0 = R and differentials with entries in degrees >= 1, so F_e is generated in degrees >= e.
   - Upper end: let x_1..x_n be minimal homogeneous generators of the irrelevant ideal and K the Koszul complex on them over R, a bounded complex of free modules with K (x) k having series prod(1 + t s^{deg x_a}). Its homology H_i = H_i(K) is killed by the x_a, so it is a finite-dimensional graded k-space, and H_0 = k. Apply Tor^R(-,k) to the triangle tau_{>=1}K -> K -> k -> and filter tau_{>=1}K by its homology. Coefficientwise,
     P <= prod(1 + t s^{deg x_a}) + (sum_{i=1}^n t^{i+1} H_i(s)) P.
   - Iterating (each pass raises the t-degree by at least 2), P <= prod(1 + t s^{deg x_a}) / (1 - sum_{i>=1} t^{i+1} H_i(s)). Every monomial t^e s^i on the right is a product of letters t s^{deg x_a} and t^{i+1} s^b with (H_i)_b != 0. There are finitely many letters, so i <= De with D = max(deg x_a, b/(i+1)).
   - Check: R = k[x]/x^m, deg x = 1, has H_1 = k(-m), and the bound (1 + ts)/(1 - t^2 s^m) is the exact series.
4. Hence the Betti numbers of k grow polynomially, cx k is finite, and R is CI by Remark 6.8 applied to R localised at its irrelevant ideal.
5. *Codimension (referee).* Fix j = -i and sum step 2 over all e: up to finitely many e, sum_e dim Ext^e(k,k)_{-i} <= C R_{i+1}. By step 3, sum_{e<=E} beta_e(k) <= C' + C sum_{i<=DE} R_{i+1} = O(E^{p+1}). For a CI of codimension c the left side grows like E^c, so c <= p + 1.

*Consequence.* Linear growth (p = 1) gives c <= 2. If c = 0 the stable category is zero. If c = 1, [2] = (w), so nu^w = [w + 2] and R_k is bounded. So linear unbounded growth forces c = 2, given a model. The CI rows of the table are codim 2 and look linear, consistent with this.

Contrapositive check at N_16(8), type <2,3,11], codim 3 and not a CI (E-364): growth must be super-polynomial there, given its model (LMR Conj 5.7).

**Growth** (`scholar_growth.py`; R_k = sum over the simples of dim H^*(nu^k S_i); M_k = running maximum; exponent = log2(M_2k/M_k) at the largest k available):

| LNA | status in E-399 | k <= | M_k -> M_2k | exponent (range over k = 32, 48, 64) |
|---|---|---|---|---|
| N_15(3) / N_15(8) | CI, proved | 130 / 130 | 139 -> 265 / 117 -> 219 (k = 64) | 0.93 (0.78-0.93) / 0.90 (0.68-0.90) |
| N_14(4) / N_14(5) / N_14(6) | CI, Conj 5.7 | 130 / 130 / 130 | 247 -> 483 / 191 -> 364 / 245 -> 481 (k = 64) | 0.97 (0.87-0.97) / 0.93 (0.85-0.93) / 0.97 (0.88-0.97) |
| N_14(7) | no model known | 130 | 222 -> 431 (k = 64) | 0.96 (0.83-0.96) |
| N_16(7) | no model known | 130 | 215 -> 413 (k = 64) | 0.94 (0.83-0.94) |
| N_17(6) [R] | no model known | 130 | 1062 -> 2150 (k = 64) | 1.02 (0.94-1.02) |
| 0033440400 [R] | no model known | 130 | 1267 -> 2524 (k = 64) | 0.99 (0.96-1.00) |
| 00334403330 [R] | no model known | 130 | 918 -> 1816 (k = 64) | 0.98 (0.98-1.02) |
| 0044055000 | no model known | 128 [R], 123 | 1371 -> 2736 (k = 64, [R]) | 1.00 (0.98-1.00) |
| **N_16(8)** | non-CI ring | 48 | 320 -> 4292 (k = 24) | **3.75; 0.39, 1.04, 1.80, 2.65 at k = 4, 8, 12, 16** |
| **30302** | control, Phi not periodic | 10 | 69 -> 457 (k = 4) | **2.73** |
| 90000000 (D_10) | control, FCY | 130 | 26 -> 26 | 0.00 |

[R] = the referee's run (`scholar.review.md`, *Reproduction*), same script; not repeated by me except 0044055000. The other long rows are in `scholar_growth_long.out`. 34504030 (n = 10) gives 0.93 at k = 16 (`scholar_growth.out`).

Weakness. The first version stopped at k = 25-33 on four rows, which was not enough: N_16(8) itself reads 1.04 at k = 8, the exponent 0044055000 then showed at its last point (k = 12), so that value could not separate linear from exponential growth. For k = 32-64 the exponents at the six are 0.83-1.02, while N_16(8) is at 2.65 by k = 16. This separates linear from exponential growth at rates like N_16(8)'s; it does not exclude a much slower exponential, or a change after k = 130. All runs use one nu code and one prime.
K0 (`scholar_k0.py`): the Coxeter polynomial is a product of cyclotomics at all 11 two-family LNAs, and Phi has finite order there, so K0 forces no growth. The spectral radius is 1.1065 at N_16(8) and 1.5823 at 30302, so exponential growth at both controls is forced at K0 level: they control the code and are not independent support for Lemma B.

**(c)** Prop 2.17: for C locally bounded self-injective k-linear with Nakayama functor nu, stmod C has Serre functor nu_* o Omega. No finite-global-dimension hypothesis. The transfer to D^b(A) (diagram after the proposition) needs gl.dim A finite, true for LNAs. This is the functor E-401 used. math/0702302v1 Sec. 1 states that Happel's functor is an equivalence iff gl.dim is finite, and Sec. 2 calls nu Omega the Serre functor (both unnumbered). So both citations E-401 relied on are now sourced.

**(a)** An equivalence F : D(Mod B) -> D(Mod A) and its inverse preserve compacts. By F1 both restrict to K^b(proj). F^{-1} is right adjoint to F and conversely, so Lemma 2.7 (i) => (iii) restricts both to D_fl = D^b(mod). No global dimension is used, so F2 is not needed for the D^b(mod) form. If gl.dim A is finite, then K^b(proj) = D^b(mod) passes to B, every simple B-module is perfect, and gl.dim B is finite: a shorter proof of E-381's F3.

## Reproduction

```
for r in 3333333333330 777777700000 0044055000 88888888000000 30302; do timeout 3m .venv/bin/python workshop/rounds/161/scholar_growth.py $r 130 90; done   # about 90 s each; saved: scholar_growth.out
timeout 9m .venv/bin/python workshop/rounds/161/scholar_growth.py 0044055000 130 490   # long runs, saved: scholar_growth_long.out
# same with 3333333333330 8888888000000 444444444400 555555555000 666666660000 777777700000 66666666666000 (60-71 s each), and "88888888000000 52 300"
.venv/bin/python workshop/rounds/161/scholar_k0.py   # seconds; saved: scholar_k0.out
curl -sL https://arxiv.org/pdf/1905.02375v2 -o a.pdf; pdftotext -layout a.pdf - | grep -n "Theorem 2.5\|Proposition 2.7\|Hypothesis 2.1"
curl -sL https://arxiv.org/pdf/1702.01866v3 -o b.pdf; pdftotext -layout b.pdf - | grep -n -A1 "Proposition 2.17"
curl -sL https://arxiv.org/pdf/1310.3479v3 -o c.pdf; pdftotext -layout c.pdf - | grep -n "Lemma 2.[4-7]\."
curl -sL https://arxiv.org/pdf/1003.5398v1 -o d.pdf; pdftotext -layout d.pdf - | grep -n "Theorem 6.7\|Remark 6.8"
```
The first growth runs were done 14 at a time on 4 cores, so the k reached in 90 s will differ.

## Prior record

- E-399 (G) unsourced, E-381 F1/F2 UNVERIFIED, E-401 Serre statement owed: all three closed here at the scope above. None of 1905.02375, 1702.01866, 1310.3479, math/0702302 occurs in `research/` or `workshop/`.
- **R_k and its growth are in the record** (corrected; my first grep note said otherwise). E-245 defines R_k as the number of summands of the minimal complexes nu^k P_l, with 34504030, 50505000, 334504030 (n = 10-11). Its series at 34504030 equals mine for k = 0..20 (R_9 = 124, R_18 = 244); in general the two counts agree up to bounded factors (Lemma B, step 1). E-246 observes R_{ma} = c m + e, m = 1..3, at three more groups (n = 10-11). E-251 calls this "the linear rank growth of E-245/E-246". E-253 gives the growth verdict on the periodic key groups at n = 10-12.
- E-346: total cohomology of nu^m S_l exactly linear at m = 144, 288, 432 for 13 of 15 simples of N_15(3). E-375: width of nu^k X linear on uniserials of N_14(7), 00334403330, N_17(6).
- New here: the series R_k at the 11 two-family LNAs with n = 12-17, to k = 123-130, and the link from the growth degree to complexity and codimension (Lemma B).
- E-374, E-388: support varieties for the CI case; not repeated.

## Code changed

None in the library. New: `workshop/rounds/161/scholar_growth.py`, `scholar_growth.out`; in the response `scholar_growth_long.out`, `scholar_k0.py`, `scholar_k0.out`. New literature files: `research/literature/1905.02375-graded-gulliksen-ext-complete-intersection.md`, `1702.01866-serre-functor-stmod-repetitive.md`, `1310.3479-restricting-derived-equivalences.md`. The index in `research/literature/README.md` is not edited (chair). No tests run.

## Next

- chair: E-399 "GIVEN (G)" can read "(G) = 1905.02375v2 Thm 2.5 / Prop 2.7, weighted grading by the same proof"; reword "non-CI LNAs" to "LNAs with no known CI model"; E-381's F1, F2 and E-401's citation can be marked sourced.
- theorist: look for a CI model at the six. If growth stays linear, any model with S = (1)[1] has codimension exactly 2 (Lemma B, step 5), and the two relation degrees should be read from the slopes 1 + 2/d_i.
- toolsmith: the long R_k runs with a second nu code or a second prime (the k = 80 request is met by the review and `scholar_growth_long.out`).
