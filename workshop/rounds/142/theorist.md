# H-033 pre-registration: for CI Fuchsian type, given (W), the two families are the two relation degrees d_1, d_2 of R(2,a,b), first return (d_i, 2) or (d_i/2, 1); N_16(8) = <2,3,11] is not a complete intersection and no uniserial of it can ever return (unconditional proof)

author: theorist · round: 142 · kind: proof + conjecture (pre-registration) · thread: T3/T8 · bears on: H-033, H-025, F-058, E-355, E-339
scope: (A) is a theorem given the unverified step (W); it covers LNAs derived equivalent to stable CM^Z of a codim-2 graded CI (genus-0 Fuchsian triples; for LNAs <2,3,10] proved, <2,5,7], <2,6,6] conditional on LMR Conj 5.7); the K0 statements (B) and the N_16(8) non-return in (C) hold for every LNA and use neither LMR Conj 5.7 nor the Fuchsian model; at N_16(8) they exclude periodic objects with [X] != 0 only, so H-033's uniserial two-family picture cannot occur there, but periodic objects with [X] = 0 remain open; the ring computation runs to degree 30 (16 triples), and to degree 42 for (2,3,7); objects with [X] = 0 in K0 are not covered by any K0 statement; no nu was computed this round.
power: the K0 test rejects all 8 wrong (p, r) tried on the recorded algebras ((11,1), (6,2), (12,1) on N_14(4); (8,2), (9,2), (16,1) on N_15(3); (7,1), (6,2) on 45050400): 0 uniserials each. With (A), it says "never periodic" for the 41/50, 59/69 and 32/42 uniserials of N_14(4), N_14(6) and N_15(3) that E-355 found not returning by m. All 8 rejections are the single parity bit of (B) (r mod 2 given p0 and its sign); the test has no power on r beyond parity. On the three non-radical algebras it has no such power: there the K0 period is m. (D)'s clause "p0 divides some d_i" is not discriminated from the parameter-free "returns iff p0 < ord(Phi)" by any of the six recorded cases (every uniserial p0 there is a divisor of some d_i or the full order 24, 72, 84, 132, 144), nor by the five pre-registered algebras (at N_14(3), p0 = 24 = ord = d, and the hypersurface theorem forces every object to return anyway). The CI detector says NOT CI on (2,4,9), (2,5,8), (2,3,12) and CI on exactly the 8 triples LdlP Table 2 leaves unmarked.

## Response to referee

1. **(B) sign, done.** Corrected: if Phi^{p0}[X] = eps[X], then (-1)^r = eps^{p/p0}, so the sign fixes r mod 2 only, for every p.
2. **H-033 overreach, done.** (C) now says: zero periodic objects with [X] != 0 at N_16(8), so H-033's uniserial two-family picture cannot occur there; periodic objects with [X] = 0 remain open. The "predicted false by proof" sentence is removed, and the scope line carries the same wording.
3. **(C) independence, done.** (C) now states that the non-return proof is K0 linear algebra and uses neither LMR Conj 5.7 nor the Fuchsian model, and gives the irreducible-implies-cyclotomic step explicitly. Title says "unconditional proof"; scope line updated.
4. **Power line, done.** It now says all 8 rejections are the parity bit, with no power on r beyond parity. It also says that (D)'s "p0 | d_i" clause is not discriminated from "returns iff p0 < ord Phi" by the six recorded cases or the five pre-registered algebras (N_14(3) included, since the hypersurface theorem forces every return there).
5. **Four hypersurfaces, done by re-run.** Ran (2,3,7) to degree 42 (0.3 s, `theorist_237_deg42.out`): gens 6, 14, 21, one relation of degree 42, sum d - sum g = 1. That is a hypersurface, and 42 equals the maximal cyclotomic index of its LdlP Coxeter polynomial Phi_42. So "four hypersurfaces" now holds, and table 1 has a (2,3,7) row.
6. **(A) label, done.** The claim header now reads "Theorem given (W)", and so do the title and the scope line.

Also noted, from the referee: the E-346 consistency check (nu^144 = tau^144[144] gives shifts 160 and 162) is the check already listed under Evidence. The d = max idx for the three non-radical algebras is post-hoc (observed on 12 triples), so their rows are consistency checks and not tests of (A). This is unchanged and already stated as "observed, not proved".

## Claim

(A) **Theorem given (W)** (and given the Fuchsian model). Let D^b(A) be equivalent to stable CM^Z(R), where R = (+)_n S_{n w} is the Fuchsian ring of a weight triple, R is a codim-2 complete intersection with relation degrees d_1 != d_2, and tau = (1) (a-invariant 1). Let X be indecomposable with tau^p X ~ X[r] for some p >= 1. Then for exactly one i, tau^{d_i} X ~ X[2], and the first return is (p, r) = (d_i, 2) or (d_i/2, 1). The second option needs d_i even and Phi^{d_i/2}[X] = -[X]. So there are at most two slopes (p+r)/p = 1 + 2/d_i, r is always 1 or 2, and no free parameter enters. The relation degrees are computed, not fitted: <2,3,10] gives 16, 18; <2,4,8] gives 12, 14; <2,5,7] gives 11, 12; <2,6,6] gives 10, 12 (table 1).
(B) **Theorem, for every LNA (K0).** If tau^p X ~ X[r], then Phi^p [X] = (-1)^r [X] (Phi is the class of tau). So the K0 period p0(X), the least p with Phi^p[X] = ±[X], divides every return p. If Phi^{p0}[X] = eps[X] with eps = ±1, then (-1)^r = eps^{p/p0}: the sign fixes r mod 2 only, for every p.
(C) **N_16(8).** R(2,3,11) is not a CI: it has 5 generators (degrees 6, 8, 9, 10, 11) and 5 minimal relations (degrees 16 to 20), which is codim-3 Gorenstein. The Coxeter polynomial of N_16(8) is irreducible over Q and not cyclotomic, so Phi has no eigenvalue that is a root of unity. (An irreducible polynomial over Q with a root-of-unity root is cyclotomic, and none of the degree-16 cyclotomics Phi_17, Phi_32, Phi_34, Phi_40, Phi_48, Phi_60 matches it, so Phi^p ∓ I is invertible for every p.) By (B), no object with [X] != 0 is nu-periodic up to shift. This argument is K0 linear algebra only: it uses neither LMR Conj 5.7 nor the Fuchsian model. In particular **no uniserial (no module, no stalk complex) of N_16(8) returns, at any m.** So there are **zero** periodic objects with [X] != 0 at N_16(8), in particular zero periodic uniserials: H-033's uniserial two-family picture cannot occur at N_16(8). Periodic objects with [X] = 0 remain open (a codim-3 Gorenstein ring can still have complexity-1 MCM modules), so this does not refute H-033 as worded.
(D) **Conjecture (no parameter, but formulated after seeing the six cases).** A uniserial returns iff its K0 period p0 divides a relation degree / maximal cyclotomic index d_i. It then first-returns at (p0, 1) if the sign is -, and at (p0, 2) if it is +.
Not claimed: that each slope class is one nu-orbit. (A) allows many orbits per slope, and (D) predicts several at N_14(5) and N_15(8) (below).
Refuted by: a periodic X at a CI-type LNA whose slope is not 1 + 2/d_i, or whose r is not 1 or 2. A returning uniserial at N_16(8) also refutes it; that would mean a bug in the nu code or in my Cartan code.

## Evidence

**Derivation of (A).** The weakest step is marked (W).
1. LdlP math/0611532 Thm 1 gives D^b(ext. canonical) ~ stable CM^Z(R). LMR identify N_15(3) with <2,3,10] (proved), and N_14(4), N_14(6), N_14(5) with <2,5,7] and <2,6,6] (conditional on Conj 5.7). R is graded Gorenstein of dim 2 with omega_R = R(1), so by Iyama-Takahashi Cor 2.5 (as in E-339) S = (1)[1] and tau = (1).
2. Suppose tau^p X ~ X[r]. Then r != 0, since X(p) ~ X is impossible for a finitely generated graded module. So Omega^{|r|} X ~ X(±p). The minimal resolution is then periodic up to a grading shift, the Betti numbers are bounded, and cx_R X = 1.
3. (W) Over R = Q/(f_1, f_2), the support variety V(X) of Avramov-Buchweitz lies in the plane of the Eisenbud operators chi_1, chi_2. These have cohomological degree 2 and internal degrees -d_1, -d_2. For graded X, V(X) is stable under both tori, and when d_1 != d_2 the only such lines are the two axes. If cx X = 1, then V(X) is one axis (two axes would give dimension 2 projectively, or, by Bergh's connectedness, decomposability). V(X) = axis i means pd X < inf over the hypersurface B = Q/(f_j), j != i, with R = B/(f_i). Eisenbud's theorem then gives Omega^2 X ~ X(-d_i) in the stable category: tau^{d_i} X ~ X[2]. I use these citations from memory (Eisenbud 1980; Avramov-Buchweitz 2000; Bergh 2007); none is in research/literature: **UNVERIFIED**.
4. The set {(p, r) : tau^p X ~ X[r]} is a subgroup of Z^2 with no (q, 0) for q != 0 (step 2), so it is cyclic. It contains (d_i, 2), so its generator is (d_i, 2) or (d_i/2, 1).
Existence of both families is not proved (it needs realizability of graded supports). The data shows both.

**Ring computation** (own code, mod 2^31-1, R built from monomials of S): table 1. The 8 CI triples are exactly LdlP Table 2's unmarked rows. In each of them the relation degrees equal the maximal elements, under divisibility, of the cyclotomic indices of the Coxeter polynomial (Table-2 polynomials as transcribed in `131/scholar_fuchsian.py`). This also holds for the four hypersurfaces (deg f): (2,3,8), (2,3,9), (2,4,5) at degree <= 30, and (2,3,7) with its relation at degree 42 (`theorist_237_deg42.out`; LdlP Coxeter polynomial Phi_42, max index 42). It is observed, not proved.

Table 1 (relation degrees; "max idx" = maximal cyclotomic indices of the LNA's Coxeter polynomial):

| triple | gens | relations | type | LNA, max idx |
|---|---|---|---|---|
| (2,3,10) | 6 8 9 10 | 16 18 | CI | N_15(3), N_15(8): 16, 18 |
| (2,5,7) | 4 5 6 7 | 11 12 | CI | N_14(4), N_14(6): 11, 12 |
| (2,6,6) | 4 5 6 6 | 10 12 | CI | N_14(5): 10, 12 |
| (2,4,8) | 4 6 7 8 | 12 14 | CI | (no LNA in LMR) |
| (3,3,7) (3,4,6) (3,5,5) (4,4,5) | | 10 12 · 9 10 · 8 10 · 8 9 | CI | -- |
| (2,3,9) (2,4,5) (2,3,8) | | 24 · 30 · 30 | hyp | N_14(3): 24; N_11(4): 30 |
| (2,3,7) | 6 14 21 | 42 (run to degree 42) | hyp | (no LNA in LMR); Phi_42: 42 |
| (2,3,11) | 6 8 9 10 11 | 16 17 18 19 20 | **not CI** (codim 3) | N_16(8): Phi non-cyclotomic, irreducible deg 16 |
| (2,4,9), (2,5,8), (2,3,12) | 5, 5, 6 gens | 5, 5, 9 relations | not CI | -- |

**Check against the six recorded cases** (d from the Fuchsian ring for the radical powers; for the other three there is no model, so d = max idx and only (B) and (D) apply):

| algebra | d_1, d_2 | (A) allows | recorded | K0: uniserials with (p0, sign) | K0 set = E-355 returning set |
|---|---|---|---|---|---|
| N_14(4) | 11, 12 | (11,2); (12,2)/(6,1) | (11,2)/(6,1) | 7 (11,+), 2 (6,-), 41 never | yes, 2/2 |
| N_14(6) | 11, 12 | same | (11,2)/(6,1) | 7 (11,+), 3 (6,-), 59 never | yes, 2/2 |
| N_15(3) | 16, 18 | (16,2)/(8,1); (18,2)/(9,1) | (8,1)/(9,1) | 8 (8,-), 2 (9,-), 32 never | yes, 2/2 |
| 050404400 | [8, 12] | -- | (8,2)/(6,1) | 4 (8,+), 1 (6,-) | yes, 2/2 |
| 040404000 | [8, 18] | -- | (9,1)/(4,1) | 4 (9,-), 2 (4,-) | yes, 2/2 |
| 45050400 | [7, 12] | -- | (7,2)/(6,1) | 3 (7,+), 3 (6,-) | yes, 2/2 |

The fit-free rule (D) reproduces all 12 recorded families as sets, not only as counts. It also reproduces the E-346 simple/projective returns: 10 of 28 at N_14(5), and 9 of 30 at N_15(3) and at N_15(8), with N_15(8)'s P3, P6, P10, P13 at shift 160 and S2, S5, S8, S11, S14 at 162. It gives 7 K0 orbits at the control N_11(4), as E-355 found. Under (A), the "never" uniserials of the three radical-power algebras are not periodic at any m, which is stronger than "not by m".

**Pre-registered predictions** (made before anyone runs these; (T) = theorem, (C) = conjecture D):

| algebra | prediction | a miss means |
|---|---|---|
| N_16(8) <2,3,11] | (T) 0 of 100 uniserials return, for every m; no (p, r) at all | a nu-code or Cartan bug (B is linear algebra) |
| N_15(7) (no Fuchsian model) | Phi^7 = -I on K0, all 84 uniserials have K0 period (7, -). (T) every return has 7 \| p and r ≡ p/7 (mod 2). (C) all 84 return at (7, r) with r odd; one slope, but >= 29 nu-orbits (29 K0 orbits) | (T) miss: code bug. (C) miss: rule D is false off the CI case. r itself is NOT predicted |
| N_14(5) <2,6,6] | (C) (5,1) on 2 uniserials (S2, S13; one orbit) and (12,2) on 17 uniserials in >= 3 orbits (K0 orbits of sizes 10, 2, 5); 41 never | >= 3 orbits refutes H-033's "one orbit per family"; any other slope refutes (A) |
| N_15(8) <2,3,10] | (C) (8,1) on 5 uniserials (1 orbit), (9,1) on 11 in >= 2 orbits (sizes 3, 8) | same |
| N_14(3) hyp. control | (C) (12,1) on 3 uniserials, (24,2) on 36; one slope 13/12 | shows that (p, r) is not the family label; slope is |

## Reproduction

```
timeout 10m .venv/bin/python workshop/rounds/142/theorist_fuchsian.py 30   # 7 s; output theorist_fuchsian.out
timeout 10m .venv/bin/python -c "import sys; sys.path.insert(0,'workshop/rounds/142'); from theorist_fuchsian import Fuchsian; g,D=Fuchsian((2,3,7)).presentation(42); print((2,3,7),'gens',g,'relations',D,'sum d - sum g =',sum(D)-sum(g))"   # 0.3 s; output theorist_237_deg42.out
```

## Prior record

E-339 (scholar r131) has the relation degrees 16 and 18 of R(2,3,10) from LdlP, and the Tate-Gulliksen non-FCY argument. (A) is its sharpening from "not FCY" to "exactly the slopes 1 + 2/d_i". scholar r131's table already lists N_16(8) as "non-cyclotomic". I found nothing in research/ on the K0 constraint (B), on (2,3,11) not being a CI, or on uniserial returns being read off K0 (grep "root of unity", "eigenvector", "Eisenbud", "support variet", "complete intersection"). The literature summary of 2112.15587 lists N_16(8) under "complete-intersection cases". Table 1 says R(2,3,11) is codim-3 Gorenstein, and the non-periodic Phi agrees, since a graded CI isolated singularity has a periodic Coxeter transformation (from memory, UNVERIFIED). That is either a misreading of LMR Thm 6.3(3) or a slip in LMR. scholar: please check the v2 LaTeX at l. 1402.

## Code changed

None. New script: `workshop/rounds/142/theorist_fuchsian.py` (own Cartan, Coxeter, Fuchsian-ring presentation, K0 periods and orbits). New output: `workshop/rounds/142/theorist_237_deg42.out` (revision).

## Next

- maverick / skeptic: run N_16(8) at any m (prediction 0 returns), N_15(7), N_14(5), N_15(8), and N_14(3) at m = 24 against the table above.
- H-033 should be restated. Scope it to codim-2 CI types (4 triples with a = 2, of which 3 are realised by LNAs). The claim becomes "at most two slopes 1 + 2/d_i", not "two orbits".
- scholar: LMR l. 1402 wording for N_16(8); a source for (W): graded support varieties over CI and the Eisenbud shift.
- theorist: prove that the relation degrees are the maximal cyclotomic indices (Hilbert series, Greuel-Hamm). Then the three non-radical algebras get d without a model.
