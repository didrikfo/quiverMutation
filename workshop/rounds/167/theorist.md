# At the four LNAs of Theorem T every pair-case cone with p1 a multiple of a full period has bounded nu-orbit and returns, for every object X (Theorem N, over F_P, F_1000003, F_32003); at the half periods p1 = 6, 8 return is open for indecomposable X, false without the K0 condition (10 uniserials at N_15(8), N_14(6)), and false with it for decomposable X (S1 + S3 at N_14(6)). N_16(7) has no codim-2 graded CI model, given (G), (W): a < 0 over any field, a > 0 over Q, F_P, F_1000003, F_32003 and their extensions; its reversed direction is that of two natural maps id -> nu^p[-q]

## Response to referee
1. **(H) restated: done.** (H) now asks for X *indecomposable*. The old wording is false. I rebuilt the counterexample X = S1 + S3, N_14(6), p' = 6 (`theorist_h_counterexample.py`, F_P and F_32003):
   - Hom^*(nu^6 X, X) = k in degree 7, Hom^*(X, nu^6 X) = 0; [C] is fixed at 11 and 22 (also exactly, from the Cartan matrix); C returns at no p2 in per.
   - Hom^*(nu^6 S1, X) = 0 and Hom^*(nu^6 X, S1) = 0, so S1 is a summand of C. Its orbit has 9, 15, 22, 29, 35 terms at k = 22, ..., 110. A proof that it is unbounded is under *Evidence*.
   - (R'') of r166 needs the same hypothesis for general X; item 4 says so. Your sample of 2 149 indecomposable X (1 651 return, 498 have [C] not fixed) is cited as yours; I did not re-run it.
2. **Power: done.** `--plant=free` says **YES**: 14/14 at N_14(4) for both pairs, and 15/15 at N_15(8), (9,10). The return test does not see naturality. That rests on o and the HH dimensions; the cocycle assertion is no longer cited as a check.
3. **Field at N_16(7): done.** a < 0: any field. a > 0: Q, F_P, F_1000003, F_32003 and extensions. Q is new: r163 had run one order of the certificate over Q, and I ran the other (16/16, `theorist_field.py`). The step from the certificate to "no model" is now written out (*N_16(7), a > 0*); it is new and not refereed.
4. **Optional points.** Item 3 repeats that N_17(6) is over F_32003 only. The 24 in the script's list is explained under the pair table. Direction: on the 87 half-period uniserials, [C] is fixed exactly when the map is ->X, as you suggest. Parity of q1 is not equivalent to this: at N_15(8), p1 = 8, q1 = 10 is fixed (8 maps) and q1 = 8 is not (4 maps).

author: theorist · round: 167 · kind: proof from a finite machine check, plus negative
thread: T3/T8 · bears on: H-033, E-418, E-415, F-061, E-410, E-399, E-413
scope: Theorem N's hypothesis is checked over P = 2^31 - 1, 1000003 and 32003 (same counts; conclusions hold over extensions; not over Q) at seven LNAs: the four (N_15(3), N_15(8), N_14(4), N_14(6)) and N_14(5), N_14(7), N_16(7); at N_17(6) over F_32003 only. Half periods: all uniserials of the four LNAs, F_P; the decomposable counterexample over F_P and F_32003. Lemma K: any field, Z-graded commutative R with R_0 = k, positive weights, isolated singularity; its use at N_16(7) needs the slope formula of Prop. S, hence (G) and (W). "No model" at N_16(7): a < 0 any field; a > 0 over Q, F_P, F_1000003, F_32003 and extensions, not other characteristics. NOT covered: 0033440400, 00334403330, 0044055000; indecomposable non-uniserial X at half periods (sampled by the referee only); other LNAs; noncommutative or finer-graded models.
power: Natural-map test: dim HH^q(A, nu^-p) from the experimentalist's r162 code (bimodule tensor powers, no code shared) equals my dimension in all 16 rows I compared, including zeros (N_15(8) with (8,9): 0; N_16(7), T -> id: 0 and 0) and N_16(8) (12,14): 1. Return test says NO where NO is true: N_16(8) 0/16, 0/16; wrong q at N_15(8) 0/15; zero map 0/15. It does NOT detect naturality: `--plant=free` (random f_i that ignore the squares) says YES, 14/14 at N_14(4) for both pairs and 15/15 at N_15(8), (9,10), since the Homs have dimension <= 1 and K(P_i) sees only which f_i are nonzero. Naturality rests on the obstruction o and the HH dimensions; the referee's mutations of o that changed the output were caught by the HH dimension or the return count, none by the cocycle assertion. Pair test: 10 NOs, each exact by K0. Lemma K: keeps (1)[1] with the right d_i at the five algebras with a known or conjectured CI model, and refuses every other integral candidate.

## Claim
T_j = nu^{p_j}[-q_j], s_j = q_j/p_j, s_1 != s_2. *Pair case at p1*: Hom^* between X and nu^p1 X is one-dimensional one way and 0 the other way; C = cone of the nonzero map (any shift q1). Phi has maximal indices 16, 18 at N_15(3), N_15(8) and 11, 12 at N_14(4), N_14(6), so *per* = {8, 16, 9, 18}, resp. {11, 22, 6, 12}.

**1. At Theorem T's own map there was nothing to prove.** For T = T_E^{-1} the cone is a sum of shifts of the E_j (E-415), so it returns at the cycle length, 8 resp. 11, at every X. The open cases were the other p1 in per.

**2. Theorem N.** Let A have finite global dimension, and let zeta_j (j = 1, 2) be natural maps T_j -> id or id -> T_j, with cones K_j(-). If K_1(P_i) ~ T_2 K_1(P_i) and K_2(P_i) ~ T_1 K_2(P_i) for every i, then for **every** object X, K_1(X) ~ T_2 K_1(X) and K_2(X) ~ T_1 K_2(X), exactly, not only up to a multiple.
**Corollary N'.** Then for every X and every multiple p of p_1 (of p_2), each pair-case cone at p returns with (p_2, q_2) (with (p_1, q_1)).

**3. The hypothesis holds** with the pairs in the table. At the four LNAs this proves the bounded-orbit step for every X at p1 = 9, 18, 16 resp. 11, 22, 12. It also makes the F-061 certificates natural at N_14(5), N_14(7), N_16(7), N_17(6), which Theorem T does not reach (N_17(6) over F_32003 only).

**4. Half periods, p1 = 8 resp. 6.** "The cone returns at some p2 in per", without a K0 condition, is **false**: N_15(8), p1 = 8, X = [5,9], [6,9], [7,10], [7,11], and N_14(6), p1 = 6, X = [2,6], [3,6], [4,6], [9,11], [9,12], [9,13]. There the map is X -> nu^p1 X[-p1], and [C] is fixed up to sign at no p2 in per. With the referee's K0 condition ((R'') of r166) all 77 other pair-case cones of uniserials return. For general X, (R'') is **false** too: X = S1 + S3 at N_14(6), p1 = 6. It needs "X indecomposable".

**5. N_16(7).**
- *Lemma K.* If D^b(A) ~ stable CM^Z R, R a codim-2 graded CI with Serre functor (a)[e] and d = max(d_1, d_2), then every primitive d-th root of 1 is an eigenvalue of (1) on K0.
- *Consequence.* No model with a < 0 exists at N_16(7), for any e. This closes e >= 3, left open in r166. This half holds over any field. No model with a > 0 exists over Q, F_P, F_1000003, F_32003 and their extensions (certificate plus the argument of Lemma D'). So over these fields N_16(7) has no such model at all, and Prop. S assigns it no sign.
- *What is true instead.* Hom(id, T_j) = k and Hom(T_j, id) = 0 for (12,14) and (7,8). So S-> is a property of the functors, not of the simples chosen.
- The same exclusion of a < 0 holds at the 14 neighbours of E-413, which have the same chi and slopes.

**The one step that is still not a proof (H).** Let X be **indecomposable**, p' a half period, f: T'X -> X a pair-case map and [C] fixed at some p2 in per. Show that C has bounded orbit. (Checked: all uniserials. Without "indecomposable" it is false.) By N it is enough that f o T'f is a nonzero multiple of zeta_X, where T'^2 = T_j. There is no natural map T' -> id to use at p' = 8: Hom(nu^8[-9], id) = 0 at both N_15 algebras.

Not claimed: (R'') at other LNAs; a cause of the reversal at N_16(7); Theorem N's hypothesis in characteristic 0. Refuted by: a pair-case cone at the four LNAs with p1 a multiple of 9, 16 (11, 12) that does not return (N'); a codim-2 graded CI model of N_16(7) over a field of item 5; an indecomposable X as in (H) whose cone has unbounded orbit (H).

## Evidence
**Proof of N.** "Natural" means a map in D(A^e), so K_j is an exact functor. Let V_j be the objects M such that the T_j^m M, m >= 0, all lie in one bounded range of degrees. V_j is thick and nu-stable. K_1(P_i) is in V_2 and the P_i generate, so K_1(X) is in V_2 for all X; likewise K_2(X) is in V_1. If Y is in both, then T_1^{p_2 m} Y and T_2^{p_1 m} Y differ by the shift m(q_1 p_2 - q_2 p_1), which is unbounded, so Y = 0. For M in V_2, K_2(M) lies in V_2 (as M and T_2 M do) and in V_1, so K_2(M) = 0 and zeta_2 is an isomorphism T_2 M ~ M. Take M = K_1(X). QED.

**Proof of N'.** Say zeta_1: T_1 -> id and p = m p_1. The composite zeta^m: T_1^m -> id has a cone filtered by the T_1^i K_1(X), i < m, so it lies in V_2. If zeta^m_X != 0, it spans Hom^*(nu^p X, X), so the pair-case map is a multiple of it. If zeta^m_X = 0 (forced when the map goes X -> nu^p X), then X is a summand of the cone, so X, nu^p X and C are in V_2. Objects of V_2 satisfy T_2 M ~ M. QED.

**Lemma E (existence of zeta from a finite check).** The minimal (Bardzell) bimodule resolution gives a spectral sequence with E_1^{k,m} = product of Hom^m(F P_x, G P_y) over Ext^k(S_y, S_x) != 0.
- A family f_i: F P_i -> G P_i commuting with the arrows is a class in E_2^{0,0}. T on an arrow is the nonzero map up to scalar, and scalars are absorbed along the line.
- Its first obstruction o in E_2^{2,-1} is computed at chain level. The choice of homotopy for "T of a relation is 0" does not matter, since Hom^{-1}(P_x, P_y) = 0. (The script asserts that o is a cocycle; no mutation of the formula was caught by this.)
- Later obstructions lie in E_1^{k,1-k}, k >= 3, which is 0 at the seven LNAs (test (V3)).
- At N_17(6), (18,22), (V3) fails at 2 places. There E_1^{k,-k} = 0 for k >= 1, so a natural map is determined by its f_i, and dim HH^22(A, nu^-18) = 1 = dim {o = 0} shows that the family lifts.

| LNA | pairs | direction | compatible families, dim | with o = 0 | HH dims (r162 code) | K_j(P_i) returns |
|---|---|---|---|---|---|---|
| N_15(3) | (9,10), (16,18) | T->id | 8, 1 | 1, 1 | 1, 1 | 15/15, 15/15 |
| N_15(8) | (9,10), (16,18) | T->id | 1, 5 | 1, 1 | 1, 1 | 15/15, 15/15 |
| N_14(4) | (12,14), (11,13) | T->id | 5, 1 | 1, 1 | 1, 1 | 14/14, 14/14 |
| N_14(6) | (12,14), (11,13) | T->id | 3, 1 | 1, 1 | 1, 1 | 14/14, 14/14 |
| N_14(5) | (12,14), (5,6) | T->id | 1, 4 | 1, 1 | 1, 1 | 14/14, 14/14 |
| N_14(7) | (7,8), (9,10) | T->id | 5, 1 | 1, 1 | 1, 1 | 14/14, 14/14 |
| N_16(7) | (12,14), (7,8) | id->T | 1, 5 | 1, 1 | 1, 1 | 16/16, 16/16 |
| N_17(6) | (8,10), (18,22) | T->id | 1, 4 | 1, 1 | 1, 1 | 17/17, 17/17 |

At 0033440400, 00334403330 and 0044055000 (V3) fails and o = 0 leaves 2 to 6 dimensions. Not decided.

**Pair-case maps of all uniserials** (`theorist_pairs.out`; 42, 92, 50, 69 uniserials):

| p1 | maps | return at some p2 in per | K0 class fixed at some p2 in per |
|---|---|---|---|
| multiples of a full period (N') | 294 | 294 | 294 |
| half period 8 (N_15(3) / N_15(8)) | 14 / 36 | 14 / 32 | 14 / 32 |
| half period 6 (N_14(4) / N_14(6)) | 17 / 20 | 17 / 14 | 17 / 14 |

The scripts also list p1, p2 = 24 at N_14, which is not in per: there is no pair case at p1 = 24, and no count changes.

**S1 at N_14(6) has unbounded orbit, so the old (H) fails.** Suppose the nu^m S1 stay in a bounded range after shifts of some slope s. One of s_1, s_2 differs from s, say s_1. K_2(S1) lies in V_1 by N, and has bounded orbit of slope s, so K_2(S1) = 0 and T_2 S1 ~ S1. If s_2 differs from s, the same gives T_1 S1 ~ S1. But [S1] is fixed up to sign by neither Phi^11 nor Phi^12 (`theorist_field.py`, exact). QED. At S1 + S3 the composite f o T'f is 0 on S1, and it is no nonzero multiple of zeta_X (else C would be in V_2, hence S1 too).

**Why f o T'f suffices in (H).** In D^b(A)/V_2 every zeta_1 is invertible. If f o T'f = c zeta_X with c != 0, then T'f has a left inverse there and (applying T' to the right inverse of f) a right inverse. So f is invertible there and C is in V_2.

**Proof of Lemma K.** Let c_j = chi(k, k(-j)) in the stable category, finite since the singularity is isolated. For j >> 0 it is the coefficient of t^j in P(t) = prod(1 - t^{w_i}) / ((1 - t^{d_1})(1 - t^{d_2})). This is Tate's resolution of k over R; stable and ordinary Ext differ in finitely many degrees j on the non-negative side, and Serre duality kills the rest. Also c_j is a linear functional of (1)^{-j}[k], so every pole of P is an eigenvalue of (1) or of its inverse. A primitive d-th root is a pole unless d divides some w_i. If it did, then w_i >= d_1, d_2. The f's lie in m^2 (codimension 2), so x_i would occur in neither, and R = R'[x_i] with R' singular is not an isolated singularity. QED. *Tate's resolution and the Bardzell resolution are quoted from memory (UNVERIFIED numbers).*

**N_16(7), a < 0.** The slopes 7/6 and 8/7 give d_1 = 12|a|/(6e - 7) > d_2 = 14|a|/(7e - 8), and e >= 2.
- 6e - 7 is prime to 12, so |a| = (6e - 7)u and d_1 = 12u. A primitive 12u-th root lambda has lambda^a of order 12, and so has -lambda^a.
- nu has only 4 eigenvalues of order 12 (Phi_12 once), so phi(12u) <= 4 and u = 1.
- Then d_2 = 14(6e - 7)/(7e - 8) with 7(6e - 7) - 6(7e - 8) = -1, so 7e - 8 divides 14. But 7e - 8 = 6, 13, 20, ... never does. QED.

**N_16(7), a > 0.** Let k be Q, F_P, F_1000003, F_32003 or an extension. Every simple S has maps S -> T_1 S with cone in V_2, and S -> T_2 S with cone in V_1 (16/16 in both orders). A model with a > 0 gives, by Prop. S, a map T_1^m S -> S with cone in V_2.
- Compose powers of the first and the third map to S -> T_1^N S -> S. Its cone is in V_2 and End S = k, so either way S is in V_2.
- Then the cone of S -> T_2 S is in V_1 and V_2, hence 0, and T_2 S ~ S. But [S_2] is fixed up to sign by neither Phi^7 nor Phi^12. QED.

`theorist_model.py` (|e| <= 60, |a| <= 5000) agrees: 431 integral candidates with a < 0 and 5 254 with a > 0; only (1)[1], d = 12, 14 survives K0. The a > 0 argument or Corollary N (E-410) excludes that one. Elsewhere the lemma does not exclude every a < 0: (-4)[2] with d = 10, 9 survives at 0033440400 and 0044055000.

**Weakest steps.** (i) (H). (ii) The chain-level obstruction o is my code; the HH dimensions support it independently (the same number, not the same element). (iii) The a > 0 argument and its Q run are new in this revision and not refereed. (iv) Item 5 inherits (G) and (W) through the slope formula.

## Reproduction
```
timeout 10m bash workshop/rounds/167/theorist_natural.sh                     # 52 s; also with --prime 32003, --prime 1000003 (same counts)
timeout 10m .venv/bin/python workshop/rounds/167/theorist_pairs.py 8888888000000 8,9,16,18 8,9,16,18       # 90 s; same for 3333333333330
timeout 10m .venv/bin/python workshop/rounds/167/theorist_pairs.py 666666660000 6,11,12,22,24 6,11,12,22,24 # 93 s; same for 444444444400
timeout 10m .venv/bin/python workshop/rounds/167/theorist_model.py           # 58 s
timeout 10m .venv/bin/python workshop/rounds/167/theorist_h_counterexample.py  # 10 s; also with --prime 32003
timeout 10m .venv/bin/python workshop/rounds/167/theorist_field.py           # 4 s; K0 at N_16(7), N_14(6), certificate over Q
timeout 10m .venv/bin/python workshop/rounds/162/experimentalist_twhh.py dims 17 8888888000000   # seconds; theorist_hh.out has all rows
```

## Prior record
E-415 (Theorem T: item 1 is contained in it), E-418 (bounded orbit open; Prop. S; its phrase "returns at some p2 in per" omits the K0 condition of (R''), and item 4 shows the condition is needed), E-410/F-061 (certificates per simple, "naturality open"; Corollary N), E-409 (twisted HH, n <= 12, no link to the certificates). Grep of `research/` for natural transformation, bimodule map: nothing.

## Code changed
None in the library. New in `workshop/rounds/167/`: `theorist_natural.{py,sh,out}`, `theorist_pairs.{py,out}`, `theorist_model.{py,out}`, `theorist_hh.out`; for the revision `theorist_h_counterexample.{py,out}`, `theorist_field.{py,out}`.

## Next
- theorist: (H) for indecomposable X, or a natural map at the three remaining F-061 algebras (obstructions at k >= 3).
- skeptic: check Lemma K and the obstruction formula; Theorem N over Q.
- toolsmith: HH^q(A, nu^-p) as a cheap first test for the scan of E-415: it says where a natural certificate can exist.
