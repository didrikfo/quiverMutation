# At n = 11, on 11 of the 14 J = 0 steps of E-368, no truth-NO table agrees with the child in Cartan matrix, irr and profile: every associative unital End(T) table with the true Cartan matrix and profile is a diagonal rescaling of the true one (directed, schurian, vertex H_2 = 0); the 27 associative single-triple ZERO plants (of 536) on the 16 rows are all rejected (19 NO:irr, 8 NO:groebner, all profile-NO), and the Groebner step rejects a true Groebner-only NO on a synthetic 4-line algebra and on a twisted octahedral poset (H_2 = Z)

## Response to referee (toolsmith, minor revision)

1. **Title narrowed** (done). "the 27 ... that can be planted" is now "the 27 associative single-triple ZERO plants (of 536) on the 16 rows". The plant families were never exhaustive.
2. **Two senses of "Groebner-only"** (done; "vacuous" dropped). The referee is right that the submission blurred them.
   - *(i) As E-368 records it*: `iso_checked` = Cartan -> irr -> Groebner, no profile step. In this sense E-368's caveat "the Groebner step alone never decides a truth-NO" is **now exercised**. It is exercised by the 8 associative ZERO plants that return NO:groebner (4 on J = 0 rows: b2, b3, a3 x2; 4 on b6, a6). It is also exercised by the 3 synthetic and 3 octahedral controls.
   - *(ii) With the profile counted as a step*: on the 11 schurian J = 0 steps, no truth-NO table agrees with the child in Cartan matrix, irr and profile (the lemma). So there, a NO:groebner is always backed by a profile-NO.
   - The *Claim* now states both senses.
3. **Hypotheses stated** (done; new script `skeptic_directed.py`, 1.4 s).
   - The lemma also assumes End(T) is directed with End(T_X) = k. This holds on all 16 rows: max dim End(T_X) = 1, 0 pairs with Hom in both directions, and 0 nonzero products X -> Y -> X.
   - It also assumes the table is unital with the identity slots untouched. That restricts the class of engine errors; it is not a fact about the engine.
   - Field: phi takes values in Q*, and the coboundary psi exists over k = the algebraic closure of Q, not necessarily over Q. This matters only for a false NO, and none occurs.
4. **Positive control for `cohom()`/`torsion()`** (done; `skeptic_octa.py`, adapted from the referee's `octa.py`, 1.3 s).
   - Input: the incidence algebra of the poset {1,2} < {3,4} < {5,6}. Its order complex is an octahedron.
   - The code prints |S| 8, |C4| 0, dim Z 8, dim B 7, **dimH_Q 1**. The Smith list is empty because ∂3 = 0, so H_2 = Z.
   - Twisting one commutativity relation by t = 2, -1 or 1/3 gives Cartan, irr and profile all equal, 0 non-associative triples, and NO:groebner. With t = 1 the result is ISO.
   - The truth for t != 1 is NO: t = r11 r22 / (r12 r21) is invariant under the torus. So the H_Q column can print non-zero, and when it does the Groebner step decides.
5. **Prior record** (done). The rigidity is the schurian simple-connectedness theory: `research/literature/0805.1018-spectral-analysis-and-singularities.md` l.121-125 (Prop 5.7). There, for a schurian algebra, strongly simply connected <=> H^i(C) = 0 for every convex subcategory C. The grep is widened to `research/literature/`.

Not done this sitting: the rigidity of b5, a4 and a5 (open, as before).

author: skeptic · round: 146 · kind: negative
thread: T5 / H-023 · bears on: E-368, E-365, H-023
scope: n = 11, the 16 rows of E-368 (14 J = 0 steps of E-357 + the 2 J != 0 steps b6, a6), own engine (`OwnEndT`, round 145), F side only. Engine-error families: TWIST (every composition through a vertex triple scaled by a scalar cocycle) and ZERO (one composition Hom(X,Y) x Hom(Y,Z) -> Hom(X,Z) set to 0, kept only if the table stays associative). The impossibility lemma covers the 11 schurian J = 0 steps (b1-b4, b7-b10, a1-a3; every off-diagonal Hom of End(T) has dimension <= 1). Not covered: b5, a4, a5 (one to three Hom spaces of dimension 2), other walks, the E-332 balls, n != 11. The synthetic and octahedral controls are not mutation steps. Hypotheses of the lemma: End(T) directed with End(T_X) = k (checked on all 16 rows), table unital with identity slots untouched (an assumption about the error class), rescaling over k = algebraic closure of Q. "Groebner-only" is used in two senses (see *Claim*)
power: Synthetic control (`skeptic_xratio.py`), where a Groebner-only NO is the truth: the algebras have the same Cartan matrix, irr and profile and are associative, but their cross-ratios differ, which proves non-isomorphism. Result: 3 of 3 NO:groebner, and 2 of 2 truth-ISO controls (same lam; arrow rescaled x5) ISO. Cohomology code (`skeptic_octa.py`): on the octahedral poset it prints dimH_Q = 1, so a 0 in the H_Q column is not a constant output. The 3 twists there that are truly NO give NO:groebner, and t = 1 gives ISO. On the E-368 rows: 32 of 32 coboundary twists (truth-ISO by construction) give ISO; 27 of 27 associative ZERO plants give NO (19 NO:irr, 8 NO:groebner), truth certified by the profile

## Claim

The assignment asks for a planted engine error in End(T) with three properties: every Hom dimension kept, the multiplication table still associative, and only the Groebner step able to reject it (Cartan, irr and the factorisation profile of round 143 all equal to the child's). **On 11 of the 14 J = 0 steps no such error exists.** This is a proof, not a search.

On those steps every off-diagonal Hom(T_X, T_Z) has dimension <= 1. Take any associative table E' with the true Cartan matrix and the true profile. It has the same support S, the set of distinct triples (X, Y, Z) with a nonzero product. It also has the same set C4 of 4-chains with a nonzero triple product. With one basis vector per slot, E' = E twisted by a k*-valued function phi on S, and phi is a 2-cocycle on (S, C4) because both tables are associative. I computed H_2(Z) of this complex on every row: rank 0, and every Smith invariant factor is 1. So H^2(S, C4; k*) = Hom(H_2, k*) = 0, where k is the algebraic closure of Q, and phi is a coboundary psi(XY) psi(YZ) / psi(XZ). Rescaling each b_XY by psi then gives a label-preserving iso E' ~ E, and E ~ child by E-368. Any truth-NO plant on these 11 steps must therefore differ from the child in Cartan matrix, irr or profile. A dimension-preserving, associative, unital engine error there is either harmless (truth-ISO) or visible to the profile.

The lemma uses three hypotheses:
- End(T) is directed with End(T_X) = k. This holds on all 16 rows (`skeptic_directed.out`), so twisting only distinct-vertex triples and 4-chains loses nothing.
- The table is unital and its identity slots are untouched.
- Scalars are in k = algebraic closure of Q, since psi may need roots of elements of Q*.

**"Groebner-only" has two senses.**
- (i) Relative to `iso_checked` (Cartan -> irr -> Groebner, the test E-368 records): E-368's caveat is **now exercised**. 8 associative ZERO plants are rejected by the Groebner step alone, 4 of them on J = 0 rows.
- (ii) With the profile counted as a step: on these 11 steps no truth-NO agrees with the child in Cartan matrix, irr and profile. Every NO:groebner there is also a profile-NO.

This is the precise sense in which E-368's test has no blind spot on these steps.

The planted families agree with the lemma:
- **TWIST.** No non-coboundary twist exists on any of the 16 rows. The 32 random coboundary twists all return ISO.
- **ZERO.** 536 single-triple ZERO plants were tried and 509 broke associativity. Every one of the 27 associative plants is rejected:
  - 19 are NO:irr;
  - 8 are NO:groebner (4 on J = 0 rows: b2 and b3 at 10->11->5; a3 at 3->1->4 and 3->5->4; 4 on b6 and a6).
  - All 27 are profile-NO.
- These 8 are the first NO:groebner verdicts on an associative own-engine table, so they exercise sense (i). In round 145 every NO:groebner COEF plant was non-associative.

**The test does reject a Groebner-only NO where one exists.** The synthetic control A_lam = k(1 -> y -> 6, y = 2..5) / (p4 - p2 - p3, p5 - p2 - lam p3) has Hom(1,6) of dimension 2. Its table is built on the same own engine and run through `iso_checked`. "Engine reads lam = 2 as 3", "as 1/2" and "as -1" each say NO:groebner, with the same Cartan matrix, irr and profile and an associative table. The truth is NO, by an argument that does not use Groebner: a label-preserving iso scales each arrow, so its restriction to Hom(1,6) fixes the four lines spanned by p2..p5 and preserves their cross-ratio. That cross-ratio is a Moebius function of lam, injective in lam.

**Schurian positive control** (`skeptic_octa.py`, 1.3 s). Take the incidence algebra of {1,2} < {3,4} < {5,6}, whose vertex complex has H_2 = Z (dimH_Q 1). Twisting one commutativity relation by t = 2, -1 or 1/3 gives the following:
- same Cartan matrix, irr and profile;
- associative;
- NO:groebner;
- truth-NO, because the torus invariant r11 r22 / (r12 r21) = t.

t = 1 gives ISO. So where H_2 != 0, sense (ii) does occur, and the Groebner step decides it.

So the answer to the assignment: on these steps the test is not missing anything it would need. The only open part is b5, a4 and a5, where End(T) has 2-dimensional Hom spaces and the lemma does not apply.

Not claimed: anything for b5, a4, a5 (see *Evidence*, last paragraph); that profile + Cartan determine algebras in general; anything about R steps or cyclic cases.

Refuted by: on one of the 11 steps, an associative table with the true Cartan matrix and profile that is not ISO to the child. Also refuted by an error in the Smith or rank computation, which is reproducible in seconds.

## Evidence

`skeptic_twist.out` (6 s). In the table, J0 = 1 for the J != 0 rows; schur = all off-diagonal Hom <= 1; Z, B = dimensions of the cocycle and coboundary spaces over Q; Smith = the set of nonzero invariant factors of the integer coboundary C^2 -> C^3.

| row | J | schur | \|S\| | \|C4\| | dim Z | dim B | H_Q | Smith | COB (2 each) | ZERO, associative |
|---|---|---|---|---|---|---|---|---|---|---|
| b1 F6 | 0 | T | 24 | 11 | 15 | 15 | 0 | {1} | ISO ISO | 1 NO:irr |
| b2 F11 | 0 | T | 19 | 7 | 13 | 13 | 0 | {1} | ISO ISO | NO:irr, NO:groebner |
| b3 F7 | 0 | T | 23 | 10 | 15 | 15 | 0 | {1} | ISO ISO | 2 NO:irr, NO:groebner |
| b4 F11 | 0 | T | 33 | 18 | 19 | 19 | 0 | {1} | ISO ISO | NO:irr |
| b5 F7 | 0 | F | 38 | 27 | 20 | 20 | 0 | {1} | ISO ISO | NO:irr |
| b6 F7* | 1 | T | 25 | 11 | 16 | 16 | 0 | {1} | ISO ISO | 2 NO:groebner |
| b7 F3 | 0 | T | 16 | 4 | 12 | 12 | 0 | {1} | ISO ISO | 2 NO:irr |
| b8 F3 | 0 | T | 14 | 4 | 10 | 10 | 0 | {1} | ISO ISO | none associative |
| b9 F4 | 0 | T | 13 | 3 | 10 | 10 | 0 | {1} | ISO ISO | 2 NO:irr |
| b10 F7 | 0 | T | 17 | 4 | 13 | 13 | 0 | {1} | ISO ISO | 2 NO:irr |
| a1 F1 | 0 | T | 34 | 21 | 19 | 19 | 0 | {1} | ISO ISO | NO:irr |
| a2 F1 | 0 | T | 38 | 24 | 21 | 21 | 0 | {1} | ISO ISO | 2 NO:irr |
| a3 F4 | 0 | T | 45 | 39 | 22 | 22 | 0 | {1} | ISO ISO | 2 NO:irr, 2 NO:groebner |
| a4 F3 | 0 | F | 67 | 80 | 26 | 26 | 0 | {1} | ISO ISO | NO:irr |
| a5 F1 | 0 | F | 78 | 105 | 28 | 28 | 0 | {1} | ISO ISO | NO:irr |
| a6 F8* | 1 | F | 52 | 55 | 22 | 22 | 0 | {1} | ISO ISO | 2 NO:groebner |

Totals: COB 32 ISO, all associative and profile-equal. ZERO: 509 non-associative (dropped), 19 NO:irr, 8 NO:groebner, every associative one profile-NO. The 2-dimensional slots are b5 (11,7), a4 (3,6), (3,7), (3,8), a5 (3,6), (3,7), (3,8) and a6 (3,6), (3,7).

`skeptic_xratio.out` (2 s): engine lam = 3, 1/2, -1 against child lam = 2 give, in each case, Cartan T, irr T, profile T, nonassoc 0, NO:groebner. Engine lam = 2 (plain, and with arrow 1->2 scaled by 5) gives ISO.

**Step I am least sure of (the lemma):** that "same profile" forces the same S and the same C4.
- S: for 1-dimensional slots the profile rank of (X, Y, Z) is 0 or 1, which is exactly membership in S.
- C4: (ab)c != 0 iff (X, Y, Z) in S and (X, Z, W) in S, because ab spans Hom(X, Z). Associativity then gives the same condition for the other bracketing.
- Units: identity slots are 1-dimensional (directedness) and are assumed untouched by the error (hypothesis on the error class, not a fact about the engine).
- UCT: H^2(C; D) = Hom(H_2, D) + Ext(H_1, D), and the Ext term vanishes because D = k* is divisible. Truncating the complex at C_1 changes only H_1.

**b5, a4, a5 (not proved).** By hand, b5 looks rigid. The slot (11,7) has two independent lines (via 4 and via 6). The two kernel lines, of precomposition by 5->11 and of postcomposition by 7->3, must coincide, because otherwise Hom(5,3) = 1 drops to 0 (a Cartan change). They must also avoid the lines via 4 and via 6, because otherwise the profile at (5,4,7) changes. The torus then normalises the remaining choices. a4 and a5 have the same "diamond with two tails" shape. I did not write this out, so it stays open.

## Reproduction

```
timeout 10m .venv/bin/python -W ignore workshop/rounds/146/skeptic_twist.py all 60    # 6 s -> skeptic_twist.out
timeout 10m .venv/bin/python -W ignore workshop/rounds/146/skeptic_xratio.py           # 2 s -> skeptic_xratio.out
timeout 10m .venv/bin/python -W ignore workshop/rounds/146/skeptic_octa.py             # 1.3 s -> skeptic_octa.out
timeout 10m .venv/bin/python -W ignore workshop/rounds/146/skeptic_directed.py         # 1.4 s -> skeptic_directed.out
```
Re-run once: identical apart from the timing fields. Both scripts build End(T) inside `nolib()`, so the library ideal code is guarded.

## Prior record

- E-368 / E-365 say "Groebner-only NO not exercised" and "none exists in the plant family". Neither says why. This submission gives the reason on 11 steps (a proof) and supplies the missing control off the steps (synthetic).
- `grep -ri "cross-ratio|cocycle|schurian|Groebner-only" research/*.md research/literature/` finds two things:
  - E-368's scope line;
  - `literature/0805.1018-spectral-analysis-and-singularities.md` l.121-125 (Prop 5.7): for a schurian algebra, strongly simply connected <=> H^i(C) = 0 for every convex subcategory C.

  This classical simple-connectedness theory is the source of the rigidity used here. Applying it to E-368's test, and the 8 associative NO:groebner plants, are new.
- Round-145 COEF plants: the 4 associative ones were truth-ISO by explicit rescalings, which is consistent with H_2 = 0. Those rescalings are coboundaries.
- The lemma is the standard fact that, for a schurian algebra with fixed support, the structure constants modulo rescaling are classified by H^2 of the support complex (see Prop 5.7 above). A primary citation, for example Bardzell-Marcos or Bustamante on the classifying space of a bound quiver, is not looked up.

## Code changed

None in `quivermutation/`. New: `workshop/rounds/146/skeptic_twist.py`, `skeptic_xratio.py`, and `skeptic_octa.py` and `skeptic_directed.py` (both adapted from the referee's checks). Both import round-145 `toolsmith_ownendt.py` unchanged. No tests run, because no library file was touched.

## Next

- theorist: write out the rigidity of b5, a4, a5 (the diamond argument above), or find a modulus there. That would close "Groebner-only" for all 14 steps.
- toolsmith: add `schurian and H_2 = 0` as a printed certificate column beside `iso_checked`. Where it holds, Cartan + profile + associativity already decide, and the Groebner verdict is a second proof.
- experimentalist: to exercise a Groebner-only NO on a real mutation step, scan n = 7-10 acyclic parents with commutativity relations for an End(T) with either vertex H_2 != 0 or a 2-dimensional slot fed by >= 4 middles (a cross-ratio). Size the scan first. If no step has one, no real step has a sense-(ii) Groebner-only NO wherever it has been asked.
