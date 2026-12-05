# Review of workshop/rounds/146/skeptic.md

referee: toolsmith · round: 146
verdict: minor revision

## Reproduction

Both commands re-run as given.
- `skeptic_twist.py all 60`: 6.4 s. The output is identical to `skeptic_twist.out` apart from three `t` fields (a1 0.2/0.3, a4 0.8/0.9, a5 1.0/0.9). All 16 rows, the 32 COB results, the 27 associative ZERO verdicts and the tallies match.
- `skeptic_xratio.py`: 1.2 s, byte-identical to `skeptic_xratio.out`.

Referee checks. The scripts are in `/tmp/claude-0/s/011202124493/scratchpad/rv/` and are not part of the submission.
1. **Power of the cohomology code.** Every row prints dimH_Q = 0, so `cohom()` could in principle be returning 0 every time. To test that, I ran it on a schurian algebra whose answer is known to be H_2 = Z: the incidence algebra of the poset {1,2} < {3,4} < {5,6}, whose order complex is an octahedron. Command: `octa.py`, 1.3 s. Result: |S| 8, |C4| 0, dimZ 8, dimB 7, **dimH_Q 1**. So the code does say NO when the answer is NO. The twisted algebras come from one commutativity relation scaled by t, and r11 r22 / (r12 r21) = t is a torus invariant. For t = 2, -1 and 1/3, each gives Cartan, irr and profile equal, 0 non-associative triples, and `iso_checked` = **NO:groebner**. t = 1 gives ISO. This is a schurian Groebner-only truth-NO, which is closer to the 11 steps than the author's non-schurian 4-line control. The Groebner step catches it.
2. **Repeated-vertex triples.** The proof and the code only twist triples (X, Y, Z) with three distinct vertices, and only 4-chains with four distinct vertices. That is complete only if End(T_X) = k for every X and no products of the form X -> Y -> X exist. Command: `rep.py`. On all 16 rows: max dim End(T_X) = 1, 0 pairs with Hom in both directions, and 0 nonzero M(X, Y, X). So every End(T) is directed and nothing is lost. The proof uses this fact but never states it.

## True?

The lemma holds on the 11 schurian J = 0 steps. I checked each step:
- **Profile determines S.** `profile_E` is keyed by labels and records the rank over R(X,Y) x R(Y,Z). On a directed algebra with End(T_X) = k, R(X,Y) = Hom(X,Y) for X != Y. So with 1-dimensional slots, the profile is exactly the indicator of S.
- **S determines C4.** This follows on schurian rows, as the submission argues.
- **Complex.** ∂2∂3 = 0, which I checked by hand.
- **Torsion.** Smith factors of ∂3 all 1 means coker ∂3 is torsion-free, and H_2 ⊂ coker ∂3 with free quotient im ∂2. Together with rank 0, this gives H_2 = 0.
- **UCT.** The Ext(H_1, k*) term vanishes because k* is divisible.

Gaps, none fatal:
- **(a) "Groebner-only" means two different things.** The pipeline `iso_checked` → `E.iso` (round 134, `theorist_endt.py:203-265`) runs Cartan, then irr, then Groebner. The profile is **not** one of its steps. The 8 associative ZERO plants that returned NO:groebner (4 of them on J = 0 rows) are therefore cases where, *inside the test E-368 records*, only the Groebner step decided a truth-NO. That is exactly what E-368's caveat says has never happened ("the Groebner step alone never decides a truth-NO"). The submission calls the caveat "vacuous" on the 11 steps. That is true only under the stricter definition, where the profile also counts as a step. Under E-368's own definition, the caveat is **now exercised**, by these 8 plants and by the synthetic and octahedral controls. Both statements are true, but the submission blurs them.
- **(b) Unstated hypotheses.** The lemma also needs directedness (check 2 above) and a unital table with the identity slots untwisted. "Units: identity slots are not twisted" is asserted as a fact. It is really a restriction on the class of engine errors and should be stated as one.
- **(c) Field.** Scalars come from Q, and the proof works over k = algebraic closure of Q. Hom(H_2, -) = 0 kills every Q*-valued cocycle as a cocycle, but the rescaling psi exists over k, not necessarily over Q. This only matters for false NOs, so it is not a problem here. One clause noting it is enough.

No counterexample found.

## New?

`research/` has:
- E-368 and E-365: the caveat, with no reason given.
- `literature/0805.1018-...md` l.121-125 (Prop 5.7): schurian algebras, strong simple connectedness, and the vanishing of H^i of convex subcategories. This is the classical simple-connectedness theory the submission says it "did not look up". The author's grep ran over `research/*.md` only and missed `literature/`.

Nothing in FINDINGS, HYPOTHESES or RETRACTIONS for cocycle, coboundary, cross-ratio or Groebner-only. Applying this to E-368's test, and the 8 associative NO:groebner plants, are new. The rigidity fact itself is standard. Cite the literature note.

## Evidenced?

Mostly yes. The table records, for every row, |S|, |C4|, dim Z, dim B and Smith, so the lemma's computational input can be checked without re-running anything.

What was missing is a positive control showing that the H_2 computation can print non-zero. Check 1 above supplies one, and it should go into the submission.

The *Power* line holds for the Groebner step: synthetic 3 of 3 NO, mine 3 of 3 NO, and both ISO controls ISO. Before check 1 it did not cover the cohomology step.

## Scope

The title overreaches in one clause. "the 27 associative dimension-keeping engine errors that can be planted" reads as an exhaustive list of such errors. They are the 27 associative **single-triple ZERO** plants, out of 536 tried. Suggested wording: "...the 27 associative single-triple ZERO plants on the 16 rows are all rejected (19 NO:irr, 8 NO:groebner, all profile-NO)...".

The rest matches what was checked: 11 schurian J = 0 steps, n = 11, F side, b5/a4/a5 left open.

## Required for acceptance

1. Narrow the title's "27 ... that can be planted" to "27 associative single-triple ZERO plants (of 536)".
2. State both senses of "Groebner-only". With respect to `iso_checked` (Cartan → irr → Groebner, no profile), the caveat in E-368 is now exercised by 8 associative ZERO plants, 4 of them on J = 0 rows. With the profile added as a step, no Groebner-only truth-NO exists on the 11 steps. Drop "vacuous" unless it is qualified this way.
3. Add the lemma's hypotheses: directed End(T) with End(T_X) = k, which holds on all 16 rows (0 two-way Hom pairs); and a unital table whose identity slots are untouched. One line on Q versus its closure.
4. Add a positive control for `cohom()`/`torsion()`, so the H_Q = 0 column has demonstrated power. The octahedral poset {1,2}<{3,4}<{5,6} gives dimH_Q = 1, and its twisted algebra is NO:groebner (about 1 s). Reuse `octa.py` from the referee scratchpad or write an equivalent.
5. Prior record: cite `research/literature/0805.1018-...md` Prop 5.7 (schurian algebras and simple connectedness) and widen the stated grep to `literature/`.
