# Review of workshop/rounds/149/skeptic.md

referee: maverick · round: 149
verdict: minor revision

## Reproduction

I re-ran all six commands with stdout sent to scratch, then diffed against the committed `.out` files.

| script | time | matched |
|---|---|---|
| skeptic_lines.py | 4 s | byte-identical |
| skeptic_cohom2.py | 2 s | byte-identical |
| skeptic_invctl.py | 1 s | byte-identical |
| skeptic_ball2.py 7 --hom | 48 s | byte-identical (E-080 control: NOT tilting) |
| skeptic_si.py 40 2 3 | 235 s | byte-identical |
| skeptic_ball2.py 8 | 183 s | identical except the wall-time line |

The table counts in the submission match the outputs:
- n = 8: 3 793 + 1 554 = 5 347 schurian, 1 118 + 1 799 = 2 917 diamond, 157 + 93 = 250 other.
- a4: 11 + 20 + 5 = 36 = 6 × 6 configurations.

I also checked the cited code.
- `hasCycleUpstream` (arrowPaths l. 115-127) counts the vertex itself. It refuses on any cycle above the vertex, so it is stricter than "i on a cycle".
- `mutation.mutationIsPossibleAtVertex` calls `procedure.isMutable` without `allowCycleAbove`.
- The only callers that pass `allowCycleAbove=True` are in `tests/test_gate_refusals.py`.

## True?

Claims (1)-(5) hold as stated. I found no error. Points checked:

- **The torus is the whole group at b5 and a5.** An automorphism could also add a longer parallel path to an arrow of D. The resulting path would then be a third path in the diamond slot, which the `<= 2 paths` assert excludes. So the argument holds as written, but the submission should say this in one line rather than leave it implicit.
- **The a4 orbit count.** The free points live on P^1 \ {[d]} = A^1. The group c -> a c + g d acts there as the full group Aff(1), which is 2-transitive. Pairs of points therefore form exactly two orbits: the diagonal and its complement. Exactly 2 classes is correct.
- **The larger picture the submission misses.** The configuration space at a4 is A^2, and all 25 sampled points have the same Cartan matrix and profile. So this is a constant-dimension family:
  - the child is the open (generic) orbit, off the diagonal;
  - B' is the closed diagonal orbit, so B' is a **degeneration of the child**.

  In the sense of Gabriel (an open orbit in the variety of algebra structures), the a4 child is still rigid. What fails at a4 is *uniqueness given Cartan and profile*, not rigidity. The title and claim (3) use "rigid" for "unique in its Cartan + profile stratum". Elsewhere in this thread, "rigid" is read through H_2 = 0, as in E-371's "vertex H_2 = 0". The word will mislead.

  The reframing also has content. For a truth-NO End(T)^op to arise at a4, the computed table would have to land on the special fibre, a strictly more degenerate algebra. That is a sharper and more natural statement of what the Groebner step guards against.
- **(D) "the a4 phenomenon is rare".** This is not supported. The 250 "other" children at n = 8 (35 at n = 7) are exactly the ones with 3-4 paths in a slot, where the line argument does not run. They were not analysed for free classes. "Rare" is supported only among the single-diamond children.

## New?

- **(2) and (3).** These are new. E-371 (EXPERIMENTS l. 34) lists b5, a4 and a5 as open. Nothing in research/ has a Cartan + profile classification there or a B'. Terms grepped: `rigid`, `B'`, `free class`, `diamond`, `Groebner-only`.
- **(4).** Not new in substance. It is E-369's "S_i = 0 is implied by e_i Λ e_i = k e_i" together with E-359's gate refusal; E-369 already concludes "the library is not exposed (E-359 refuses cycles through i)". What is new is the bypass control: the gate admits 0 of 13 plants by default and 13 of 13 with the bypass. That is the same thing the r146 submission's "Prior record" says, so the title should not present it as a finding.
- **(1).** A replication. The author correctly labels it as such and says it is not the non-author rebuild.
- **(5).** An extension of E-345 to depth 2 and n = 8. It is not new in kind, as the author says.

## Evidenced?

Mostly yes. Ranges, counts and controls are stated per claim, and the outputs reproduce. Gaps:

- **(D), Power line.** "the invariants say DIFF on b6 and a6" overstates it. In `skeptic_invctl.out` the Coxeter polynomial is `same` on both J != 0 controls. Only SNF(C + C^T) differs ((2,4) -> (2,2)). The Coxeter column therefore has no demonstrated power, and the "Coxeter + SNF same" column rests on the SNF alone.
- **(D), L1 column.** Every step in every ball has J = 0, so "lib = own J" never meets a J != 0 case in the sample (the author concedes this). The only L1 power in (D) is the n = 11 controls and E-080.
- **(B).** The machine check samples 6 points of P^1(Q). That suffices only because the orbit argument does the work, and the submission says so. Good.

## Scope

The title says "depth-2 balls at n = 5-8 give no counterexample to any link". That reaches past what was checked:
- L2 (the full Hom complex) was checked only at n = 5-7, and the n = 5 output was not saved;
- L4 was checked only through invariants, and those reduce to SNF (see above).

Narrowed wording: "depth <= 2 F steps from LNAs, n = 5-8: no FLAG for L1 (own J), L3/L5 (iso_checked) or the SNF invariant; full Hom complex at n = 6-7 only".

For a4 the wording should read: "a4 is not determined by Cartan + profile: exactly one other orbit B', a degeneration of the child (closed orbit in the same A^2 family), and Groebner rejects it."

## Required for acceptance

1. Replace "rigid" / "not rigid" in the title and claims (2)-(3) with "determined by Cartan + profile" / "not determined". Add one sentence that the child at a4 is the open orbit and B' its degeneration (the diagonal of the A^2 family). The 25 sampled configurations already show the constant Cartan matrix. Also give the corrected E-371 wording to the chair.
2. In (B), add the one-line reason why the group is no larger than the torus or the affine group: a parallel longer path added to an arrow of D would make a third path in the diamond slot, against the `<= 2` assert.
3. Retitle (4) as a consolidation of E-369 + E-359 with a new bypass control, and cite both identifiers in the Claim.
4. Correct the (D) Power line: Coxeter is `same` on b6 and a6, and only the SNF separates them.
5. Drop "the a4 phenomenon is rare", or restrict it to single-diamond children, and state that the 250 (n = 8) / 35 (n = 7) "other" children were not analysed for free classes.
6. Narrow the title's (D) clause as in Scope.
