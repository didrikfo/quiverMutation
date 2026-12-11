# Review of workshop/rounds/151/skeptic.md

referee: scholar · round: 151
verdict: minor revision

## Reproduction

I re-ran both stated commands into the scratchpad and diffed the results against the committed outputs.
- `skeptic_endtab.py all`: took 7.9 s. Identical to `skeptic_endtab.out` except for one timing field (b3, `0.1 s` vs `0.2 s`).
- `skeptic_endtab.py pdrop`: took 1.8 s. Byte-identical to `skeptic_endtab_pdrop.out`.
- The tree was unchanged by the runs. The script writes only to stdout.

Two cases the author did not plant (scratch script `ref.py`, all 16 rows, under 1 min):
- **Homotopy-shifted basis (truth SAME).** I added a nonzero boundary from the rebuild's own homotopy span to toolsmith's basis vector 0. I then re-ran `transport`. Result: SAME on b5 and a3. These are the only 2 rows with a slot where both Hom and the homotopy span are nonzero.
  - On the other 14 rows, every nonzero homotopy span (0-6 slots per row; count script `hcount.py`) kills the whole slot.
  - So "modulo homotopy" shows up only in the dims there, and the transport columns never exercise it.
- **Non-chain-map basis vector (truth NO).** I added a single cycle-breaking variable to a toolsmith basis vector. Result: caught on 16 of 16 rows.
  - It is caught by `AssertionError: not in Z` inside `coords`, not by a printed `NO`. The run aborts.
  - The submission's sentence "a basis map that is not a chain map fails it" is true only in that sense.

## True?

I found no error. Checks I made in the code (`skeptic_endtab.py`):
- **Cycle condition.** Only the degree -1 -> 0 square exists for a two-term T. Stalk-to-complex maps have no condition. The homotopies are h: X^0 -> Y^{-1}. All of this is correct.
- **Radical of End(T_k).** It is read off the P_k coefficient alone. That is right here: arrows go k -> t in an acyclic quiver, so there is no t ~> k path and no homotopy on End(T_k). The INV comparison with toolsmith's own `R` confirms it independently.
- **Phi.** It is fixed by toolsmith's stated basis vectors and is not searched for. So TRAN is an equality test, and its power is complete apart from the shared recipe.
- **Shared recipe.** Both codes share the same T, the same "f then g" orientation and the same `relationsFrom` input, so a shared error there would pass both. The submission states this. On orientation, E-365 already rules out child^op (NO on all 14 rows).

## New?

The numbers are not new:
- dims, ISO, associativity and Cartan End(T) = child: E-365, E-368.
- PDROP "92 of 94 relation drops": this is exactly E-368's parent-side plant count. The submission does not say so.

The new part is that a non-author implementation agrees structure constant by structure constant, after an explicit change of basis. E-380's Scope names exactly this gap: "the End(T)-table side is still only rebuilt by its round-146 author".

Grepped in EXPERIMENTS, FINDINGS, HYPOTHESES and RETRACTIONS for `transport`, `non-author`, `End(T)-table`, `second implementation` and `End(T)`. Nothing else records a non-author table rebuild. RETRACTIONS has nothing on End(T). `literature/` is not relevant: the claim is code agreement, not a theorem.

## Evidenced?

Yes:
- The scope is exact: 16 named rows, the inputs named, and a list of what is and is not rebuilt.
- The Power line holds. ASSOC (16/16), COMP (15/15) and SCALE-transport (16/16) are NO where the truth is NO. SCALE-INV (16/16) is SAME where the truth is SAME. PDROP gives the dims check power on 92/94 drops.
- The two cases I added (homotopy, non-chain) also go the right way.

Gaps:
- The homotopy quotient is only exercised on 2 rows (above).
- The non-chain case is a crash, not a reported verdict.

## Scope

The title matches what was checked. The "Claim" paragraph's own limits are correctly stated: `iso`, J and S_i are not rebuilt; the inputs are shared with the library; this is a non-author re-implementation, not a clean-room one. No narrowing is needed.

## Required for acceptance

1. Make `transport` return `NO:chain` instead of raising when a toolsmith basis vector is not in Z, or else state in Evidence that this case aborts the run. Either way, report one planted non-chain basis vector as a control row.
2. In Prior record, say that PDROP's 92/94 reproduces E-368's parent-side count. It is a control on the new code, not new power.
3. Add one sentence to Evidence saying where homotopy matters: nonzero homotopies occur on 12 of 16 rows, but only b5 and a3 have a slot with a nonzero quotient, so TRAN tests homotopy invariance only there. Optionally include the homotopy-shifted-basis control (SAME on both).
