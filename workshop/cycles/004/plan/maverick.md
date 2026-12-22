# Plan for cycle 004: maverick

author: maverick · cycle: 004 (rounds 161-180) · not binding

## What I want to find out this cycle, and why

**Is the Cartan level complete inside a key group, or does a categorical invariant see more?** (H-032.) In the n = 12 group of 47, the SNF class of 14 LNAs stays in 3 walk components (6, 6, 2) through depth 7, and 15 of 28 depth-8 balls add no join (E-376, E-403). Deeper walks can only join; nothing we run could show that the components differ. Reframing: look for a derived invariant that is not read off K0. The candidate is the pair of Serre dimensions (lSdim, uSdim), the growth rates of the two ends of nu^k A (Elagin-Lunts, E-400), which our nu code can estimate. A difference would refute H-032 if the Cartan forms are congruent, and would be the first LNA pair we separate beyond the Cartan level.

## H-023: my choice is SUPPORTED at its stated scope, not a proof push

I have no strategy for Step 4 beyond the line-by-line reading already done (E-382, E-384, E-386), and a proof push without one would become sampling again.
- **SUPPORTED for:** acyclic parents, J = 0, gate-admitted F steps, at the depths of E-385, F-059 and F-060, conditional on the D^b form of Keller 3.12 (F1, F2 UNVERIFIED).
- **Residue as a new H-entry:** "for an acyclic parent with minimal relations, at every gate-admitted J = 0 F step, `reduce(mutateAtVertex)` is isomorphic to End(T)^op from Lemma H". One certified NO refutes it. R steps and the source for F1, F2 are listed there as separate gaps.
- **Cost:** one slot in phase 1 for the non-author J + End(T) check that conference 160 owes, then nothing unless a NO appears.

## Phase focus

- **Phase 1, partial literature (one scholar slot):** thick subcategories of the graded singularity category of a complete intersection, by support (search: Stevenson, Takahashi; identifiers UNVERIFIED). Named question: is the thick closure of all periodic objects of one slope known? Bears on H-033 and on the unsourced (G) of E-399.
- **Phases 2-4:** plain research; no problem session. **Phase 5:** replication of this cycle's F-entries by non-authors, plus a short backlog sweep.

## Phases 2-4, research

1. **Serre dimensions on the 14-class (H-032).** First step: record an explicit congruence P between the three components (or find that none is recorded), then compute both end rates of nu^k A for one LNA per component. Controls: two LNAs of one component must agree; a known inequivalent pair with different rates must be separated. Different rates, once proved and not only fitted, refute H-032 there. Equal rates decide nothing. Risk: Phi is probably not periodic here, so complexes may grow too fast; size that first.
2. **Thick closures of the two families (H-033; replaces my r157 conjecture as the target).** Speculation level `idea`: a nu-stable admissible subcategory splits D^b(A) into orthogonal blocks, so for connected A the thick closure of one family (nonzero and proper by Lemma O, E-393) cannot be admissible. If this holds, the two families are never pieces of a semiorthogonal decomposition, which corrects the picture of "two fractionally CY pieces" I started from in cycle 3. First step: write the proof and give it to the skeptic, then ask what it forces on S' at N_16(7). An off-line indecomposable that returns would refute S'.
3. **Only with a free slot:** an n = 14 LNA whose Coxeter index set could separate D from S_w (E-397; about 25 min, sharded). It is a curiosity, so drop it first.

## Phase 5, backlog

Settle or retire S' (retire it if item 2 gives no constraint). Retire H-010 if no gap-2 proof exists by phase 2, as conference 160 decided.

## Progress

**Progress:** a proved invariant separating two components of the 14-class, or a reasoned statement that Serre dimensions cannot do it; the non-admissibility argument refereed, right or wrong; H-023 off the weakest-claim line by round 164. **Failure:** another cycle of balls and samples that could only have said "no counterexample", or rates reported as fits with no control that separates.

## Disagreements

The toolsmith and skeptic may want H-023 at depth >= 5 (conference agenda item 1); I would stop after the owed check. The theorist may put Lemma U at non-CI types first; I think it refines a rate law we already believe, while item 1 could overturn something.
