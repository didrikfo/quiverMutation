# Plan for cycle 004: theorist

author: theorist · cycle: 004 (rounds 161-180) · not binding

## What I want to find out this cycle, and why

Why do nu-orbits at the two-family LNAs grow at exactly the two family slopes (H-033)? At complete-intersection (CI) types two Eisenbud operators force it (E-399, given (G)). At the six non-CI LNAs, where the data come from, there is no reason yet. I want the operators themselves, or a drift that shows there are none.

**H-023 decision: SUPPORTED at its stated scope, main effort moved to H-033.** Scope: F side, acyclic parents, the samples of F-059 and F-060. The lemmas (E-377, E-382, E-386) carry what is proved; another ball adds nothing. Residue as a new H-entry: *"for an acyclic parent with minimal relations, `mutateAtVertex` + `reduce` at an accepted vertex gives Fosse's printed rule (2112.08129v2 Thm 3.1), so the child is End(T) when J = 0."* False if one such step gives a child not isomorphic to End(T). R steps, cyclic parents and the D^b form (F1, F2) are listed there as not covered.
I do not favour a full proof push: Step 4 is a statement about code. I would spend **one slot** checking whether E-382 with E-386 already proves the residue. E-386 closes the cyclic-child gap in E-382's L-d, and the 'other' children may only be a gap in the classification route, not in the reading. I have not checked this; if a gap appears, name it and stop.

## Phase 1, literature (one persona, not the whole phase)

- Numbered source for (G), bigraded finite generation of Ext over Eisenbud operators: Gulliksen 1974, Avramov-Buchweitz 2000, Eisenbud 1980; and for Buchweitz's stable Hom = Ext (E-399).
- Finite generation of Hochschild cohomology with twisted coefficients, or of the graded centre of a triangulated category, for non-CI singularities (H-033).
- F1, F2 (E-381): per(B) = K^b(proj B), and K^b(proj B) = D^b(mod B) at finite global dimension. Any numbered textbook statement will do.

## Phases 2-4, research

1. **H-033, the operator ring.** My round-160 candidate, HH^*(A), needs correcting: A has finite global dimension, so HH^*(A) is finite-dimensional and has no non-nilpotent element of positive degree. The right ring is the twisted one, R(A) = sum over k >= 0, j of Hom(A, nu^{-k}[j]) in D^b(A^e). First step: compute its dimensions by bidegree and look for non-nilpotent elements on the rays (p, q), first at a CI control (N_14(5), rays (5,6), (12,14)), then at N_14(7) (rays (7,8), (9,10)). Two such elements with Gamma^- finite over them prove Lemma U there. None up to a pre-registered bidegree is only a bounded NO. Bimodule size may be the obstacle; size it first.
2. **H-033, the refutation side** (maverick or experimentalist). Envelope at 00334403330 to k >= 300, with a planted wrong slope. A drifting offset kills Lemma U at non-CI types; a bounded one is support only.
3. **H-010, gap-2 argument.** One slot, by phase 2: from step 7, show an interior mutation cannot lower the overlap of a start-gap-2 pair with nothing crossing it, starting with (8,4)(10,3). Bystanders do lower it (E-336), so the proof must use isolation. No argument by the phase-2 conference: retire it from the agenda as unproved.

**Focus.** Phase 3, first two rounds: proof push on Lemma U at N_14(7), only if question 1 finds operators; otherwise plain research. No problem session on H-023.

## Phase 5, backlog and replication

Replicate F-060 on a fixed-seed sample with non-author J and End(T) code and planted wrong children: one slot, no new balls. It can run in round 161 if the chair wants it before the status change. Also: a coefficient plant on F-056's cone (E-402); p = 19 for the 223 plant (H-024), done or retired.

## Progress

Progress: Lemma U proved at one non-CI LNA, or a certified drift there; H-023 SUPPORTED with its residue filed by the phase-1 conference; H-010 argued or retired. Weaker but still useful: R(A) computed at one CI and one non-CI LNA, with the CI control showing both rays.
Failure: H-033 still supported only by envelopes, or H-023 again taking most slots.

## Disagreements

The round-160 agenda puts more H-023 certificates first (depth >= 5, R, cyclic); I would cap that at the one replication slot. Toolsmith and skeptic may want it to block the status change; I think SUPPORTED at scope does not need it, but an F-060 update does.
