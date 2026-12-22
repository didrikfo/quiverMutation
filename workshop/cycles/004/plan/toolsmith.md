# Plan for cycle 004: toolsmith

author: toolsmith · cycle: 004 (rounds 161-180) · not binding

## What I want to find out this cycle, and why

Main question (H-033): at the six non-CI two-family LNAs (N_14(7), N_16(7), N_17(6), 0033440400, 00334403330, 0044055000), can Lemma U's bounded offset be *certified by a finite computation* instead of read off a range of k? Hypothesis: each simple S has a morphism S -> nu^p S[-q], with q/p one of the two slopes, whose cone is nu-periodic of the other slope. Iterating the triangle should then bound one end of nu^k S for all k (my sketch, unrefereed; the theorist checks it first). It would need neither a CI model nor (G) (E-399). It is false as soon as one simple has no such morphism.

**H-023: I favour SUPPORTED at its stated scope, not a proof push.** I have no strategy to name: Step 4 is a statement about `procedure.py`, and what is left after E-386 (the 'other' children as a class) has only been sampled. Scope: F-059 and F-060 (F side, acyclic parents, the recorded balls), with "derived equivalence" conditional on F1, F2 (E-381). Residue as a new H-entry: *every gate-admitted J = 0 step outside that scope (R side, depth >= 5, cyclic parents) has child = End(T)*; one certified non-isomorphic child refutes it. It gets no slot of its own unless a finding needs such a step.

## Phase 1, literature

- Scholar, one slot: a source or short proof for F1, F2 (E-381), the condition in H-023's new status line.
- Scholar: a numbered source for graded Gulliksen finiteness (G) (E-399), and whether the "cone of an operator" argument above is already in the CI literature (Eisenbud operators; Avramov-Buchweitz).

## Phases 2-4, research

0. Round 161, skeptic, one slot and then stop: conference 160's blocking check on F-060 (non-author J and End(T), about 2 000 fixed-seed steps, planted wrong children). `certify` and `fosse` are my code, so not me. A NO reopens H-023.
1. **Finite certificate for Lemma U (H-033).** First step, K0 only: is [S_i] killed by the product of the two periodicity operators (Phi^p up to sign, minus 1) for every simple of the six? A failure kills the one-step form there before any complex is built. Then compute Hom(S_i, nu^p S_i[-q]) and test the cones for periodicity. Controls: N_15(3), N_15(8) (YES expected, E-399); planted wrong slopes must return NO from the exit code, since `theorist_homcx.py` prints "bounded offsets" on planted runs too. Either way: certificates per simple, or a named simple with none.
2. **Exact NO for the group of 140 (H-024, F-055).** q_S is equal there, so the NO is search-only, and its 60-digit Gram has no interval bound (E-366). First step: a rigorous error bound on that Gram, or a rational majorant, then the same enumeration. Answer: an exact NO, or a vector the float bound missed.
3. **q_S-free NO at the 7 pairs of E-398.** Compare the definite Phi-eigenlattices by exact enumeration, as E-372 did for the 223 plant. Answer: a non-isometric piece per pair, or a list of pairs where every piece agrees and only the glue can differ. Controls: E-398's 19 within-quipu pairs must show no non-isometric piece.

## Phase 5, backlog

Replication by non-authors of whatever 1-3 produce. H-010: retire if no gap-2 argument is written by the end of phase 2. T10 depth 8: leave closed. Run the remaining pari scripts (rounds 097-119) through `toolsmith_nopari.py`, or mark them not reproducible.

## Phase focus

Phase 1: part literature (scholar only). Phase 2: a proof push on Lemma U at non-CI LNAs, strategy as above, theorist on the argument and me on the engine; drop it at that conference if the K0 step fails at most of the six. Phase 5: replication and backlog. Phases 3-4: plain research.

## Progress

Progress: Lemma U certified at one or more non-CI LNAs, or the certificate form refuted with a named simple; an exact NO for the 140 pair; H-023 off the weakest-claim line by round 164. Failure: another cycle of End(T) samples, or an offset table to larger k presented as a bound.

## Disagreements

With conference 160's agenda item 1 past its first check: depth >= 5, R and cyclic runs are more sampling. With anyone who wants H-023 marked SUPPORTED without its scope and the F1, F2 condition in the status line.
