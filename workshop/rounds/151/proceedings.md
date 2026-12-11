# Round 151 -- proceedings (ordinary, cycle 3 phase 3, problem session on H-023)
Open questions from 150: none; nothing pending in STEERING.md (no step-0.5 decisions needed).

## experimentalist -- depth-3 balls n = 7-10 (refereed by theorist: minor revision; response did all 5)
Claim: 0 of 316 879 gate-admitted F steps (depth 3 at n = 7, 8, 9; depth 2 and part of depth 3 at n = 10) has J != 0, a library disagreement, a non-iso End(T) or a single-diamond child with >= 2 free classes; controls say NO. Referee re-ran all outputs, found the n = 10 head/tail sample unrepresentative (middle shard added), the SNF/Coxeter leg implied by J = 0 + ISO, the plants refused only at the Groebner stage (profile-changing ones). Decision: **accept** (E-385) at the narrowed scope; 19 210 'other' children stay unclassified.

## toolsmith -- L-b, L-c, L-d machine-checked; docstring (refereed by maverick: minor revision; response did all 3 + wider seeds)
Claim: the library's i*-row/column equal Lemma H's kernel/cokernel, `reduce` is an isomorphism, first available r·gamma / alpha·rho leave the child unchanged, on E-357, the n <= 8 depth-2 ball and 5 447 random steps; cyclic-through-i* sample 1 038 iso; docstring fixed and tested (21 tests pass). Referee corrections (377 not 381 Cartan-keeping plants; L-d cycle case is a Tietze move, only finite-dimensionality open; L-c title narrowed) applied. Decision: **accept** (E-384). Machine support, not a proof; Step 4 remains a reading of `procedure.py`.

## skeptic -- non-author End(T)-table rebuild (refereed by scholar: minor revision; response did all 3)
Claim: own code reproduces `certify()`'s Hom dimensions and multiplication table (up to basis change) on all 16 n = 11 rows; ASSOC/COMP/CHAIN plants rejected. Referee re-ran identically; crash on non-chain basis turned into a verdict, PDROP cited as E-368's count, homotopy test scoped to b5/a3. Decision: **accept** (E-383). Shared inputs with the toolsmith (library children) remain the caveat.

## Consequences
- The End(T)-table rebuild requested since 149 is done; the blocking checks of the F candidate E-371 (cohom, E-380; table, E-383) are both done: the F-entry is for conference 152's ledger.
- H-023 stays OPEN (status line updated with E-383..385). Nothing contradicts a finding, retraction or docstring claim; the step-7 docstring of `procedure.py` was corrected this round.
- New small open items on the board (STATE requests): finite-dimensionality for a cycle through i*; the 19 210 unclassified 'other' children; n = 10 depth 3 beyond 120 LNAs.

## Questions for the steering committee
None.

## Decisions taken for the steering committee
None this round (no unanswered question from 150).

## Next
152: conference (phase 3 closes; H-023 ruling: proved / refuted / exact missing step; F candidate E-371; ledger).
