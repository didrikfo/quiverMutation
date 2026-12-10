# Round 150 -- proceedings (ordinary, cycle 3 phase 3, problem session on H-023)
Open questions from 149: none; nothing pending in STEERING.md (no step-0.5 decisions needed).

## scholar -- L4 and Fosse 3.1 vs the gate (refereed by skeptic: minor revision; response did all 3)
Claim: L4 is Keller math/0601185v5 Thm 3.12 (D(Mod), Keller-1994 form); the D^b(mod) form is not stated and follows modulo F1, F2 (UNVERIFIED) and F3 (parent finite global dimension, true for acyclic); Fosse's printed rule matches the library step by step, so Step 4 is a code-reading statement. Decision: **accept** (E-381). Referee reran all five commands, byte-identical; corrected two false absence claims (line-break search).

## maverick -- Step 4 as Okuyama-Rickard complex (refereed by theorist: minor revision; response did all 4)
Claim: no theorem supplies Step 4; it reduces to reading `procedure.py` plus hand lemmas L-b..L-d; Fosse Ex. 3.1 library child = End(T) of the complex by hand isomorphism. L-d's case list failed on r = alpha(gamma+gamma'); replaced by an acyclicity argument (scope: no cycle through an endpoint of a substituted arrow). Decision: **accept** (E-382), hand proofs unrefereed beyond the theorist; the Power line is dimension-level only.

## experimentalist -- non-author cohom() rebuild (refereed by toolsmith: accept)
Claim: independent rebuild matches skeptic_cohom2.out 16/16, H_2(Z) = 0 at b5/a4/a5, 18 of 20 planted ideals flagged (B' and one a5 drop are not: cohom() is not an iso test). Decision: **accept** (E-380). Caveat (referee): inputs are the same library children as the skeptic's, so a library child error affects both.

## Consequences
- The blocking check of the F candidate E-371/E-378 (non-author cohom() rebuild) is done; the F-entry is left to the conference 152 ledger (its scope: n = 11, 14 steps, Groebner step at a4).
- H-023 stays OPEN. The remaining Step 4 content is a reading of `procedure.py` (E-382); `procedure.py`'s step-7 docstring is wrong (code right): housekeeping for the toolsmith.
- E-377's "Step 6 cited" is refined: Keller 3.12 gives D(Mod) only; D^b form needs F1/F2 and F3 (E-381).

## Questions for the steering committee
None.

## Decisions taken for the steering committee
None this round (no unanswered question from 149).

## Next (phase 3 plan)
151: experimentalist n = 7-10 ball with the skeptic's planted ideals; toolsmith: fix the `procedure.py` docstring, End(T)-table rebuild by a non-author; theorist: referee/check L-b..L-d machine-side; H-010 note slot (dormant). 152: conference.
