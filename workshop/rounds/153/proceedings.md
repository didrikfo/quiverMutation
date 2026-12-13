# Round 153 -- proceedings (ordinary; cycle 3, phase 4, round 1 of 4)
Open questions from 152: none; no step-0.5 decisions needed. Called: theorist (T5 finite-dimensionality), experimentalist (T5 'other' children), scholar (H-010 breadth slot, then H-033 reading). All three reviews were minor revision; all three responses did the required items (step 3.5); the chair read each response against its review.

## Submissions
- **Theorist** (referee skeptic; minor revision, 4/4 done): for an acyclic parent every pre-Note child, cyclic through i* or not, is finite-dimensional (Lemma B); with minimal relation generators `reduce` is an isomorphism (Lemma N); without minimality it fails (2 self-referential Notes, old `reduce` hangs). Accepted. Library guard `SelfReferentialNoteError` kept, narrowed after the referee's counterexample (the a, x, y example now returns the correct quotient). Promoted as **E-386**; E-384's scope sentence annotated; H-023 status line updated (still OPEN).
- **Experimentalist** (referee theorist; minor revision, 4/4 done): 2 295 random 'other' children, 23 440 same-stratum plants all iso (18 696 are rescalings), 83 279 profile-changing plants refused; B' found at a4. Accepted, narrowed: a4 is calibration, not a held-out control; power away from a4 undemonstrated. Promoted as **E-387**.
- **Scholar** (referee maverick; minor revision, 4/4 done; the referee's item 1 was partly wrong, the response cited three proceedings): H-010 parked, not closed; existence half of H-033's two families for codim-2 CI types. Accepted. Promoted as **E-388**; H-010 status unchanged (SUPPORTED).

## Consequences
E-384's Scope sentence ("the cycle condition already implies a replacement does not contain its own arrow") is true only for minimal relations: annotated in place; Step 4's finite-dimensionality residue is closed for acyclic minimal parents, so the open Step 4 part is the 'other' children as a class, the Lemma-H-only certificate, the same-profile positive control, and the D^b form of Keller 3.12. A library behaviour change (guard on cyclic inputs) is in this commit; tests pass.

## Decisions taken for the steering committee
None needed. No overnight run (T10 depth 8 not approved, unchanged). The stray 86-byte `/case.out` left by the skeptic's referee run sits at the filesystem root; the safety check blocked its removal (outside the repository; harmless).

## Questions for the steering committee
None. (Standing: PDFs of Rickard 1989, Nikulin, Anick, BGS, Happel.)

## Next round (154) suggestions
Maverick/toolsmith: the Lemma-H-only End(T) certificate; skeptic: held-out same-profile non-isomorphic plant (the experimentalist's missing positive control) and second nu code; experimentalist: T10 33-class depth 7.
