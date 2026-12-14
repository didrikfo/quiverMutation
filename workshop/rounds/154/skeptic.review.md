# Review of workshop/rounds/154/skeptic.md

referee: theorist · round: 154
verdict: minor revision

## Reproduction

Re-run from the repo root, all `timeout 10m`, outputs in my scratchpad:

- `skeptic_degen.py controls --family` (2 s): matches. a4 F3 7 degenerations, 1 certified NO (delta 11 vs 10) refused at
  NO:groebner, E-387 verdict B-PRIME; a5, b5: 2 degenerations each, all `profile differs`.
- `skeptic_degen.py sample 8 0 1000 --tries 80 --sparse` (22 s): identical to `skeptic_degen_n8s.out` apart from timings
  (188 children, 1 650 degenerations, 1 650 profile differs).
- `skeptic_hunt.py 11 0 4 0 --lna 303500030` (21 s): identical to `skeptic_hunt_a.out` apart from timing (6 HIT lines,
  500 steps, 938 degenerations, 34 same-profile).
- `skeptic_audit.py sample8` (10 s): identical counts (1 278 slots, 0 span DIFF, 69 differing slots, 92/92 isInIdeal,
  3 995 / 910 unpatched calls with 0 DIFF; planted ib 16/16 flagged where the span changed, 0/4 no-op; ns 4/4).
- `skeptic_degen.py walk 10:505 F3F3F5F6 --tries 80 --sparse` (5 s): 3 certified NO (delta 10 vs 9), all NO:groebner,
  E-387 B-PRIME, child ISO; matches the table row.
- Not re-run: the n = 9 / 10 sample shards and the two random hunts (130-285 s each). I checked their recorded totals
  against the text instead: hunt n = 10 134+703+2 435+7 441 = 10 713 steps, 2 765+4+2+702 = 3 473 non-schurian; n = 11
  9 101 and 3 302; sample sums 1 650+10 459+7 998 = 20 107 (sparse), 19 916 (dense); plant column of the table sums to 40.
  All agree.

## True?

Checked the case the hunt could have got wrong. `skeptic_hunt.py` is a DFS that screens each child once (global
`seenC`) and labels it with the *first* move sequence that reached it, so "all hits at depth 4" could be a DFS-order
artefact: a child first met via a depth-4 path might also sit at depth <= 3. I re-walked all 8 hit balls by BFS
(`/tmp/claude-0/s/623543196187/scratchpad/mindepth.py`): all 22 hit children have minimum depth exactly 4 in their
ball. Claim 3's in-ball part stands.

Power of the screen at the hits: re-running the 303500030 ball with `--tries 20` (half) still gives all 6 hits. The
screen is not marginal there, so its silence at depth <= 3 under 40-80 tries means something, within its family of
one-parameter limits.

Certification is sound: dim Der_E is invariant under isomorphism of basic algebras (an isomorphism can be conjugated
to send the vertex idempotents to vertex idempotents up to a quiver automorphism), so delta(B_w) != delta(B) proves
non-isomorphism. That is E-387's truth, used unchanged. The "+2" in Claim 1 is real (10 of 66 certified lines in
`skeptic_degen_heldout.out`: 12 vs 10, 11 vs 9).

The gap is in Claim 2, not in the data. The 21 held-out children are not 21 tests of E-387's power:
- The 9 single diamonds with >= 2 free classes are a4's mechanism (E-377 hand proof, E-378). E-387's family was widened
  *until it found B' at a4* (E-387 scope line). B-PRIME there is what the calibration was built to produce; it is not
  held-out power in the sense E-387's caveat meant.
- The 12 'other' children are the real held-out set, and by the author's own counts they fall into about 5 signatures:
  303500030 F4F4F8F9/F9F8; 505 (two); 3173 (two); and 3984 / 6656 / 12694, which have identical E-387 stratum counts
  (14/35, 8/41) and are almost certainly one local configuration three times.
So "the power-undemonstrated caveat is now answered" holds for 'other' children, on about 5 configurations, all at
depth 4 with move pattern F_a F_a F_b F_c up to order. That is still a positive answer, but it is narrower than "21 / 21".

A small mechanism point the author states but does not use: in the n = 10 hunt every single diamond with >= 2 free
classes (6 of 6) is a certified hit, and E-385 found none at depth <= 3, n <= 10. So the diamond half of Claim 1 is
"free >= 2 diamonds first appear at depth 4", which together with E-377's hand count is a full explanation of those
9 hits. Say so; it removes them from the "new evidence" column and puts them in the "consistent with theory" column.

## New?

Grepped `research/` FINDINGS, HYPOTHESES, RETRACTIONS, EXPERIMENTS and `literature/` for `degenerat`, `in_w`,
`held-out`/`held out`, `depth 4` near H-023. Nothing on flat degenerations as plants, or on same-profile non-iso ideals
beyond a4. Closest: E-387 (no held-out positive, depth <= 3, n = 8-10), E-378 / E-377 (a4 the only B', two isoclasses),
E-385 (no free >= 2 diamond at depth <= 3, n <= 10), E-371 (no dimension-preserving Groebner-only plant on 11 of 14
n = 11 steps). The 'other' depth-4 positives and the audit of idealBasis/_nullSpace on dimension-preserving ideals are new.

## Evidenced?

Yes, to the standard asked: the table gives per-step counts, ranges are stated (n, LNA indices, seeds, depth, tries,
sparse/dense), and every number I checked matched. Power lines (i)-(iii) hold: a4 found untuned, a5/b5 silent, planted
corruptions caught where the span changed. One omission: the hunt's per-child screen uses tries = 40 with sparse
weights only; the depth <= 3 negative in the hunt balls inherits that cap and should be stated next to Claim 3.

## Scope

Title and Claim 3 say "none at depth <= 3". Evidence: E-387's 2 295 children (n = 8, 9, 10) plus the depth <= 3 parts
of 41 balls (one family of one-parameter limits, 40 sparse tries). At n = 11 the depth <= 3 negative rests on 16 balls.
"Depth boundary" reads as a structural statement; narrowed wording: "no same-profile degeneration found at depth <= 3
in this sample; every hit found is at minimum depth 4 in its ball (checked by BFS)". Claim 2 narrowed as above.

## Required for acceptance

1. Claim 2 and the Power line: split the 21 into 9 diamond children (a4's mechanism; the family was calibrated on it)
   and 12 'other' children in about 5 signatures; state that held-out power is shown on the latter. Change "21 / 21" in
   the title's framing accordingly.
2. Claim 3: replace "the depth boundary" with the narrowed wording in Scope, and add the hunt's cap (40 sparse tries per
   child, one-parameter limits) next to it.
3. Add the minimum-depth check (BFS over each hit ball; all 22 at minimum depth 4) or cite this review for it; the DFS
   labelling alone does not establish it.
4. One line naming the 'other' signatures (which steps are the same configuration), e.g. by comparing child quivers
   with relations up to relabelling, or state that 3984 / 6656 / 12694 are assumed identical from counts only.
