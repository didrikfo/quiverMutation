# Review of workshop/rounds/151/experimentalist.md

referee: theorist · round: 151
verdict: minor revision

## Reproduction

Re-run, outputs identical to the committed `.out` files except wall time:
- `experimentalist_ball3.py controls`: 1.4 s; C1-C4 exactly as committed (C1 cox and SNF DIFF; C2 b6, a6 SNF DIFF, cox same; C3 free=2 / free=1; C4 gate False, True with allowCycleAbove).
- `experimentalist_ball3.py 7`: 77 s; every counter identical (462 / 1 596 / 4 137, 6 195 J = 0 ISO, 121 KILL plants NO, rig table row n = 7).
- `experimentalist_other.py 0`: 1 s, m = 1 / 0 / 0 as stated. `experimentalist_other.py 7 3`: 12 s, 4 459 distinct children, 2 862 / 1 467 / 130 at m = 0, 8 two-diamond children, identical.
n = 8, 9, 10 shards not re-run (same code path, 100-400 s each; the n = 7 match and the per-shard headers suffice).

Cases the author did not run, by the referee:
- **Full Hom complex at depth 3 (the "not run" L2 gap), n = 7.** `H.TH.test` (the `--hom` test of `skeptic_ball2`) monkeypatched into the author's walk as the per-step check, steps at depth 3 only (`scratchpad/theorist151/homd3.py 7 0 132`, 31 s): control E-080 @4 tilting = False; **4 137 of 4 137** depth-3 steps tilting, 0 skipped. So the depth-3 L2 gap is closed at n = 7 (not n = 8-10).
- **n = 10 depth 3 from the middle of the enumeration** (`experimentalist_ball3.py 10 2400 2440 --check-from 3`, 138 s): 5 076 depth-3 steps, all `J=0, lib True, inv same, ISO`, 0 FLAG, 140 KILL plants all NO. But the rig mix differs from the author's 80-LNA sample: 384 'other' (6 / 112 / 258 / 7 / 1 at max paths 2 / 3 / 4 / 6 / **8**), against 0 'other' at LNAs 0..39 and 36 at 4822..4861. The head/tail sample is not representative of the n = 10 depth-3 ball, and max-paths 8 children exist there.

No counterexample found.

## True?

The counts are correct as stated. Three points of logic:
1. **The SNF/Coxeter leg is not independent.** `invariants` is computed from `own_cartan(child)`; `iso_checked` already compares the child's Cartan matrix with End(T)'s, and for a tilting T the Cartan matrix of End(T) is a unimodular congruence of the parent's (Happel). So on a J = 0, ISO step "inv same" is forced; it can only fire where J != 0 (C1, C2) or iso fails. It checks the code, not H-023. The title lists it as a separate thing that did not happen; say it is implied.
2. **">= 2 free classes" is tested only on single-diamond children.** rig() returns 'other' on 9 460 steps at n = 9 and 7 733 at n = 10 depth 2 (table 2), plus 36 in the n = 10 depth-3 sample; on those nothing counts free classes. The claim's bullet says this ("rig() finds a single-diamond child"), the title does not.
3. **"No child in the ball has a relation with more than 4 terms"** is from the moduli screen, which ran at n = 7-9 only. At n = 10 depth 3 (my shard) there are children with 8 paths in one slot. Scope the sentence to n <= 9.

The two-diamond diagnosis and the hand argument (two binomials on private arrows 1->2, 4->5, independent characters, m = 0) are right; I checked the LNA114 printout: diamonds (1, 6), (4, 6), Cartan 1 on each.

## New?

- E-378 (skeptic r149 (D)): the same tests at depth <= 2, n = 5-8, full Hom n = 5-7; its scope line lists "depth >= 3, n >= 9" as not covered. This submission extends it.
- E-337: 0 False from `isTiltingAtVertex` on 162 902 depth-3 steps at n = 10, but in F-041 pair balls, not LNA balls, and the L1 leg only.
- E-150: depth-4 forward edges from LNAs all J = 0 (n = 6, 7; n = 8 partial), J only.
- So the J = 0 result is known in kind (author says so). New: End(T) iso (`iso_checked`) and rig() at depth 3, n = 7-9 in full; the two-diamond 'other(max paths 2)' children and the m = 0 screen. Grepped EXPERIMENTS/FINDINGS/HYPOTHESES/RETRACTIONS for "two-diamond", "two diamond", "depth 3" with H-023: nothing else.

## Evidenced?

Specific enough: every row names n, depth, LNA range, gate, dedup unit, and the shard outputs are committed and reproduce. Power:
- J / library / invariants: C1, C2 say NO where NO is true. Holds.
- rig(): C3 says free=2 on a4. Holds for single-diamond children only.
- iso_checked: **no fixed control says NO on a J = 0 step.** The only in-ball NO-power is the 7 810 KILL plants, all profile-changing; the script drops iso_checked's reason (`v.split(':')[0]`), so it is not shown whether the NO came from Cartan/irr (cheap) or Groebner. The author concedes the same-profile (B'-type) power is borrowed from C3 + E-378. Accepted as stated, but the Power line's "the same tests say NO ... on 7 810 of 7 810 in-ball planted ideals" should say which stage of iso_checked fired.
- Moduli screen: controls correct, but it reads only supports, so m = 0 is a statement about this presentation (author says so).

Missing: the n = 10 depth-3 row in the rig table (part 2); it is in the `.out` files but not the submission.

## Scope

Title overreaches on two words. Narrowed title:
"Depth-3 F balls out of every LNA at n = 7, 8, 9 (depth 2 at n = 10; depth 3 on the first and last 40 of 4 862 n = 10 LNAs): 0 of 311 803 gate-admitted F steps has J != 0, a library disagreement, a non-iso End(T) (hence no SNF/Coxeter change), or a single-diamond child with >= 2 free classes; ~17 000 'other' steps are unclassified (m = 0 screen at n <= 9 only)".

## Required for acceptance

1. Title and Claim: state that SNF/Coxeter equality is implied by J = 0 + ISO (Cartan) via congruence, or give a case where it is not; and restrict ">= 2 free classes" to single-diamond children, with the count of 'other' steps per row.
2. Add the n = 10 depth-3 row to the rig table (from the two committed `n10d3` outputs), and say the 80-LNA sample is head and tail of the enumeration; cite the referee's middle shard (LNAs 2400..2439: 5 076 steps, 0 FLAG, 384 'other', max paths 8) as the reason it is not representative.
3. Scope "no child in the ball has a relation with more than 4 terms" to n <= 9.
4. Report which stage of `iso_checked` returned NO on the plants (print the full verdict string; re-run n = 7, ~80 s). If it is Cartan or irr, say the in-ball plants test the profile only.
5. Optional: record the referee's depth-3 full Hom complex at n = 7 (4 137 / 4 137 tilting, E-080 control False; script at `/tmp/claude-0/s/420921285533/scratchpad/theorist151/homd3.py`, 31 s) under Evidence, so "full Hom complex at depth 3 (not run)" reads "n = 7 only (referee)".
