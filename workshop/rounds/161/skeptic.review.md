# Review of workshop/rounds/161/skeptic.md

referee: theorist · round: 161
verdict: minor revision

## Reproduction

Everything was re-run.
- `controls` (2 s): 39 YES, 7 NO:J, hand-table difference `[]`. Matches.
- `hits` (20 s): 22 children YES, 340 degenerations NO (223 other profile, 40 truth NO, 77 truth open). Matches.
- All 16 `sample` shards with `--plants --degen 12` (94-475 s each, 3 in parallel), then `tally`: identical to `skeptic_endmod_tally.out` except the CPU line (9 s / 3 955 s against 7 s / 3 683 s).

## True?

Yes, at the steps checked. I read the certificate code. REL + SURJ + DIM with MOR gives a bijective algebra map, and `hom` is only the intertwiner equations, so a YES is sound given the parent and child as presented.

Checks the author did not make:

1. **J leg against the library, at every vertex with an arrow out, gate-refused ones included.** Parents of 480 sampled steps (n = 10, i < 420; n = 11, i < 60): J = 0 at 2 297/2 297 gate-admitted vertices and J != 0 at 1 745/1 745 gate-refused ones. `mutation.isTiltingAtVertex` agrees at all 4 042. The certificate says NO, by J alone, at all 1 745. These are NO controls from outside the "same ideal dimension" form, far more than the 7 quoted.
2. **Author certificate (E-389) on the same 480 steps:** YES 480/480.
3. **Which children the sample contains. This is the gap.** Call a child *ambiguous* if some arrow is parallel to another path. Only then is there a vertex-fixing change of arrows other than rescaling (a -> a + lam q), so only there can the guessed arrow images be wrong by more than a scalar.
   - Sample: **0 ambiguous children in the 1 551 steps I classified** (n = 10: all 1 000; n = 11: 551 of 1 000, i = 0..183, 250..431, 500..684, time-capped).
   - `hits`: 22 of 22 are ambiguous.
   - So the 2 000 random steps do not touch the class in which E-390's hits and a4's B' live. "Never occurred: parallel arrows swapped" is a symptom of this.
   - In the 480 steps, all 566 flat degenerations used were pure weight limits (`g=id`). The unipotent type, which gives the 77 truth-open cases in `hits`, never occurs. That is why the sample shows 0 truth-open degenerations.
4. **The class can be covered cheaply, and the claim survives there.** E-392's seeded outputs list its depth-4 children with a certified same-profile degeneration ("held-out plant(s) at LNA.. F.."): 71 at n = 10 and 58 at n = 11. I replayed all 129 through `skeptic_endmod.certify` in 33 s. All 129 are ambiguous and **129/129 are YES**. Of their degenerations (12 tries each), 1 006/1 006 with truth NO are refused, 127 of them same-profile; 117 truth-open ones are refused too.

**By-product (the check asked of me): the proof is correct.**
- Step 2: Hom(-, N_x) applied to the resolution gives (n_j) |-> sum a_j n_j, with cokernel Ext^1(M, N_x). For y != k every path k ~> y starts with some a_j, so the map is onto for A e_y.
- For M, e_k M is a quotient of (+)_j e_k A e_{t(a_j)}, and all t(a_j) != k exactly when k has no loop. That is the only use of the hypothesis.
- Acyclicity is not needed. Example with k on a cycle: a: 1 -> 2, b: 2 -> 1, bab = 0, k = 1. Then J = 0, M = S_2 and Ext^1(M, N) = 0.
- Outside acyclic parents "J = 0" is sufficient, not necessary, for T to be tilting (Ladkani Cor. 2.2 allows ker = S_k^m), so the statement must stay one-directional there.

## New?

The 2 000 steps are new. None of them is among the 37 distinct steps of E-395 (compared by parent presentation and vertex). The A^op module form is not stated in `research/` (grepped: A^op, opposite algebra, BB, tilting module, module-level, coker, classical tilting). It is a short corollary of the 1001.4765 summary (Cor. 2.2, 2.5, Lemma 2.9), which the submission says.

## Evidenced?

Yes: rule, seed, ranges, truth source and failing legs are all given, and the plant section is candid. The plants are truly wrong, in the stated sense (394 for vertex-preserving maps only). What is missing is item 3 above: the reader cannot tell that the random sample has no ambiguous child.

## Scope

- 1 895 of the 2 000 steps start at LNAs that are not roots of E-392. The result is mostly a new sample beside F-060's, not a non-author check of F-060's own steps. Suggested: "a non-author certificate at 2 000 further steps".
- The 0.15 % bound is for the walk distribution, as stated. It says nothing about ambiguous children.

## Required for acceptance

1. Say in the claim and the scope line that the random sample contains no ambiguous child (0 of the 1 551 classified; finish the remaining n = 11 indices or quote the partial count), and that this class is covered by recorded steps only.
2. Add the 129 listed E-392 steps as a mode of `skeptic_endmod.py`, and report the count. I get 129/129 YES in 33 s.
3. Change the Chair line under *Next* to match: 2 000 random steps (no ambiguous child) plus the 129 listed ones plus the 37 recorded ones, after removing any overlap between the last two.
