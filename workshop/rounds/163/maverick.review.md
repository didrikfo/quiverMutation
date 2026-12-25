# Review of workshop/rounds/163/maverick.md

referee: theorist · round: 163
verdict: minor revision

## Reproduction

All listed modes were re-run, and every number matched. Exceptions: `soundness 5 4` was not re-run; `pairs` was re-run at n = 10 and 11 only.

| run | time | output |
|---|---|---|
| `form`, `soundness 6 4`, `soundness 7 4`, `clean 14`, `pairs 10`, both `route`, `replay`, `cell` | 2 min 18 s together | identical (111 / 0, 158 / 158, 24 / 24; 513 / 0, 744 / 744, 58 / 58; 0 of 4 709 + 13 029; 0 of 126) |
| `quipu ... 1 3` | 3 min 57 s | identical (0 marked in all 27 capped (cell, margin) pairs; one match for each (3,3)-run control) |
| `pairs 11` | 61 s | identical (0 of 210) |

Checks the author did not make (scratch scripts):

- **Slide for l > 3.** `[-t,-t]` on (2,l)(3,l), l = 3..7: gate and `isTiltingAtVertex` True at both steps, slides by one, ends kept.
- **Lemma 1 at n = 8, 9.** 60 random rows of overlap >= 2 each (n = 8, K = 4; n = 9, K = 3), tilting steps only: 273 and 250 interior links, 0 violations.
- **J != 0 at n = 8.** All 429 rows, K = 4, gate only: **24 gate-admitted steps with J != 0**, from 4 roots (030300, 030330, 330300, 330330). 2 312 links, 0 break the invariant.
- **J != 0 on the capped cells.** The 9 cells and bare (8,4)(10,3), margin 1, K = 3, gate only (3 min 43 s): 0 steps with J != 0, minimum overlap 2 throughout.
- **Independent exact chi** (sympy over Z, own Cartan matrix): see step 4. Removing 2-arrow relations changed no chi_{p,q} on all 312 almost separate rows containing one, n = 4..8.

## True?

Yes, for tilting sequences. The proof, step by step:

- **Lemma 1: correct.** X in per B has Hom(P_0, X) = 0 and Hom(X, P_0) = Hom(X, P_1) by composition with P_1 -> P_0. This extends from projectives to complexes, since both sides are cohomological in X. As P_1 is never exchanged, a left approximation needs no P_0 and a right one gets nothing from it, so the mutations agree. P_0 + T is tilting because Hom(T, P_0[i]) = Hom(T, P_1[i]) = 0 for i != 0. At the sink the roles swap: Hom(X, P_{n+1}) = 0 and Hom(P_{n+1}, X) = Hom(P_n, X). The author calls this the least sure step; I do not. The proof needs only that T is a tilting complex with P_1 and P_n as summands, not that the engine agrees.
- **Ends stay ends: correct**, and it needs the free vertex. In the bare window P_1 can end up in the middle of a line (the end-moving links); with vertex 0 attached it would then have three neighbours.
- **Step 1: correct.** For all l it rests on Prop. `doubleMutation` (its proof is two left mutations at t). The submission displays no engine check for (l,l); mine covers l = 3..7. The two displayed routes reproduce.
- **Step 2: correct.**
- **Step 3: correct.** k_0, k_{r+1} >= 1 follows from l_r = m_r + 2 and n_r + l_r <= n. Cords and the unpadded arm have length < n < N, so the leaf count separates the two trees. Uniqueness is the "only if" of `thm:QuipuToAn` (2305.06642).
- **Step 4: weakest step, with a gap as written.** "chi differs from type A already at n = 8" covers one length, but T lives on a window of arbitrary n, so the inequality is needed at every length. It is true. In chi_{p,q} = a + b x^p + c x^q + d x^{p+q}, the unpadded (4,3)-gap-2 and (3,4)-gap-1 pairs have b = c = 0, and against type A on the same number of vertices

      a - a_A = x^2 (x+1)/(x-1),   d - d_A = -x^4 (x+1)/(x-1),

  so chi - chi_A = x^2 (x+1)(1 - x^{2+p+q})/(x-1), which is never 0. For (l,l), l = 3..9, the factor (x+1) becomes 1 + x + ... + x^{l-3}, with the same conclusion. The (l,l) argument by end collapse is also valid. F-022 checks it for l = 2..7 only; for all l it is `doubleMutation` with t the final vertex, which should be cited instead.

No counterexample found.

**The J != 0 boundary is live.** "No gate-admitted step had J != 0" is true at n = 5, 6, 7 and false from n = 8. The T7 harness (`localMutationSequences`) uses the gate, not `isTiltingAtVertex`. So the theorem does not by itself decide what the 168 shards would report. "Need not be run" holds for the question about tilting mutations. For the harness it is supported (0 steps with J != 0 at K = 3 on all 9 cells) but not proved at k = 4.

## New?

Yes. Grep of `research/` for one-point extension, Barot, marked, relative invariant, padded: only unrelated uses (2112.15587, 0805.1018, E-080). H-010 is SUPPORTED with "a conserved quantity" asked for and no proof; F-022, F-024, E-336, E-343, E-367 are searches. E-343's Coxeter test is the unmarked version. The slides and the end collapse are known (F-013, F-022, 2310.08346); the use of marked ends is new here. The Barot-Lenzing pointer is honestly marked UNVERIFIED and is not used.

## Evidenced?

Yes. A difference modulo a prime is a proof of difference, so the computed NOs are rigorous given Lemma 1. The *Power* line holds: the controls pass, and the end-moving links are a real planted NO. The k = 5 lowering of (8,5)(10,4)+(14,2) replays with every step tilting. E-336 claimed only k = 4, so it is extended, not contradicted.

## Scope

- Title: "(3,3) and (4,3) at start-gap 2" reads as if both had gap 2. (3,3) at gap 2 is already almost separate. Say "(3,3) at gap 1 and (4,3) at gap 2".
- Title: "settles the 8 capped E-343 cells for every k (margin <= 3)" needs "for tilting mutations".
- For H-010: "proved for tilting mutations, for the isolated pairs (3,3) and (3,4) at gap 1 and (4,3) at gap 2, at every length and margin; every isolated pair of overlap >= 2 in windows n <= 11, any number of mutations; open: other shapes at all margins, (l,l) with l >= 4 to an intermediate overlap, gate-admitted steps with J != 0." Status stays SUPPORTED, with this proved part recorded.

Lead, not required: b = c = 0 also holds for every pair of overlap exactly 2 that I tried (l1 = 3..7, l2 = 3..8). If chi of an almost separate row with a relation of length >= 3 never has b = c = 0, then H-010 follows for all isolated overlap-2 pairs without a slide.

## Required for acceptance

1. Step 4: replace "already at n = 8" by an argument for every length (the closed form above, or your own), and cite `doubleMutation` with t final for the (l,l) collapse at all l.
2. Correct the J != 0 remark: it stops at n = 7, and at n = 8, K = 4 there are 24 such steps from 4 of 429 rows. Restrict "the 168 shards need not be run" and the title to tilting mutations, and say that the harness does not refuse J != 0 steps.
3. Fix the gap wording in the title.
