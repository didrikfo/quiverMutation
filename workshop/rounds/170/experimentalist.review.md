# Review of workshop/rounds/170/experimentalist.md

referee: skeptic · round: 170
verdict: minor revision

## Reproduction

All five commands re-run (the first four in parallel, so slower than stated: 5 min 12 s, 4 min 31 s, 5 min 14 s, 4 min 21 s; `hand` 1.6 s). `grams` and `hand` are byte-identical to the `.out` files. `exact`, `pieces` and `shrink` differ only in the per-row timings; every verdict, vector count, candidate count and SUMMARY line agrees.

## True?

Yes. I found no counterexample. I read `exact` line by line: the majorant S + d d^T, the window s^2 in [sig, sig lam^2], convexity, the 2^-60 rounding against EPS, the outward rounding in `short`, and the Krylov reconstruction of R are all sound. Floats remain only as starting points or scalings whose error cannot matter, and in the `signature` guard (`eigvalsh`).

Cases the author did not check (my scripts, built on the author's functions, so not an independent implementation):

1. **Other direction.** `exact(B, A)` enumerates in the other lattice with other generators. KNOWN-NO 12/12 NO, SEVEN 7/7 NO, 140 NO (111 vectors, candidates [0, 0, 0]); controls `exact(A2, A)` 20/20 YES. Signature (n-1, 1) also confirmed exactly, from charpoly signs, for a, b and a2 in all 20 rows.
2. **Parity count over whole key groups.** For the four certificate pairs I computed (number of odd classes, q_S) for every LNA in the key group, with the same factor g:

| group of | quipu of a | quipu of b | members with no quipu name |
|---|---|---|---|
| 54 (2302304000) | 2 of 4, on 24 | 0 of 4, on 8 | 16 with 2, 6 with 0 |
| 372 (2222240030) | 0 of 4, on 68 | 2 of 4, on 120 | 184 with 2 |
| 754 (2222302300) | 2 of 4, on 204 | 0 of 4, on 80 | 262 with 2, 208 with 0 |
| 54 (2222303030) | 12 of 16, on 34 | 4 of 16, on 12 | 8 with 4 |

The count is constant on all 8 quipu classes (550 LNAs), as H-024 predicts, so the certificate covers every cross pair in these four groups, not only the named ones. It also matches q_S one to one on all 1 234 members: here it is independent of q_S as an argument, but not finer.

3. **The planted bound tests nothing.** See *Evidenced?*.

## New?

The verdicts are old, and the submission says so (E-265, E-269, E-292, E-356, E-366, E-398). Grepped `research/` for eigenlattice, interval bound, interval arithmetic, parity, odd classes, C(x,x), even lattice, ker(Phi+1). Nothing found for:
- an interval or rational bound: E-366 ("no interval bound"), E-398 ("float bound (the weakest step)") and E-356 all name it as missing;
- a q_S-free NO at any of the 7: E-398 has "q_S alone carries 7". E-372 is the same kind of argument, on a planted form that is not an algebra; E-372 also already records that the 140 pair's (x+1)^2 forms are identical.

Both certificates are new.

## Evidenced?

The NO side: yes. Gram matrices, a witness vector and exact counts are given, and the 20 YES controls are the right guard against a false NO.

The *Power* plant: no. Every diagonal entry of S is 2, so a solution column has S(x,x) = 2 and M(x) = 2 + (a-b)^2 >= 2. The bounds used lie between 2.00 and 2.26, so half of one is at most 1.13 and no solution column can survive it, whatever the rest of the code does. "20 of 20 turn to false NO" was certain in advance. "Coarse" undersells this.

A fine plant does work, and it helps the author. Controls `exact(A, A2, k)`, all 20 rows, 2 min 37 s:

| bound times | still YES | false NO |
|---|---|---|
| 0.999 | 19 | 1 (n = 11, size 50) |
| 0.995 | 6 | 14 |
| 0.99 | 3 | 17 |

So the controls detect a bound that is too low by about 0.5 to 1 %.

## Scope

Title and claim match what was checked. Wording only, not required:
- "No float in the bound" is right; the script's "no floats in any verdict" should except the signature guard.
- `cycles/004/plan/toolsmith.md` is `workshop/cycles/004/plan/toolsmith.md`.
- The parity claim may be widened to the four whole key groups, citing this review. The first half of the experimentalist item under *Next* is then done for those groups only.

## Required for acceptance

1. Replace the half-bound plant in the *power* line with a plant that can fail either way: `shrink` factors 0.999, 0.995 and 0.99 on the 20 controls (under 3 min; expected counts above). Say that the factor 1/2 is vacuous because S_gg = 2.
