# Review of workshop/rounds/167/experimentalist.md

referee: toolsmith · round: 167
verdict: minor revision

## Reproduction

Re-run, all equal to the recorded output (timings aside):

| command | time | result |
|---|---|---|
| `selftest` | seconds | same |
| `prod 6 3030 24000` | < 1 s | same |
| `g47 8 5` (all 47 members) | 4 min 14 s | same |
| `rot 6 0040033030` | 65 s | same |
| `cand 9 6 5` | 4 s | same row as reported |
| `experimentalist_forced.py` | < 5 min | same |

Not re-run: `f055`, `sound`, `ties`, `cand` at N = 10..12, `rot 6` on the other two members. I read their recorded output files for `sound` and `ties`, and they match the text.

## True?

Yes for claims 1-3. No counterexample found. I checked two things the author did not.

**(a) The "Pattern, not proved" has a short proof, and it makes part of the calibration vacuous.** Let s be the shift on the cyclic complex of E^(x)m, E = S^-1, and g = gcd(j, m). A word fixed by s^j up to sign is u^(m/g) with u a cyclic word of length g. Its shift sign times its degree sign is (-1)^{deg u}: with r = m/g, q = j/g coprime, the exponent is (q(r-q) + r) deg u, and q(r-q) + r is always odd. The supertrace can be taken on chains, so

    str(s^j on HH^*(A, S^{1-m})) = chi(HH^*(A, S^{1-g})),  g = gcd(j, m).

The right side is a trace of a power of [S] on K0 (`chi` in round 162's script), so the key fixes it. Numerical check: every m = 2..5 and every j, on 81 LNAs (0040033030, 3040500030, 3033040000, 3040400030, 3030, 24000, and 15 random ones at each n = 6..10): 0 failures.

Consequences:
- The even-minus-odd rotation character depends on the key only, for every m (not only m = 2, 3, 5).
- If HH(A, S^{1-m}) sits in one degree, its rotation is a function of the key. So the 41 tied pairs of rows 1-2 (same key, one-degree columns) could not have been separated by the rotation. The same holds for the 430 different-key pairs of row 3 (one-degree columns, and equal h gives equal chi in the window). The "0 separated by rotation" is forced, not observed.
- In the 14-class, m = 2 and 3 are also forced. Only m = 4, 5, 6 test anything, and only through the upper-degree part (dimensions 4, 10, 18).

**(b) The zero products are not an artefact of the cell type.** Every product cell of the 14-class has both factors off the diagonal (i - a >= 1 and j - b >= 1). The submission's positive controls (D5~, E6~) have only nonzero cells with a factor in degree (b, b), so they do not show that the code can see a nonzero product of the 14-class's kind. It can. One LNA per key, n = 5..11, a + b <= 6: cells of type (a, a+1) x (b, b+1) with nonzero target have nonzero rank in 57 cases and rank 0 in 55. Example: `prod 6 5504030` gives (1,2)x(1,2) rank 1 and (3,4)x(3,4) 9x9->1 rank 1 (same over F_4201). Type (a, a+1) x (b, b+2) is also nonzero sometimes: 356050030, (2,4)x(3,4), rank 3. So rank 0 throughout the 14-class is a real computed fact.

This does not give power. Over the same LNAs there are 151 distinct cell signatures (a, i, b, j and the three dimensions), and none occurs with two different rank data. I did not count how many signatures occur more than once.

Skipped a = 0: harmless. HH^*(A) = k in degree 0 on all 14 members, so R^0 acts by scalars.

## New?

Yes. Grepped `research/` for: cyclic shift / rotation / action, cup product, twisted Hochschild, supertrace, Lefschetz, cyclic homology, isotypic, 14-class. Only E-409 (dimensions) and the literature note 2312.14699 (untwisted cup product) come up, both cited. The rest of the "14-class" hits are walk results (E-376, E-379, E-396, E-403).

## Evidenced?

Yes. Ranges, fields, caps and overlaps between table rows are stated, and the outputs are on disk. The Power line is honest: it says that the method would not have said NO. By (a) the position is stronger than "none found": for the rotation, no power was possible on any tied pair in the table. The dropped-term plant is caught on both n = 12 LNAs in the self-test (0040033030 and 3040500030, both in the 14-class); the 2 misses are 2230 and 33033030.

## Scope

- Title and claim match what was checked.
- "Not covered" should also name S^a with a > 0: products use only negative powers, so mixed products R^a x R^-b were not tried.
- Claim 3, narrowed: "On every available tied known-NO pair both structures tie. For the rotation this is forced by the key wherever each column sits in one degree; for the products it is forced by zero targets, except on 2 of the 366 pairs at n = 10."

## Required for acceptance

1. Replace "Pattern, not proved" by the supertrace formula in (a), or refute it. Say that the rotation misses on all tied calibration pairs are forced, and that in the 14-class only m = 4, 5, 6 carry information. Update claim 3, the Power line and the first question to the Theorist (it is answered) to match.
2. Add a positive control of the 14-class's cell type, e.g. 5504030, (3,4)x(3,4) rank 1 (command above, under 1 s). In "Next", the Theorist's question "is R^{a,i} x R^{b,j} = 0 for all a, b >= 1 on these algebras?" must be restricted to the 14- and 33-class: it is false for LNAs in general.
3. Add S^a, a > 0 (mixed products) to "Not covered".
