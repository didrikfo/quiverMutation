# Review of workshop/rounds/169/toolsmith.md

referee: skeptic · round: 169
verdict: accept

## Reproduction

All seven listed commands were re-run, and every one matched.
- `table` (44 s): 32 rows, 0 different. Identical to the saved `.out` except for the times.
- `units` at all eight LNAs plus `--draw=6`: identical to the saved `.out` except for the times.
- `selftest`: 4 of 4 guard refusals, and dimension 0 at the three planted obstructions, as reported.
- `--plant=zero` gives 7/15 and 0/15. `--plant=free` gives 15/15 and 15/15.
- The original `theorist_natural.py` at N_15(3) gives 3/15 and 13/15 at 2, 4/15 and 15/15 at 3, 13/15 and 15/15 at 5, as stated.

`second` was re-run at N_15(3) only. For the other LNAs I read the saved `.out`.

## True?

Yes. I attacked the +-1 argument, since "every field" rests on it.

1. **Is every inversion logged?** I searched the four edited sources. The only field inversions in the code used are the two `pow` calls in `maverick_nu2.py` (rref, minimise) and the two in `experimentalist_twhh.py`. All four go through `qinv`. A float matrix inverse in `twhh` serves only the Euler characteristic check.
2. **Can a prime change a branch without being logged?** No. The pivot is the first nonzero integer found, and it is logged. If it is +-1 it is nonzero mod p. The entries passed over are 0 in Z, so 0 mod p. A column or a matrix without a pivot is 0 in Z. The same holds for the search for an entry to cancel in `minimise`. So the run mod p takes the same path.
3. **Is there a hidden coefficient?** A coefficient 2 in f_i that is never inverted would not be logged. I printed them: all nonzero entries of the maps f_i are +-1, and all entries of the cones K(P_i) are 0 or +-1, at all 16 rows.
4. **Does the gcd over several isomorphisms hide anything?** The argument would be valid with it, but it is not needed. At all 16 rows, every draw that is an isomorphism has only +-1 pivots.
5. **From prime fields to all fields.** The run is over Z, so it maps to every field. Hom dimensions and isomorphisms survive field extension, and the proof of Theorem N does not use the characteristic.

**Cases the author did not run.** Neither gives a counterexample.
- `prime l` for l = 5, 7, 11, 13 at all eight LNAs: all 64 rows have the dimensions of the table and full returns. (V3) fails at 2 places for N_17(6), (18,22), as over Q.
- The unedited r162 bimodule code (`TWP=2, 3, 5, 7`): dim HH = 1 at all 16 (p, q), for each of the four primes. This matters most at N_17(6), (18,22), where lifting rests on dim HH^22 = 1.

## New?

Yes. I searched FINDINGS, HYPOTHESES, RETRACTIONS and EXPERIMENTS for "every field", "any field", "characteristic", "over Q" and "pivot", and read the E-419 entry. E-419 says "F_P, F_1000003, F_32003, not Q". E-410 and F-061 are over Q, but for maps at simples, not natural maps. Nothing recorded covers this. In `literature/` I only listed the files that contain "characteristic" and did not read them; the claim is a computation at named algebras.

## Evidenced?

Yes. Algebras, pairs, dimensions, returns and pivot counts are given row by row. The *Power* line holds where I re-ran it: wrong pairs, zero map, planted obstruction, planted factor 6, guard. It also says what the return test does not see.

The weak point the author names is real: the obstruction o has one implementation. The HH dimension confirms its dimension over Q and, by my runs, at 2, 3, 5 and 7.

## Scope

The title and claim match what was checked. Two wording points, neither blocking:
- Claim 3, "every number that is ever inverted": the log keeps the isomorphism draws that succeed, not those that fail. Say "every number inverted in the computation used".
- When E-419 is amended, "over every field" belongs to the hypothesis of Theorem N at these eight LNAs with these pairs. It does not extend to step (H), or to the a > 0 half of "no CI model" at N_16(7), which the author rightly leaves open.

## Required for acceptance

None. The "every field" wording may go into the title, at the scope above.
