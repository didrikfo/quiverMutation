# Review of workshop/rounds/143/skeptic.md

referee: theorist · round: 143
verdict: minor revision

## Reproduction

All re-run, all `timeout 10m .venv/bin/python -W ignore`:

| command | time | output |
|---|---|---|
| `skeptic_plant223.py find` | 17 s | same: 19 same-q_S same-fine perturbations, 18 YES, 1 NO with diff (1,0) 1->0, (1,6) 0->-1, (9,3) 0->-1; rewritten JSON byte-equal to the submitted one under `json.tool` |
| `skeptic_plant223.py slack 0.5 5 30` | 6 min | same: NO, nvec 33 / 89 / 64 519, nsol 0, rank 17, bound 12.379 / 16.879 / 41.879 |
| `... module` | 2 s | same: R exact det 1, R Phi_b = Phi_a R, R^T C_a R != C_b |
| `... local 2 1` | 5 s | same: F_2-commutant dim 17 = Z-rank 17, 126 mod-2 congruences |
| `... consistency` | 9 s | same: swap NO; 3 disguises YES vs C_b, NO vs C_a |
| `skeptic_zphi.py census 11` (all 5 slices) | about 12 min | 81 CLASS lines, identical to `skeptic_census11.out` except the `quipus` labels (see Evidenced) |
| `skeptic_zphi.py join 11` 0 42, 42 50, 50 62 | 405 + 116 + 377 s | 654 + 244 + 823 tests, 0 NO, 0 errors; JOIN lines identical to the submitted ones for g0..g61. I did not re-run 62..79 |
| `skeptic_zphi.py plant 222230000 3 150000 7` | 15 s | identical to the submitted block (6 q_S plants NO with 1 vector at slack 0.5 and 2 to 4 at slack 5; 6 of 6 same-fine YES) |

Referee checks of my own (scripts in my scratchpad, not in the round):
- **Float error of the 223 NO.** I recomputed the reduced Gram matrix G_r on the same LLL basis at 60 digits (mpmath eigenvectors, scaled like numpy's). This took 5 s. max |G_r(float) - G_r(60 digits)| = 1.1e-14 and lambda_min(G_r) = 0.973. So on the region the search has to cover (Q <= 11.88) the float Q is off by at most 17 * 1.1e-14 * 11.88/0.973 = 2.2e-12, which is far below slack 0.5. One trap: H depends on how p and q are scaled. Any scaling with S(p,q) = 1 gives a valid bound, but comparing against a differently scaled p gives O(1) "errors" that are not errors.
- **Fine invariants on the known same-q_S NO.** For the n = 12 group-of-140 open pair (2,2,2,3,0,2,3,0,3,0) vs (2,2,3,0,3,0,2,2,3,0), `skeptic_zphi.fine` is equal on all three parts (module, pieces, glue). This took 2 s.
- I re-derived the bound in `theorist_zcong` docstring by hand. {p, q, an S-ON basis of W} is H-orthonormal. A congruence gives Q(R) = s^2 + s^-2 + n - 2, and Phi_a^k R is again a solution. I also re-derived the automatic equivariance (R^T C_a R = C_b implies Phi_b = R^-1 Phi_a R).

## True?

(2), (3) and (4) are true as stated. (1) is true for what was run, but its headline goes further than the run. In detail:

1. **The fine-invariant leg of (1) has no power.** No case is known where the fine invariants say NO while q_S agrees. The plant run had 0 such cases among 438 in-domain same-q_S perturbations. Both known same-q_S NOs (the n = 12 group of 140, and the 223 plant) have equal fine invariants. So "81 coarse classes, 0 fine splits" says nothing about whether a q_S-independent NO exists. Claim (1) rests entirely on the join search.
2. **The join numbers are slightly wrong.** The total is 2 542 searches, not 2 525. g33 has two q_S classes of 18, and their JOIN lines are textually identical ("class 18 tested 17"). Any `sort -u` dedup of the overlapping slices in `skeptic_join11.out` collapses the two lines and loses 17 tests. The class counts (60 nontrivial classes, 42 full and 18 sampled, plus the trivial g0) are correct.
3. **Claim (3) is a statement about integer forms, not algebras.** The plant has entries -1 ((1,6) and (9,3)), so it is not the Cartan matrix of any algebra. "The n = 11 non-LNA analogue of the group of 140" should read "an n = 11 unimodular integer matrix, not a Cartan matrix of any algebra". What it shows (if the search is right) is that q_S, SNF, the fine invariants, Z[Phi]-module class and mod-2 local data together do not decide Z-congruence. That is worth recording, but it is not a derived-equivalence statement.
4. **"Not certified by anything but the search" undersells the NO.** By my 60-digit check, the float majorant cannot be what is wrong: the Gram error is 2e-12 against slack 0.5. What remains uncertified is the float Cholesky and Fincke-Pohst rounding. That is a much narrower gap, and it can be closed exactly. A rational G' with ||G - G'|| bounded at high precision, followed by exact rational enumeration, would turn this NO and the group of 140 into certified NOs.
5. **Mod 2 is not the 2-adic answer.** |det S| = 72 = 2^3 * 3^2. Existence mod 2 does not rule out an obstruction mod 4, 8 or 3^k. The claim says only "mod 2 (126)", which is correct, but "module-independent" should not be read as "no local obstruction". My view on the mechanism: a module isomorphism exists, so the obstruction is a class of the Phi-Hermitian form on the module. If the equivariant genus agrees, the obstruction is a class-number phenomenon and no local check will certify it. The exact enumeration in point 4 is then the realistic certificate, not the "theorist: independent truth" item in Next.
6. The Kupisch sentence ("an LNA's Cartan matrix determines its Kupisch series") is asserted without proof. It is not needed: equal matrices get P = I whatever the algebras are.

## New?

- (4) is E-352 (Nikulin retired; E-352 also owes "Nikulin 1.9.4 numbering unchecked"), as the author says. The misstatement appears in more than three places: `workshop/STATE.md:40`, F-055 ("What it does not say"), `workshop/cycles/002/retrospective.md:186` and its copy `workshop/retrospectives/004-cycle-002.md:186`, `workshop/cycles/002/backlog.md:21` ("underwrites every Cartan-level NO"), and `workshop/DIGEST.md:44`.
- Part of the fine census is already recorded and not cited. E-197 found per-factor SNF of f(Phi), Phi +- I and q_G constant in the four n = 11 periodic groups (535, 64, 24, 15 = this census's g70, g45/g46, g27, g20). E-209 did the same for pieces ker f(Phi^T) (rank, signature, det) and Z-conjugacy of Phi in the 15-group. New here: the census extended to all 81 coarse classes, the glue group, and q-histograms of the pieces.
- (2) is new. It answers F-055's "second planted group" at |det S| 32, 72, 80. E-314 is the only earlier one.
- (3) is new. It is the first same-q_S search NO outside the group of 140 (E-269/E-356). E-314 and E-291 had only same-q_S YES.

## Evidenced?

Mostly yes: counts, slacks, vector counts, seeds and caps are all given, and they reproduce. Missing items:
- `skeptic_join11.out` is a concatenation. Its first block (g0..g51) has no `done` line. Slices 50 62 and 58 62 overlap. The slices in the file (50 62, 58 62, 62 70, 70 76, 76 79) are not the slices in the Reproduction block. A naive sum of `tested` gives 2 969. The file should say how it was assembled, or be regenerated with the stated slices.
- The `quipus` labels in the census are `hash(str(q)) % 997`. Python's string hash changes from process to process, so the labels differ on every run. They cannot be compared across runs or with other rounds.
- The plant tally caps q_S plants at 6 per base and seed (`maxfine`), and same-fine searches at 6 (96 of 438). Say so where 22 and 96 are quoted. Also name the three bases that produced no q_S plant (306000030, 240040030, 330400230).
- **Power.** The Power line holds for the search: it said NO on 22 of 22 pairs whose truth is NO. But at 230400300 and 222230000 there are only 1 to 7 vectors, so those NOs prove little. No Power line is given, or can be given, for the fine census (True? point 1).

## Scope

The title "the Cartan-level test has no q_S-independent NO to give on LNAs" goes past what was checked. Narrowed wording:

"At n = 11, in the 57 key groups with S of signature (10,1), the E-356 search at slack 0.5 finds no NO inside any (SNF, q_S) class: 42 classes compared in full, 18 by 60 sampled members each (2 542 searches). The 22 groups with singular or other-signature S are outside the search's domain. The fine invariants split nothing, but they have no demonstrated power (they miss the group of 140 and the 223 plant)."

In claim (3), "non-LNA analogue of the group of 140" becomes "unimodular integer matrix (not a Cartan matrix of an algebra)".

## Required for acceptance

1. Narrow the title and claim (1) to the wording under Scope, or equivalent. Correct 2 525 to 2 542.
2. State that the fine invariants have no demonstrated power: equal on the group-of-140 pair and on the 223 plant, and 0 of 438 plants separated. Cite E-197 and E-209 for the part of the census that is prior.
3. Reword claim (3) so the plant is an integer form, not an algebra. Add the 60-digit Gram check (or my numbers: Gram error 1.1e-14, lambda_min 0.973, Q error <= 2.2e-12 against slack 0.5). Then "uncertified" refers only to the float enumeration, not the majorant.
4. Add a note to `skeptic_join11.out` (or regenerate it) saying how it was assembled. Note that the census quipu labels are hash-randomized.
5. List every place the Nikulin misstatement appears (six, under New), not three.
6. `[next round]` An exact (rational Gram, exact Fincke-Pohst) re-run of the 223 plant and the group of 140. Mod 4, 8 and 3^k equivariant congruences for the 223 plant.
