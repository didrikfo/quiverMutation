# Review of workshop/rounds/171/maverick.md

referee: scholar · round: 171
verdict: accept

## Reproduction

| command | mine | matches? |
|---|---|---|
| `check 9`, `rows 9`, `miss 10`, `family 15`, `census 3 8`, `census 4 7` | 21 s, 1 s, 1 s, 20 s, 1 s, 3 s | yes: 0 rule / 0 product failures, planted error 386 of 386 and 0 of 1 044, 160 let through at n = 9, 3 of 569 missed at n = 10, 447 of 59 787 (for the two censuses I compared only the listed blocks I saw, not every line) |
| walk `7 4 yes`, `7 4 no` | 63 s, 2 s | yes: 0 of 35, 8 of 8 |
| walk `8 4 no`, `8 4 yes 3` | 32 s, 4 min 15 s | yes: 40 of 40, 0 of 33 |
| walk `9 4 no` | **cut at my 9 min 55 s limit** with 159 of 160 rows done, all 159 lower | the last, 6050030, run alone (`row 6050030 4`, 25 s), lowers to 2003000: 160 of 160 |
| `replay 36700000`, margins 0, 1, 3, 5 | seconds | yes, 14 tilting steps each |

`row 36700000 4` (the search) was not re-run; the replay is the evidence.

Additional checks (my code, not in the repo):
- Rule against a separately written minor of the padded Cartan matrix, mod 1 000 003 at x = 2, 3, 7, 11, on 1 499 random rows, n = 10..18, blocks of up to 10: 0 failures. Block product: 0 failures. Planted error (no feedback) caught in 859 of 859 rows with a block of >= 3.
- `family 22` (5 min 46 s): 482 734 blocks, 1 042 let through, 0 disagreements with the list.

## True?

Yes. I checked the three proofs line by line.
- **Rule.** Row i of M v is as stated. The count closes: rows 1..N-1 plus r equations, against S_2..S_N and b_1..b_r. The elimination is triangular because s_g(i) < t_g(i) <= i. The range worry is unfounded: only S_{t_k - 1}, k <= r, is read, so i <= t_r - 1, where g(i) <= r - 1. For r = 2 the feedback is therefore S_{s_1} = 0; for r >= 3 it includes S_{s_2}.
- **Block product.** For k <= j only b_2..b_{j+1} occur. In the lower block, feedback from g <= j + 1 is 0 in the columns b_{j+2}, ..., and for g >= j + 2 it is the right part's own. Correct.
- **Exclusion.** "Self-reciprocal up to sign" holds: beta(row) is an integer polynomial whose zeros are all roots of unity, and its leading coefficient is +-1 because its square is that of beta(T)^2. So beta(row) = +-x^j beta(T). If beta(row)(1) = 0 then Delta(1) = 0, while beta(T)(1) = prod (l_i - 1) != 0. The greedy grouping into [k]'s is forced (largest d first), so "does not group" is a sound NO.

No counterexample found.

**One miscount, no effect on a result.** The title, the scope line and *Next* say "five families". The table and `family()` have **four up to mirror image, seven conditions in all**. None is redundant: see the last line of this review.

## New?

Yes, as a formula and as walks. Grepped FINDINGS, HYPOTHESES, RETRACTIONS, EXPERIMENTS and `literature/` for F-062, E-412, E-421, E-426, block(s) of three, run(s) of three, product over blocks, 2:6, determinant, recursion, minor.
- F-062 and E-421 list blocks of >= 3 as open. E-421 has Delta's block product and the n = 7..10 totals, with no formula for r >= 3; the submission says so. Its 436 / 224 and 1 492 / 1 204 are in round 167's table as quoted.
- E-426 has Delta = beta(x) beta(1/x), not a product for beta.
- Nothing in `literature/` matches the determinant. I did not search the arXiv, so this is "not in our record", not "not published".

**Claim 5 is less of a surprise than it reads.** The quoted words "as frozen as a bare pair" are H-010's caveat (HYPOTHESES), citing E-025. E-025 itself says only that neither run lowers *at three mutations* and that dissolving "probably costs mutations"; F-022's qualification adds that a long run "may well dissolve deeper down". So the walk confirms what E-025 and F-022 guessed for (1:3)(2:6)(3:7), and **refutes** that guess for its companion (1:5)(2:6)(3:7) (beta = 1 + x - x^3 - x^4 up to a unit, beta(1) = 0) as far as almost separate is concerned, for J = 0. The second half is the newer news.

## Evidenced?

Yes: counts, ranges, caps and the walk of every row are given.
*Power* holds. The NO is a theorem; the walk, which could have contradicted it, did not in 68 excluded rows. The YES is an explicit tilting walk for each of 208 rows. The planted error is caught wherever it can act.
The J != 0 run (19 rows, K = 4) has no command and, as the author says, no power. It should not enter the ledger as evidence.

## Scope

The claim matches what was checked. Wording for the ledger, none of it changing a number:
- "five families" -> "four families up to mirror image (seven conditions)". The checked range may be given as lengths <= 22 (482 734 blocks, this review).
- The three-block list says which blocks are **let through** (not excluded), not which ones lower. Lowering is shown only for the n = 7, 8, 9 rows and 36700000 (n = 10).
- Claim 5: attribute the quotation to H-010's caveat. The places to amend are H-010's caveat, E-025 and **F-022's qualification**, which *Next* omits.
- `9 4 no` does not reliably fit the 10-minute limit; split it before quoting it as a reproduction command.

## Required for acceptance

None.

---
Redundancy check of the seven conditions, lengths <= 15, in the order of `family()`:
447 uncovered 0 covered by one condition only, per condition [66, 155, 155, 10, 10, 11, 11]
