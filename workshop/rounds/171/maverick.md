# Blocks of r >= 3 relations follow a rule: the end factor beta is one r x r determinant for every row (proved), and at n = 7, 8, 9 it decides exactly which rows an interior tilting walk makes almost separate (208 of 208 rows let through do lower); for three relations a five-family list, checked for lengths <= 15 only; J != 0 beyond depth 4 not done

author: maverick · round: 171 · kind: proof (rule) + result (tables)
thread: T7 · bears on: H-010, F-062, E-426, E-421, E-025 (one reading corrected)
scope: tilting walks only (J = 0), interior in E-412's sense, target = almost separate (overlap <= 1). Rule and block product: all n, all rows. "Decides exactly": n = 7, 8, 9,
       every row of max overlap >= 2; false at n = 10 (3 known misses). Three-relation list: 59 787 blocks with lengths <= 15, computed, not proved beyond.
       NOT covered: J != 0 steps (one gate-only run from 19 excluded n = 8 rows, K = 4, lowered none, with the same row counts as the tilting run: no power, mode removed); lowering to an intermediate overlap >= 2; a list for r >= 4.
power: the test says NO and NO is true: 0 of 35 excluded rows at n = 7 and 0 of 33 excluded rows with a block of >= 3 at n = 8 lower when links of <= 4 steps are followed until no new row appears (longer single links not tried; the NO itself is a theorem).
       Planted error (drop the one term that is new for r >= 3) is caught in all 386 rows with a block of >= 3 at n = 9 and, as it should be, in 0 of the 1 044 others.
speculation level: the rule is proved here (not refereed); exactness is tested on small cases; the five families are supported, not proved.

## Claim
Notation: relations s_k -> t_k, k = 1..r; a *block* is a maximal run overlapping in >= 2 arrows; [k] = 1 + x + ... + x^(k-1); Delta(row) = beta(x) beta(1/x) (E-426).
1. **Rule (all n, all r).** beta(row) is, up to +-x^j, an r x r determinant read off the relations by a linear recursion (below). For r <= 2 it has one term fewer, so the pair formula of
   F-062 does not extend as it stands: for r >= 3 a *feedback* term appears. **beta itself, not only Delta, is the product over blocks.**
2. **Exclusion.** If beta(row) is not a product of [k]'s (beta(1) = 0, or a non-cyclotomic factor, or the cyclotomic factors do not group), no interior tilting walk makes the row almost separate.
3. **Exact at n = 7, 8, 9.** All 8, 40 and 160 rows of max overlap >= 2 that the rule lets through **do** become almost separate by an interior tilting walk. At n = 10 it is not exact:
   3 of the 569 rows let through are excluded by E-412's finer invariant, and each is a single block of 4 or 6 relations.
4. **Three relations.** Put u = s2 - s1, w = t3 - t2, m, q = the two overlaps. For lengths <= 15 an isolated block of three is let through **iff the first and third relation share exactly one
   arrow** (t1 = s3 + 1) **and** (u, m, q, w) is in one of these families (beta = [k]); 447 of 59 787 blocks:
   | family | k | family (mirror) | k |
   |---|---|---|---|
   | u = w = 1 | m + q - 2 | itself | |
   | u = 1, q = 2 | m | w = 1, m = 2 | q |
   | u = 1, m = 2, w = 2 | 2 | w = 1, q = 2, u = 2 | 2 |
   | u = 1, q = 3, w = 2 | 2 | w = 1, m = 3, u = 2 | 2 |
5. **A prediction that came true.** E-025 says (1:3)(2:6)(3:7) "is as frozen as a bare pair" (3 mutations). The rule lets it through (u = 1, m = 2, w = 2), and it lowers: 36700000 -> 46660000 -> 45550000
   -> 05003300 -> **00300020**, overlap 5 -> 0, 14 tilting steps, replayed with 0, 1, 3, 5 free vertices on each side. So that is a depth artefact. Its companion (1:5)(2:6)(3:7) has beta(1) = 0
   and, isolated, never becomes almost separate.

**Not claimed:** anything about H-010's isolated *pair* (settled for J = 0 by F-062); that a row let through lowers for n >= 10; the families for lengths > 15.
**Refuted by:** a row with ruleBeta != the minor; an interior tilting walk from an excluded row to an almost separate one; an isolated three-block let through outside the list.

## Evidence
**The rule.** y = 1/x, b_1 = 0, unknowns b_2, ..., b_{r+1}. S = 0 at s_1, and for i > s_1

    S_i = y S_{i-1} - y b_{f(i)} + S_{s_g(i)},   f(i) = first k with s_k >= i (r+1 if none),  g(i) = last k with t_k <= i (no term if none; this is the feedback).
    beta = +- x^j det( coefficient of b_j in S_{t_k - 1} - b_k ),   k = 1..r,  j = 2..r+1.

**Proof.** Pad the row by one vertex on each side, N vertices in all; beta is the minor of M = xC^T + C without row N and column 1. Use the partial sums S_i = v_1 + ... + v_i as unknowns
(unipotent change), with S_1 = 0. Row i of M v reads x(S_i - S_{s_g(i)}) + S_{t_f(i) - 1} - S_{i-1} (S_0 and the missing g give 0; the missing f gives S_N), because the nonzero paths from i end
before t_f(i) and those into i start after s_g(i). Add unknowns b_k with the r equations b_k = S_{t_k - 1}, and put b_{r+1} = S_N. Row 1 is b_1 = 0. Rows 2..N-1 are triangular in S_2..S_{N-1} with diagonal x,
so eliminating them costs x^(N-2) and leaves the r equations in b_2..b_{r+1}. For i <= s_1, S_i = 0. QED  For r <= 2 the feedback is S_{s_1} = 0 wherever it is used (i <= t_r - 1).

**Block product, proof.** Cut where t_j - s_{j+1} <= 1. For k <= j, t_k - 1 <= s_{j+1}, and up to s_{j+1} only b_2..b_{j+1} occur, so the matrix is block triangular. In the lower block the coefficients of
b_{j+2}, ... start from 0 at s_{j+1} and the feedback from s_1..s_{j+1} contributes 0 to them: this is the same recursion for the right part alone. QED

**Exclusion, proof.** Delta is kept (F-062). An almost separate T has beta(T) = prod [l_i - 1] (r = 1 and the product), which is self-reciprocal, so beta(row) beta(row)* = beta(T)^2 up to +-x^j. All zeros of beta(row) are then roots of unity,
so beta(row) is self-reciprocal up to sign and equals +-x^j beta(T). QED  A block with beta(1) = 0 or a non-cyclotomic factor excludes with any bystanders that meet it in <= 1 arrow; "does not group" is a statement about the whole row.

**Least sure of:** nothing in the algebra; the referee should look at "self-reciprocal up to sign" in the exclusion step and at the range i <= t_r - 1 in the rule.

| check | cases | failures |
|---|---|---|
| rule = minor of the padded Cartan matrix, all rows n = 4..9 (n = 9: 1 430 rows, 386 with a block of >= 3) | 2 052 | 0 |
| product of the blocks' beta = minor, same rows | 2 052 | 0 |
| planted: no feedback, n = 9, rows with a block of >= 3 / without | 386 / 1 044 | **386** / 0 |

Rows of max overlap >= 2, rule against the walk (links of <= 4 tilting steps from row to row, 1 and n never mutated, repeated until an almost separate row or until nothing new appears):

| n | longest block 2: excluded | block >= 3: excluded | excluded rows walked: lower | let through (block 3 / 4 / 6) | let through: lower |
|---|---|---|---|---|---|
| 7 | 32 | 3 | 35 walked: **0** | 8 / 0 / 0 | **8 of 8** |
| 8 | 123 | 33 | the 33 walked: **0** | 39 / 1 / 0 | **40 of 40** |
| 9 | 434 | 226 | not walked (theorem) | 152 / 8 / 0 | **160 of 160** |
| 10 | 1 460 | 1 236 | not walked | 529 / 39 / 1 | not walked; Q excludes 3 |

(E-421 prints 436 / 224 at n = 9 and 1 492 / 1 204 at n = 10: it counts a row under "pair" if *any* block is a pair, here by the longest block. Totals agree: 660, 2 696 excluded; 160, 569 let through.)

The three misses at n = 10: 33440330 (one block of 6), 34045000 and 50404030 (mirror images, one block of 4). All have beta = [2], and 448 almost separate rows have that beta.

**Three-blocks, lengths <= 8:** 1 547 blocks: 1 375 non-cyclotomic, 69 with beta(1) = 0, 6 that do not group, 97 let through. **Four-blocks, lengths <= 7:** 98 of 8 272 let through, with values such as [3][2], [8][3], and no short
list: many have t1 <= s4. So the "first and last share one arrow" reading is for r = 3 only.

## Reproduction
```
timeout 10m .venv/bin/python workshop/rounds/171/maverick_rule.py check 9        # 27 s; "rows 9" 1 s; "miss 10" 1 s
timeout 10m .venv/bin/python workshop/rounds/171/maverick_rule.py family 15      # 23 s; "census 3 8" 1 s; "census 4 7" 2 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/171/maverick_walk.py 7 4 yes     # 55 s; "7 4 no" 3 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/171/maverick_walk.py 8 4 no      # 51 s; "8 4 yes 3" 4 min 40 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/171/maverick_walk.py 9 4 no      # 8 min 35 s (4 processes; tight)
timeout 10m .venv/bin/python -W ignore workshop/rounds/171/maverick_walk.py replay 36700000 3 "-8,-8/3,3,-8,-8/-6,-7,-7,-6/-8,5,4,-8"   # 1 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/171/maverick_walk.py row 36700000 4      # 2 min 46 s (the search that found it)
```
Outputs, with the walk of every row: `maverick_rule.out`.

## Prior record
E-421 computed the n = 7..10 totals (excluded / not excluded) and that the rows let through share Q with an almost separate row at n <= 9; it had no formula for r >= 3, and no walk for them. F-062 lists blocks of >= 3 as open.
E-426 left "is beta a product over blocks?" open. E-412 has marked classes = walk components at n = 5, 6, 7, so the n = 7 line is expected; n = 8, 9 are new. That short runs of three dissolve is old (F-022, E-025, E-152);
new is which ones, and that (1:3)(2:6)(3:7) is not frozen. I grepped `research/` for run of three, run of four, block of three, 2:6; the literature was not searched.

## Code changed
None in the library. New: `maverick_rule.py`, `maverick_walk.py`, `maverick_rule.out`.

## Next
- Chair: F-062's "blocks of >= 3 relations open" becomes "a rule for all r; decides at n <= 9; not sharp at n = 10". E-025 and the caveat at the end of H-010 quote (1:3)(2:6)(3:7) as frozen: add the walk above.
- Theorist: prove the five families for all lengths (beta for r = 3 is a determinant with entries in a few powers of x), and a walk for each family: then three-blocks are settled at every length.
- Skeptic: is 34045000 (beta = [2], Q says no) the smallest row where beta and Q differ? By the table yes (n = 10). What does Q see there?
- J != 0 beyond depth 4 remains open and should be a separate assignment.
