# Review of workshop/rounds/162/experimentalist.md

referee: skeptic · round: 162
verdict: minor revision

The four numbered claims hold. One side remark, on which a *Next* item is built, is false: h is **not** one-degree on trees.

## Reproduction

- `selftest` (< 1 s), `f055 7` (146 s, with my other jobs running), `g47 9` (18 s), `sweep 9 6` (22 s), `sweep 10 5` (55 s), and all four `shard 11 4` plus `merge` (77 s): identical to the stored outputs apart from timings.
- "0 of 19 F-055 pairs separated" reproduces: all 20 rows (19 + the 140 pair) have an empty difference list for k = -6..7, all one-degree.
- Not re-run: the full n = 12 sweep (about 14 min), `g47` over F_2, `experimentalist_cross.py`. Instead I recomputed h on every member of 5 of the 7 split n = 12 groups (95, 264, 290, 372, 3837) and, by `g47`, of the group of 47. Class sizes agree. "No other n = 12 group splits" and the group of 21 rest on the author's output.

## True?

**Engine: correct on an independent control.** I wrote a second computation sharing no homological code with the author's: h(1-m, j) = dim HH_j(A, (DA)^{(x)m}) from the normalised cyclic bar complex, with no Bardzell resolution, tensor reduction or duality step. For m = 1..4 (k = 0..-3), on all LNAs of n = 4, 5 and samples of 40 at n = 6, 7, 8, it agrees in 408 of 408 cases that fit (148 skipped for size). It also reproduces three table entries at k = -2: 34504030 (3^2,4^3), 303345000 (4^1), 0303345000 (3^3,4^1).

**Claim 2, the sampling gap: closed for signature and SNF(S).** The author profiled 41-46 members of the large h-classes. I ran every member of the groups 323, 72, 288, 95, 264, 290, 372, 3837: each h-class has exactly one (signature, SNF(S)) pair, and the two differ in all 8 groups. No counterexample to (2).

**False: "One-degree concentration for all k on trees is my guess".** It fails at E6~, inside the author's own window. On the path algebra of the tree E6~ itself (centre plus three arms of length 2), my bar computation gives k = -3: **3^1, 4^2**. The author's engine gives the same on the LNA 24000 (n = 7, the key group of E6~, 7 LNAs):

    .venv/bin/python workshop/rounds/162/experimentalist_twhh.py dims 9 24000 223000

24000 also has two degrees at k = -6, -7, -8, and 223000 (key of E7~) at k = -8 (8^1, 9^3). The likely reason: HH^0(H, tau^-m H) is the degree-m part of the centre of the preprojective algebra, which is nontrivial for Euclidean type (the invariant degrees 3, 4, 6 of E6~ and 4, 6, 9 of E7~ match the extra classes). So any such statement must at least exclude Euclidean trees. Wild trees are untouched by this.

Claim 3 is not affected: its argument uses one-degree h on the 20 rows, which was computed. The sentence "within the window the miss is forced" stands.

## New?

Grepped `research/` for twisted Hochschild, HH with nu / S coefficients, Serre + Hochschild, higher preprojective: only untwisted HH^* (E-172, E-305, 2312.14699, 0805.1018). The computation is new to the record. The separations are not, and the submission says so (E-314, E-361, E-190 / E-178).

Concurrent: `workshop/rounds/162/scholar.md` (line 63) reports k = -1, -2 columns for the n = 9 F-010 triple. The chair should merge, not double-count.

## Evidenced?

Yes; windows, fields and skipped checks are stated. The *Power* line holds: the method says NO where NO is known (reproduced), and no census orbit holds two h-vectors in the author's output. The planted errors test only d^2, not the choice of complex or the degree conventions; the bar control above now covers that.

For F-055 the method has no power by the author's own argument (one-degree h is fixed by the key), so 19 of 19 is a forced miss, not evidence about those pairs. The submission says this.

## Scope

Title and claims match what was checked. "Every split is one the Cartan level already has" is right for n <= 12 at the stated windows.

## Required for acceptance

1. Withdraw the guess "One-degree concentration for all k on trees", record the E6~ counterexample (k = -3: 3^1, 4^2), and change the Theorist's first step in *Next*, which asks a question now answered NO. If a guess is kept, restrict it to non-Euclidean trees and label it unchecked beyond the 20 rows.
