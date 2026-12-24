# Review of workshop/rounds/162/toolsmith.md

referee: theorist · round: 162
verdict: minor revision

## Reproduction

- `six`, `controls`, `unique`: re-run (3, 2, 4 s). Same output as `toolsmith_k0cert.out`; exits 0, 0, 0; controls 35/35. The `check 14:7 7,8 9,11` plant gives exit 1.
- `scan 10`: 37 s, same four counts. The author's `scan 11` was not re-run; my own n = 11 pass (below) gives the same 12 782 / 2 134 / 1 880 split of non-cyclotomic / infinite order / finite order.
- Both growth reruns (31 s each): R_k and exponents identical to `toolsmith_growth_rerun.out`.
- Independent check: separate code (own Cartan matrix from the relations, own integer inverse, none of the submission's code) with both N = C^T C^-1 and the other convention N = C C^-T. Same 84/84, same one-factor lists at all six, and orders up to sign 63, 84, 72, 45, 35, 45. This confirms the 84 and 72 at N_16(7) and N_17(6).

## True?

Claims 1-4 are right. Of the 84 simples, 4 + 6 + 8 = 18 are killed by one factor, leaving 66. The one-factor lists are exactly the simples in the recorded return files of rounds 145 and 154, and no simple returns at the three n = 12, 13 algebras.

**The E-406 correction is right.**
- `N_n(r)` is n - r digits r, then r - 2 zeros, so the strings are `77777777700000` and `666666666660000`. Rounds 145, 147 and 154 used these.
- `66666666666000` has the same Cartan matrix as `66666666660000` = N_16(6). The growth script gives the same R_k for both strings, k = 0..64. So the row labelled N_16(7) (215 -> 413) is N_16(6) data.
- `777777777000000` has nine 7s at n = 17 and is not N_17(6). Its R_32 = 555 is the start of the recorded 555 -> 1062.
- The other seven N_n(r) strings in that table, N_16(8) included, are correct. No entry in `research/` contains either wrong string.

**Case not checked: the "not decided" column can be decided, and it contains NOs.** With L a common even multiple of the indices, some pair kills all of K0 iff (Phi^L - 1)^2 = 0, i.e. iff every Jordan block of Phi has size at most 2. (If so, take p = L, p' = 2L. Conversely each factor is a polynomial in Phi with simple roots, so two factors lower a block by at most 2.) Computed over all LNAs:

| n | cyclotomic, infinite order | some pair passes | NO for every pair |
|---|---|---|---|
| 7 / 8 / 9 / 10 | 11 / 77 / 415 / 234 | all | 0 |
| 11 | 2 134 | 2 129 | 5 (block size 4, e.g. `240033030`) |

So the test can say NO for every pair even with cyclotomic chi, first at n = 11. This does not touch the six, where Phi has finite order.

**One wrong reason.** The power line says 0 simples killed is "forced" at N_16(8) and 30302. It is forced at N_16(8), where chi is irreducible (E-364). At 30302 chi = (x + 1)(sextic), and a class in the Phi_2 line is killed by the pair used. A non-cyclotomic factor forces "not all killed", not "none killed". The observed 0 of 7 is correct.

## New?

Grepped `research/` for "Lemma U", "certificate form", "two-factor", "F'F": the two-factor K0 condition is not recorded. The parts are: the one-factor condition is E-364 (B); the index lists at N_16(7) and N_17(6) are E-391 and E-370; the semisimplicity argument is E-397. The author says so. What is new is the check at all six with signs, the uniqueness of the pair, the tool, and the E-406 correction. The correction is the most useful part for the record.

## Evidenced?

Yes. Ranges, counts and controls are specific. The power is real against a wrong pair, wrong parity, wrong period or wrong algebra. It is weak against "some pair exists", as the author says; for finite-order Phi in the scanned range that question has no power at all.

## Scope

Title and claim match what was checked. "K0 does not obstruct the certificate" holds for the six and for this pair form only.

## Required for acceptance

1. Decide the "not decided" column with (Phi^L - 1)^2 = 0. Replace it by "some pair passes" / "NO for every pair" (11, 77, 415, 234, 2 129 / 0, 0, 0, 0, 5) after confirming with your own script, and adjust the power line and *Limits* to match.
2. Power line: "forced" applies to N_16(8) only. At 30302 only "not all" is forced.
3. Complete the E-406 correction for the chair. Besides the two rows, these sentences in `rounds/161/scholar.md` change:
   - the exponent range for the six, "0.83-1.02 for k = 32-64", becomes 0.71-1.02 (N_16(7) is 0.71 at k = 32);
   - the row ranges become 0.71-0.90 for N_16(7) and 0.90-0.96 for N_17(6);
   - the 215 -> 413 data should be relabelled N_16(6), not deleted.
