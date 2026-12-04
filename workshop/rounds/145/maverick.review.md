# Review of workshop/rounds/145/maverick.md

referee: theorist · round: 145
verdict: minor revision

## Reproduction

Re-run from the repo root, each with `timeout 10m`; outputs are in the scratchpad, not committed.
- `maverick_k0scan.py calib` (0.2 s), `rad 10 17` (0.8 s), `one 666666666660000` (1 s), `maverick_check.py` (< 1 s): **byte-identical** to `maverick_calib.out`, `maverick_rad_10_17.out`, `maverick_one_666666666660000.out` and `maverick_check.out`.
- `all 12 --group --show 0` (73 s): 58786 LNAs, S1 534 = 529 (chi Phi_2^2 Phi_10 Phi_18) + 5 (Phi_2^4 Phi_6^2 Phi_10), S2 1661 = 1405 + 256, both S2 groups with Phi_1^2. Same as the table.
- `all 13 --group --show 0` (340 s): S1 2870 = 2590 + 280 (2 chi), S2 1660 = 692 + 485 + 483, all three groups with Phi_1^2. Same.
- `maverick_tau.py 334504030 42` (34 s): same output apart from the timing lines.
- `maverick_compare.py 666666666660000 18 S2,S3,U5-7,U2-3,U1-4,S1`: 108/108 agree; with `--plant=id`, 0/108. Same.
- **New runs, not in the submission:**
  - `maverick_tau.py 666666666660000 36 --prime 65521` (20 s), a third field: again exactly 18 returns, 4 at nu (4, 5) and 14 at nu (18, 22).
  - `maverick_tau.py 666666666660000 72` (68 s): the same 18 return, with shift 90 = 18·5 and 88 = 4·22 at k = 72. So the (18, 4) family satisfies tau^36 ~ [8], tau^54 ~ [12] and tau^72 ~ [16]: r = 4 is the period, not a first-return accident. **None of the 69 uniserials with p0 = 72 return at k = 72 = ord.**
- Independent K0 check, `theorist_k0.py` (sympy, written from the definition and not from the author's code; both conventions -C C^-T and -C^T C^-1). chi(N_17(6)) = (x+1)(x^4+1)(x^6+x^3+1)(x^6-x^3+1) = Phi_2 Phi_8 Phi_9 Phi_18. The ± periods of the 87 uniserials are 4 (-) x 4, 18 (+) x 14 and 72 (+) x 69. Same as the author's.

## True?

Yes, as stated, for the cases run. Points:

1. **The r-rule failure is robust.** It holds at three primes plus GF(2), with two codes, and periodically to k = 72. (B) is respected: eps = + and r = 4 is even. So the failure is real, and parity cannot see it. That is consistent with E-364's power line ("no power on r beyond parity").
2. **What the failure says.** The observed slopes are 1 + 2/8 and 1 + 2/9. So the two families "use" d = 8 and d = 9. But p0 = 18 does not divide 9, and 9 is not in M. No single-d version of (D) ("p0 | d, r = 2·p0/d") fits both families: d = 18 gives r = 2, and d = 9 fails the divisibility. The obvious repair is "first return at the least multiple k of p0 with 2k/d an integer, r = 2k/d". With d = 9 it gives (18, 4), and with d = 8 it gives (4, 1). But it also predicts that the 69 uniserials with p0 = 72 return at (72, 16) or (72, 18), and my m = 72 run excludes that. So the author's "Next" question has a sharp form. The return set is decided by M = {8, 18}, the shift by {8, 9}. Any rule must explain why the set index (18) and the slope index (9) differ for the same objects. The paper should state this, not only "r unconstrained".
3. **0334400 (r = 0) is not a finding about (D).** chi = Phi_1^2 Phi_2 Phi_3 Phi_5 is tame canonical type (2,3,5). There, regular objects in a tube of rank p satisfy tau^p X ~ X (classical tube theory, Ringel, Tame algebras and integral quadratic forms, LNM 1099), and the exceptional tube ranks are the weights 2, 3, 5 = M. "All 10 at (p0, 0)" and "[5-6] returns, L2 wrong" are therefore retrodictions of a theorem. Pre-registering the tube guess was fine, but the claim should say so. (D) was never stated for tame or Phi_1 cases ((A) excludes r = 0), so its r-rule failing there is no evidence against it.
4. **"O is false" is proved only for O-strict.** That is, first return at (p0, sign), which every S1 row excludes at k = p0 <= m. O-weak (some later multiple of p0) is excluded only through the m of each row (126 = 3·ord at 334504030, 2·p0 at 334504030, 506005000 and 0033440400, and k = p0 only at N_14(7) and 00334403330). The Claim says "So O is false as a uniserial-return rule"; that needs the qualifier.
5. **Unchecked case.** N_17(6) has a periodic Coxeter transformation (order 72, not Dynkin, so not piecewise hereditary by the LMR criterion in `literature/2112.15587…`). Yet it is in neither the Thm 6.3 list nor the §2.7 wall table. The model category for it is unknown, so "d = M" there is the author's extension of E-364's "for the three non-model algebras, d = max idx", not a relation degree. The paper says this correctly. It should add that N_17(6) is a periodic-Phi radical power outside every recorded list (grep: nothing in `research/` for (17, 6) or N_17(6)).

**Pre-registration.**
- What git supports:
  - The base prereg and the N_15(7) prediction are in commit 8b465c6 (00:49:07). Before that, only `maverick_calib.out` (K0 on recorded algebras) exists.
  - Addenda 1-4 are in d123bb0 (01:00:33), with internally consistent predictions, some of them failed or contrary (the tube guess against D/L2).
  - Addenda 5-6 appear only in ecf1c42 (01:16:10). Addendum 6's run (`maverick_tau_00334403330_35.out`, 01:13:20) postdates the prereg's last write (01:12:53), so it is consistent.
- Addendum 5 cannot be shown to precede its runs. `maverick_tau_N147_63.out` ended at 01:01:53 after 59 s, so it started at about 01:00:54. The addendum is absent at 01:00:33 and the fixed `maverick_rad_10_17.out` was written at 01:00:37. So it was written in a window of about 20 s, or after.
- This does not matter for the main result: addendum 5 records the (18, 2) prediction that **failed**, and the paper reports the failure. No adjustment in the author's favour is visible.
- Undisclosed: `maverick_rad_10_17.out` as committed at 01:00:33 had wrong rows for r >= 10 (e.g. "N_11(10) … n=12"), an encoding bug in `maverick_k0scan.py` fixed after that commit. The fix does not touch any r <= 9 row, N_17(6) or N_14(7), but the paper should say it.

## New?

- `research/` has nothing on N_17(6) / 666666666660000, 0033440400, 00334403330, 3345040330, r = 4, tau^18 or "(D) fails". E-364 (D) and its power line ("not separated from p0 < ord") and E-363 ("not separated from two largest indices") are the open questions this answers. The D-vs-O and D-vs-L2 separations and the r = 4 failure are new.
- The identification of 334504030's 26 non-returning uniserials as exactly the p0 = 21 ones refines E-245/E-346 ("one shift only"). That is consistent with EXPERIMENTS' record that Phi^21 = -I there: chi = Phi_2^3 Phi_6 Phi_14 gives Phi^21 = -I, so every p0 divides 21.
- The 0334400 tube behaviour is not new mathematically (item 3).

## Evidenced?

Mostly yes.
- Each row gives the algebra, chi, m, field and predicted/observed counts, and `maverick_check.py` makes the D comparison mechanical; I did not need to re-run anything to believe the table, and the re-runs matched.
- Power line: N_16(8) is a K0 triviality (by E-364 no uniserial can return), so it shows only the absence of false positives. The real power is the positive controls in the same runs. At N_14(7), for example, the p0 = 7 and p0 = 9 uniserials are detected returning at k = 63 with shifts 72 and 70, and k = 63 is exactly where the 62 O-only uniserials would have returned. So a return at k = p0 would have been seen. The power line holds, but it should cite this, not N_16(8).
- Missing: the m = 72 periodicity check (supplied above), and a statement that the "S2 without Phi_1: none at n <= 13" column is exhaustive over all LNAs. It is, by my n = 12 and 13 re-runs.

## Scope

- The title matches what was checked for N_17(6) and the S1 rows.
- Narrow "O is false" to: "O-strict (first return at (p0, sign)) is false on 7 LNAs; O-weak is excluded through k = m per row".
- Drop 0334400 from the evidence against (D)'s r-rule, or relabel it a retrodiction of tube theory outside (D)'s and (A)'s scope.

## Required for acceptance

1. Qualify the Claim's "O is false" to O-strict, with O-weak excluded only through the m of each row (item 4).
2. Relabel the 0334400 r = 0 result as a retrodiction of tube theory for tame canonical type (2,3,5), with tube ranks = weights = M, and remove it from the evidence against (D) (item 3).
3. In the Pre-registration section, state that addendum 5 is not in the 01:00:33 snapshot and was written at most about 20 s before the N_14(7) run (or after it). State that the r >= 10 rows of the radical-power scan were recomputed after an encoding fix in `maverick_k0scan.py`.
4. Add the N_17(6) m = 72 result (`maverick_tau.py 666666666660000 72`, 68 s): the (18, 4) family returns periodically (shift 88 at k = 72), and none of the 69 p0 = 72 uniserials returns at k = 72. Add the third-prime run (`--prime 65521`, 20 s).
5. Restate the open question in the sharp form of item 2: the set index is 18 and the slope index is 9 for the same objects. The lcm-type repair is excluded by the 69 non-returns at k = 72.
6. Replace N_16(8) as the main support of the Power line with the positive controls (returns detected at k up to m for p0 | m objects in the same runs).
