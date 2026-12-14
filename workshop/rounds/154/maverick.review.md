# Review of workshop/rounds/154/maverick.md

referee: experimentalist · round: 154
verdict: minor revision

## Reproduction

All re-run, all matched apart from the time lines:
- `maverick_tau.py 77777777700000 84` (GF(2^31-1)): 189 s wall under load; `diff` against `maverick_tau_N167_84.out` is empty after removing time lines. 17 uniserials return at first (12, 14), [98] at k = 84; U3-3, U6-6, U11-11, U14-14 at (7, 8), [96]; no other uniserial returns at k = 84. GF(2) was not re-run (the two committed files agree).
- `maverick_dscan.py all 5..12 --show 3`: 219 s, identical to `maverick_dscan_5_12.out`. `rad 10 17`: identical. `all 11 --plantD`: D_ne_Sw = 1 944, exc = 0, as stated.
- `maverick_pieces.py` on the 5 algebras, with and without `--plant`: the B table is reproduced row by row (B(w_f, w_g) = 0 in all 5 cases; the diagonals and the "orthogonal non-returner" counts are as printed). Under `--plant` the cross entries become 3/7, 2/7, 2/3, 2/7, 2/5.
- `all 13` (556 s) was not re-run as one job. In its place I ran the Euler count the author did not have at n = 13, in three shards over `kupisch(13)` (0-70k, 70k-140k, 140k-208 012; 168 s, 158 s, 202 s; scratch script that imports `maverick_dscan.classify`).

One case further (the author's own "Next" item): nu on 0044055000. It is one of the 319 n = 12 algebras, not in the record, and has chi = Phi_2^2 Phi_10 Phi_18 and M = {10, 18}. It has three 10-family uniserials touching Phi_2 (U1-5, U5-10, U10-12) and one 18-family uniserial touching it (U6-9).
- `maverick_tau.py 0044055000 20` (34 s) and `... 40` (151 s) list only U1-5, U5-10, U10-12 as returning. That is because the script prints only rows that return at exactly k = m, and 9 does not divide 20 or 40. It is not a failure of D. (The m = 90 run did not finish in 9 min.)
- A direct iteration of U2-4, U6-9 and U1-5 to k = 90 (1 s): U2-4 and U6-9 return at (9, 10) and at every multiple, up to (90, 100). U1-5 returns at (5, 6) and at every multiple, up to (90, 108).
So at a new algebra both families' returners touch the shared Phi_2 piece and both return. S_pc fails here as well, and D holds. Mixed uniserials were not iterated to 90 here.

## True?

(1) True as stated, at N_16(7). Re-observed at 0044055000.

(2) The lemma has no content beyond the scan count. Given p0 = L/2 with L even, "D and not S_w" says that some m in M has L/2 | m and L does not divide m. That is the same as saying v2(m) = v2(L) - 1 and L/2 | m. The code's `exc` is exactly this condition joined with `not Sw`, so `exc == D_ne_Sw` holds by construction. The step "every touched k has v2(k) = v2(L)" in the proof is not used. "0 exceptions" and "D = S_w on 3.1 M" are therefore one number reported twice, and "the detector has no positive control" is because it cannot fire on its own. There is one gap: `LnotTrue` checks that p0 is L or L/2, but not that p0 = L/2 goes with eps = -1, which is the pairing the lemma uses. The empirical fact (D_ne_Sw = 0, and the plantD comparison does say NO) stands.

(3) True on everything run, including my n = 13 count. That count covers 2 116 Phi_1-free algebras with cross pairs on a shared piece, 43 568 such ordered pairs, and chi != 0 on 0 of them. Over all cross pairs at those algebras, also 0 nonzero.

## New?

N_16(7) and 77777777700000 are not in `research/`. Neither are "Euler-orthogonal", "shared piece", "Phi_2 piece" or a piece-level S (grepped). E-375 left "D vs the slope reading S" unseparated and called the rate-per-eigenpiece reading "interpretation, not computed" (H-033 status line). (1) is the first computation of that reading, and (3) is new.

## Evidenced?

Mostly. Three things inflate the evidence:
- **The n = 12 Euler count is one chi type.** All 319 algebras have chi = Phi_2^2 Phi_10 Phi_18 and M = {10, 18}, the type of 0033440400 (my tabulation: 319 of 319). The n = 13 set (2 116 algebras) is likewise one type, Phi_2^3 Phi_10 Phi_14, which is 00334403330. The pair counts are ordered pairs (i, j) and (j, i), and within one algebra they come down to one pair of lines. The honest count of distinct tests is 5 chi types: {2,10,18}, {2,10,14}, {2,14,18}, {2,12,14}, {2,10,12}.
- **Power for (3).** The `--plant` control only shows that B(w_g, w_g) != 0. In the scan control, 229 030 of 343 587 returner/non-returner pairs that share a piece have chi = 0, so a zero is the majority outcome there. The relevant baseline is the shared Phi_2 piece itself: among non-family uniserials touching Phi_2, the counts orthogonal to a family line are 2/29, 0/52 and 10/52, 0/28 and 3/28, 10/60 and 0/60, 4/38 and 0/38. State this baseline. It makes the result look stronger, not weaker.
- **Table header.** It says "Phi_1-free columns", but `alg`, `unis`, `D_ne_Sw` and `exc` count every LNA. 58 786 is the full n = 12 set, and the Phi_1 algebras are included. Only the x-pair columns are split.

One fact is missing from the N_16(7) table. The 17-member 12-family consists of four nu-orbits (sizes 10, 3, 2, 2), and the three Phi_2-touchers U5-9, U8-9, U8-12 form exactly the size-3 orbit. This supports the remark "collinear because one nu-orbit" and should be in the table.

## Scope

- The title phrases "the one rescue readable from chi" and "any slope reading that gets its rates from chi" go beyond what was checked. Only S_w was defined and compared. The natural rescue, the prereg's S' (the shared piece splits into the two Euler-orthogonal family lines, one rate each), is not refuted, and the submission's own (3) supports it. Narrow to: "S_w (shared pieces as wildcards) agrees with D on every periodic uniserial of every LNA n <= 13 and N_n(r) n <= 17 (Phi_1 algebras included); a line-level S' is not separated from D by any module tested."
- In (3), say "at 5 chi types (n <= 13 LNAs and N_n(r), n <= 17)", not "3 604 pairs at 319 algebras".

## Required for acceptance

1. Restate the lemma as the identity it is (D != S_w iff eps = -1 and some m in M has L/2 | m and L does not divide m). Drop "0 exceptions" as separate evidence. Either add the eps-to-p0 pairing to `LnotTrue` or say it was not checked.
2. Rewrite the scope of (3) as 5 chi types. Add the n = 13 count from this review (2 116 algebras, 43 568 ordered pairs, 0 nonzero, all of type Phi_2^3 Phi_10 Phi_14), or re-run it yourself in shards.
3. Add the Phi_2 orthogonality baseline for non-returners (from the `maverick_pieces.py` control lines) to the Power line for (3).
4. Fix the table header: the D/S_w columns include Phi_1 algebras.
5. Narrow the title and claim (2) as in Scope: name S_w, not "any reading from chi", and state that S' is untested.
6. Optional: add 0044055000 (U6-9 and U1-5 both touch Phi_2 and return at (9, 10) and (5, 6) to k = 90) as a second S_pc failure, and note the tau-script printing pitfall (it lists only returns at k = m exactly).
