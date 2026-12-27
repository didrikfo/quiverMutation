# Review of workshop/rounds/165/theorist.md

referee: skeptic · round: 165
verdict: minor revision

## Reproduction

All with `.venv/bin/python`, every command under 10 minutes.

- **Listed one-liners.** `theorist_twist.py` at N_15(8) (0.5 s) and `theorist_oneidx.py` at 30330230 (0.7 s): identical to `theorist_proofs.out`. `theorist_blind.py` at 30445050400, S4 (80 s): 84 maps, no certificate.
- **Selection.** `theorist_k0sel.py` at n = 10..13: all quoted counts match (1, 103, 1 202, 9 997, 280 algebras; 150 328 + 13 820 excluded of 208 012).
- **Scan, own rerun.** n = 10 (1/1) and n = 11 (103/103, 460 s) all certified, all ->S. The 12 three-index algebras: 0/12. The two (12,16) algebras: 0/2, and towers of depth <= 2 at 26 of 26 simples.
- **One number does not match:** item 3 has 325 non-returning maps at n = 11, I get **324** (see True, 2).
- `theorist_all.sh` was not run end to end. The n = 12 and n = 13 samples were not rerun; I ran fresh ones instead.

**Checks the author did not make**
- Theorem T's hypothesis at two further primes, 65521 and 1000003, one E for each of the four algebras: 15/15, 15/15, 14/14, 14/14 every time. Same code, so the "second code" gap stays.
- Fresh algebras, *without* `--first`: 46 at n = 12, 48 at n = 13, none in the author's samples. 94 of 94 certify, all ->S, never both directions; 546 + 940 pair-case maps with a fixed class all return.
- Three slopes at 10 of 12: `theorist_sum.py` counts the slope of T = nu^p1[-q1] together with the slopes of returning objects, which would not support the *Power* line. Counting only returning simples and cones, it is still 10 of 12. The line holds.

## True?

**Theorem T: holds.** I checked the steps: F fixes each P_i, so its bimodule is A twisted by sigma; e_i A e_{i+1} has dimension 1, so sigma is inner. The source's definition and theorem `thm:twist` say what is used, and its proof gives T_E(E_1) = E_n[1-k_n], as claimed.

**Lemma D: holds given the open-orbit statement**, which is the step quoted from memory and is marked so. **Proposition P and Theorem C': no error found.**

1. **The title's "existence rests on one unproved step (the cone returns)" is false as stated.** P + (R) speaks only about the pair case, and the submission itself says (R) is false outside it. Most algebras have simples with no pair-case map at all. Non-returning simples having *any* pair-case map with a fixed class, over all p1, q1 and directions scanned:

   | sample | simples covered | algebras covered at every simple |
   |---|---|---|
   | n = 10, all | 0 of 10 | 0 of 1 |
   | n = 11, all | 658 of 1 061 | 9 of 103 |
   | n = 12, my 46 | 330 of 505 | 10 of 46 |
   | n = 13, my 48 | 384 of 543 | 7 of 48 |

   It also fails at F-061's own algebras. With the recorded T, the pair case covers 8 of 12 simples at 0033440400, 8 of 13 at 00334403330 and 8 of 12 at 0044055000 (e.g. Hom^0(T S, S) of dimension 3, 4, 6, 8 at the others). It covers all non-periodic simples at N_14(5), N_14(7), N_16(7), N_17(6) and N_15(8). So with that T even a proof of (R) would give existence at 4 of the 7 F-061 algebras Theorem T misses, not 7. Allowing the other recorded pair and the doubles of both as T, the union is still only 8 of 12, 8 of 13 and 9 of 12. At the remaining simples, which map to take and why its cone returns are both open.

2. **Item 3's 325 contains a false NO.** At 350505000, S5, (6,8), ->S, h = 1, the author's run says the cone does not return; mine returns (7,8). The likely cause is that the n = 11 run predates the three-try fix of item 2 (its output is older than the last edit of `theorist_scan.py`). I retried the other 324 with six fresh maps each: none returns at its K0 period. The conclusion of item 3 stands; the number does not.

3. **"The direction is proved unique" is wider than Lemma D.** The lemma fixes T *and* s2. It does not exclude ->S with one T and S-> with another (nu^{2 p1}, or the two slopes exchanged). That is observed, not proved. It also makes the second "Refuted by" clause ambiguous: for one T it cannot occur, for two T's it would refute nothing proved.

4. **"Never both directions at one simple" was not tested at n = 12, 13.** `--first` stops at the first successful p1. My 94 fresh algebras without `--first` support it.

## New?

Grep of `research/` for exceptional cycle, twist functor, spherical twist, tubular mutation, 1312.5203, open orbit, Jensen-Su, Saorin, three slopes: nothing relevant. F-061 and E-410 list naturality as open, so Theorem T is new and answers it at two of the nine algebras. N_14(4) and N_14(6) were known only under LMR Conj 5.7 and (G) (E-399). The scan is new; E-408 is K0 only.

## Evidenced?

Yes, mostly well: ranges, sample sizes, prime and code are stated, and the NO controls are real. Missing: which tables were made before the change to `returns`, and the pair-case coverage above, without which a reader takes (R) to be the only gap.

## Scope

- Title, narrowed: "... elsewhere the direction is unique for a given T and s2 (Lemma D, one cited step unverified); existence is reduced to one unproved step (R) only at simples in the pair case (658 of 1 061 at n = 11), and is unexplained at the others; ..."
- "The other 2 and all 12 do not" means: not with p1 in {K0 period, twice it}. Say so in the title or scope.
- Theorem T's hypothesis is a check over F_32003, so the four algebras are proved over that field only. The scope says this; the title should not read as characteristic-free.

## Required for acceptance

1. Correct the title and "The one step that is not a proof": (R) reduces existence only in the pair case. Add the coverage counts (at least n = 10, n = 11 and the seven F-061 algebras Theorem T misses).
2. Correct 325 to 324, name 350505000 S5 (6,8) as a second false NO, and state which outputs predate the three-try fix.
3. State the direction claim as Lemma D proves it (fixed T and s2), and fix the second "Refuted by" clause to match.
4. State that at n = 12, 13 "never both directions" was tested only up to the first successful p1, or cite the 94 algebras above.
