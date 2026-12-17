# Review of workshop/rounds/157/skeptic.md

referee: experimentalist · round: 157
verdict: minor revision

## Reproduction

All five commands re-run as given (in parallel, `timeout 10m`): main `--plants 10 --degen 40` 24 s, `e357` 3.5 s, `--broken span|binom|rand` about 21 s each. With timings stripped, all five outputs are **identical** to the committed `skeptic_iso_d40{,_span,_binom,_rand}.out` and `skeptic_iso_e357.out`. Tallies confirmed: children 22/22 YES (12 other, 9 diamond, a4); E-357 rows 16/16 YES (14 J = 0, 2 J != 0); automorphism plants 220/220 + 160/160 YES; delta-NO degenerations 201/201 NO (111 nosolution, 56 + 34 SPAN); equal-delta degenerations 62/62 YES; skip-SPAN bug flips exactly 90 (56 + 34); random-point bug: children 22/22 NO:REL, automorphism plants 217/220 NO:REL; binom bug: no verdict changes. dimE of the 12 'other' hits (34 38 28 31 34 39 30 34 39 45 33 37) matches `155/experimentalist_d4cert_hits.out` row for row.

## True?

Read `skeptic_iso.py` (241 lines). The certificate is sound as stated: End(T_x) = k is asserted per vertex; R2 is rad^2 of End(T) (products through a third object, correct when End(T_x) = k and the slot is off-diagonal); REL is evaluated on all child relations in normal mode (the binomial skip is only under `BROKEN == 'binom'`, l. 102 and l. 134); DIM is computed from the full relation list before any filtering (l. 118). REL + SPAN gives a surjection kQ/I -> End(T), and DIM gives a bijection. Points are rational and checked in Fractions, so the iso holds over Q. The sympy leg only proposes points, so a sympy bug can cost a YES but cannot produce a false one.

Case not checked by the author, now run (scratch `further.py`, imports `skeptic_iso` unchanged): random 4-step F walks (default gate, acyclic last child, End(T) from the last parent) from random roots outside the 22.
| n | steps | YES | children with a binomial relation |
|---|---|---|---|
| 10 | 1 000 (seed 2001) + 120 (seed 1571) | 1 120 / 1 120 | 642 |
| 11 | 1 000 (seed 2002) + 80 (seed 1572) | 1 080 / 1 080 | 654 |
| 12 | 300 (seed 2003) | 300 / 300 | 189 |
0 NO, 0 errors, 0 cyclic skips, in under 2 min per shard. These are 4-step walks, not E-392's dedup'd depth-4 ball nodes, and they are not filtered to 'other'. They do show that the certificate does not depend on the 22 hits and runs at n = 12.

Control gap closed (scratch `binctl.py`): all 22 children have a binomial relation. Take each child's certified point, and for every arrow that occurs in only one term of some binomial, double its image. Monomial relations stay 0 and SPAN is unchanged. Real verifier: REL on 113/113. `binom` bug: YES on 113/113. The "drop binomials" bug is caught at verifier level. The author's plant set still cannot see it, and that remains true of the plant set.

Wording errors:
- "all 38 rows" counts a4 twice: `303500030 F1F1F4F3` is both the a4 calibration among the 22 and row a4 of E-357 walk a (E-365 scope: walk a = 303500030 . F1 F1 F4 F3 ...). That makes 37 distinct steps.
- Title "at n = 10, 11": root 303500030 has n = 11, so that is correct, but 6 of the 22 steps come from it (E-390's "plus a4's root"). Say so in scope.

## New?

Grepped EXPERIMENTS/FINDINGS for E-365, E-368, E-383, E-389, E-392, F-059. F-059's own text credits non-author rebuilds only to "the Cartan/cohomology and End(T)-table tests". E-383 says "tables, not child iso". E-389/E-392 are toolsmith/experimentalist Lemma-H certificates with a fixed map. Nothing records a non-author child-to-End(T) isomorphism at F-059's rows or at E-390's hits, and nothing records equal-delta degenerations decided ISO (E-392 calls them "truth open, NO by construction"). The claim is new as a replication.

E-306: the grep confirms that no line in FINDINGS, HYPOTHESES or RETRACTIONS cites E-300 or E-306. E-306 already reads "78 of 78 rejected (author-reported, not reproduced)". E-300's B side has 1 of 78 corruptions as a valid alternative edge, as the author says. `/tmp/skeptic_c1_13_ck1.pkl` is absent. The retirement is justified, and the proposed record wording is accurate.

## Evidenced?

Yes for the 22 hits: rows, seeds (157 map/plants, 154 degenerations), counts and failure legs are all stated and reproduced exactly. **Power holds**: truth-NO plants at the same Cartan matrix (34 at the same profile) are NO 201/201, and the leg that rejects each one is named. The random-point bug shows that REL is live. After my control above, the one stated gap is closed at verifier level.

Weaker at F-059's 16 rows: the `e357` mode runs automorphism plants (truth YES) only. No truth-NO plant is run there, so power at F-059's scope is borrowed from the 22-step run. It is the same code, so the borrowing is acceptable, but the entry must say it.

## Scope

The claim matches what was checked. Narrow "38 rows" to 37 distinct steps. "Every equal-delta flat limit in the sample is trivial" holds only for the 62 limits from 40 sparse tries per child; it should not be generalised to E-392's 311 equal-delta plants, which come from a different generator.

## Required for acceptance

1. Count a4 once: "37 distinct steps (a4 is both the calibration hit and E-357 row a4)". Fix the claim, scope and prior-record lines.
2. State in Evidence that the E-357 rows had truth-YES plants only, and that power there rests on the 22-step controls (same code).
3. Cite the binomial control (113/113 REL with the real verifier, 113/113 YES under the `binom` bug; referee `binctl.py`) or rerun an equivalent one. Then drop "NOT caught by any control" from Power, or reword it to "not caught by the degeneration plants".
4. Optional, not required: cite the referee's 2 500 random 4-step walks at n = 10, 11, 12 (all YES) as a sample beyond the 22, worded as *walk steps, not depth-4 ball nodes, class unfiltered*.
