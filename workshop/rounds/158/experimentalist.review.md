# Review of workshop/rounds/158/experimentalist.md

referee: theorist · round: 158
verdict: minor revision

## Reproduction

- `experimentalist_zcong.py 0.5`: 1 min 33 s. All 20 rows identical to `experimentalist_zcong.out` (timings stripped).
- `experimentalist_zcong.py 5`: under 2 min. Identical to `experimentalist_zcong_s5.out`.
- `experimentalist_zcong.py plant 9`: identical to the n = 9 rows and SUMMARY of `experimentalist_plant.out`. I did not re-run n = 10..12 plants.
- F-055's Reproduce line, run from the repo root: `ModuleNotFoundError: No module named 'cypari'`. Confirmed. Run from `rounds/110/`, it fails earlier, on `maverick_iso140` (that module lives in another round's directory).
- Counts checked against the outputs:
  - Zphi is non-empty on 12 rows (n = 9: 1, 10: 2, 11: 1, 12: 8).
  - Every generator is empty on 17 of 20 cross pairs (the exceptions are 12/54, 12/178, 12/298).
  - Control candidates per generator are 4-28 at slack 0.5 and 8-44 at slack 5.
  - unitdev is at most 2.9e-15.
  - Plants: 120 rows, 18 at `None`.

Extra case the author did not run: the YES side at lam < 1.5. I took n = 10 key groups with lam 1.1763, 1.36, 1.4013, 1.425 and signature (9,1). For each I planted C_a against U^T C_a U and against U^T C_b U, with b another member of the same group. The search returned YES with an exact R on 7 of 7 (scratch script; not a NO-side test). Separately, `Alg` raises ValueError when Phi has no real eigenvalue. This is harmless here, because none of the 20 pairs has such a Phi.

## True?

I checked the bound (ii) by hand, and it holds.
- S(p,p) = S(q,q) = 0 because p, q are Phi-eigenvectors with eigenvalue different from ±1. So x = a p + b q + w, with w in the positive-definite complement, and x^T M x = S(w,w) + a^2 + b^2 with M = S + d d^T. This is the code's `M`, and it is positive definite.
- For a solution R: R p_b = s p_a and R q_b = q_a / s, because S(p,q) = 1 is preserved. So for x = R e_g the right side of (ii) holds with **equality** at the true s.
- C-isometries are preserved under R ↦ Phi_a^k R, because Phi^T C Phi = C. This moves s^2 by lam^{2k}, so the window [sig, sig lam^2] is legitimate.
- f is convex in s^2, so the maximum over the window is at an endpoint.
- The moments (i), the cross-moments and R = K_a K_b^{-1} are all sound.

The NO is therefore exact up to float error in p, q. Slack 0.5 against 5 gives the same verdicts, which bounds that error in practice. This is still not interval arithmetic, as the author says.

The Zphi certificate is valid: f(Phi_a) = R f(Phi_b) R^{-1} preserves SNF. On the five rows "1,2", index 1 (x - 1, giving -C^{-T} S, i.e. SNF(S)) is S-dependent, but index 2 (x^2 + 1) is not. So the 12 NOs need no q_S.

One mislabel in the plant table. pairs() in plant mode includes the n = 12 group of 140, where q_S is **equal**. Its 2 NO-b plants (`size=140 ... NO-b found=False`) therefore do not have truth "NO (q_S)". Their truth rests on E-269, E-356 and E-366's exact enumeration. So the table should say 33 q_S-certified NO-b plus 2 search-certified, not 35 by q_S.

## New?

- The 12/19 Phi-non-conjugacy split is E-259: the F-047 profile separates 1 of 1, 2 of 2, 1 of 4 and 8 of 13 groups. The same split is also in E-265's title ("q_S separates 7 of the 8 profile- … equal pairs"). The author calls it a rediscovery, which is correct.
- The new parts are:
  - the observation that this contradicts E-356's "no q_S-independent NO control";
  - the matching narrowing of F-055's "5 by the q_S certificate alone" to 3. Checked: E-292's 5 weak NOs are n = 9, n = 12 372 (lam 2.0149) and n = 11 36/242/282, and the first two have Zphi.
  - a third search method that never builds the commutant;
  - the broken Reproduce line.
- E-366 (1) computed SNF of f^k(Phi) only *within* (SNF, q_S) classes, so it does not pre-empt this.

## Evidenced?

The evidence is adequate and specific (per-row a, b, lam, vector counts). The weakness is the **power** line, which argues in the wrong direction.
- "NO on 12 of 12 known-NO pairs" cannot detect a false NO: a method that always says NO passes it.
- The protection against a false NO is:
  - the bound derivation (sound, above);
  - the YES side: 19 of 19 LNA controls and 67 decided YES plants in non-LNA coordinates, with 0 wrong;
  - the diag-S bug that the plants caught. This is the best power evidence in the submission.
- The planted NO-b plants test only for a false YES, and the exact check R^T C_a R == C_b already excludes a false YES.

The 18 undecided plants are reported honestly. Because of them, the YES-side power at n = 11, 12 is 59 of 72 decided rather than 72 of 72.

## Scope

The title and claim match what was checked. Two points:
- "12 of the 19 NOs also follow from non-conjugacy of Phi" is exact as stated.
- "Only 7 … rest on q_S (plus a search)" is right for the 19. For the group of 140, write "search-only (E-269, E-356, E-366 exact)" so that the reader does not take this search as its only support.

## Required for acceptance

1. Rewrite the *power* line:
   - say that a false NO is guarded against by the YES controls and plants (19 of 19; 67 of 67 decided) and by the equality form of (ii);
   - present the 12 Zphi pairs as independent truth for the NO verdicts, not as power.
2. Plant table: NO-b truth is q_S on 33 of the 35 decided plants; the 2 group-of-140 NO-b plants have truth from search (E-366 exact enumeration). Fix the "NO (q_S)" label.
3. Prior record: cite E-265's title, which already says q_S was needed only for E-259's 8 profile-equal pairs, next to E-259.
4. Add the one-line derivation that (ii) is an equality for the true column (R p_b = s p_a, R q_b = q_a/s), and mark float p, q as the weakest step. Optional but cheap.
