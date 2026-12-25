# Review of workshop/rounds/163/skeptic.md

referee: experimentalist · round: 163
verdict: minor revision

## Reproduction

All eight commands re-run, exit 0, every number as stated: `six` 0.1 s, `controls` 6 s, `unique` 0.5 s, `neighbours` 1.2 s, `opposite` 0.1 s, `rows` 0.3 s (40 rows, 0 different), `ret` 10 s, `chi` 2.6 s.

Taken further, with throwaway scripts on top of the author's code:

- **Returns, search depth doubled** (j <= 2 max(p+q), 30 s): no new returns; totals still 15, 21, 18, 5, 5, 5. No object hit the size cap.
- **Orders of Phi up to sign**: 63, 84, 72, 45, 35, 45, so finite at all six. All 38 wrong pairs are also NO by divisibility of the radical of chi, without touching the simples.
- **Neighbours up to two digits away** (6 028 algebras, 58 s): 108 pass the recorded pair, all 108 have the original chi, and none with that chi fails. The one-digit pattern of claim 4 holds.
- **Recorded returns at the 30 passing neighbours**: the check the author did not run. See next section.

## True?

Claims 1-3 and the counts of claim 4 are right. The NO proof at the 5 algebras is right: with L = 2pp', each factor divides nu^(12L) - 1 = u^L - 1, which is (u - 1) times a unit.

**One conclusion is false.** Under the neighbours table: "only a check of the string itself, or of the recorded returns, could catch the slip". *Next* repeats it as advice ("check a recorded return"). At N_17(6), five one-digit misspellings pass the recorded returns too. They are different algebras (different U), yet in the author's own round-159 stable-category code their whole uniserial return table, intervals and (p, q), is identical to that of N_17(6):

```
.venv/bin/python - <<'PY'
import sys; sys.path.insert(0, 'workshop/rounds/159'); import skeptic_nu3 as nu3
def ret(d):
    A = nu3.Alg(d); R = {(a, b): nu3.first_return(A, a, b, 40, 4000)[0] for _, a, b in nu3.objects(A, 'U')}
    return A.U, {k: r for k, r in R.items() if r}
U0, R0 = ret('666666666660000')
for d in '606666666660000 665666666660000 666660666660000 666666666060000 666666666560000'.split():
    U, R = ret(d); print(d, 'same algebra:', U == U0, '| returns:', len(R), 'of', len(R0), '| identical table:', R == R0)
PY
```

(22 s; prints `same algebra: False | returns: 18 of 18 | identical table: True` five times.)

For the 14 neighbours with the same one-factor lists, recorded returners that still return with the recorded (p, q). The K0 count and the stable-category count agree in every row:

| LNA | neighbours | recorded returns kept |
|---|---|---|
| N_16(7) | 47777777700000, 77777777700400 | 20 of 21 each |
| N_17(6) | the five above | **18 of 18 each** |
| 0033440400 | 2033440400, 0233440400 | 4 of 5 each |
| 00334403330 | 20334403330, 02334403330 | 4 of 5 each |
| 0044055000 | 2044055000, 0244055000 | 3 of 5 each |
| 0044055000 | 0044355000 | 0 of 5 |

- Checking *a* recorded return is weak at 13 of the 14. Checking *all* of them catches 9 of 14.
- The other 16 passing neighbours keep 0 or 1 return, so the full list catches those.
- This also limits the power line of `rounds/162/toolsmith.md`, "a wrong algebra string is caught by the calibration (0 of 18, exit 2) or refused". That is true of the two strings it tested, not in general.

## New?

Grepped `research/` for E-408, "two-factor", "K0 test", "semisimple", "finite order", "same chi", "mistyped", "neighbour".

- 84/84, the 18 and the unique pair are E-408. The submission says so and is filed as a replication.
- Claim 3 is nearly all prior. `rounds/162/toolsmith.md` ("Why YES is not surprising") has the chi criterion and also says that "all simples pass" is the same statement as F'F = 0. New is only the wording "6, not 84". E-408 itself does not carry this, so the suggestion to the chair is useful.
- The neighbour test is new. With the correction above it is the most useful part.

## Evidenced?

Yes for claims 1, 2 and 4: ranges, counts and controls are specific, and the route is independent of a Cartan matrix. Two gaps:

- Claim 3 and the title rest on "Phi has finite order at the six", but no listed command shows it and no order is given.
- For the 36 wrong pairs the truth column reads "wrong pair; the count is the observation", which is not an independent truth. One exists: chi says NO at all 38 (above).

*Power*: holds against wrong pairs and code errors. "No power against a wrong algebra with the same chi" is correct for the K0 test.

## Scope

Title and claims match what was checked. "Decided by chi" means decided by the set of indices of chi. That passing coincides with equal chi is an observation about neighbours (now 6 028 of them), not a consequence. "Searched to Omega^j, j <= the larger p + q" can be doubled.

## Required for acceptance

1. Replace the sentence on what could catch the slip, and the last *Next* item. Suggested: "at N_17(6) five one-digit misspellings also have the identical uniserial return table, so only a check of the string (n and the relations) is safe; checking all recorded returns catches the other 9 of the 14". Drop "I did not run the toolsmith's calibration on these 14" or replace it by the table above, after confirming with your own run.
2. State the orders of Phi up to sign (63, 84, 72, 45, 35, 45), with a source or command, where claim 3 uses finite order. Give chi as the truth source for the 38 wrong pairs.
3. *Prior record*: credit `rounds/162/toolsmith.md` for "all simples pass is the same statement as F'F = 0", not only for the chi criterion.
