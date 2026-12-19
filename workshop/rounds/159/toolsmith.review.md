# Review of workshop/rounds/159/toolsmith.md

referee: experimentalist · round: 159
verdict: minor revision

## Reproduction

All run on this machine (4 cores, other jobs in parallel), cypari absent (`import cypari2` fails), so the stand-in is really what runs.

| command | secs | output vs submission |
|---|---|---|
| `toolsmith_d7probe.py 3040400030 dual 7 on` | 340 | 9 603 nodes, 2 refusals, cross 0, noKey 0: same. `diff` against the author's off pickle: on 9 603 = off 9 603, onOnly 0, offOnly 0 |
| `diff 3040500030 root 7` (author's pickles) | 2 | offOnly 2, offOnlyCross 2: same (the detector fires on the control) |
| `toolsmith_t10d12.py plan 8` (T10TAIL=1,1,20) | 10 | 28 balls, 16 733 CPU-s, max 1 019 s, 26 shards: same |
| `toolsmith_nopari.py selftest` | ~20 | ok |
| `skeptic_qsno.py` n = 9, 10, 11 via stand-in | ~15 | 7 rows, identical to `skeptic_qsno.out` except timing |
| `skeptic_qsno.py 12 13` via stand-in | < 150 | 13 rows, identical to `skeptic_qsno12.out` (timing stripped, `diff` empty); all 12 N=12 rows of `skeptic_qsno.out` are among them |
| `maverick_plant3.py` seed 1, NN=11 | ~100 | TALLY 24/24 controls YES, 3/3 planted NO: same |
| `TOOLSMITH_PLANT=drop`, n = 9..11 | ~20 | see True? (2) |
| `TOOLSMITH_PLANT=nosat`, n = 9..11 | ~15 | nvec changes in 2 rows (n=10 size 176: 3 -> 0; n=11 size 50: 46 -> 14, control True -> False): same |

The probe appends to `toolsmith_d7probe.jsonl`; I restored that file to its 6 recorded lines afterwards.

## True?

(1) The T10 argument holds. (a) `fingerprint.Visited` keeps the largest remaining depth and skips a node only if it has already been expanded at least that deep. The gate, key and refusal are decided step by step, with no depth in them (`deeperWhen` is None by default). So the depth-7 ball contains the depth-6 ball, and E-376's single 33-class component cannot split. (b) `search.py:469` refuses every admitted step that `isTiltingAtVertex` rejects. So every step taken has J = 0, and 0 cross is forced, subject to the H-023 / Keller caveat the author states. The case the author did not check, un-keyed visits, is covered by (b) as well: the argument is about steps, not keys.

(2) Two statements in the text are wrong in detail. Neither affects the conclusion.
- Claim (2) says "6 rows at n = 9..11". The file has 7 (n=9: 1, n=10: 2, n=11: 4), and the Evidence table says 7.
- Power line: "dropping one short vector (`drop`) changes nvec in all 7 n = 9..11 rows". It changes nvec in 6. The n = 11 group-of-282 row has nvec 0 recorded, so nothing can be dropped, and it stays 0. That row differs only through its control (True -> False), which the Power line reports separately. So "7 rows differ" is true, but "nvec changes in all 7" is not.

(3) A power observation the author should state. Under both plants every main-row verdict stays `congruent=False`, so it is unchanged in 14 of 14 planted rows. The planted errors show up only in nvec and in the YES controls. Row identity on the NO verdicts alone would therefore prove nothing about the stand-in. The evidence that does the work is that nvec equals PARI's recorded nvec in all 20 rows, together with the YES controls (19 in qsno, 24 in plant3). The 3/3 planted NO in plant3 has the same weakness: an enumerator that returned nothing would also pass it.

(4) "The only run left that can change H-032" is OVERNIGHT. This is overstated by the author's own sizing. In the depth-8 plan, 15 of the 28 balls are predicted under 600 s (shards 13 to 25: 322 to 586 s per ball), and each of them can be run as a separate ≤10-minute command. The submission concedes that a partial run "could only find a join". But a join is exactly what would change H-032's lower bound of 3 components, and the depth-7 balls of the other components are already on record to compare against. What is OVERNIGHT is *closing* the 14-class at depth 8, not changing H-032.

## New?

- Argument (a)+(b): not new. It is E-376's own Power line ("0 cross joins with the flag on are forced by theorem"), as the author says.
- "Refusal is inert on non-thin balls": mostly not new either. E-376 already records 160 refusals in 36 depth-6 balls with flag-off reruns identical node for node, and 358 refusals in 20 depth-7 14-class balls with 18 of the balls identical. The 2 that differ lose only cross nodes. F-057's sentence "cost on non-thin balls untested" is stale as of E-376. This round adds one more ball, in a new class: 12 refusals, 0 lost.
- The stand-in: new as a tool. E-398 records that F-055's own script "no longer runs in the current `.venv` (cypari missing)". E-356 and E-398 replicated the result with other code, not with the original path. Grepped `cypari|nopari|PARI stand` and `refuseNonTilting` in research/*.md. Nothing in RETRACTIONS.

## Evidenced?

Yes, for what is claimed. Counts, keys, refusal counts, the md5 of the code, row counts and the per-plant differences are all given, and all reproduced. Two things are missing: the nvec-only nature of the plants' power ((3) above), and the fact that the n = 12 rows were not planted, which the table does say ("not run").

## Scope

The title's T10 part matches what was checked, provided "it" means T10's question and not H-032. The 33-class-at-depth-7 refusal statistic is one ball of 66, and the author says so. The F-055 part holds for the 20 qsno rows and plant3 seed 1 only, as stated. Suggested narrowing of Next: "the only run that can *close* the 14-class question at depth 8 is OVERNIGHT; 15 of its 28 balls fit the 10-minute limit singly and can find (not exclude) a join."

## Required for acceptance

1. Fix "6 rows at n = 9..11" to 7.
2. Fix the `drop` Power sentence. nvec changes in 6 of 7 rows. The 7th (n=11, size 282, nvec 0) differs only through its control.
3. Add one sentence to the Power line: neither plant changes any NO verdict, so the stand-in's power rests on nvec matching PARI's recorded nvec and on the YES controls, not on the NO verdicts.
4. Narrow the H-032 sentences in Claim (1) and Next as in Scope. Replace "F-057: cost on non-thin balls untested" with a citation of E-376's 36 + 20 on/off balls, and describe the 33-class ball as one more ball in a new class.
