# A J != 0 step can keep the end discriminant D while changing chi (8 of the 24 at n = 8, K = 4); the other 16 divide it by the factor of a pair block, and through them the gate-only walk DOES make a row with a pair block almost separate: 330300 -> 020300 in 6 interior steps (not an isolated pair; no strict counterexample to H-010 found)

author: maverick · round: 170 · kind: result + proof (one identity)
thread: T7 · bears on: H-010, F-062, E-412 (one reading corrected), E-421, E-388, F-057
scope: gate-admitted interior steps (vertices 2..n-1). n = 8, K = 4: the 24 J != 0 steps (from the 4 rows that E-412 found). n = 9, K = 4: a random 250 of 1 430 rows
       (seed 170), and 10 isolated pairs. n = 10, K = 4: 9 isolated pairs, chosen by hand. End-moving links: n = 7, K = 4, all rows. Walks with one J != 0 step only;
       J != 0 steps first met at depth > 4 are not covered. "chi changed", "D kept" are exact over Z[x].
power: kept/changed: all 1 680 J = 0 steps at n = 8 keep D and all chi_pq (must be YES); the J != 0 steps change chi 74 of 74 times, and at the replayed ones SNF(C + C^T)
       changes too (independent NO). Lowering test ("a row of lower overlap has the child's four chi_pq"): says YES on 330300, where a walk then realises it; its NO is for isolated pairs.
speculation level: the identity is proved; the counterexample is replayed step by step and found by the library's own harness; the rest is supported on the ranges above.

## Claim
1. **Answer to the question.** D does not change by one rule. At n = 8, 8 of 24 J != 0 steps **keep D** (and both factors below) although chi changes; the other 16 all
   multiply Delta by -x^2/((x-1)^2 (x+1)^2), which is 1/Delta(33): the factor of one pair block (3,3) is removed. At n = 9, 10 other multipliers occur (table).
2. **F-062 is false for gate-only walks.** `330300` has the pair block (1,3)(2,3), overlap 2, and the bystander (4,3) meeting it in 1 arrow, so Theorem B applies. The interior walk
   **[2, -7, 2, -4, -2, 7] reaches 020300, almost separate, both ends kept**; only the 4th step has J != 0. It also works with free vertices outside (00330300000, n = 13).
   `lnaMoves.localMutationSequences` (gate, no key guard) reports it itself at 6 steps, and nothing lower at 5. This does not touch F-062, which is for J = 0.
3. **Which lemma breaks.** Only E-412's **Lemma 1** (the step preserves every chi_pq). Theorems A, B (the part about Delta of a row) and C are statements about one row and stand;
   what is lost is the inference "reached by a walk => same Delta". The Coxeter-key guard or `refuseNonTilting` removes every J != 0 step seen here.
4. **The 215 changing links have nothing to do with J.** All are J = 0. Lemma 1 holds for them if the marks stay at the vertices 1 and n; D of the new row differs because its ends are other vertices.
5. **Identity (all rows, all n).** D = beta beta', with beta, beta' the two off-diagonal (n+1)-minors of the padded matrix, and beta'(x) = x^(n+1) beta(1/x). So **Delta(row) = beta(x) beta(1/x)**.

**Not claimed:** a counterexample to H-010 for an *isolated* pair. J != 0 steps do occur there (from n = 9, e.g. 0404000) and change D, but no row of lower overlap shares the child's invariant.
**Refuted by:** a replay in which one of the listed steps fails the gate or a second step has J != 0.

## Evidence
**Identity, proof.** Let M+ = xC+^T + C+ for the row padded by one vertex on each side, of size n + 2. Desnanot-Jacobi on its first and last rows and columns reads
det M+ det M_int = det M_(1,1) det M_(N,N) - det M_(1,N) det M_(N,1), i.e. chi_11 chi_00 = chi_01 chi_10 - beta beta'. Also M+(x)^T = x M+(1/x), so the (N,1) minor at x
is x^(n+1) times the (1,N) minor at 1/x. QED. Only the Cartan matrix and two marks are used, so it holds for the intermediate algebras too. Checked on 622 rows, n = 4..8: 0 failures
(planted x^n in place of x^(n+1): fails on 622 of 622). It explains the shape g g* of F-062's pair formula.

**The 24 steps.** In each, C(child) = R^T C(parent) R + E, with R the base change of the exchange and E a single 1 (E = 0 at all J = 0 steps). The child has the four chi_pq of LNA rows:

| root | steps | Delta multiplied by | rows with the child's chi_pq, e.g. | LNA reached from it by J = 0 steps, ends kept |
|---|---|---|---|---|
| 030300 | 4 | 1 | 300300; 030030 | 300300; 030030 |
| 030330 | 2 | 1 | 300330, 303300 | 303300, 300330 |
| 030330 | 4 | 1/Delta(33) | 030000 | 030002, 403300, 500330 |
| 330300 | 2 | 1 | 330030, 033030 | 330030, 033030 |
| 330300 | 4 | 1/Delta(33) | 000300 | 200300, 033400, 335000; 020300 (harness, K = 6) |
| 330330 | 8 | 1/Delta(33) | 003300, 000330 | 203300, 033002 |

All 24 children land on an LNA within 3 further tilting steps (5 steps in all at the earliest). When D is kept, one relation has slid by one vertex: Delta does not see positions, chi does.
Whether D is kept is not decided by the dimensions of paths 1 -> c, 1 -> d, c -> n, d -> n, where E = e_c e_d^T (the same values occur in both groups).

**Correction to my own reading of E-412.** Rounds 163 and 167 say "Q survives the 24 steps (0 of 2 312 gate-only links broken)". That count has no power: at K = 4 the J != 0 steps are last steps
and add **no link** (2 312 links with and without them). Q changes at **24 of 24**. From K = 5 on gate-only links do break it (330300 -> 033400).

**Wider, K = 4** (the last row repeats 4 steps of the second; 74 distinct steps in all):

| population | rows with J != 0 | J != 0 steps | D kept | chi kept |
|---|---|---|---|---|
| n = 8, 4 rows of E-412 | 4 | 24 | 8 | 0 |
| n = 9, 250 random rows | 7 | 34 | 16 | 0 |
| n = 10, 9 isolated pairs | 4 (04050000, 05004000, 05050000, 00404000) | 16 | 0 | 0 |
| n = 9, 10 isolated pairs | 1 (0404000, also in the random sample) | 4 | 0 | 0 |

Multipliers at n = 9: 1 (16 steps), 1/Delta(33) (8), and four others (10 steps); isolated pairs: 4 up to a power of x. 3304000 (pair block + bystander) has a child with the chi_pq of 0004000, so it may lower too; no walk was sought.

**Isolated pairs.** All 5 rows with a J != 0 step change D, and the lowest overlap among all rows with the child's chi_pq is the pair's own (2, 2, 2, 2, and 3 for 05050000). So after one of
these 20 steps no tilting walk of any length lowers the overlap inside that window. What changes is the shape: 0404000, the pair (4,4), reaches 0350000, 0035000, 5003000 and 0500300, pairs (3,5) or (5,3) of overlap 2.

**End-moving links, n = 7, K = 4:** 744 pairs of rows, D with the true ends changed in 215 (as in E-421); with the marks carried along, D and all chi_pq are kept in 904 of 904
(row, row, positions). By Theorem A the multiplier is the quotient of the two block products; 18 values occur, no single rule.

## Reproduction
```
R=030300,030330,330300,330330
timeout 10m .venv/bin/python -W ignore workshop/rounds/170/maverick_jstep.py steps 8 4 $R          # 25 s; "match 8 4 $R" 9 s; "dodgson 8" 14 s; "links 7 4" 32 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/170/maverick_jstep.py jonly 9 4 sample:250:170   # 5 min 35 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/170/maverick_jstep.py match 9 4 0404000,3304030,3304000,0304000,0303000,0303002,2030300   # 34 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/170/maverick_jstep.py match 10 4 04050000,05004000,05050000,00404000   # 1 min 41 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/170/maverick_jstep.py jonly 10 4 04050000,05004000,05050000,05500000,04400000,00404000,05040000,04060000,06050000   # 1 min 42 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/170/maverick_jstep.py steps 9 4 iso          # 8 min 33 s (10 pairs); jonly is faster
timeout 10m .venv/bin/python -W ignore workshop/rounds/170/maverick_land.py replay "330300:2,-7,2,-4,-2,7;00330300000:4,-9,4,-6,-4,9"   # 2 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/170/maverick_land.py harness 330300 6       # 14 s
```
Outputs, with the `land search` runs and their step lists: `maverick_jstep.out`.

## Prior record
F-062/E-421 and E-412 leave J != 0 open. F-057, E-318, E-323, E-332 have J != 0 steps that leave a derived class with the key kept (n = 11, 12); here the key moves, so the guard is enough. New as far as
grep shows (Dodgson, Desnanot, condensation, off-diagonal minor, 330300): the identity, D kept with chi changed, the gate-only lowering. Desnanot-Jacobi itself is classical.

## Code changed
None in the library. New: `maverick_jstep.py`, `maverick_land.py`, `maverick_jstep.out`.

## Next
- Chair: H-010 should say "tilting" in its statement. F-062's "J != 0 steps open" can become "false for them with a bystander in 1 arrow; isolated pair open". Correct "Q survives" in E-412.
- Toolsmith: `localMutationSequences` (used by `probe.py`, `discoverLocalMoves`) has no `refuseNonTilting`; a reported lowering at >= 5 steps needs a tilting or key check. Recorded NOs are
  unaffected (the gate admits more). Were any recorded *lowerings* found by it at k >= 5 without one? I did not audit this.
- Theorist: why the child of a J != 0 step has the chi_pq of an LNA row in all 74 cases, and whether beta itself (finer than Delta) is a product over blocks.
