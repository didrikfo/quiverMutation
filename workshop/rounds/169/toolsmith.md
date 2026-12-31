# The hypothesis of Theorem N holds over Q at N_15(3) (dims 1, 1; 15/15, 15/15), and at the other seven LNAs of E-419; no row differs from the F_P run, and every pivot of the exact run is +-1, so the same dimensions and returns hold over every field

author: toolsmith · round: 169 · kind: result, with a tool
thread: T3/T8 · bears on: H-033, E-419 (its "not Q"), E-418, F-061
scope: the hypothesis of Theorem N only (natural maps zeta_1, zeta_2 with cones returning at every P_i), at eight LNAs: N_15(3), N_15(8), N_14(4), N_14(5), N_14(6), N_14(7), N_16(7), N_17(6), one pair of pairs each, the pairs of E-419. Theorem N's proof is E-419's and is not re-checked. NOT covered: half periods and step (H); 0033440400, 00334403330, 0044055000; other LNAs. The engine is E-419's algorithm with its field changed, not a new algorithm; the second code covers the returns and dim HH, not the obstruction o.
power: returns, over Q: the wrong pair (9,11) x (8,9) at N_15(8) returns 0/15 and 0/15, and N_16(8) 0/16 and 0/16, on both codes. The zero map at nu^16[-18], N_15(3), returns 0/15. Naturality: a planted error in the obstruction (n_F term dropped) gives dim 0 where the bimodule code says 1, at N_15(3), N_15(8), N_14(4). Pivot test: the family multiplied by 6 is reported undecided (36, not 1). Guard: 4 of 4 wrong strings refused. The return test still does NOT see naturality: `--plant=free` says YES over Q, 15/15 and 15/15 at N_15(3).

## Claim

1. **N_15(3) over Q, pairs (9,10) and (16,18).** The families commuting with the arrows have dimension 8 and 1. Those with zero obstruction have dimension 1 and 1. The cones K_j(P_i) return with the other pair at 15 of 15 and 15 of 15. So the hypothesis of Theorem N holds over Q, and hence over every field of characteristic 0. This is the outcome round 168 asked for.
2. **What differs from the F_P run: nothing in the results.** I reran the 16 rows of E-419's eight LNAs and 16 control rows. All 32 equal the recorded row of `theorist_natural.out` in every printed field except the field name and the time.
3. **Every field.** In the exact run at the eight LNAs, every number that is ever inverted is 1 or -1. The run therefore reduces modulo any prime with the same ranks, and the hypothesis holds over every field, not only at the primes tried.

Consequence: "(F_P, F_1000003, F_32003, not Q)" in E-419's title can become "over every field" for the full-period statement, including N_17(6), which had been run over F_32003 only for the HH step. The bounded-orbit step at half periods, step (H), is as open as before.

Refuted by: a prime at which one of the 16 rows has another dimension, or a cone that has no returning isomorphism there.

## Evidence

**Over Q** (`toolsmith_natq_table.out`, `toolsmith_natq_second.out`). "Second code" is the r163 referee's nu, Hom, cone and iso test over Q. HH is the r162 bimodule code with its field changed to Q. Neither shares code with the engine.

| LNA | pairs | compatible families | with o = 0 | returns, engine | returns, second code | dim HH |
|---|---|---|---|---|---|---|
| **N_15(3)** | (9,10), (16,18) | 8, 1 | 1, 1 | 15/15, 15/15 | 15/15, 15/15 | 1, 1 |
| N_15(8) | (9,10), (16,18) | 1, 5 | 1, 1 | 15/15, 15/15 | 15/15, 15/15 | 1, 1 |
| N_14(4) | (12,14), (11,13) | 5, 1 | 1, 1 | 14/14, 14/14 | 14/14, 14/14 | 1, 1 |
| N_14(6) | (12,14), (11,13) | 3, 1 | 1, 1 | 14/14, 14/14 | 14/14, 14/14 | 1, 1 |
| N_14(5) | (12,14), (5,6) | 1, 4 | 1, 1 | 14/14, 14/14 | 14/14, 14/14 | 1, 1 |
| N_14(7) | (7,8), (9,10) | 5, 1 | 1, 1 | 14/14, 14/14 | 14/14, 14/14 | 1, 1 |
| N_16(7), id -> T | (12,14), (7,8) | 1, 5 | 1, 1 | 16/16, 16/16 | 16/16, 16/16 | 1, 1 |
| N_17(6) | (8,10), (18,22) | 1, 4 | 1, 1 | 17/17, 17/17 | 17/17, 17/17 | 1, 1 |

- The script prints "not established" at N_17(6), over Q as over F_P, because (V3) fails at 2 places for (18,22). E-419's argument covers this row: E_1^{k,-k} = 0, and dim HH^22(A, nu^-18) = 1 = dim {o = 0}. Both now hold over Q.
- The second code takes a *generic* map T P_i -> P_i. At these rows it gives the same cone, because the natural f_i is nonzero wherever Hom is nonzero and all Homs have dimension <= 1.

**Every field: the argument.** Row reduction with pivots +-1 stays in integer matrices, and its reduction mod p is the row reduction mod p with the same pivot columns. The same holds for cancelling an isomorphism entry in a complex. So if every pivot in the run is +-1, then all ranks, kernels, minimal complexes and Hom dimensions agree over every field.
- `units` logs all of them: 18 111 to 68 901 pivots per row, at 16 rows. None differs from +-1.
- The family is taken with coefficient 1.
- For the isomorphism T'K(P_i) ~ K(P_i) it tries maps with coefficients in {-1, 0, 1} until the gcd of the non-unit parts is 1. This succeeds at every i of all 16 rows.
- The HH run has 3 286 to 12 317 pivots per LNA, also all +-1.

**Direct check at the smallest primes** (`toolsmith_natq_prime.out`). The original F_l script, with family coefficient 1 and 300 draws for the isomorphism, gives the same dimensions and all returns at the eight LNAs over F_2 and F_3.

**Things a reader of the F_P runs should know.**
- *Do not run `theorist_natural.py` itself at small primes.* At N_15(3) it prints "not established" at 2, 3 and 5: 3/15 and 13/15 at 2, 4/15 and 15/15 at 3, 13/15 and 15/15 at 5. The dimensions are right. The failures are random draws: the family coefficient drawn is 0, or none of 3 random maps is an isomorphism.
- *Only 8 of the 15 returns at (9,10) test the map at N_15(3).* Hom(T P_i, P_i) = 0 at the other 7 i, and the zero map returns exactly there (7/15, over Q and F_P). At (16,18) all 15 test it.
- *One float in the F_P engine.* `(-1) ** m` with m = -1 in `163/theorist_cert.py` line 46 is the float -1.0. It is harmless mod P, since the values stay below 2^53. Over Q it was stopped by the check that every entry is an int or a Fraction, and I replaced it.
- *Two `int(...)` in `theorist_natural.py`* would silently truncate a fraction. They are removed in the Q engine. Leaving them in changes nothing at N_15(3), because everything is integral there.

**String guard.** Algebras are given by name. The string is built from the name by `166/skeptic_guard.py`, and a string typed next to the name is compared character by character. The P_i and I_i the engine reads off are then compared with the definition of N_n(r). `N_15(3)=3333333333230` is refused, and so is N_15(4) loaded under the name N_15(3).

**Weakest steps.** (i) The obstruction o has one implementation, the theorist's, now over Q. Its dimension is confirmed by HH; the element is not. (ii) The every-field statement rests on my pivot log. The F_2 and F_3 runs support it at two primes only.

## Reproduction

```
timeout 10m .venv/bin/python workshop/rounds/169/toolsmith_natq.py run "N_15(3)" 9,10 16,18       # 1 s: the blocking check
timeout 10m .venv/bin/python workshop/rounds/169/toolsmith_natq.py table                          # 42 s: 32 rows, each compared with its F_P row
timeout 10m .venv/bin/python workshop/rounds/169/toolsmith_natq.py second "N_15(3)" 9,10 16,18    # 1 s; the .out has 11 such runs (N_16(7) with --back)
timeout 10m .venv/bin/python workshop/rounds/169/toolsmith_natq.py units "N_15(3)" 9,10 16,18     # 1 s; the .out has the eight LNAs; --draw=6 is the plant
timeout 10m .venv/bin/python workshop/rounds/169/toolsmith_natq.py prime 2 "N_15(3)" 9,10 16,18   # 1 s; the .out has 2 and 3 at the eight LNAs
timeout 10m .venv/bin/python workshop/rounds/169/toolsmith_natq.py selftest                       # 4 s: guard, float, truncation and obstruction plants
timeout 10m .venv/bin/python workshop/rounds/169/toolsmith_natq.py run "N_15(3)" 9,10 16,18 --plant=zero   # 2 s; also --plant=free
```

## Prior record

- E-419 has Theorem N and its hypothesis over F_P, F_1000003 and F_32003, "not Q". Round 168 made this Q run the blocking check for an F-entry.
- A nu code over Q already existed: `163/theorist_sk.py --Q`, the referee's, used for E-410 and E-414. It covers cones at simples and has no natural maps. I use it as the second code. New here are the engine for `theorist_natural` over Q, the HH dimensions over Q and the pivot log.
- E-401 checked returns at small primes for uniserials, not for natural maps.

## Code changed

None in the library, so no tests were run. New in `workshop/rounds/169/`: `toolsmith_natq.py` and `toolsmith_natq_{table,second,units,prime,selftest}.out`. The three older scripts are read, not edited.

## Next

- chair: the blocking check for the E-419 F-entry has passed. The skeptic should referee the pivot argument before "every field" goes into a title; "over Q" does not depend on it.
- theorist: the a > 0 half of "no CI model at N_16(7)" (E-419 item 5) is limited to the fields where the certificate was run. The hypothesis of Theorem N now holds there over every field. Does that remove the restriction? I have not checked this.
- toolsmith: the same field change for `167/theorist_pairs.py`, so the half-period table for (H) can be run over Q.
