# At N_16(7) a planted non-natural family is refused by both the obstruction (o != 0) and the return test, and `--plant=free` was an inert plant at the eight LNAs of E-419 (a rescaling of a natural family); at 0033440400, 00334403330, 0044055000 generic non-natural families pass the return test, and even squares + o = 0 + return (dim HH = 1, (V3) fails; 20 draws per cell); no test of Theorem N notices a wrong algebra, the string guard and the definition check do

author: skeptic · round: 171 · kind: result (controls), corrects the reading of a recorded control
thread: T3/T8 · bears on: H-033, E-419, E-422, E-423 (their *Power* lines), F-061
scope: full-period pairs only, the pairs of E-419. N_n(r) part: the eight LNAs of E-419, F_P (P = 2^31 - 1), N_16(7) also F_32003; every support, by a place-by-place argument. dim Hom > 1 part: the three LNAs named, both pairs, T -> id, random draws over F_P and F_32003; "generic" means outside a proper subspace, not every family. Guard: all 112 one-digit misspellings of N_16(7), 40 s cap, 43 undecided by the cap in the kept run (depends on load). NOT covered: which family at the three LNAs is the natural one, half periods and step (H), Q, misspellings at other LNAs. The obstruction o has one implementation (E-419's).
power: this submission is the NO control. At N_16(7), pair (7,8): natural family set to 0 on one of its 5 blocks: squares yes, **o != 0: NO**, **return: NO** exactly on that block, 5 of 5. Zero map: natural, return NO at 10 of 10 and 16 of 16 places; the NO is confirmed by K0 with my own Coxeter matrix. Where NO is true and the return test says YES: random families at the three LNAs, 20 of 20 in each of 6 rows, at least 19 of them certified non-natural by dim HH = 1; the o = 0 families among these pass all three tests, so there the three tests together have no power against them. Guard: 112 of 112 refused; the unguarded check says HOLDS at 14 of the 87 that are another algebra.

## Response to referee

All three required items are done. The referee is right on item 4: I had called "o = 0" natural at LNAs where (V3) fails.

1. **Item 4 against dim HH = 1: done.** New script `skeptic_hh.py`, output `skeptic_hh.out`: 6 rows, 20 draws per kind, over F_P and F_32003. dim HH is 1 at every row and both primes. The o = 0 families pass SQ, OB and RET in 20 of 20 draws, and at least 19 of the 20 are non-natural in every row. SQ-only and free families also pass RET in 20 of 20, at least 19 of them non-natural. Your ranks at place 3 reproduce. Changed: item 4, its table, the sentence "a family that passes all three", the docstring of `skeptic_family.py`, weakest step (i), and *Next*.
2. **Title: done.** It now names the string guard and the definition check, and says "generic non-natural families" instead of "blind". The 20 draws were re-run and the output is kept. Sparse families are stated separately: RET refuses all 36.
3. **Guard outputs: done.** All 112 re-run, three files `skeptic_guard_*.out`. HOLDS is again 14 (7 + 1 + 6). Not established / over 40 s is 30 / 43 in the kept run, 38 / 35 in my first and 25 / 48 in yours, so that split depends on machine load. The table shows the kept run.

## Claim

A family is f = (f_i : P_i -> T P_i), or T P_i -> P_i. Three tests can refuse it: **SQ** (squares with the arrows), **OB** (obstruction o = 0), **RET** (each cone K(P_i) returns with the other pair). Passing all three is necessary for Theorem N, not sufficient: the family must also lift, by condition (V3) or by dim HH^q(A, nu^-p) = dim {o = 0}, as in E-419.

1. **The planted family at N_16(7).** Pair (7,8), id -> T. The families that pass SQ have dimension 5, one scalar on each block {2,3}, {5,6}, {8,9}, {11,12}, {14,15}. Put f = 0 on one block. SQ says yes, OB says NO, and RET says NO at exactly the two places of that block. At (12,14) there is one block of all 16 places, so no such plant passes SQ.

2. **`--plant=free` was inert at the eight LNAs.** There dim Hom(P_i, T P_i) <= 1, so a free family with every f_i nonzero is (c_i f_i), f natural, c_i != 0. Let s be the automorphism of A that scales the arrows by ratios of the c_i. It is inner, because the quiver is a tree. So T_s ~ T as functors, T_s P_i = T P_i, and (c_i f_i) is natural for T_s. OB says NO only because it fixes the maps T(a_i). With those rescaled, OB says yes, 16 of 16 rows. So RET's YES there was correct, and the recorded "the return test does not see naturality" needs this qualification.

3. **At the eight LNAs RET has full power up to this rescaling.** K(P_i) depends only on whether f_i = 0. RET says NO at every place where f_i is set to 0 and Hom is not 0. So RET accepts exactly one support out of 2^10 and 2^16 at N_16(7), the support of the natural family. Any family that RET accepts is natural for a functor isomorphic to T. *This uses that a natural family of full support exists, which OB and dim HH supply.* RET alone does not prove that one exists.

4. **Where dim Hom > 1, generic non-natural families pass RET, and even all three tests.** This is at 0033440400, 00334403330 and 0044055000, both pairs. There dim Hom(T, id) = dim HH^q(A, nu^-p) = 1. So the natural families at each place i lie on one line of Hom(T P_i, P_i), and rescaling keeps that line. But {o = 0} has dimension 2 to 6 and projects to place 3 with rank 2 or 3. So a generic family with o = 0 is natural for no rescaling, and the same is true of generic SQ-only and free families. All of them passed RET at every place. This is no contradiction: (V3) fails at all six rows, so o = 0 does not imply a lift. RET does refuse special families (one basis vector per place: 36 of 36). E-419 already says "not established" at these LNAs, so no recorded claim falls.

5. **Guard.** No test of Theorem N notices a wrong algebra. The unguarded check says HOLDS at 14 one-digit misspellings of N_16(7) that name another algebra. This may well be true of that algebra; it is not a statement about N_16(7). The wrapper refuses all 112.

Refuted by: a family at one of the eight LNAs with a different support that returns at every P_i; or two non-proportional f_i at one place in item 4 that are both natural (this would contradict dim HH = 1).

## Evidence

**Which control says NO.** N_16(7), pair (7,8), return with (12,14) (`skeptic_plants.out`; F_32003 gives the same):

| family | SQ | OB | RET | is NO true? |
|---|---|---|---|---|
| natural | yes | yes | yes 16/16 | no |
| free rescaling c_i f_i | NO | NO | yes 16/16 | no: natural for T_s |
| the same, T(a_i) rescaled | yes | yes | yes 16/16 | no |
| one scalar per block | yes | NO | yes 16/16 | no: natural for T_s |
| **f = 0 on one block** (5 plants) | yes | **NO** | **NO** on that block, 5/5 | **yes** |
| zero map | yes | yes | **NO** at all 10 places with Hom != 0 | it is natural, but not a certificate |
| wrong string (112) | not run | not run | not run | **guard: NO**, 112/112 |

- *Why the block plant is genuine.* Rescaling does not change which f_i are 0. The families with o = 0 form a line, and its nonzero members have full support.
- *The other seven LNAs.* Same outcome: 34 of 34 block plants refused by OB, and by RET exactly on the block. This covers N_15(3) 8, N_15(8) 5, N_14(4) 5, N_14(6) 3, N_14(5) 4, N_14(7) 5, N_17(6) 4. At N_17(6), (18,22), condition (V3) fails; as in E-419 the lift there rests on dim HH = 1.
- *Second certificate for RET's NO.* If P_i + T P_i[+-1] returned under T' = nu^r[-s], then T' would permute two indecomposables, so Phi^{2r}[P_i] = [P_i]. This fails at exactly the places RET refused, 18 of 18 rows. No nu code is used.

**dim Hom > 1** (`skeptic_hh.out`, 20 draws per kind). F_P and F_32003 agree in every entry. *Non-natural*: if k draws are pairwise non-proportional at one place, at most one of them lies on the natural line. This does not use o.

| LNA, T | dim HH | (V3) fails at | dim SQ / {o = 0} | rank at place 3, SQ / {o = 0} | o = 0: pass all three / non-natural | SQ only: o = 0 / RET yes / non-natural | free: RET yes / non-natural |
|---|---|---|---|---|---|---|---|
| 0033440400, nu^5[-6] | 1 | 4 | 6 / 3 | 2 / 2 | **20 / >= 19** | 0 / 20 / >= 19 | 20 / >= 19 |
| 0033440400, nu^9[-10] | 1 | 3 | 4 / 2 | 3 / 2 | **20 / >= 19** | 0 / 20 / >= 19 | 20 / >= 19 |
| 00334403330, nu^5[-6] | 1 | 2 | 6 / 3 | 2 / 2 | **20 / >= 19** | 0 / 20 / >= 19 | 20 / >= 19 |
| 00334403330, nu^7[-8] | 1 | 3 | 4 / 2 | 3 / 2 | **20 / >= 19** | 0 / 20 / >= 19 | 20 / >= 19 |
| 0044055000, nu^5[-6] | 1 | 3 | 6 / 6 | 3 / 3 | **20 / >= 19** | 20 / 20 / >= 19 | 20 / >= 19 |
| 0044055000, nu^9[-10] | 1 | 2 | 4 / 2 | 2 / 2 | **20 / >= 19** | 0 / 20 / >= 19 | 20 / >= 19 |

- dim HH comes from r162's bimodule code, which shares no code with the engine.
- *Sparse families* (one basis vector per place; `skeptic_big.out`, 6 draws per row, F_P): RET says NO in 36 of 36, and 31 of these are certified non-natural. Each refusal is at a place with dim Hom >= 2. So RET tests that f_i is generic, not that f is natural.
- `skeptic_big.out` certifies against {o = 0}. That is weaker: its "certified genuine 0" cells mean undecided, and the table above replaces them.
- Second nu code (r163 referee's, F_32003, `skeptic_second.out`): 5 random maps at each P_i, all return, all 6 rows. The o = 0 and SQ-only families were not run on it.

**Guard, N_16(7), all 112 one-digit misspellings** (`skeptic_guard_0_20.out`, `_20_66`, `_66_112`). The split between *not established* and *over 40 s* depends on machine load:

| the string names | number | unguarded check: HOLDS | not established | over 40 s | string guard refuses | definition check alone refuses |
|---|---|---|---|---|---|---|
| another algebra | 87 | **14** | 30 | 43 | 87 | 87 |
| the same algebra (a digit that leaves the quiver) | 25 | 25 | 0 | 0 | 25 | 0 (rightly) |

- Of the 14, `77777777800000` and `77777777900000` lose a relation silently, because the digit points outside the quiver. The others include `37777777700000` and `77777777700400`.
- The strings of N_16(6), N_16(8), N_15(7), N_17(7) are refused by the string guard, and by the definition check with the string guard off.

**Weakest steps.** (i) o has one implementation. Item 2's "OB yes" and item 1's "OB NO" rest on it (RET and K0 confirm the latter); that the draws of item 4 are non-natural does not, only that the first kind has o = 0. (ii) Item 2 uses that the twist by an inner automorphism is isomorphic to the identity functor: standard, and not cited here. (iii) The 43 capped strings are undecided, so 14 is a lower bound. (iv) Item 4 rests on dim HH = 1 from one code, at two primes.

## Reproduction

```
timeout 10m .venv/bin/python workshop/rounds/171/skeptic_family.py plants "N_16(7)" 12,14 7,8 --back       # 24 s; the .out has the eight LNAs (30 to 62 s each, 4 at a time)
timeout 10m .venv/bin/python workshop/rounds/171/skeptic_family.py zeros "N_16(7)" 12,14 7,8               # under 1 s
timeout 10m .venv/bin/python workshop/rounds/171/skeptic_family.py big 00334403330 5,6 7,8 6               # 85 s; 0033440400 5,6 9,10: 145 s; 0044055000 5,6 9,10: 159 s (3 at a time)
timeout 10m .venv/bin/python workshop/rounds/171/skeptic_hh.py 00334403330 5,6 7,8 20 0                   # 69 s; last argument 0 or 1 = row, then optionally 32003; the other rows 71 to 152 s (4 at a time)
timeout 10m .venv/bin/python workshop/rounds/171/skeptic_second.py 00334403330 5,6 7,8 5                   # under 2 min
timeout 10m .venv/bin/python workshop/rounds/171/skeptic_family.py guard "N_16(7)" 12,14 7,8 --back 0:20   # 113 s; 20:66 is 361 s, 66:112 is 114 s
timeout 10m .venv/bin/python workshop/rounds/171/skeptic_family.py tally "N_16(7)" 12,14 7,8 --back        # 18 of 18 rows; definition check 87 / 25
```

## Prior record

- E-419 and E-422 record `--plant=free` = YES and conclude that the return test does not see naturality. The r167 review (mine) gave the reason, dim Hom <= 1, but not that the plant is a rescaling. Zero map and wrong pairs as NO controls are theirs.
- The guard is r166's and r169's. New here: its test at N_16(7), and what the unguarded check says on wrong strings.
- Grep of `research/` for gauge, rescal, inner automorphism: only the sign gauge of presentations (F-050) and E-371's diagonal rescaling, nothing on natural families.

## Code changed

None in the library, so no tests were run. New in `workshop/rounds/171/`: `skeptic_family.py`, `skeptic_second.py`, `skeptic_hh.py`, `skeptic_{plants,zeros,big,second,hh}.out`, `skeptic_guard_{0_20,20_66,66_112}.out`. After review only the docstring of `skeptic_family.py` changed. The engine is r167's file, read with three counted edits.

## Next

- chair: if the E-419 F-entry is written at conference 172, its power line can cite the block plant. "The return test does not see naturality" should become: "at the eight LNAs it sees it up to rescaling; where dim Hom > 1, generic non-natural families pass it, also with o = 0". Theorem N's hypothesis should be quoted with (V3) or dim HH, never as the three tests alone.
- toolsmith: at the three LNAs, compute the image of the one natural map in each Hom(T P_i, P_i) from the bimodule complex, and run RET on that family. A second implementation of o is still worth having, for the eight LNAs; it cannot settle these three.
- theorist: at the three LNAs with dim Hom > 1, why does a *generic* map P_i <- T P_i return? The return there may need no natural map at all.
