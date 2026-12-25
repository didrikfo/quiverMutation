# E-408's K0 two-factor test reproduces at all six LNAs (84 of 84 simples, 18 killed by one factor) with code that uses no Cartan matrix; planted NOs are refused; but the 84 are six facts, each decided by the Coxeter polynomial since Phi has finite order there, and a misspelled string can pass K0 and every recorded return

author: skeptic · round: 163 · kind: result (independent replication)
thread: T3/T8 · bears on: H-033, E-408 (also E-401's nu code, reused)
scope: K0, exact integers, the six LNAs N_14(7), N_16(7), N_17(6), 0033440400, 00334403330, 0044055000; all 40 rows of `toolsmith_k0cert.out`; pairs with p <= 40; uniserial first returns at the six, and at the 30 passing one-digit neighbours, at one prime (1000003); neighbours up to two digits away (6 028) for K0 and chi. Not rebuilt: the n = 7..11 scan (only its 5 NO algebras were tested), the growth reruns, the minimal pairs of the CI controls. No Hom space or cone computed.
power: says NO on 38 of 38 wrong pairs at the six; at the 5 algebras `240033030`, `303304000`, `303304002`, `304040030`, `040033030`, where no pair can work (0 of 11 simples killed at each); at N_16(8), where irreducible non-cyclotomic chi forbids any pair (E-364). Two planted code errors fail the built-in check at 6 of 6. **No power** against a wrong algebra with the same chi: 30 of 275 one-digit misspellings of the six pass, and 5 of the 30 (all at N_17(6)) also have the identical uniserial return table.

## Response to referee

All three required items are done, with my own runs (`skeptic_resp.py`); each number of the review reproduces.

1. **False sentence replaced: the referee is right.** Run at all 30 passing neighbours, not only the 14: the full list of recorded returns catches 25 and misses the five at N_17(6), whose whole return table is identical. Table added under *Neighbours*; claim 4, title, scope, power and *Next* changed; "I did not run the toolsmith's calibration" dropped.
2. **Orders stated** in claim 3 and the first table: 63, 84, 72, 45, 35, 45 up to sign (`order`). chi is now the truth source for the 38 wrong pairs: NO at 38 of 38, agreeing with the simples.
3. **Prior record** now credits `rounds/162/toolsmith.md` for "all simples pass" being the same statement as F'F = 0.

Also taken from the review: search depth doubled (`deep`), neighbours to two digits (`two`), "decided by chi" made precise.

## Claim

1. **84/84 reproduces**, and so does everything E-408 says at the six: one factor kills 4 + 6 + 8 + 0 + 0 + 0 = 18 simples, the same ones; the recorded pair is the unique minimal pair with p <= 40. All 40 rows of the toolsmith's output, controls included, agree on the count and on both one-factor lists.
2. **The 18 are real returns, with the exact q.** K0 sees only the parity of q. My round-159 nu code, which works in the stable category and never uses K0, finds first returns of simples at exactly those 18, with nu^p S_i ~ S_i[q] for the recorded (p, q). Over all uniserials at each of the six the only first returns found are the two recorded pairs (searched to Omega^j, j <= twice the larger p + q).
3. **"84" overstates the evidence.** Phi has finite order at the six (up to sign 63, 84, 72, 45, 35, 45, in table order), so it is semisimple, and F'F = 0 is one identity per algebra, decided by the set of cyclotomic indices of chi (prior: `rounds/162/toolsmith.md`). (For infinite order chi alone would not decide it.) The count is 6 checks, not 84. The information per simple is in the one-factor lists.
4. **A pass does not identify the algebra.** 30 of the 275 other LNAs one digit away pass at the recorded pair, 14 of 69 at N_16(7). All 30 have the chi of the original, and no neighbour with that chi fails; the same holds up to two digits away (108 of 6 028 pass, exactly the 108 with the same chi). This is an observation about neighbours, not a theorem. Recorded returns do not close the gap: five misspellings of N_17(6) have its whole uniserial return table. This matters because E-408 itself found two mistyped algebras in E-406.

Not claimed: anything about a morphism S -> nu^p S[-q] or its cone. YES stays a necessary condition; H-033 does not move.
Refuted by: a simple at one of the six with F'F[S_i] != 0, or a row of the toolsmith's output that a correct code contradicts.

## Evidence

**Method.** The submission inverts a Cartan matrix (N = C^T C^-1). Here nu is built from resolutions: the syzygy of the interval [a, b] is [b+1, U_a], so S_i has a resolution by P_{a_0}, P_{a_1}, ..., and nu P_a = I_a gives nu[S_i] = sum (-1)^k [I_{a_k}]. Vectors are pushed through nu one step at a time. Built-in check: nu[P_a] = [I_a] for every a, by linearity from the simples.

| LNA | (p, q) x (p', q') | order of Phi up to sign | both | first alone | second alone | uniserials returning at (p, q) / (p', q') |
|---|---|---|---|---|---|---|
| N_14(7) | (7,8) x (9,10) | 63 | 14/14 | S2 S5 S10 S13 | none | 4 / 11 |
| N_16(7) | (12,14) x (7,8) | 84 | 16/16 | S1 S16 | S3 S6 S11 S14 | 17 / 4 |
| N_17(6) | (4,5) x (18,22) | 72 | 17/17 | none | S2 S3 S6 S8 S10 S12 S15 S16 | 4 / 14 |
| 0033440400 | (5,6) x (9,10) | 45 | 12/12 | none | none | 1 / 4 |
| 00334403330 | (5,6) x (7,8) | 35 | 13/13 | none | none | 1 / 4 |
| 0044055000 | (5,6) x (9,10) | 45 | 12/12 | none | none | 3 / 2 |

The return totals 15, 21, 18, 5, 5, 5 are the toolsmith's calibration counts. The opposite algebras give the same verdicts, as they must (a code check only).

**Planted NOs.**

| plant | truth is NO because | outcome |
|---|---|---|
| parity of q or q' off by one; one factor twice; p + 1; p' - 1 (36) | rad(chi) does not divide the product of the two factors (`order`) | 0 pass; 0 to 8 simples killed |
| half periods (6,7) at N_16(7), (9,11) at N_17(6) | as above | 4 of 16, 0 of 17 |
| N_16(8), all pairs with p, p' <= 20 | chi irreducible, not cyclotomic (E-364) | never more than 0 of 16 |
| the 5 algebras above, every pair | u = nu^12 is unipotent and (u - 1)^2 != 0; a pair killing x would give (u^m - 1)^2 x = 0, hence (u - 1)^2 x = 0 | every simple needs exponent 3 or 4 |
| code: resolution signs dropped; resolution cut short | nu P = I must fail | fails at 6 of 6, 6 of 6 |
| `777777777000000` as N_17(6); `66666666666000` as N_16(7) | wrong strings of E-406 | 0 of 17; refused |

The 5 algebras are the strongest control: the NO is proved for all pairs, and chi there is cyclotomic, as at the six.

**Neighbours** (one digit changed, distinct algebras, recorded pair):

| LNA | neighbours | all simples pass | of these, same chi | of these, same one-factor lists too |
|---|---|---|---|---|
| N_14(7) | 57 | 2 | 2 | 0 |
| N_16(7) | 69 | 14 | 14 | 2 |
| N_17(6) | 65 | 7 | 7 | 5 |
| 0033440400 | 26 | 2 | 2 | 2 |
| 00334403330 | 25 | 2 | 2 | 2 |
| 0044055000 | 33 | 3 | 3 | 3 |

For 14 of the 30 even the one-factor lists agree. Recorded uniserial returns that survive, with the recorded (p, q), at these 14 (`back`):

| LNA | neighbours | recorded returns kept |
|---|---|---|
| N_16(7) | 47777777700000, 77777777700400 | 20 of 21 each |
| N_17(6) | 606666666660000, 665666666660000, 666660666660000, 666666666060000, 666666666560000 | **18 of 18 each, table identical** |
| 0033440400 | 2033440400, 0233440400 | 4 of 5 each |
| 00334403330 | 20334403330, 02334403330 | 4 of 5 each |
| 0044055000 | 2044055000, 0244055000 | 3 of 5 each |
| 0044055000 | 0044355000 | 0 of 5 |

The other 16 keep 0 or 1. So one recorded return is a weak check (13 of the 14 keep most or all), the full list catches 9 of the 14 (25 of the 30), and at N_17(6) only a check of the string, n and the relations, is safe. This limits "a wrong algebra string is caught by the calibration" in the power line of `rounds/162/toolsmith.md`: true of the two strings tested there, not in general. Whether the 30 are derived equivalent to the originals was not asked.

**One count differs, by definition only.** At 00334403330 I count 108 passing pairs of 3 240, the toolsmith 28. Phi^35 = +-1 there, so the single factor at p = 35 is already 0, and the 80 pairs containing it pass trivially; that count leaves them out by definition. 28 + 80 = 108. The other five counts (20, 15, 20, 32, 32) and all six minimal pairs agree. The toolsmith decides pairs from the cyclotomic indices; I apply both factors to every simple.

## Reproduction

```
.venv/bin/python workshop/rounds/163/skeptic_k0res.py six          # 0.1 s
.venv/bin/python workshop/rounds/163/skeptic_k0res.py controls     # 6 s
.venv/bin/python workshop/rounds/163/skeptic_k0res.py unique       # 0.6 s
.venv/bin/python workshop/rounds/163/skeptic_k0res.py neighbours   # 1.5 s
.venv/bin/python workshop/rounds/163/skeptic_k0res.py opposite     # 0.1 s
.venv/bin/python workshop/rounds/163/skeptic_k0cmp.py rows         # 0.4 s, 40 rows, 0 different
.venv/bin/python workshop/rounds/163/skeptic_k0cmp.py ret          # 11 s
.venv/bin/python workshop/rounds/163/skeptic_k0cmp.py chi          # 3 s
.venv/bin/python workshop/rounds/163/skeptic_resp.py order         # 0.7 s, orders; chi at the 38 wrong pairs
.venv/bin/python workshop/rounds/163/skeptic_resp.py deep          # 25 s, double depth, no search capped
.venv/bin/python workshop/rounds/163/skeptic_resp.py back          # 77 s, returns at the 30 passing neighbours
.venv/bin/python workshop/rounds/163/skeptic_resp.py two           # 59 s, two-digit neighbours
```

## Prior record

- E-408 is the claim tested. Its referee had already rebuilt 84/84 and the one-factor lists with a separate Cartan-matrix code, not kept in the repository. This is the second rebuild and the first by another route; its code is kept.
- `rounds/162/toolsmith.md` ("Why YES is not surprising") has both halves of claim 3: F'F = 0 is decided by the index list of chi, and "all simples pass" is the same statement as F'F = 0. New here: only the wording "6, not 84"; the neighbour test and its returns (the five at N_17(6) were found by the referee, experimentalist), the exact q for the 18 from a code without K0, and the pair-independent NO control per simple in separate code.
- The returns are E-370, E-375, E-391; `skeptic_nu3.py` is from E-401.

## Code changed

None in the library. No tests run. New: `skeptic_k0res.py`, `skeptic_k0cmp.py`, `skeptic_resp.py`. The first was written after reading `toolsmith.md` but before opening `toolsmith_k0cert.py`, of which I later read only the pair-counting function, to explain 108 against 28.

## Next

- chair: E-408 can carry "independently rebuilt (163)"; suggest adding "six identities, decided by chi at finite order" next to 84/84. No more K0 work is needed on this form.
- theorist / toolsmith: the Hom step at the 66 non-returning simples is the first place where a NO could come from. Start at 0033440400 and 0044055000.
- anyone running the six: print n and the relations and compare them with the source before using a string. Recorded returns, even all of them, are not enough at N_17(6).
