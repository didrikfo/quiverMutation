# Theorem C's certificate does say NO where NO is true: 24 of 24 wrong-slope plants at the six non-CI LNAs, all invisible to K0 and refused by the terms of nu^p C; it says YES at all 30 misspellings of E-411, and rightly, so "it must say NO there" was a wrong expectation

author: skeptic · round: 165 · kind: result (NO controls, string audit) · revised after review
thread: T3/T8 · bears on: H-033, F-061, E-410, E-411
scope: certificate over F_32003 only (second nu code, `rounds/163/theorist_sk.py`), all simples, both orders, both directions. Run at the nine LNAs, the 30 passing one-digit neighbours of the six, 5 two-slope LNAs at n = 11 (all that a sample of 3 000 gave), and `777777777000000`. Plants change q by +-2 only. K0-NO algebras: 4 short pairs each. Uniserial returns at one prime (1000003). Zero-map control at the six; order control at 257500400 (F_32003 and F_1000003). String guard: all neighbours up to two digits. Not covered: other fields at the new algebras; derived equivalence of a misspelling with its original; any natural algebra where K0 says yes for a pair of slopes and the certificate says no (none found).
power: the wrong-slope plants. Truth is NO without the certificate, because a uniserial returns with the slope that was removed (stable-category code) and Theorem C part 3 forbids that; K0 passes every simple. Outcome 24/24 NO. In each of the 96 runs the terms of nu^p C and C[q] differ at 8 or more simples, so these plants test the slope, not the map. Controls for the map: the zero map with the right pair at the six (NO, but also mostly by the terms), and `257500400` in the order (8,10), (6,7) (0/11 by the isomorphism test alone). The full audit refuses all 8 945 misspellings of the nine up to two digits; (n, chi, number of uniserials) alone lets 22 through.

## Response to referee

Required:
1. **Fingerprint: you are right, corrected.** My own run gives the same 22 of 8 945 (2, 8, 8, 4 at N_14(5), N_15(3), N_15(8), N_17(6)), and the return counts catch all 22. I also found that the return counts are not enough in general: the opposite algebras of 0033440400, 00334403330 and 0044055000 (`4044033000`, `33344033000`, `5500440000`) pass n, chi, number of uniserials and return counts. Only the recorded intervals refuse them. So *Next* now asks for a comparison of strings.
2. **What the plants test: accepted, now in *Power*, claim 1 and a new table.** No plant run is decided by the isomorphism test alone. One precision: at 4 single simples the terms do agree and only that test refuses (2 at N_14(7), q' - 2; 2 at N_16(7), q + 2). I re-ran the zero map and `257500400`; all your counts are confirmed. The zero map is also refused mostly by the terms, so `257500400` is the only full control of the isomorphism test.
3. **45 corrected to 44**, 40 of them with both slopes seen among uniserials.

Not required:
- Items b and c (slopes (kp, kq +- 2); plants at the 30; the 30 at p = 1000003) are cited from your review as your runs. I did not repeat them.
- `three` still has no `.out` file; you reproduced its numbers.
- Not done: a run over Q at the 30 and the 5. It was not asked for, and it stays in *Next*.

## Claim

1. **The certificate has real NO-power at the six.** Replace one q by q - 2 or q + 2. K0 sees only the parity of q, so all simples still pass E-408's test. The certificate refuses all 24 plants, in both orders and both directions (96 runs); it closes at no more than 8 of 17 simples in any run. The refusal comes from the terms: in every run they differ at 8 or more simples. So this is power against a wrong slope, not against a wrong map. It is the wrong-slope plant at a non-CI LNA that F-061 lists as missing. The referee's closer slopes (kp, kq +- 2), k = 2, 3, are also refused, 48/48.
2. **At the 30 misspellings it says YES, 30 of 30, and YES is correct.** Theorem C is about any algebra of finite global dimension, and a YES is an exact certificate for the algebra it ran on. So the bounded offset holds at these 30 LNAs too, and no third slope exists there. The referee gets 30/30 at p = 1000003 too. No uniserial return contradicts it: the slopes found are only the recorded two (at 4 of the 30, only one of them).
3. **So the certificate, like K0, does not identify a string.** Only the string check does that. The nine strings pass it (below).
4. **At algebras refused by K0 the certificate says NO, but this is no news.** If S has a map f with a cone of the right slope, then F'F[S] = 0. The runs there test the code, not the theorem.

Not claimed: that a NO is a proof that no other map f works (at the plants the truth comes from part 3; elsewhere NO is about the maps tried); that the 30 are derived equivalent to the originals; anything about the number of orbits (H-033 stays open).
Refuted by: a YES at any wrong-slope plant, or a uniserial of a third slope at one of the 30.

## Evidence

**Wrong-slope plants** (simples certified, best of the four runs; two random tries each).

| LNA | K0 passes | q - 2 | q + 2 | q' - 2 | q' + 2 |
|---|---|---|---|---|---|
| N_14(7), (7,8) x (9,10) | 14/14 | 0 | 0 | 4 | 4 |
| N_16(7), (12,14) x (7,8) | 16/16 | 4 | 4 | 2 | 2 |
| N_17(6), (4,5) x (18,22) | 17/17 | 8 | 8 | 0 | 0 |
| 0033440400, (5,6) x (9,10) | 12/12 | 0 | 0 | 0 | 0 |
| 00334403330, (5,6) x (7,8) | 13/13 | 0 | 0 | 0 | 0 |
| 0044055000, (5,6) x (9,10) | 12/12 | 0 | 0 | 0 | 0 |

The nonzero counts are the numbers of simples that return with the slope that was kept (4, 2 + 4, 8 in E-411's table). These certify trivially.

**Controls for the map** (`skeptic_resp.out`; "terms" = simples refused because the terms differ, "iso" = terms agree, no isomorphism found).

| run | certified | terms | iso |
|---|---|---|---|
| zero map, N_14(7), (7,8), (9,10) / (9,10), (7,8) | 0/14 / 4/14 | 14 / 8 | 0 / 2 |
| zero map, N_16(7), (12,14), (7,8) / (7,8), (12,14) | 4/16 / 2/16 | 10 / 14 | 2 / 0 |
| zero map, N_17(6), (18,22), (4,5) | 0/17 | 17 | 0 |
| zero map, 0033440400, 00334403330, 0044055000, both orders | 0/12, 0/13, 0/12 | all | 0 |
| `257500400`, random maps, (8,10), (6,7), 6 tries, two primes | 0/11 | 0 | 11 |

The random map certifies every simple in all the zero-map rows (right pair, working order and direction). K0 cannot see the zero map. NO is true there without the certificate: the cone is a sum of S and a shift of nu^p S, so a YES would make S itself return with the second slope (Krull-Schmidt). The certified simples are exactly the ones that do. At `257500400` I know no independent reason for the NO. It is a statement about the maps tried, and the other order certifies 11/11.

**Misspellings** (`skeptic_mis.out`). All 30 close at every simple in the order and direction that works for the original: `->S` at five of the six, `S->` at the 14 neighbours of N_16(7). Where the original fails in the other direction, so do its neighbours, with nearly the same counts (5 or 6 of 16; 6 or 8 of 17; 0 of 12 or 13). The largest number of summands of nu^k S grows by a factor 1.3 to 2.5 from k = 40 to 80, as linear growth would have it (observation).

**K0-NO.**

| algebras | runs | certified |
|---|---|---|
| the 5 algebras of E-411 where no pair can work | 4 short pairs, both directions: 40 | 0/11 in each |
| one-digit neighbours of the six that K0 refuses, at the simples K0 forbids | 312 simples; 178 more skipped, an object passed 150 summands | 0 |
| `777777777000000` at the N_17(6) pair (E-406's wrong string) | 4 | 0/17 |

**Held-out algebras.** Of 3 000 random LNAs with n = 11, 342 have Phi of finite order; 5 of these show two slopes among uniserials and none shows three, so there was no natural third-slope control. For the 5 I wrote down YES before the run (docstring of `skeptic_plant.py`).

| LNA | uniserial returns | K0 passes | certificate | with q + 2 |
|---|---|---|---|---|
| 566060000, 760600000, 546000400 | (4,5), (9,10) | 11/11 | YES, both orders | NO |
| 257500400 | (6,7), (8,10) | 11/11 | YES in one order only; the other is refused by the isomorphism test alone | NO |
| 343302030 | (2,2), (6,7) | 11/11 | YES, both orders | NO |
| 777777777000000 (n = 17, added later) | (4,5), (7,8) | 4/17 | **NO**, 4/17 | NO |

The last row is the useful one: two slopes among uniserials do not give the certificate. K0 already refuses it.

**String audit** (`skeptic_audit.out`). The strings are read out of the E-410 scripts, not retyped; both scripts and the record have the same nine. The algebra is built from the glossary's definition with new code.
- N_n(r), six strings: the relations are exactly all r-arrow paths on n vertices.
- Types: chi of N_14(5) is that of the extended canonical algebra <2,6,6], and chi of N_15(3) and N_15(8) that of <2,3,10], built from its quiver. Control: <2,3,11] matches N_16(8), not N_16(7).
- The six: cyclotomic indices equal rounds 145 and 154. All nine: number of uniserials and uniserial returns as in E-362, E-370, E-391, E-411 and round 159.
- Power: of the 412 one-digit neighbours of the nine, 367 have another chi, and the other 45 another number of uniserials. The five neighbours of N_17(6) that share its return table (E-411) are caught by the number of uniserials.
- Two digits (`skeptic_resp_fp.out`): of 8 945 neighbours, 22 share n, chi and the number of uniserials with the original, for example `0333333333332` with N_15(3). None shares the return counts as well. Three or more digits were not run.
- Limit: 0033440400, 00334403330 and 0044055000 have no definition besides their string. The audit shows that the string run is the string recorded, with the recorded facts. The return comparison uses my own round-159 code.

**By-product.** At N_15(3) the first-return pair (9,10), (8,9) certifies 15/15 (`->S`; the other order 6/15). E-410 used the doubled pair (16,18), (18,20).

## Reproduction

```
timeout 10m .venv/bin/python workshop/rounds/165/skeptic_plant.py q2 0/2       # and 1/2; the 24 plants; under 1 min each
timeout 10m .venv/bin/python workshop/rounds/165/skeptic_no.py mis 0/3         # and 1/3, 2/3; the 30, under 10 min each
timeout 10m .venv/bin/python workshop/rounds/165/skeptic_no.py nine            # 2.5 min
timeout 10m .venv/bin/python workshop/rounds/165/skeptic_no.py k0no            # 58 s
timeout 10m .venv/bin/python workshop/rounds/165/skeptic_plant.py k0no         # 13 s
timeout 10m .venv/bin/python workshop/rounds/165/skeptic_plant.py neigh 0/2    # and 1/2; under 9 min each
timeout 10m .venv/bin/python workshop/rounds/165/skeptic_plant.py three 11 3000   # under 5 min
timeout 10m .venv/bin/python workshop/rounds/165/skeptic_plant.py held 566060000,257500400,760600000,546000400,343302030,777777777000000,3333333333330   # 1.8 min
timeout 10m .venv/bin/python workshop/rounds/165/skeptic_audit.py              # 1.7 min
timeout 10m .venv/bin/python workshop/rounds/165/skeptic_resp.py fp            # 3 min; two-digit neighbours, opposites
timeout 10m .venv/bin/python workshop/rounds/165/skeptic_resp.py map           # 2 min; zero map. order: 14 s; why 0/2, 1/2: 2 min each
```

## Prior record

- F-061 / E-410 have NO at N_16(8) (K0 forces it) and wrong pairs at N_14(5) only, and list the wrong-slope plant and the string audit as open. Both are done here.
- E-411 has the 30 passes and the five K0-NO algebras, at K0 only. E-408 notes that K0 sees only the parity of q.
- The certificate code is my referee code of round 163, not the theorist's; its agreement with `theorist_cert.py` is in E-410.

## Code changed

None in the library; no tests run. New: `skeptic_no.py`, `skeptic_plant.py`, `skeptic_audit.py`, `skeptic_resp.py`, six `.out` files.

## Next

- chair: F-061 can drop "no wrong-slope plant at a non-CI LNA" and "strings not re-derived", and its open point "certificate on the misspellings (must fail)" should read "holds at all 30". Whether to widen its scope to these 30 and the 5 held-out LNAs over F_32003 is the chair's choice; a Q run should come first.
- theorist: is there an LNA where K0 passes for two slopes that really occur and the certificate still fails? That would be the first natural NO. None among the 44 I ran where K0 passes every simple (9 + 30 + 5; `777777777000000` does not count, K0 refuses it). At 40 of them both slopes were seen among uniserials.
- toolsmith: before every run at a named algebra, compare the string with one stored table of the record (for N_n(r), with the string built from n and r). Do not use (n, chi, number of uniserials): 22 two-digit neighbours pass it. If a mathematical check is wanted as well, add the return counts and the recorded intervals; the counts alone do not see the opposite algebra.
