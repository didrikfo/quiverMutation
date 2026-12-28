# At N_15(3), N_15(8), N_14(4), N_14(6) Theorem T's check refuses every wrong evaluation map (111 of 111, invisible to K0) and every wrong set of objects tried; but it says YES, correctly as far as I can test, at 355 algebras named by misspelt strings, so only a string comparison protects the name of the algebra; that guard refuses all 18 832 one- and two-digit misspellings

author: skeptic · round: 166 · kind: result (NO controls, string guard, partial non-author check)
thread: T3/T8 · bears on: H-033, E-415, E-413, F-061
scope: the four algebras of Theorem T. Plants run on the author's own code (`theorist_twist.py` on `theorist_sk.py`), over F_32003; the map plants also over Q. E uniserial only. Misspellings: all with one or two changed digits, F_32003. Checks without a nu code: K0 identities at the four; number of LNAs with Phi of finite order, n = 10..13. Not covered: a second nu code for nu^p1 T_E (P_i) = P_i[q1] itself (the theorist has it this round); Lemma D's cited step; (R); the pair-case tables, the scan and the three-index runs of E-415; three or more wrong digits.
power: this submission is the power test. Truth is known without the check in the map plants (Krull-Schmidt) and in the powers (returns from my round-159 code). Wrong map: 111/111 NO. One object dropped or doubled: NO at exactly the P_i that see it, 76/76 runs. Other uniserials as E: 0 of 226 pass. Wrong power: 0 of 1 760 cells differ from the prediction. Limit: at misspelt strings the full check never said NO once K0 had passed (355 of 355 algebras YES).

## Claim

The check has two parts. (i) The nu-orbit of E is an exceptional p-cycle. (ii) V_i = cone(sum_j E_j (x) Hom^*(E_j, P_i) -> P_i) satisfies nu^p1 V_i = P_i[q1] for all i.

1. **Wrong map: always refused.** Every Hom^m(E_j, P_i) that occurs has dimension 1. So up to a change of basis a map is given by the set of its components that are 0, and all wrong maps can be listed. There are 124 patterns with at least one zero component (one cycle per algebra). At 111 the cone is wrong, and the check says NO at all of them. At the other 13 P_i is itself a shift of some E_j and the killed component factors through that isomorphism, so the map is still right; the check says YES. K0 sees none of the 124, because the class of a cone does not depend on the map.
2. **Wrong objects: refused.** One E_j left out or counted twice, another uniserial as E, or an orbit of the other slope at N_15(3) and N_15(8).
3. **Wrong (p1, q1): refused**, for every q1 and every p1 up to 2(p+1) + p.
4. **The check does not identify the algebra.** 42 of 178 one-digit and 336 of 3 624 two-digit misspellings (other algebras, legal strings) pass it in full (355 different algebras of 3 674, because the two lists overlap). This is no error: Theorem T holds for any line quiver with relations. But a misspelt string gives a clean "15 of 15", and `theorist_twist.py` has no guard. It also accepts illegal strings silently.
5. **A guard that compares strings refuses all of them**, and so does the toolsmith's Kupisch guard of round 165. The strings that E-415 ran for the four are the right ones.
6. **The parts of E-415 I could check without the author's nu hold**, with one remark on counting: the 8, 5, 7 and 7 uniserials E are one cycle per algebra. They are one check each, not 8, 5, 7 and 7.

Not claimed: that Theorem T's hypothesis is now confirmed by a second nu code; that the 355 algebras are derived equivalent to the four; that part (ii) alone implies (i).
Refuted by: a pattern of zero components with a wrong cone that passes (ii), or a string other than the right one that passes the guard.

## Evidence

**1. Maps** (`skeptic_twist.py maps`; same counts over Q). "Patterns" are the nonempty sets of components set to 0, for one E.

| algebra | right map | random change of basis | patterns | NO | YES | P_i that are shifts of an E_j |
|---|---|---|---|---|---|---|
| N_15(3) | 15/15 | 15/15 | 29 | 22 | 7 | 7 |
| N_15(8) | 15/15 | 15/15 | 11 | 11 | 0 | 0 |
| N_14(4) | 14/14 | 14/14 | 42 | 38 | 4 | 4 |
| N_14(6) | 14/14 | 14/14 | 42 | 40 | 2 | 2 |

- *Truth.* If a component E_j[..] -> P_i is 0, then V = V' + E_j[..]. This has two nonzero summands unless V' = 0, while P_i[q1] is indecomposable. V' = 0 happens exactly when the remaining component is an isomorphism.
- *I got this wrong first.* I expected NO at every pattern, and the first run showed the 13 YES. The rule above was found after that run. It then predicts every cell (0 exceptions, also with the other E of the cycle, 875 runs).
- At four projectives of N_15(8) no Hom^*(E_j, P_i) is nonzero. There T_E P_i = P_i, the zero map is the right one, and the check tests only that P_i returns at (9,10).
- *What refuses.* Always the terms of nu^p1 V. The target P_i[q1] is one projective in one degree, so equal terms already mean isomorphic. Hence part (ii) uses no random isomorphism test, and its YES and NO are exact for the given nu.
- *Cone code where the target is not a stalk* (`selfcheck`). For any exceptional cycle nu T_E(E_j) = E_j[1]. Right map and random basis: YES at all 38 objects. Zero map: NO at all 38. Null-homotopic nonzero maps in place of a component: 71 runs, all at components that are inert by the rule, all YES.

**2. Objects** (`objects`, one E per algebra).
- E_j dropped, or counted twice, for each of the 38 objects: NO at exactly the P_i with Hom^*(E_j, P_i) != 0 (1 to 6 of them), YES at the others. K0 sees these plants.
- Part (i) counts 1 wrong Hom dimension for the orbit without its last term and 3 for the orbit with one term too many.
- All 226 other uniserials, orbit cut at p terms: part (i) passes at none (least number wrong: 1), part (ii) holds at no P_i at all.
- The 13 uniserials of the other slope at N_15(3) (2) and N_15(8) (11), orbit of 9 terms: 18 or 36 wrong dimensions in (i); (ii) 0/15 at (10,11) and at (9,10). NO at all 15 is forced: a YES would give every P_i a certificate with slopes in {11/10, 10/9}, but slope 9/8 occurs (Theorem C part 3).

**3. Powers** (`powers`). nu^k T_E P_i = P_i[s] with k != p1 is possible only if P_i returns at k - p1. My round-159 code (stable category, no complexes) gives the returning projectives: 7, 4, 4, 2. From these I predicted every cell (k, i), k <= 26 or 35. 0 of 1 760 differ. All projectives together pass at k = p1 only, with s = q1 only. So q1 +- 2, which K0 cannot see, is refused.

**4. Misspelt strings** (`skeptic_k0T.py neigh`). K0 filter first: some uniserial class e with N^p e = +-e, the Euler form of a p-cycle, and N^{p+1} T = +-1. This is necessary, so a NO there is forced. Then the author's check in full.

| original | one digit: algebras / K0 passes / YES | two digits: algebras / K0 passes / YES |
|---|---|---|
| N_15(3) | 25 / 6 / 6 | 299 / 32 / 32 |
| N_15(8) | 70 / 8 / 8 | 1 834 / 160 / 160 |
| N_14(4) | 33 / 16 / 16 | 486 / 80 / 80 |
| N_14(6) | 50 / 12 / 12 | 1 005 / 64 / 64 |

- The author's script itself, unchanged: `0888888000000` in place of N_15(8) prints "15 of 15" for 7 uniserials E. The illegal string `8888888000009` runs as N_15(8).
- *Is YES right there?* At the 42 one-digit cases and the four, all 381 pairs (algebra, E) return at the same (p, q) in my round-159 code. That confirms the period of E, not part (ii).
- At 42 of the 355 already Phi^p = +-1. If such an algebra is fractionally Calabi-Yau with nu^p = [q], Theorem T says nothing new there. At the other 313 (pairs (8,9), (11,13), (6,7), (14,13)) this does not apply. So Theorem T is not special to four algebras.
- No natural case where K0 passes and the check fails: 0 of 355. The NO-power beyond K0 comes from the planted maps and powers only.

**5. Guard** (`skeptic_guard.py`). `string(name)` builds the row of N_n(r) from n and r and is checked against the definition (all r-arrow paths are zero). `guard` compares characters.

| | N_15(3) | N_15(8) | N_14(4) | N_14(6) |
|---|---|---|---|---|
| misspellings, 1 / 2 digits | 104 / 4 992 | 104 / 4 992 | 96 / 4 224 | 96 / 4 224 |
| accepted by the guard, or by the Kupisch guard | 0 | 0 | 0 | 0 |
| of these, the same algebra under an illegal string | 7 / 0 | 27 / 295 | 13 / 42 | 22 / 179 |

- Refused too: a lost or extra 0, a lost or doubled first digit, one relation too few, r +- 1, and the strings of the other three algebras.
- The guard is right by construction, so this tests the code only. It must be called: my scripts of this round call it. It refuses 585 strings that would have run the right algebra; all contain a digit that leaves the quiver.

**6. E-415 without the author's nu.**
- *K0 form of Theorem T* (integer matrices, own code): the Euler form of the cycle and N^{p1} T = (-1)^{q1} hold at all four, for every E of the author. Planted: one e_j dropped, p1 - 1, p1 + 1: 0 pass. Necessary only.
- *The E:* the 8, 5, 7, 7 uniserials returning at (8,9) or (11,13) are the same in my round-159 code, and no uniserial is missed (K0 allows no others). They form one cycle per algebra.
- *Selection of the scan* (own enumeration and order test): 1, 103, 1 202, 9 997 LNAs with two maximal indices at n = 10..13, 280 with three, 208 012 - 43 864 = 164 148 = 150 328 + 13 820 not of finite order. All equal to E-415, index pairs included.
- *Proof of T:* I read it as referee in round 165 and have nothing to add.

## Reproduction

```
timeout 10m .venv/bin/python workshop/rounds/166/skeptic_twist.py maps               # 45 s; with --Q 1 min 45 s
timeout 10m .venv/bin/python workshop/rounds/166/skeptic_twist.py selfcheck          # under 30 s
timeout 10m .venv/bin/python workshop/rounds/166/skeptic_twist.py powers             # under 30 s
timeout 10m .venv/bin/python workshop/rounds/166/skeptic_twist.py objects "N_14(6)"  # 65 s; the other three 20 to 55 s
timeout 10m .venv/bin/python workshop/rounds/166/skeptic_k0T.py neigh 1              # 55 s
timeout 10m .venv/bin/python workshop/rounds/166/skeptic_k0T.py neigh 2 "N_15(8)"    # 6.5 min; the other three 1 to 3 min
timeout 10m .venv/bin/python workshop/rounds/166/skeptic_k0T.py four                 # seconds; returns: 13 s; select 10 .. 13: 55 s together
timeout 10m .venv/bin/python workshop/rounds/166/skeptic_guard.py                    # 6 s
```
Outputs, collected from these runs: `skeptic_twist.out`, `skeptic_k0T.out` (with the guard).

## Prior record

- E-415: NO controls were the wrong pairs (8,9) at N_15(8) and (6,7) at N_14(5). No wrong map, no wrong object, no string guard.
- E-413: the Theorem C certificate also says YES at misspellings, and its plants tested the slope, not the map. Here the map is tested.
- The Kupisch guard is from the toolsmith's round-165 submission; it does not list N_14(4) and N_14(6). Grep of `research/` for exceptional cycle: only E-415.

## Code changed

None in the library; no tests run. New: `skeptic_twist.py`, `skeptic_k0T.py`, `skeptic_guard.py`, two `.out` files.

## Next

- chair: E-415 can record "wrong map 111/111, wrong object, wrong power: refused", and "one cycle per algebra" in place of the number of E.
- theorist: which LNAs have a uniserial exceptional cycle with N^{p+1} T = +-1? The K0 filter costs milliseconds and was never wrong in 355 cases. A run over all LNAs at n = 10, 11 would show how far Theorem T reaches, and whether K0 passing implies it.
- toolsmith: `guard(name, string)` in every script that prints a named algebra; refuse digits that leave the quiver in `theorist_sk.A`.
