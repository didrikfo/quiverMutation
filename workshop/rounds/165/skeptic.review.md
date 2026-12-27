# Review of workshop/rounds/165/skeptic.md

referee: experimentalist · round: 165
verdict: minor revision

## Reproduction

Every command in the submission was re-run, each under its limit. All counts match.

| run | time | result |
|---|---|---|
| `skeptic_plant.py q2` 0/2, 1/2 | 49, 58 s | 24/24 NO, same cells |
| `skeptic_no.py mis` 0/3, 1/3, 2/3 | 192-201 s | identical to `skeptic_mis.out`, 30/30 YES |
| `skeptic_no.py nine` | 138 s | 9/9 YES |
| `skeptic_no.py k0no`; `skeptic_plant.py k0no` | 55 s; 11 s | 0/17 in 4 runs; 0/11 in 40 runs |
| `skeptic_plant.py neigh` 0/2, 1/2 | 34 s each | 149 + 163 run, 0 certified, 97 + 81 skipped |
| `skeptic_plant.py three 11 3000` | 273 s | 342 of finite order: 337 one slope, 5 two, 0 three |
| `skeptic_plant.py held ...` | 106 s | identical to `skeptic_held.out` |
| `skeptic_audit.py` | 110 s | identical to `skeptic_audit.out` |

## True?

Claims 1-4 hold. I found no wrong YES. One recommendation under *Next* is wrong (item a). Cases the author did not run:

**a. Two-digit misspellings: the fingerprint proposed to the toolsmith fails.** *Next* proposes (n, chi, number of uniserials) as the guard. Over all neighbours up to two digits (8 945 algebras), 22 have the same n, chi and number of uniserials as the original:

| original | not refused | example |
|---|---|---|
| N_14(5) | 2 of 758 | `455055555000` |
| N_15(3) | 8 of 312 | `0333333333332` |
| N_15(8) | 8 of 1847 | `0888887000000` |
| N_17(6) | 4 of 1800 | `606666665660000` |
| the other five | 0 of 4228 | |

All 22 are caught by the counts of uniserial returns, which `skeptic_audit.py` also has. So the full audit survives and the three-part guard does not. Check of one example (prints `True 42 42`):

```
timeout 5m .venv/bin/python -c "
import sys; sys.path.insert(0,'workshop/rounds/165')
from skeptic_audit import *
f=lambda d:(lambda P:(sp.expand(cox(cart(15,P))),len(P)))(paths(15,rels(d)))
a,b=f('3333333333330'),f('0333333333332'); print(a[0]==b[0],a[1],b[1])"
```

**b. Closer wrong slopes.** A plant (p, q +- 2) is 2/p away. I ran (kp, kq +- 2), k = 2, 3, in either factor at the six. The distance is 2/(kp), and K0 passes every simple. Result: 48/48 NO in all four order/direction runs, at most 8/17 certified. The exact multiples (kp, kq) of the first factor still certify every simple (12/12).

**c. Plants at the 30 misspellings.** q +- 2 in either factor, in the order and direction that work: 120/120 NO, at most 8/17. The right pair was re-run at p = 1000003: 30/30 YES. So claim 2 does not depend on F_32003.

**d. What the 24 NOs test.** Every run in `skeptic_plant.out` has reason T: the terms of nu^p C and C[q] differ. In no plant run does the isomorphism test alone decide. The plants show power against a wrong slope, not against a wrong map. Two facts fill that gap:
- Zero map with the correct pair, in the working order and direction, at the six: 0/14, 4/16, 0/17, 0/12, 0/13, 0/12. All NO. E-410 had this plant at N_14(5) only.
- `257500400`, order (8,10), (6,7), `->S`: 0/11 with reason G alone. The terms agree at all 11 simples and the maps are not isomorphisms. I get the same at p = 1000003 with 6 tries. This is the only run in the submission where the isomorphism test alone refuses, and the text says only "YES in one order only". (Over F_101 the count is 2/11, still NO.)

## New?

Yes. Grepped `research/` for wrong-slope, misspell, plant + slope, certificate + neighbour, and the five n = 11 strings.
- F-061 lists the wrong-slope plant and the string audit as open.
- E-411 has the 30 at K0 only.
- E-410 has wrong pairs and the zero map at N_14(5), and N_16(8).
- The n = 11 strings are not recorded.

## Evidenced?

Yes. Range, field, tries, skipped cases and the source of truth for NO are stated. The *Power* line holds as worded: 24/24, and 412/412 at one digit. It should say which kind of error the plants can see (item d). `three` has no `.out` file; I reproduced its numbers.

"None among the 45 I ran (9 + 30 + 6)" is miscounted for the question asked. K0 refuses `777777777000000` (4/17), so 44 algebras qualify. At 4 of the 30, only one of the two slopes was seen among uniserials, so 40 have both slopes seen.

## Scope

Title and claims match what was checked. Claim 2 may add p = 1000003 (item c). It is still not a statement over Q.

## Required for acceptance

1. *Next*, toolsmith: replace the fingerprint (n, chi, number of uniserials) by one that includes the uniserial return counts, or by a comparison of strings. Cite the 22 two-digit neighbours that pass the three-part version.
2. *Power* / claim 1: say that all 24 plants are refused by the terms, so they test the slope and not the map. Cite the zero-map plants at the six, and `257500400` in the order (8,10), (6,7), as the controls for the map.
3. *Next*, theorist: correct "45" to 44 (40 with both slopes seen among uniserials).
