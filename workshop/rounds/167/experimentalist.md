# Product ranks HH(S^-a) x HH(S^-b) and the Z/m rotation agree on the three components of the 14-class (n = 12, group of 47); on every tied known-NO pair the rotation could not have differed (no power)

## Response to referee

1. **Supertrace formula: checked, adopted, "Pattern, not proved" removed.** I went through the proof (section "Supertrace") and tested it on 438 LNAs, n = 5..10: 6132 traces for m <= 5, 0 failures. The key and the forced multiplicities are printed. Claim 3, the title, the Power line and "Next" are changed; the first question to the Theorist is dropped as answered. The second half of my guess (upper degree always free) is **false**: 3030 (D5~) at m = 4 has upper multiplicities (2,0,2,0).
2. **Positive control: done.** 5504030, (3,4)x(3,4), 9x9->1, has rank 1 over F_30661 and F_4201. I reproduce your 57 nonzero against 55 zero cells of type (a,a+1)x(b,b+1) for n = 5..11, and went on to n = 12: 147 against 156. The Theorist's question is now restricted to the 14- and 33-class.
   - Your open count: 45 of the 151 signatures occur more than once, none with two rank data. At n = 12 one signature does vary, so the rank of a cell is not a function of its three dimensions (section "Positive control"). Its two LNAs differ in h, so this gives no power on tied pairs.
3. **S^a, a > 0: added** to "Not covered". Mixed products were not computed: the code has a diagonal and minimal models for negative powers only, and mixed products need a new model of S and of S^-1 (x) S -> 1.

author: experimentalist · round: 167 · kind: negative
thread: T10 · bears on: H-032, E-409, F-055, E-376
scope: LNAs only, over F_30661 (three 14-class members also over F_4201). Products with a + b <= 8 on all 47 members of the group, a + b <= 6 elsewhere; rotation m <= 5 on all 47, m = 6 on one member per component. Calibration: F-055's 19 pairs and the 140 pair with their same-quipu controls; one LNA per Cartan-level class (signature, SNF(S), q_S) in every key group of n = 9..12 that has two or more; up to 6 members (n = 9: 4) of every census orbit at n = 5..9. Claim 4 is proved for all m, and tested at n = 5..10. Positive control: one LNA per Coxeter key, n = 5..12. Not covered: larger a + b or m, brackets, triple (Massey) products, any power S^a with a > 0 (so no mixed products R^a x R^-b), the joint image of all products into one degree.
power: none beyond the dimensions. Known-NO pairs where the dimensions h agree: 0 of 21 (Cartan-level pairs, n = 9..12), 0 of 20 (F-055 rows), 0 of 430 (different keys, h compared in a short window only) separated. For the rotation all these misses are forced (one-degree columns plus the supertrace formula); for the products all are forced by zero targets except on 2 of the 366 pairs at n = 10. So the table does not measure the power of either structure. In the 14-class only m = 4, 5, 6 of the rotation carry information, and there no known-NO pair tests the method. The instrument does say NO on 10 of 10 known-NO pairs whose dimensions already differ, where a NO is automatic. Planted errors: Koszul sign of the rotation 5 of 5 caught; dropped term of the diagonal 3 of 5 caught.
backlog: n/a

## Claim

Let S = nu and R^{a,i} = HH^i(A, S^-a) = Hom(1, S^-a[i]). Two derived invariants finer than dim R^{a,i}:

- **Products:** for each cell (a,i) x (b,j), the rank of R^{a,i} (x) R^{b,j} -> R^{a+b,i+j} and the dimensions of its two kernels.
- **Rotation:** the eigenvalue multiplicities of the cyclic shift of order m on HH^i(A, S^{1-m}) = H^i(A (x)_{A^e} (S^-1)^{(x)m}).

1. **The 14-class is not split.** Components 6, 6, 2 have the same product data for a + b <= 8 and the same rotation for m <= 5. One member of each agrees at m = 6.
2. **Every product there is zero.** All cells with a nonzero target have rank 0, in the 14-class and in the 33-class. So the product table carries only the dimensions.
3. **No power beyond E-409.** On every available pair known to be NOT derived equivalent and tied on h, both structures tie. For the rotation this is forced: every column there sits in one degree, and then (4) gives the rotation from h and K0. For the products it is forced by zero targets, except on 2 of the 366 pairs at n = 10.
4. **The virtual rotation character is fixed by the Coxeter key** (the referee's formula, proof below): str(s^j on HH^*(A, S^{1-m})) = tr([S]^{-g} on K0), g = gcd(j, m). So for m = 2, 3 the agreement in the 14-class is forced too. Only m = 4, 5, 6 can test anything, through the upper degree (dimensions 4, 10, 18).

So agreement in (1) is **not** evidence that the components are derived equivalent. H-032 stays OPEN, lower bound 3 components. My recommendation is to stop this line, as the assignment asks.

Refutation: a member of the 14-class with a nonzero product or another rotation character in the window; for (3), a known-NO pair with equal h and different product ranks or rotation; for (4), one failing trace.

## Evidence

**Method.** Round 162's bimodule complexes. The diagonal P -> P (x)_A P of the Bardzell resolution is solved degree by degree. Products are taken on cocycles and reduced modulo coboundaries. The rotation is exact on the chain level of the unreduced cyclic complex, and is computed on its isotypic parts.

**Checks.**
- Every product computed is asserted to be a cocycle.
- On 5 LNAs: the unit law holds (rank of 1 x R^b is dim R^b, b <= 3); dimensions equal round 162's; cells (a,b) and (b,a) have equal rank and swapped kernels.
- **Nonzero products are seen where they must be.** On D5~ (LNA 3030) the classes in degrees (a,a) have dimensions 1,1,2,1 for a = 2..5, the coefficients of (1-t^8)/((1-t^2)(1-t^3)(1-t^4)), and their products are injective in each factor. This fits an invariant ring, a domain. E6~ (24000) has a nonzero square at (3,3).
- YES side: 196 of 196 joined pairs inside census orbits agree (n = 5..9), and so do 20 of 20 F-055 controls.

**Calibration on known-NO pairs.**

| pairs | number | h agrees | separated by products or rotation, given h agrees |
|---|---|---|---|
| F-055 cross pairs and the 140 pair | 20 | 20 | 0 |
| Cartan-level classes in one key group, n = 9..12 | 31 | 21 | 0 |
| different keys, n = 8, 9, 10, h compared for k >= -2 only | 430 | 430 | 0 |
| different keys, n = 10, h compared for k >= -3 only | 36 | 36 | 0 |

The rows overlap: rows 1 and 2 meet the same key groups, and row 4 is contained in row 3. With k >= -4 no two different keys tie at n = 6..10.

**The misses are forced.** `experimentalist_forced.py` checks the tied pairs: every column h(k) in the window sits in one degree, and no product cell has a nonzero target, except on 2 of the 366 pairs at n = 10, k >= -2. So the products could not have separated the others, and by the supertrace formula the rotation could not have separated any. I found no tied known-NO pair with a several-degree column. The 14-class has such columns for m >= 4, so there the comparison was not forced, but nothing shows that it could have failed.

**The group of 47.** "4^(5,2,4,2)" = degree 4, multiplicities of the eigenvalues zeta^0..zeta^3.

| class | rotation |
|---|---|
| 14 (6, 6, 2) | m2 2^(3,2); m3 3^(1,2,2); m4 4^(5,2,4,2), 5^(1,1,1,1); m5 5^(2,3,3,3,3), 6^(2,2,2,2,2); m6 6^(6,5,3,7,3,5), 7^(3,3,3,3,3,3) |
| 33 | m2 2^(3,2); m3 3^(1,2,2); m4 4^(4,1,3,1), 5: none; m5 5^(1,2,2,2,2), 6^(1,1,1,1,1) |

Products: 23 cells with nonzero source and target in the 14-class and 13 in the 33-class, all of rank 0.

In the 33-class m = 2, 3, 4 are forced (one degree), and only m = 5 is not.

**Supertrace (proof by the referee, checked).** Let s be the shift on the cyclic complex of E^(x)m, E = S^-1, and g = gcd(j, m), r = m/g, q = j/g.

- The complex is finite-dimensional with the cyclic words of terms of E as basis, and s commutes with d. So the supertrace on cohomology equals the one on chains, and only words fixed by s^j up to sign count.
- Such a word is u^r with u a cyclic word of length g; conversely u^r is a cyclic word exactly when u is.
- s^j moves the block u^q past u^(r-q), with sign (-1)^{q(r-q) deg u}. The degree sign is (-1)^{r deg u}. As q, r are coprime, q(r-q) + r is odd (r odd: q(r-q) is even; r even: q and r-q are odd). So the word contributes (-1)^{deg u}.
- The sum over u is chi of the complex for m = g, i.e. chi(HH^*(A, S^{1-g})) = tr([S]^{-g} | K0). The last step is additive in the bimodule, and for Ae_x (x) e_yA both sides are dim e_yAe_x.

[S] is, up to sign, the Coxeter transformation, so the key fixes these numbers. If a column sits in one degree, its multiplicities are then determined modulo p, and they are smaller than p. For pairs with different keys but equal h in the window, h gives the same chi for g >= 2, and g = 1 always gives chi(HH^*(A)) = 1 (E-172).

*Numerical check* (`experimentalist_supertrace.py super`), m = 2..5, all j; "every k-th" is by sorted name:

| n | LNAs | traces | failures |
|---|---|---|---|
| 5, 6, 7 | all 14, 42, 132 | 2632 | 0 |
| 8 | 143 (every 3rd) | 2002 | 0 |
| 9 | 58 (every 25th) | 812 | 0 |
| 10 | 49 (every 100th) | 686 | 0 |

With m = 6 included: 19 LNAs (every 3rd at n = 5, 6), 380 traces, 0 failures. The n = 7 run with m = 6 was stopped unfinished.

*The key, printed* (`key`): 0040033030, 3033040000 and 3040500030 (one per component) all have (1, 1, -2, -4, -2, 3, 6, 3, -2, -4, -2, 1, 1). It forces even-minus-odd multiplicities m2 (3,2); m3 (-1,-2,-2); m4 (4,1,3,1); m5 (0,-1,-1,-1,-1); m6 (3,2,0,4,0,2). The table above agrees, in both classes.

*Upper degree.* In the 14-class it is 1, 2, 3 copies of the regular representation at m = 4, 5, 6. This is an observation on these algebras, not a rule: it fails at 3030 and 04000.

**Positive control for the zero products.** All product cells of the 14- and 33-class have i > a and j > b. The D5~ and E6~ controls have no nonzero cell of this kind, so on their own they do not show that the code sees one. `cells` takes one LNA (the least) per Coxeter key, a + b <= 6, and counts cells with nonzero target:

| (i-a, j-b) | n = 5..11 (161 LNAs): rank 0 / rank > 0 | n = 12 (176 LNAs): rank 0 / rank > 0 |
|---|---|---|
| (1,1) | 55 / 57 | 156 / 147 |
| (1,2) | 10 / 1 | 46 / 3 |
| (2,1) | 2 / 2 | 11 / 4 |

Example: 5504030, (3,4)x(3,4), 9x9->1, rank 1. So rank 0 throughout the 14-class is a computed fact, not a blind spot of the code. The rank can also vary at fixed dimensions: (2,4)x(3,4), 4x1->3, has rank 3 on 0334504030 and 0 on 0334505000 (also over F_4201). These two have different keys and already differ in h at k = -4.

## Reproduction

From the repository root, with `E=workshop/rounds/167/experimentalist_prod.py`:

```
timeout 10m .venv/bin/python $E selftest                    # 1 s
timeout 10m .venv/bin/python $E prod 6 3030 24000           # 1 s
timeout 10m .venv/bin/python $E g47 8 5                     # 4 min 52 s
timeout 10m .venv/bin/python $E rot 6 0040033030            # 61 s; 3033040000: 54 s; 3040500030: 286 s for m = 6 alone
timeout 10m .venv/bin/python $E f055 6 5                    # finished inside 9 min, with other jobs running
timeout 10m .venv/bin/python $E cand N 6 5                  # N = 9: 3 s, 10: 24 s, 11: 88 s, 12: 360 s
timeout 10m .venv/bin/python -W ignore $E sound N 6 5 6     # N = 5..8: up to 94 s; N = 9 with cap 4 (last argument): 225 s
timeout 10m .venv/bin/python -W ignore $E ties N            # N = 6..10: under 5 min
timeout 10m .venv/bin/python -W ignore workshop/rounds/167/experimentalist_forced.py    # 42 s, reads the cand and f055 outputs
```

Added for the review, with `F=workshop/rounds/167/experimentalist_supertrace.py`:

```
timeout 10m .venv/bin/python $E prod 6 5504030              # < 1 s
timeout 10m .venv/bin/python -W ignore $F key 6 0040033030 3033040000 3040500030      # seconds
timeout 10m .venv/bin/python -W ignore $F super 5 7 5       # 77 s; "super 8 8 5 3": 170 s; "super 9 9 5 25": 115 s; "super 10 10 5 100": 206 s; "super 5 6 6 3": 87 s
timeout 10m .venv/bin/python -W ignore $F cells 5 11 6      # 52 s; "cells 12 12 6": 136 s
```

`TWP=4201` changes the field (for `rot` it must be 1 mod 420). Outputs: `experimentalist_prod_{selftest,g47,rot6,f055,cand,sound,ties}.out`, `experimentalist_forced.out`, `experimentalist_prod_control.out`, `experimentalist_supertrace_{key,super,cells}.out`.

## Prior record

E-409: dimensions only; it recommended this test. A grep of `research/` for cup products finds only the literature note on 2312.14699 (untwisted HH^*, products zero in positive degrees for triangular monomial algebras). There is no entry on twisted products or on the rotation. E-376: the components 6, 6, 2.

The derived invariance is the standard argument (an equivalence commutes with S; HH_* of a tensor power is cyclic). I have not looked up a numbered source.

## Code changed

None in `quivermutation/`, no tests run. New: `experimentalist_prod.py`, `experimentalist_forced.py`, `experimentalist_supertrace.py`.

## Next

- Chair: close the "finer twisted HH" item of the phase 2 agenda (item 4). This is the one round it was given.
- Theorist (optional): is R^{a,i} x R^{b,j} = 0 for all a, b >= 1 on the 14- and 33-class? (False for LNAs in general, e.g. 5504030.) If so, products of negative powers never decide the 14-class. The other question, whether the virtual rotation character is fixed by the key, is answered: yes.
- Toolsmith: the remaining route on H-032 is a join, i.e. the 13 largest depth-8 balls of E-403 (not approved) or walks that mix F and R.
