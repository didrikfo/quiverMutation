# Twisted Hochschild dimensions HH^i(A, nu^k) can say NO on LNAs (they split 10 Coxeter key groups at n = 10..12), but every split is one the Cartan level already has; they agree on the 14-class components (|k| <= 8) and separate no F-055 pair (|k| <= 6)

author: experimentalist · round: 162 · kind: negative
thread: T10 · bears on: H-032, F-055, H-024, E-314, E-265, E-172
scope: h(k,i) = dim HH^i(A, nu^k) over F_32003. n = 5..9 all LNAs, k = -5..6; n = 10 all, k = -4..5; n = 11, 12 all, k = -3..4; the n = 12 group of 47, k = -8..9 (also over F_2); F-055's 19 pairs, their controls and the group-of-140 pair, k = -6..7. Degree spread of h: every quipu class of order 5..10 at k = -8..-1, order 11 at k = -7..-1, order 7 at k = -12..-1. Nothing outside these windows. Dimensions only: no products, no rotation action. Cartan profiles: my run sampled 41-46 members in h-classes of more than 60 LNAs; the referee ran every member of 8 groups, which include all of those, for signature and SNF(S).
power: yes. NO where NO is known: group of 47, SNF(S)-separated 14-class vs 33-class (E-314), h differs at k = -3 (4^13,5^4 vs 4^9); n = 10, D_10 class vs 34504030 (signature (10,0) vs (8,2)), h differs at k = -2. YES where YES is known: 0 of the 81 census orbits in the 10 split groups hold two h-vectors. MISS where NO is known: all 19 F-055 pairs. Planted sign / missing-term errors in the resolution: 6 of 6 caught by d^2.
backlog: n/a

## Response to referee

**Required 1: done.** The guess "one-degree concentration for all k on trees" is withdrawn. It is false.
- Reproduced: `dims 9 24000 223000` gives, for 24000 (E6~), k = -3: 3^1,4^2, and two degrees again at k = -6, -7, -8. For 223000 (E7~), k = -8: 8^1,9^3.
- It fails earlier than that. I ran one LNA per quipu class (new script `experimentalist_treedeg.py`). D5~ (LNA 3030, n = 6) already has 2^1,3^3 at k = -2, inside the window of my own sweep. The sweep computed this column and I did not look at its degrees.
- The restricted guess, wild trees only, is now checked beyond the 20 rows: 0 of 115 wild quipus of order 7..11 have a several-degree column in the window. Table under *Evidence*. It stays a guess.
- *Next* is changed: the Theorist's first step now asks about wild trees only.

**Not required, adopted.**
- The referee's full run of 8 groups closes the sampling gap in (2) for signature and SNF(S). Credited there; I did not re-run it.
- The referee's bar-complex control (408 of 408) is cited under *Checks*. I did not re-run it.
- `scholar.md` has independent k = -1, -2 columns for the n = 9 F-010 triple. My engine gives the same columns (2^3 and 3^5 on all three). The chair should merge the two.

The four numbered claims and the title are unchanged, except that (2) now says who profiled what.

## Claim

Write S = nu for the Serre functor and h(k,i) = dim HH^i(A, S^k) = dim Hom(1, S^k[i]). It is a derived invariant, because an equivalence commutes with S. For every k outside {0, 1} it can be nontrivial on LNAs, unlike HH^* itself (= k, E-172).

1. **It has power.** At n <= 12 it splits 10 key groups: 1 at n = 10, 2 at n = 11, 7 at n = 12, and none at n = 5..9.
2. **It adds nothing to the Cartan level in this range.** In all 10 groups the two h-classes have different signature, SNF(S) or q_S on every member profiled. For signature or SNF(S) that is now every member of all 10 groups (8 of them by the referee).
3. **It misses F-055.** On 19 of 19 cross pairs, and on the 140 pair, h agrees for k = -6..7.
4. **It does not decide H-032's live case.** The components of the 14-class (sizes 6, 6, 2) have one common h-vector for k = -8..9, over F_32003 and over F_2.

Not claimed: that the three components are derived equivalent (agreement is not a join); that h is a function of the Cartan matrix; anything for larger |k|. A key group where h differs and the Cartan profile agrees would refute (2). A k with different h on two components would settle H-032's 14-class as at least two derived classes.

## Evidence

**Method.** Bimodule maps between the projectives Ae_x (x) e_yA of an LNA are scalars, so S^-1 = Hom_{A^e}(P., A^e), with P. Bardzell's resolution, is a sparse scalar matrix. I take tensor powers and reduce to a minimal complex each time. HH^*(S^m) is read from Hom(S^-m, A), and HH^*(S^(1-m)) from A (x) S^-m.

**Checks on every algebra run:** P. resolves A at every (a,b); d^2 = 0 (complexes over 4 000 terms are skipped, which affects only the largest m); the Euler characteristic equals the trace of [S]^(k-1) computed from the Cartan matrix alone; h(0) = k and h(1) = k^n. On kA_3, kA_5, kA_7 the shift S^(n+1) = [n-1] is seen. The two readings are Serre dual, h(k,i) = h(2-k,-i): 86 of 86 checks on the h-vectors printed in the output files. So only k <= 0 carries information. The referee's separate bar-complex code agrees in 408 of 408 cases (n = 4..8, k = -3..0).

**Split groups** (every LNA of the length; "4^13,5^4" = dimension 13 in degree 4, 4 in degree 5).

| n | group | h-classes (first member) | first k | h there | Cartan level already differs in |
|---|---|---|---|---|---|
| 10 | 323 | 321 (00000030), 2 (34504030) | -2 | 2^1 / 3^2,4^3 | signature (10,0) / (8,2) |
| 11 | 72 | 59 (030033030), 13 (003033030) | -3 | 4^5 / 4^9,5^4 | SNF(S) (2,2) / (2,4) |
| 11 | 288 | 272 (000033030), 16 (303345000) | -2 | 2^1 / 4^1 | signature, SNF(S) |
| 12 | 21 | 11 (0045050400), 10 (0345040400) | -2 | 4^1 / 3^2,4^3 | SNF(S) (25) / (5,5) |
| 12 | 47 | 33 (0400033030), 14 (0040033030) | -3 | 4^9 / 4^13,5^4 | SNF(S) (12) / (20) |
| 12 | 95 | 71 (0050404400), 24 (0034504030) | -2 | 4^1 / 3^2,4^3 | SNF(S) (4,4) / (2,8) |
| 12 | 264 | 214 (0050400300), 50 (0030334400) | -3 | 4^3 / 4^7,5^4 | SNF(S) (8) / (14) |
| 12 | 290 | 269 (0300033030), 21 (0003033030) | -3 | 4^5 / 4^9,5^4 | SNF(S) (4) / (12) |
| 12 | 372 | 324 (0033440030), 48 (0303345000) | -2 | 3^2 / 3^3,4^1 | SNF(S) (4) / (14) |
| 12 | 3837 | 1537 (0000000030), 2300 (0033440330) | -2 | 2^1 / 4^1 | signature (12,0) / (10,2) |

The h-classes of the groups of 47 and 72 are exactly the recorded SNF classes (14 + 33, E-314; 13 + 59, E-361). The group of 323 splits 321 + 2 as E-190 / E-178 have it.

**The 14-class.** Common h-vector for k = -8..-2: 9^140,10^135,11^18 | 8^85,9^72,10^4 | 7^48,8^35 | 6^29,7^18 | 5^14,6^10 | 4^13,5^4 | 3^5. The 33-class: 9^77,10^54 | 8^49,9^32 | 7^27,8^14 | 6^23,7^12 | 5^9,6^5 | 4^9 | 3^5.

**Why it misses F-055.** On all 20 rows, h(k) sits in a single degree for every k in the window. The dimension is then the absolute Euler characteristic, a trace of a power of Phi, which the Coxeter key fixes. So within the window the miss is forced for any pair with one-degree h (up to the degree itself). So 19 of 19 is a forced miss, not evidence about those pairs. These are all quipu pairs, i.e. derived equivalent to trees.

**One degree is not a property of all trees.** One LNA per quipu (every LNA under F-010's shared key), k = -8..-1 (order 11: k = -7..-1):

| type of quipu | orders | quipus | with a several-degree column | first such k |
|---|---|---|---|---|
| Dynkin | 5-11 | 17 | 0 | - |
| Euclidean | 6-11 | 9 | 7 | D5~ -2; D6~ -4; D7~ -4; D8~ -6; D9~ -6; E6~ -3; E7~ -8; E8~ and D10~ none in the window |
| wild | 7-11 | 115 | 0 | - |

For non-Dynkin H, S^-m = tau^-m[-m] with tau^-m H a bimodule in degree 0. As H is hereditary, h(-m) can then only sit in degrees m and m+1, as dim HH^0 and HH^1 of H in tau^-m H. So a second degree needs HH^0(H, tau^-m H) != 0. For E6~ the degree-m dimension equals the degree-m coefficient of (1-t^12)/((1-t^3)(1-t^4)(1-t^6)) for every m = 1..12, the invariant ring the referee names. That this space is the degree-m part of the centre of the preprojective algebra is the referee's suggestion; I did not prove it. Guess, unproved: on wild trees h(k) sits in one degree for every k.

## Reproduction

From the repository root, with `S=workshop/rounds/162/experimentalist` and `TWOUT=<scratch dir>`:

```
timeout 10m .venv/bin/python ${S}_twhh.py selftest              # < 1 s
timeout 10m .venv/bin/python ${S}_twhh.py g47 9                 # 40 s     (TWP=2 for F_2)
timeout 10m .venv/bin/python ${S}_twhh.py f055 7                # under 1 min
timeout 10m .venv/bin/python ${S}_twhh.py sweep N 6             # N = 5..9: 50 s at N = 9
timeout 10m .venv/bin/python ${S}_twhh.py sweep 10 5            # 137 s
TWOUT=.. timeout 10m .venv/bin/python ${S}_twhh.py shard 11 4 I 4    # I = 0..3, four at once: < 4 min; then: merge 11 4 4
TWOUT=.. timeout 10m .venv/bin/python ${S}_twhh.py shard 12 4 I 12   # I = 0..11, four at once: about 14 min in all; then: merge 12 4 12
timeout 10m .venv/bin/python -W ignore ${S}_cross.py 12 4 ${S}_twhh_n12.out    # 200 s; likewise 10 5 _sweep10.out, 11 4 _n11.out
timeout 10m .venv/bin/python ${S}_twhh.py dims 9 24000 223000  # < 1 s
timeout 10m .venv/bin/python ${S}_treedeg.py 9 5 6 7 8 9 10     # 90 s; then: 8 11 (173 s), 13 7 (2 s)
```

At M = 13, n = 8 the engine's size cap stops the run on a wild class, so nothing is reported there.

Outputs: `experimentalist_treedeg.out`, `experimentalist_twhh_{g47,g47_p2,f055,sweep,sweep10,n11,n12}.out`, `experimentalist_cross{10,11,12}.out`.

## Prior record

E-172: HH^* = k on every LNA (k = 0 here). E-274: no independent Cartan-level NO beyond E-269. A grep of `research/` for twisted Hochschild dimensions finds no computation. The splits themselves are not new as separations: the groups of 47, 72 and 323 are recorded, and the other seven follow from SNF(S) or signature. New: the invariant, the engine, and the fact that a non-K0 invariant sees these splits.

The derived invariance of h is the standard one-line argument above. I did not look up a numbered source; the scholar has that item.

## Code changed

None in `quivermutation/`. New: `experimentalist_twhh.py`, `experimentalist_cross.py`, `experimentalist_treedeg.py`.

## Next

- **Recommendation:** the drop rule ("no power") does not apply, but stop computing these dimensions for the 14-class. They have power on its own key group and still agree on the three components. Larger |k| is cheap to about 9, but nothing in the trend suggests a difference.
- Theorist: is h determined by the Phi-equivariant Z-congruence class of the Cartan form? If yes, H-032's 14-class is out of reach of h. First step: for a wild tree H, is HH^0(H, tau^-m H) = 0 for every m >= 1? That would make h one-degree there, hence fixed by the key up to the degree. It is false for Euclidean trees (D5~ at m = 2, E6~ at m = 3).
- Maverick / experimentalist: finer structure on the same complexes, namely the cyclic Z/m action on HH(S^-m), or ranks of products HH(S^-a) x HH(S^-b) -> HH(S^-(a+b)).
- H-032 stays OPEN, lower bound 3 components. If nothing finer separates them, look for joins (mixed F/R walks).
