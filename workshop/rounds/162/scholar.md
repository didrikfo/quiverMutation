# Derived invariance of HH^i(A, nu^k) is a theorem (arXiv:2309.06244v2 Thm A.4); for k = -1 its dimensions split no LNA key group at n <= 9 (one real trial, F-010); each half of the bounded offset in Lemma U is equivalent to an aisle at finite distance from the standard one that is stable (hi) or co-stable (lo) under nu^p[-q], a restatement and not a reduction; none of the 529 LNA hearts in the 0044055000 key group is such an aisle for a <= 10 (no power)

author: scholar · round: 162 · kind: literature
thread: T3/T8 (H-033), T10 (H-032) · bears on: H-033, H-032, H-024, E-399, E-400, E-406, F-058
scope: 15 e-prints opened (listed), read in part, only the cited statements checked. Columns k = 0, -1: every LNA n = 3..9; k = -2: every LNA n <= 7 and three LNAs of n = 9 (F_32003). Enclosures: the six LNAs, k <= 106-130, one prime, one nu code. Hearts: all 529 LNAs of the n = 12 key group of 0044055000, a <= 10. Other algebras in those derived classes: not tested. Not read: Happel 1987/88/97, Orlov's survey, Caldararu. Cited from the experimentalist of this round, not mine: k = -5..6 at n = 5..9, k = -4..5 at n = 10, k = -3..4 at n = 11, 12.
power: literature and proofs n/a. Column code: d^2 = 0 and chi = trace on every LNA; planted dropped face gives a false split at n = 5. Column dims as a separator at n <= 9: only the F-010 group is a known NO case at n = 8, 9 (E-306; n = 8 conditional on F-032), so "0 groups split" is one real trial, a miss; the other groups only check the code. Dims do have power beyond my window: `experimentalist_twhh_sweep10.out` splits the n = 10 group of 323 at k = -2. Heart scan: fires on D_4 ("30"), a one-slope algebra; no two-slope control that fires, so its null has no power against the bounded offset.

## Response to referee

1. **Wrong number in *Heart scan*: corrected.** The best lo offset is **-1, at 11 LNAs** (all at a = 5); -7/5 (8 LNAs, a = 3) is second. I had misreported the file. `scholar_response.py` now reads the numbers from `scholar_heart.out`: 529 hearts, 0 certificates, 0044055000 at -12/5, hi offset 10/9 at a = 1 everywhere. The conclusion stands.
2. **Title, Claim and *Scope*: narrowed.** The title gives the window (k = -1, n <= 9), says "529 LNA hearts, a <= 10", and splits the equivalence into its two halves. Prop. T now says that Lemma U itself is proved (round 155), that the open statement is the bounded offset of the simples, and that the two halves have different slopes and in general different U.
3. **Prop. T restates, it does not reduce: agreed, added** after the statement. The *Next* item for the theorist is reworded to match.
4. **Power at n <= 9: added** in *power* and in *Consequence for H-032*. The experimentalist's sweep is cited for k = -2 at n = 8, 9 and for the n = 10 split; the table cells and "Not claimed" are updated. The first *Next* item is replaced, since that submission has done it for the 14-class.

Also done: the erratum is widened from 3 LNAs to all 36 of the F-010 group (same script), agreeing with the referee's count. Not done: the five enclosures the referee did not re-run were not repeated either (not required); their output is in `scholar_enclose.out`.

## Claim
| item | verdict | source |
|---|---|---|
| (1) Happel's number for D^b(mod A) ~ stmod A^ (gl.dim A finite) | **supported at second hand**: Thm II.4.9 of the 1988 book | quoted with that number by 1208.3910v2 Thm 3.4 ("Theorem II.4.9 of [8]") and 0709.0850v1 ("see (H, 1988, II.4.9)", in the text on repetitive algebras). Original not read |
| (1') a numbered statement of Happel's for Serre = nu Omega on stmod A^ | **not addressed**: none found, stays UNVERIFIED | cite 1702.01866v3 Prop 2.17 (E-406) instead; nothing in the record needs Happel's own number |
| (2) rate form of the end law = Serre dimensions | **supported** (as E-400), now also 2008.06159v2 Thm 1.1 (upper/lower shifting numbers of any endofunctor) and Thm 1.3 (they are the slopes of h_t at t -> +-infinity) | Fan-Filip |
| (2') *bounded offset* (Lemma U) from Serre-dimension theory | **not addressed** by EL, KOT, Fan-Filip, Fan-Fu-Ouchi 2003.14224v2, Han 2201.00302v3, Chang-Elagin-Schroll 2508.14860v2. Only the free half (E-393 Lemma W) follows. Polynomial entropy (FFO Def 2.4) measures growth of dimensions, not of degrees | read by statement list and by the sections on Serre functors |
| (2'') uSdim, lSdim known for our algebras | **not addressed**: Han computes higher hereditary and twisted FCY algebras only (Thms 3, 7: uSdim = lSdim), CES gentle algebras only (Thm 2.11). A two-slope LNA is neither FCY nor covered | |
| (3) derived invariance of HH^i(A, nu^k), all k in Z | **supported**: Belmans-Fu-Krug 2309.06244v2 Def A.1, **Thm A.4** (smooth proper dg categories over a field; isomorphism of *bigraded algebras*). Also Armenta 2609.20220v1 Thm 2.4 (any finite-dimensional algebra) and Lin 2609.07562v1 Thm 2.8. First source per BFK: Orlov's survey Thm 2.1.8 (varieties; not read) | standard name: **Hochschild-Serre cohomology** HS_k^j(A) |

**Lemma E (enclosure).** With m(k), M(k) = lowest / highest degree of nu^k S_i over the simples: m(a+b) >= m(a) + m(b), M(a+b) <= M(a) + M(b), so for **every single k**, uSdim <= -m(k)/k and lSdim >= -M(k)/k. One finite computation therefore bounds every periodic slope of every object, uniserial or not (E-400: slopes lie in [lSdim, uSdim]).

**Proposition T.** A of finite global dimension, s = q/p. Lemma U itself is proved (round 155); what is open is the bounded offset of the simples it reduces to. The hi half (M(k) <= -sk + C for all k; wanted at s = s_min) holds iff D(Mod A) has a t-structure with aisle U, D^{<=-a} in U in D^{<=b} for some a, b, and nu^p U in U[q]. The lo half (m(k) >= -sk - C; wanted at s = s_max) holds iff there is an aisle U at finite distance, in general a different one, with U[q] in nu^p U. A stability condition with gldim = s_max gives the lo half (KOT Lemma 4.1 with the phase-to-degree step of E-400), hence such a U; the converse is not claimed.
**What T does not give.** The proof uses nothing about nu or LNAs: the same statement holds for any coproduct-preserving autoequivalence of finite amplitude (take the orbit and close up). So T restates the bounded offset and does not reduce it; it gains something only where U is found independently of the orbit.

**Consequence for H-032.** The dimensions of HS_k are a legal NO instrument, but k = 0, 1, 2 are constant on the LNAs of one length, the Euler characteristic is fixed by the key for every k, and k = -1 splits no key group at n <= 9. At n = 8, 9 only one group is a known NO case (F-010, E-306), and there k = -1 and -2 miss what q_S separates; so this is one failed trial, not a survey. The experimentalist of this round (different code) finds no split at n = 5..9 for k = -5..6, and a split of the n = 10 group of 323 at k = -2: the dimensions have power from n = 10 on, and they agree on the three components of the 14-class for k = -8..9.

Not claimed: the bounded offset at any algebra; that an aisle as in Prop. T is absent at 0044055000, or that no other algebra in its class has a heart that works; anything about HS_k at n >= 10 from my own runs; that the bigraded *algebra* HS has none.

Refuted by: two LNAs of one key group, n <= 9, with different k = -1 columns; a periodic object with slope outside a window below.

## Evidence
**Lemma E, proof.** An object of D^b in D^{>=0} is an iterated extension of S_i[-t], t >= 0, so nu^a D^{>=0} is in D^{>=m(a)}; apply nu^b. Same for M with D^{<=0}. Fekete: lim -m(k)/k = inf, lim -M(k)/k = sup; the limits are uSdim, lSdim (EL Prop 5.5). The subadditivity was used in rounds 155, 158; I did not find the finite-k enclosure in `research/`. Script asserts subadditivity for all a + b <= K.

| LNA (type not known CI, E-399) | k <= | lSdim >= | family slopes | uSdim <= |
|---|---|---|---|---|
| N_14(7) | 130 | 35/32 = 1.0938 | 10/9, 8/7 = 1.1111, 1.1429 | 149/129 = 1.1550 |
| N_16(7) | 130 | 147/130 = 1.1308 | 8/7, 7/6 = 1.1429, 1.1667 | 77/65 = 1.1846 |
| N_17(6) | 130 | 25/21 = 1.1905 | 11/9, 5/4 = 1.2222, 1.2500 | 163/128 = 1.2734 |
| 00334403330 | 130 | 140/127 = 1.1024 | 8/7, 6/5 = 1.1429, 1.2000 | 53/43 = 1.2326 |
| 0044055000 | 106 | 109/101 = 1.0792 | 10/9, 6/5 = 1.1111, 1.2000 | 126/103 = 1.2233 |
| 0033440400 | 116 | 124/115 = 1.0783 | 10/9, 6/5 = 1.1111, 1.2000 | 141/115 = 1.2261 |

The gaps (0.012 to 0.041) shrink like C/k only; no finite k closes them unless an offset is 0, which never happens at the standard heart (already in round 155). A third slope is confined to the windows, not excluded.

**Proposition T, proof (hi half).** nu = - (x)^L DA is a coproduct-preserving autoequivalence of D(Mod A).
(=>) Put G_j = nu^{pj}A[-qj], j >= 0, and let U be the smallest cocomplete pre-aisle containing all G_j. The G_j are compact, so U is an aisle (Alonso-Jeremias-Souto math/0203009v3 Thm A.1). G_0 = A gives D^{<=0} in U; hi(G_j) <= -qj + C + qj = C gives U in D^{<=C}; nu^p G_j = G_{j+1}[q] gives nu^p U in U[q].
(<=) nu^{pj}D^{<=0} is in nu^{pj}U[-a] (as D^{<=0} = D^{<=-a}[-a]), hence in U[qj - a], hence in D^{<=a+b-qj}; the finitely many remainders k mod p add a constant.
Lo half: nu^k D^{>=0} in D^{>=-c} iff nu^{-k}D^{<=0} in D^{<=c} (take left orthogonals), so apply the hi argument to nu^{-p}, [-q]. Step least sure of: none is deep; the referee should check the shift signs.

**The t-structure need not come from an algebra.** At D^b(coh P^1) = D^b(Kronecker), nu = O(-2)[1], s = 1: U = D^{<=0}(coh P^1) has nu U = U[1]. But no silting object M has nu^p M in U_M[p]: M has a summand O(i)[a], and Hom(O(i)[a], O(i-2p)[a][1]) = H^1(O(-2p)) != 0. So a search over hearts of derived-equivalent algebras can fail although the offset is bounded.

**Heart scan.** For each LNA B in the key group of 0044055000 (529; the group is not known to be one derived class) I tested nu^a S_i in D^{>=-6a/5} and in D^{<=-10a/9}, a <= 10. Lo: 0 of 529, best offset -1 (11 LNAs, a = 5, e.g. 0770600000), then -7/5 (8 LNAs); 0044055000 itself is at -12/5. Hi: 0 of 529; the smallest offset is the trivial 10/9 at a = 1 everywhere. By the P^1 example this null says nothing about the bounded offset.

**Columns HS_k.** Computed as D H_*(A (x)^L_{A^e} (DA)^{(x)(1-k)}) (2609.20220v1 Lemma 2.1) by the normalised cyclic bar complex.
- Reflection HS_k^j = D HS_{2-k}^{-j} (2609.20220v1 Thm 5.1, gl.dim finite): k = 0 is HH^* = k (E-172), k = 1 is dual HH_* = k^n, k = 2 is dual to k = 0. So the first column with content is k = -1 (equivalently 3).
- chi(HS_k) = tr((-Phi)^{k-1}). k = 0 is Happel's trace formula (2607.10913v1 Thm 5.2, citing Happel 1997). General k is my one line: chi(HH^*(A, X)) depends only on [X] in K0(A^e). It is fixed by the Coxeter polynomial, so only parity or degree spread can separate a key group.

| n | LNAs | key groups | groups split by k = -1 dims | both parities nonzero, k = -1 | k = -2: split / both parities |
|---|---|---|---|---|---|
| 3-5 | 21 | 5 | 0 | 0 | 0 / 0 |
| 6 | 42 | 4 | 0 | 0 | 0 / 1 (column (0,0,1,3)) |
| 7 | 132 | 6 | 0 | 0 | 0 / 0 |
| 8 | 429 | 11 | 0 | 0 | mine not finished (cap); 0 split in `experimentalist_twhh_sweep.out` |
| 9 | 1430 | 19 | 0 | 0 | mine 3 LNAs only, below; 0 split in `experimentalist_twhh_sweep.out` |

F-010 pair at n = 9 (3060000 against 3304000 and 2400230, inequivalent by q_S, E-306): k = -1 column (0,0,3) for all three, k = -2 column (0,0,0,5) for all three. The run was killed (memory) at k = -3. At n <= 9, k = -1 the column sits in one degree at every LNA (observation, no proof), so there its size is |tr Phi^2| and only the degree could separate; it does not.

## Reproduction
```
timeout 9m .venv/bin/python workshop/rounds/162/scholar_plane.py 9 2     # < 9 min; "5 3" 2 s, "7 2" 6 s; "9 3" hits the cap after n = 7; "5 2 --plant" for the plant
timeout 9m .venv/bin/python workshop/rounds/162/scholar_f010.py 3        # about 150 s, up to 1 process with large memory
timeout 10m .venv/bin/python workshop/rounds/162/scholar_enclose.py 777777700000 130 300 7,8 9,10   # 85 s; the six commands' output in scholar_enclose.out (85-308 s each)
timeout 10m .venv/bin/python workshop/rounds/162/scholar_heart.py 0044055000 10 5,6 9,10 0 3 570    # shards 0, 1, 2, under 10 min each
timeout 1m .venv/bin/python workshop/rounds/162/scholar_heart.py 30 10 3,2 3,2 0 1 50                # control, fires at a = 3
timeout 5m .venv/bin/python workshop/rounds/162/scholar_response.py      # 4 s: heart-scan summary, F-010 erratum
```
Fetched: 2609.20220v1, 2607.10913v1, 2606.15595v1, 2609.07562v1, 2309.06244v2, 2201.00302v3, 2508.14860v2, 2003.14224v2, 2008.06159v2, 1901.09461v2, math/0203009v3, 0709.0850v1, 1208.3910v2, 2012.11687, 1908.02912 (the last two do not number Happel's theorem). Numbers read in the PDFs.

## Prior record
E-400 has EL and KOT with numbers; I add only what is new (Fan-Filip, FFO, Han, CES). E-399 and round 155 have the single-k test at the standard heart; Lemma E and Prop. T are not in `research/` (grep: enclos, aisle, t-structure, Fekete). E-172, E-305: HH^* has no power on LNAs; the k = -1 column extends this to the first twisted one, at n <= 9. **Erratum to check (chair):** the retraction at `research/RETRACTIONS.md` l. 36 says SNF(S) splits the F-010 group 18 + 18. It does not: SNF(C + C^T) = (1^8, 12) at all 36 LNAs, and the q_S value histogram splits them 18 + 18, with 3060000 in one half and 3304000, 2400230 in the other (`scholar_response.out`; the referee's own run agrees). The line should credit q_S (E-306) for n = 9.

Literature summaries for promotion (three short files):
- **2309.06244** (Belmans-Fu-Krug): Def A.1 HS_k^j(A) = H^j RHom_{A^e}(A, S^k); Prop A.3 Kunneth; Thm A.4 Morita invariance as bigraded algebras. Caveat: smooth and proper.
- **2609.20220** (Armenta, preprint of July 2026, unrefereed): Def 2.2, Thm 2.4 invariance with no finiteness on gl.dim, Thm 5.1 reflection. I followed the proofs of Lemma 2.1 and Thms 2.4 and 5.1 and rely on no other part; BFK covers our case of Thm 2.4 independently.
- **2008.06159** (Fan-Filip): Thm 1.1, 1.3; Thm 1.2 phases of a stability condition give the same limits. Rates only.

## Code changed
None in the library. Five scripts `scholar_{plane,f010,enclose,heart,response}.py` and their `.out` files in this round's directory.

## Next
- experimentalist: the dimensions on the 14-class are done (this round: the three components agree for k = -8..9), so no more columns there. What Thm A.4 still covers is the algebra structure: ranks of the products HS_{-1} x HS_{-1} -> HS_{-2} on one LNA per component, with a control pair that the ranks must separate.
- theorist: Prop. T helps only if U is found without the orbit. Is there at a non-CI LNA a natural candidate (as coh P^1 for the Kronecker algebra), e.g. from a tubular or noetherian heart?
- skeptic: pre-registered third slopes should lie inside the windows of the table; outside is already excluded (one prime).
- toolsmith: no further search of algebra hearts for a one-step certificate.
