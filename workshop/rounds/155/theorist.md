# Proved: two nu-periodic objects of different slopes q/p are Hom^*-orthogonal in D^b(A), for any A of finite global dimension (Lemma O). So a nonzero object has at most one slope, E-391's Euler-orthogonality holds for every pair of objects at every algebra where both families really return, and (by O alone) an object with Hom^* != 0 to objects of two slopes never returns. Lemma W adds that its cohomological width grows at least linearly. All 361 non-family uniserials of the 7 recorded two-family LNAs have such witnesses, so none returns at any k. The E-375 end law (upper half) is NOT proved; it is reduced to the n simples (Lemma U)

## Response to referee
Referee: maverick, minor revision. All 6 commands were re-run after the review (same outputs to the digit; times below).
1. **Non-return is a corollary of O.** Done. The claim now has Corollary O1 (a nonzero object has at most one slope: O applied to (Y, Y) gives Hom(Y, Y) = 0) and Corollary O2 (an object with Hom^* != 0 to objects of two different slopes is not nu-periodic: if nu^k X ~ X[c], X has slope c/k, which differs from one of the two witness slopes, and O kills that Hom^*). Lemma W's second bullet is removed. W is now used only for the linear width bound and for the lower half of the end law in (d). Title, (c) and *Scope* are changed to match.
2. **(p, q) in the table.** Done. 0033440400: (5, 6) on {2-4} and (9, 10) on {5-7, 7-11, 11-12, 8-10}, from `rounds/145/maverick_tau_0033440400_90.out` (sizes 1 and 4 give the 8 cross and 17 same-family pairs). N_14(5): (5, 6) on {2-2, 13-13} and (12, 14) on 17 uniserials, from `rounds/142/maverick_tau_N145_60.out` (2·2·17 = 68 cross, 4 + 289 = 293 same).
3. **Terminology.** Done. I use one term, *non-family uniserial*: a uniserial in neither of D's K0 families. In E-375's terms these are the "O-only" uniserials at N_14(7) (62) and 00334403330 (37), and the "K0-mixed" uniserials (p0 = 72 = ord) at N_17(6) (69). E-375 did not classify the other 4 algebras. "Mixed" no longer appears without this definition. In (d), s_max and s_min are the larger and smaller of the two *recorded* family slopes, not the extreme slopes of all periodic objects (a third slope is not excluded).
4. **Weak checks labelled.** Done. Check (iii) is now labelled a code sanity check with weak discrimination: a +5 shift still hits 47 of 84 windows, because the windows have length (b - a) + g ≈ 5-10. It is not evidence for W, which is proved. The Hom-level cross-family 0/432 is labelled as forced by O, given the recorded returns. It tests the Ext code and the recorded returns, not O.
5. **Times.** Done. My re-run after the review gave wall-clock times of 9, 3, 16, 15 (`--plant`), 4, 39 and 112 s on an otherwise idle machine. The referee measured 33, 11, 59 and 132 s wall for the window and envelope runs, presumably under load. The Reproduction block now says "wall, idle machine" and gives the referee's figures as the loaded upper bound.
6. **Serre dimensions (Elagin-Lunts; Kikuta-Ouchi-Takahashi).** Recorded as a request for next round (scholar). Is Lemma U the generator-independence lemma for upper and lower Serre dimension? Is the upper half of the end law the statement that the upper and lower Serre dimensions equal s_max and s_min with bounded defect? Theorem numbers are needed. This is not done here.

author: theorist · round: 155 · kind: proof
thread: T3/T8 · bears on: H-033, E-391, E-375, E-370, F-058
scope: Lemmas O, W, U and Corollaries O1, O2 are proved for every finite-dimensional algebra of finite global dimension over any field. They hold for all objects of D^b, not only modules. Non-return rests on O alone (O2); W gives only the width bound and the lower half of the end law. They use no K0, no complete-intersection structure and no support varieties. The application to H-033 needs both families to really satisfy nu^p Y ~ Y[q]. That is verified by nu runs (E-362, E-370, E-375, E-391, and here at two algebras) at 7 LNAs only: N_14(7), 00334403330, N_17(6), N_16(7), 0044055000, 0033440400, N_14(5). At E-391's scan algebras (n = 12, 13, no nu run) orthogonality is proved only conditionally on D's predicted returns. The witness check (hypothesis of O2 and W) is K0-exact, on the non-family uniserials of those 7 algebras. The window check against the nu code is a code sanity check only: 7 uniserials at 2 algebras, k <= 40 and 35, weak discrimination. The simple-envelope data (Lemma U) cover 2 algebras, k <= 70 and 90. The end law's upper half is open for all k.
power: n/a for the lemmas (proofs). Checks: (i) the Ext code's alternating sum equals the K0 form x^T C^-1 y on all 31 407 ordered uniserial pairs (0 mismatches); (ii) same-family pairs have Hom^* != 0 on 334 of 994, so the Hom test does say "nonzero" (cross-family 0 of 432 is forced by O given the recorded returns: it tests the code and the returns, not O); (iii) weak, a code sanity check only: Lemma-W windows shifted by +5 (`--plant`) are missed 37 of 84 times against 0 of 84 unplanted, but the shifted windows still hit 47 of 84, since windows have length (b - a) + g ≈ 5-10.

## Claim
Let A be a finite-dimensional algebra of finite global dimension g, nu its Serre functor on D^b(mod A), and say Y has *slope* q/p if nu^p Y ~ Y[q] (p >= 1).
**Lemma O.** If X has slope q/p and Y has slope q'/p' with qp' != q'p, then Hom(X, Y[i]) = 0 = Hom(Y, X[i]) for all i. Hence chi(X, Y) = chi(Y, X) = 0. The same holds for everything in the thick subcategories of the two slope classes.
**Corollary O1.** A nonzero object has at most one slope. (If Y has slopes s != s', O applied to (Y, Y) gives Hom(Y, Y) = 0, so Y = 0.)
**Corollary O2.** If X has Hom^* != 0 (either direction) to an object of slope s_f and to one of slope s_s != s_f, then X is not nu-periodic: there is no k >= 1 and c with nu^k X ~ X[c]. (Such an X would have slope c/k, which differs from s_f or s_s, and O would kill that Hom^*.)
**Lemma W.** Let Y have slope q/p, with cohomology in degrees [a, b]. If Hom(X, Y[t]) != 0, then for every j >= 0 the object nu^{pj} X has nonzero cohomology in some degree in [a - t - qj, b - t - qj + g]. Dually, if Hom(Y, X[t]) != 0, the window is [a - g + t - qj, b + t - qj]. If X has Hom^* != 0 (in either direction) to an object of slope s_f and to one of slope s_s != s_f, then width(nu^k X) >= |s_f - s_s| k - C for all k. (Non-return needs only O2; W is used for this linear bound and for (d).)
**Lemma U.** Put m(k) = min_i (lowest degree of nu^k S_i) and M(k) = max_i (highest degree), over the n simples. For every X and k, the cohomology of nu^k X lies in [lo(X) + m(k), hi(X) + M(k)].
**What this gives for H-033.**
- (a) E-391's Euler orthogonality is a theorem wherever both families really return, for all objects. No CI, Fuchsian or uniserial hypothesis is needed, and no Avramov-Buchweitz. At the scan algebras it becomes "D implies chi = 0 on cross pairs". So E-391's 0 failures on 2 435 algebras are a check that could have refuted D there; they are not an independent law.
- (b) The line-level orthogonality in S' (prereg 154) is a theorem at the 7 algebras.
- (c) At the 7 algebras every one of the 361 non-family uniserials (a uniserial in neither K0 family; E-375's "O-only" at N_14(7) and 00334403330, "K0-mixed" at N_17(6), unclassified by E-375 at the other 4) has chi != 0 with some nu^r Y of each family. By Corollary O2 none of them returns at any k; by Lemma W their width grows at least linearly. This settles E-375's "no O-only or K0-mixed uniserial returns" for every k (at those 3 algebras, and the same for the non-family uniserials at the other 4), which E-375 left conditional on the end law. O-weak is dead for every k on those uniserials.
- (d) The end law's lower half is proved for such X (Lemma W): lo(nu^k X) <= -s_max k + C and hi(nu^k X) >= -s_min k - C. Here s_max and s_min are the larger and smaller of the two *recorded* family slopes, not the extreme slopes of all periodic objects; a third slope is not excluded. The upper half is equivalent, by Lemma U, to a bounded-offset envelope for the n simples for all k. It is seen to k = 70 and k = 90 at two algebras and not proved.
**Not claimed.**
- The exact eventual increments of E-375 (smax(k + p_f) - smax(k) = q_f).
- That the slopes of periodic objects lie in [s_min, s_max]. That would follow from the simple envelope, which is unproved.
- "Exactly two families".
- Anything at algebras without nu runs, beyond the conditional (a).
**Refuted by.** An error in the proofs below. At the 7 algebras: a cross-family pair with Hom^* != 0 (that would mean a recorded return is wrong), or a non-family uniserial that returns.

## Evidence
**Proof of O.** Let N = pp'. Then nu^N X ~ X[qp'] and nu^N Y ~ Y[q'p]. Since nu is a triangle autoequivalence, for every j >= 1:
Hom(X, Y[i]) ~ Hom(nu^{Nj} X, nu^{Nj} Y[i]) ~ Hom(X, Y[i + j d]), with d = q'p - qp' != 0.
X is perfect (g < oo) and Y is bounded, so Hom(X, Y[m]) = 0 for |m| >> 0. Taking j large gives 0. The same holds with X and Y swapped. Only "nu is an autoequivalence" is used; the lemma holds for any autoequivalence. This is the Hom-level form of the two-shift certificate (GLOSSARY, E-346), presumably folklore. I found no statement of it in `research/literature/`.
**Proof of W.**
- Hom(nu^{pj} X, Y[t + qj]) ~ Hom(X, nu^{-pj} Y[t + qj]) ~ Hom(X, Y[t]) != 0.
- Filter both sides by cohomology: Hom(Z, W) != 0 forces some d, e with H^d(Z) != 0, H^e(W) != 0 and Ext^{d-e}(H^d Z, H^e W) != 0. So 0 <= d - e <= g. Here W = Y[t + qj] has degrees in [a - t - qj, b - t - qj].
- For k = pj + r, apply the same to nu^r X and nu^r Y. This gives finitely many constants, one for each r < p.
- Two witnesses of slopes s_f > s_s put cohomology near -s_f k and near -s_s k, so the width is >= (s_f - s_s) k - C. (This also reproves non-return, since a returning X has bounded width, but O2 already gives that.)
- *Weakest step:* none in the algebra. For H-033 the weak point is the input "family members really have slope q/p". The nu code's stalk test checks that H(nu^p Y) is concentrated in one degree with Y's support interval. nu^p Y is indecomposable, so H is an indecomposable, hence uniserial, LNA-module with that support, so H ~ Y and nu^p Y ~ Y[q] exactly. The two independent nu codes agree (F-058).
**Proof of U.** nu^0 X is an iterated extension of S_i[-d] with d in [lo, hi] (truncations, then composition series). nu^k is a triangle functor, and the cohomology of an extension lies in the union of the cohomologies of its ends.

**Hypothesis check** (`theorist_ext.py orth`, `theorist_orth.py`). Families are D's K0 families, which are the recorded returners at these algebras.

| algebra | slopes (p, q) | gldim | cross Hom^* != 0 | same-family Hom^* != 0 | non-family unis | Hom^* to both families via unis / via nu^r Y (chi) |
|---|---|---|---|---|---|---|
| N_14(7) | (7,8), (9,10) | 3 | 0/88 | 51/137 | 62 | 56 / 62 |
| 00334403330 | (5,6), (7,8) | 6 | 0/8 | 9/17 | 37 | 19 / 37 |
| N_17(6) | (4,5), (18,22) | 5 | 0/112 | 61/212 | 69 | 69 / 69 |
| N_16(7) | (12,14), (7,8) | 5 | 0/136 | 99/305 | 70 | 64 / 70 |
| 0044055000 | (5,6), (9,10) | 4 | 0/12 | 8/13 | 45 | 41 / 45 |
| 0033440400 | (5,6), (9,10) | 5 | 0/8 | 8/17 | 37 | 17 / 37 |
| N_14(5) | (5,6), (12,14) | 5 | 0/68 | 98/293 | 41 | 28 / 41 |

The cross-family column (0/432 in total) is forced by Lemma O, given the recorded returns. It checks the Ext code and the returns, not O. "Non-family unis" are E-375's O-only rows (N_14(7), 00334403330) and K0-mixed rows (N_17(6)); E-375 did not classify the other 4 algebras. (p, q) for 0033440400 is from `rounds/145/maverick_tau_0033440400_90.out` ((5,6) on 2-4; (9,10) on 5-7, 7-11, 11-12, 8-10). For N_14(5) it is from `rounds/142/maverick_tau_N145_60.out` ((5,6) on 2-2, 13-13; (12,14) on 17 uniserials).

- The rates in the table are from E-375/E-391. At 0044055000 and 00334403330 the script recomputed them with the nu code (first returns (5,6), (9,10) and (5,6), (7,8)).
- Where a uniserial is Hom^*-orthogonal to a whole family's uniserials (67 cases), the witness is a complex nu^r Y with chi(X, nu^r Y) != 0. That chi is computed at K0 as [X]^T C^-1 Phi^r [Y], with r over a full period.
- The chi = 0 pattern matches the Hom^* = 0 pattern exactly.

**Lemma W against the nu code** (`window`). Windows hit:

| algebra | k <= | U1-1 | U1-2 | U2-3 | U4-6 | U1-3 | U4-4 | U2-5 |
|---|---|---|---|---|---|---|---|---|
| 0044055000 | 40 | 12/12 | 16/16 | 12/12 | 44/44 | | | |
| 00334403330 | 35 | | | | | 19/19 | 12/12 | 12/12 |

Planted +5 shift at 0044055000: 7/12, 7/16, 7/12, 26/44. This is a code sanity check with weak discrimination: the shifted windows still hit 47 of 84. It is not evidence for W, which is proved.

**Lemma U data** (`envelope`, simples). m(k) + s_max k and M(k) + s_min k stay in a bounded band on the whole window, with no drift. So the simples obey the end law with bounded offsets there:

| algebra | window | m(k) + s_max k | M(k) + s_min k |
|---|---|---|---|
| 00334403330 | 1..70 | [-5, -16/5] | [8/7, 6] |
| 0044055000 | 1..90 | [-16/5, -12/5] (exactly -3 at multiples of 5) | [10/9, 37/9] |

A single-k certificate (m(k) >= -s_max k) never occurs: the offset is a constant, not 0. So Fekete subadditivity gives the rate only in the limit. A proof of the upper half has to bound the offsets for all k.

## Reproduction
Times are wall clock on an idle machine (re-run after the review). The referee measured 33 s and 11 s (window) and 59 s and 132 s (envelope) wall under load.
```
.venv/bin/python workshop/rounds/155/theorist_ext.py orth 777777700000 00334403330 666666666660000 77777777700000 0044055000 0033440400 555555555000   # 9 s
.venv/bin/python workshop/rounds/155/theorist_orth.py 777777700000 00334403330 666666666660000 77777777700000 0044055000 0033440400 555555555000      # 3 s
timeout 10m .venv/bin/python workshop/rounds/155/theorist_ext.py window 0044055000 40 1-1 1-2 2-3 4-6 [--plant]                                         # 16 s (15 s with --plant)
timeout 10m .venv/bin/python workshop/rounds/155/theorist_ext.py window 00334403330 35 1-3 4-4 2-5                                                       # 4 s
timeout 10m .venv/bin/python workshop/rounds/155/theorist_ext.py envelope 00334403330 70 5,6 7,8                                                        # 39 s
timeout 10m .venv/bin/python workshop/rounds/155/theorist_ext.py envelope 0044055000 90 5,6 9,10                                                        # 112 s
```

## Prior record
- E-391 tested Euler orthogonality at K0 (5 chi types, uniserials) and suggested Avramov-Buchweitz for CI types; Lemma O replaces that with a 3-line argument of much wider scope.
- E-375 observed the end law and asked for it to hold for all k, to kill O-weak. Corollary O2 kills O-weak for all k on the uniserials checked here, without the end law.
- The two-shift certificate (E-346, GLOSSARY) is the K0/one-object shadow of Lemma O.
- grep "orthogonal", "slope", "width" in `research/`: there is no Hom-level orthogonality, no width lower bound and no envelope reduction.

## Code changed
None in the library. New: `workshop/rounds/155/theorist_ext.py` (Ext of uniserials; modes orth / window / envelope; imports rounds/135 `maverick_nu2` and rounds/154 `maverick_pieces`) and `workshop/rounds/155/theorist_orth.py` (K0 witnesses). No tests apply.

## Next
- theorist: the upper half of the end law, i.e. a bounded offset for nu^k S_i for all k. A route: an HN-type triangle nu^{P} S_i -> ... whose outer pieces have slopes s_max and s_min. By Lemma O such pieces cannot be family objects alone, since the triangle would split. Look for a t-structure / slicing whose semistable objects of slope s are not periodic.
- experimentalist: Lemma W's hypothesis on all LNAs n <= 13 with two families. This is K0 only (`theorist_orth.py` logic in `maverick_dscan`), but the conclusion needs nu runs that confirm the returns.
- scholar (requested by referee): read Elagin-Lunts ("Three notions of dimension for triangulated categories") and Kikuta-Ouchi-Takahashi (Serre dimension and stability conditions). Record, with theorem numbers, whether Lemma U and the upper half of the end law are instances of known results on upper and lower Serre dimension.
- skeptic: attack the step "stalk return with the right support implies iso" for non-uniserial objects (a second nu code on non-uniserial periodic objects, H-033 open).
