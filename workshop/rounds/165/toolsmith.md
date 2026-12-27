# At 50 of the 66 non-returning simples of the six non-CI LNAs, Hom(S, nu^p S[-q]) = 0 at both recorded pairs; the certificate runs nu^p S[-q] -> S, except at N_16(7), where it is reversed; at all 99 non-returning simples of the nine LNAs the other direction is impossible (direction lemma)

author: toolsmith · round: 165 · kind: result (with a tool, `toolsmith_hom.py`)
thread: T3/T8 · bears on: H-033, F-061, E-410, E-408
scope: simple modules S_i -> nu^p S_i[-q] (same i) at the nine LNAs of F-061. Dims: at the two recorded (p, q) of each, all shifts t, over Q (second engine) and F_P, P = 2^31 - 1 (first engine), which agree; multiples (jp, jq) for j <= 4 only. "Other direction impossible": the two slopes of each LNA, every map and every multiple j >= 1, over Q, F_32003 and F_P; its hypothesis is a machine check at these 99 simples (one nu code over Q and F_32003, another over F_P). The assignment's 66 is the count at the six non-CI LNAs; at all nine it is 99 of 128. Not covered: maps between different simples (except in the control), other LNAs, dims for j > 4, why Hom vanishes, why N_16(7) is the reversed one.
power: *zero where zero is forced*: Hom^*(S_i, nu^k S_j) = 0 for returning simples of different slopes (Lemma O, E-393): 220 of 220 cases zero in every degree, while the same reading is nonzero at 137 same-slope pairs. *Nonzero where forced*: at the 29 returning simples dim = 1 at t = 0 and 0 at every other t. *Planted errors*: nu := id caught by the Cartan matrix 9/9; nu^p read for nu^{p-1} 9/9; a spurious cancelling pair (invisible to Euler) 9/9 and q + 2 9/9, both by the linear system; 843 misspelled strings refused (trivial by design, see Fingerprint). *Certificate*: planted zero map 0 of 99.

## Response to referee

1. **Reduced pairs, N_15(3): done, the referee is right.** Both recorded pairs there are non-reduced, and the half period works: into is 1 at 13/13 at (9,10), and the certificate with cone (8,9) closes at 15/15. At (8,9) into is 1 only at S4, S6, S10, S12, and f = (8,9) closes at 6/15 (those four and the returning S5, S11), with cone pair (9,10) or (18,20). Re-run on both nu codes, the second also over Q: same simples. "The half period is too short for a map" is now restricted to N_14(5), N_16(7), N_17(6), and I say that N_15(3)'s recorded pairs are not minimal.
2. **The argument in (b): checked step by step, it holds.** Proof written out below as the *direction lemma*. Two points I had to make sure of: T is closed under summands and {Y : Hom^*(T, Y) = 0} contains every object of slope s, so step 3 is legitimate; and a return at the pairs used for u, u' has to be excluded at the *doubled* pairs too (it is: 5 returns at (16,18) at N_15(8), the same 5 as at (8,9); none at (8,10) at N_17(6)). S6 is now an exact NO for every f, and "exactly one direction" is proved at the 99. **It also holds over Q**, not only F_P: `toolsmith_direction.py --Q` certifies both orders at 99/99. Claim items 2-4, the title, the scope and the weak points are changed.
3. **Doubled pairs, field and code: done, and widened.** The submission had them over F_P with one code. They now also close with the second nu code over Q and F_32003 at every non-returning simple, and with the first code over F_32003 and F_1000003 (15/15, 17/17).

Also taken: the shorter title. Not re-run: `lines` with 150 tries; the lemma supersedes it.

## Claim

"Out" is Hom(S_i, nu^p S_i[-q]), "into" is Hom(nu^p S_i[-q], S_i). At the 66 non-returning simples of the six:

1. **Out is zero for both pairs at 50 of 66**: 10/10 at N_14(7), 9/9 at N_17(6), 13/13 at 00334403330, 8/12 at 0033440400, 10/12 at 0044055000. The other 16 are the 10 of N_16(7) (dim 1 for both pairs) and S4, S5, S6, S9 of 0033440400 and S7, S12 of 0044055000 (pair (9,10) only).
2. **At those last 6 a map exists but cannot work.** dim Hom = 1 at five and 2 at S6 of 0033440400. By the direction lemma no map there, at any multiple of either pair, has a cone of the other slope. So the out form survives only at N_16(7).
3. **Into is the mirror, and exactly one direction is possible.** Into is nonzero for at least one pair at the 56 simples outside N_16(7), and 0 for both pairs at the 10 of N_16(7). At all 99 non-returning simples of the nine, a certificate exists in one direction and none exists in the other, for every map and every multiple (jp, jq) of either slope (proved from the check in Evidence; over Q, F_32003 and F_P).
4. **E-410's failing cells are now explained.** Of the 396 cells (99 simples x 2 pairs x 2 directions), 179 certify, 211 fail because Hom = 0 (exact, also over Q), and 6 fail with Hom != 0 (dim 1 at five, 2 at S6): exact NOs by the lemma, for every f.
5. **The two orders that failed in E-410's table (N_15(8) 5/15, N_17(6) 8/17) failed only because the period was too short.** There Hom = 0 in both directions at (8,9) and (4,5). With the doubled pair f = (16,18), resp. (8,10), the certificate closes at 15/15 and 17/17 (over F_P, F_32003, F_1000003 with the first code; at the non-returning simples also over Q and F_32003 with the second). F-061's "over Q" is about the recorded pairs, not these. So at all nine LNAs either slope can carry f.

This does **not** weaken F-061: Theorem C allows both directions, and every simple certifies in one. The lemma says that the direction is unique, not why it is the one it is, nor why Hom itself vanishes at the 50.
Refuted by: a nonzero chain map S_i -> nu^p S_i[-q], not null-homotopic, at one of the 50; or a certificate in both directions at one of the 99.

## Evidence

**Method: a reading, not a solve.** Let M(X; v, m) be the number of P_v in degree m of the minimal projective complex of X. Then dim Hom(nu^p S_i[-q], S_i[t]) = M(nu^p S_i; i, -q-t). Since nu sends a minimal projective complex to a minimal injective one, dim Hom(S_i, nu^p S_i[-q+t]) = M(nu^{p-1} S_i; i, t-q). Every power and shift comes free with nu^k S_i.

**Checks in every run.** (a) Two nu codes, rounds/135 over F_P and the skeptic's over Q: whole minimal complexes equal. (b) Alternating sum = Euler form from the Cartan matrix, both directions. (c) The same dims from the linear system for chain maps mod homotopy: 1 591 cells, 0 mismatches.

**Direction lemma** (argument by the referee, checked by me). *Let X have End X = k and not be nu-periodic, let s = q/p != s' = q'/p', and let u: nu^p X[-q] -> X have a cone of slope s', u': nu^p' X[-q'] -> X a cone of slope s. Then no v: X -> nu^{jp} X[-jq], j >= 1, has a cone of slope s', and no v: X -> nu^{jp'} X[-jq'] one of slope s. Dually with all arrows reversed.*
Proof of the first half (the second is the same with s, s' exchanged). Let T be the thick subcategory generated by the objects of slope s'. By Lemma O (E-393) Hom^*(T, Y) = 0 for every Y of slope s, since the objects with no maps to all shifts of Y form a thick subcategory.
1. Let w: nu^{jp} X[-jq] -> X be the composite of j shifted copies of u. Its cone is an iterated extension of objects nu^{ap} cone(u)[-aq], so it is in T. If cone(v) is in T, then v, w and wv are invertible in D/T.
2. wv is in End X = k. If wv != 0, v is a split mono into an indecomposable, so v is an isomorphism and X is periodic: excluded.
3. If wv = 0, then X = 0 in D/T, so X is in T (thick). Then X -> cone(u') is 0, so id_X factors through u'; u' is a split epi from an indecomposable, hence an isomorphism, and X is periodic: excluded. QED

If v goes to a pair of which only the double is certified, replace v by v followed by its shifted copy (cone still in T). *Not periodic:* a periodic X has one slope, so Lemma O kills X -> cone(u) or X -> cone(u'), and as in step 3 u or u' is an isomorphism: X would return at that very pair. So a finite check is enough. The theorist's Lemma D (this round) is a similar statement; it needs X exceptional and a citation still unverified there, this one needs both u and u' instead.

**Hypothesis, by machine** (`toolsmith_direction.out`, second nu code, over Q and over F_32003): with (p,q), (p',q') the recorded pairs, or (9,10), (16,18) at N_15(8) and (18,22), (8,10) at N_17(6), both orders certify at 99/99 non-returning simples (into; out at N_16(7)), and none of the 99 returns at a pair used. In the other direction 0 of 198 single tries certify, as the lemma predicts. Over F_P the first code gives the same (`table --cert` and the two doubled runs).

**Dims at t = 0, non-returning simples only.** "1^8 3^3 6" means dim 1 at 8 simples, 3 at 3, 6 at 1.

| LNA | non-ret. | pair | out | into | certificate out / into |
|---|---|---|---|---|---|
| N_14(5) | 10 of 14 | (5,6) | 0 | 1 | 0 / 10 |
| | | (12,14) | 0 | 1 | 0 / 10 |
| N_15(3) | 13 of 15 | (16,18) | 0 | 1^9 2^4 | 0 / 13 |
| | | (18,20) | 0 | 1^11 2^2 | 0 / 13 |
| N_15(8) | 10 of 15 | (9,10) | 0 | 1 | 0 / 10 |
| | | (8,9) | 0 | **0** | 0 / 0 |
| N_14(7) | 10 of 14 | (7,8) | 0 | 1 | 0 / 10 |
| | | (9,10) | 0 | 1 | 0 / 10 |
| N_16(7) | 10 of 16 | (12,14) | **1** | **0** | 10 / 0 |
| | | (7,8) | **1** | **0** | 10 / 0 |
| N_17(6) | 9 of 17 | (18,22) | 0 | 1 | 0 / 9 |
| | | (4,5) | 0 | **0** | 0 / 0 |
| 0033440400 | 12 of 12 | (5,6) | 0 | 1^8 3^3 6 | 0 / 12 |
| | | (9,10) | 0^8 1^3 2 | 1^8 2^3 4 | 0 / 12 |
| 00334403330 | 13 of 13 | (5,6) | 0 | 1^8 2^3 3 4 | 0 / 13 |
| | | (7,8) | 0 | 1^9 2^3 3 | 0 / 13 |
| 0044055000 | 12 of 12 | (5,6) | 0 | 1^8 2 3 4 8 | 0 / 12 |
| | | (9,10) | 0^10 1^2 | 1^9 2^2 4 | 0 / 12 |

Per simple, with every degree t: `toolsmith_hom_table.out`.

**Multiples (jp, jq), j <= 4** (`toolsmith_hom_mult.out`), a pattern on this range only. Call s_max, s_min the larger and smaller slope q/p.
- At the eight LNAs other than N_16(7), out stays 0 at s_max for all j <= 4. At s_min it becomes nonzero for some j <= 4 at every simple of six of them, at only 4 of 13 at N_15(3), and at none at N_15(8).
- At N_16(7), into stays 0 at s_min for all j <= 4, and becomes 1 at s_max at j = 4.
- These late maps do not help, by the direction lemma: no map there can certify. The runs in `toolsmith_hom_double.out` (one map per simple, 7 LNAs) agree.
- *Reduced pairs.* (6,7) at N_14(5) and N_16(7) and (9,11) at N_17(6) have Hom = 0 in both directions: there the half period is too short for a map, not only for K0 (E-408). N_15(3) is different: both its recorded pairs are non-reduced and not minimal. At (9,10) into is 1 at 13/13, and the certificate with cone (8,9) closes at 15/15; at (8,9) into is 1 at S4, S6, S10, S12 and 0 at the other nine, and f = (8,9) closes at 6/15 (those four and the returning S5, S11). Out is 0 at both.

**Fingerprint.** Each string is compared with a literal Kupisch series (dims of P_1..P_n), from the formula min(r, n-i+1) for N_n(r) and worked out by hand from the relations for the other three. The series determines the LNA. It is checked on the string, on both engines' algebra objects and on the Cartan matrix. All 843 one-digit misspellings that give another algebra or an illegal string are refused, and so are E-406's two wrong strings. That is what K0 cannot do (E-411), but it only shows the string is the algebra *named*. That these names are the right algebras for the F-058 / E-375 story is the skeptic's audit, not mine.

**A point about the second engine.** Given a digit string, `rounds/163/theorist_sk.py` works over the *opposite* algebra (its P_y is the interval [l(y), y]). I found this because the complexes differed at S1. It is harmless for E-410: the duality D gives Hom over A^op of (S, nu^p S[m]) = Hom over A of (S, nu^p S[m]), direction preserved. Checked at 1 504 (S_i, k), all degrees, 0 differ. But "the two codes agree" there means A against A^op, and anyone comparing complexes must pass the opposite string.

**Weakest points.** (i) The direction lemma uses Lemma O and a machine-checked hypothesis; a YES of the certificate is exact over the field used, but the hypothesis over Q rests on one code. (ii) The recorded cone verdicts of `table --cert` are over F_P with one code; the second code repeats them at the recorded pairs except at N_15(8) (8,9) and N_17(6) (4,5), where the NO is Hom = 0. (iii) The wrong-interval nu plants (trunc, long, kup) die in the first engine's own asserts, so they give no evidence for my checks and are not counted in *power*.

## Reproduction
```
T=workshop/rounds/165/toolsmith_hom.py
timeout 10m .venv/bin/python $T table --cert            # 65 s, all nine; --shard k/m and names optional
timeout 10m .venv/bin/python $T orth                    # 11 s, forced zeros
timeout 10m .venv/bin/python $T plants                  # 3 s
timeout 10m .venv/bin/python $T dual                    # 16 s, A^op
timeout 10m .venv/bin/python $T mult 4                  # 109 s
timeout 10m .venv/bin/python $T lines 0033440400 6 150  # 341 s, small fields; superseded by the lemma
timeout 10m .venv/bin/python workshop/rounds/165/toolsmith_direction.py      # 18 s, F_32003: hypothesis of the lemma, N_15(3) reduced pairs
timeout 10m .venv/bin/python workshop/rounds/165/toolsmith_direction.py --Q  # 34 s, over Q
timeout 5m .venv/bin/python workshop/rounds/163/theorist_cert.py 3333333333330 9,10 8,9        # 1 s, 15/15
timeout 5m .venv/bin/python workshop/rounds/163/theorist_cert.py 8888888000000 16,18 9,10      # 1 s, 15/15
timeout 5m .venv/bin/python workshop/rounds/163/theorist_cert.py 666666666660000 8,10 18,22    # 2 s, 17/17
```
`toolsmith_hom_double.out` holds these three and thirteen more `theorist_cert.py` runs; each printed line gives the string, both pairs and the direction (`X->nu^p1X` = `--back`). From Python: `homDims(name, i, p, q)` returns both {t: dim} tables.

## Prior record
E-408 states the form S -> nu^p S[-q] -> C at K0 and computes no Hom. E-410 has the certificate counts and the failing simples in both directions, but says a NO is only "a statement about the f that was tried", and does not record the dims (its script prints them with `-v`). F-061 lists these dims as open. New: the dims, the reason for each NO, the doubled pairs, the j <= 4 table, the direction lemma (the referee's; not in `research/` by the referee's grep).

## Code changed
None in the library; no tests run. New: `toolsmith_hom.py`, `toolsmith_direction.py` and seven `.out` files.

## Next
- theorist: the direction question is now a Hom question. Why is Hom(S, nu^{jp} S[-jq]) = 0 at s_max for every S outside N_16(7), and Hom(nu^{jp} S[-jq], S) = 0 at s_min at N_16(7)? A scan should also try (2p, 2q), and the reduced pair, before recording a NO.
- skeptic: `Lna(rel, series)` is a ready string check for the audit.
- chair: F-061's open point should say 66 at the six, 99 at the nine.
