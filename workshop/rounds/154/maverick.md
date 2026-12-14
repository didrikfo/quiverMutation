# D and the slope reading S part ways on the Phi_2 piece: at N_16(7) (new, pre-registered, nu at two primes), at 0044055000 (new) and at 3 recorded LNAs, both nu-families return through one shared K0 eigen-piece, so the piece-level S_pc is false. S_w (shared pieces as wildcards) agrees with D on every periodic uniserial of every LNA n <= 13 and N_n(r) n <= 17 (Phi_1 algebras included); a line-level S' is not separated from D by any module tested. The two families' classes are Euler-orthogonal (uniserials; 5 chi types)

author: maverick · round: 154 · kind: result
thread: T3/T8 · bears on: H-033, E-375, E-370, E-364, E-362, F-058
scope: uniserial modules only. (a) nu runs: two new algebras, N_16(7) = 77777777700000 (all 91 uniserials, k <= 84 = ord Phi, GF(2^31-1) and GF(2)) and 0044055000 (all 50 uniserials, k <= 90 = L of the mixed rows, GF(2^31-1) only); one nu code (rounds/135 nu2); the recorded returns of 00334403330, N_14(7), 0033440400 (E-370/E-375 files) are re-read, not re-run. (b) K0 scans (exact over Z for the pieces, mod two primes in the scan): every LNA with n = 5-13 (290 k algebras, 3.1 M periodic uniserials) and N_n(r) for n = 10-17. The Euler test covers all of these; its non-automatic part is 5 chi types ({2,10,18} at n = 12, {2,10,14} at n = 13, and {2,14,18}, {2,3,6,12,14}, {2,3,6,10,12} at N_n(r)). Only S_pc and S_w are defined and compared; the line-level S' is not separated from D. Algebras whose chi has a Phi_1 factor are reported apart: D is not meant for them. Not covered: complexes that are not modules, non-uniserial periodic objects, N_16(8) itself (chi is irreducible and non-cyclotomic, so every reading there is vacuous, E-364). Speculation: (a) supported, (b) tested on small cases, Euler orthogonality explanation = idea.
power: (1) Pre-registered NO for S_pc at N_16(7): S_pc forbids {U5-9, U8-9, U8-12} and {U3-3, U6-6, U11-11, U14-14} from both returning. Both sets returned, so S_pc said NO and was wrong. D said YES to exactly 21 uniserials at (12, 14) and (7, 8), and exactly those 21 returned. (2) D vs S_w: the planted reading "p0 | max M" disagrees with S_w on 1 944 rows at n = 11, so the scan's comparison does say NO when two readings differ. The lemma adds no separate evidence (its `exc` equals D_ne_Sw by construction); the eps/p0 pairing it needs was checked (`epsPair` = 0). (3) Euler orthogonality: if a returner's Phi_2 part is perturbed by the other family's line (`--plant`), B != 0 at all 5 algebras (5/5 caught). Baseline on the shared Phi_2 piece itself: of the non-family uniserials touching Phi_2, those Euler-orthogonal to a family line are 2/29 and 2/29, 0/52 and 10/52, 0/28 and 3/28, 10/60 and 0/60, 4/38 and 0/38 (31 of 414, 7.5%), against 5/5 for the cross-family lines. (Over all returner/non-returner pairs sharing any piece, chi = 0 is the majority, 229 030 of 343 587 at n = 12, so that wider control is weak.)

## Response to referee
Verdict minor revision; all five required items and the optional one are done. New runs: `maverick_dscan.py` now has `--shard LO HI`, an `epsPair` counter and a per-chi-type tally (`xtype` lines); n = 5-12 and rad 10-17 re-run with it (`_5_12_v2.out`, `_rad_v2.out`, numbers unchanged), n = 13 re-run in three shards (`_13_s0/s1/s2.out`, 194 / 184 / 230 s). New script `maverick_iter.py` prints every return k <= K.
1. **Lemma.** Restated below as the identity it is: given the pairing (eps = +1, p0 = L) / (eps = -1, p0 = L/2), "D and not S_w" iff eps = -1, some m in M has L/2 | m, and no m in M has L | m. `exc == D_ne_Sw` holds by construction, so "0 exceptions" is dropped as separate evidence, and the unused step "v2(k) = v2(L)" is dropped. The pairing is now checked: `epsPair` = 0 on all n = 5-13 LNAs and N_n(r) n = 10-17. The evidence for D = S_w is the one count D_ne_Sw = 0 (with the `--plantD` control showing the comparison can say NO).
2. **Scope of (3)** rewritten as 5 chi types. n = 13 re-run in shards: 2 116 Phi_1-free algebras with cross pairs on a shared piece, 43 568 ordered pairs, chi != 0 on 0 of them (and 0 over all cross pairs there), all of type Phi_2^3 Phi_10 Phi_14. This matches the referee's count exactly. n = 12 is likewise one type (319/319, Phi_2^2 Phi_10 Phi_18).
3. **Baseline** added to Power (3): among non-family uniserials touching Phi_2, the fraction Euler-orthogonal to a given family line is 31 of 414 line tests (7.5%) over the 5 algebras, and 0 for 4 of the 10 lines; the family lines themselves are orthogonal in 5/5.
4. **Table header** fixed: the alg / unis / D != S_w columns count every LNA (Phi_1 included); only the cross-pair columns are Phi_1-free.
5. **Title and (2) narrowed**: S_w named; "any reading from chi" and "the one rescue" removed; the line-level S' (prereg) is stated as not separated from D by any module tested, and (3) is consistent with it.
6. **Optional, done.** 0044055000 (n = 12, Phi_2^2 Phi_10 Phi_18, M = {10, 18}) added as a second new S_pc failure: `maverick_iter.py ... 90` gives U2-4, U6-9 returning at (9, 10) and every multiple to (90, 100), and U1-5, U5-10, U10-12 at (5, 6) and every multiple to (90, 108); U6-9 and U1-5 both touch Phi_2. All 45 mixed uniserials (p0 = 45) do not return to k = 90 = L. Pitfall noted in Reproduction: `maverick_tau.py` lists only rows returning at k = m exactly. Also added: the 17-member 12-family at N_16(7) is four nu-orbits (10, 3, 2, 2), and the three Phi_2-touchers are exactly the size-3 orbit (read from `maverick_tau_N167_84.out`).
Not done: GF(2) runs at 0044055000 (one prime only, GF(2^31-1)); Hom^* in place of chi (Next).

## Claim
Notation: T(X) is the set of cyclotomic indices k of chi whose primary K0 piece [X] touches, M is the set of maximal indices, and a piece is *shared* if it divides two of them. Phi = -C C^{-T}.
(1) **The piece-level slope reading is false.** Call it S_pc: each primary eigen-piece of K0 carries one rate, and X returns iff all the pieces it touches carry one rate. At N_16(7) (chi = Phi_2^2 Phi_3 Phi_6 Phi_12 Phi_14, M = {12, 14}) the Phi_2 piece is touched by 3 uniserials of the 12-family and by all 4 of the 14-family. Pre-registered before the run, D predicted that 17 return at (12, 14) and 4 at (7, 8), and that no mixed uniserial returns to k = 84. That is exactly what happened, at both primes. So the Phi_2 piece carries both rates (2/12 and 2/14 per tau), and S_pc is refuted. The same holds in the recorded data of 00334403330, N_14(7) and 0033440400 (Phi_2 shared by the two families' returners; E-370/E-375 runs). At N_14(5) = <2,6,6] the K0 side is the same (not re-run). New: at 0044055000 (Phi_2^2 Phi_10 Phi_18, M = {10, 18}) U6-9 (18-family) and U1-5, U5-10, U10-12 (10-family) all touch Phi_2; direct iteration gives returns at (9, 10) and (5, 6) and every multiple to k = 90, and no mixed uniserial returns to k = 90.
(2) **S_w agrees with D.** S_w treats shared pieces as wildcards: X returns iff lcm T(X) divides some m in M. *Identity (K0, below):* with L = lcm T(X), D != S_w iff eps = -1, some m in M has L/2 | m, and no m in M has L | m. In the scans D = S_w on all 3.1 M periodic uniserials of every LNA n = 5-13 and N_n(r) n = 10-17, Phi_1 algebras included (one count, D_ne_Sw = 0). A line-level S' (the shared piece splits into the two Euler-orthogonal family lines, one rate each; prereg) is not separated from D by any module tested, and is not refuted; (3) is consistent with it. A separating object would need a Phi_2 part off the family lines, i.e. a complex that is not a module.
(3) **The two families are Euler-orthogonal (new, K0).** chi(X, Y) = [X]^T C^{-1} [Y] = 0 for every pair of uniserials whose p0 divides exactly one maximal index, a different one for X and for Y. Pairs that share no piece are 0 automatically, since Phi_k pairs only with Phi_k. On pairs that share the Phi_2 piece it is a real test at 5 chi types (LNAs n <= 13 and N_n(r), n <= 17): {2,10,18} (319 algebras at n = 12, 3 604 ordered pairs), {2,10,14} (2 116 at n = 13, 43 568), and N_14(5), N_14(7), N_16(7) (68), all 0. Within one algebra the pairs come down to one pair of lines, so the count of distinct tests is 5 types, not the pair count. In a 2-dimensional Phi_2 piece this means that the two lines are B-orthogonal.
*Idea, not checked:* for a codim-2 CI, objects on different Eisenbud axes have disjoint support varieties, so all their stable Hom vanishes (Avramov-Buchweitz, cited from memory, UNVERIFIED) and chi = 0. That would also hold at the non-CI types seen here.
Not claimed: anything about objects that are not modules; anything about S' or other slope readings beyond S_pc and S_w; that S_w is "right" (it is D restated); a rate formula beyond tau^m ~ [2], which N_17(6) already breaks (E-370).
Refuted by: a Phi_1-free LNA with a cross-family pair where chi != 0; any D != S_w row (necessarily eps = -1 on an m with L/2 | m, L not dividing m); a row breaking the eps/p0 pairing.

**The identity.** If the touched pieces are semisimple, the true period of v is L, and p0 = L when eps = +1, p0 = L/2 when eps = -1. The scan checks this pairing on every row (`epsPair` = 0, which implies `LnotTrue` = 0). Then S_w implies D because p0 | L. If eps = +1, D and S_w are the same condition. If eps = -1, D and not S_w says exactly: L/2 | m for some m in M, L | m for none (equivalently v2(m) = v2(L) - 1 for each m with L/2 | m). This is a restatement, not a theorem; the code's `exc` is this condition joined with `not Sw`, so `exc == D_ne_Sw` by construction. The content is the count D_ne_Sw = 0: no row with eps = -1 sits on such an m.

**Pre-registration** (`maverick_prereg.md`). The file was written at 00:49:48, after `maverick_pieces.py` had been run on 7 recorded algebras (00:46-00:48). That run showed the shared Phi_2 piece and the orthogonality on 3 of them. Addendum A (N_16(7) predictions) was written at 00:52:38. The nu runs were launched after it. The Euler test (3) was formed post hoc on 5 algebras. Its n = 12 count (314 more algebras) and the rad counts were run afterwards: 0 failures. P3 (exc = 0) was met, but it is the same count as D_ne_Sw (see the identity). P4 (shared-only uniserials) occurs only on Phi_1 algebras (264 at n = 13), so it was not run.

## Evidence
N_16(7), `maverick_tau_N167_84.out` (127 s) and `_p2.out` (GF(2), 146 s): identical apart from the time line.

| family (pieces) | uniserials | of which touch Phi_2 | returned, first (p, q) | at k = 84 |
|---|---|---|---|---|
| 12 ({12,3,6}, 3 also {2}); nu-orbits of size 10, 3, 2, 2, the Phi_2-touchers = the size-3 orbit | 17 | U5-9, U8-9, U8-12 | 17/17, (12, 14) | [98] |
| 14 ({14,2}) | 4 | 4 | 4/4, (7, 8) | [96] |
| mixed | 70 | - | 0 | - |

The Phi_2 piece and the Euler form B on the family lines (`maverick_pieces.py`):

| algebra | dim Phi_2 | families on it | B(w_f, w_g), f != g | B(w_f,w_f) | non-returners orthogonal to a line |
|---|---|---|---|---|---|
| 00334403330 | 3 | 10, 14 | 0 | 2/5, 3/7 | 2, 2 of 29 |
| N_14(7) | 2 | 14, 18 | 0 | 2/7, 2/3 | 0, 10 of 52 |
| 0033440400 | 2 | 10, 18 | 0 | 2/5, 2/3 | 0, 3 of 28 |
| N_16(7) | 2 | 12, 14 | 0 | 2/3, 2/7 | 10, 0 of 60 |
| N_14(5) | 2 | 10, 12 | 0 | 2/5, 2/3 | 0, 4 of 38 |
| 0044055000 (new) | 2 | 10, 18 | 0 | 2/5, 2/3 | 1, 6 of 35 |

The scans (`maverick_dscan_5_12_v2.out`, `_13_s0/s1/s2.out`, `_rad_v2.out`). The first four columns count every LNA (Phi_1 algebras included); the last three are Phi_1-free:

| range | algebras (all) | periodic unis (all) | D != S_w (all) | epsPair (all) | Phi_1-free algs with cross pairs sharing a piece | such ordered pairs | chi != 0 |
|---|---|---|---|---|---|---|---|
| n = 5-11 | 23 k | 124 k | 0 | 0 | 0 | 0 | - |
| n = 12 | 58 786 | 569 430 | 0 | 0 | 319 (all Phi_2^2 Phi_10 Phi_18) | 3 604 | 0 |
| n = 13 | 208 012 | 2 418 136 | 0 | 0 | 2 116 (all Phi_2^3 Phi_10 Phi_14) | 43 568 | 0 |
| N_n(r), n = 10-17 | 92 | 4 241 | 0 | 0 | 3 (N_14(5), N_14(7), N_16(7)) | 68 | 0 |

Phi_1 algebras (outside D's remit): cross pairs sharing a piece, 124 370 at n = 12, with chi != 0 on 4 (all at 3033033030); 183 998 at n = 13, chi != 0 on 0. Within one family, the Phi_2 parts of the returners are collinear, but that is automatic: they lie in one nu-orbit, and Phi = -1 on Phi_2.

## Reproduction
```
.venv/bin/python workshop/rounds/154/maverick_pieces.py 00334403330 777777700000 0033440400 77777777700000 555555555000 0044055000 [--plant]   # ~10 s each
timeout 10m .venv/bin/python workshop/rounds/138/maverick_tau.py 77777777700000 84 [--prime 2] > workshop/rounds/154/maverick_tau_N167_84[_p2].out   # 127 / 146 s
for n in 5 6 7 8 9 10 11 12; do timeout 10m .venv/bin/python workshop/rounds/154/maverick_dscan.py all $n --show 3; done > workshop/rounds/154/maverick_dscan_5_12_v2.out   # 210 s
for s in "0 70000" "70000 140000" "140000 208012"; do timeout 10m .venv/bin/python workshop/rounds/154/maverick_dscan.py all 13 --show 3 --shard $s; done   # _13_s0/s1/s2.out, 194/184/230 s (old one-job _13.out: pre-Euler, 556 s)
.venv/bin/python workshop/rounds/154/maverick_dscan.py rad 10 17 --show 20 > workshop/rounds/154/maverick_dscan_rad_v2.out   # 2 s
timeout 10m .venv/bin/python workshop/rounds/154/maverick_iter.py 0044055000 90 2-4 6-9 1-5 5-10 10-12 1-1 2-3 5-9 > workshop/rounds/154/maverick_iter_0044055000.out   # 40 s; other mixed rows: _mixA/_mixB.out, ~8 min
# pitfall: maverick_tau.py REL m lists only rows returning at k = m exactly; a family with p0 not dividing m is silently absent. Use maverick_iter.py.
.venv/bin/python workshop/rounds/154/maverick_dscan.py all 11 --plantD --show 0   # control, 30 s
```

## Prior record
E-375 introduced S and found no case separating it from D. E-370 gives D's return set and the N_17(6) r-failure. E-364 shows N_16(8) is vacuous (irreducible non-cyclotomic chi). E-362 has the N_14(5) families. E-388 has the existence of both axes for CI types. N_16(7) appears nowhere in `research/` or the rounds (grep "77777777700000", "N_16(7)"). Nothing records eigen-pieces per uniserial, a shared Phi_2 piece, or Euler orthogonality of the families (grep "Euler", "orthogonal", "Avramov": only E-261/E-374 context). The idea in (3) leans on the support-variety reading of E-364's (W), which is still partly from memory.

## Code changed
None in the library. New round scripts: `maverick_pieces.py`, `maverick_dscan.py` (imports rounds/145 `maverick_k0scan`; `--shard`, `epsPair`, `xtype` added in revision) and `maverick_iter.py` (revision). No tests apply.

## Next
- maverick/toolsmith: compute Hom^*(X, Y) = 0 directly (not chi) between the N_16(7) families. That is the real orthogonality.
- maverick/toolsmith: a complex whose class is [U3-3] plus a Phi_2 vector off the 14-line. D says it returns at p0 = 7; a split S says it never does. This is the only remaining D vs S separation.
- theorist: is "the families are Euler-orthogonal" a consequence of (W)? If so, it gives a K0 obstruction with no nu run: any LNA whose would-be families have chi != 0 is not of two-axis type.
- experimentalist: nu on one n = 13 algebra of type Phi_2^3 Phi_10 Phi_14 other than 00334403330, and 0044055000 at GF(2) (one n = 12 one is done: 0044055000).
