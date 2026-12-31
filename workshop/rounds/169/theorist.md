# (H) is proved at the half period of N_15(3) and N_15(8) for exceptional X (Theorem H, from Theorem T), and the direction X-> never returns at any period (Theorem A). It is open at p' = 6 of N_14(4), N_14(6), where two steps are missing for X in row b: Hom^*(T_1 X, X) = k and f o T'f != 0. Without Hom^*(X, T'X) = 0 the statement is false there. The frozen table has no counterexample, but its row b is empty at N_14(5), provably, so that cell tests nothing

author: theorist · round: 169 · kind: proof (from recorded finite checks), plus a pre-registered table
thread: T3/T8 · bears on: H-033, E-419 (step (H)), E-415 (Theorem T), E-414 (direction lemma)
scope: Theorem H: X with End^*(X) = k and Hom^*(nu^p X, X) = k, no condition on Hom^*(X, nu^p X), over every field where Theorem T's check passed (Q, F_32003 in E-415; F_P, F_1000003 in E-418); P = 2^31 - 1. Theorem A: every indecomposable X, every period, where Theorem N's hypothesis was checked (F_P, F_1000003, F_32003, not Q) with direction T_j -> id. Table: all uniserials, plus 250 (N_14(7): 2 x 150) random non-uniserial X with End^0 X = k and at most 40 terms, F_P; F_32003 at three LNAs. The table has one-way pair cases only (Hom^*(X, T'X) = 0). Two-way cases: a later run, not frozen, at the N_15's and N_14(4), N_14(6), F_P (F_32003 at the two N_14's). One nu code (r135). NOT covered: (H) at p' = 6 of N_14(4), N_14(6) as a proof, and it is false there for two-way X; X with End^*(X) != k in Theorem H (none met in row b); other LNAs.
power: The return test says NO where NO is known: zero map in place of f, 0 of 38 row-b cones return although [C] is still fixed (N_15(8) 24, N_14(6) 14). The test T'K ~ K says NO at 34 of 34 row-d uniserials of N_14(5). Row d (X->) is a NO proved by Theorem A: 0 of 231 return. The test sees that f is nonzero, not that f is natural (E-419).

## Response to referee
All four required items are done. New run: `theorist_twoway.py` (output `theorist_twoway.out`), written after the review and not pre-registered. It keeps the exceptional X outside V_1 and V_2 with Hom^*(T'X, X) = k that `theorist_half.py` dropped. *One-way*: Hom^*(X, T'X) = 0. *Two-way*: not 0.
1. **Two missing steps, and the false statement: accepted.** Title, *Scope*, (H') and *Weakest steps* now name both steps. Your four uniserials reproduce over F_P (p up to 60) and F_32003: [5,7], [8,10] at N_14(4) and [4,8], [7,11] at N_14(6) have [C] fixed and f o T'f != 0, and C does not return. In a wider draw (seed 3) 65 of 118 two-way cases with m = 7 fail to return. Two additions:
   - Lemma R (below) proves that the two steps together do give the return. So every failure must have dim Hom^0(T_1 X, X) >= 2 or f o T'f = 0, and all do.
   - Your four show that the first step fails for two-way X. The second fails too: f o T'f = 0 in 6 of the 118. So a proof of either step must use Hom^*(X, T'X) = 0.
2. **N_14(5): corrected** to "outside V_1 and V_2", with the 4 row-a cases X-> that return. All four are in V_2, by a short argument now in the text.
3. **Theorem H needs no condition on Hom^*(X, nu^p X): now stated**, and also that the frozen table did not test that part. Your 30 of 30 is cited. My draw gives 20 / 20 at N_15(3) and 36 / 36 at N_15(8).
4. **Proposition P sample: corrected.** Its 85 objects are a different draw from the 86 of the table. The heading "on the samples of 1" printed by `theorist_all.sh` is wrong; I left that file as it was, since it is what you re-ran.

Also: the only evidence that the freeze came first is the file times, as you say. This is now stated in *Outcome*.

## Claim
Notation as in the frozen table below. K_2(X) = cone(T_2 X -> X). *Exceptional* means End^*(X) = k.

**Theorem A (direction and slope).** Let zeta_j: T_j -> id satisfy Theorem N's hypothesis. Let X be indecomposable, not in V_1 or V_2, and let p >= 1 and m be any integers.
1. No nonzero or zero map X -> nu^p X[-m] has a cone of bounded nu-orbit.
2. If a map nu^p X[-m] -> X has a cone of bounded nu-orbit, then m/p is s_1 or s_2.

So rows c and d never return: proved. This extends the direction lemma of E-414 (99 simples, the two recorded pairs and their multiples) to all indecomposables and all p.

**Theorem H.** Let A, E be as in Theorem T (E-415): E an exceptional p-cycle, nu^p E_j ~ E_j[q], T = nu^{p+1}[-(q+1)] ~ T_E^{-1}. Let X be exceptional with Hom^*(nu^p X, X) of total dimension 1. Nothing is assumed about Hom^*(X, nu^p X). Then the cone C of the nonzero map satisfies T C ~ C, that is, nu^{p+1} C ~ C[q+1].
- At N_15(3) and N_15(8), p = 8 and q = 9: this **is** the half period, and C returns at (9,10). No K0 condition is needed. With Theorem A, row c is empty there for exceptional X.
- At N_14(4) and N_14(6), p = 11: a full period, already covered by Corollary N'. The half period 6 is not reached.

**The assigned identity f o T'f = c zeta_X.**
- N_15(3), N_15(8): f o T'f != 0 is proved for X outside V_1 and V_2. The form "c zeta_X" is not proved: in row b Hom^*(T_1 X, X) has dimension **2**, not 1 (proved below, and seen at 204 of 204; 3 or 4 in the two-way cases), so a multiple of zeta_X is not automatic. (H) does not need it.
- N_14(4), N_14(6): Hom^*(T_1 X, X) = k in all 122 row-b cases seen. For those X, f o T'f = c zeta_X, and C returns exactly when c != 0 (Lemma R). For two-way X the dimension can be 2 or more.

**Lemma R.** Let T'^2 = T_1, X indecomposable outside V_2, Hom^0(T_1 X, X) = k, and f: T'X -> X. Then C = cone(f) is in V_2 if and only if f o T'f != 0.

**The two steps that are not proofs (H').** At N_14(4) and N_14(6), for X exceptional in row b, show
- (H'1) Hom^*(T_1 X, X) = k (degree 0 is enough), and
- (H'2) f o T'f != 0.

By Lemma R they imply (H) at p' = 6. Both are checked X by X only. Both need Hom^*(X, T'X) = 0: among exceptional X without it, each fails, and so does the return of C, although [C] is fixed at p = 11. Theorem H's proof does not use that condition, so it cannot simply be carried over. Proposition P proves the return of C for those X with Hom^*(X, T_2 X) = 0, Hom^0(T'X, T_2 X) = 0 and T'K_2(X) ~ K_2(X), a check per object. It applies to 55 of 85 sampled X (a different draw from the 86 in the table).

**N_14(5): row b is empty for every X.** Here T' = T_2 nu[-1], so Hom^*(X, T'X) is dual to Hom^*(T_2 X, X) up to shift. If it is 0 then zeta_2 is 0 at X, X is a summand of K_2(X), and X lies in V_1. So a one-way pair case at p' = 6 outside V_1 always points X->, and outside V_1 and V_2 it never returns, by Theorem A. Inside V_2 it can: the 4 row-a cases are X->, m = 6, and return at (5,6). (There C != 0 is in V_2. If X were in V_1, C would be in V_1 too, and V_1 meets V_2 in 0. So X is in V_2.)

Not claimed: anything for X with End^*(X) != k; (H) at p' = 6 beyond the sample and P, and nothing there for two-way X. Refuted by: an exceptional X at N_15(3) or N_15(8) with Hom^*(nu^8 X, X) = k whose cone fails to return at (9,10); a cone X -> nu^p X[-m] of bounded orbit, with X indecomposable outside V_1 and V_2.

## Frozen table (written before any run of this round; not edited afterwards)
Pairs (p_1,q_1), (p_2,q_2) are those of E-419; V_j = objects with bounded T_j-orbit (T_j = nu^{p_j}[-q_j]), i.e. nu^{p_j} X ~ X[q_j]. A *half period* is p' = p_1/2 with q_1/2 an integer, T' = nu^{p'}[-q_1/2], T'^2 = T_1. X runs over INDECOMPOSABLE objects that are pair cases at p': Hom^*(nu^p' X, X) and Hom^*(X, nu^p' X) have total dimensions {1, 0}. m = degree of the map, f: nu^p' X[-m] -> X ("->X") or X -> nu^p' X[-m] ("X->"); C = its cone; "returns" = nu^p C ~ C[q] for some p in the search list; class = [C] fixed up to sign there.

| LNA | T_1 | T_2 | half period | search list p | row a: X in V_1 or V_2 | row b: ->X, m = q_1/2 | row c: ->X, other m | row d: X-> |
|---|---|---|---|---|---|---|---|---|
| N_15(3) | (16,18) | (9,10) | (8,9) | 8,9,16,18 | returns, at X's own pair or a divisor | ALL return, first at (9,10); class fixed; f o T'f != 0 | none returns; class not fixed | none returns; class not fixed |
| N_15(8) | (16,18) | (9,10) | (8,9) | 8,9,16,18 | same | same, first at (9,10) | same | same |
| N_14(4) | (12,14) | (11,13) | (6,7) | 6,11,12,22 | same | same, first at (11,13) | same | same |
| N_14(6) | (12,14) | (11,13) | (6,7) | 6,11,12,22 | same | same, first at (11,13) | same | same |
| N_14(5) | (12,14) | (5,6) | (6,7) | 5,6,10,12 | same | same, first at (5,6) | same | same |
| N_14(7) | (7,8) | (9,10) | none (7 and 9 odd) | 7,9,14,18 | same | at p = 7, m = 8: first at (9,10); at p = 9, m = 10: first at (7,8) (Corollary N', no (H) needed) | same | same |

Status when frozen. Uniserials at the first four LNAs: retrodiction (r167). Random indecomposables at the first four: the referee of r167 saw 1 651 / 498, so directions are a retrodiction, m and f o T'f are new. N_14(5), N_14(7): no half-period or p = 7, 9 return data for general X known to me: prediction. Counts per row are not predicted.
**Refuted by** any one of: a row b cone that does not return; f o T'f = 0 in row b; a row c or row d cone that returns; class fixed in row c or d; a first return in row b at another pair than the one named. Rows a, c, d refuted would also refute a proof (Theorem N or the direction argument); row b refuted would refute (H).

## Outcome against the frozen table
No refuting event. The table above was not edited (`theorist_frozen.md`, sha256 ca733063...e589, written 00:48:39 UTC before any run, on the evidence of file times only: `theorist_half.py` is from 00:51:55 and nothing was committed in between; the file names no counts). F_P, seed 1, uniserial + non-uniserial:

| LNA, period | pair cases | row a (all return) | row b: returned / total, at | row c | row d: returned / total |
|---|---|---|---|---|---|
| N_15(3), 8 | 109 | 2 + 7 | 92 / 92 (12 + 80), (9,10) | 0 | 0 / 8 (0 + 8) |
| N_15(8), 8 | 118 | 8 + 9 | 78 / 78 (24 + 54), (9,10) | 0 | 0 / 23 (4 + 19) |
| N_14(4), 6 | 84 | 0 | 51 / 51 (17 + 34), (11,13) | 0 | 0 / 33 (0 + 33) |
| N_14(6), 6 | 88 | 0 | 35 / 35 (14 + 21), (11,13) | 0 | 0 / 53 (6 + 47) |
| N_14(5), 6 | 118 | 2 + 2 | **none exist** | 0 | 0 / 114 (34 + 80) |
| N_14(7), 7 | 67 | 11 + 12 | 44 / 44 (24 + 20), (9,10) | 0 | 0 cases |
| N_14(7), 9 | 98 | 0 + 1 | 97 / 97 (42 + 55), (7,8) | 0 | 0 cases |

- In every row-b case f o T'f != 0, and in every pair case of the table (all one-way) the class is fixed exactly when C returns. This fails for two-way X, see below. F_32003, seed 2, at N_15(3), N_14(4), N_14(5): 34 / 34, 36 / 36 and no row b; row d 0 / 64.
- **Where the prediction was weak.** Row b at N_14(5) is vacuous. I froze "ALL return" there without noticing that the row must be empty, so it is not evidence for (H). Row c is empty everywhere, so "none returns" there was never tested either. N_14(7) has no half period; its rows test Corollary N' only. So for (H) proper the test is the four LNAs, where the directions were already known from r167. What was new there is m, f o T'f, and the split into rows.
- Checking uniserials of N_14(5) and N_14(7) at all listed periods with the r167 script, run straight after freezing, agrees.

**Two-way cases (after the review, not frozen).** Exceptional X outside V_1 and V_2 with Hom^*(T'X, X) = k; all uniserials + 250 random, seed 3, F_P; returned / total:

| LNA, p' | one-way, m = q_1/2 | two-way, m = q_1/2 | of these with Hom^0(T_1 X, X) = k | of these with f o T'f = 0 | two-way, other m |
|---|---|---|---|---|---|
| N_15(3), 8 | 96 / 96 | 20 / 20 | none | none | none |
| N_15(8), 8 | 74 / 74 | 36 / 36 | none | none | none |
| N_14(4), 6 | 55 / 55 | **31 / 63** | 16 / 16 | 0 / 1 | none |
| N_14(6), 6 | 31 / 31 | **22 / 55** | 11 / 11 | 0 / 5 | 0 / 11 (m = 8) |

- [C] is fixed at p = 11 in all 118 two-way cases with m = 7 at the N_14's, so the K0 class does not see the failure.
- F_32003, 100 random, seed 4: two-way, m = 7: 14 / 27 at N_14(4), 13 / 23 at N_14(6); one-way 33 / 33 and 24 / 24.
- The N_15 rows support the part of Theorem H that the frozen table did not test. The referee's own draw gave 30 / 30.
- Hom^0(T_1 X, X) = k is sufficient with (H'2) but not necessary: 26 two-way cases with a larger Hom^0 do return.

## Evidence
**Proof of A.** V_1 and V_2 are thick, nu-stable and meet in 0; zeta_j is invertible on V_j (E-419).
- *Bounded orbit means V_1 or V_2.* Let C != 0 have bounded orbit of slope s. If s != s_1 then K_2(C) lies in V_1 and has slope s, so K_2(C) = 0 and C is in V_2. Otherwise C is in V_1.
- *C != 0.* If C = 0 then X ~ nu^p X[-m], so X has bounded orbit and lies in V_1 or V_2: excluded.
- *Part 1.* Say C is in V_2 (the other case is the same). In Q = D^b(A)/V_2 both f and zeta_1 are invertible. Compose p_1 translates of f to X -> nu^{p p_1} X[-m p_1] = T_1^p X[j], j = p q_1 - m p_1, and follow by zeta_1^p. This gives v in End^j(X), invertible in Q. If j != 0, v is nilpotent, because End^*(X) is finite-dimensional. If j = 0, End^0(X) is local, so v is nilpotent or a unit. If nilpotent, X = 0 in Q, so X is in V_2: excluded. If a unit, f is a split monomorphism into an indecomposable, so C = 0: excluded.
- *Part 2.* The same composite the other way gives X ~ X[j] in Q. Put K = K_2(X), which is in V_1. By Lemma O (E-393) Hom^*(V_2, V_1) = 0, so Hom_Q^*(X, K) = Hom^*(X, K) is finite-dimensional. If j != 0 it is periodic, hence 0; then X -> K is 0, T_2 X ~ X + K[-1], and counting summands gives K = 0, so X is in V_2: excluded. So j = 0 and m/p = s_1. If C is in V_1, m/p = s_2. QED.

**Proof of H.** Put T'X = nu^p X[-m] so that f: T'X -> X has degree 0. By Theorem T there is a triangle T X -> X -> K(X), exact in X, with K(X) the sum of Hom^*(E_j, T X) (x) E_j[1].
1. End^*(T'X) = k -> Hom^*(T'X, X) = k f is an isomorphism, so Hom^*(T'X, C) = 0. Likewise Hom^*(C, X) = 0.
2. T X = nu T'X up to shift. By Serre duality Hom^*(C, T X) is dual to Hom^*(T'X, C) = 0. With 1, Hom^*(C, K(X)) = 0.
3. nu^p E_j ~ E_j[q], so nu^p K(X) ~ K(nu^p X), and both have the same indecomposable summands up to shift as K(X). So Hom^*(C, K(T'X)) = 0.
4. K is exact, so K(C) is the cone of K(T'X) -> K(X), and Hom^*(C, K(C)) = 0. So C -> K(C) is 0 and T C ~ C + K(C)[-1]. T preserves the number of indecomposable summands, so K(C) = 0 and T C ~ C. QED.

*Then f o T'f != 0:* C is in V_2, so f and T'f are invertible in D^b(A)/V_2, where X != 0.

**Proof of Lemma R.** zeta_{1,X} != 0, else X is a summand of K_1(X), which is in V_2. So f o T'f = c zeta_{1,X}, and zeta_{1,X} is invertible in Q = D^b(A)/V_2, because its cone is in V_2.
- If c != 0, f o T'f is invertible in Q. So f has a right inverse and T'f a left inverse. T' acts on Q, so f has a left inverse too. Hence f is invertible in Q, and C is in V_2.
- If C is in V_2, f and T'f are invertible in Q, where X != 0, so f o T'f != 0. QED.

**dim Hom^*(T_1 X, X) = 2 at N_15** (X exceptional in row b, so Hom^*(X, T'X) = 0, outside V_1 and V_2). By duality as in step 2, dim Hom^*(X, T_2 X) = dim Hom^*(T'X, X) = 1. The map Hom^*(X, T_2 X) -> End^*(X) = k is 0, else X ~ T_2 X. So dim Hom^*(X, K) = 2, K = K_2(X). As T'K ~ K up to shift, dim Hom^*(T'^{-1}X, K) = 2. Since Hom^*(X, T'X) = 0, this equals dim Hom^*(T'^{-1}X, T_2 X), which is dual to Hom^*(T'^2 X, X). QED. I derived this 2 before looking at Hom^*(T_1 X, X); the run then gave dimension 2, in degree 0, every time.

**Proposition P** (p' = 6 at N_14(4), N_14(6)). Assume X exceptional in row b, Hom^*(X, T_2 X) = 0, Hom^0(T'X, T_2 X) = 0, T'K ~ K for K = K_2(X). Then Hom^*(X, K) is spanned by pi: X -> K, and Hom^*(T'X, K) ~ Hom^*(T'X, T'K) also has dimension 1. pi f != 0, else f factors through T_2 X. So f induces an isomorphism on Hom^*(-, K), that is, Hom^*(C, K) = 0. Step 4 of H applies, since Hom(T_2, id) = k (r167) gives K_2 T' ~ T' K_2. QED.

**f o T'f against zeta_X at projectives in row b** (natural family of r167): N_14(4), 10 of 10 proportional and nonzero. The other three LNAs have no projective in row b, so proportionality at the N_15's is untested.

**A route that is closed.** A natural map T'^3 -> id would have done the same job. HH^27(A, nu^-24) = 0 at both N_15's and HH^21(A, nu^-18) = 0 at N_14(4), N_14(6), N_14(5) (r162 code, F_32003; the nonzero groups sit one degree higher).

**Weakest steps.** (i) (H'1) and (H'2): both open, both checked X by X only, and both false without Hom^*(X, T'X) = 0. (ii) Theorem H inherits Theorem T, whose functor statement cites arXiv:1312.5203 for the twist. (iii) T'K ~ K in P is a machine check per X, F_P only. (iv) Theorems A and H were read by one referee, who found no gap; Lemma R is new since then and not refereed.

## Reproduction
```
bash workshop/rounds/169/theorist_all.sh > workshop/rounds/169/theorist_all.out      # about 9 min in all; each command under 90 s
timeout 10m .venv/bin/python workshop/rounds/167/theorist_pairs.py 555555555000 5,6,10,12 5,6,10,12     # 24 s; also 777777700000 7,9,14,18 7,9,14,18, 36 s
timeout 10m .venv/bin/python workshop/rounds/162/experimentalist_twhh.py dims 33 3333333333330          # HH dimensions; dims 31 at the N_14's
R=workshop/rounds/169/theorist_twoway.py; C="444444444400 12,14 11,13 6,7"; D="666666660000 12,14 11,13 6,7"      # two-way cases: about 6 min in all, each command under 90 s
for a in "$C" "$D"; do timeout 10m .venv/bin/python $R $a 6,11,12,22,33,44,60 0; timeout 10m .venv/bin/python $R $a 6,11,12,22 0 --prime 32003; done
for a in "3333333333330 16,18 9,10 8,9 8,9,16,18" "8888888000000 16,18 9,10 8,9 8,9,16,18" "$C 6,11,12,22" "$D 6,11,12,22"; do timeout 10m .venv/bin/python $R $a 250 --seed 3; done
for a in "$C" "$D"; do timeout 10m .venv/bin/python $R $a 6,11,12,22 100 --prime 32003 --seed 4; done
```

## Prior record
E-419 has (H), Theorem N and N'; E-415 has Theorem T; E-414 has the direction lemma. The four uniserials that refute the two-way statement are the referee's (r169). The referee of r167 saw 1 651 of 1 651 and 498 of 498 at the four LNAs. New: Theorems A, H, Lemma R, Proposition P, the dimension 2, and the emptiness at N_14(5).

## Code changed
None in the library, so no tests were run. New in `workshop/rounds/169/`: `theorist_frozen.md`, `theorist_half.py`, `theorist_k2.py`, `theorist_zeta.py`, `theorist_prop.py`, `theorist_all.sh`, `theorist_all.out`, `theorist_twoway.py`, `theorist_twoway.out`.

## Next
- theorist: (H'1) and (H'2) at p' = 6. (H'1) is the same as Hom^*(K_1(X), X) = 0, by the triangle T_1 X -> X -> K_1(X). V_2 is generated by the 11-cycle there, so K_1(X) is a sum of E_j; the 30 of 85 cases outside P have Hom^*(X, T_2 X) != 0.
- referee: Lemma R by hand.
- toolsmith: Theorem N's zeta_1 at N_15(3) over Q would put Theorem A over Q; Theorem H at the N_15's does not need it.
