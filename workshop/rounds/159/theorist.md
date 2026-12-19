# F-056 re-derived without its secondary input: every step of the shortest B_n -> A_n paths (n = 5, 6, 7; 8, 11, 14 steps) is shown to be mu^+_U or mu^-_U by an explicit exchange triangle, so Aihara-Iyama Def 2.30 + Thm 2.31 make every T_i silting with no use of D^b(B_n) ~ D^b(kD_n); the record's certificate had an unstated step (AI Prop 2.36 is printed for silting N, applied to a T' known only to be presilting)

author: theorist · round: 159 · kind: proof
thread: closed H-027 / F-056 (replication, agenda item 1) · bears on: F-056, E-328, E-358, E-287, E-289, E-308
scope: n = 5, 6, 7 only; the shortest paths of E-287/E-289, rebuilt by my own BFS (4, 5, 6 paths; 8, 11, 14 distinct steps, the same counts as E-328); exact arithmetic over Q (char 0 only); code reuse: the round-107 chain-map, homotopy, cone and composition routines (not an independent code); nothing for n >= 8, for steps off the shortest paths, or for "shortest" itself
power: the triangle test says NO on 6 of 6 planted two-step composites (E-328's control 2) and on 33 of 33 path steps run in the wrong direction; at the cone level, iso(C, z) passes for exactly the target among all 300 / 450 / 630 listed objects at every window shift, at 33 of 33 steps, and the minimised cone has the target's terms at 33 of 33 (referee's check, copied as `theorist_unique.py`); the y -> y[2] plant (33/33 NO) is decided by Hom(y[2], y) = 0, not by the cone or iso code; at depth 1 it certifies 6/8/10 of 8/10/12 exchanges of B_n, the 2 per n it refuses being exactly the planted composites, as in E-328

## Response to referee

Referee: skeptic, minor revision. All three required items done; the claim and title are unchanged, the *Power* line is changed.

1. **Cartan sentence (done).** Corrected below: the Cartan matrix of the repo's A_n is zero exactly on the strict upper triangle and at
   (n, 1), n(n-1)/2 + 1 zeros, diagonal nonzero. Checked at n = 5, 6, 7 (`theorist_cartan.py`, output `theorist_cartan.out`). So among
   the entries on the nonzero side only (n, 1) vanishes: linear A_n with only the length-(n-1) path killed, as in Scherotzke Thm 5.7.
2. **Power (done).** The y -> y[2] plant is now described as what it is: Hom(y[2], y) = Hom(y, y[-2]) = 0, so `homBasis` is empty and
   `iso` returns False before comparing any cone. It is kept in the table but no longer counts as a cone-level control. That role now
   goes to the referee's uniqueness check, copied verbatim to `workshop/rounds/159/theorist_unique.py` and re-run by me (table below).
3. **Weakest step (done).** Restated below: after (2) a permissive iso test is ruled out, but `cone` and `minimize` are the E-287 code,
   and a differential that is wrong in a consistent way in both is still not excluded.

| n | steps | minimised-cone terms = target terms | iso(C, z) passes for exactly the target | candidates (objects x shifts) | time |
|---|---|---|---|---|---|
| 5 | 8 | 8/8 | 8/8 | 300 | 1 s |
| 6 | 11 | 11/11 | 11/11 | 450 | 3 s |
| 7 | 14 | 14/14 | 14/14 | 630 | 25 s |

Same numbers as the referee's run.

## Claim

For n = 5, 6, 7 and every distinct step T = D + U -> T' = D + y of every shortest E-287/E-289 path from B_n (projectives) to an object with End ~ A_n:
(i) if T > T' (AI order), there is a minimal left add(D)-approximation f: U -> D' with cone(f) isomorphic to y in K^b(proj B_n), so T' = mu^+_U(T)
(AI 1009.3370v3 Def 2.30); if T' > T, there is a minimal right approximation g: D' -> U with cone(g) ~ y[1], so T' = mu^-_U(T);
(ii) hence, by induction from T_0 = B_n (AI Ex 2.2(a)) and Thm 2.31, every T_i is silting and every step is an irreducible mutation (#ind = 1);
with Hom(T_i, T_i[m]) = 0 for m < 0 (E-287's test, rerun) every T_i is tilting, and End(T_d) ~ A_n as an algebra (rerun at the 2 hits per n).
This uses **neither** the completeness of the n(n-1) object list **nor** D^b(B_n) ~ D^b(kD_n) (Scherotzke 0906.4987v1 Thm 5.7 + Fosse
Cor. 4.6), **nor** AI Prop 2.36 / Thm 2.35. It does not say the paths are shortest among all tilting exchanges (that still needs the
complete list), nor anything at n >= 8. Refuted by: an error in the chain-map routines that makes a non-isomorphic cone pass the test in (i).

**The unstated step in the record.** E-328's any-slot certificate (scholar r126, l. 24) says "if T > T' and T' is not an irreducible left
mutation, Prop 2.36 gives L = mu^+_X(T) with T > L >= T', L != T'". AI Prop 2.36 (`make closer`, v3 LaTeX l. 1101-1104) is stated for
**M, N in silt T**. At that point T' is known only to be presilting, K0-unimodular, with n summands; its silting-ness is what F-056
then *derives* ("so by Thm 2.31 each T_i is silting"). As written this is circular. It can be repaired: I read the proof of Prop 2.36
(l. 1106-1138), Prop. `resolution` (number not matched) (l. 733-760) and Lemma `no common summand` (l. 764-797); they use only M silting,
Hom(M, N[>0]) = 0, Hom(N, N[>0]) = 0 and N not in add M, never thick N = T. So Prop 2.36 holds for presilting N, and E-328's
certificate is then sound, still on a complete object list. That extension is my reading of the proof, not a printed statement; no
entry in `research/` records it. The triangle test in (i) makes it unnecessary.

**How the secondary input is used in the record.** Exactly as F-056 says: only for the object list (n(n-1) indecomposables up to shift,
all exceptional) on which the certificate searches for a witness L. In the fixed-slot route it also supplies functorial finiteness. I
matched Scherotzke 0906.4987v1 Thm 5.7 in the LaTeX: section 5, 7th environment on the shared `theo` counter (5.1 Lemma `gdim` ... 5.6
Theorem Z[A_n], 5.7 Theorem). Its statement is "A = kA_n/I, n >= 4, I generated by the path of length n-1 ... A is derived equivalent to
kD_n". The repo's A_n = LNA(n, (n-1, 0, ...)) has Cartan matrix zero exactly on the strict upper triangle and at (n, 1)
(checked at n = 5, 6, 7, `theorist_cartan.py`), i.e. linear A_n with only the length-(n-1) path killed: it is that A. Fosse
Cor. 4.6 I did not re-fetch: it is the counter match of E-275/E-358, and after (i) it is not needed for F-056, because End(T_d) ~ A_n
plus Rickard already gives D^b(B_n) ~ D^b(A_n) at n = 5, 6, 7.

## Evidence

Per step, the script: builds Hom_K(U, D_j) bases modulo homotopy; removes maps that factor through another D_k; checks the result is an
approximation (precomposition onto Hom(U, D_j) for every j); forms the mapping cone and minimises it; and accepts iff dim End_K(C) = 1
and some psi o phi (phi: y -> C, psi: C -> y) is not null-homotopic. Since End(y) = k, that forces C ~ y.

| n | paths | distinct steps (L / R) | certified by triangle | D' (minimal) | wrong side NO | y -> y[2] NO (by Hom = 0) | planted composites NO | depth-1 certified | End(T_d) ~ A_n | time |
|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 4 | 8 (5 / 3) | 8 of 8 | one summand, multiplicity 1, every step | 8/8 | 8/8 | 2/2 | 6 of 8 | 2 of 2 | 1 s |
| 6 | 5 | 11 (7 / 4) | 11 of 11 | same | 11/11 | 11/11 | 2/2 | 8 of 10 | 2 of 2 | 4 s |
| 7 | 6 | 14 (9 / 5) | 14 of 14 | same | 14/14 | 14/14 | 2/2 | 10 of 12 | 2 of 2 | 30 s |

The minimisation does real work. At the first n = 6 step, U has 1-dimensional Hom to two summands of D, (12,0) and (15,0); the map to
(15,0) factors through (12,0), so D' = (12,0). One right step has nonzero Hom from four summands and keeps one. The directions agree
with E-328 (left 9 / right 5 distinct steps at n = 7).

Weakest step: the round-107 routines (`chainMaps`, `homotopyImage`, `cone`, `minimize`, `compose`) are the ones E-287 used. The
uniqueness check (iso passes for exactly the target among 300/450/630 candidates; terms match at 33/33, a comparison that does not use
`homotopyImage`) rules out a permissive iso test. It does not rule out a shared error: `cone` and `minimize` are the E-287 code, and a
differential that is wrong in a consistent way in both is still not excluded. (The y -> y[2] plant says nothing here: it fails on
Hom vanishing before any cone is compared.)

## Reproduction

```
timeout 10m .venv/bin/python -W ignore workshop/rounds/159/theorist_mutcheck.py 5    # 1 s  (6: 4 s, 7: 30 s)
timeout 10m .venv/bin/python -W ignore workshop/rounds/159/theorist_unique.py 5      # 1 s  (6: 3 s, 7: 25 s)
timeout 10m .venv/bin/python -W ignore workshop/rounds/159/theorist_cartan.py 5      # also 6, 7
```
Outputs: `workshop/rounds/159/theorist_mutcheck_{5,6,7}.out`, `theorist_unique_{5,6,7}.out`, `theorist_cartan.out`. Scherotzke source: `curl -sL https://arxiv.org/e-print/0906.4987v1`
(a gzipped single .tex; Thm 5.7 at its l. 1145).

## Prior record

E-328 / F-056 (certificate via AI Prop 2.36 + Thm 2.35, on a complete list). E-358 (Scherotzke Thm 5.7 + Fosse Cor. 4.6 route; I agree
with the Thm 5.7 match). E-308 (Hubery-Krause generation route, two sub-steps unverified). E-287 (exchange search, algebra check).
New here: (a) a construction-level proof of each step, which removes the secondary input and the list completeness from F-056's
chain claim; (b) the observation that Prop 2.36 was applied outside its printed hypothesis, with the repair.

## Code changed

None in the library. New: `workshop/rounds/159/theorist_mutcheck.py` (it reads round-107/109 object files and exec's round-107 code);
`theorist_unique.py` (the referee's check, verbatim; it exec's my script up to the test loop); `theorist_cartan.py`.

## Next

- chair: F-056's label can drop "the one secondary input ..." for the chain claim. Keep it only for "shortest".
- skeptic: an independent cone/iso code, or a plant that corrupts one differential entry of y, would cover the weakest step.
- scholar: is Prop 2.36 for presilting N stated anywhere (later AI papers, Kimura-Mizuno)?
- toolsmith: the same triangle test scales to n >= 8 wherever E-287-style paths exist.
