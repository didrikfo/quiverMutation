# At N_14(4), N_14(6), p' = 6: Hom^*(T_1 X, X) = k is proved for every exceptional X in row b (over F_32003, F_1000003, F_P), because K_1(X) is exactly two E_j, five apart. f o T'f != 0 is still open: it is equivalent to cone(f) being a single E_m, is proved when Hom^1(T'X, T_2 X) = 0, and held on every row-b object seen -- but these are only 7 objects up to nu, and the proved case covers 2 of the 7

author: theorist · round: 171 · kind: proof (from finite checks), plus a sharpened open step
thread: T3/T8 · bears on: H-033, E-423 (steps (H'1), (H'2), Lemma R, Prop. P), E-419, E-415
scope: N_14(4) = 444444444400 and N_14(6) = 666666660000, p' = 6 only. Theorem H1: every X with End^*(X) = k, Hom^*(nu^6 X, X) of total dimension 1, Hom^*(X, nu^6 X) = 0, over F_32003, F_1000003, F_P (P = 2^31 - 1) and their extensions; NOT over Q (the new check was not run there). (H'2): not proved; sample = 143 rows (all uniserials + 250 random X over F_P, and again + 60 random over F_32003, per LNA, at most 40 terms) = 70 distinct term lists = 6 nu-orbits, plus 1 more orbit from a walk; one nu code (r135). Not covered: two-way X (the statement is false there, E-423), X with End^*(X) != k, other LNAs.
power: Bimodule test (Lemma H2) says NO where NO is true: N_14(5) (where T'K != K is recorded, E-423), and wrong (p', m) = (6,8), (3,3), (5,6) at N_14(4); planted zeta_2 = 0 gives NO; a planted coefficient error is caught by d^2. Shape test: 0 of 153 two-way rows (109 distinct) have the shape of H1. Return test: 83 of the 153 two-way cones (67 distinct) do not return; this is the useful NO. The plant f := 0 (0 of 25 return) fails for a trivial reason: its cone is X + T'X[1], which cannot return for X outside V_2; it tests the code, not (H'2). No test here could find (H'2) false other than by sampling.

## Response to referee
1. **143 and 96 of 143: done, and the correction is larger than asked.** Counted by term lists (`theorist_distinct.py`), the 143 rows are 70 distinct objects (40 + 30), and Hom^1(T'X, T_2 X) = 0 holds for 44 of them (26 + 18); your 112 and 72 are upper bounds, because the two random draws also overlap. Row b and every condition tested are nu-stable, so the fair count is up to nu: **6 orbits** (3 + 3), of which **2** (one per LNA) have Hom^1 = 0. Title, *Scope*, Claim and table changed.
2. **The 30 objects inside V_2: done.** Confirmed: 16 of 16 and 14 of 14 are shifts of some E_m, all 11 values of m occur, one nu-orbit per LNA. Step 0 holds there by definition, so they are removed as evidence for (N). The 39 outside are distinct, but only 5 orbits up to nu (3 + 2).
3. **f := 0 control: done,** in *Power*.
4. **Wider sample (not required).** Since 6 orbits is thin, I ran a walk by mutations that counts up to nu (`theorist_orbits.py`; merges tested by an isomorphism). It gives 1 new row-b orbit, at N_14(4) with Hom^1 of dimension 4; it satisfies H1 and (H'2). At N_14(6) it gives none. Your walk (37 and 42 row-b objects, 14 and 19 for (N), no failure) is a second generator for (N), but was not counted up to nu; its script is not in the repo, so I could not do that.
5. **Your form of the open step: checked, correct, adopted** as (4) of H4, with your name on it. **Lemma O in H4: removed,** replaced by your duality argument.
6. Primes 2, 3, 5, 7, 65521 for Lemma H2 are yours and recorded below. H1 is not extended to them: Theorem T was not checked there. Q is still not done: `theorist_bimod.py` is written mod p only.

## Claim
Notation of E-423: T_1 = nu^12[-14], T_2 = nu^11[-13], T' = nu^6[-7], T'^2 = T_1; zeta_j: T_j -> id with cone K_j; V_j = objects with bounded T_j-orbit; E_j = nu^j S_2 the exceptional 11-cycle (E_{j+11} = E_j[13]) with T_1 = T_E^{-1} (Theorem T). *Row b*: X exceptional, outside V_1 and V_2, Hom^*(T'X, X) = k f, Hom^*(X, T'X) = 0. C = cone(f: T'X -> X). Put **a_j = dim Hom^*(X, E_j)**, j mod 11.

**Lemma H2 (finite check).** T'K_2 ~ K_2 as bimodules, so T'K_2(X) ~ K_2(X) for *every* object X. This replaces the per-object hypothesis (iii) of Proposition P. It also holds at N_15(3), N_15(8) with T' = nu^8[-9] (F_32003). The referee ran p = 2, 3, 5, 7, 65521 at both N_14's: ISO in 10 of 10.

**Theorem H1 = (H'1).** For X in row b there is one i with a = delta_i + delta_{i+5}, so K_1(X) is the sum of a shift of E_i and a shift of E_{i+5}. Hence Hom^*(T_1 X, X) = k.

**Proposition H3 (sufficient for (H'2)).** X in row b and Hom^1(T'X, T_2 X) = 0 imply C in V_2, so f o T'f != 0 and C returns at (11,13).

**Proposition H4 (what (H'2) says).** Let X be in row b, f of degree 0, m = i + 5. Equivalent: (1) f o T'f != 0; (2) C is in V_2; (3) C ~ E_m[b] for some b; (4, referee) x gamma != 0, for the nonzero maps gamma: C -> E_m[b] and x: E_m -> E_{m+1} (degree 0). In all cases C is exceptional, and Hom^*(C, E_j) is 1-dimensional for j = m, m+1, **in the same degree**, and 0 otherwise.

**The open step, restated.** (H'2) follows from *(N): an exceptional C outside V_2 with a(C) = delta_m + delta_{m+1} never has its two maps C -> E_m, C -> E_{m+1} in the same degree.* By (4), a step other than 0 forces x gamma = 0, and (N) says that in step 0 this product cannot vanish. Evidence: in a separate sample (800 random per LNA, F_P) all 39 such C outside V_2 have step -2 (5 orbits up to nu); the referee's walk has 33 more, all -2. The 30 objects with this a inside V_2 are all shifts of the E_m, so their step 0 holds by definition and does not support (N).

**What is refuted if a step fails.**
- *(H'1) fails at some X in row b:* then Theorem H1 is false, so Theorem T, Theorem N or Lemma H2 is false at that LNA. It is not an open possibility apart from errors.
- *(H'2) fails at some X in row b:* then C is an exceptional object outside V_2 as in (N). By Theorems A and N it has unbounded orbit and never returns. This refutes (H) of E-419 and the row-b prediction of r169 at p' = 6, and (N). It does **not** touch Theorems N, A, T, H1, Lemma U, or (H) at the N_15's.
- One example settles it: a row-b X whose cone is not a shift of some E_m.

Not claimed: (H'2) or (N) as a theorem; that Hom^1(T'X, T_2 X) = 0 is necessary (5 of the 7 orbits return without it).

## Lemma R, for the referee
*Hypotheses.* D triangulated, V a thick subcategory, T' an autoequivalence of D with T'V = V, T_1 = T'^2, zeta: T_1 X -> X a map with cone in V; X not in V; Hom^0(T_1 X, X) = k zeta; f: T'X -> X any map.
*Claim.* cone(f) is in V if and only if f o T'f != 0.
*Proof.* Let Q = D/V. T' acts on Q as an autoequivalence, a map is invertible in Q iff its cone is in V, and X != 0 in Q. Write f o T'f = c zeta.
1. c != 0: in Q, f o (T'f o (c zeta)^{-1}) = 1, so f has a right inverse. Also ((c zeta)^{-1} o f) o T'f = 1, so T'f has a left inverse; apply T'^{-1}: f has a left inverse. So f is invertible in Q.
2. cone(f) in V: f and T'f are invertible in Q, so f o T'f is, and it is not 0 because X != 0 in Q. QED.

*Places to attack:* (i) thick = closed under summands is used in "invertible iff cone in V"; (ii) V_2 is thick and nu-stable (E-419); (iii) cone(zeta_1) in V_2 (Theorem N); (iv) the hypothesis Hom^0(T_1 X, X) = k: without it c is undefined, and [5,7], [8,10] at N_14(4) and [4,8], [7,11] at N_14(6) have f o T'f != 0 with no return.

## Evidence
H1 does not use that X is outside V_1 and V_2, nor the degree of f.

**Proof of Lemma H2.** HH^13(A, nu^-11) = k, so zeta_2 is unique up to scalar. `theorist_bimod.py` builds K = cone(id -> T_2^{-1}) = K_2 T_2^{-1}[1] as a minimal complex of projective bimodules (54 terms at N_14(4), 34 at N_14(6)), then T'^{-1}K, and finds a chain map K -> T'^{-1}K that is invertible modulo the radical, hence an isomorphism. This uses the r162 bimodule code, not the nu code. QED.

**Proof of H1.** Three facts from E_j: dim Hom^*(E_j, X) = a_{j+1} (Serre duality, nu E_j = E_{j+1}); K_1(Y) = sum_j Hom^*(Y, E_j)^* (x) E_j up to shifts (Theorem T; T_1 E_j ~ E_{j+1}); T'E_j ~ E_{j+6}.
1. *sum_i a_i a_{i+5} = 1.* Put Y = T'^{-1}X, so T_1 Y = T'X. Apply Hom^*(-, X) to T'X -> Y -> K_1(Y). Hom^*(Y, X) = Hom^*(X, T'X) = 0, so Hom^*(K_1(Y), X) has the dimension of Hom^*(T'X, X), which is 1. It is also sum_j a_{j+6} a_{j+1}.
2. *Hom^*(nu^5 X, K_2(X)) = 0.* Hom^*(nu^5 X, X) is dual to Hom^*(X, nu^6 X) = 0, and Hom^*(nu^5 X, T_2 X) = Hom^*(X, nu^6 X) = 0 up to shift.
3. *Hom^*(nu^-1 X, K_2(X)) = 0,* by 2, Lemma H2 and nu^6 = T' up to shift.
4. *Hom^*(X, T_1 X) = k.* By 3, Hom^*(nu^-1 X, T_2 X) ~ Hom^*(nu^-1 X, X), which is dual to End^*(X) = k. The left side is Hom^*(X, nu^12 X) up to shift.
5. *sum_j a_j^2 <= 2,* from Hom^*(X, -) on T_1 X -> X -> K_1(X), by 4 and End^*(X) = k.
6. By 1 some a_i = a_{i+5} = 1, and 5 leaves nothing else. So sum_j a_j a_{j+1} = 0, which is dim Hom^*(K_1(X), X). Hence Hom^*(T_1 X, X) ~ End^*(X) = k. QED.

Step 3 is where two-way X drop out: 1 and 2 both use Hom^*(X, T'X) = 0.

**Proof of H3.** If L = K_2(X) = 0 then X, hence C, is in V_2. Let L != 0, pi: X -> L, h: T'L -> L an isomorphism (H2). pi != 0, else X would be a summand of T_2 X with L = 0. The map h T'(pi): T'X -> L goes to Hom^1(T'X, T_2 X) = 0, so it lifts to g: T'X -> X with pi g = h T'(pi) != 0. So g is a nonzero multiple of f and cone(g) ~ C. Complete (g, h) to a map of triangles with t: T_2 T'X -> T_2 X chosen by the 3x3 lemma; as cone(h) = 0, cone(t) ~ C. C is indecomposable (below), so t != 0, and Hom^0(T_2 T'X, T_2 X) = k T_2(f). So T_2 C ~ C. QED.

**Proof of H4.** *C is exceptional:* f induces isomorphisms End^*(X) -> Hom^*(T'X, X) and End^*(T'X) -> Hom^*(T'X, X), so Hom^*(C, X) = 0, and Hom^*(C, C) = Hom^*(C, T'X)[1] = End^*(T'X) = k, using Hom^*(X, T'X) = 0. (1) <=> (2) is Lemma R with H1. (3) => (2) is clear.
- *Places of C.* a(T'X) = delta_i + delta_{m+1}. In step 1 of H1 the map f is nonzero on some E_{i-1}[s] -> T'X, so by duality f^*: Hom^*(X, E_i) -> Hom^*(T'X, E_i) is an isomorphism. So a(C) = delta_m + delta_{m+1}. *Degrees:* let X -> E_i[u], X -> E_m[b]. Then T'X -> E_{m+6}[b-7] = E_i[b+6], so u = b + 6, and T'X[1] -> E_{i+6}[u-7+1] = E_{m+1}[b].
- *(1) => (3).* Let W -> X -> E_m[b] be a triangle. Hom^*(T'X, E_m) = 0, so f lifts to g: T'X -> W. By the octahedral axiom zeta_1 factors as T_1 X -u-> W -> X with cone(u) = E_i[b+6]. As Hom^*(T_1 X, E_m) = 0, f o T'f = c zeta_1 gives g o T'f = c u. Hom^*(E_i, E_{m+1}) = 0, so u^* is injective on Hom^*(W, E_{m+1}) = k; with c != 0 so is g^*, hence it is bijective. At E_i, g^* is bijective because f^* is. Elsewhere both sides are 0. So G = cone(g) has Hom^*(G, E_j) = 0 for all j, K_1(G) = 0 and G is in V_1. In G -> C -> E_m[b] -> G[1] the last map is 0, since Hom^*(E_m, G) is dual to Hom^*(G, E_{m+1}) = 0, so C ~ G + E_m[b], and C is indecomposable: G = 0.
- *(3) <=> (4) (referee).* (3) => (4): gamma is then an isomorphism. (4) => (3): x gamma is nonzero in Hom(C, nu E_m[b]), so by Serre duality some alpha: E_m[b] -> C has x gamma alpha != 0. So gamma alpha != 0 in End(E_m) = k, E_m[b] is a summand of C, and C is indecomposable. QED.

**Row b and two-way X** (`theorist_rowb.py`; X outside V_1 and V_2, f in degree 0):

| LNA, field, draw | row b | shape of H1, Hom^*(T_1X,X) = k, C ~ E_{i+5}, return | Hom^1(T'X,T_2X) = 0 | two-way | shape | return |
|---|---|---|---|---|---|---|
| N_14(4), F_P, 250, seed 5 | 54 | 54 | 37 | 61 | 0 | 31 |
| N_14(6), F_P, 250, seed 5 | 34 | 34 | 19 | 60 | 0 | 21 |
| N_14(4), F_32003, 60, seed 6 | 33 | 33 | 26 | 16 | 0 | 9 |
| N_14(6), F_32003, 60, seed 6 | 22 | 22 | 14 | 16 | 0 | 9 |

The rows overlap: the uniserials are in every draw (17 and 14 in row b), and the random draws repeat objects. What is behind them (`theorist_distinct.out`; equal term lists are counted as one object; "up to nu" merges X with nu^j X[*]):

| LNA | row-b rows | distinct | up to nu | Hom^1(T'X,T_2X) = 0: rows, distinct, up to nu | dim Hom^1 on the orbits | added by the walk |
|---|---|---|---|---|---|---|
| N_14(4) | 87 | 40 | 3 | 62, 26, 1 | 0, 1, 2 | one orbit, dim 4 |
| N_14(6) | 56 | 30 | 3 | 33, 18, 1 | 0, 1, 2 | none |

dim Hom^1(T'X, T_2 X) is constant on nu-orbits, so orbits with different values are different: at least 4 + 3 = 7. That orbits with the same value in different runs agree is checked by their K0 classes only (`theorist_classes.py`: 4 and 3 K0-orbits), not by an isomorphism. Each test on one X settles its whole nu-orbit. The walk: seeds 1 and 2 per LNA, 2000 and 4000 steps, F_P, over 100 nu-orbits of exceptional objects each time; every row-b orbit found has the shape of H1, C ~ E_{i+5} and the return. Over F_P each merge in the walk was confirmed by an isomorphism. The argument for H1 and for "C ~ E_m" came from the numerics of a; I predicted C ~ E_m by hand and then ran it. All two-way X have sum a = 4 or 6 and Hom^1(T'X, T_2 X) != 0.

**Weakest steps.** (i) (H'2) itself. (ii) Lemma H2 is one code, without Q. (iii) H1 inherits Theorem T (arXiv:1312.5203) and Theorem N. (iv) The choice of t in H3 (3x3 lemma). (v) (N) rests on 5 nu-orbits of ours and 33 objects of the referee's walk; (H'2) on 7 nu-orbits, all with small members. Both samples are thin, and counts of rows (here, and probably the 122 of E-423, same generator; not recounted) overstate them.

**Two routes that do not work.** K0 and graded dimensions of Hom^*(nu^i X, X), Hom^*(nu^i X, K_2 X) alone do not exclude f o T'f = 0: I followed the relations from both triangles by hand and found no contradiction in either case. A natural T' -> id modulo V_2 would need HH^{14n+7}(A, nu^{-12n-6}) != 0; it is 0 for n = 0, 1, 2 (r162 `dims 31`).

## Reproduction
```
bash workshop/rounds/171/theorist_all.sh > workshop/rounds/171/theorist_all.out     # about 6 min; each command under 130 s
timeout 10m .venv/bin/python workshop/rounds/171/theorist_bimod.py 444444444400 11,13 6,7     # Lemma H2, under 1 s
timeout 10m .venv/bin/python workshop/rounds/171/theorist_rowb.py 666666660000 250 --seed 5   # 44 s
timeout 10m .venv/bin/python workshop/rounds/162/experimentalist_twhh.py dims 31 444444444400 # under 1 s
```
```
for r in 444444444400 666666660000; do for m in rowb shapes; do timeout 10m .venv/bin/python workshop/rounds/171/theorist_distinct.py $r $m; done; done     # under 3 min each
for r in 444444444400 666666660000; do for s in "2000 1" "4000 2"; do timeout 10m .venv/bin/python workshop/rounds/171/theorist_orbits.py $r $s 100; done; done     # under 7 min each; 400 s the longest; stops itself at 480 s
```
Then `theorist_classes.py REL` (under 1 min). Output of all three: `theorist_distinct.out`; the walk is cut by a clock, so on a slower machine it may do fewer steps. `theorist_all.out` was assembled from two runs: the "shapes" part was rerun after I added the degree step to its output (same counts).

## Prior record
E-423 has (H'1), (H'2) as open, Lemma R unrefereed, Prop. P. E-419 and E-415 have Theorems N, T. Grep of `research/` for mouth, bimodule, degree step: nothing on this. New: H1, H2, H3, H4, (N).

## Code changed
None in the library; no tests run. New in `workshop/rounds/171/`: `theorist_bimod.py`, `theorist_rowb.py`, `theorist_shapes.py`, `theorist_all.sh`, `theorist_all.out`, and for this answer `theorist_distinct.py`, `theorist_orbits.py`, `theorist_classes.py`, `theorist_distinct.out`.

## Next
- theorist: why are there so few row-b orbits? If they can be listed, (H'2) is a finite check.
- theorist: (N). A C violating it has Hom^{-1}(T_1 C, C) != 0; show that this contradicts End^*(C) = k outside V_2.
- toolsmith: `theorist_bimod.py` over Q (54 terms, small), which would put H1 over Q with E-422.
